module controlled_majorana_wire

  use definitions, only: dp, mu_B, simulation_config, spatial_grid, grid_ngrid
  use tomlf, only: toml_table, get_value, toml_stat, toml_key, toml_value, tomlf_len => len
  use sparse_matrices, only: csr_matrix, csr_to_dense_work, csr_spmv, csr_free
  use finite_chain_sparse, only: build_block_chain_csr, block_chain_ldos_regions, select_central_pair, &
    block_chain_contact_ldos_sample
  use eigensolver, only: eigensolver_base, eigensolver_config, eigensolver_result, make_eigensolver, &
    eigensolver_result_free, auto_compute_energy_window, EIGEN_MODE_ENERGY, EIGEN_STATUS_CONVERGED, &
    EIGEN_PROVENANCE_ENERGY, EIGEN_RESIDUAL_TOL, EIGEN_NUMERICAL_TOL
  use wire_setup_mod, only: wire_setup, wire_setup_init, wire_setup_free
  use hamiltonian_wire, only: ZB8bandGeneralized
  use kramers_convention, only: kramers_partner, wire_kramers_phase
  use linalg, only: zheev, mkl_set_num_threads_local
  use pfaffian, only: real_pfaffian, lattice_trim_candidate
  use pfaffian_bounds, only: enclose_lattice_reference_endpoints
  use hermitian_gap_bounds, only: enclose_bloch_global_gap, enclose_lorentzian_point_cover, gap_success
  use outward_intervals, only: real_interval_t, interval_multiply, interval_success, &
    interval_add, interval_subtract, interval_divide, interval_ok, interval_invalid
  use omp_lib, only: omp_get_max_threads, omp_get_num_threads, omp_get_wtime
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private

  ! lattice_trim_candidate reports successful completion with status zero.
  integer, parameter :: lattice_trim_success = 0

  public :: controlled_wire_config_t
  public :: parse_controlled_wire_table
  public :: validate_controlled_wire_preflight
  public :: compute_analytical_bc
  public :: set_controlled_wire_config, get_controlled_wire_config, reset_controlled_wire_config
  public :: mode_projection_basis_t, free_mode_projection_basis
  public :: set_mode_projection_basis, get_mode_projection_basis, reset_mode_projection_basis
  public :: build_mode_projection_basis
  public :: compute_projected_normal_hamiltonian
  public :: compute_mode_rashba_hamiltonian
  public :: compute_mode_zeeman_hamiltonian
  public :: solve_projected_normal_wire
  public :: verify_mode_dispersion_agreement
  public :: build_projected_pairing
  public :: assemble_bulk_bdg_hamiltonian
  public :: solve_bulk_bdg_dispersion
  public :: write_bulk_bdg_dispersion_file
  public :: write_bulk_bdg_spectral_file
  public :: transform_to_majorana_basis
  public :: construct_skew_majorana_matrix
  public :: compute_class_d_pfaffian
  public :: sweep_bulk_bdg_minigap
  public :: resolve_finite_wire_grid
  public :: diagnose_selected_field_lattice
  public :: diagnose_selected_field_ldos
  public :: diagnose_finite_wire_contact_ldos
  public :: write_selected_field_ldos_witness
  public :: write_selected_field_lattice_json
  public :: write_selected_field_lattice_witness
  public :: selected_field_lattice_witness_valid
  public :: selected_lattice_ldos_energy_grid
  public :: selected_lattice_ldos_half_window
  public :: canonicalize_majorana_sign
  public :: compute_signed_majorana_polarization
  public :: compute_finite_wire_xi_residual
  public :: check_damped_oscillatory_splitting
  public :: assemble_finite_wire_hamiltonian
  public :: solve_finite_wire_majorana
  public :: sweep_finite_wire_spectrum
  public :: write_finite_wire_spectrum_file
  public :: write_finite_wire_majorana_profiles_file
  public :: fit_majorana_exponential_decay
  public :: compute_finite_wire_ldos
  public :: compute_finite_wire_ldos_from_eigensystem
  public :: write_finite_wire_ldos_file
  public :: sweep_finite_wire_splitting
  public :: emit_stage1_artifacts
  public :: begin_selected_ldos_verification

  ! --------------------------------------------------------------------
  ! Configuration derived type for Controlled Majorana Stage 1 wire.
  ! Declares certified controls and physical tolerances for the mode-space
  ! projected wire milestone.
  ! --------------------------------------------------------------------
  type :: controlled_wire_config_t
    logical          :: enabled = .false.
    real(kind=dp)    :: length_z = 20000.0_dp                  ! wire length in Angstroms (2.0 um)
    real(kind=dp)    :: a_z = 100.0_dp                         ! longitudinal pitch in Angstroms
    integer          :: num_modes = 2                          ! number of transverse Kramers doublets (N_d)
    real(kind=dp)    :: alpha_rashba = 0.20_dp                 ! projected Rashba SOC in eV*Angstrom
    real(kind=dp)    :: delta_zero = 0.20_dp                   ! pairing potential in meV
    real(kind=dp)    :: chemical_potential_offset = 0.50_dp   ! \delta\mu above lowest CB in meV
    real(kind=dp)    :: g_star = 15.0_dp                       ! effective conduction Lande g-factor
    real(kind=dp)    :: b_x_start = 0.0_dp                     ! Bx start in Tesla
    real(kind=dp)    :: b_x_end = 1.5_dp                       ! Bx end in Tesla
    integer          :: b_x_points = 31                        ! number of Bx points in sweep
    real(kind=dp)    :: tolerance_purity = 0.90_dp             ! minimum CB envelope purity
    real(kind=dp)    :: tolerance_zero_energy = 1.0e-6_dp      ! zero-mode energy tolerance in eV
    logical          :: orbital_enabled = .false.              ! orbital coupling switch (fail-closed)
    character(len=8) :: finite_solver = 'DENSE'                 ! DENSE compatibility default or FEAST
  end type controlled_wire_config_t

  ! --------------------------------------------------------------------
  ! Mode-space projection basis type.
  ! Stores the orthonormal subband basis Phi (dimension Ntot x 2M) and
  ! the precomputed quadratic coefficient matrices M_0, M_1, M_2.
  ! --------------------------------------------------------------------
  type :: mode_projection_basis_t
    integer :: num_modes = 2                    ! N_d (number of Kramers doublets)
    integer :: ntot = 0                         ! Ntot = 8 * Ngrid
    integer :: ngrid = 0                        ! Ngrid = nx * ny
    real(kind=dp) :: e_cb1 = 0.0_dp             ! lowest conduction band edge in eV
    real(kind=dp) :: kramers_residual = 0.0_dp  ! max |E_{2m-1} - E_{2m}| in eV
    real(kind=dp) :: hermiticity_residual = 0.0_dp ! max |H - H^\dagger| in eV
    real(kind=dp) :: min_purity = 0.0_dp        ! minimum CB envelope purity in basis
    real(kind=dp), allocatable :: subband_energies(:) ! 2*M subband energies at kz = 0
    real(kind=dp), allocatable :: purities(:)         ! 2*M CB envelope purities
    real(kind=dp) :: pairing_antisym_residual = 0.0_dp ! max |Delta + Delta^T| in eV
    real(kind=dp) :: max_interband_mixing = 0.0_dp     ! max off-diagonal interband pairing in eV
    complex(kind=dp), allocatable :: phi(:,:)   ! (Ntot, 2*M) orthonormal mode basis
    complex(kind=dp), allocatable :: m0(:,:)    ! (2*M, 2*M) H at kz = 0
    complex(kind=dp), allocatable :: m1(:,:)    ! (2*M, 2*M) dH/dkz at kz = 0
    complex(kind=dp), allocatable :: m2(:,:)    ! (2*M, 2*M) 0.5 * d^2H/dkz^2 at kz = 0
    complex(kind=dp), allocatable :: delta_mode(:,:) ! (2*M, 2*M) projected pairing matrix
  end type mode_projection_basis_t

  ! Ticket 06 observables are intentionally returned through the existing
  ! finite-wire solver's scalar outputs.  The small sweep/LDOS helpers below
  ! keep their data in ordinary arrays; no second result framework is needed.

  ! Module-level active stores
  type(controlled_wire_config_t), save :: active_controlled_wire_cfg
  type(mode_projection_basis_t), save :: active_mode_projection_basis

contains
  ! Caller supplies same-model enclosures from diagnose_selected_field_ldos.
  ! Invalid/unresolved payloads never become positive or negative certificates.
  subroutine write_selected_field_ldos_witness(filename,bx,pitch,n_z,eta,window,left,center,ratio,cover,status, &
      right,min_ratio,ratio_cover)
    character(*),intent(in)::filename
    real(dp),intent(in)::bx,pitch,eta,window
    integer,intent(in)::n_z,status
    type(real_interval_t),intent(in)::left,center,ratio,cover
    type(real_interval_t),intent(in),optional::right,min_ratio,ratio_cover
    integer::u,io_stat,reported_status
    logical::valid,complete_requested,complete_valid,rejected
    valid=status==0 .and. n_z>0 .and. all(ieee_is_finite([bx,pitch,eta,window]))
    valid=valid .and. pitch>0.0_dp .and. eta>0.0_dp .and. window>0.0_dp
    valid=valid .and. interval_ok(left) .and. interval_ok(center) .and. interval_ok(ratio) .and. interval_ok(cover)
    valid=valid .and. left%lo>0.0_dp .and. center%lo>=0.0_dp .and. ratio%lo>=0.0_dp .and. cover%lo>=0.0_dp
    complete_requested=present(right) .or. present(min_ratio) .or. present(ratio_cover)
    complete_valid=.false.
    rejected=valid .and. ratio%lo>=1.0e-4_dp
    if(complete_requested)then
      if(present(right) .and. present(min_ratio) .and. present(ratio_cover))then
        complete_valid=valid .and. interval_ok(right) .and. interval_ok(min_ratio) .and. interval_ok(ratio_cover)
        complete_valid=complete_valid .and. right%lo>0.0_dp .and. min_ratio%lo>=0.0_dp .and. ratio_cover%lo>=0.0_dp
        rejected=complete_valid .and. min_ratio%lo>=1.0e-4_dp
      else
        rejected=.false.
      endif
      valid=complete_valid
    endif
    reported_status=status
    if(status==0 .and. .not.valid)reported_status=1
    open(newunit=u,file=filename,status='replace',action='write',iostat=io_stat)
    if(io_stat/=0)error stop 'write_selected_field_ldos_witness: failed to open output'
    write(u,'(A)')'scope = represented_finite_wire'
    write(u,'(A)')'ldos_units = per_site_per_eV'
    write(u,'(A)')'spectral_trace = full_nambu_mode_trace'
    write(u,'(A)')'positive_majorana_certificate = F'
    write(u,'(A,L1)')'right_contact_measured = ',complete_valid
    write(u,'(A,I0)')'status = ',reported_status
    write(u,'(A,L1)')'zero_bias_left_center_certified = ',valid
    write(u,'(A,L1)')'center_continuous_cover_certified = ',valid
    write(u,'(A,L1)')'zero_bias_all_contacts_certified = ',complete_valid
    write(u,'(A,L1)')'all_contacts_continuous_ratio_enclosed = ',complete_valid
    write(u,'(A,L1)')'zero_bias_rejected = ',rejected
    write(u,'(A,ES24.16E3)')'selected_field_T = ',bx
    write(u,'(A,ES24.16E3)')'pitch_A = ',pitch
    write(u,'(A,I0)')'sites = ',n_z
    write(u,'(A,ES24.16E3)')'eta_eV = ',eta
    write(u,'(A,ES24.16E3)')'window_eV = ',window
    if(valid)then
      write(u,'(A,ES24.16E3)')'left_zero_lower = ',left%lo
      write(u,'(A,ES24.16E3)')'left_zero_upper = ',left%hi
      write(u,'(A,ES24.16E3)')'center_zero_lower = ',center%lo
      write(u,'(A,ES24.16E3)')'center_zero_upper = ',center%hi
      write(u,'(A,ES24.16E3)')'center_left_ratio_lower = ',ratio%lo
      write(u,'(A,ES24.16E3)')'center_left_ratio_upper = ',ratio%hi
      write(u,'(A,ES24.16E3)')'center_continuous_lower = ',cover%lo
      write(u,'(A,ES24.16E3)')'center_continuous_upper = ',cover%hi
    endif
    if(complete_valid)then
      ! complete_valid implies all three optional payloads are present and valid.
      write(u,'(A,ES24.16E3)')'right_zero_lower = ',right%lo
      write(u,'(A,ES24.16E3)')'right_zero_upper = ',right%hi
      write(u,'(A,ES24.16E3)')'center_min_end_ratio_lower = ',min_ratio%lo
      write(u,'(A,ES24.16E3)')'center_min_end_ratio_upper = ',min_ratio%hi
      write(u,'(A,ES24.16E3)')'all_contacts_continuous_ratio_lower = ',ratio_cover%lo
      write(u,'(A,ES24.16E3)')'all_contacts_continuous_ratio_upper = ',ratio_cover%hi
    endif
    close(u)
  end subroutine
  ! Bounded negative witness, never positive Majorana approval. Same immutable
  ! basis/config/field/pitch feed the gap and every requested contact sample.
  ! Optional right/min_ratio/ratio_cover request all three contacts. Point
  ! samples enclose the whole selected domain by spectral positivity.
  subroutine diagnose_selected_field_ldos(basis,cfg,bx,pitch,n_z,eta,gap,window, &
      left,center,ratio,cover,rejected,status,max_evaluations,right,min_ratio,ratio_cover,lattice_witness_file)
    type(mode_projection_basis_t),intent(in)::basis
    type(controlled_wire_config_t),intent(in)::cfg
    real(dp),intent(in)::bx,pitch,eta
    integer,intent(in)::n_z
    type(real_interval_t),intent(out)::gap,left,center,ratio,cover
    real(dp),intent(out)::window
    logical,intent(out)::rejected
    integer,intent(out)::status
    integer,intent(in),optional::max_evaluations
    type(real_interval_t),intent(out),optional::right,min_ratio,ratio_cover
    character(*),intent(in),optional::lattice_witness_file
    type(real_interval_t)::pf_zero,pf_pi,defect
    integer::reference_status
    type(real_interval_t)::right_point,point_min,left_cover,right_cover,cover_min,complete_ratio,complete_cover
    integer::candidate,evaluations,trim_status,gap_status,st
    logical::valid,complete_requested
    gap=real_interval_t();left=real_interval_t();center=real_interval_t()
    ratio=real_interval_t();cover=real_interval_t();window=0.0_dp;rejected=.false.;status=1
    if(present(right))right=real_interval_t()
    if(present(min_ratio))min_ratio=real_interval_t()
    if(present(ratio_cover))ratio_cover=real_interval_t()
    complete_requested=present(right) .or. present(min_ratio) .or. present(ratio_cover)
    if(n_z<1 .or. basis%num_modes<1 .or. basis%num_modes>huge(st)/4) return
    if(n_z>huge(st)/(4*basis%num_modes)) return
    if(.not.all(ieee_is_finite([bx,pitch,eta]))) return
    if(pitch<=0.0_dp .or. eta<=0.0_dp) return
    if(present(lattice_witness_file))then
      call diagnose_selected_field_lattice(basis,cfg,bx,pitch,candidate,gap,evaluations, &
        trim_status,gap_status,max_evaluations=max_evaluations,reference_pf_zero=pf_zero, &
        reference_pf_pi=pf_pi,phs_defect=defect,reference_status=reference_status)
      call write_selected_field_lattice_witness(lattice_witness_file,bx,pitch,candidate,gap, &
        evaluations,trim_status,gap_status,reference_pf_zero=pf_zero,reference_pf_pi=pf_pi, &
        phs_defect=defect,reference_status=reference_status)
    else
      call diagnose_selected_field_lattice(basis,cfg,bx,pitch,candidate,gap,evaluations, &
        trim_status,gap_status,max_evaluations=max_evaluations)
    endif
    call selected_lattice_ldos_half_window(gap,gap_status,window,valid)
    if(.not.valid) return
    status=2
    call diagnose_finite_wire_contact_ldos(basis,cfg,bx,pitch,n_z,0.0_dp,eta,'left',left,st)
    if(st/=0) goto 900
    if(left%lo<=0.0_dp) goto 900
    call diagnose_finite_wire_contact_ldos(basis,cfg,bx,pitch,n_z,0.0_dp,eta,'center',center,st)
    if(st/=0) goto 900
    call interval_divide(center,left,ratio,st)
    if(st/=interval_success) goto 900
    call enclose_lorentzian_point_cover(0.0_dp,center,real_interval_t(-window,window),eta,cover,st)
    if(st/=gap_success) goto 900
    ! For positive edges, C/min(L,R) >= C/L. Missing right contact prevents
    ! approval but cannot remove this sufficient obstruction to the strict gate.
    rejected=ratio%lo>=1.0e-4_dp
    if(complete_requested)then
      call diagnose_finite_wire_contact_ldos(basis,cfg,bx,pitch,n_z,0.0_dp,eta,'right',right_point,st)
      if(st/=0 .or. right_point%lo<=0.0_dp) goto 900
      ! min is monotone in both arguments; selecting endpoints is exact.
      point_min=real_interval_t(min(left%lo,right_point%lo),min(left%hi,right_point%hi))
      call interval_divide(center,point_min,complete_ratio,st)
      if(st/=interval_success) goto 900
      call enclose_lorentzian_point_cover(0.0_dp,left,real_interval_t(-window,window),eta,left_cover,st)
      if(st/=gap_success) goto 900
      call enclose_lorentzian_point_cover(0.0_dp,right_point,real_interval_t(-window,window),eta,right_cover,st)
      if(st/=gap_success) goto 900
      cover_min=real_interval_t(min(left_cover%lo,right_cover%lo),min(left_cover%hi,right_cover%hi))
      call interval_divide(cover,cover_min,complete_cover,st)
      if(st/=interval_success) goto 900
      if(present(right))right=right_point
      if(present(min_ratio))min_ratio=complete_ratio
      if(present(ratio_cover))ratio_cover=complete_cover
      rejected=complete_ratio%lo>=1.0e-4_dp
    endif
    status=0;return
900 left=real_interval_t();center=real_interval_t();ratio=real_interval_t();cover=real_interval_t()
    rejected=.false.
  end subroutine

  ! Sample a physical finite-wire contact LDOS enclosure at one energy.
  ! Selected rows include every electron/hole mode on each site in the region.
  subroutine diagnose_finite_wire_contact_ldos(basis,cw_cfg,bx,a_z,n_z,energy,eta,region,ldos,status)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(dp), intent(in) :: bx,a_z,energy,eta
    integer, intent(in) :: n_z
    character(len=*), intent(in) :: region
    type(real_interval_t), intent(out) :: ldos
    integer, intent(out) :: status
    complex(dp), allocatable :: onsite(:,:),hopping(:,:)
    integer, allocatable :: selector(:)
    integer :: dim,first_site,last_site,n_region,j,k,idx,alloc_stat

    ldos=real_interval_t(); status=1
    if(n_z<1.or.basis%num_modes<1.or.basis%num_modes>huge(dim)/4) return
    dim=4*basis%num_modes
    if(n_z>huge(dim)/dim.or.a_z<=0.0_dp.or..not.ieee_is_finite(a_z).or. &
       .not.ieee_is_finite(bx).or..not.ieee_is_finite(energy).or. &
       .not.ieee_is_finite(eta).or.eta<=0.0_dp) return
    select case(trim(region))
    case('left')
      first_site=1; last_site=max(1,n_z/20)
    case('right')
      first_site=n_z-max(1,n_z/20)+1; last_site=n_z
    case('center')
      block
        integer :: center_width,jcenter
        center_width=max(1,n_z/40); jcenter=max(1,(n_z+1)/2)
        first_site=max(1,jcenter-center_width/2)
        last_site=min(n_z,first_site+center_width-1)
      end block
    case default
      return
    end select
    n_region=last_site-first_site+1
    if(n_region<1.or.n_region>huge(dim)/dim) return
    allocate(onsite(dim,dim),hopping(dim,dim),selector(dim*n_region),stat=alloc_stat)
    if(alloc_stat/=0) return
    call extract_finite_wire_blocks(basis,cw_cfg,bx,a_z,onsite,hopping)
    k=0
    do j=first_site,last_site
      selector(k+1:k+dim)=(j-1)*dim+[(idx,idx=1,dim)]
      k=k+dim
    end do
    call block_chain_contact_ldos_sample(onsite,hopping,n_z,energy,eta,selector,n_region,ldos,status)
    if(status/=0) ldos=real_interval_t()
  end subroutine diagnose_finite_wire_contact_ldos

  ! Validate the numeric witness and its selected-field provenance. The caller
  ! must supply values from the validated Hermitian/PHS physical-block builder;
  ! these scalar checks do not reconstruct or prove that builder's origin.
  pure logical function selected_field_lattice_witness_valid(candidate, trim_status, gap_status, &
      global_gap, witness_bx, witness_az, target_bx, target_az) result(valid)
    integer, intent(in) :: candidate, trim_status, gap_status
    type(real_interval_t), intent(in) :: global_gap
    real(dp), intent(in) :: witness_bx, witness_az, target_bx, target_az

    valid = .false.
    if (candidate /= -1 .or. trim_status /= lattice_trim_success .or. gap_status /= gap_success) return
    if (.not. all(ieee_is_finite([global_gap%lo, global_gap%hi, witness_bx, witness_az, &
        target_bx, target_az]))) return
    if (global_gap%lo <= 0.0_dp .or. global_gap%lo > global_gap%hi) return
    if (witness_az <= 0.0_dp .or. target_az <= 0.0_dp) return
    valid = witness_bx == target_bx .and. witness_az == target_az
  end function selected_field_lattice_witness_valid

  ! Convert the certified global-gap upper bound to the historical capped
  ! half-gap LDOS window. The lower endpoint validates the witness only.
  subroutine selected_lattice_ldos_half_window(global_gap, gap_status, window, valid)
    type(real_interval_t), intent(in) :: global_gap
    integer, intent(in) :: gap_status
    real(dp), intent(out) :: window
    logical, intent(out) :: valid
    type(real_interval_t) :: half_factor, half_gap
    integer :: interval_status

    window = 0.0_dp
    valid = .false.
    if (gap_status /= gap_success) return
    if (.not. all(ieee_is_finite([global_gap%lo, global_gap%hi]))) return
    if (global_gap%lo <= 0.0_dp .or. global_gap%lo > global_gap%hi) return
    half_factor = real_interval_t(lo=0.5_dp, hi=0.5_dp)
    call interval_multiply(global_gap, half_factor, half_gap, interval_status)
    if (interval_status /= interval_success) return
    if (.not. ieee_is_finite(half_gap%hi) .or. half_gap%hi <= 0.0_dp) return
    window = min(5.0e-4_dp, half_gap%hi)
    valid = ieee_is_finite(window) .and. window > 0.0_dp
    if (.not. valid) window = 0.0_dp
  end subroutine selected_lattice_ldos_half_window

  ! Preserve the broad plotting grid and add exact diagnostic-domain endpoints.
  ! Invalid gap retains plotting data but cannot satisfy the LDOS acceptance gate.
  subroutine selected_lattice_ldos_energy_grid(gap,gap_status,grid,window,valid)
    type(real_interval_t),intent(in)::gap
    integer,intent(in)::gap_status
    real(dp),allocatable,intent(out)::grid(:)
    real(dp),intent(out)::window
    logical,intent(out)::valid
    real(dp)::work(103),endpoint,value
    integer::i,j,k,n
    n=101
    do i=1,n
      work(i)=-5.0e-4_dp+1.0e-3_dp*real(i-1,dp)/real(n-1,dp)
    enddo
    work(1)=-5.0e-4_dp;work(51)=0.0_dp;work(101)=5.0e-4_dp
    call selected_lattice_ldos_half_window(gap,gap_status,window,valid)
    if(valid) then
      do k=1,2
        endpoint=window
        if(k==1) endpoint=-window
        if(any(work(1:n)==endpoint)) cycle
        n=n+1;work(n)=endpoint
      enddo
      do i=2,n
        value=work(i);j=i-1
        do while(j>0)
          if(work(j)<=value) exit
          work(j+1)=work(j);j=j-1
        enddo
        work(j+1)=value
      enddo
    endif
    grid=work(1:n)
  end subroutine

  ! Diagnostic adapter over the same physical two-site blocks used by FEAST.
  ! The Pfaffian result is only a TRIM candidate; a positive global gap is a
  ! separate numerical witness and neither is an acceptance decision here.
  subroutine diagnose_selected_field_lattice(basis, cw_cfg, bx, a_z, candidate, global_gap, &
      evaluations, trim_status, gap_status, max_evaluations, &
      reference_pf_zero, reference_pf_pi, phs_defect, reference_gap, reference_status)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(dp), intent(in) :: bx, a_z
    integer, intent(out) :: candidate, evaluations, trim_status, gap_status
    type(real_interval_t), intent(out) :: global_gap
    integer, intent(in), optional :: max_evaluations
    type(real_interval_t), intent(out), optional :: reference_pf_zero, reference_pf_pi, phs_defect, reference_gap
    integer, intent(out), optional :: reference_status
    complex(dp), allocatable :: onsite(:,:), hopping(:,:)
    real(dp) :: trim_pf_zero, trim_pf_pi
    integer :: budget, dim, ref_status
    type(real_interval_t) :: pf_zero_bound, pf_pi_bound, defect_bound, ref_gap
    logical :: ref_gap_valid

    if (present(reference_pf_zero)) reference_pf_zero = real_interval_t()
    if (present(reference_pf_pi)) reference_pf_pi = real_interval_t()
    if (present(phs_defect)) phs_defect = real_interval_t()
    if (present(reference_gap)) reference_gap = real_interval_t()
    if (present(reference_status)) reference_status = 1
    candidate = 0
    evaluations = 0
    trim_status = 1
    gap_status = 1
    global_gap = real_interval_t()
    budget = 4097
    if (present(max_evaluations)) budget = max_evaluations
    dim = 4 * basis%num_modes
    if (dim < 2 .or. mod(dim, 2) /= 0 .or. budget < 3) return

    allocate(onsite(dim, dim), hopping(dim, dim))
    call extract_finite_wire_blocks(basis, cw_cfg, bx, a_z, onsite, hopping)
    call lattice_trim_candidate(onsite, hopping, candidate, trim_pf_zero, trim_pf_pi, trim_status)
    call enclose_bloch_global_gap(onsite, hopping, budget, global_gap, evaluations, gap_status)
    if (gap_status /= gap_success) global_gap = real_interval_t()
    if (present(reference_pf_zero) .or. present(reference_pf_pi) .or. present(phs_defect) .or. &
        present(reference_gap) .or. present(reference_status)) then
      ! Same physical extraction as the raw candidate and global-gap calculation.
      call enclose_lattice_reference_endpoints(onsite, hopping, pf_zero_bound, pf_pi_bound, &
        defect_bound, ref_status)
      ref_gap = real_interval_t()
      if (ref_status == interval_success .and. gap_status == gap_success) &
        call enclose_selected_reference_gap(global_gap, defect_bound, ref_gap, ref_gap_valid)
      if (present(reference_pf_zero)) reference_pf_zero = pf_zero_bound
      if (present(reference_pf_pi)) reference_pf_pi = pf_pi_bound
      if (present(phs_defect)) phs_defect = defect_bound
      if (present(reference_gap)) reference_gap = ref_gap
      if (present(reference_status)) reference_status = ref_status
    end if
  end subroutine diagnose_selected_field_lattice

  ! Both sides require the same uniform perturbation upper bound:
  ! lower >= g_lower-delta_upper, upper <= g_upper+delta_upper.
  subroutine enclose_selected_reference_gap(global_gap, defect, reference_gap, valid)
    type(real_interval_t), intent(in) :: global_gap, defect
    type(real_interval_t), intent(out) :: reference_gap
    logical, intent(out) :: valid
    type(real_interval_t) :: lower_bound, upper_bound
    integer :: status
    reference_gap = real_interval_t()
    valid = .false.
    if (.not.interval_ok(global_gap) .or. .not.interval_ok(defect)) return
    if (global_gap%lo <= 0.0_dp .or. defect%lo /= 0.0_dp) return
    call interval_subtract(global_gap, defect, lower_bound, status)
    if (status /= interval_success .or. lower_bound%lo <= 0.0_dp) return
    call interval_add(global_gap, defect, upper_bound, status)
    if (status /= interval_success) return
    reference_gap = real_interval_t(lower_bound%lo, upper_bound%hi)
    valid = .true.
  end subroutine enclose_selected_reference_gap

  subroutine write_selected_field_lattice_witness(filename, bx, a_z, candidate, global_gap, &
      evaluations, trim_status, gap_status, &
      reference_pf_zero, reference_pf_pi, phs_defect, reference_status)
    character(len=*), intent(in) :: filename
    real(dp), intent(in) :: bx, a_z
    integer, intent(in) :: candidate, evaluations, trim_status, gap_status
    type(real_interval_t), intent(in) :: global_gap
    type(real_interval_t), intent(in), optional :: reference_pf_zero, reference_pf_pi, phs_defect
    integer, intent(in), optional :: reference_status
    integer :: u, io_stat, ref_status, sign_zero, sign_pi, sign_product
    logical :: gap_valid, ref_gap_valid, enclosures_valid, reference_resolved
    type(real_interval_t) :: pf_zero_bound, pf_pi_bound, defect_bound, ref_gap

    gap_valid = gap_status == gap_success .and. global_gap%lo > 0.0_dp .and. &
      global_gap%lo <= global_gap%hi .and. ieee_is_finite(global_gap%lo) .and. &
      ieee_is_finite(global_gap%hi)
    open(newunit=u, file=trim(filename), status='replace', action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'write_selected_field_lattice_witness: failed to open file'
    write(u, '(A,ES26.17E3)') 'selected_field_T = ', bx
    write(u, '(A,ES26.17E3)') 'pitch_A = ', a_z
    write(u, '(A,I0)') 'trim_candidate = ', candidate
    write(u, '(A,I0)') 'trim_status = ', trim_status
    write(u, '(A,L1)') 'gap_valid = ', gap_valid
    write(u, '(A,I0)') 'gap_status = ', gap_status
    if (gap_valid) then
      write(u, '(A,ES26.17E3)') 'gap_lower_eV = ', global_gap%lo
      write(u, '(A,ES26.17E3)') 'gap_upper_eV = ', global_gap%hi
    else
      write(u, '(A)') 'gap_lower_eV = inconclusive'
      write(u, '(A)') 'gap_upper_eV = inconclusive'
    end if
    write(u, '(A,I0)') 'evaluation_count = ', evaluations
    if (present(reference_pf_zero) .or. present(reference_pf_pi) .or. present(phs_defect) .or. &
        present(reference_status)) then
      pf_zero_bound = real_interval_t(); pf_pi_bound = real_interval_t()
      defect_bound = real_interval_t(); ref_gap = real_interval_t()
      ref_status = interval_invalid
      if (present(reference_pf_zero)) pf_zero_bound = reference_pf_zero
      if (present(reference_pf_pi)) pf_pi_bound = reference_pf_pi
      if (present(phs_defect)) defect_bound = phs_defect
      if (present(reference_status)) ref_status = reference_status
      enclosures_valid = ref_status == interval_success .and. interval_ok(pf_zero_bound) .and. &
        interval_ok(pf_pi_bound) .and. interval_ok(defect_bound)
      if (enclosures_valid) enclosures_valid = defect_bound%lo == 0.0_dp
      if (.not.enclosures_valid .and. ref_status == interval_success) ref_status = interval_invalid
      ref_gap_valid = .false.
      if (enclosures_valid .and. gap_valid) &
        call enclose_selected_reference_gap(global_gap, defect_bound, ref_gap, ref_gap_valid)
      sign_zero = 0; sign_pi = 0; sign_product = 0
      if (enclosures_valid) then
        if (pf_zero_bound%lo > 0.0_dp) sign_zero = 1
        if (pf_zero_bound%hi < 0.0_dp) sign_zero = -1
        if (pf_pi_bound%lo > 0.0_dp) sign_pi = 1
        if (pf_pi_bound%hi < 0.0_dp) sign_pi = -1
      end if
      reference_resolved = ref_gap_valid .and. sign_zero /= 0 .and. sign_pi /= 0
      if (reference_resolved) sign_product = sign_zero * sign_pi
      write(u, '(A)') 'reference_scope = canonical_reference'
      write(u, '(A)') 'reference_physical_certificate = F'
      write(u, '(A,I0)') 'reference_status = ', ref_status
      write(u, '(A,L1)') 'reference_enclosures_valid = ', enclosures_valid
      write(u, '(A,L1)') 'reference_gap_valid = ', ref_gap_valid
      write(u, '(A,L1)') 'reference_resolved = ', reference_resolved
      write(u, '(A,I0)') 'reference_sign_product = ', sign_product
      if (enclosures_valid) then
        write(u, '(A,ES26.17E3)') 'reference_pf_zero_lower = ', pf_zero_bound%lo
        write(u, '(A,ES26.17E3)') 'reference_pf_zero_upper = ', pf_zero_bound%hi
        write(u, '(A,ES26.17E3)') 'reference_pf_pi_lower = ', pf_pi_bound%lo
        write(u, '(A,ES26.17E3)') 'reference_pf_pi_upper = ', pf_pi_bound%hi
        write(u, '(A,ES26.17E3)') 'reference_phs_defect_upper_eV = ', defect_bound%hi
      else
        write(u, '(A)') 'reference_pf_bounds = inconclusive'
        write(u, '(A)') 'reference_phs_defect_upper_eV = inconclusive'
      end if
      if (ref_gap_valid) then
        write(u, '(A,ES26.17E3)') 'reference_gap_lower_eV = ', ref_gap%lo
        write(u, '(A,ES26.17E3)') 'reference_gap_upper_eV = ', ref_gap%hi
      else
        write(u, '(A)') 'reference_gap_lower_eV = inconclusive'
        write(u, '(A)') 'reference_gap_upper_eV = inconclusive'
      end if
    end if
    close(u)
  end subroutine write_selected_field_lattice_witness

  ! ====================================================================
  ! Parse [topology.controlled_wire] table from toml_table.
  ! ====================================================================
  subroutine parse_controlled_wire_table(cw_tbl, cw_cfg)
    type(toml_table), pointer, intent(in) :: cw_tbl
    type(controlled_wire_config_t), intent(inout) :: cw_cfg
    integer :: stat
    logical :: orbital_legacy
    character(len=:), allocatable :: solver_value

    if (.not. associated(cw_tbl)) return

    cw_cfg%enabled = .true.
    call get_value(cw_tbl, 'finite_solver', solver_value, 'DENSE', stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: finite_solver must be a string'
    if (trim(solver_value) /= 'DENSE' .and. trim(solver_value) /= 'FEAST') &
      error stop 'parse_controlled_wire_table: finite_solver must be DENSE or FEAST'
    cw_cfg%finite_solver = trim(solver_value)
    call get_value(cw_tbl, 'length_z', cw_cfg%length_z, 20000.0_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: length_z must be a number'
    call get_value(cw_tbl, 'a_z', cw_cfg%a_z, 100.0_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: a_z must be a number'
    call get_value(cw_tbl, 'num_modes', cw_cfg%num_modes, 2, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: num_modes must be an integer'
    call get_value(cw_tbl, 'alpha_rashba', cw_cfg%alpha_rashba, 0.20_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: alpha_rashba must be a number'
    call get_value(cw_tbl, 'delta_zero', cw_cfg%delta_zero, 0.20_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: delta_zero must be a number'
    call get_value(cw_tbl, 'chemical_potential_offset', cw_cfg%chemical_potential_offset, 0.50_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: chemical_potential_offset must be a number'
    call get_value(cw_tbl, 'g_star', cw_cfg%g_star, 15.0_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: g_star must be a number'
    call get_value(cw_tbl, 'b_x_start', cw_cfg%b_x_start, 0.0_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: b_x_start must be a number'
    call get_value(cw_tbl, 'b_x_end', cw_cfg%b_x_end, 1.5_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: b_x_end must be a number'
    call get_value(cw_tbl, 'b_x_points', cw_cfg%b_x_points, 31, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: b_x_points must be an integer'
    call get_value(cw_tbl, 'tolerance_purity', cw_cfg%tolerance_purity, 0.90_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: tolerance_purity must be a number'
    call get_value(cw_tbl, 'tolerance_zero_energy', cw_cfg%tolerance_zero_energy, 1.0e-6_dp, stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: tolerance_zero_energy must be a number'
    call get_value(cw_tbl, 'orbital_enabled', cw_cfg%orbital_enabled, .false., stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: orbital_enabled must be boolean'
    call get_value(cw_tbl, 'orbital', orbital_legacy, .false., stat=stat)
    if (stat /= 0) error stop 'parse_controlled_wire_table: orbital must be boolean'
    cw_cfg%orbital_enabled = cw_cfg%orbital_enabled .or. orbital_legacy

  end subroutine parse_controlled_wire_table

  ! ====================================================================
  ! Compute analytical topological critical field B_c:
  !   g_star * mu_B * B_c = sqrt(\delta\mu^2 + \Delta_0^2)
  ! ====================================================================
  pure function compute_analytical_bc(cw_cfg) result(bc)
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp) :: bc
    real(kind=dp) :: mu_ev, delta0_ev

    mu_ev = cw_cfg%chemical_potential_offset * 1.0e-3_dp
    delta0_ev = cw_cfg%delta_zero * 1.0e-3_dp
    if (cw_cfg%g_star > 0.0_dp .and. mu_B > 0.0_dp) then
      bc = sqrt(mu_ev**2 + delta0_ev**2) / (cw_cfg%g_star * mu_B)
    else
      bc = 0.0_dp
    end if
  end function compute_analytical_bc

  ! ====================================================================
  ! Preflight validation for the controlled Majorana Stage 1 wire.
  ! Halts with error stop (or sets err_stat if present) on any uncertified
  ! physics or invalid parameter ranges.
  ! ====================================================================
  subroutine validate_controlled_wire_preflight(cfg, cw_cfg, err_stat, err_msg)
    type(simulation_config), intent(in) :: cfg
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    integer, intent(out), optional :: err_stat
    character(len=*), intent(out), optional :: err_msg

    real(kind=dp) :: bc
    character(len=256) :: local_msg
    integer :: local_stat

    local_stat = 0
    local_msg = ''

    if (.not. cw_cfg%enabled) return

    if (trim(cw_cfg%finite_solver) /= 'DENSE' .and. trim(cw_cfg%finite_solver) /= 'FEAST') then
      local_stat = 5
      local_msg = 'validate_controlled_wire_preflight: finite_solver must be DENSE or FEAST'
    end if

    ! 1. Fail-closed: orbital magnetic coupling must be disabled
    if (cw_cfg%orbital_enabled) then
      local_stat = 1
      local_msg = 'validate_controlled_wire_preflight: orbital magnetic coupling is enabled but forbidden in Stage 1'
    else if (cfg%bdg%enabled .and. .not. all(ieee_is_finite(cfg%bdg%B_vec))) then
      local_stat = 1
      local_msg = 'validate_controlled_wire_preflight: legacy bdg B_vec must be finite'
    else if (cfg%bdg%enabled .and. abs(cfg%bdg%B_vec(1)) > 1.0e-12_dp) then
      local_stat = 1
      local_msg = 'validate_controlled_wire_preflight: legacy bdg B_vec activates Peierls orbital coupling'
    end if

    ! 2. Fail-closed: magnetic field must be strictly transverse B = (Bx, 0, 0)
    if (local_stat == 0) then
      if (.not. all(ieee_is_finite(cfg%b_field%components))) then
        local_stat = 2
        local_msg = 'validate_controlled_wire_preflight: magnetic field components must be finite'
      else if (abs(cfg%b_field%components(2)) > 1.0e-12_dp .or. &
          abs(cfg%b_field%components(3)) > 1.0e-12_dp) then
        local_stat = 2
        local_msg = 'validate_controlled_wire_preflight: magnetic field must be purely along x (B_y = B_z = 0)'
      else if (abs(cfg%bdg%B_vec(2)) > 1.0e-12_dp .or. &
               abs(cfg%bdg%B_vec(3)) > 1.0e-12_dp) then
        local_stat = 2
        local_msg = 'validate_controlled_wire_preflight: bdg B_vec must be purely along x (B_y = B_z = 0)'
      end if
    end if

    ! 3. Fail-closed: material strain must be disabled
    if (local_stat == 0) then
      if (cfg%strain%enabled) then
        local_stat = 3
        local_msg = 'validate_controlled_wire_preflight: material strain is enabled but forbidden in Stage 1'
      end if
    end if

    ! 4. Fail-closed: electrostatic gates or Poisson self-consistency must be disabled
    if (local_stat == 0) then
      if (cfg%sc%enabled /= 0) then
        local_stat = 4
        local_msg = 'validate_controlled_wire_preflight: Poisson self-consistency is enabled but forbidden in Stage 1'
      else if (abs(cfg%external_field%value) > 1.0e-12_dp) then
        local_stat = 4
        local_msg = 'validate_controlled_wire_preflight: external electrostatic field is active but forbidden in Stage 1'
      end if
    end if

    ! 5. Geometric and parameter bounds
    if (local_stat == 0) then
      if (.not. ieee_is_finite(cw_cfg%length_z) .or. .not. ieee_is_finite(cw_cfg%a_z) .or. &
          .not. ieee_is_finite(cw_cfg%alpha_rashba) .or. .not. ieee_is_finite(cw_cfg%delta_zero) .or. &
          .not. ieee_is_finite(cw_cfg%chemical_potential_offset) .or. .not. ieee_is_finite(cw_cfg%g_star) .or. &
          .not. ieee_is_finite(cw_cfg%tolerance_purity) .or. &
          .not. ieee_is_finite(cw_cfg%tolerance_zero_energy)) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: controlled-wire numeric fields must be finite'
      else if (cw_cfg%length_z <= 0.0_dp) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: length_z must be positive'
      else if (cw_cfg%a_z <= 0.0_dp) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: a_z must be positive'
      else if (cw_cfg%num_modes < 1) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: num_modes must be >= 1'
      else if (cw_cfg%alpha_rashba < 0.0_dp) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: alpha_rashba must be nonnegative'
      else if (cw_cfg%delta_zero <= 0.0_dp) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: delta_zero must be positive'
      else if (cw_cfg%g_star <= 0.0_dp) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: g_star must be positive'
      else if (cw_cfg%tolerance_purity <= 0.0_dp .or. cw_cfg%tolerance_purity > 1.0_dp) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: tolerance_purity must be in (0, 1]'
      else if (cw_cfg%tolerance_zero_energy <= 0.0_dp) then
        local_stat = 5
        local_msg = 'validate_controlled_wire_preflight: tolerance_zero_energy must be positive'
      end if
    end if

    ! 6. Magnetic field range and analytical B_c bracketing
    if (local_stat == 0) then
      if (.not. ieee_is_finite(cw_cfg%b_x_start) .or. .not. ieee_is_finite(cw_cfg%b_x_end)) then
        local_stat = 6
        local_msg = 'validate_controlled_wire_preflight: b_x_start and b_x_end must be finite'
      else if (cw_cfg%b_x_start < 0.0_dp .or. cw_cfg%b_x_end < cw_cfg%b_x_start) then
        local_stat = 6
        local_msg = 'validate_controlled_wire_preflight: invalid b_x sweep range [b_x_start, b_x_end]'
      else if (cw_cfg%b_x_points < 11) then
        local_stat = 6
        local_msg = 'validate_controlled_wire_preflight: b_x_points must be >= 11'
      else
        bc = compute_analytical_bc(cw_cfg)
        if (bc < cw_cfg%b_x_start .or. bc > cw_cfg%b_x_end) then
          local_stat = 6
          local_msg = 'validate_controlled_wire_preflight: analytical B_c is not bracketed within [b_x_start, b_x_end]'
        end if
      end if
    end if

    ! Dispatch result or error stop
    if (present(err_stat)) then
      err_stat = local_stat
      if (present(err_msg)) err_msg = trim(local_msg)
    else if (local_stat /= 0) then
      error stop trim(local_msg)
    end if

  end subroutine validate_controlled_wire_preflight

  ! ====================================================================
  ! Set active controlled wire configuration.
  ! ====================================================================
  subroutine set_controlled_wire_config(cw_cfg)
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    active_controlled_wire_cfg = cw_cfg
  end subroutine set_controlled_wire_config

  ! ====================================================================
  ! Get active controlled wire configuration.
  ! ====================================================================
  function get_controlled_wire_config() result(cw_cfg)
    type(controlled_wire_config_t) :: cw_cfg
    cw_cfg = active_controlled_wire_cfg
  end function get_controlled_wire_config

  ! ====================================================================
  ! Reset active controlled wire configuration.
  ! ====================================================================
  subroutine reset_controlled_wire_config()
    active_controlled_wire_cfg = controlled_wire_config_t()
  end subroutine reset_controlled_wire_config

  ! ====================================================================
  ! Basis getters, setters, and free
  ! ====================================================================
  subroutine free_mode_projection_basis(basis)
    type(mode_projection_basis_t), intent(inout) :: basis
    if (allocated(basis%subband_energies)) deallocate(basis%subband_energies)
    if (allocated(basis%purities)) deallocate(basis%purities)
    if (allocated(basis%phi)) deallocate(basis%phi)
    if (allocated(basis%m0)) deallocate(basis%m0)
    if (allocated(basis%m1)) deallocate(basis%m1)
    if (allocated(basis%m2)) deallocate(basis%m2)
    if (allocated(basis%delta_mode)) deallocate(basis%delta_mode)
    basis%num_modes = 0
    basis%ntot = 0
    basis%ngrid = 0
    basis%e_cb1 = 0.0_dp
    basis%kramers_residual = 0.0_dp
    basis%hermiticity_residual = 0.0_dp
    basis%min_purity = 0.0_dp
    basis%pairing_antisym_residual = 0.0_dp
    basis%max_interband_mixing = 0.0_dp
  end subroutine free_mode_projection_basis

  subroutine set_mode_projection_basis(basis)
    type(mode_projection_basis_t), intent(in) :: basis
    active_mode_projection_basis = basis
  end subroutine set_mode_projection_basis

  function get_mode_projection_basis() result(basis)
    type(mode_projection_basis_t) :: basis
    basis = active_mode_projection_basis
  end function get_mode_projection_basis

  subroutine reset_mode_projection_basis()
    call free_mode_projection_basis(active_mode_projection_basis)
  end subroutine reset_mode_projection_basis

  ! ====================================================================
  ! Ticket 02: Build mode projection basis Phi and precomputed M0, M1, M2.
  ! ====================================================================
  subroutine build_mode_projection_basis(cfg, cw_cfg, basis, err_stat, err_msg, publish_cache)
    type(simulation_config), intent(inout) :: cfg
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    type(mode_projection_basis_t), intent(out) :: basis
    integer, intent(out), optional :: err_stat
    character(len=*), intent(out), optional :: err_msg

    ! Default preserves controlled callers; independent diagnostics can avoid global publication.
    logical, intent(in), optional :: publish_cache
    logical :: publish_basis
    type(wire_setup) :: wsetup
    type(csr_matrix) :: H0_csr, H_plus_csr
    complex(kind=dp), allocatable :: H0_dense(:,:), evecs(:,:), work(:)
    real(kind=dp), allocatable :: evals(:), rwork(:), all_purities(:)
    integer, allocatable :: cb_indices(:)
    complex(kind=dp), allocatable :: psi_1(:), psi_2(:), psi_up(:), psi_dn(:)
    complex(kind=dp), allocatable :: Sz_psi1(:), Sz_psi2(:), sigma_x_dn(:)
    real(kind=dp) :: s_evals(2), s_rwork(7), c_eff
    complex(kind=dp) :: s_mat(2, 2), s_work(8), c_x, phase_up, phase_x
    integer :: ngrid, ntot, info, i, j, p, m, ncb, idx1, idx2, max_idx
    integer :: local_stat, dim_m
    real(kind=dp) :: herm_res, purity, deg_diff, k0, norm_up, norm_dn
    character(len=256) :: local_msg

    publish_basis = .true.
    if (present(publish_cache)) publish_basis = publish_cache
    local_stat = 0
    local_msg = ''
    dim_m = 2 * cw_cfg%num_modes

    call free_mode_projection_basis(basis)
    basis%num_modes = cw_cfg%num_modes

    ! Initialize wire confinement setup
    call wire_setup_init(wsetup, cfg)
    ngrid = grid_ngrid(cfg%grid)
    ntot = 8 * ngrid

    basis%ntot = ntot
    basis%ngrid = ngrid

    ! 1. Build transverse Hamiltonian at kz = 0
    call ZB8bandGeneralized(H0_csr, 0.0_dp, wsetup%profile_2d, wsetup%kpterms_2d, &
                            cfg, wsetup%coo_cache, wsetup%ws)

    allocate(H0_dense(ntot, ntot))
    call csr_to_dense_work(H0_csr, H0_dense, ntot)

    ! 2. Verify Hermiticity
    herm_res = 0.0_dp
    do j = 1, ntot
      do i = 1, ntot
        herm_res = max(herm_res, abs(H0_dense(i, j) - conjg(H0_dense(j, i))))
      end do
    end do
    basis%hermiticity_residual = herm_res
    if (herm_res > 1.0e-12_dp) then
      local_stat = 1
      write(local_msg, '(A,ES14.6,A)') &
        'build_mode_projection_basis: Hermiticity residual ', herm_res, ' exceeds 1.0e-12 eV'
    end if

    ! 3. Solve transverse eigensystem
    if (local_stat == 0) then
      allocate(evals(ntot), evecs(ntot, ntot))
      evecs = H0_dense
      allocate(work(max(1, 2 * ntot - 1)), rwork(max(1, 3 * ntot - 2)))
      call zheev('V', 'U', ntot, evecs, ntot, evals, work, size(work), rwork, info)
      if (info /= 0) then
        local_stat = 2
        write(local_msg, '(A,I0)') 'build_mode_projection_basis: zheev failed with info=', info
      end if
    end if

    ! 4. Conduction-band purity filtering (bands 7 and 8, indices 6*ngrid+1 .. 8*ngrid)
    if (local_stat == 0) then
      allocate(all_purities(ntot), cb_indices(ntot))
      ncb = 0
      do j = 1, ntot
        purity = sum(real(evecs(6*ngrid + 1 : 8*ngrid, j), dp)**2 + &
                     aimag(evecs(6*ngrid + 1 : 8*ngrid, j))**2)
        all_purities(j) = purity
        if (purity >= cw_cfg%tolerance_purity) then
          ncb = ncb + 1
          cb_indices(ncb) = j
        end if
      end do

      if (ncb < dim_m) then
        local_stat = 3
        write(local_msg, '(A,I0,A,I0,A)') &
          'build_mode_projection_basis: found only ', ncb, &
          ' CB states >= tolerance_purity, needed ', dim_m, ' states'
      end if
    end if

    ! 5. Kramers doublet validation on lowest M doublets
    if (local_stat == 0) then
      basis%kramers_residual = 0.0_dp
      do m = 1, cw_cfg%num_modes
        idx1 = cb_indices(2*m - 1)
        idx2 = cb_indices(2*m)
        deg_diff = abs(evals(idx1) - evals(idx2))
        ! Verify that states 2m-1 and 2m form a physical doublet in the wire spectrum
        ! (boundary-induced FD splitting is well below the ~1.4 eV inter-subband spacing).
        if (deg_diff > 5.0e-3_dp) then
          local_stat = 4
          write(local_msg, '(A,I0,A,ES14.6,A)') &
            'build_mode_projection_basis: Kramers doublet violation in doublet ', m, &
            ' (diff=', deg_diff, ' eV > 5.0e-3 eV)'
          exit
        end if
      end do
    end if

    ! 6. Canonical spin alignment and basis construction Phi
    if (local_stat == 0) then
      allocate(basis%phi(ntot, dim_m))
      allocate(basis%subband_energies(dim_m))
      allocate(basis%purities(dim_m))
      allocate(psi_1(ntot), psi_2(ntot), psi_up(ntot), psi_dn(ntot))
      allocate(Sz_psi1(ntot), Sz_psi2(ntot), sigma_x_dn(ntot))

      basis%e_cb1 = evals(cb_indices(1))
      basis%min_purity = 1.0_dp
      basis%kramers_residual = 0.0_dp

      do m = 1, cw_cfg%num_modes
        idx1 = cb_indices(2*m - 1)
        idx2 = cb_indices(2*m)
        psi_1 = evecs(:, idx1)
        psi_2 = evecs(:, idx2)

        ! Assign identical subband energy E_m to both Kramers partners in mode space,
        ! strictly preserving time-reversal symmetry at kz = 0.
        basis%subband_energies(2*m - 1) = evals(idx1)
        basis%subband_energies(2*m)     = evals(idx1)
        basis%purities(2*m - 1) = all_purities(idx1)
        basis%purities(2*m)     = all_purities(idx2)
        basis%min_purity = min(basis%min_purity, all_purities(idx1), all_purities(idx2))

        ! Conduction-band Sz operator: Band 8 is +0.5, Band 7 is -0.5
        Sz_psi1 = cmplx(0.0_dp, 0.0_dp, kind=dp)
        Sz_psi2 = cmplx(0.0_dp, 0.0_dp, kind=dp)
        do p = 1, ngrid
          Sz_psi1(7*ngrid + p) =  0.5_dp * psi_1(7*ngrid + p)
          Sz_psi1(6*ngrid + p) = -0.5_dp * psi_1(6*ngrid + p)
          Sz_psi2(7*ngrid + p) =  0.5_dp * psi_2(7*ngrid + p)
          Sz_psi2(6*ngrid + p) = -0.5_dp * psi_2(6*ngrid + p)
        end do

        s_mat(1, 1) = dot_product(psi_1, Sz_psi1)
        s_mat(2, 2) = dot_product(psi_2, Sz_psi2)
        s_mat(1, 2) = dot_product(psi_1, Sz_psi2)
        s_mat(2, 1) = conjg(s_mat(1, 2))

        call zheev('V', 'U', 2, s_mat, 2, s_evals, s_work, 8, s_rwork, info)

        ! s_evals(1) is negative (down), s_evals(2) is positive (up)
        psi_dn = s_mat(1, 1) * psi_1 + s_mat(2, 1) * psi_2
        psi_up = s_mat(1, 2) * psi_1 + s_mat(2, 2) * psi_2

        ! Orthonormalize & gauge-fix psi_up
        norm_up = sqrt(real(dot_product(psi_up, psi_up), dp))
        if (norm_up > 1.0e-14_dp) psi_up = psi_up / norm_up
        max_idx = maxloc(abs(psi_up), 1)
        if (abs(psi_up(max_idx)) > 1.0e-14_dp) then
          phase_up = psi_up(max_idx) / abs(psi_up(max_idx))
          psi_up = psi_up / phase_up
        end if

        ! Orthonormalize & gauge-fix psi_dn
        norm_dn = sqrt(real(dot_product(psi_dn, psi_dn), dp))
        if (norm_dn > 1.0e-14_dp) psi_dn = psi_dn / norm_dn
        sigma_x_dn = cmplx(0.0_dp, 0.0_dp, kind=dp)
        do p = 1, ngrid
          sigma_x_dn(7*ngrid + p) = psi_dn(6*ngrid + p)
          sigma_x_dn(6*ngrid + p) = psi_dn(7*ngrid + p)
        end do
        c_x = dot_product(psi_up, sigma_x_dn)
        if (abs(c_x) > 1.0e-6_dp) then
          phase_x = conjg(c_x) / abs(c_x)
          psi_dn = psi_dn * phase_x
        end if

        basis%phi(:, 2*m - 1) = psi_up
        basis%phi(:, 2*m)     = psi_dn
      end do

      deallocate(psi_1, psi_2, psi_up, psi_dn, Sz_psi1, Sz_psi2, sigma_x_dn)
    end if

    ! 7. Precompute M_0, M_1, M_2 by operator projection and subband effective mass
    if (local_stat == 0) then
      allocate(basis%m0(dim_m, dim_m), basis%m1(dim_m, dim_m), basis%m2(dim_m, dim_m))
      basis%m0 = cmplx(0.0_dp, 0.0_dp, kind=dp)
      basis%m1 = cmplx(0.0_dp, 0.0_dp, kind=dp)
      basis%m2 = cmplx(0.0_dp, 0.0_dp, kind=dp)

      ! M0 is the diagonal matrix of transverse subband energies
      do i = 1, dim_m
        basis%m0(i, i) = cmplx(basis%subband_energies(i), 0.0_dp, kind=dp)
      end do

      ! M1 in unperturbed symmetric wire is zero at kz = 0.
      ! (Projected 1D Rashba is added via compute_mode_rashba_hamiltonian).

      ! Compute M2: determine the subband effective curvature c_m
      ! from the full 8-band wire dispersion at reference momentum k0 = 0.015 1/Angstrom.
      k0 = 0.015_dp
      call ZB8bandGeneralized(H_plus_csr, k0, wsetup%profile_2d, wsetup%kpterms_2d, &
                              cfg, wsetup%coo_cache, wsetup%ws)
      call csr_to_dense_work(H_plus_csr, H0_dense, ntot)
      call csr_free(H_plus_csr)

      evecs = H0_dense
      call zheev('V', 'U', ntot, evecs, ntot, evals, work, size(work), rwork, info)
      if (info == 0) then
        ncb = 0
        do j = 1, ntot
          purity = sum(real(evecs(6*ngrid + 1 : 8*ngrid, j), dp)**2 + &
                       aimag(evecs(6*ngrid + 1 : 8*ngrid, j))**2)
          if (purity >= cw_cfg%tolerance_purity) then
            ncb = ncb + 1
            cb_indices(ncb) = j
          end if
        end do

        do m = 1, cw_cfg%num_modes
          if (2*m - 1 <= ncb) then
            idx1 = cb_indices(2*m - 1)
            c_eff = (evals(idx1) - basis%subband_energies(2*m - 1)) / (k0**2)
            basis%m2(2*m - 1, 2*m - 1) = cmplx(c_eff, 0.0_dp, kind=dp)
            basis%m2(2*m, 2*m)         = cmplx(c_eff, 0.0_dp, kind=dp)
          end if
        end do
      end if
    end if

    ! Cleanup
    call csr_free(H0_csr)
    call wire_setup_free(wsetup)
    if (allocated(H0_dense)) deallocate(H0_dense)
    if (allocated(evals)) deallocate(evals)
    if (allocated(evecs)) deallocate(evecs)
    if (allocated(work)) deallocate(work)
    if (allocated(rwork)) deallocate(rwork)
    if (allocated(all_purities)) deallocate(all_purities)
    if (allocated(cb_indices)) deallocate(cb_indices)

    if (local_stat == 0 .and. publish_basis) then
      active_mode_projection_basis = basis
    end if

    ! Dispatch error
    if (present(err_stat)) then
      err_stat = local_stat
      if (present(err_msg)) err_msg = trim(local_msg)
    else if (local_stat /= 0) then
      error stop trim(local_msg)
    end if

  end subroutine build_mode_projection_basis

  ! ====================================================================
  ! Compute normal projected mode Hamiltonian H_norm(kz) = M0 + M1*kz + M2*kz^2
  ! ====================================================================
  subroutine compute_projected_normal_hamiltonian(basis, kz, H_norm)
    type(mode_projection_basis_t), intent(in) :: basis
    real(kind=dp), intent(in) :: kz
    complex(kind=dp), intent(out) :: H_norm(:,:)

    H_norm = basis%m0 + basis%m1 * kz + basis%m2 * (kz**2)
  end subroutine compute_projected_normal_hamiltonian

  ! ====================================================================
  ! Compute 1D Rashba Hamiltonian H_R(kz) = alpha_R * kz * (sigma_y \otimes I_M)
  ! In basis (|m,up>, |m,dn>), sigma_y = [0, -i; i, 0]
  ! ====================================================================
  subroutine compute_mode_rashba_hamiltonian(basis, cw_cfg, kz, H_R)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: kz
    complex(kind=dp), intent(out) :: H_R(:,:)

    integer :: m, dim_m
    dim_m = 2 * basis%num_modes
    H_R = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do m = 1, basis%num_modes
      H_R(2*m - 1, 2*m) = cmplx(0.0_dp, -cw_cfg%alpha_rashba * kz, kind=dp)
      H_R(2*m, 2*m - 1) = cmplx(0.0_dp,  cw_cfg%alpha_rashba * kz, kind=dp)
    end do
  end subroutine compute_mode_rashba_hamiltonian

  ! ====================================================================
  ! Compute transverse Zeeman Hamiltonian H_Z(Bx) = g_star * mu_B * Bx * (sigma_x \otimes I_M)
  ! In basis (|m,up>, |m,dn>), sigma_x = [0, 1; 1, 0]
  ! ====================================================================
  subroutine compute_mode_zeeman_hamiltonian(basis, cw_cfg, Bx, H_Z)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: Bx
    complex(kind=dp), intent(out) :: H_Z(:,:)

    integer :: m, dim_m
    real(kind=dp) :: vz
    dim_m = 2 * basis%num_modes
    H_Z = cmplx(0.0_dp, 0.0_dp, kind=dp)
    vz = cw_cfg%g_star * mu_B * Bx
    do m = 1, basis%num_modes
      H_Z(2*m - 1, 2*m) = cmplx(vz, 0.0_dp, kind=dp)
      H_Z(2*m, 2*m - 1) = cmplx(vz, 0.0_dp, kind=dp)
    end do
  end subroutine compute_mode_zeeman_hamiltonian

  ! ====================================================================
  ! Diagonalize projected normal wire Hamiltonian with LAPACK zheev
  ! ====================================================================
  subroutine solve_projected_normal_wire(basis, cw_cfg, kz, Bx, evals, evecs, include_synthetic)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: kz, Bx
    real(kind=dp), intent(out) :: evals(:)
    complex(kind=dp), intent(out), optional :: evecs(:,:)
    logical, intent(in), optional :: include_synthetic

    integer :: dim_m, info
    logical :: use_synthetic
    complex(kind=dp), allocatable :: H_tot(:,:), work(:)
    real(kind=dp), allocatable :: rwork(:)
    complex(kind=dp), allocatable :: H_R(:,:), H_Z(:,:)

    use_synthetic = .true.
    if (present(include_synthetic)) use_synthetic = include_synthetic

    dim_m = 2 * basis%num_modes
    allocate(H_tot(dim_m, dim_m))
    allocate(work(max(1, 2 * dim_m - 1)), rwork(max(1, 3 * dim_m - 2)))

    call compute_projected_normal_hamiltonian(basis, kz, H_tot)

    if (use_synthetic) then
      allocate(H_R(dim_m, dim_m), H_Z(dim_m, dim_m))
      call compute_mode_rashba_hamiltonian(basis, cw_cfg, kz, H_R)
      call compute_mode_zeeman_hamiltonian(basis, cw_cfg, Bx, H_Z)
      H_tot = H_tot + H_R + H_Z
      deallocate(H_R, H_Z)
    end if

    if (present(evecs)) then
      evecs = H_tot
      call zheev('V', 'U', dim_m, evecs, dim_m, evals, work, size(work), rwork, info)
    else
      call zheev('N', 'U', dim_m, H_tot, dim_m, evals, work, size(work), rwork, info)
    end if
    if (info /= 0) error stop 'solve_projected_normal_wire: zheev failed'

    deallocate(H_tot, work, rwork)
  end subroutine solve_projected_normal_wire

  ! ====================================================================
  ! Verify mode-space normal dispersion matches full 8-band wire dispersion
  ! within tolerance (e.g. 0.10 meV = 1.0e-4 eV) over |kz| <= max_kz.
  ! ====================================================================
  subroutine verify_mode_dispersion_agreement(cfg, cw_cfg, basis, max_diff, max_kz, nkz)
    type(simulation_config), intent(inout) :: cfg
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    type(mode_projection_basis_t), intent(in) :: basis
    real(kind=dp), intent(out) :: max_diff
    real(kind=dp), intent(in), optional :: max_kz
    integer, intent(in), optional :: nkz

    type(wire_setup) :: wsetup
    type(csr_matrix) :: H_kz_csr
    complex(kind=dp), allocatable :: H_dense(:,:), evecs_full(:,:), work(:)
    real(kind=dp), allocatable :: evals_full(:), rwork(:)
    real(kind=dp), allocatable :: mode_evals(:)
    real(kind=dp) :: k_end, kz_val, purity, diff
    real(dp),allocatable :: cb_energies(:)
    integer :: ncb
    integer :: n_points, ik, ngrid, ntot, j, info, dim_m

    k_end = 0.02_dp
    if (present(max_kz)) k_end = max_kz
    n_points = 5
    if (present(nkz)) n_points = nkz

    if(.not.ieee_is_finite(k_end).or.k_end<0._dp.or.n_points<1) &
      error stop 'verify_mode_dispersion_agreement: invalid momentum grid'
    dim_m = 2 * basis%num_modes
    if(dim_m<1) error stop 'verify_mode_dispersion_agreement: empty mode space'
    allocate(mode_evals(dim_m),cb_energies(dim_m))

    call wire_setup_init(wsetup, cfg)
    ngrid = grid_ngrid(cfg%grid)
    ntot = 8 * ngrid

    allocate(H_dense(ntot, ntot), evals_full(ntot), evecs_full(ntot, ntot))
    allocate(work(max(1, 2 * ntot - 1)), rwork(max(1, 3 * ntot - 2)))

    max_diff = 0.0_dp

    do ik = -(n_points-1), n_points-1
      if (n_points > 1) then
        kz_val = (real(ik, dp) / real(n_points - 1, dp)) * k_end
      else
        kz_val = 0.0_dp
      end if

      ! 1. Full 8-band solve at kz_val
      call ZB8bandGeneralized(H_kz_csr, kz_val, wsetup%profile_2d, wsetup%kpterms_2d, &
                              cfg, wsetup%coo_cache, wsetup%ws)
      call csr_to_dense_work(H_kz_csr, H_dense, ntot)
      call csr_free(H_kz_csr)

      evecs_full = H_dense
      call zheev('V', 'U', ntot, evecs_full, ntot, evals_full, work, size(work), rwork, info)
      if (info /= 0) error stop 'verify_mode_dispersion_agreement: zheev failed on full wire'

      ! Compare the first dim_m purity-qualified CB energies, sorted by energy.
      ! This does not establish continuous branch identity or continuum convergence.
      ncb=0
      do j = 1, ntot
        purity = sum(real(evecs_full(6*ngrid + 1 : 8*ngrid, j), dp)**2 + &
                     aimag(evecs_full(6*ngrid + 1 : 8*ngrid, j))**2)
        if (purity >= cw_cfg%tolerance_purity) then
          ncb=ncb+1
          cb_energies(ncb)=evals_full(j)
          if(ncb==dim_m)exit
        end if
      end do

      if(ncb/=dim_m) &
        error stop 'verify_mode_dispersion_agreement: insufficient CB states'

      ! 2. Mode-space solve (without synthetic Rashba or Zeeman, pure normal H)
      call solve_projected_normal_wire(basis, cw_cfg, kz_val, 0.0_dp, mode_evals, &
                                       include_synthetic=.false.)

      ! Both eigensystems are energy ordered; include every retained branch.
      diff = maxval(abs(mode_evals-cb_energies))
      if (diff > max_diff) max_diff = diff
    end do

    deallocate(cb_energies)
    deallocate(mode_evals, H_dense, evals_full, evecs_full, work, rwork)
    call wire_setup_free(wsetup)

  end subroutine verify_mode_dispersion_agreement

  ! ====================================================================
  ! Project full 8-band intra-band Kramers pairing matrix onto transverse modes:
  ! Delta_{mode} = Phi^T Delta_{full} Phi
  ! ====================================================================
  subroutine build_projected_pairing(basis, cw_cfg, err_stat, err_msg)
    type(mode_projection_basis_t), intent(inout) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    integer, intent(out), optional :: err_stat
    character(len=*), intent(out), optional :: err_msg

    integer :: local_stat, dim_m, ntot, ngrid, j, i, p, b, b_partner, m, m_prime
    character(len=256) :: local_msg
    real(kind=dp) :: delta_0, max_inter, max_asym
    complex(kind=dp) :: phase
    complex(kind=dp), allocatable :: chi(:,:)

    local_stat = 0
    local_msg = ''

    if (.not. allocated(basis%phi)) then
      local_stat = 1
      local_msg = 'build_projected_pairing: basis%phi is not allocated'
      goto 999
    end if

    dim_m = 2 * basis%num_modes
    ntot = basis%ntot
    ngrid = basis%ngrid
    delta_0 = cw_cfg%delta_zero * 1.0e-3_dp  ! meV -> eV

    if (allocated(basis%delta_mode)) deallocate(basis%delta_mode)
    allocate(basis%delta_mode(dim_m, dim_m))
    basis%delta_mode = cmplx(0.0_dp, 0.0_dp, kind=dp)

    allocate(chi(ntot, dim_m))
    chi = cmplx(0.0_dp, 0.0_dp, kind=dp)

    ! Compute chi_j = Delta_{full} * conjg(phi_j)
    ! Delta_{full} couples band b at grid point p with partner band b' at point p:
    ! element is delta_0 * wire_kramers_phase(b)
    do j = 1, dim_m
      do b = 1, 8
        b_partner = kramers_partner(b)
        phase = delta_0 * wire_kramers_phase(b)
        do p = 1, ngrid
          chi((b - 1)*ngrid + p, j) = phase * conjg(basis%phi((b_partner - 1)*ngrid + p, j))
        end do
      end do
    end do

    ! Canonical Nambu projection: Delta_mode = Phi^dagger * Delta_full * Phi^*.
    do j = 1, dim_m
      do i = 1, dim_m
        basis%delta_mode(i, j) = sum(conjg(basis%phi(:, i)) * chi(:, j))
      end do
    end do
    deallocate(chi)

    ! Gate 1: Check fermionic antisymmetry ||Delta + Delta^T||_inf < 1.0e-12 eV
    max_asym = maxval(abs(basis%delta_mode + transpose(basis%delta_mode)))
    basis%pairing_antisym_residual = max_asym
    if (max_asym >= 1.0e-12_dp) then
      local_stat = 2
      write(local_msg, '(A,ES14.6,A)') 'build_projected_pairing: antisymmetry residual ', &
        max_asym, ' exceeds tolerance 1.0e-12 eV'
      goto 999
    end if

    ! Gate 2: Check diagonal elements == 0
    do i = 1, dim_m
      if (abs(basis%delta_mode(i, i)) >= 1.0e-12_dp) then
        local_stat = 3
        write(local_msg, '(A,I0,A,ES14.6)') 'build_projected_pairing: diagonal element ', &
          i, ' is non-zero: ', abs(basis%delta_mode(i, i))
        goto 999
      end if
    end do

    ! Gate 3: Check interband mixing between different Kramers doublets (< 1.0e-4 * delta_0)
    max_inter = 0.0_dp
    if (basis%num_modes > 1) then
      do m = 1, basis%num_modes
        do m_prime = 1, basis%num_modes
          if (m /= m_prime) then
            max_inter = max(max_inter, abs(basis%delta_mode(2*m - 1, 2*m_prime - 1)))
            max_inter = max(max_inter, abs(basis%delta_mode(2*m - 1, 2*m_prime)))
            max_inter = max(max_inter, abs(basis%delta_mode(2*m,     2*m_prime - 1)))
            max_inter = max(max_inter, abs(basis%delta_mode(2*m,     2*m_prime)))
          end if
        end do
      end do
    end if
    basis%max_interband_mixing = max_inter
    if (max_inter >= 1.0e-4_dp * delta_0) then
      local_stat = 4
      write(local_msg, '(A,ES14.6,A,ES14.6)') 'build_projected_pairing: interband mixing ', &
        max_inter, ' exceeds tolerance ', 1.0e-4_dp * delta_0
      goto 999
    end if

    ! Update active module-level basis
    active_mode_projection_basis%delta_mode = basis%delta_mode
    active_mode_projection_basis%pairing_antisym_residual = basis%pairing_antisym_residual
    active_mode_projection_basis%max_interband_mixing = basis%max_interband_mixing

999 continue
    if (present(err_stat)) then
      err_stat = local_stat
      if (present(err_msg)) err_msg = trim(local_msg)
    else if (local_stat /= 0) then
      error stop trim(local_msg)
    end if
  end subroutine build_projected_pairing

  ! ====================================================================
  ! Assemble dense Nambu BdG Hamiltonian of dimension 2*dim_m x 2*dim_m (4M x 4M)
  ! H_BdG = [ H_e(+kz)         Delta_mode         ]
  !         [ Delta_mode^dag   -conjg(H_tot(-kz)) + mu*I ]
  ! Canonical hole block per ADR 0007 Layer D.
  ! ====================================================================
  subroutine assemble_bulk_bdg_hamiltonian(basis, cw_cfg, kz, Bx, H_bdg, trace_res)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: kz, Bx
    complex(kind=dp), intent(out) :: H_bdg(:,:)
    real(kind=dp), intent(out), optional :: trace_res

    integer :: dim_m, dim_bdg, i
    real(kind=dp) :: mu
    complex(kind=dp), allocatable :: H_norm_plus(:,:), H_norm_minus(:,:)
    complex(kind=dp), allocatable :: H_R_plus(:,:), H_R_minus(:,:)
    complex(kind=dp), allocatable :: H_Z(:,:)
    complex(kind=dp), allocatable :: H_e(:,:), H_h(:,:)
    complex(kind=dp) :: tr

    dim_m = 2 * basis%num_modes
    dim_bdg = 2 * dim_m

    allocate(H_norm_plus(dim_m, dim_m), H_norm_minus(dim_m, dim_m))
    allocate(H_R_plus(dim_m, dim_m), H_R_minus(dim_m, dim_m))
    allocate(H_Z(dim_m, dim_m))
    allocate(H_e(dim_m, dim_m), H_h(dim_m, dim_m))

    ! mu = E_cb1 + delta_mu
    mu = basis%e_cb1 + cw_cfg%chemical_potential_offset * 1.0e-3_dp

    ! 1. Electron block: H_e(+kz) = H_norm(+kz) + H_R(+kz) + H_Z(Bx) - mu * I
    call compute_projected_normal_hamiltonian(basis, kz, H_norm_plus)
    call compute_mode_rashba_hamiltonian(basis, cw_cfg, kz, H_R_plus)
    call compute_mode_zeeman_hamiltonian(basis, cw_cfg, Bx, H_Z)
    H_e = H_norm_plus + H_R_plus + H_Z
    do i = 1, dim_m
      H_e(i, i) = H_e(i, i) - cmplx(mu, 0.0_dp, kind=dp)
    end do

    ! 2. Canonical hole block: -conjg(H_tot(-kz)) + mu * I
    call compute_projected_normal_hamiltonian(basis, -kz, H_norm_minus)
    call compute_mode_rashba_hamiltonian(basis, cw_cfg, -kz, H_R_minus)
    H_h = -(H_norm_minus + H_R_minus + H_Z)
    H_h = conjg(H_h)
    do i = 1, dim_m
      H_h(i, i) = H_h(i, i) + cmplx(mu, 0.0_dp, kind=dp)
    end do

    ! 3. Assemble Nambu blocks
    H_bdg(1:dim_m, 1:dim_m) = H_e
    H_bdg(1:dim_m, dim_m+1:dim_bdg) = basis%delta_mode
    H_bdg(dim_m+1:dim_bdg, 1:dim_m) = conjg(transpose(basis%delta_mode))
    H_bdg(dim_m+1:dim_bdg, dim_m+1:dim_bdg) = H_h

    ! 4. Trace check
    tr = cmplx(0.0_dp, 0.0_dp, kind=dp)
    do i = 1, dim_bdg
      tr = tr + H_bdg(i, i)
    end do
    if (present(trace_res)) trace_res = abs(tr)

    deallocate(H_norm_plus, H_norm_minus, H_R_plus, H_R_minus, H_Z, H_e, H_h)
  end subroutine assemble_bulk_bdg_hamiltonian

  ! ====================================================================
  ! Pointwise dense LAPACK zheev solve across kz grid with dual gap tracking
  ! and cross-momenta PHS symmetry residual evaluation
  ! ====================================================================
  subroutine solve_bulk_bdg_dispersion(basis, cw_cfg, Bx, kz_grid, evals_out, &
                                       e_gap_gamma, e_bulk_min, kz_star, phs_res)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: Bx
    real(kind=dp), intent(in) :: kz_grid(:)
    real(kind=dp), intent(out) :: evals_out(:,:)
    real(kind=dp), intent(out), optional :: e_gap_gamma
    real(kind=dp), intent(out), optional :: e_bulk_min
    real(kind=dp), intent(out), optional :: kz_star
    real(kind=dp), intent(out), optional :: phs_res

    integer :: nkz, dim_m, dim_bdg, k, k_rev, n, info, min_k_idx
    real(kind=dp) :: min_gap, cur_gap, max_phs
    complex(kind=dp), allocatable :: H_bdg(:,:), work(:)
    real(kind=dp), allocatable :: rwork(:), evals_k(:)

    nkz = size(kz_grid)
    dim_m = 2 * basis%num_modes
    dim_bdg = 2 * dim_m

    allocate(H_bdg(dim_bdg, dim_bdg), evals_k(dim_bdg))
    allocate(work(max(1, 2 * dim_bdg - 1)), rwork(max(1, 3 * dim_bdg - 2)))

    min_gap = 1.0e30_dp
    min_k_idx = 1
    max_phs = 0.0_dp

    do k = 1, nkz
      call assemble_bulk_bdg_hamiltonian(basis, cw_cfg, kz_grid(k), Bx, H_bdg)
      call zheev('N', 'U', dim_bdg, H_bdg, dim_bdg, evals_k, work, 2 * dim_bdg - 1, rwork, info)
      if (info /= 0) error stop 'solve_bulk_bdg_dispersion: zheev failed'
      evals_out(k, :) = evals_k(:)

      ! Quasiparticle excitation gap across zero: E_{dim_m+1} - E_{dim_m}
      cur_gap = evals_k(dim_m + 1) - evals_k(dim_m)
      if (cur_gap < min_gap) then
        min_gap = cur_gap
        min_k_idx = k
      end if
    end do

    ! Cross-momenta PHS check: |E_n(kz) + E_{dim_bdg-n+1}(-kz)| < 1.0e-12 eV
    do k = 1, nkz
      k_rev = nkz - k + 1
      if (abs(kz_grid(k) + kz_grid(k_rev)) < 1.0e-10_dp) then
        do n = 1, dim_bdg
          max_phs = max(max_phs, abs(evals_out(k, n) + evals_out(k_rev, dim_bdg - n + 1)))
        end do
      end if
    end do

    if (present(phs_res)) phs_res = max_phs

    if (present(e_gap_gamma)) then
      call assemble_bulk_bdg_hamiltonian(basis, cw_cfg, 0.0_dp, Bx, H_bdg)
      call zheev('N', 'U', dim_bdg, H_bdg, dim_bdg, evals_k, work, 2 * dim_bdg - 1, rwork, info)
      e_gap_gamma = evals_k(dim_m + 1) - evals_k(dim_m)
    end if

    if (present(e_bulk_min)) e_bulk_min = min_gap
    if (present(kz_star)) kz_star = abs(kz_grid(min_k_idx))

    deallocate(H_bdg, evals_k, work, rwork)
  end subroutine solve_bulk_bdg_dispersion

  ! ====================================================================
  ! Emit output/bulk_bdg_dispersion.dat
  ! ====================================================================
  subroutine write_bulk_bdg_dispersion_file(filename, kz_grid, evals_out, cw_cfg)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: kz_grid(:)
    real(kind=dp), intent(in) :: evals_out(:,:)
    type(controlled_wire_config_t), intent(in) :: cw_cfg

    integer :: u, i, j, nkz, n_evals, io_stat
    character(len=256) :: dir_name

    nkz = size(kz_grid)
    n_evals = size(evals_out, 2)

    ! Fail closed on empty, NaN or Inf
    if (nkz == 0 .or. n_evals == 0) error stop 'write_bulk_bdg_dispersion_file: empty data'
    do i = 1, nkz
      if (kz_grid(i) /= kz_grid(i)) error stop 'write_bulk_bdg_dispersion_file: NaN in kz_grid'
      do j = 1, n_evals
        if (evals_out(i, j) /= evals_out(i, j)) error stop 'write_bulk_bdg_dispersion_file: NaN in evals_out'
      end do
    end do

    dir_name = 'output'
    call execute_command_line('mkdir -p '//trim(dir_name), exitstat=io_stat)

    open(newunit=u, file=trim(filename), status='replace', action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'write_bulk_bdg_dispersion_file: failed to open file'

    write(u, '(A)') '# Bulk BdG Dispersion'
    write(u, '(A,F10.4,A,F10.4,A,F10.4,A,F10.4)') '# Parameters: Delta0_meV=', cw_cfg%delta_zero, &
      ' mu_offset_meV=', cw_cfg%chemical_potential_offset, &
      ' alpha_R_eVA=', cw_cfg%alpha_rashba, ' g_star=', cw_cfg%g_star
    write(u, '(A,I0,A,I0)') '# Points: nkz=', nkz, ' nbands=', n_evals
    write(u, '(A)') '# Columns: kz (1/Angstrom)  E_1  E_2  ...  E_N (eV)'

    do i = 1, nkz
      write(u, '(ES18.10E2)', advance='no') kz_grid(i)
      do j = 1, n_evals
        write(u, '(1X,ES18.10E2)', advance='no') evals_out(i, j)
      end do
      write(u, *)
    end do

    close(u)
  end subroutine write_bulk_bdg_dispersion_file

  ! ====================================================================
  ! Emit output/bulk_bdg_spectral.dat: kz  E  A(kz, E)
  ! ====================================================================
  subroutine write_bulk_bdg_spectral_file(filename, kz_grid, evals_out, cw_cfg, &
                                          e_min, e_max, de, eta)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: kz_grid(:)
    real(kind=dp), intent(in) :: evals_out(:,:)
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in), optional :: e_min, e_max, de, eta

    integer :: u, i, j, ie, nkz, n_evals, ne, io_stat
    real(kind=dp) :: emin, emax, d_e, eta_val, e_val, a_weight, pi_val, diff, lorentzian
    character(len=256) :: dir_name

    nkz = size(kz_grid)
    n_evals = size(evals_out, 2)

    emin = -0.002_dp
    if (present(e_min)) emin = e_min
    emax = 0.002_dp
    if (present(e_max)) emax = e_max
    d_e = 0.0001_dp
    if (present(de)) d_e = de
    eta_val = 0.00005_dp
    if (present(eta)) eta_val = eta

    if (eta_val <= 0.0_dp) error stop 'write_bulk_bdg_spectral_file: eta must be positive'
    if (d_e <= 0.0_dp .or. emax <= emin) error stop 'write_bulk_bdg_spectral_file: invalid energy grid'

    ne = int((emax - emin) / d_e) + 1
    pi_val = 3.14159265358979323846_dp

    dir_name = 'output'
    call execute_command_line('mkdir -p '//trim(dir_name), exitstat=io_stat)

    open(newunit=u, file=trim(filename), status='replace', action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'write_bulk_bdg_spectral_file: failed to open file'

    write(u, '(A)') '# Bulk BdG Spectral Function A(kz, E)'
    write(u, '(A,F10.4,A,F10.4,A,ES12.4)') '# Parameters: Delta0_meV=', cw_cfg%delta_zero, &
      ' mu_offset_meV=', cw_cfg%chemical_potential_offset, ' eta_eV=', eta_val
    write(u, '(A)') '# Columns: kz (1/Angstrom)    E (eV)    A(kz,E) (1/eV)'

    do i = 1, nkz
      do ie = 1, ne
        e_val = emin + real(ie - 1, dp) * d_e
        a_weight = 0.0_dp
        do j = 1, n_evals
          diff = e_val - evals_out(i, j)
          lorentzian = (1.0_dp / pi_val) * (eta_val / (diff**2 + eta_val**2))
          a_weight = a_weight + lorentzian
        end do
        write(u, '(ES18.10E2,1X,ES18.10E2,1X,ES18.10E2)') kz_grid(i), e_val, a_weight
      end do
    end do

    close(u)
  end subroutine write_bulk_bdg_spectral_file

  ! ====================================================================
  ! Unitary transformation from block Nambu basis [c, c^\dagger]^T to
  ! canonical Majorana basis \gamma: H_Maj = U^\dagger H_BdG U.
  ! U = 1/sqrt(2) * [ I,  i*I ]
  !                 [ I, -i*I ]
  ! At TRIM (kz = 0, pi/az), H_Maj is purely imaginary and Hermitian,
  ! giving real skew-symmetric matrix A = Im(H_Maj) = -i * H_Maj.
  ! ====================================================================
  subroutine transform_to_majorana_basis(H_bdg, H_maj, A_maj)
    complex(kind=dp), intent(in) :: H_bdg(:,:)
    complex(kind=dp), intent(out) :: H_maj(:,:)
    real(kind=dp), intent(out) :: A_maj(:,:)

    integer :: dim_bdg, dim_m, i, j
    complex(kind=dp), allocatable :: U(:,:), HU(:,:)
    real(kind=dp), parameter :: inv_sqrt2 = 0.70710678118654752440_dp

    dim_bdg = size(H_bdg, 1)
    dim_m = dim_bdg / 2

    allocate(U(dim_bdg, dim_bdg), HU(dim_bdg, dim_bdg))
    U = cmplx(0.0_dp, 0.0_dp, kind=dp)

    do i = 1, dim_m
      U(i, i)                 = cmplx(inv_sqrt2, 0.0_dp, kind=dp)
      U(i, dim_m + i)         = cmplx(0.0_dp, inv_sqrt2, kind=dp)
      U(dim_m + i, i)         = cmplx(inv_sqrt2, 0.0_dp, kind=dp)
      U(dim_m + i, dim_m + i) = cmplx(0.0_dp, -inv_sqrt2, kind=dp)
    end do

    ! HU = H_bdg * U
    HU = matmul(H_bdg, U)

    ! H_maj = U^\dagger * HU
    H_maj = matmul(conjg(transpose(U)), HU)

    ! A_maj = Im(H_maj)
    do j = 1, dim_bdg
      do i = 1, dim_bdg
        A_maj(i, j) = aimag(H_maj(i, j))
      end do
    end do

    ! Enforce exact skew-symmetry: A = 0.5 * (A - A^T)
    do j = 1, dim_bdg
      do i = 1, dim_bdg
        if (i == j) then
          A_maj(i, j) = 0.0_dp
        else if (i < j) then
          A_maj(i, j) = 0.5_dp * (A_maj(i, j) - A_maj(j, i))
          A_maj(j, i) = -A_maj(i, j)
        end if
      end do
    end do

    deallocate(U, HU)
  end subroutine transform_to_majorana_basis

  ! ====================================================================
  ! Direct block construction of skew-symmetric Majorana matrix A:
  ! A = [  Im(H_e + Delta)    Re(H_e - Delta) ]
  !     [ -Re(H_e + Delta)    Im(H_e - Delta) ]
  ! Satisfies A^T = -A identically.
  ! ====================================================================
  subroutine construct_skew_majorana_matrix(H_e, Delta, A_maj)
    complex(kind=dp), intent(in) :: H_e(:,:)
    complex(kind=dp), intent(in) :: Delta(:,:)
    real(kind=dp), intent(out) :: A_maj(:,:)

    integer :: dim_m, i, j
    dim_m = size(H_e, 1)

    do j = 1, dim_m
      do i = 1, dim_m
        A_maj(i, j)                 =  aimag(H_e(i, j) + Delta(i, j))
        A_maj(i, dim_m + j)         =   real(H_e(i, j) - Delta(i, j), dp)
        A_maj(dim_m + i, j)         =  -real(H_e(i, j) + Delta(i, j), dp)
        A_maj(dim_m + i, dim_m + j) =  aimag(H_e(i, j) - Delta(i, j))
      end do
    end do

    do j = 1, 2 * dim_m
      do i = 1, 2 * dim_m
        if (i == j) then
          A_maj(i, j) = 0.0_dp
        else if (i < j) then
          A_maj(i, j) = 0.5_dp * (A_maj(i, j) - A_maj(j, i))
          A_maj(j, i) = -A_maj(i, j)
        end if
      end do
    end do
  end subroutine construct_skew_majorana_matrix

  ! ====================================================================
  ! Evaluate class-D topological invariant M = sgn[Pf(A(0)) * Pf(A(pi/az))]
  ! in {-1, +1} using skew-symmetric Majorana transformation and Laplace /
  ! Parlett-Reid Pfaffian evaluation from math/pfaffian.f90.
  ! ====================================================================
  function compute_class_d_pfaffian(basis, cw_cfg, Bx, pf_0_out, pf_pi_out) result(m_inv)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: Bx
    real(kind=dp), intent(out), optional :: pf_0_out, pf_pi_out
    integer :: m_inv

    integer :: dim_m, dim_bdg, i
    real(kind=dp) :: mu, pf_0, pf_pi, az
    complex(kind=dp), allocatable :: H_e_0(:,:), H_e_pi(:,:), H_Z(:,:)
    real(kind=dp), allocatable :: A_0(:,:), A_pi(:,:)

    dim_m = 2 * basis%num_modes
    dim_bdg = 2 * dim_m
    az = cw_cfg%a_z

    allocate(H_e_0(dim_m, dim_m), H_e_pi(dim_m, dim_m), H_Z(dim_m, dim_m))
    allocate(A_0(dim_bdg, dim_bdg), A_pi(dim_bdg, dim_bdg))

    mu = basis%e_cb1 + cw_cfg%chemical_potential_offset * 1.0e-3_dp

    ! 1. Endpoint kz = 0
    call compute_mode_zeeman_hamiltonian(basis, cw_cfg, Bx, H_Z)
    H_e_0 = basis%m0 + H_Z
    do i = 1, dim_m
      H_e_0(i, i) = H_e_0(i, i) - cmplx(mu, 0.0_dp, kind=dp)
    end do
    call construct_skew_majorana_matrix(H_e_0, basis%delta_mode, A_0)
    pf_0 = real_pfaffian(A_0)

    ! 2. Endpoint kz = pi / az (regularized 1D tight-binding zone edge)
    ! E_kin(pi/az) = 2*M2/az^2 * (1 - cos(pi)) = 4*M2/az^2.
    ! Rashba is alpha_R * sin(pi)/az = 0.
    H_e_pi = basis%m0 + (4.0_dp / (az**2)) * basis%m2 + H_Z
    do i = 1, dim_m
      H_e_pi(i, i) = H_e_pi(i, i) - cmplx(mu, 0.0_dp, kind=dp)
    end do
    call construct_skew_majorana_matrix(H_e_pi, basis%delta_mode, A_pi)
    pf_pi = real_pfaffian(A_pi)

    if (present(pf_0_out)) pf_0_out = pf_0
    if (present(pf_pi_out)) pf_pi_out = pf_pi

    ! Sign of product Pf(0) * Pf(pi/az)
    if (abs(pf_0) < 1.0e-12_dp) then
      m_inv = 0  ! Critical gap closure point
    else if (pf_0 * pf_pi > 0.0_dp) then
      m_inv = 1   ! Trivial phase
    else
      m_inv = -1  ! Topological phase
    end if

    deallocate(H_e_0, H_e_pi, H_Z, A_0, A_pi)
  end function compute_class_d_pfaffian

  ! ====================================================================
  ! Perform transverse magnetic field sweep Bx in [Bx_start, Bx_end],
  ! tracking Gamma gap E_gap(0), global minigap E_bulk,min, minimizing
  ! momentum kz_star, and class-D Pfaffian invariant M.
  ! Emits output/bulk_bdg_minigap_sweep.dat.
  ! ====================================================================
  subroutine sweep_bulk_bdg_minigap(basis, cw_cfg, filename, b_start, b_end, n_b, nkz, &
                                    b_arr, egap0_arr, emin_arr, kzstar_arr, m_arr)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    character(len=*), intent(in), optional :: filename
    real(kind=dp), intent(in), optional :: b_start, b_end
    integer, intent(in), optional :: n_b, nkz
    real(kind=dp), intent(out), optional :: b_arr(:), egap0_arr(:), emin_arr(:), kzstar_arr(:)
    integer, intent(out), optional :: m_arr(:)

    integer :: nb, nk, ib, ik, dim_m, dim_bdg, u, io_stat, m_val
    real(kind=dp) :: bs, be, b_cur, d_b, d_k, gap_0, min_gap, cur_gap, kz_star, mu_ev
    character(len=256) :: out_file, dir_name
    character(len=32) :: phase_label
    real(kind=dp), allocatable :: kz_grid(:), evals_k(:), evals_0(:), rwork(:)
    complex(kind=dp), allocatable :: H_bdg(:,:), work(:)

    out_file = 'output/bulk_bdg_minigap_sweep.dat'
    if (present(filename)) out_file = trim(filename)

    bs = cw_cfg%b_x_start
    if (present(b_start)) bs = b_start
    be = cw_cfg%b_x_end
    if (present(b_end)) be = b_end
    nb = cw_cfg%b_x_points
    if (present(n_b)) nb = n_b
    nk = 41
    if (present(nkz)) nk = nkz

    dim_m = 2 * basis%num_modes
    dim_bdg = 2 * dim_m
    mu_ev = basis%e_cb1 + cw_cfg%chemical_potential_offset * 1.0e-3_dp

    allocate(kz_grid(nk), evals_k(dim_bdg), evals_0(dim_bdg))
    allocate(H_bdg(dim_bdg, dim_bdg))
    allocate(work(max(1, 2 * dim_bdg - 1)), rwork(max(1, 3 * dim_bdg - 2)))

    ! Grid on [0, 0.03] 1/Angstrom (non-negative kz sufficient by PHS symmetry)
    d_k = 0.03_dp / real(max(1, nk - 1), dp)
    do ik = 1, nk
      kz_grid(ik) = real(ik - 1, dp) * d_k
    end do

    dir_name = 'output'
    call execute_command_line('mkdir -p '//trim(dir_name), exitstat=io_stat)

    open(newunit=u, file=trim(out_file), status='replace', action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'sweep_bulk_bdg_minigap: failed to open output file'

    write(u, '(A)') '# Bulk BdG Minigap Sweep'
    write(u, '(A,F10.4,A,F10.4,A,F10.4,A,F10.4)') '# Parameters: Delta0_meV=', cw_cfg%delta_zero, &
      ' mu_offset_meV=', cw_cfg%chemical_potential_offset, &
      ' alpha_R_eVA=', cw_cfg%alpha_rashba, ' g_star=', cw_cfg%g_star
    write(u, '(A)') '# Columns: B_T  mu_eV  E_gap_k0_eV  E_bulk_min_eV  kz_star_invA  M_inv  phase_label'

    d_b = (be - bs) / real(max(1, nb - 1), dp)

    do ib = 1, nb
      b_cur = bs + real(ib - 1, dp) * d_b

      ! 1. Gamma-point gap
      call assemble_bulk_bdg_hamiltonian(basis, cw_cfg, 0.0_dp, b_cur, H_bdg)
      call zheev('N', 'U', dim_bdg, H_bdg, dim_bdg, evals_0, work, 2 * dim_bdg - 1, rwork, io_stat)
      gap_0 = evals_0(dim_m + 1) - evals_0(dim_m)

      ! 2. Global minigap across kz
      min_gap = gap_0
      kz_star = 0.0_dp
      do ik = 1, nk
        call assemble_bulk_bdg_hamiltonian(basis, cw_cfg, kz_grid(ik), b_cur, H_bdg)
        call zheev('N', 'U', dim_bdg, H_bdg, dim_bdg, evals_k, work, 2 * dim_bdg - 1, rwork, io_stat)
        cur_gap = evals_k(dim_m + 1) - evals_k(dim_m)
        if (cur_gap < min_gap) then
          min_gap = cur_gap
          kz_star = kz_grid(ik)
        end if
      end do

      ! 3. Class-D topological invariant
      m_val = compute_class_d_pfaffian(basis, cw_cfg, b_cur)

      if (m_val == 1) then
        phase_label = 'trivial'
      else if (m_val == -1) then
        phase_label = 'topological'
      else
        phase_label = 'critical'
      end if

      write(u, '(5(1X,ES18.10E2),3X,I3,3X,A)') b_cur, mu_ev, gap_0, min_gap, kz_star, m_val, trim(phase_label)

      if (present(b_arr)) b_arr(ib) = b_cur
      if (present(egap0_arr)) egap0_arr(ib) = gap_0
      if (present(emin_arr)) emin_arr(ib) = min_gap
      if (present(kzstar_arr)) kzstar_arr(ib) = kz_star
      if (present(m_arr)) m_arr(ib) = m_val
    end do

    close(u)
    deallocate(kz_grid, evals_k, evals_0, H_bdg, work, rwork)
  end subroutine sweep_bulk_bdg_minigap

  ! ====================================================================
  ! Resolve the finite longitudinal grid from the declared geometry.
  ! Explicit n_z_in/a_z_in values are test-sized fixture overrides; when
  ! omitted, the configured length and pitch determine an integral site count.
  ! ====================================================================
  subroutine resolve_finite_wire_grid(cw_cfg, n_z_in, a_z_in, n_z_out, a_z_out)
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    integer, intent(in), optional :: n_z_in
    real(kind=dp), intent(in), optional :: a_z_in
    integer, intent(out) :: n_z_out
    real(kind=dp), intent(out) :: a_z_out

    real(kind=dp) :: ratio, tol

    if (present(a_z_in)) then
      a_z_out = a_z_in
    else
      a_z_out = cw_cfg%a_z
    end if
    if (a_z_out <= 0.0_dp) error stop 'resolve_finite_wire_grid: a_z must be positive'

    if (present(n_z_in)) then
      if (n_z_in < 1) error stop 'resolve_finite_wire_grid: n_z must be positive'
      n_z_out = n_z_in
      return
    end if

    if (cw_cfg%length_z <= 0.0_dp) then
      error stop 'resolve_finite_wire_grid: length_z must be positive'
    end if

    ratio = cw_cfg%length_z / a_z_out
    n_z_out = nint(ratio)
    tol = 1.0e-10_dp * max(1.0_dp, abs(ratio))
    if (n_z_out < 1 .or. abs(ratio - real(n_z_out, dp)) > tol) then
      error stop 'resolve_finite_wire_grid: length_z / a_z must be an integral site count'
    end if
  end subroutine resolve_finite_wire_grid

  ! Canonicalize the remaining +/- gauge of a self-conjugate Nambu vector.
  ! Only a real sign is applied, so Xi*gamma=gamma remains exact.
  subroutine canonicalize_majorana_sign(gamma, dim_m)
    complex(kind=dp), intent(inout) :: gamma(:)
    integer, intent(in) :: dim_m

    integer :: dim_bdg, n_z, j, k, idx
    real(kind=dp) :: pivot, pivot_abs, value

    if (dim_m <= 0 .or. mod(size(gamma), 2 * dim_m) /= 0) then
      error stop 'canonicalize_majorana_sign: inconsistent Nambu dimensions'
    end if

    dim_bdg = 2 * dim_m
    n_z = size(gamma) / dim_bdg
    pivot = 0.0_dp
    pivot_abs = -1.0_dp
    do j = 0, n_z - 1
      do k = 0, dim_m - 1
        idx = j * dim_bdg + k + 1
        value = real(gamma(idx), dp)
        if (abs(value) > pivot_abs) then
          pivot_abs = abs(value)
          pivot = value
        end if
        value = aimag(gamma(idx))
        if (abs(value) > pivot_abs) then
          pivot_abs = abs(value)
          pivot = value
        end if
      end do
    end do

    if (pivot < 0.0_dp) gamma = -gamma
  end subroutine canonicalize_majorana_sign

  ! Signed local particle-hole polarization for Xi = tau_x K.  In the
  ! canonical Nambu basis, the local overlap is proportional to sum(u*v);
  ! do not insert a separate spin or pairing phase.  The solver fixes the
  ! remaining Majorana gauge before calling this routine.
  pure subroutine compute_signed_majorana_polarization(gamma, n_sites, p_m, half_pol, pairing_mode)
    complex(kind=dp), intent(in) :: gamma(:)
    integer, intent(in) :: n_sites
    real(kind=dp), intent(out) :: p_m(:), half_pol
    complex(kind=dp), intent(in), optional :: pairing_mode(:,:)

    integer :: dim_bdg, dim_m, j, m, first_half
    real(kind=dp) :: density, half_density
    complex(kind=dp) :: coherence, half_coherence

    if (n_sites < 1 .or. size(p_m) /= n_sites .or. mod(size(gamma), 2 * n_sites) /= 0) then
      error stop 'compute_signed_majorana_polarization: inconsistent dimensions'
    end if
    dim_bdg = size(gamma) / n_sites
    if (mod(dim_bdg, 4) /= 0) error stop 'compute_signed_majorana_polarization: expected spinful Nambu blocks'
    dim_m = dim_bdg / 2
    if (present(pairing_mode)) then
      if (size(pairing_mode, 1) /= dim_m .or. size(pairing_mode, 2) /= dim_m) then
        error stop 'compute_signed_majorana_polarization: inconsistent pairing dimensions'
      end if
    end if
    p_m = 0.0_dp
    half_coherence = cmplx(0.0_dp, 0.0_dp, kind=dp)
    half_density = 0.0_dp
    first_half = max(1, n_sites / 2)
    do j = 1, n_sites
      coherence = cmplx(0.0_dp, 0.0_dp, kind=dp)
      density = 0.0_dp
      do m = 1, dim_m
        coherence = coherence + gamma((j - 1) * dim_bdg + m) * &
                    gamma((j - 1) * dim_bdg + dim_m + m)
        density = density + abs(gamma((j - 1) * dim_bdg + m))**2 + &
                  abs(gamma((j - 1) * dim_bdg + dim_m + m))**2
      end do
      if (density > 0.0_dp) p_m(j) = 2.0_dp * real(coherence, dp) / density
      if (j <= first_half) then
        half_coherence = half_coherence + coherence
        half_density = half_density + density
      end if
    end do
    if (half_density > 0.0_dp) then
      half_pol = 2.0_dp * real(half_coherence, dp) / half_density
    else
      half_pol = 0.0_dp
    end if
  end subroutine compute_signed_majorana_polarization

  ! State-level residual for Xi = tau_x K in the finite-wire layout.
  pure real(kind=dp) function compute_finite_wire_xi_residual(gamma, dim_m) result(residual)
    complex(kind=dp), intent(in) :: gamma(:)
    integer, intent(in) :: dim_m
    integer :: dim_bdg, n_z, j, m, first

    if (dim_m < 1 .or. mod(size(gamma), 2 * dim_m) /= 0) then
      error stop 'compute_finite_wire_xi_residual: inconsistent Nambu dimensions'
    end if
    dim_bdg = 2 * dim_m
    n_z = size(gamma) / dim_bdg
    residual = 0.0_dp
    do j = 0, n_z - 1
      first = j * dim_bdg
      do m = 1, dim_m
        residual = max(residual, abs(conjg(gamma(first + dim_m + m)) - gamma(first + m)))
        residual = max(residual, abs(conjg(gamma(first + m)) - gamma(first + dim_m + m)))
      end do
    end do
  end function compute_finite_wire_xi_residual

  ! Require at least two turning points and a monotonically decreasing set of
  ! local maxima.  This is a small bounded witness for damped oscillations,
  ! not a model fit or a substitute for a resolved length sweep.
  pure subroutine check_damped_oscillatory_splitting(lengths, splitting, turns, ok)
    real(kind=dp), intent(in) :: lengths(:), splitting(:)
    integer, intent(out) :: turns
    logical, intent(out) :: ok
    integer :: i, sign_now, sign_prev, peak_count
    real(kind=dp) :: previous_peak

    turns = 0
    ok = .false.
    if (size(lengths) /= size(splitting) .or. size(lengths) < 5) return
    if (.not. all(ieee_is_finite(lengths)) .or. .not. all(ieee_is_finite(splitting))) return
    if (any(splitting < 0.0_dp)) return
    do i = 2, size(lengths)
      if (lengths(i) <= lengths(i - 1)) return
    end do
    sign_prev = 0
    peak_count = 0
    previous_peak = huge(1.0_dp)
    do i = 2, size(splitting) - 1
      sign_now = 0
      if (splitting(i) > splitting(i - 1)) sign_now = 1
      if (splitting(i) < splitting(i - 1)) sign_now = -1
      if (sign_now /= 0) then
        if (sign_prev /= 0 .and. sign_now /= sign_prev) turns = turns + 1
        sign_prev = sign_now
      end if
      if (splitting(i) > splitting(i - 1) .and. splitting(i) > splitting(i + 1)) then
        peak_count = peak_count + 1
        if (splitting(i) >= previous_peak) return
        previous_peak = splitting(i)
      end if
    end do
    ok = turns >= 2 .and. peak_count >= 2 .and. splitting(size(splitting)) < splitting(1)
  end subroutine check_damped_oscillatory_splitting

  ! ====================================================================
  ! Assemble finite-wire block-tridiagonal BdG Hamiltonian under OBC
  ! Dimension: N_wire x N_wire where N_wire = n_z * 2 * dim_m
  ! Onsite block T0: (dim_bdg x dim_bdg)
  ! Hopping block T1: (dim_bdg x dim_bdg)
  ! ====================================================================
  subroutine assemble_finite_wire_hamiltonian(basis, cw_cfg, Bx, H_wire, n_z_in, a_z_in, &
                                              hermiticity_res, phs_res)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: Bx
    complex(kind=dp), allocatable, intent(out) :: H_wire(:,:)
    integer, intent(in), optional :: n_z_in
    real(kind=dp), intent(in), optional :: a_z_in
    real(kind=dp), intent(out), optional :: hermiticity_res, phs_res

    integer :: n_z, dim_m, dim_bdg, n_wire, j, r1, r2, c1, c2, m
    real(kind=dp) :: a_z, mu, max_herm, max_phs
    complex(kind=dp), allocatable :: T0(:,:), T1(:,:), T0_e(:,:), T0_h(:,:)
    complex(kind=dp), allocatable :: te(:,:), th(:,:), HZ(:,:), blk(:,:), cblk(:,:)

    call resolve_finite_wire_grid(cw_cfg, n_z_in=n_z_in, a_z_in=a_z_in, &
                                  n_z_out=n_z, a_z_out=a_z)

    dim_m = 2 * basis%num_modes
    dim_bdg = 2 * dim_m
    n_wire = n_z * dim_bdg

    allocate(H_wire(n_wire, n_wire), T0(dim_bdg, dim_bdg), T1(dim_bdg, dim_bdg))
    allocate(T0_e(dim_m, dim_m), T0_h(dim_m, dim_m), te(dim_m, dim_m), th(dim_m, dim_m), HZ(dim_m, dim_m))

    H_wire = cmplx(0.0_dp, 0.0_dp, kind=dp)
    T0 = cmplx(0.0_dp, 0.0_dp, kind=dp)
    T1 = cmplx(0.0_dp, 0.0_dp, kind=dp)

    mu = basis%e_cb1 + cw_cfg%chemical_potential_offset * 1.0e-3_dp
    call compute_mode_zeeman_hamiltonian(basis, cw_cfg, Bx, HZ)

    ! Onsite electron block: T0_e = M0 + (2 / a_z^2) * M2 + HZ - mu * I
    T0_e = basis%m0 + (2.0_dp / (a_z**2)) * basis%m2 + HZ
    do m = 1, dim_m
      T0_e(m, m) = T0_e(m, m) - cmplx(mu, 0.0_dp, kind=dp)
    end do
    ! Canonical hole block: -conjg(T0_e)
    T0_h = -conjg(T0_e)

    ! Assemble T0
    T0(1:dim_m, 1:dim_m) = T0_e
    T0(1:dim_m, dim_m+1:dim_bdg) = basis%delta_mode
    T0(dim_m+1:dim_bdg, 1:dim_m) = conjg(transpose(basis%delta_mode))
    T0(dim_m+1:dim_bdg, dim_m+1:dim_bdg) = T0_h

    ! Hopping block: te = -(1 / a_z^2) * M2 + (i / 2*a_z) * M1 + T1_R
    te = -(1.0_dp / (a_z**2)) * basis%m2
    if (allocated(basis%m1)) then
      te = te + cmplx(0.0_dp, 0.5_dp / a_z, kind=dp) * basis%m1
    end if
    do m = 1, basis%num_modes
      te(2*m-1, 2*m) = te(2*m-1, 2*m) - cmplx(cw_cfg%alpha_rashba / (2.0_dp * a_z), 0.0_dp, kind=dp)
      te(2*m, 2*m-1) = te(2*m, 2*m-1) + cmplx(cw_cfg%alpha_rashba / (2.0_dp * a_z), 0.0_dp, kind=dp)
    end do
    th = -conjg(te)

    ! Assemble T1
    T1(1:dim_m, 1:dim_m) = te
    T1(dim_m+1:dim_bdg, dim_m+1:dim_bdg) = th

    ! Block tridiagonal insertion under OBC
    do j = 1, n_z
      r1 = (j-1)*dim_bdg + 1
      r2 = j*dim_bdg
      H_wire(r1:r2, r1:r2) = T0
      if (j < n_z) then
        c1 = j*dim_bdg + 1
        c2 = (j+1)*dim_bdg
        H_wire(r1:r2, c1:c2) = T1
        H_wire(c1:c2, r1:r2) = conjg(transpose(T1))
      end if
    end do

    ! Hermiticity check: ||H - H^dag||_inf
    if (present(hermiticity_res)) then
      max_herm = maxval(abs(H_wire - conjg(transpose(H_wire))))
      hermiticity_res = max_herm
    end if

    ! PHS check: C * H_wire * C^-1 = -H_wire where C = (tau_x \otimes I) K
    if (present(phs_res)) then
      allocate(blk(dim_bdg, dim_bdg), cblk(dim_bdg, dim_bdg))
      max_phs = 0.0_dp

      ! Check diagonal block T0
      blk = T0
      cblk(1:dim_m, 1:dim_m) = blk(dim_m+1:dim_bdg, dim_m+1:dim_bdg)
      cblk(1:dim_m, dim_m+1:dim_bdg) = blk(dim_m+1:dim_bdg, 1:dim_m)
      cblk(dim_m+1:dim_bdg, 1:dim_m) = blk(1:dim_m, dim_m+1:dim_bdg)
      cblk(dim_m+1:dim_bdg, dim_m+1:dim_bdg) = blk(1:dim_m, 1:dim_m)
      cblk = conjg(cblk)
      max_phs = max(max_phs, maxval(abs(blk + cblk)))

      ! Check hopping block T1
      blk = T1
      cblk(1:dim_m, 1:dim_m) = blk(dim_m+1:dim_bdg, dim_m+1:dim_bdg)
      cblk(1:dim_m, dim_m+1:dim_bdg) = blk(dim_m+1:dim_bdg, 1:dim_m)
      cblk(dim_m+1:dim_bdg, 1:dim_m) = blk(1:dim_m, dim_m+1:dim_bdg)
      cblk(dim_m+1:dim_bdg, dim_m+1:dim_bdg) = blk(1:dim_m, 1:dim_m)
      cblk = conjg(cblk)
      max_phs = max(max_phs, maxval(abs(blk + cblk)))

      phs_res = max_phs
      deallocate(blk, cblk)
    end if

    deallocate(T0, T1, T0_e, T0_h, te, th, HZ)
  end subroutine assemble_finite_wire_hamiltonian

  subroutine extract_finite_wire_blocks(basis,cw_cfg,bx,a_z,onsite,hopping)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(dp), intent(in) :: bx,a_z
    complex(dp), intent(out) :: onsite(:,:),hopping(:,:)
    complex(dp), allocatable :: h_two(:,:)
    real(dp) :: herm_res,phs_res
    integer :: dim
    dim=size(onsite,1)
    if(size(onsite,2)/=dim.or.size(hopping,1)/=dim.or.size(hopping,2)/=dim.or. &
       dim/=4*basis%num_modes) error stop 'extract_finite_wire_blocks: incompatible block dimensions'
    call assemble_finite_wire_hamiltonian(basis,cw_cfg,bx,h_two,n_z_in=2,a_z_in=a_z, &
      hermiticity_res=herm_res,phs_res=phs_res)
    if(.not.ieee_is_finite(herm_res).or.herm_res>1.0e-12_dp.or. &
       .not.ieee_is_finite(phs_res).or.phs_res>1.0e-12_dp) &
      error stop 'extract_finite_wire_blocks: two-site Hermiticity or PHS contract failed'
    if(maxval(abs(h_two(1:dim,1:dim)-h_two(dim+1:2*dim,dim+1:2*dim)))>1.0e-12_dp) &
      error stop 'extract_finite_wire_blocks: two-site Hamiltonian is not block constant'
    onsite=h_two(1:dim,1:dim)
    hopping=h_two(1:dim,dim+1:2*dim)
    deallocate(h_two)
  end subroutine extract_finite_wire_blocks

  ! FEAST returns only the certified symmetric energy window. Build its CSR
  ! matrix from the unchanged physical two-site blocks, then grow that window
  ! only when a converged native result contains too few valid levels.
  subroutine solve_finite_wire_feast(basis, cw_cfg, bx, n_z, a_z, required_positive, evals, vectors, neg, pos, isolation)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(dp), intent(in) :: bx, a_z
    integer, intent(in) :: n_z, required_positive
    real(dp), allocatable, intent(out) :: evals(:)
    complex(dp), allocatable, intent(out) :: vectors(:,:)
    integer, intent(out) :: neg, pos
    real(dp), intent(out) :: isolation
    complex(dp) :: onsite(4*basis%num_modes,4*basis%num_modes)
    complex(dp) :: hopping(4*basis%num_modes,4*basis%num_modes)
    type(csr_matrix) :: h_csr
    type(eigensolver_config) :: ecfg
    type(eigensolver_result) :: result
    class(eigensolver_base), allocatable :: solver
    integer :: dim, n_wire, status, attempt, previous_threads, m0, min_count, pair_status, m
    real(dp) :: bound, emin, emax, window, e_zero, solve_started
    character(len=8) :: diagnostics

    dim = 4*basis%num_modes
    n_wire = n_z*dim
    call extract_finite_wire_blocks(basis,cw_cfg,bx,a_z,onsite,hopping)
    call build_block_chain_csr(onsite,hopping,n_z,h_csr,status)
    if(status/=0) error stop 'solve_finite_wire_feast: failed to build block CSR'
    call auto_compute_energy_window(h_csr,emin,emax)
    bound=max(abs(emin),abs(emax))
    window=min(1.0e-5_dp,bound)
    ! For a zero-field request for many positive levels, the configured
    ! pairing scale is a numerical seed that avoided tiny empty windows in the
    ! measured gapped baseline. This is not a gap estimate or a
    ! certificate: FEAST count, residual, provenance and PHS gates still decide.
    if(required_positive>1.and.abs(bx)<=1.0e-12_dp) &
      window=min(bound,max(window,1.05_dp*cw_cfg%delta_zero*1.0e-3_dp))
    min_count=2*max(2,required_positive)
    ! Empty windows stay cheap; the FEAST workspace remembers any successful
    ! larger subspace if a later nonempty but insufficient window is widened.
    m0=min(n_wire,max(32,min_count))
    ecfg%method='FEAST'; ecfg%mode=EIGEN_MODE_ENERGY; ecfg%nev=0; ecfg%m0=m0
    solver=make_eigensolver(ecfg)
    if(trim(solver%backend_name())/='FEAST') error stop &
      'solve_finite_wire_feast: FEAST requested but native FEAST backend is unavailable'
    do attempt=1,16
      ecfg%emin=-window; ecfg%emax=window; ecfg%m0=m0
      solve_started=omp_get_wtime()
      previous_threads=mkl_set_num_threads_local(1)
      call solver%solve_sparse(h_csr,ecfg,result)
      status=mkl_set_num_threads_local(previous_threads)
      call get_environment_variable('CONTROLLED_FEAST_DIAGNOSTICS',diagnostics)
      if(trim(diagnostics)=='1') print '(A,I0,A,ES12.4,A,I0,A,I0,A,I0,A,F9.3)', &
        'CONTROLLED_FEAST attempt=',attempt,' window=',window,' returned=',result%nev_found, &
        ' m0=',result%m0_used,' info=',result%backend_info,' seconds=',omp_get_wtime()-solve_started
      if(result%nev_found==0.and.result%backend_info==1.and. &
         trim(result%diagnostic)=='FEAST backend failure: info=1') then
        pair_status=1
      else
        if(trim(result%backend_name)/='FEAST'.or.result%requested_mode/=EIGEN_MODE_ENERGY) &
          error stop 'solve_finite_wire_feast: FEAST returned wrong provenance'
        if(result%provenance/=EIGEN_PROVENANCE_ENERGY) &
          error stop 'solve_finite_wire_feast: FEAST returned wrong energy provenance'
        if(result%backend_info/=0.or..not.result%converged.or..not.result%selection_complete.or. &
           .not.result%numerically_certified.or.result%status_quality/=EIGEN_STATUS_CONVERGED) &
          error stop 'solve_finite_wire_feast: FEAST numerical/certification failure'
        m=result%nev_found
        if(result%returned_count/=m.or..not.allocated(result%eigenvalues).or. &
           .not.allocated(result%eigenvectors).or..not.allocated(result%global_indices)) &
          error stop 'solve_finite_wire_feast: FEAST returned inconsistent certified arrays'
        if(size(result%eigenvalues)/=m.or.size(result%eigenvectors,1)/=n_wire.or. &
           size(result%eigenvectors,2)/=m.or.size(result%global_indices)/=m.or.mod(m,2)/=0) &
          error stop 'solve_finite_wire_feast: FEAST returned malformed or non-PHS window cardinality'
        if(m>0) then
          if(any(.not.ieee_is_finite(result%eigenvalues)).or. &
             any(.not.ieee_is_finite(real(result%eigenvectors,dp))).or. &
             any(.not.ieee_is_finite(aimag(result%eigenvectors)))) &
            error stop 'solve_finite_wire_feast: FEAST returned non-finite eigenpairs'
          if(.not.ieee_is_finite(result%max_scaled_residual).or. &
             result%max_scaled_residual<0.0_dp.or.result%max_scaled_residual>EIGEN_RESIDUAL_TOL.or. &
             .not.ieee_is_finite(result%max_normalization_error).or. &
             result%max_normalization_error<0.0_dp.or.result%max_normalization_error>EIGEN_NUMERICAL_TOL.or. &
             .not.ieee_is_finite(result%max_orthogonality_error).or. &
             result%max_orthogonality_error<0.0_dp.or.result%max_orthogonality_error>EIGEN_NUMERICAL_TOL) &
            error stop 'solve_finite_wire_feast: FEAST numerical certificate metrics rejected'
          do status=1,m
            if(result%global_indices(status)/=result%returned_il+status-1) &
              error stop 'solve_finite_wire_feast: FEAST returned noncontiguous energy indices'
            if(status>1) then
              if(result%eigenvalues(status)<result%eigenvalues(status-1)) &
                error stop 'solve_finite_wire_feast: FEAST eigenvalues are not sorted'
            end if
            if(abs(result%eigenvalues(status)+result%eigenvalues(m+1-status))> &
               EIGEN_NUMERICAL_TOL*max(1.0_dp,abs(result%eigenvalues(status)), &
               abs(result%eigenvalues(m+1-status)))) &
              error stop 'solve_finite_wire_feast: FEAST energy window failed PHS closure'
          end do
        end if
        if(m>=max(4,min_count)) then
          call select_central_pair(result,neg,pos,e_zero,isolation,pair_status)
          if(pair_status/=0) error stop &
            'solve_finite_wire_feast: certified FEAST result failed central-pair selection'
          evals=result%eigenvalues
          vectors=result%eigenvectors
          call eigensolver_result_free(result)
          call csr_free(h_csr)
          return
        end if
      end if
      call eigensolver_result_free(result)
      if(window>=bound) exit
      window=min(bound,2.0_dp*window)
    end do
    call csr_free(h_csr)
    error stop 'solve_finite_wire_feast: finite Gershgorin-bounded window growth did not supply required levels'
  end subroutine solve_finite_wire_feast

  ! ====================================================================
  ! Write finite wire subband spectrum vs magnetic field artifact
  ! ====================================================================
  subroutine write_finite_wire_spectrum_file(filename, b_grid, levels)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: b_grid(:)
    real(kind=dp), intent(in) :: levels(:,:)

    integer :: u, io_stat, ib, l, nb, nl
    character(len=256) :: dir_name

    nb = size(b_grid)
    nl = size(levels, 2)
    if (nb == 0 .or. nl == 0) error stop 'write_finite_wire_spectrum_file: empty data'

    dir_name = 'output'
    call execute_command_line('mkdir -p '//trim(dir_name), exitstat=io_stat)

    open(newunit=u, file=trim(filename), status='replace', action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'write_finite_wire_spectrum_file: failed to open file'

    write(u, '(A)') '# Finite Wire Subband Spectrum vs Transverse Magnetic Field B_x'
    write(u, '(A,I0,A,I0)') '# Points: n_B=', nb, ' n_levels=', nl
    write(u, '(A)') '# Columns: B_x (T)  E_1  E_2  ...  E_N (eV)'

    do ib = 1, nb
      write(u, '(ES18.10E2)', advance='no') b_grid(ib)
      do l = 1, nl
        write(u, '(1X,ES18.10E2)', advance='no') levels(ib, l)
      end do
      write(u, *)
    end do

    close(u)
  end subroutine write_finite_wire_spectrum_file

  ! ====================================================================
  ! Write finite wire Majorana spatial profiles artifact
  ! ====================================================================
  subroutine write_finite_wire_majorana_profiles_file(filename, z_grid, p_L, p_R, pol_M)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: z_grid(:)
    real(kind=dp), intent(in) :: p_L(:)
    real(kind=dp), intent(in) :: p_R(:)
    real(kind=dp), intent(in) :: pol_M(:)

    integer :: u, io_stat, j, nz
    character(len=256) :: dir_name

    nz = size(z_grid)
    if (nz == 0) error stop 'write_finite_wire_majorana_profiles_file: empty data'

    dir_name = 'output'
    call execute_command_line('mkdir -p '//trim(dir_name), exitstat=io_stat)

    open(newunit=u, file=trim(filename), status='replace', action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'write_finite_wire_majorana_profiles_file: failed to open file'

    write(u, '(A)') '# Finite Wire Majorana Spatial Profiles'
    write(u, '(A,I0)') '# Points: n_z=', nz
    write(u, '(A)') '# Columns: z (Angstrom)  |gamma_L(z)|^2  |gamma_R(z)|^2  P_M(z)'

    do j = 1, nz
      write(u, '(4(1X,ES18.10E2))') z_grid(j), p_L(j), p_R(j), pol_M(j)
    end do

    close(u)
  end subroutine write_finite_wire_majorana_profiles_file

  ! ====================================================================
  ! Robust envelope fit for |gamma_L(z)|^2.
  !
  ! The density envelope is expected to follow exp(-2 z / xi_M).  A
  ! Theil--Sen slope (median of pairwise slopes) keeps a small number of
  ! standing-wave nodes from changing the extracted coherence length.  Zero,
  ! NaN, and Inf samples are ignored; a fit with fewer than three finite
  ! samples fails closed through ok=.false.
  ! ====================================================================
  subroutine fit_majorana_exponential_decay(z_grid, density, xi_m, residual, n_used, ok)
    real(kind=dp), intent(in) :: z_grid(:), density(:)
    real(kind=dp), intent(out) :: xi_m, residual
    integer, intent(out) :: n_used
    logical, intent(out) :: ok

    integer :: n, i, j, m, k
    real(kind=dp) :: z_min, z_max, z_mid, intercept, dz, value
    real(kind=dp) :: sum_log, median_slope, err2
    real(kind=dp), allocatable :: x(:), y(:), slopes(:)

    xi_m = 0.0_dp
    residual = huge(1.0_dp)
    n_used = 0
    ok = .false.
    n = size(z_grid)
    if (n /= size(density) .or. n < 3) return
    if (.not. all(ieee_is_finite(z_grid))) return

    z_min = minval(z_grid)
    z_max = maxval(z_grid)
    if (.not. ieee_is_finite(z_min) .or. .not. ieee_is_finite(z_max) .or. z_max <= z_min) return
    z_mid = 0.5_dp * (z_min + z_max)

    allocate(x(n), y(n))
    do i = 1, n
      ! Fit the left half interior.  This is the declared certificate
      ! interval [0.1 L_z, 0.5 L_z] and avoids the opposite-end tail.
      if (z_grid(i) >= z_min + 0.1_dp * (z_max - z_min) .and. &
          z_grid(i) <= z_mid .and. ieee_is_finite(z_grid(i)) .and. &
          ieee_is_finite(density(i)) .and. density(i) > 0.0_dp) then
        n_used = n_used + 1
        x(n_used) = z_grid(i)
        y(n_used) = log(density(i))
      end if
    end do
    if (n_used < 3) then
      deallocate(x, y)
      return
    end if

    m = n_used * (n_used - 1) / 2
    allocate(slopes(m))
    k = 0
    do i = 1, n_used - 1
      do j = i + 1, n_used
        dz = x(j) - x(i)
        if (dz > 0.0_dp .and. ieee_is_finite(dz)) then
          k = k + 1
          slopes(k) = (y(j) - y(i)) / dz
        end if
      end do
    end do
    if (k < 1) then
      deallocate(x, y, slopes)
      n_used = 0
      return
    end if

    ! Sort the pairwise values in-place.  n_z is bounded by the Stage 1
    ! certificate, so this deliberately boring O(n^2) sort is sufficient.
    do i = 1, k - 1
      do j = i + 1, k
        if (slopes(j) < slopes(i)) then
          value = slopes(i); slopes(i) = slopes(j); slopes(j) = value
        end if
      end do
    end do
    if (mod(k, 2) == 1) then
      median_slope = slopes((k + 1) / 2)
    else
      median_slope = 0.5_dp * (slopes(k / 2) + slopes(k / 2 + 1))
    end if
    if (.not. ieee_is_finite(median_slope) .or. median_slope >= 0.0_dp) then
      deallocate(x, y, slopes)
      return
    end if

    xi_m = -2.0_dp / median_slope
    ! Refit the intercept at the robust slope before measuring the residual.
    sum_log = 0.0_dp
    do i = 1, n_used
      sum_log = sum_log + y(i) - median_slope * x(i)
    end do
    intercept = sum_log / real(n_used, dp)
    if (.not. ieee_is_finite(intercept) .or. .not. ieee_is_finite(xi_m)) then
      deallocate(x, y, slopes)
      xi_m = 0.0_dp
      return
    end if

    err2 = 0.0_dp
    do i = 1, n_used
      err2 = err2 + (y(i) - (intercept + median_slope * x(i)))**2
    end do
    residual = sqrt(err2 / real(n_used, dp))
    ok = ieee_is_finite(residual) .and. xi_m > 0.0_dp

    deallocate(x, y, slopes)
  end subroutine fit_majorana_exponential_decay

  ! ====================================================================
  ! End/centre/end local density of states from the finite-wire eigenbasis.
  ! The output is a site-resolved discrete LDOS (probability per site), which
  ! is the quantity used for the end-vs-centre ratio in the certificate.
  ! ====================================================================
  subroutine compute_finite_wire_ldos(basis, cw_cfg, Bx, energy_grid, ldos_left, &
                                      ldos_center, ldos_right, broadening, n_z_in, a_z_in)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: Bx
    real(kind=dp), intent(in) :: energy_grid(:)
    real(kind=dp), allocatable, intent(out) :: ldos_left(:), ldos_center(:), ldos_right(:)
    real(kind=dp), intent(in), optional :: broadening, a_z_in
    integer, intent(in), optional :: n_z_in

    integer :: n_z, dim_m, dim_bdg, n_wire, info, lwork
    integer :: edge_width, j_center, center_width, first_center, last_center, n_center, ld_stat
    real(kind=dp) :: a_z, eta
    real(kind=dp), allocatable :: evals(:), rwork(:)
    complex(kind=dp), allocatable :: H_wire(:,:), work(:)

    call resolve_finite_wire_grid(cw_cfg, n_z_in=n_z_in, a_z_in=a_z_in, &
                                  n_z_out=n_z, a_z_out=a_z)
    if (size(energy_grid) < 1) error stop 'compute_finite_wire_ldos: energy grid is empty'
    if (any(.not. ieee_is_finite(energy_grid))) error stop 'compute_finite_wire_ldos: non-finite energy grid'

    if (present(broadening)) then
      eta = broadening
    else
      eta = 1.0e-6_dp
    end if
    if (.not. ieee_is_finite(eta) .or. eta <= 0.0_dp) then
      error stop 'compute_finite_wire_ldos: broadening must be finite and positive'
    end if
    dim_m = 2 * basis%num_modes
    dim_bdg = 2 * dim_m

    if (trim(cw_cfg%finite_solver) == 'FEAST') then
      block
        complex(dp) :: onsite(dim_bdg,dim_bdg), hopping(dim_bdg,dim_bdg)
        real(dp), allocatable :: contact_ldos(:,:)
        integer :: regions(2,3)
        call extract_finite_wire_blocks(basis,cw_cfg,Bx,a_z,onsite,hopping)
        edge_width=max(1,n_z/20)
        j_center=max(1,(n_z+1)/2)
        center_width=max(1,n_z/40)
        first_center=max(1,j_center-center_width/2)
        last_center=min(n_z,first_center+center_width-1)
        regions(:,1)=[1,edge_width]
        regions(:,2)=[first_center,last_center]
        regions(:,3)=[n_z-edge_width+1,n_z]
        call block_chain_ldos_regions(onsite,hopping,n_z,energy_grid,eta,regions,contact_ldos,ld_stat)
        if(ld_stat/=0) error stop 'compute_finite_wire_ldos: recursive full-Nambu LDOS failed'
        allocate(ldos_left(size(energy_grid)),ldos_center(size(energy_grid)),ldos_right(size(energy_grid)))
        ldos_left=contact_ldos(1,:)
        ldos_center=contact_ldos(2,:)
        ldos_right=contact_ldos(3,:)
      end block
      return
    end if

    n_wire = n_z * dim_bdg
    allocate(evals(n_wire), rwork(3 * n_wire), work(2 * n_wire))

    call assemble_finite_wire_hamiltonian(basis, cw_cfg, Bx, H_wire, n_z_in=n_z, a_z_in=a_z)
    lwork = 2 * n_wire
    call zheev('V', 'U', n_wire, H_wire, n_wire, evals, work, lwork, rwork, info)
    if (info /= 0) error stop 'compute_finite_wire_ldos: zheev failed'

    call compute_finite_wire_ldos_from_eigensystem(evals, H_wire, energy_grid, n_z, dim_bdg, eta, &
                                                   ldos_left, ldos_center, ldos_right)

    deallocate(H_wire, evals, rwork, work)
  end subroutine compute_finite_wire_ldos

  ! Compute end/centre/end LDOS from an already diagonalized finite-wire
  ! Hamiltonian.  The accumulation below intentionally remains identical to
  ! the historical compatibility wrapper.
  subroutine compute_finite_wire_ldos_from_eigensystem(evals, eigenvectors, energy_grid, n_z, dim_bdg, &
                                                       broadening, ldos_left, ldos_center, ldos_right)
    real(kind=dp), intent(in) :: evals(:)
    complex(kind=dp), intent(in) :: eigenvectors(:,:)
    real(kind=dp), intent(in) :: energy_grid(:)
    integer, intent(in) :: n_z, dim_bdg
    real(kind=dp), intent(in), optional :: broadening
    real(kind=dp), allocatable, intent(out) :: ldos_left(:), ldos_center(:), ldos_right(:)

    integer :: n_wire, i, state
    integer :: j_center, first_center, last_center, edge_width, center_width, n_center_sites
    real(kind=dp) :: eta, denom, pi

    n_wire = size(evals)
    if (n_z < 1 .or. dim_bdg < 1 .or. n_wire /= n_z * dim_bdg) then
      error stop 'compute_finite_wire_ldos_from_eigensystem: inconsistent dimensions'
    end if
    if (size(eigenvectors, 1) /= n_wire .or. size(eigenvectors, 2) /= n_wire) then
      error stop 'compute_finite_wire_ldos_from_eigensystem: eigenvector matrix has wrong dimensions'
    end if
    if (size(energy_grid) < 1) then
      error stop 'compute_finite_wire_ldos_from_eigensystem: energy grid is empty'
    end if
    if (any(.not. ieee_is_finite(evals)) .or. any(.not. ieee_is_finite(energy_grid))) then
      error stop 'compute_finite_wire_ldos_from_eigensystem: non-finite eigensystem or energy grid'
    end if

    if (present(broadening)) then
      eta = broadening
    else
      eta = 1.0e-6_dp
    end if
    if (.not. ieee_is_finite(eta) .or. eta <= 0.0_dp) then
      error stop 'compute_finite_wire_ldos_from_eigensystem: broadening must be finite and positive'
    end if

    allocate(ldos_left(size(energy_grid)), ldos_center(size(energy_grid)), &
             ldos_right(size(energy_grid)))
    ldos_left = 0.0_dp
    ldos_center = 0.0_dp
    ldos_right = 0.0_dp

    j_center = max(1, (n_z + 1) / 2)
    center_width = max(1, n_z / 40)
    first_center = max(1, j_center - center_width / 2)
    last_center = min(n_z, first_center + center_width - 1)
    n_center_sites = last_center - first_center + 1
    first_center = (first_center - 1) * dim_bdg + 1
    last_center = last_center * dim_bdg
    ! A Dirichlet grid's first site is one pitch inside the physical end, so
    ! use a short contact region to represent the z=0 and z=L end probes.
    edge_width = max(1, n_z / 20)
    pi = acos(-1.0_dp)
    do i = 1, size(energy_grid)
      do state = 1, n_wire
        denom = (energy_grid(i) - evals(state))**2 + eta**2
        ldos_left(i) = ldos_left(i) + sum(abs(eigenvectors(1:edge_width * dim_bdg, state))**2) * &
                        eta / (pi * denom) / real(edge_width, dp)
        ldos_center(i) = ldos_center(i) + sum(abs(eigenvectors(first_center:last_center, state))**2) * eta / &
                         (pi * denom) / real(n_center_sites, dp)
        ldos_right(i) = ldos_right(i) + sum(abs(eigenvectors(n_wire - edge_width * dim_bdg + 1:n_wire, state))**2) * &
                        eta / (pi * denom) / real(edge_width, dp)
      end do
    end do
  end subroutine compute_finite_wire_ldos_from_eigensystem

  ! Four columns are deliberate: energy, left end, centre, right end.  This
  ! closes the historical two-column truncation without conflating this file
  ! with the separate three-column (r,E,LDOS) spectral writer.
  subroutine write_finite_wire_ldos_file(filename, energy_grid, ldos_left, ldos_center, ldos_right)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: energy_grid(:), ldos_left(:), ldos_center(:), ldos_right(:)
    integer :: u, io_stat, i, n

    n = size(energy_grid)
    if (n < 1 .or. size(ldos_left) /= n .or. size(ldos_center) /= n .or. &
        size(ldos_right) /= n) error stop 'write_finite_wire_ldos_file: inconsistent data sizes'
    if (any(.not. ieee_is_finite(energy_grid)) .or. any(.not. ieee_is_finite(ldos_left)) .or. &
        any(.not. ieee_is_finite(ldos_center)) .or. any(.not. ieee_is_finite(ldos_right))) then
      error stop 'write_finite_wire_ldos_file: non-finite data'
    end if
    if (any(ldos_left < 0.0_dp) .or. any(ldos_center < 0.0_dp) .or. any(ldos_right < 0.0_dp)) then
      error stop 'write_finite_wire_ldos_file: negative LDOS'
    end if

    call execute_command_line('mkdir -p output', exitstat=io_stat)
    open(newunit=u, file=trim(filename), status='replace', action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'write_finite_wire_ldos_file: failed to open file'
    write(u, '(A)') '# Controlled Stage 1 finite-wire end-resolved LDOS'
    write(u, '(A)') '# Columns: E (eV)  rho(z=0,E)  rho(z=L/2,E)  rho(z=L,E)'
    do i = 1, n
      write(u, '(4(1X,ES22.14E3))') energy_grid(i), ldos_left(i), ldos_center(i), ldos_right(i)
    end do
    close(u)
  end subroutine write_finite_wire_ldos_file

  ! ====================================================================
  ! Length-dependent Majorana splitting sweep.
  ! Length arguments use Angstroms, consistent with all Stage 1 geometry
  ! controls.  Each point is an independent dense OBC solve, and the
  ! reported splitting is |E_+ - E_-| = 2 |E_+|.
  ! ====================================================================
  subroutine sweep_finite_wire_splitting(basis, cw_cfg, filename, Bx, length_start, length_end, &
                                         n_lengths, a_z_in, lengths_arr, splittings_arr, workers_used)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in), optional :: Bx, length_start, length_end, a_z_in
    integer, intent(in), optional :: n_lengths
    real(kind=dp), allocatable, intent(out), optional :: lengths_arr(:), splittings_arr(:)
    integer, intent(out), optional :: workers_used

    integer :: nl, i, n_z, n_wire, workers, mkl_previous, mkl_status
    real(kind=dp) :: b_cur, l_start, l_end, a_z, l_cur
    real(kind=dp), allocatable :: lengths(:), splitting(:), evals(:)

    ! Keep the filename argument for source compatibility with the first
    ! Ticket 06 API; the locked manifest stores this sweep in JSON only.

    b_cur = 1.0_dp
    if (present(Bx)) b_cur = Bx
    l_start = 5000.0_dp
    l_end = 30000.0_dp
    if (present(length_start)) l_start = length_start
    if (present(length_end)) l_end = length_end
    nl = 9
    if (present(n_lengths)) nl = n_lengths
    if (present(a_z_in)) then
      a_z = a_z_in
    else
      a_z = cw_cfg%a_z
    end if
    if (.not. ieee_is_finite(l_start) .or. .not. ieee_is_finite(l_end) .or. &
        l_start <= 0.0_dp .or. l_end < l_start .or. nl < 2 .or. a_z <= 0.0_dp) then
      error stop 'sweep_finite_wire_splitting: invalid sweep controls'
    end if

    allocate(lengths(nl), splitting(nl))
    workers = min(12, nl, omp_get_max_threads())
    if (trim(cw_cfg%finite_solver) == 'FEAST') workers=min(2,workers)
    if (present(workers_used)) workers_used = 0

    !$omp parallel default(none) num_threads(workers) &
    !$omp& shared(lengths, splitting, basis, cw_cfg, b_cur, a_z, l_start, l_end, nl, workers_used) &
    !$omp& private(i, n_z, n_wire, l_cur, evals, mkl_previous, mkl_status)
    if (present(workers_used)) then
      !$omp single
      workers_used = omp_get_num_threads()
      !$omp end single
    end if
    !$omp do schedule(static)
    do i = 1, nl
      if (nl > 1) then
        l_cur = l_start + real(i - 1, dp) * (l_end - l_start) / real(nl - 1, dp)
      else
        l_cur = l_start
      end if
      n_z = max(2, nint(l_cur / a_z))
      lengths(i) = real(n_z, dp) * a_z
      n_wire = n_z * 4 * basis%num_modes
      mkl_previous = mkl_set_num_threads_local(1)
      call solve_finite_wire_majorana(basis, cw_cfg, b_cur, n_z_in=n_z, a_z_in=a_z, &
                                      evals_wire=evals)
      mkl_status = mkl_set_num_threads_local(mkl_previous)
      splitting(i) = abs(evals(size(evals) / 2 + 1) - evals(size(evals) / 2))
      deallocate(evals)
    end do
    !$omp end do
    !$omp end parallel

    if (present(lengths_arr)) lengths_arr = lengths
    if (present(splittings_arr)) splittings_arr = splitting
    deallocate(lengths, splitting)
  end subroutine sweep_finite_wire_splitting

  ! ====================================================================
  ! Fast finite wire subband spectrum sweep across magnetic fields
  ! Uses dense LAPACK zheev with jobz='N' for high performance.
  ! ====================================================================
  subroutine sweep_finite_wire_spectrum(basis, cw_cfg, filename, b_start, b_end, n_b, n_levels, &
                                        n_z_in, a_z_in, b_arr, levels_arr, workers_used)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in), optional :: b_start, b_end
    integer, intent(in), optional :: n_b, n_levels, n_z_in
    real(kind=dp), intent(in), optional :: a_z_in
    real(kind=dp), allocatable, intent(out), optional :: b_arr(:), levels_arr(:,:)
    integer, intent(out), optional :: workers_used

    integer :: nb, nl, n_z, dim_m, dim_bdg, n_wire, ib, l, info, lwork, workers
    integer :: mkl_previous, mkl_status
    integer :: selected_negative, selected_positive
    real(kind=dp) :: b_s, b_e, b_cur, a_z, ratio
    real(kind=dp), allocatable :: b_grid(:), levels(:,:), w(:), rwork(:)
    complex(kind=dp), allocatable :: H_wire(:,:), work(:)

    if (present(b_start)) then
      b_s = b_start
    else
      b_s = cw_cfg%b_x_start
    end if

    if (present(b_end)) then
      b_e = b_end
    else
      b_e = cw_cfg%b_x_end
    end if

    if (present(n_b)) then
      nb = n_b
    else
      nb = min(31, cw_cfg%b_x_points)
    end if

    if (present(n_levels)) then
      nl = n_levels
    else
      nl = 10
    end if

    call resolve_finite_wire_grid(cw_cfg, n_z_in=n_z_in, a_z_in=a_z_in, &
                                  n_z_out=n_z, a_z_out=a_z)

    dim_m = 2 * basis%num_modes
    dim_bdg = 2 * dim_m
    n_wire = n_z * dim_bdg

    allocate(b_grid(nb), levels(nb, nl))
    if (nl > n_wire/2) error stop 'sweep_finite_wire_spectrum: requested levels exceed half the spectrum'
    workers = min(12, nb, omp_get_max_threads())
    if (trim(cw_cfg%finite_solver) == 'FEAST') workers=min(2,workers)
    if (present(workers_used)) workers_used = 0

    !$omp parallel default(none) num_threads(workers) &
    !$omp& shared(b_grid, levels, basis, cw_cfg, b_s, b_e, nb, nl, n_z, a_z, n_wire, workers_used) &
    !$omp& private(ib, l, b_cur, info, lwork, mkl_previous, mkl_status, H_wire, w, work, rwork, &
    !$omp& selected_negative, selected_positive, ratio)
    if (present(workers_used)) then
      !$omp single
      workers_used = omp_get_num_threads()
      !$omp end single
    end if
    !$omp do schedule(static)
    do ib = 1, nb
      if (nb > 1) then
        b_cur = b_s + real(ib - 1, dp) * (b_e - b_s) / real(nb - 1, dp)
      else
        b_cur = b_s
      end if
      b_grid(ib) = b_cur

      if (trim(cw_cfg%finite_solver) == 'FEAST') then
        call solve_finite_wire_feast(basis,cw_cfg,b_cur,n_z,a_z,nl,w,H_wire,selected_negative, &
                                     selected_positive,ratio)
        do l=1,nl
          levels(ib,l)=w(size(w)/2+l)
        end do
        deallocate(H_wire,w)
      else
        allocate(w(n_wire), work(2 * n_wire), rwork(3 * n_wire))
        mkl_previous = mkl_set_num_threads_local(1)
        call assemble_finite_wire_hamiltonian(basis, cw_cfg, b_cur, H_wire, n_z_in=n_z, a_z_in=a_z)
        lwork = 2 * n_wire
        call zheev('N', 'U', n_wire, H_wire, n_wire, w, work, lwork, rwork, info)
        mkl_status = mkl_set_num_threads_local(mkl_previous)
        if (info /= 0) error stop 'sweep_finite_wire_spectrum: zheev failed'
        do l = 1, nl
          levels(ib, l) = w(n_wire/2 + l)
        end do
        deallocate(H_wire)
        deallocate(w, work, rwork)
      end if
    end do
    !$omp end do
    !$omp end parallel

    call write_finite_wire_spectrum_file(filename, b_grid, levels)

    if (present(b_arr)) b_arr = b_grid
    if (present(levels_arr)) levels_arr = levels

    deallocate(b_grid, levels)
  end subroutine sweep_finite_wire_spectrum

  ! ====================================================================
  ! Full finite wire Majorana solver under OBC
  ! 1. Dense LAPACK zheev diagonalization
  ! 2. Identification of near-zero pair |E_{pm 1}| and bulk gap E_2
  ! 3. Exact particle-hole partner construction: chi = Xi*psi_+
  ! 4. Self-conjugate Majorana basis: gamma_A, gamma_B
  ! 5. Deterministic position-operator Z-diagonalization in 2D subspace
  ! 6. Isolation of pure left (gamma_L) and right (gamma_R) Majoranas
  ! 7. Observable evaluations (localization, balance, polarization, decay)
  ! 8. Optional artifact emission
  ! ====================================================================
  subroutine solve_finite_wire_majorana(basis, cw_cfg, Bx, n_z_in, a_z_in, &
                                        evals_wire, gamma_L_out, gamma_R_out, &
                                        e_zero_max, gap_isolation, &
                                        loc_left, loc_right, overlap_lr, &
                                        eh_balance_max, pol_m_half, xi_m, xi_residual_max, &
                                        out_spectrum, out_profiles, eigenvectors_out)
    type(mode_projection_basis_t), intent(in) :: basis
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    real(kind=dp), intent(in) :: Bx
    integer, intent(in), optional :: n_z_in
    real(kind=dp), intent(in), optional :: a_z_in
    real(kind=dp), allocatable, intent(out), optional :: evals_wire(:)
    complex(kind=dp), allocatable, intent(out), optional :: gamma_L_out(:), gamma_R_out(:)
    real(kind=dp), intent(out), optional :: e_zero_max
    real(kind=dp), intent(out), optional :: gap_isolation
    real(kind=dp), intent(out), optional :: loc_left, loc_right, overlap_lr
    real(kind=dp), intent(out), optional :: eh_balance_max, pol_m_half, xi_m, xi_residual_max
    logical, intent(in), optional :: out_spectrum, out_profiles
    complex(kind=dp), allocatable, intent(out), optional :: eigenvectors_out(:,:)

    integer :: n_z, dim_m, dim_bdg, n_wire, j, k, r1, info, lwork
    integer :: i_minus, i_plus, n_fit, selected_negative, selected_positive, pair_status
    real(kind=dp) :: a_z, e1, e2, ratio, z_j, z11, z22, z12, tr_z, diff_z, rad_z, theta_z
    real(kind=dp) :: mean_z_1, mean_z_2, w_left, w_right, over_lr
    real(kind=dp) :: u_tot, v_tot, eh_bal_L, eh_bal_R, pm_half
    real(kind=dp) :: xi_val, decay_residual, xi_residual, signed_pm_half
    logical :: decay_ok
    complex(kind=dp), allocatable :: H_wire(:,:), work(:)
    complex(kind=dp), allocatable :: psi_plus(:), chi(:)
    complex(kind=dp), allocatable :: gamma_A(:), gamma_B(:), gamma_1(:), gamma_2(:)
    complex(kind=dp), allocatable :: gamma_L(:), gamma_R(:)
    real(kind=dp), allocatable :: w(:), rwork(:), p_L(:), p_R(:), p_M(:), z_grid(:)

    call resolve_finite_wire_grid(cw_cfg, n_z_in=n_z_in, a_z_in=a_z_in, &
                                  n_z_out=n_z, a_z_out=a_z)

    dim_m = 2 * basis%num_modes
    dim_bdg = 2 * dim_m
    n_wire = n_z * dim_bdg

    allocate(psi_plus(n_wire), chi(n_wire))
    allocate(gamma_A(n_wire), gamma_B(n_wire), gamma_1(n_wire), gamma_2(n_wire))
    allocate(gamma_L(n_wire), gamma_R(n_wire))
    allocate(p_L(n_z), p_R(n_z), p_M(n_z), z_grid(n_z))

    do j = 1, n_z
      z_grid(j) = real(j - 1, dp) * a_z
    end do

    ! 1. Assemble finite wire Hamiltonian
    if (trim(cw_cfg%finite_solver) == 'FEAST') then
      call solve_finite_wire_feast(basis,cw_cfg,Bx,n_z,a_z,1,w,H_wire,selected_negative,selected_positive,ratio)
      i_minus=selected_negative
      i_plus=selected_positive
      e1=max(abs(w(i_minus)),abs(w(i_plus)))
    else
      allocate(w(n_wire), work(2 * n_wire), rwork(3 * n_wire))
      call assemble_finite_wire_hamiltonian(basis, cw_cfg, Bx, H_wire, n_z_in=n_z, a_z_in=a_z)
      lwork = 2 * n_wire
      call zheev('V', 'U', n_wire, H_wire, n_wire, w, work, lwork, rwork, info)
      if (info /= 0) error stop 'solve_finite_wire_majorana: zheev failed'
      i_minus=n_wire/2
      i_plus=n_wire/2+1
      e1=max(abs(w(i_minus)),abs(w(i_plus)))
      e2=w(i_plus+1)
      ratio=e2/max(e1,1.0e-14_dp)
    end if

    if (present(e_zero_max)) e_zero_max = e1
    if (present(gap_isolation)) gap_isolation = ratio
    if (present(evals_wire)) evals_wire = w
    if (present(eigenvectors_out)) then
      ! FEAST outputs are the selected N-by-M energy-window eigensystem;
      ! DENSE retains the historical complete N-by-N spectrum.
      allocate(eigenvectors_out(n_wire, size(w)))
      eigenvectors_out = H_wire
    end if

    ! 3. Construct the exact particle-hole partner Xi*psi_plus.
    psi_plus  = H_wire(:, i_plus)

    do j = 1, n_z
      r1 = (j-1)*dim_bdg + 1
      chi(r1 : r1 + dim_m - 1) = conjg(psi_plus(r1 + dim_m : j*dim_bdg))
      chi(r1 + dim_m : j*dim_bdg) = conjg(psi_plus(r1 : r1 + dim_m - 1))
    end do

    ! 4. Self-conjugate Majorana combinations
    ! Use the explicitly constructed Xi psi_plus vector here so that
    ! (psi_plus +/- Xi psi_plus) enforces the Majorana constraint to
    ! roundoff before the position-operator rotation.
    gamma_A = (psi_plus + chi) / sqrt(2.0_dp)
    gamma_B = cmplx(0.0_dp, 1.0_dp, kind=dp) * (psi_plus - chi) / sqrt(2.0_dp)

    ! 5. Longitudinal position operator Z matrix in 2D subspace
    z11 = 0.0_dp
    z22 = 0.0_dp
    z12 = 0.0_dp
    do j = 1, n_z
      z_j = z_grid(j)
      do k = 1, dim_bdg
        z11 = z11 + z_j * abs(gamma_A((j-1)*dim_bdg + k))**2
        z22 = z22 + z_j * abs(gamma_B((j-1)*dim_bdg + k))**2
        z12 = z12 + z_j * real(conjg(gamma_A((j-1)*dim_bdg + k)) * gamma_B((j-1)*dim_bdg + k), dp)
      end do
    end do

    ! 6. Diagonalize 2x2 Z matrix to find deterministic rotation angles
    tr_z = z11 + z22
    diff_z = z11 - z22
    rad_z = sqrt(diff_z**2 + 4.0_dp * z12**2)
    theta_z = 0.5_dp * atan2(2.0_dp * z12, diff_z)

    gamma_1 = cos(theta_z) * gamma_A + sin(theta_z) * gamma_B
    gamma_2 = -sin(theta_z) * gamma_A + cos(theta_z) * gamma_B

    ! Determine left vs right by mean position
    mean_z_1 = 0.0_dp
    mean_z_2 = 0.0_dp
    do j = 1, n_z
      z_j = z_grid(j)
      do k = 1, dim_bdg
        mean_z_1 = mean_z_1 + z_j * abs(gamma_1((j-1)*dim_bdg + k))**2
        mean_z_2 = mean_z_2 + z_j * abs(gamma_2((j-1)*dim_bdg + k))**2
      end do
    end do

    if (mean_z_1 <= mean_z_2) then
      gamma_L = gamma_1
      gamma_R = gamma_2
    else
      gamma_L = gamma_2
      gamma_R = gamma_1
    end if

    call canonicalize_majorana_sign(gamma_L, dim_m)
    call canonicalize_majorana_sign(gamma_R, dim_m)

    xi_residual = max(compute_finite_wire_xi_residual(gamma_L, dim_m), &
                      compute_finite_wire_xi_residual(gamma_R, dim_m))
    if (present(xi_residual_max)) xi_residual_max = xi_residual

    if (present(gamma_L_out)) gamma_L_out = gamma_L
    if (present(gamma_R_out)) gamma_R_out = gamma_R

    ! 7. Evaluate spatial probability profiles and metrics
    do j = 1, n_z
      p_L(j) = sum(abs(gamma_L((j-1)*dim_bdg + 1 : j*dim_bdg))**2)
      p_R(j) = sum(abs(gamma_R((j-1)*dim_bdg + 1 : j*dim_bdg))**2)
    end do

    w_left  = sum(p_L(1 : n_z/2))
    w_right = sum(p_R(n_z/2 + 1 : n_z))
    over_lr = sum(sqrt(p_L * p_R))

    if (present(loc_left)) loc_left = w_left
    if (present(loc_right)) loc_right = w_right
    if (present(overlap_lr)) overlap_lr = over_lr

    ! Exact electron-hole balance
    u_tot = 0.0_dp
    v_tot = 0.0_dp
    do j = 1, n_z
      u_tot = u_tot + sum(abs(gamma_L((j-1)*dim_bdg + 1 : (j-1)*dim_bdg + dim_m))**2)
      v_tot = v_tot + sum(abs(gamma_L((j-1)*dim_bdg + dim_m + 1 : j*dim_bdg))**2)
    end do
    eh_bal_L = abs(u_tot - v_tot)

    u_tot = 0.0_dp
    v_tot = 0.0_dp
    do j = 1, n_z
      u_tot = u_tot + sum(abs(gamma_R((j-1)*dim_bdg + 1 : (j-1)*dim_bdg + dim_m))**2)
      v_tot = v_tot + sum(abs(gamma_R((j-1)*dim_bdg + dim_m + 1 : j*dim_bdg))**2)
    end do
    eh_bal_R = abs(u_tot - v_tot)

    if (present(eh_balance_max)) eh_balance_max = max(eh_bal_L, eh_bal_R)

    ! Canonical Xi=tau_x K polarization; the helper evaluates the local
    ! particle-hole overlap in the same projected Nambu basis as gamma_L.
    call compute_signed_majorana_polarization(gamma_L, n_z, p_M, signed_pm_half, basis%delta_mode)
    pm_half = signed_pm_half
    if (present(pol_m_half)) pol_m_half = pm_half

    ! Fit exponential coherence length xi_M from the declared interior decay
    ! interval.  The robust helper ignores underflowed/invalid samples and
    ! returns a non-vacuous success flag rather than inventing a length.
    call fit_majorana_exponential_decay(z_grid, p_L, xi_val, decay_residual, n_fit, decay_ok)
    if (.not. decay_ok) xi_val = 0.0_dp
    if (present(xi_m)) xi_m = xi_val

    ! 8. Optional artifact emission
    if (present(out_profiles)) then
      if (out_profiles) then
        call write_finite_wire_majorana_profiles_file('output/finite_wire_majorana_profiles.dat', &
                                                      z_grid, p_L, p_R, p_M)
      end if
    end if

    if (present(out_spectrum)) then
      if (out_spectrum) then
        call sweep_finite_wire_spectrum(basis, cw_cfg, 'output/finite_wire_spectrum.dat', &
                                        n_b=min(16, cw_cfg%b_x_points), n_z_in=n_z, a_z_in=a_z)
      end if
    end if

    deallocate(H_wire, w)
    if (allocated(work)) deallocate(work)
    if (allocated(rwork)) deallocate(rwork)
    deallocate(psi_plus, chi, gamma_A, gamma_B, gamma_1, gamma_2)
    deallocate(gamma_L, gamma_R, p_L, p_R, p_M, z_grid)
  end subroutine solve_finite_wire_majorana

  ! ====================================================================
  ! Emit the complete, deterministic Stage 1 artifact bundle.
  !
  ! The basis/configuration arguments are optional so the application can use
  ! the already-built Ticket 01--05 stores without a second setup framework.
  ! Calling this routine without a valid active basis writes a valid FAIL
  ! certificate rather than silently manufacturing observables.
  ! ====================================================================
  subroutine emit_stage1_artifacts(basis_in, cw_cfg_in, Bx_in, certificate_pass, err_stat, err_msg, verify_ldos_only)
    type(mode_projection_basis_t), intent(in), optional :: basis_in
    type(controlled_wire_config_t), intent(in), optional :: cw_cfg_in
    real(kind=dp), intent(in), optional :: Bx_in
    logical, intent(out), optional :: certificate_pass
    integer, intent(out), optional :: err_stat
    character(len=*), intent(out), optional :: err_msg
    logical, intent(in), optional :: verify_ldos_only

    type(mode_projection_basis_t) :: basis
    type(controlled_wire_config_t) :: cw_cfg
    type(real_interval_t) :: selected_field_gap, reference_pf_zero, reference_pf_pi, phs_defect, reference_gap
    integer :: reference_status
    real(kind=dp), allocatable :: kz(:), evals(:,:), e_grid(:), rho_l(:), rho_c(:), rho_r(:)
    real(kind=dp), allocatable :: finite_evals(:)
    real(kind=dp), allocatable :: b_grid(:), lengths(:), splittings(:)
    complex(kind=dp), allocatable :: gamma_l(:), gamma_r(:)
    complex(kind=dp), allocatable :: finite_eigenvectors(:,:)
    real(kind=dp), allocatable :: p_l(:), p_r(:), p_m(:), z_grid(:)
    real(kind=dp) :: bc, b_cert, e_zero, isolation, loc_l, loc_r, overlap, eh_balance
    real(kind=dp) :: pol_m, xi, decay_res, ldos_l0, ldos_c0, ldos_r0, ldos_ratio
    real(kind=dp) :: xi_residual, ldos_center_max, ldos_gap_window, ldos_gap_ratio
    real(kind=dp) :: phs_res, gap0, bulk_min, kz_star, pf0_low, pfpi_low, pf0_high, pfpi_high
    real(kind=dp) :: eta, a_z
    integer :: m_low, m_high, dim_bdg, n_z, i, j, k, n_e, n_split, n_levels
    integer :: local_stat, io_stat, splitting_turns, spectrum_workers, splitting_workers, workers_used
    integer :: lattice_candidate, lattice_evaluations, lattice_trim_status, lattice_gap_status
    character(len=256) :: local_msg
    logical :: ok_decay, decay_pass, tier1_pass, tier2_pass, tier3_pass, splitting_pass, ldos_pass
    logical :: have_basis, ldos_window_valid

    local_stat = 0
    local_msg = ''
    if (present(basis_in)) then
      basis = basis_in
    else
      basis = get_mode_projection_basis()
    end if
    if (present(cw_cfg_in)) then
      cw_cfg = cw_cfg_in
    else
      cw_cfg = get_controlled_wire_config()
    end if

    have_basis = allocated(basis%m0) .and. allocated(basis%phi) .and. &
                 allocated(basis%delta_mode) .and. basis%num_modes > 0
    if (.not. have_basis) then
      local_stat = 1
      local_msg = 'emit_stage1_artifacts: no valid mode projection basis is available'
      if (present(verify_ldos_only)) then
        if (verify_ldos_only) then
          call write_ldos_verification_manifest('INCONCLUSIVE',local_stat)
        else
          call write_stage1_failure_certificate(trim(local_msg))
        end if
      else
        call write_stage1_failure_certificate(trim(local_msg))
      end if
      if (present(certificate_pass)) certificate_pass = .false.
      if (present(err_stat)) err_stat = local_stat
      if (present(err_msg)) err_msg = trim(local_msg)
      return
    end if

    if (trim(cw_cfg%finite_solver) == 'FEAST') then
      print '(A)', 'Controlled finite_solver=FEAST (certified ENERGY windows); finite-wire LDOS=complete recursive block resolvent'
    else
      print '(A)', 'Controlled finite_solver=DENSE (full spectrum); finite-wire LDOS=full dense eigensystem'
    end if

    call execute_command_line('mkdir -p output', exitstat=io_stat)
    if (present(Bx_in)) then
      b_cert = Bx_in
    else
      bc = compute_analytical_bc(cw_cfg)
      ! Preserve the historical control field whenever the sweep brackets it.
      ! The nominal 2 um fixture fails the isolation criterion at this field.
      if (cw_cfg%b_x_start <= 0.631_dp .and. cw_cfg%b_x_end >= 0.631_dp) then
        b_cert = 0.631_dp
      else
        b_cert = min(cw_cfg%b_x_end, max(cw_cfg%b_x_start, bc + 0.01_dp))
      end if
    end if
    if (present(verify_ldos_only)) then
      if (verify_ldos_only) then
        call emit_selected_ldos_verification(basis,cw_cfg,b_cert,local_stat,local_msg)
        if (present(certificate_pass)) certificate_pass=.false.
        if (present(err_stat)) err_stat=local_stat
        if (present(err_msg)) err_msg=trim(local_msg)
        return
      end if
    end if
    bc = compute_analytical_bc(cw_cfg)

    ! Bulk dispersion and spectral artifacts use true pointwise solves.
    allocate(kz(21), evals(21, 4 * basis%num_modes))
    do i = 1, size(kz)
      kz(i) = -0.01_dp + 0.02_dp * real(i - 1, dp) / real(size(kz) - 1, dp)
    end do
    call solve_bulk_bdg_dispersion(basis, cw_cfg, b_cert, kz, evals, phs_res=phs_res, &
                                   e_gap_gamma=gap0, e_bulk_min=bulk_min, kz_star=kz_star)
    call write_bulk_bdg_dispersion_file('output/bulk_bdg_dispersion.dat', kz, evals, cw_cfg)
    call write_bulk_bdg_spectral_file('output/bulk_bdg_spectral.dat', kz, evals, cw_cfg, &
                                      e_min=-5.0e-4_dp, e_max=5.0e-4_dp, de=1.0e-5_dp)

    ! Tier 2 sweep and Pfaffian signs.
    n_split = min(11, max(2, cw_cfg%b_x_points))
    allocate(b_grid(n_split))
    call sweep_bulk_bdg_minigap(basis, cw_cfg, 'output/bulk_bdg_minigap_sweep.dat', &
                                n_b=n_split, nkz=31, b_arr=b_grid)
    m_low = compute_class_d_pfaffian(basis, cw_cfg, cw_cfg%b_x_start, pf_0_out=pf0_low, pf_pi_out=pfpi_low)
    m_high = compute_class_d_pfaffian(basis, cw_cfg, cw_cfg%b_x_end, pf_0_out=pf0_high, pf_pi_out=pfpi_high)
    tier1_pass = basis%hermiticity_residual < 1.0e-12_dp .and. &
                 basis%kramers_residual < 1.0e-6_dp .and. &
                 basis%min_purity >= cw_cfg%tolerance_purity
    tier2_pass = phs_res < 1.0e-12_dp .and. abs(m_low) == 1 .and. abs(m_high) == 1 .and. &
                 m_low /= m_high .and. trim(cw_cfg%finite_solver) == 'DENSE'
    deallocate(b_grid)

    ! One selected finite-wire point supplies the phase-fixed profiles and
    ! all scalar Tier 3 observables.
    call resolve_finite_wire_grid(cw_cfg, n_z_out=n_z, a_z_out=a_z)
    call diagnose_selected_field_lattice(basis, cw_cfg, b_cert, a_z, lattice_candidate, &
      selected_field_gap, lattice_evaluations, lattice_trim_status, lattice_gap_status, &
      reference_pf_zero=reference_pf_zero, reference_pf_pi=reference_pf_pi, phs_defect=phs_defect, &
      reference_gap=reference_gap, reference_status=reference_status)
    call write_selected_field_lattice_witness('output/selected_field_lattice_witness.dat', b_cert, a_z, &
      lattice_candidate, selected_field_gap, lattice_evaluations, lattice_trim_status, lattice_gap_status, &
      reference_pf_zero=reference_pf_zero, reference_pf_pi=reference_pf_pi, phs_defect=phs_defect, &
      reference_status=reference_status)
    call solve_finite_wire_majorana(basis, cw_cfg, b_cert, gamma_L_out=gamma_l, gamma_R_out=gamma_r, &
                                    e_zero_max=e_zero, gap_isolation=isolation, loc_left=loc_l, &
                                    loc_right=loc_r, overlap_lr=overlap, eh_balance_max=eh_balance, &
                                    pol_m_half=pol_m, xi_m=xi, xi_residual_max=xi_residual, &
                                    evals_wire=finite_evals, eigenvectors_out=finite_eigenvectors)
    dim_bdg = 2 * (2 * basis%num_modes)
    allocate(z_grid(n_z), p_l(n_z), p_r(n_z), p_m(n_z))
    do j = 1, n_z
      z_grid(j) = real(j - 1, dp) * a_z
      p_l(j) = sum(abs(gamma_l((j - 1) * dim_bdg + 1:j * dim_bdg))**2)
      p_r(j) = sum(abs(gamma_r((j - 1) * dim_bdg + 1:j * dim_bdg))**2)
    end do
    call compute_signed_majorana_polarization(gamma_l, n_z, p_m, pol_m, basis%delta_mode)
    call fit_majorana_exponential_decay(z_grid, p_l, xi, decay_res, k, ok_decay)
    decay_pass = ok_decay .and. decay_res <= 0.5_dp
    call write_finite_wire_majorana_profiles_file('output/finite_wire_majorana_profiles.dat', &
                                                  z_grid, p_l, p_r, p_m)

    call selected_lattice_ldos_energy_grid(selected_field_gap,lattice_gap_status, &
      e_grid,ldos_gap_window,ldos_window_valid)
    n_e=size(e_grid)
    eta = 1.0e-6_dp
    call compute_finite_wire_ldos(basis,cw_cfg,b_cert,e_grid,rho_l,rho_c,rho_r, &
                                  broadening=eta,n_z_in=n_z,a_z_in=a_z)
    call write_finite_wire_ldos_file('output/finite_wire_ldos_ends.dat', e_grid, rho_l, rho_c, rho_r)
    i = minloc(abs(e_grid),dim=1)
    ldos_l0 = rho_l(i)
    ldos_c0 = rho_c(i)
    ldos_r0 = rho_r(i)
    ldos_ratio = ldos_c0 / max(min(ldos_l0, ldos_r0), tiny(1.0_dp))
    ldos_center_max = 0.0_dp
    do i = 1, n_e
      if (abs(e_grid(i)) <= ldos_gap_window) ldos_center_max = max(ldos_center_max, rho_c(i))
    end do
    ldos_gap_ratio = ldos_center_max / max(min(ldos_l0, ldos_r0), tiny(1.0_dp))
    ldos_pass = ldos_window_valid .and. min(ldos_l0, ldos_r0) > 0.0_dp .and. ldos_ratio < 1.0e-4_dp .and. &
                ldos_gap_ratio < 1.0e-4_dp

    ! The spectrum artifact is deliberately a short, bounded sweep; the
    ! length sweep below carries the full oscillatory observable.
    n_levels = 10
    call sweep_finite_wire_spectrum(basis, cw_cfg, 'output/finite_wire_spectrum.dat', &
                                    n_b=min(5, max(2, cw_cfg%b_x_points)), n_levels=n_levels, &
                                    workers_used=spectrum_workers)
    call sweep_finite_wire_splitting(basis, cw_cfg, '', Bx=b_cert, &
                                     n_lengths=7, lengths_arr=lengths, splittings_arr=splittings, &
                                     workers_used=splitting_workers)
    call check_damped_oscillatory_splitting(lengths, splittings, splitting_turns, splitting_pass)
    workers_used = max(spectrum_workers, splitting_workers)

    tier3_pass = e_zero < cw_cfg%tolerance_zero_energy .and. isolation > 100.0_dp .and. &
                 loc_l > 0.95_dp .and. loc_r > 0.95_dp .and. overlap < 0.05_dp .and. &
                 eh_balance < 1.0e-12_dp .and. xi_residual < 1.0e-12_dp .and. &
                 abs(pol_m) > 0.90_dp .and. decay_pass .and. xi > 0.0_dp .and. &
                 splitting_pass .and. ldos_pass
    local_stat = 0
    if (.not. tier1_pass .or. .not. tier2_pass .or. .not. tier3_pass) local_stat = 1
    if (local_stat /= 0) then
      if (trim(cw_cfg%finite_solver) == 'FEAST') then
        local_msg = 'FEAST physical Tier 2 remains uncertified for original lattice blocks; canonical-reference gap/sign diagnostics are separate'
      else
        local_msg = 'one or more Stage 1 acceptance tiers failed'
      end if
    end if
    call write_stage1_certificate_json(cw_cfg, basis, b_cert, bc, tier1_pass, tier2_pass, tier3_pass, &
                                       phs_res, m_low, m_high, pf0_low, pfpi_low, pf0_high, pfpi_high, &
                                       e_zero, isolation, loc_l, loc_r, overlap, eh_balance, xi_residual, &
                                       pol_m, xi, decay_res, decay_pass, splitting_pass, splitting_turns, &
                                       lengths, splittings, ldos_l0, ldos_c0, ldos_r0, ldos_ratio, &
                                       ldos_gap_window, ldos_center_max, ldos_gap_ratio, ldos_pass, &
                                       workers_used, local_stat == 0,ldos_window_valid=ldos_window_valid, &
                                       selected_gap=selected_field_gap,lattice_candidate=lattice_candidate, &
                                       lattice_evaluations=lattice_evaluations,lattice_trim_status=lattice_trim_status, &
                                       lattice_gap_status=lattice_gap_status,reference_pf_zero=reference_pf_zero, &
                                       reference_pf_pi=reference_pf_pi,phs_defect=phs_defect,reference_status=reference_status)

    if (present(certificate_pass)) certificate_pass = local_stat == 0
    if (present(err_stat)) err_stat = local_stat
    if (present(err_msg)) err_msg = trim(local_msg)

    deallocate(kz, evals, gamma_l, gamma_r, z_grid, p_l, p_r, p_m)
    deallocate(e_grid, rho_l, rho_c, rho_r, finite_evals, finite_eigenvectors, lengths, splittings)
  end subroutine emit_stage1_artifacts

  ! JSON fragment for an enclosing certificate. The caller owns provenance:
  ! these are the measured intervals from the same original block extraction.
  ! A canonical-reference diagnostic never certifies original class-D physics.
  subroutine write_selected_field_lattice_json(u,bx,a_z,candidate,global_gap, &
      evaluations,trim_status,gap_status,pf_zero,pf_pi,defect,reference_status)
    integer, intent(in) :: u,candidate,evaluations,trim_status,gap_status,reference_status
    real(dp), intent(in) :: bx,a_z
    type(real_interval_t), intent(in) :: global_gap,pf_zero,pf_pi,defect
    type(real_interval_t) :: reference_gap
    integer :: sign_zero,sign_pi,product
    logical :: provenance_valid,gap_valid,bounds_valid,endpoints_valid,reference_gap_valid,resolved
    provenance_valid=ieee_is_finite(bx).and.ieee_is_finite(a_z).and.a_z>0.0_dp
    gap_valid=provenance_valid.and.gap_status==gap_success.and.evaluations>=3
    gap_valid=gap_valid.and.interval_ok(global_gap).and.global_gap%lo>0.0_dp
    bounds_valid=provenance_valid.and.reference_status==interval_success
    bounds_valid=bounds_valid.and.interval_ok(pf_zero).and.interval_ok(pf_pi).and.interval_ok(defect)
    bounds_valid=bounds_valid.and.defect%lo==0.0_dp
    sign_zero=0;sign_pi=0;product=0
    if(bounds_valid)then
      if(pf_zero%lo>0.0_dp)sign_zero=1
      if(pf_zero%hi<0.0_dp)sign_zero=-1
      if(pf_pi%lo>0.0_dp)sign_pi=1
      if(pf_pi%hi<0.0_dp)sign_pi=-1
    endif
    endpoints_valid=sign_zero/=0.and.sign_pi/=0
    reference_gap=real_interval_t()
    reference_gap_valid=.false.
    if(bounds_valid.and.gap_valid) &
      call enclose_selected_reference_gap(global_gap,defect,reference_gap,reference_gap_valid)
    resolved=endpoints_valid.and.reference_gap_valid
    if(resolved)product=sign_zero*sign_pi
    write(u,'(a)') '  "selected_field_lattice": {'
    write(u,'(a)') '    "source": "same_original_finite_wire_blocks",'
    write(u,'(a)') '    "original_blocks_modified": false,'
    write(u,'(a)') '    "original_class_d_certified": false,'
    call write_json_finite_number(u,'field_T',bx)
    call write_json_finite_number(u,'pitch_A',a_z)
    write(u,'(a,i0,a)') '    "trim_candidate": ',candidate,','
    write(u,'(a,i0,a)') '    "trim_status": ',trim_status,','
    write(u,'(a,i0,a)') '    "gap_status": ',gap_status,','
    write(u,'(a,i0,a)') '    "evaluation_count": ',evaluations,','
    write(u,'(a,a,a)') '    "global_gap_certified": ',trim(json_bool(gap_valid)),','
    call write_json_interval(u,'global_gap_eV',global_gap,gap_valid)
    write(u,'(a)') '    "reference": {'
    write(u,'(a)') '      "scope": "canonical_reference",'
    write(u,'(a)') '      "physical_certificate": false,'
    write(u,'(a,i0,a)') '      "status": ',reference_status,','
    write(u,'(a,a,a)') '      "endpoints_certified": ',trim(json_bool(endpoints_valid)),','
    write(u,'(a,a,a)') '      "gap_certified": ',trim(json_bool(reference_gap_valid)),','
    write(u,'(a,a,a)') '      "resolved": ',trim(json_bool(resolved)),','
    call write_json_interval(u,'pf_zero',pf_zero,bounds_valid)
    call write_json_interval(u,'pf_pi',pf_pi,bounds_valid)
    call write_json_interval(u,'phs_defect_bound_eV',defect,bounds_valid)
    call write_json_interval(u,'gap_eV',reference_gap,reference_gap_valid)
    write(u,'(a,i0)') '      "sign_product": ',product
    write(u,'(a)') '    }'
    write(u,'(a)') '  },'
  end subroutine write_selected_field_lattice_json

  subroutine write_json_finite_number(u,key,value)
    integer,intent(in)::u
    character(len=*),intent(in)::key
    real(dp),intent(in)::value
    if(ieee_is_finite(value))then
      write(u,'(a,a,a,es26.17e3,a)') '    "',key,'": ',value,','
    else
      write(u,'(a,a,a)') '    "',key,'": null,'
    endif
  end subroutine write_json_finite_number

  subroutine write_json_interval(u,key,bound,valid)
    integer,intent(in)::u
    character(len=*),intent(in)::key
    type(real_interval_t),intent(in)::bound
    logical,intent(in)::valid
    if(valid.and.interval_ok(bound))then
      write(u,'(a,a,a,es26.17e3,a,es26.17e3,a)') '    "',key,'": [',bound%lo,', ',bound%hi,'],'
    else
      write(u,'(a,a,a)') '    "',key,'": null,'
    endif
  end subroutine write_json_interval

  ! Keep the JSON writer local to this module.  The certificate contains only
  ! scalar/array values already computed above, so a serialization dependency
  ! would add no useful seam.
  subroutine write_stage1_certificate_json(cw_cfg, basis, b_cert, bc, tier1_pass, tier2_pass, tier3_pass, &
                                           phs_res, m_low, m_high, pf0_low, pfpi_low, pf0_high, pfpi_high, &
                                           e_zero, isolation, loc_l, loc_r, overlap, eh_balance, xi_residual, &
                                           pol_m, xi, decay_res, decay_pass, splitting_pass, splitting_turns, &
                                           lengths, splittings, ldos_l0, ldos_c0, ldos_r0, ldos_ratio, &
                                           ldos_gap_window, ldos_center_max, ldos_gap_ratio, ldos_pass, &
                                           workers_used, overall_pass,ldos_window_valid,selected_gap,lattice_candidate, &
                                           lattice_evaluations,lattice_trim_status,lattice_gap_status, &
                                           reference_pf_zero,reference_pf_pi,phs_defect,reference_status)
    type(controlled_wire_config_t), intent(in) :: cw_cfg
    type(mode_projection_basis_t), intent(in) :: basis
    real(kind=dp), intent(in) :: b_cert, bc, phs_res
    logical, intent(in) :: tier1_pass, tier2_pass, tier3_pass, decay_pass, splitting_pass, ldos_pass, overall_pass
    integer, intent(in) :: m_low, m_high
    real(kind=dp), intent(in) :: pf0_low, pfpi_low, pf0_high, pfpi_high
    real(kind=dp), intent(in) :: e_zero, isolation, loc_l, loc_r, overlap, eh_balance, xi_residual
    real(kind=dp), intent(in) :: pol_m, xi, decay_res, ldos_gap_window, ldos_center_max, ldos_gap_ratio
    real(kind=dp), intent(in) :: lengths(:), splittings(:), ldos_l0, ldos_c0, ldos_r0, ldos_ratio
    logical, intent(in), optional :: ldos_window_valid
    type(real_interval_t), intent(in) :: selected_gap,reference_pf_zero,reference_pf_pi,phs_defect
    integer, intent(in) :: lattice_candidate,lattice_evaluations,lattice_trim_status,lattice_gap_status,reference_status
    integer, intent(in) :: splitting_turns, workers_used
    integer :: u, io_stat, i
    character(len=5) :: t1, t2, t3, td, ts, tl, ok

    t1 = json_bool(tier1_pass)
    t2 = json_bool(tier2_pass)
    t3 = json_bool(tier3_pass)
    td = json_bool(decay_pass)
    ts = json_bool(splitting_pass)
    tl = json_bool(ldos_pass)
    ok = json_bool(overall_pass)
    open(newunit=u, file='output/topology_stage1_numerical_certificate.json', status='replace', &
         action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'write_stage1_certificate_json: failed to open certificate'

    write(u, '(A)') '{'
    write(u, '(A)') '  "schema": "controlled-majorana-stage1-v1",'
    write(u, '(A)') '  "stage": 1,'
    write(u, '(A,A,A)') '  "status": "', trim(merge('PASS', 'FAIL', overall_pass)), '",'
    write(u, '(A,A,A)') '  "verdict": "', trim(merge('PASS', 'FAIL', overall_pass)), '",'
    write(u, '(A,A,A)') '  "overall_pass": ', trim(ok), ','
    write(u, '(A)') '  "metadata": {'
    write(u, '(A)') '    "material": "InAs",'
    write(u, '(A)') '    "confinement": "controlled_wire",'
    if (trim(cw_cfg%finite_solver) == 'FEAST') then
      write(u, '(A)') '    "solver": "native FEAST ENERGY windows",'
      write(u, '(A)') '    "finite_solver": "FEAST",'
      write(u, '(A)') '    "finite_ldos_method": "complete recursive block resolvent",'
    else
      write(u, '(A)') '    "solver": "dense LAPACK zheev",'
      write(u, '(A)') '    "finite_solver": "DENSE",'
      write(u, '(A)') '    "finite_ldos_method": "full dense eigensystem spectral sum",'
    end if
    write(u, '(A)') '    "magnetic_field_axis": "x",'
    write(u, '(A)') '    "orbital_coupling": "disabled",'
    write(u, '(A)') '    "length_unit": "Angstrom",'
    write(u, '(A)') '    "energy_unit": "eV",'
    write(u, '(A,ES22.14E3,A)') '    "length_z_A": ', cw_cfg%length_z, ','
    write(u, '(A,ES22.14E3,A)') '    "a_z_A": ', cw_cfg%a_z, ','
    write(u, '(A,I0,A)') '    "num_modes": ', basis%num_modes, ','
    write(u, '(A,ES22.14E3,A)') '    "B_cert_T": ', b_cert, ','
    write(u, '(A,ES22.14E3,A)') '    "B_c_T": ', bc, ','
    write(u, '(A,ES22.14E3,A)') '    "alpha_rashba_eV_A": ', cw_cfg%alpha_rashba, ','
    write(u, '(A,ES22.14E3,A)') '    "delta_zero_meV": ', cw_cfg%delta_zero, ','
    write(u, '(A,ES22.14E3,A)') '    "chemical_potential_offset_meV": ', cw_cfg%chemical_potential_offset, ','
    write(u, '(A,I0)') '    "workers_used": ', workers_used
    write(u, '(A)') '  },'
    write(u, '(A)') '  "tier1_normal_state": {'
    write(u, '(A,ES22.14E3,A)') '    "hermiticity_residual_eV": ', basis%hermiticity_residual, ','
    write(u, '(A,ES22.14E3,A)') '    "kramers_residual_eV": ', basis%kramers_residual, ','
    write(u, '(A,ES22.14E3,A)') '    "minimum_cb_purity": ', basis%min_purity, ','
    write(u, '(A)') '    "tolerances": {'
    write(u, '(A)') '      "hermiticity_residual_eV_lt": 1.0e-12,'
    write(u, '(A)') '      "kramers_residual_eV_lt": 1.0e-06,'
    write(u, '(A,ES22.14E3)') '      "minimum_cb_purity_ge": ', cw_cfg%tolerance_purity
    write(u, '(A,A)') '    }, "pass": ', trim(t1)
    write(u, '(A)') '  },'
    write(u, '(A)') '  "tier2_bulk_bdg": {'
    write(u, '(A,ES22.14E3,A)') '    "cross_momentum_phs_residual_eV": ', phs_res, ','
    write(u, '(A,ES22.14E3,A)') '    "pfaffian_low_zero": ', pf0_low, ','
    write(u, '(A,ES22.14E3,A)') '    "pfaffian_low_pi": ', pfpi_low, ','
    write(u, '(A,ES22.14E3,A)') '    "pfaffian_high_zero": ', pf0_high, ','
    write(u, '(A,ES22.14E3,A)') '    "pfaffian_high_pi": ', pfpi_high, ','
    write(u, '(A,I0,A)') '    "invariant_low": ', m_low, ','
    write(u, '(A,I0,A)') '    "invariant_high": ', m_high, ','
    write(u, '(A)') '    "tolerances": {'
    write(u, '(A)') '      "cross_momentum_phs_residual_eV_lt": 1.0e-12,'
    write(u, '(A)') '      "invariant_low": 1,'
    write(u, '(A)') '      "invariant_high": -1'
    write(u, '(A,A)') '    }, "pass": ', trim(t2)
    write(u, '(A)') '  },'
    call write_selected_field_lattice_json(u,b_cert,cw_cfg%a_z,lattice_candidate,selected_gap, &
      lattice_evaluations,lattice_trim_status,lattice_gap_status,reference_pf_zero,reference_pf_pi, &
      phs_defect,reference_status)
    write(u, '(A)') '  "tier3_finite_wire_majorana": {'
    write(u, '(A,ES22.14E3,A)') '    "near_zero_pair_max_eV": ', e_zero, ','
    write(u, '(A,ES22.14E3,A)') '    "gap_isolation_ratio": ', isolation, ','
    write(u, '(A,ES22.14E3,A)') '    "localization_left_half": ', loc_l, ','
    write(u, '(A,ES22.14E3,A)') '    "localization_right_half": ', loc_r, ','
    write(u, '(A,ES22.14E3,A)') '    "left_right_overlap": ', overlap, ','
    write(u, '(A,ES22.14E3,A)') '    "electron_hole_balance_max": ', eh_balance, ','
    write(u, '(A,ES22.14E3,A)') '    "finite_wire_xi_residual": ', xi_residual, ','
    write(u, '(A,ES22.14E3,A)') '    "majorana_polarization_half": ', pol_m, ','
    write(u, '(A,ES22.14E3,A)') '    "coherence_length_A": ', xi, ','
    write(u, '(A,ES22.14E3,A)') '    "decay_log_rmse": ', decay_res, ','
    write(u, '(A)') '    "decay": {'
    write(u, '(A,ES22.14E3,A)') '      "log_rmse_max": 5.0e-01,'
    write(u, '(A,A)') '      "pass": ', trim(td)
    write(u, '(A)') '    },'
    write(u, '(A)') '    "length_splitting": {'
    write(u, '(A,I0,A)') '      "points": ', size(lengths), ','
    write(u, '(A,I0,A)') '      "turning_points": ', splitting_turns, ','
    write(u, '(A,ES22.14E3,A)') '      "length_start_A": ', lengths(1), ','
    write(u, '(A,ES22.14E3,A)') '      "length_end_A": ', lengths(size(lengths)), ','
    write(u, '(A,ES22.14E3,A)') '      "splitting_min_eV": ', minval(splittings), ','
    write(u, '(A,ES22.14E3,A)') '      "splitting_max_eV": ', maxval(splittings), ','
    write(u, '(A)') '      "lengths_A": ['
    do i = 1, size(lengths)
      if (i < size(lengths)) then
        write(u, '(A,ES22.14E3,A)') '        ', lengths(i), ','
      else
        write(u, '(A,ES22.14E3)') '        ', lengths(i)
      end if
    end do
    write(u, '(A)') '      ],'
    write(u, '(A)') '      "splittings_eV": ['
    do i = 1, size(splittings)
      if (i < size(splittings)) then
        write(u, '(A,ES22.14E3,A)') '        ', splittings(i), ','
      else
        write(u, '(A,ES22.14E3)') '        ', splittings(i)
      end if
    end do
    write(u, '(A)') '      ],'
    write(u, '(A)') '      "tolerances": {"minimum_turning_points": 2, "envelope": "decreasing"},'
    write(u, '(A,A)') '      "pass": ', trim(ts)
    write(u, '(A)') '    },'
    write(u, '(A)') '    "ldos": {'
    if(present(ldos_window_valid)) then
      write(u,'(A)') '      "window_source": "same_block_global_gap_upper_bound",'
      write(u,'(A,A,A)') '      "window_valid": ',trim(json_bool(ldos_window_valid)),','
      write(u,'(A)') '      "continuous_coverage_certified": false,'
      write(u,'(A)') '      "sample_enclosures_certified": false,'
    endif
    write(u, '(A,ES22.14E3,A)') '      "broadening_eV": 1.0e-06,'
    write(u, '(A,ES22.14E3,A)') '      "bulk_gap_window_max_abs_eV": ', ldos_gap_window, ','
    write(u, '(A,ES22.14E3,A)') '      "left_zero_bias": ', ldos_l0, ','
    write(u, '(A,ES22.14E3,A)') '      "center_zero_bias": ', ldos_c0, ','
    write(u, '(A,ES22.14E3,A)') '      "right_zero_bias": ', ldos_r0, ','
    write(u, '(A,ES22.14E3,A)') '      "center_to_end_ratio": ', ldos_ratio, ','
    write(u, '(A,ES22.14E3,A)') '      "center_max_in_gap": ', ldos_center_max, ','
    write(u, '(A,ES22.14E3,A)') '      "center_max_to_end_ratio": ', ldos_gap_ratio, ','
    write(u, '(A)') '      "tolerances": {"both_end_zero_bias_positive": true, ' // &
      '"center_to_end_ratio_lt": 1.0e-04, "center_max_to_end_ratio_lt": 1.0e-04},'
    write(u, '(A,A)') '      "pass": ', trim(tl)
    write(u, '(A)') '    },'
    write(u, '(A)') '    "tolerances": {"near_zero_pair_max_eV_lt": 1.0e-06, ' // &
      '"gap_isolation_ratio_gt": 1.0e+02, "localization_each_gt": 0.95, ' // &
      '"overlap_lt": 0.05, "electron_hole_balance_lt": 1.0e-12, ' // &
      '"xi_residual_lt": 1.0e-12, "abs_polarization_gt": 0.90},'
    write(u, '(A,A)') '    "pass": ', trim(t3)
    write(u, '(A)') '  },'
    write(u, '(A)') '  "residuals": {'
    write(u, '(A,ES22.14E3,A)') '    "hermiticity_eV": ', basis%hermiticity_residual, ','
    write(u, '(A,ES22.14E3,A)') '    "kramers_eV": ', basis%kramers_residual, ','
    write(u, '(A,ES22.14E3,A)') '    "phs_eV": ', phs_res, ','
    write(u, '(A,ES22.14E3,A)') '    "finite_wire_xi_eV": ', xi_residual, ','
    write(u, '(A,ES22.14E3)') '    "decay_log_rmse": ', decay_res
    write(u, '(A)') '  },'
    write(u, '(A)') '  "artifacts": ['
    write(u, '(A)') '    "bulk_bdg_dispersion.dat",'
    write(u, '(A)') '    "bulk_bdg_spectral.dat",'
    write(u, '(A)') '    "bulk_bdg_minigap_sweep.dat",'
    write(u, '(A)') '    "finite_wire_spectrum.dat",'
    write(u, '(A)') '    "finite_wire_majorana_profiles.dat",'
    write(u, '(A)') '    "finite_wire_ldos_ends.dat",'
    write(u, '(A)') '    "selected_field_lattice_witness.dat",'
    write(u, '(A)') '    "topology_stage1_numerical_certificate.json"'
    write(u, '(A)') '  ]'
    write(u, '(A)') '}'
    close(u)
  end subroutine write_stage1_certificate_json

  character(len=5) function json_bool(value)
    logical, intent(in) :: value
    if (value) then
      json_bool = 'true '
    else
      json_bool = 'false'
    end if
  end function json_bool

  ! A separate partial run never treats existing full artifacts as fresh evidence.
  subroutine begin_selected_ldos_verification()
    call write_ldos_verification_manifest('RUNNING',-1)
  end subroutine

  subroutine emit_selected_ldos_verification(basis,cfg,bx,status,message)
    type(mode_projection_basis_t),intent(in)::basis
    type(controlled_wire_config_t),intent(in)::cfg
    real(dp),intent(in)::bx
    integer,intent(out)::status
    character(*),intent(out)::message
    type(real_interval_t)::gap,left,center,ratio,cover,right,min_ratio,ratio_cover
    real(dp)::pitch,window
    integer::sites
    logical::rejected
    call write_ldos_verification_manifest('RUNNING',-1)
    call resolve_finite_wire_grid(cfg,n_z_out=sites,a_z_out=pitch)
    call diagnose_selected_field_ldos(basis,cfg,bx,pitch,sites,1.0e-6_dp, &
      gap,window,left,center,ratio,cover,rejected,status,right=right,min_ratio=min_ratio,ratio_cover=ratio_cover, &
      lattice_witness_file='output/selected_ldos_verification/lattice_reference.dat')
    call write_selected_field_ldos_witness('output/selected_ldos_verification/witness.dat', &
      bx,pitch,sites,1.0e-6_dp,window,left,center,ratio,cover,status, &
      right=right,min_ratio=min_ratio,ratio_cover=ratio_cover)
    if(status==0) call write_selected_ldos_blocks(basis,cfg,bx,pitch,sites,1.0e-6_dp)
    if(status==0 .and. rejected)then
      call write_ldos_verification_manifest('REJECTED',status,all_contacts_certified=.true.)
      message='Selected-field LDOS gate rejected; partial verification only'
    else
      call write_ldos_verification_manifest('INCONCLUSIVE',status,all_contacts_certified=status==0)
      message='Selected-field verification inconclusive; no positive certificate'
    end if
  end subroutine

  ! Round-trip coefficients identify the represented model for independent
  ! diagnostics. Reuse the exact extractor; never repair or transform blocks.
  subroutine write_selected_ldos_blocks(basis,cfg,bx,pitch,sites,eta)
    type(mode_projection_basis_t),intent(in)::basis
    type(controlled_wire_config_t),intent(in)::cfg
    real(dp),intent(in)::bx,pitch,eta
    integer,intent(in)::sites
    complex(dp),allocatable::onsite(:,:),hopping(:,:)
    integer::dim,u,i,j,io_stat
    dim=4*basis%num_modes
    allocate(onsite(dim,dim),hopping(dim,dim))
    call extract_finite_wire_blocks(basis,cfg,bx,pitch,onsite,hopping)
    open(newunit=u,file='output/selected_ldos_verification/blocks.dat',status='replace', &
      action='write',iostat=io_stat)
    if(io_stat/=0)error stop 'LDOS verification: failed to open raw block witness'
    write(u,'(A)')'schema = selected-ldos-blocks-v1'
    write(u,'(A,I0)')'block_dimension = ',dim
    write(u,'(A,I0)')'sites = ',sites
    write(u,'(A,ES26.17E3)')'selected_field_T = ',bx
    write(u,'(A,ES26.17E3)')'pitch_A = ',pitch
    write(u,'(A,ES26.17E3)')'eta_eV = ',eta
    do j=1,dim
      do i=1,dim
        write(u,'(A,2(1X,I0),2(1X,ES26.17E3))')'A',i,j,real(onsite(i,j),dp),aimag(onsite(i,j))
        write(u,'(A,2(1X,I0),2(1X,ES26.17E3))')'T',i,j,real(hopping(i,j),dp),aimag(hopping(i,j))
      end do
    end do
    close(u)
  end subroutine

  subroutine write_ldos_verification_manifest(verdict,status,all_contacts_certified)
    character(*),intent(in)::verdict
    integer,intent(in)::status
    logical,intent(in),optional::all_contacts_certified
    logical::complete_contacts
    integer::u,io_stat
    complete_contacts=.false.
    if(present(all_contacts_certified))complete_contacts=all_contacts_certified
    complete_contacts=complete_contacts .and. status==0 .and. trim(verdict)/='RUNNING'
    call execute_command_line('mkdir -p output/selected_ldos_verification',exitstat=io_stat)
    if(io_stat/=0)error stop 'LDOS verification: failed to create output directory'
    open(newunit=u,file='output/selected_ldos_verification/manifest.json',status='replace', &
      action='write',iostat=io_stat)
    if(io_stat/=0)error stop 'LDOS verification: failed to open manifest'
    write(u,'(A)')'{'
    write(u,'(A)')'  "schema": "controlled-majorana-selected-ldos-v1",'
    write(u,'(A)')'  "scope": "represented_finite_wire",'
    write(u,'(A,A,A)')'  "verdict": "',verdict,'",'
    write(u,'(A,I0,A)')'  "diagnostic_status": ',status,','
    write(u,'(A)')'  "complete_stage1": false,'
    write(u,'(A)')'  "positive_majorana_certificate": false,'
    write(u,'(A)')'  "original_class_d_certified": false,'
    if(complete_contacts)then
      write(u,'(A)')'  "right_contact": "certified_zero_bias",'
    else
      write(u,'(A)')'  "right_contact": "not_computed",'
    endif
    write(u,'(A,A,A)')'  "zero_bias_all_contacts_certified": ',trim(json_bool(complete_contacts)),','
    write(u,'(A,A,A)')'  "all_contacts_continuous_ratio_enclosed": ',trim(json_bool(complete_contacts)),','
    write(u,'(A)')'  "finite_spectrum": "not_computed",'
    write(u,'(A)')'  "decay": "not_computed",'
    write(u,'(A)')'  "splitting_sweep": "not_computed",'
    write(u,'(A)')'  "topological_invariant": "not_computed",'
    write(u,'(A)')'  "other_output_artifacts": "excluded_from_this_run",'
    if(trim(verdict)/='RUNNING' .and. status==0)then
      write(u,'(A)')'  "canonical_reference": "enclosures_computed",'
      write(u,'(A)')'  "artifacts": ["witness.dat", "blocks.dat", "lattice_reference.dat"]'
    else
      write(u,'(A)')'  "canonical_reference": "not_computed",'
      write(u,'(A)')'  "artifacts": []'
    end if
    write(u,'(A)')'}'
    close(u)
  end subroutine

  subroutine write_stage1_failure_certificate(reason)
    character(len=*), intent(in) :: reason
    integer :: u, io_stat
    call execute_command_line('mkdir -p output', exitstat=io_stat)
    open(newunit=u, file='output/topology_stage1_numerical_certificate.json', status='replace', &
         action='write', iostat=io_stat)
    if (io_stat /= 0) error stop 'write_stage1_failure_certificate: failed to open certificate'
    write(u, '(A)') '{'
    write(u, '(A)') '  "schema": "controlled-majorana-stage1-v1",'
    write(u, '(A)') '  "stage": 1,'
    write(u, '(A)') '  "status": "FAIL",'
    write(u, '(A)') '  "verdict": "FAIL",'
    write(u, '(A)') '  "overall_pass": false,'
    write(u, '(A,A,A)') '  "error": "', trim(reason), '",'
    write(u, '(A)') '  "tier1_normal_state": {"pass": false},'
    write(u, '(A)') '  "tier2_bulk_bdg": {"pass": false},'
    write(u, '(A)') '  "tier3_finite_wire_majorana": {"pass": false},'
    write(u, '(A)') '  "artifacts": []'
    write(u, '(A)') '}'
    close(u)
  end subroutine write_stage1_failure_certificate


end module controlled_majorana_wire
