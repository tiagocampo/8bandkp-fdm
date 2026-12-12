program probe_controlled_wire_sparse
  use definitions, only: dp, simulation_config
  use input_parser, only: read_config
  use controlled_majorana_wire, only: controlled_wire_config_t, mode_projection_basis_t, &
    get_controlled_wire_config, build_mode_projection_basis, free_mode_projection_basis, &
    build_projected_pairing, assemble_finite_wire_hamiltonian
  use finite_chain_sparse, only: build_block_chain_csr, lorentzian_omitted_tail_bound, block_chain_ldos
  use controlled_majorana_wire, only: compute_finite_wire_ldos_from_eigensystem
  use sparse_matrices, only: csr_matrix, csr_to_dense_work
  use eigensolver, only: eigensolver_base, eigensolver_config, eigensolver_result, &
    make_eigensolver, eigensolver_result_free, EIGEN_MODE_ENERGY, EIGEN_PROVENANCE_ENERGY
  use linalg, only: zheev, mkl_set_num_threads_local
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none

  type(simulation_config) :: cfg
  type(controlled_wire_config_t) :: cw
  type(mode_projection_basis_t) :: basis
  type(csr_matrix) :: sparse_h
  type(eigensolver_config) :: solver_cfg
  type(eigensolver_result) :: result
  class(eigensolver_base), allocatable :: solver
  complex(dp), allocatable :: dense_two(:,:), dense_chain(:,:), block_dense(:,:), work(:)
  complex(dp), allocatable :: eig_residual(:,:), gram_error(:,:)
  real(dp), allocatable :: dense_evals(:), rwork(:)
  complex(dp), allocatable :: onsite(:,:), hopping(:,:)
  real(dp), allocatable :: energies(:), left_ref(:), center_ref(:), right_ref(:)
  real(dp), allocatable :: left_ldos(:), center_ldos(:), right_ldos(:)
  real(dp), allocatable :: site_ldos(:,:,:)
  real(dp) :: pitch, emin, emax, eta, max_diff, lower, selected_weight, missing_weight
  real(dp) :: phs_error, tolerance, bound, eigen_residual, orthogonality
  real(dp) :: residual_fro, orthogonality_fro, eta_amplified_residual, parity_abs_limit
  real(dp) :: builder_field_x
  integer :: n_sites, dim_site, n, info, err, ios, i, j, count_dense, count_sparse, stat
  character(64) :: arg
  character(16) :: mode
  logical :: small

  if (command_argument_count() < 4 .or. command_argument_count() > 5) &
    error stop 'usage: probe n_sites pitch_A emin_eV emax_eV [ldos]'
  mode='feast'
  if(command_argument_count()==5) then
    call get_command_argument(5,mode)
    if(trim(mode)/='ldos') error stop 'optional mode must be ldos'
  end if
  call get_command_argument(1, arg); read(arg, *, iostat=ios) n_sites
  if (ios /= 0 .or. n_sites < 2) error stop 'invalid n_sites'
  call get_command_argument(2, arg); read(arg, *, iostat=ios) pitch
  if (ios /= 0 .or. .not. ieee_is_finite(pitch) .or. pitch <= 0.0_dp) error stop 'invalid pitch'
  call get_command_argument(3, arg); read(arg, *, iostat=ios) emin
  if (ios /= 0 .or. .not. ieee_is_finite(emin)) error stop 'invalid emin'
  call get_command_argument(4, arg); read(arg, *, iostat=ios) emax
  if (ios /= 0 .or. .not. ieee_is_finite(emax) .or. emax <= emin) error stop 'invalid emax'

  stat = mkl_set_num_threads_local(1)
  call read_config(cfg)
  builder_field_x=cfg%bdg%B_vec(1)
  if(trim(mode)=='ldos') builder_field_x=cfg%b_field%components(1)
  cw = get_controlled_wire_config()
  if (.not. cw%enabled) error stop 'input requires [topology.controlled_wire]'
  call build_mode_projection_basis(cfg, cw, basis, err, arg)
  if (err /= 0) error stop 'controlled projection failed: ' // trim(arg)
  call build_projected_pairing(basis, cw, err, arg)
  if (err /= 0) error stop 'controlled pairing failed: ' // trim(arg)
  print '(A,ES12.4,A,ES12.4,A,ES12.4,A)', 'B_X_T=',builder_field_x, &
    ' G_STAR=',cw%g_star,' MU_OFFSET_MEV=',cw%chemical_potential_offset, &
    ' ZEEMAN_CONVENTION=G_STAR*MU_B*B_X_ON_NORMAL_ELECTRON_SECTOR'

  ! Reuse the unchanged controlled dense builder at two sites. Its diagonal
  ! and upper off-diagonal blocks define every sparse chain site.
  call assemble_finite_wire_hamiltonian(basis, cw, builder_field_x, dense_two, &
    n_z_in=2, a_z_in=pitch, phs_res=phs_error)
  dim_site = size(dense_two,1)/2
  allocate(onsite(dim_site,dim_site), hopping(dim_site,dim_site))
  onsite = dense_two(1:dim_site,1:dim_site)
  hopping = dense_two(1:dim_site,dim_site+1:2*dim_site)
  if (maxval(abs(dense_two(dim_site+1:2*dim_site,dim_site+1:2*dim_site)-onsite)) > &
      1.0e-12_dp * max(1.0_dp,maxval(abs(onsite)))) error stop 'two onsite blocks differ'
  call build_block_chain_csr(onsite, hopping, n_sites, sparse_h, err)
  if (err /= 0) error stop 'sparse block-chain assembly rejected physical blocks'

  small = n_sites <= 40
  if (small) then
    call assemble_finite_wire_hamiltonian(basis, cw, builder_field_x, dense_chain, &
      n_z_in=n_sites, a_z_in=pitch)
    allocate(block_dense(size(dense_chain,1),size(dense_chain,2)))
    call csr_to_dense_work(sparse_h, block_dense, sparse_h%nrows)
    max_diff=maxval(abs(dense_chain-block_dense))
    if (max_diff > 1.0e-12_dp*max(1.0_dp,maxval(abs(dense_chain)))) error stop 'dense/sparse chain mismatch'
    n=size(dense_chain,1)
    allocate(dense_evals(n),rwork(max(1,3*n-2)),work(max(1,2*n-1)))
    call zheev('V','U',n,dense_chain,n,dense_evals,work,size(work),rwork,info)
    if (info /= 0) error stop 'dense reference diagonalization failed'
    allocate(eig_residual(n,n),gram_error(n,n))
    eig_residual=matmul(block_dense,dense_chain)-dense_chain*spread(dense_evals,1,n)
    gram_error=matmul(conjg(transpose(dense_chain)),dense_chain)-identity_matrix(n)
    residual_fro=sqrt(sum(abs(eig_residual)**2))
    orthogonality_fro=sqrt(sum(abs(gram_error)**2))
    eigen_residual=maxval(abs(eig_residual))/max(1.0_dp,maxval(abs(block_dense)))
    orthogonality=maxval(abs(gram_error))
  else
    max_diff=-1.0_dp
  end if

  if(trim(mode)=='ldos') then
    allocate(energies(101))
    do i=1,size(energies)
      energies(i)=-5.0e-4_dp+real(i-1,dp)*1.0e-5_dp
    end do
    eta=1.0e-6_dp
    call block_chain_ldos(onsite,hopping,n_sites,energies,eta,site_ldos,err)
    if(err/=0) error stop 'recursive physical-block LDOS failed'
    call average_contact_ldos(site_ldos,1,n_sites,dim_site,left_ldos)
    call average_contact_ldos(site_ldos,2,n_sites,dim_site,center_ldos)
    call average_contact_ldos(site_ldos,3,n_sites,dim_site,right_ldos)
    if(any(.not.ieee_is_finite(left_ldos)).or.any(.not.ieee_is_finite(center_ldos)).or. &
       any(.not.ieee_is_finite(right_ldos))) error stop 'LDOS contains non-finite values'
    if(any(left_ldos<0.0_dp).or.any(center_ldos<0.0_dp).or.any(right_ldos<0.0_dp)) &
      error stop 'LDOS contains negative values'
    if(small) then
      call compute_finite_wire_ldos_from_eigensystem(dense_evals,dense_chain,energies,n_sites,dim_site,eta, &
        left_ref,center_ref,right_ref)
      print '(A,ES12.4,A,ES12.4)', 'DENSE_EIGENSYSTEM_RELATIVE_RESIDUAL=',eigen_residual, &
        ' ORTHOGONALITY_MAX_ABS=',orthogonality
      eta_amplified_residual=residual_fro/eta**2
      print '(A,ES12.4,A,ES12.4)', 'DENSE_EIGENSYSTEM_RESIDUAL_FRO=',residual_fro, &
        ' REFERENCE_RESIDUAL_ETA_AMPLIFIED=',eta_amplified_residual
      if(.not.ieee_is_finite(eigen_residual).or.eigen_residual>1.0e-12_dp.or. &
         .not.ieee_is_finite(orthogonality).or.orthogonality>1.0e-12_dp) &
        error stop 'dense LDOS reference eigensystem failed residual/orthogonality gate'
      parity_abs_limit=1.0e-6_dp*max(1.0_dp,max(maxval(abs(left_ref)), &
        max(maxval(abs(center_ref)),maxval(abs(right_ref)))))
      print '(A,ES12.4,A,ES12.4,A,ES12.4)', 'LDOS_PARITY_TOLERANCE=',1.0e-6_dp, &
        ' ABSOLUTE_LIMIT=',parity_abs_limit,' DENSE_REFERENCE_MAX_ABS=', &
        max(maxval(abs(left_ref)),max(maxval(abs(center_ref)),maxval(abs(right_ref))))
      call report_parity('left',left_ldos,left_ref)
      call report_parity('center',center_ldos,center_ref)
      call report_parity('right',right_ldos,right_ref)
    end if
    print '(A,I0,A,ES12.4,A,I0,A,ES12.4,A,3(ES12.4,1X))', &
      'LDOS_COMPLETED=1 SITES=',n_sites,' PITCH_A=',pitch,' ENERGY_COUNT=',size(energies), &
      ' ETA_EV=',eta,' ZERO_ENERGY_LEFT_CENTER_RIGHT=',left_ldos(51),center_ldos(51),right_ldos(51)
    if(.not.small) print '(A,ES12.4,A,ES12.4)', 'LDOS_MIN=',minval(site_ldos), &
      ' LDOS_MAX=',maxval(site_ldos)
    call free_mode_projection_basis(basis)
    stop
  end if

  solver_cfg%method='FEAST'; solver_cfg%mode=EIGEN_MODE_ENERGY; solver_cfg%nev=0
  solver_cfg%emin=emin; solver_cfg%emax=emax; solver_cfg%m0=min(64,sparse_h%nrows)
  solver_cfg%max_iter=200; solver_cfg%tol=1.0e-10_dp
  solver=make_eigensolver(solver_cfg)
  call solver%solve_sparse(sparse_h,solver_cfg,result)
  if (.not. result%selection_complete .or. .not. result%numerically_certified) &
    error stop 'FEAST result failed native completeness/certification'
  if (result%provenance /= EIGEN_PROVENANCE_ENERGY .or. result%requested_mode /= EIGEN_MODE_ENERGY) &
    error stop 'FEAST ENERGY provenance missing'
  count_sparse=result%nev_found
  tolerance=max(1.0e-9_dp,100.0_dp*solver_cfg%tol)
  do i=1,count_sparse
    if (result%eigenvalues(i) < emin-tolerance .or. result%eigenvalues(i) > emax+tolerance) &
      error stop 'FEAST returned energy outside requested window'
    if (minval(abs(result%eigenvalues + result%eigenvalues(i))) > tolerance) &
      error stop 'selected spectrum does not close under particle-hole energy pairing'
  end do

  eta=5.0e-5_dp
  if (small) then
    count_dense=count(dense_evals >= emin .and. dense_evals <= emax)
    if (count_dense /= count_sparse) error stop 'dense and sparse ENERGY window counts differ'
    do i=1,count_sparse
      if (minval(abs(dense_evals-result%eigenvalues(i))) > tolerance) error stop 'dense/FEAST window spectra differ'
    end do
    ! Contact-averaged full-Nambu trace LDOS. Trace completeness per averaged
    ! site is dim_site; the bound covers only omitted spectral weight.
    do j=1,3
      selected_weight=0.0_dp
      do i=1,count_sparse
        selected_weight=selected_weight + contact_weight(result%eigenvectors(:,i),j,n_sites,dim_site)
      end do
      missing_weight=max(0.0_dp,real(dim_site,dp)-selected_weight)
      do i=1,3
        select case(i)
        case(1); lower=-5.0e-4_dp
        case(2); lower=0.0_dp
        case(3); lower=5.0e-4_dp
        end select
        block
          real(dp) :: energy, selected_ldos, full_ldos, omitted_ldos, dist
          integer :: state
          energy=lower
          selected_ldos=0.0_dp; full_ldos=0.0_dp
          do state=1,count_sparse
            selected_ldos=selected_ldos+contact_weight(result%eigenvectors(:,state),j,n_sites,dim_site)* &
              eta/(acos(-1.0_dp)*((energy-result%eigenvalues(state))**2+eta**2))
          end do
          do state=1,n
            full_ldos=full_ldos+contact_weight_from_vector(dense_chain(:,state),j,n_sites,dim_site)* &
              eta/(acos(-1.0_dp)*((energy-dense_evals(state))**2+eta**2))
          end do
          dist=minval([abs(energy-emin),abs(energy-emax)])
          call lorentzian_omitted_tail_bound(eta,dist,missing_weight,omitted_ldos,err)
          if (err /= 0) error stop 'omitted LDOS bound failed'
          if (full_ldos < selected_ldos-tolerance .or. &
              full_ldos > selected_ldos+omitted_ldos+tolerance) error stop 'dense LDOS outside sparse interval'
          print '(A,I0,A,ES12.4,A,3(ES12.4,1X))', 'LDOS_CONTACT=',j,' E=',energy, &
            ' LOWER/OMITTED_UPPER/DENSE=',selected_ldos,omitted_ldos,full_ldos
        end block
      end do
    end do
  end if

  print '(A,I0,A,ES12.4,A,2(ES12.4,1X),A,I0,A,I0,A,L1,A,ES12.4)', &
    'SITES=',n_sites,' PITCH_A=',pitch,' WINDOW_Ev=',emin,emax,' DIM=',sparse_h%nrows, &
    ' SELECTED=',count_sparse,' CERTIFIED=',result%numerically_certified,' RESIDUAL=',result%max_scaled_residual
  if (small) print '(A,ES12.4,A,I0,A,I0)', 'DENSE_PARITY_MAX=',max_diff, &
    ' DENSE_WINDOW_COUNT=',count_dense,' SPARSE_WINDOW_COUNT=',count_sparse
  print '(A,ES12.4,A)', 'NUMERICAL_ONLY=1 PHS_BLOCK_RESIDUAL=',phs_error, &
    ' FIELD_INVARIANCE/GLOBAL_GAP/CONVERGENCE/MAJORANA_CRITERIA=UNVERIFIED'

  call eigensolver_result_free(result)
  deallocate(solver)
  call sparse_h%free()
  call free_mode_projection_basis(basis)

contains
  real(dp) function contact_weight(vector,which,nz,db) result(weight)
    complex(dp), intent(in) :: vector(:)
    integer, intent(in) :: which,nz,db
    integer :: first,last,site,edge_width
    edge_width=max(1,nz/20)
    if (which==1) then
      first=1; last=edge_width
    else if (which==2) then
      first=max(1,(nz+1)/2); last=first
    else
      first=nz-edge_width+1; last=nz
    end if
    weight=0.0_dp
    do site=first,last
      weight=weight+sum(abs(vector((site-1)*db+1:site*db))**2)
    end do
    weight=weight/real(last-first+1,dp)
  end function contact_weight

  real(dp) function contact_weight_from_vector(vector,which,nz,db) result(weight)
    complex(dp), intent(in) :: vector(:)
    integer, intent(in) :: which,nz,db
    weight=contact_weight(vector,which,nz,db)
  end function contact_weight_from_vector

  subroutine average_contact_ldos(values,which,nz,db,contact)
    real(dp),intent(in)::values(:,:,:)
    integer,intent(in)::which,nz,db
    real(dp),allocatable,intent(out)::contact(:)
    integer::first,last,jcenter,width,edge
    edge=max(1,nz/20)
    if(which==1) then
      first=1;last=edge
    else if(which==3) then
      first=nz-edge+1;last=nz
    else
      jcenter=max(1,(nz+1)/2);width=max(1,nz/40)
      first=max(1,jcenter-width/2);last=min(nz,first+width-1)
    end if
    allocate(contact(size(values,3)))
    contact=sum(sum(values(:,first:last,:),dim=1),dim=1)/real(last-first+1,dp)
  end subroutine average_contact_ldos

  subroutine report_parity(label,actual,reference)
    character(*),intent(in)::label
    real(dp),intent(in)::actual(:),reference(:)
    real(dp)::difference,scale
    difference=maxval(abs(actual-reference));scale=max(1.0_dp,maxval(abs(reference)))
    if(difference>1.0e-6_dp*scale) error stop 'recursive/dense full-spectrum LDOS parity failed'
    print '(A,A,A,ES12.4)', 'LDOS_PARITY_CONTACT=',trim(label),' MAX_ABS_DIFF=',difference
  end subroutine report_parity
  function identity_matrix(nvalue) result(identity)
    integer,intent(in)::nvalue
    complex(dp)::identity(nvalue,nvalue)
    integer::q
    identity=cmplx(0.0_dp,0.0_dp,dp)
    do q=1,nvalue
      identity(q,q)=cmplx(1.0_dp,0.0_dp,dp)
    end do
  end function identity_matrix
end program probe_controlled_wire_sparse
