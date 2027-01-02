! Manual normal-state control for the 13x13 strained wire, all energies in eV.
program wire_bdg_doublet
  use definitions, only: dp, simulation_config, validate_semantic, mu_B
  use input_parser, only: read_config
  use bdg_hamiltonian, only: build_bdg_hamiltonian_1d
  use wire_setup_mod, only: wire_setup, wire_setup_init, wire_setup_free
  use sparse_matrices, only: csr_matrix, csr_to_dense_work, csr_free
  use linalg, only: zheev
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer, parameter :: n = 1352
  real(dp), parameter :: fields(*) = [0._dp, 2.8_dp, 5._dp, 5.5_dp, 6._dp]
  type(simulation_config) :: cfg
  type(csr_matrix) :: csr
  complex(dp), allocatable :: matrix(:,:), work(:)
  complex(dp) :: query(1)
  real(dp) :: e(n), rwork(3*n), pair(2), center, splitting, gap, delta, gap0, cutoff, q, bound
  integer :: i, info

  call read_config(cfg)
  call validate_semantic(cfg, 'topologicalAnalysis')
  if (cfg%grid%nx /= 13 .or. cfg%grid%ny /= 13 .or. cfg%bdg%kz /= 0 .or. &
      cfg%bdg%mu /= 0.6492_dp .or. cfg%bdg%delta_0 /= 0.0002_dp .or. cfg%bdg%g_factor /= 15) &
    error stop 'expected the 13x13 wire at kz=0, mu=0.6492, delta=0.0002 and g=15'
  delta = cfg%bdg%delta_0
  allocate(matrix(2*n,2*n))
  call zheev('N','L',n,matrix,2*n,e,query,-1,rwork,info)
  if (info /= 0) error stop 'ZHEEV workspace query failed'
  allocate(work(nint(real(query(1),dp))))
  print '(A)', '# Bx_T center_eV splitting_eV bare_eV predicted_gap_eV suppression_percent'
  do i = 1, size(fields)
    block
    type(wire_setup) :: setup
    cfg%bdg%B_vec = [fields(i), 0._dp, 0._dp]
    call wire_setup_init(setup, cfg)
    call build_bdg_hamiltonian_1d(csr, cfg, setup%profile_2d, setup%kpterms_2d, 0._dp, &
      cfg%bdg%mu, delta, setup%ws, cfg%bdg%B_vec, cfg%bdg%g_factor)
    if (csr%nrows /= 2*n) error stop 'incorrect BdG dimension'
    call csr_to_dense_work(csr, matrix, 2*n)
    call csr_free(csr)
    call wire_setup_free(setup)
    end block
    ! The electron block retains the full matrix stride and includes -mu.
    call zheev('N','L',n,matrix,2*n,e,work,size(work),rwork,info)
    if (info /= 0) error stop 'normal diagonalization failed'
    if (.not. all(ieee_is_finite(e))) error stop 'nonfinite normal energy'
    if (count(abs(e) <= 0.005_dp) /= 2) error stop 'expected one isolated doublet'
    pair = pack(e, abs(e) <= 0.005_dp)
    center = sum(pair)/2
    splitting = pair(2) - pair(1)
    gap = abs(2*hypot(center,delta) - splitting)
    if (i == 1) then
      gap0 = gap
      ! A normalized electron trial state upper-bounds G(0)/4 by ||H psi||/2.
      cutoff = hypot(minval(abs(pair)),delta)/2
    end if
    print '(F4.1,5(1X,ES20.12))', fields(i), center+cfg%bdg%mu, splitting, &
      abs(cfg%bdg%g_factor)*mu_B*fields(i), gap, 100*(1-gap/gap0)
    if (fields(i) == 2.8_dp) then
      q = minval(abs(e), mask=abs(e)>0.005_dp)
      if (pair(2) >= 0 .or. q <= delta+cutoff) error stop 'exclusion hypotheses fail'
      bound = delta**2/(q-delta-cutoff)
      print '(A,4(1X,ES20.12))', '# cutoff_eV q_eV correction_eV margin_eV', &
        cutoff, q, bound, -pair(2)-bound-cutoff
    end if
  end do
end program wire_bdg_doublet
