program pairing_covariance
  use definitions, only: dp
  use controlled_majorana_wire, only: mode_projection_basis_t, controlled_wire_config_t, &
    build_projected_pairing, free_mode_projection_basis
  use kramers_convention, only: kramers_partner, wire_kramers_phase
  implicit none
  type(mode_projection_basis_t) :: basis
  type(controlled_wire_config_t) :: cfg
  complex(dp) :: original(2,2), rotation(2,2), expected(2,2), phi(8,2)
  real(dp) :: defect, amplitude_error, delta
  integer :: b, stat
  character(256) :: msg

  basis%num_modes=1
  basis%ngrid=1
  basis%ntot=8
  allocate(basis%phi(8,2))
  phi=cmplx(0.0_dp,0.0_dp,dp)
  phi(1,1)=cmplx(0.6_dp,0.0_dp,dp)
  phi(7,1)=cmplx(0.0_dp,0.8_dp,dp)
  do b=1,8
    phi(b,2)=wire_kramers_phase(kramers_partner(b))*conjg(phi(kramers_partner(b),1))
  end do
  basis%phi=phi
  call build_projected_pairing(basis,cfg,stat,msg)
  if(stat/=0) error stop trim(msg)
  original=basis%delta_mode
  delta=cfg%delta_zero*1.0e-3_dp
  amplitude_error=abs(abs(original(1,2))-delta)

  rotation=cmplx(0.0_dp,0.0_dp,dp)
  rotation(1,1)=exp(cmplx(0.0_dp,0.31_dp,dp))
  rotation(2,2)=exp(cmplx(0.0_dp,0.73_dp,dp))
  basis%phi=matmul(phi,rotation)
  call build_projected_pairing(basis,cfg,stat,msg)
  if(stat/=0) error stop trim(msg)
  expected=matmul(conjg(transpose(rotation)),matmul(original,conjg(rotation)))
  defect=maxval(abs(basis%delta_mode-expected))
  write(*,'(A,ES24.16)') 'covariance_error_eV=',defect
  write(*,'(A,ES24.16)') 'full_kernel_amplitude_error_eV=',amplitude_error
  call free_mode_projection_basis(basis)
  if(defect>=1.0e-12_dp) error stop 'pairing violates canonical BdG basis covariance'
  if(amplitude_error>=1.0e-12_dp) error stop 'closed Kramers doublet does not preserve declared full kernel'
end program
