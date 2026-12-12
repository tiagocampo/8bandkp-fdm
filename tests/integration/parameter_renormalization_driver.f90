program parameter_renormalization_driver
  use definitions,only:paramStruct,dp
  use parameters,only:paramDatabase
  use,intrinsic::ieee_arithmetic,only:ieee_is_finite
  implicit none
  type(paramStruct)::p(1)
  character(255)::material(1),mode
  integer::status
  if(command_argument_count()/=2)error stop 'parameter driver requires material and default/force'
  call get_command_argument(1,material(1),status=status)
  if(status/=0)error stop 'parameter driver material argument failed'
  call get_command_argument(2,mode,status=status)
  if(status/=0)error stop 'parameter driver mode argument failed'
  if(trim(mode)/='default'.and.trim(mode)/='force')error stop 'parameter driver invalid mode'
  call paramDatabase(material,1,p,force_renormalization=trim(mode)=='force')
  if(.not.all(ieee_is_finite([p(1)%EP,p(1)%P,p(1)%A,p(1)%gamma1,p(1)%gamma2,p(1)%gamma3]))) &
    error stop 'parameter driver received nonfinite derived values'
  write(*,'(a)')'PARAMETERS_FINITE'
  write(*,'(a,es25.17e3)')'KANE_ENERGY_EVP=',p(1)%EP
end program
