program bdg_run_directory
  use outputFunctions, only: create_bdg_run_directory
  implicit none
  character(len=:), allocatable :: path
  call create_bdg_run_directory(path)
  print '(A)', path
end program
