program bdg_legacy_lock
  use, intrinsic :: iso_c_binding, only: c_ptr
  use outputFunctions, only: acquire_bdg_legacy_lock, release_bdg_legacy_lock
  implicit none
  type(c_ptr) :: lock
  call acquire_bdg_legacy_lock(lock)
  call release_bdg_legacy_lock(lock)
end program
