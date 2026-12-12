! Stub for the ECMWF yomhook module: the dr_hook profiling interface.
! Setting lhook=.false. disables all profiling calls at compile time (the
! IF (lhook) guard is optimised away by any decent compiler).
module yomhook
  use parkind1, only: jprb, jpim
  implicit none
  logical, parameter :: lhook = .false.
contains
  subroutine dr_hook(cdname, kswitch, pkey)
    character(len=*),     intent(in)    :: cdname
    integer(kind=jpim),   intent(in)    :: kswitch
    real(kind=jprb),      intent(inout) :: pkey
  end subroutine dr_hook
end module yomhook
