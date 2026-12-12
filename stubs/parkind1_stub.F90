! Stub for the ECMWF parkind1 module: the kind parameters used by CASIM's
! dr_hook instrumentation. When building standalone (outside the UM/ECMWF stack)
! this stub satisfies all USE parkind1 references without linking anything else.
module parkind1
  implicit none
  integer, parameter :: jprb = selected_real_kind(15, 300)  ! 64-bit real
  integer, parameter :: jpim = selected_int_kind(9)          ! 32-bit integer
  integer, parameter :: jpib = selected_int_kind(18)         ! 64-bit integer
end module parkind1
