! This module sets up the floating point precision used.
module real_type_mod
  ! use iso_fortran_env, only: real128

! sp contains the kind value for single precision.
  integer, parameter :: sp = kind(1.0)

! dp contains the kind value for double precision.
  integer, parameter :: dp = kind(1.0d0)
  ! integer, parameter :: dp = real128 ! Quad precision

end module real_type_mod
