! Fortran translation of factorlasso by Artur Sepp, MIT License.
! Kinds, IEEE special values, errors and warnings shared by the package.
module fl_kinds
use, intrinsic :: iso_fortran_env, only: dp => real64, error_unit
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan, ieee_positive_inf, &
   ieee_negative_inf, ieee_is_nan, ieee_is_finite
implicit none
private
public :: dp, pi, nan, pos_inf, neg_inf, is_nan, is_finite, fl_error, fl_warn, verbose_warnings, &
   isclose

real(dp), parameter :: pi = 3.14159265358979323846264338327950288_dp
logical, save :: verbose_warnings = .false.   ! .true. prints warnings like warnings.warn

contains

pure elemental real(dp) function nan()
nan = ieee_value(1.0_dp, ieee_quiet_nan)
end function nan

pure elemental real(dp) function pos_inf()
pos_inf = ieee_value(1.0_dp, ieee_positive_inf)
end function pos_inf

pure elemental real(dp) function neg_inf()
neg_inf = ieee_value(1.0_dp, ieee_negative_inf)
end function neg_inf

pure elemental logical function is_nan(x)
real(dp), intent(in) :: x
is_nan = ieee_is_nan(x)
end function is_nan

pure elemental logical function is_finite(x)
real(dp), intent(in) :: x
is_finite = ieee_is_finite(x)
end function is_finite

pure elemental logical function isclose(a, b)
! np.isclose(a, b) with rtol = 1e-5, atol = 1e-8 (NaN is never close)
real(dp), intent(in) :: a, b
isclose = abs(a - b) <= 1.0e-8_dp + 1.0e-5_dp*abs(b)
end function isclose

subroutine fl_error(msg)
! fatal error, the analogue of raising ValueError
character(len=*), intent(in) :: msg
write (error_unit, '(a)') 'factorlasso error: '//trim(msg)
error stop 1
end subroutine fl_error

subroutine fl_warn(msg)
! non-fatal warning (warnings.warn); printed only when verbose_warnings is set
character(len=*), intent(in) :: msg
if (verbose_warnings) write (error_unit, '(a)') 'factorlasso warning: '//trim(msg)
end subroutine fl_warn

end module fl_kinds
