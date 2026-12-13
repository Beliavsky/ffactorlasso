! Test helpers: read the reference files of python/ref_all.py and compare with a mixed
! absolute / relative tolerance (NaN must match NaN, infinities must match exactly).
module fl_testing
use fl_kinds, only: dp, nan, pos_inf, neg_inf, is_nan, is_finite
implicit none
private
public :: ref, check, check_true, report

integer, save :: n_fail = 0, n_check = 0

interface check
   module procedure check_2d, check_1d, check_0d
end interface check

contains

function ref(name) result(a)
character(len=*), intent(in) :: name
real(dp), allocatable :: a(:, :)
integer :: iu, nr, nc, i, ios
character(len=32), allocatable :: tok(:)
open (newunit=iu, file='data/'//name//'.txt', status='old', action='read', iostat=ios)
if (ios /= 0) then
   write (*, '(a)') 'missing data/'//name//'.txt (run the python/ref_*.py scripts)'
   error stop 1
end if
read (iu, *) nr, nc
allocate (a(nr, nc), tok(nc))
do i = 1, nr
   read (iu, *) tok
   a(i, :) = to_real(tok)
end do
close (iu)
end function ref

elemental real(dp) function to_real(s) result(v)
character(len=*), intent(in) :: s
select case (trim(s))
case ('nan')
   v = nan()
case ('inf')
   v = pos_inf()
case ('-inf')
   v = neg_inf()
case default
   read (s, *) v
end select
end function to_real

subroutine check_2d(name, actual, expected, rtol, atol)
character(len=*), intent(in) :: name
real(dp), intent(in) :: actual(:, :), expected(:, :)
real(dp), intent(in), optional :: rtol, atol
real(dp) :: rt, at, err, worst, worst_abs
integer :: i, j, bad, wi, wj
rt = 1.0e-14_dp; if (present(rtol)) rt = rtol
at = 0.0_dp; if (present(atol)) at = atol
n_check = n_check + 1
if (any(shape(actual) /= shape(expected))) then
   write (*, '(a, 4(1x, i0))') 'FAIL '//name//': shape', shape(actual), shape(expected)
   n_fail = n_fail + 1
   return
end if
bad = 0; worst = 0.0_dp; wi = 1; wj = 1; worst_abs = 0.0_dp
do j = 1, size(actual, 2)
   do i = 1, size(actual, 1)
      if (.not. (is_finite(expected(i, j)) .and. is_finite(actual(i, j)))) then
         if ((is_nan(expected(i, j)) .and. is_nan(actual(i, j))) .or. &
            expected(i, j) == actual(i, j)) cycle
         bad = bad + 1
         if (worst < huge(1.0_dp)) then
            worst = huge(1.0_dp); wi = i; wj = j
         end if
         cycle
      end if
      err = abs(actual(i, j) - expected(i, j))
      worst_abs = max(worst_abs, err)
      if (err > at + rt*abs(expected(i, j))) then
         bad = bad + 1
      end if
      if (expected(i, j) /= 0.0_dp) err = err/abs(expected(i, j))
      if (err > worst .and. worst < huge(1.0_dp)) then
         worst = err; wi = i; wj = j
      end if
   end do
end do
if (bad > 0) then
   write (*, '(a, i0, a, es10.3, a, es10.3, a, 2(i0, a), 2es25.16)') 'FAIL '//name//': ', bad, &
      ' mismatches, worst rel ', worst, ', max abs ', worst_abs, ' at (', wi, ',', wj, ')', &
      actual(wi, wj), expected(wi, wj)
   n_fail = n_fail + 1
else
   write (*, '(a, es9.2, a, es9.2, a)') 'ok   '//name//' (max rel diff ', worst, ', abs ', worst_abs, ')'
end if
end subroutine check_2d

subroutine check_1d(name, actual, expected, rtol, atol)
character(len=*), intent(in) :: name
real(dp), intent(in) :: actual(:), expected(:)
real(dp), intent(in), optional :: rtol, atol
call check_2d(name, reshape(actual, [size(actual), 1]), reshape(expected, [size(expected), 1]), &
   rtol, atol)
end subroutine check_1d

subroutine check_0d(name, actual, expected, rtol, atol)
character(len=*), intent(in) :: name
real(dp), intent(in) :: actual, expected
real(dp), intent(in), optional :: rtol, atol
call check_2d(name, reshape([actual], [1, 1]), reshape([expected], [1, 1]), rtol, atol)
end subroutine check_0d

subroutine check_true(name, cond)
character(len=*), intent(in) :: name
logical, intent(in) :: cond
n_check = n_check + 1
if (cond) then
   write (*, '(a)') 'ok   '//name
else
   write (*, '(a)') 'FAIL '//name
   n_fail = n_fail + 1
end if
end subroutine check_true

subroutine report(test_name)
character(len=*), intent(in) :: test_name
if (n_fail > 0) then
   write (*, '(a, i0, a, i0, a)') test_name//': ', n_fail, ' of ', n_check, ' checks FAILED'
   error stop 1
end if
write (*, '(a, i0, a)') test_name//': all ', n_check, ' checks passed'
end subroutine report

end module fl_testing
