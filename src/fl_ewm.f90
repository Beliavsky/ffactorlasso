! Fortran translation of factorlasso by Artur Sepp, MIT License.
! utils/_ewm.py and utils/_panel.py: the EWMA recursion and mean (the qis-compatible
! reimplementation, NaN-aware: each column starts at its first finite observation and forward
! fills mid-stream gaps), the group-loading matrix of a partition, and get_x_y_np, which demeans
! the factor and response panels and builds the validity mask.
module fl_ewm
use fl_kinds, only: dp, nan, is_nan, is_finite, fl_error
use fl_solver_common, only: validate_span
implicit none
private
public :: ewm_recursion, compute_ewm, set_group_loadings, get_x_y_np, unique_in_order, &
   NB_FFILL, NB_DEFLATED_FFILL, NB_ZERO_FILL

integer, parameter :: NB_FFILL = 1, NB_DEFLATED_FFILL = 2, NB_ZERO_FILL = 3

contains

function ewm_recursion(a, init_value, span, ewm_lambda, is_start_from_first_nonan, nan_backfill) &
   result(ewm)
! y_t = lambda y_{t-1} + (1 - lambda) x_t per column, with y_1 = init_value (NaN before a column's
! first finite observation when is_start_from_first_nonan, default; the recursion restarts from
! init_value there); a non-finite update is replaced by the previous value (FFILL, default),
! lambda times it (DEFLATED_FFILL) or zero. lambda = 1 - 2/(span + 1), else ewm_lambda (0.94)
real(dp), intent(in) :: a(:, :), init_value(:)
real(dp), intent(in), optional :: span, ewm_lambda
logical, intent(in), optional :: is_start_from_first_nonan
integer, intent(in), optional :: nan_backfill
real(dp) :: ewm(size(a, 1), size(a, 2))
real(dp) :: lam, last, cur
integer :: t, j, nb
logical :: sfn
call validate_span(span)
lam = 0.94_dp; if (present(ewm_lambda)) lam = ewm_lambda
if (present(span)) lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
if (.not. (lam >= 0.0_dp .and. lam < 1.0_dp)) call fl_error('ewm_lambda must lie in [0, 1)')
sfn = .true.; if (present(is_start_from_first_nonan)) sfn = is_start_from_first_nonan
nb = NB_FFILL; if (present(nan_backfill)) nb = nan_backfill
if (size(a, 1) == 0) return
do j = 1, size(a, 2)
   if (sfn .and. .not. is_finite(a(1, j))) then
      ewm(1, j) = nan()
   else
      ewm(1, j) = init_value(j)
   end if
   last = ewm(1, j)
   do t = 2, size(a, 1)
      if (sfn .and. .not. is_finite(last) .and. is_finite(a(t, j))) last = init_value(j)
      cur = lam*last + (1.0_dp - lam)*a(t, j)
      if (.not. is_finite(cur)) then
         select case (nb)
         case (NB_FFILL)
            cur = last
         case (NB_DEFLATED_FFILL)
            cur = lam*last
         case default
            cur = 0.0_dp
         end select
      end if
      ewm(t, j) = cur
      last = cur
   end do
end do
end function ewm_recursion

function compute_ewm(data, span, ewm_lambda) result(ewm)
! compute_ewm with init_type X0: the initial state of each column is its first-row value (zero
! when that is NaN, so a column starting later restarts from zero), FFILL backfill
real(dp), intent(in) :: data(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
real(dp) :: ewm(size(data, 1), size(data, 2))
real(dp) :: a(size(data, 1), size(data, 2)), init(size(data, 2))
call validate_span(span)
a = merge(data, nan(), is_finite(data))
if (size(a, 1) == 0) return
init = merge(a(1, :), 0.0_dp, .not. is_nan(a(1, :)))
ewm = ewm_recursion(a, init, span, ewm_lambda)
end function compute_ewm

function unique_in_order(labels) result(u)
! distinct labels in order of first appearance (pd.Series.unique)
integer, intent(in) :: labels(:)
integer, allocatable :: u(:)
integer :: i
allocate (u(0))
do i = 1, size(labels)
   if (.not. any(u == labels(i))) u = [u, labels(i)]
end do
end function unique_in_order

function set_group_loadings(group_data) result(gl)
! binary membership matrix (N x G), the groups in order of first appearance
integer, intent(in) :: group_data(:)
real(dp), allocatable :: gl(:, :)
integer, allocatable :: u(:)
integer :: g
u = unique_in_order(group_data)
allocate (gl(size(group_data), size(u)))
do g = 1, size(u)
   gl(:, g) = merge(1.0_dp, 0.0_dp, group_data == u(g))
end do
end function set_group_loadings

subroutine get_x_y_np(x, y, x_np, y_np, valid_mask, span, demean)
! demeaned factor and response arrays and the validity mask: a response cell is invalid when it
! is NaN or the whole factor row is NaN. demean (default) subtracts the NaN-skipping sample mean
! (no span) or the EWMA mean, in which case the first row is dropped; the remaining NaNs are then
! zero-filled
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), allocatable, intent(out) :: x_np(:, :), y_np(:, :), valid_mask(:, :)
real(dp), intent(in), optional :: span
logical, intent(in), optional :: demean
logical, allocatable :: invalid(:, :)
logical :: dm
integer :: t, i, j, n
dm = .true.; if (present(demean)) dm = demean
if (size(x, 1) /= size(y, 1)) call fl_error('x and y must share the same index')
t = size(x, 1)
invalid = is_nan(y)
do i = 1, t
   if (all(is_nan(x(i, :)))) invalid(i, :) = .true.
end do
x_np = x
y_np = y
if (dm) then
   if (.not. present(span)) then
      do j = 1, size(x, 2)
         n = count(.not. is_nan(x(:, j)))
         if (n > 0) x_np(:, j) = x(:, j) - sum(x(:, j), mask=.not. is_nan(x(:, j)))/n
      end do
      do j = 1, size(y, 2)
         n = count(.not. is_nan(y(:, j)))
         if (n > 0) y_np(:, j) = y(:, j) - sum(y(:, j), mask=.not. is_nan(y(:, j)))/n
      end do
   else
      x_np = x - compute_ewm(x, span)
      y_np = y - compute_ewm(y, span)
      x_np = x_np(2:, :)
      y_np = y_np(2:, :)
      invalid = invalid(2:, :)
   end if
end if
x_np = merge(0.0_dp, x_np, is_nan(x_np))
y_np = merge(0.0_dp, y_np, is_nan(y_np))
valid_mask = merge(0.0_dp, 1.0_dp, invalid)
end subroutine get_x_y_np

end module fl_ewm
