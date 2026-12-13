! Fortran translation of factorlasso by Artur Sepp, MIT License.
! linear_model/_solvers/common.py and the pieces of utils/_ewm.py and linear_model/_types.py the
! solvers use: span validation, the geometric weight sequence, sqrt-decay observation weights,
! the two loss normalizations, the cleaned prior, the validity mask derived from NaN responses,
! the per-coefficient box implied by sign constraints, nonneg and loading bounds, the in-sample
! diagnostics, and the LassoEstimationResult container.
module fl_solver_common
use fl_kinds, only: dp, nan, pos_inf, neg_inf, is_nan, is_finite, isclose, fl_error
implicit none
private
public :: lasso_result_t, validate_span, compute_expanding_power, compute_solver_weights, &
   loss_scales, clean_beta_prior, derive_valid_mask_from_y, coefficient_box, &
   compute_solver_diagnostics, nan_result, LN_SAMPLE, LN_WEIGHT_SUM, loss_normalization_code

integer, parameter :: LN_SAMPLE = 1, LN_WEIGHT_SUM = 2

type :: lasso_result_t
   ! LassoEstimationResult: loadings (N x M) and per-response diagnostics (EWMA-weighted mean
   ! residual alpha, total and residual sums of squares, R^2); solved is .false. when the
   ! problem had no solution (the Python returns a NaN result)
   real(dp), allocatable :: estimated_beta(:, :), alpha(:), ss_total(:), ss_res(:), r2(:)
   logical :: solved = .true.
   integer :: iterations = 0
   real(dp) :: objective = 0.0_dp   ! optimal value of the convex programme (NaN when none)
end type lasso_result_t

contains

subroutine validate_span(span, name)
! _validate_span: a span must be finite and >= 1 when given
real(dp), intent(in), optional :: span
character(len=*), intent(in), optional :: name
if (.not. present(span)) return
if (.not. is_finite(span) .or. span < 1.0_dp) then
   if (present(name)) then
      call fl_error(name//' must be finite and >= 1')
   else
      call fl_error('span must be finite and >= 1')
   end if
end if
end subroutine validate_span

function compute_expanding_power(n, power_lambda, reverse_columns) result(b)
! [1, lambda, lambda^2, ..., lambda^(n-1)] built as exp(cumsum(log lambda)); reversed so the
! most recent observation has weight 1 when reverse_columns
integer, intent(in) :: n
real(dp), intent(in) :: power_lambda
logical, intent(in), optional :: reverse_columns
real(dp) :: b(n)
real(dp) :: s, l
integer :: i
logical :: rev
if (n < 1) call fl_error('compute_expanding_power: n must be >= 1')
if (.not. (is_finite(power_lambda) .and. power_lambda > 0.0_dp)) &
   call fl_error('power_lambda must be finite and strictly positive')
rev = .false.; if (present(reverse_columns)) rev = reverse_columns
l = log(power_lambda)
s = 0.0_dp
b(1) = 1.0_dp
do i = 2, n
   s = s + l
   b(i) = exp(s)
end do
if (rev) b = b(n:1:-1)
end function compute_expanding_power

function compute_solver_weights(t, n_y, valid_mask, span) result(w)
! observation weights (T x N): sqrt-decay EWMA (lambda^(1/2) per step back, weight 1 on the last
! date) times the validity mask; span = 1 puts all weight on the last date, no span is uniform
integer, intent(in) :: t, n_y
real(dp), intent(in) :: valid_mask(:, :)
real(dp), intent(in), optional :: span
real(dp) :: w(t, n_y)
real(dp) :: w1(t)
integer :: j
if (present(span)) then
   if (span == 1.0_dp) then
      w1 = 0.0_dp
      if (t > 0) w1(t) = 1.0_dp
   else
      w1 = compute_expanding_power(t, sqrt(1.0_dp - 2.0_dp/(span + 1.0_dp)), .true.)
   end if
else
   w1 = 1.0_dp
end if
do j = 1, n_y
   w(:, j) = w1*valid_mask(:, j)
end do
end function compute_solver_weights

integer function loss_normalization_code(name) result(code)
! 'sample' or 'weight_sum'
character(len=*), intent(in) :: name
select case (name)
case ('sample')
   code = LN_SAMPLE
case ('weight_sum')
   code = LN_WEIGHT_SUM
case default
   code = 0
   call fl_error("loss_normalization must be 'sample' or 'weight_sum'")
end select
end function loss_normalization_code

function loss_scales(weights, t, loss_normalization) result(s)
! per-response multiplier of the weighted SSE: 1/T ('sample') or 1/(valid squared-weight mass)
! ('weight_sum', zero for an empty response)
real(dp), intent(in) :: weights(:, :)
integer, intent(in) :: t, loss_normalization
real(dp) :: s(size(weights, 2))
real(dp) :: mass
integer :: j
do j = 1, size(weights, 2)
   if (loss_normalization == LN_SAMPLE) then
      s(j) = 1.0_dp/t
   else
      mass = sum(weights(:, j)**2)
      if (mass > 0.0_dp) then
         s(j) = 1.0_dp/mass
      else
         s(j) = 0.0_dp
      end if
   end if
end do
end function loss_scales

function clean_beta_prior(n_y, n_x, factors_beta_prior) result(prior)
! prior (N x M) with NaN -> 0; zeros when absent
integer, intent(in) :: n_y, n_x
real(dp), intent(in), optional :: factors_beta_prior(:, :)
real(dp) :: prior(n_y, n_x)
prior = 0.0_dp
if (present(factors_beta_prior)) prior = merge(0.0_dp, factors_beta_prior, is_nan(factors_beta_prior))
end function clean_beta_prior

subroutine derive_valid_mask_from_y(y, y_filled, valid_mask)
! validity mask from the NaN positions of y, with the NaNs replaced by zero
real(dp), intent(in) :: y(:, :)
real(dp), intent(out) :: y_filled(:, :), valid_mask(:, :)
valid_mask = merge(0.0_dp, 1.0_dp, is_nan(y))
y_filled = merge(0.0_dp, y, is_nan(y))
end subroutine derive_valid_mask_from_y

subroutine coefficient_box(n_y, n_x, lo, hi, feasible, nonneg, signs, lower_bounds, upper_bounds)
! per-coefficient box [lo, hi] of the CVXPY constraints: with signs, a sign close to 0 (np.isclose)
! fixes the loading at 0, > 0 makes it nonnegative, < 0 nonpositive, NaN leaves it free (nonneg is
! then ignored, as in the Python); without signs, nonneg makes every loading nonnegative. Finite
! cells of lower_bounds / upper_bounds add bounds (NaN: none, an infinity is an error, as is a
! lower bound above the upper one). feasible is .false. when some box is empty (CVXPY reports
! the problem infeasible)
integer, intent(in) :: n_y, n_x
real(dp), intent(out) :: lo(n_y, n_x), hi(n_y, n_x)
logical, intent(out) :: feasible
logical, intent(in), optional :: nonneg
real(dp), intent(in), optional :: signs(:, :), lower_bounds(:, :), upper_bounds(:, :)
logical :: nn
nn = .false.; if (present(nonneg)) nn = nonneg
lo = neg_inf()
hi = pos_inf()
if (present(signs)) then
   if (any(shape(signs) /= [n_y, n_x])) call fl_error('sign matrix shape must match beta')
   where (signs > 0.0_dp) lo = 0.0_dp
   where (signs < 0.0_dp) hi = 0.0_dp
   where (isclose(signs, 0.0_dp))
      lo = 0.0_dp
      hi = 0.0_dp
   end where
else if (nn) then
   lo = 0.0_dp
end if
if (present(lower_bounds)) then
   if (any(shape(lower_bounds) /= [n_y, n_x]) .or. any(.not. is_finite(lower_bounds) .and. &
      .not. is_nan(lower_bounds))) call fl_error('Loading bounds must match beta shape and be finite or NaN')
   where (is_finite(lower_bounds)) lo = max(lo, lower_bounds)
end if
if (present(upper_bounds)) then
   if (any(shape(upper_bounds) /= [n_y, n_x]) .or. any(.not. is_finite(upper_bounds) .and. &
      .not. is_nan(upper_bounds))) call fl_error('Loading bounds must match beta shape and be finite or NaN')
   where (is_finite(upper_bounds)) hi = min(hi, upper_bounds)
end if
if (present(lower_bounds) .and. present(upper_bounds)) then
   if (any(lower_bounds > upper_bounds)) call fl_error('Loading lower bounds exceed upper bounds')
end if
feasible = all(lo <= hi)
end subroutine coefficient_box

subroutine compute_solver_diagnostics(x, y, estimated_beta, weights, alpha, ss_total, ss_res, r2)
! in-sample diagnostics in the nominal-span EWMA norm (weights squared, normalised per response):
! alpha = weighted mean residual, ss_total / ss_res the weighted total / residual sums of
! squares, r2 = 1 - ss_res/ss_total (0 when ss_total = 0)
real(dp), intent(in) :: x(:, :), y(:, :), estimated_beta(:, :), weights(:, :)
real(dp), intent(out) :: alpha(:), ss_total(:), ss_res(:), r2(:)
real(dp) :: w_sq(size(weights, 1)), resid(size(x, 1)), cs, ywm
integer :: j
do j = 1, size(y, 2)
   w_sq = weights(:, j)**2
   cs = sum(w_sq)
   if (cs /= 0.0_dp) then
      w_sq = w_sq/cs
   else
      w_sq = 0.0_dp
   end if
   resid = y(:, j) - matmul(x, estimated_beta(j, :))
   alpha(j) = sum(w_sq*resid)
   ss_res(j) = sum(w_sq*resid**2)
   ywm = sum(w_sq*y(:, j))
   ss_total(j) = sum(w_sq*(y(:, j) - ywm)**2)
   if (ss_total(j) > 0.0_dp) then
      r2(j) = 1.0_dp - ss_res(j)/ss_total(j)
   else
      r2(j) = 1.0_dp
   end if
end do
end subroutine compute_solver_diagnostics

function nan_result(n_y, n_x) result(r)
! _nan_result: NaN loadings and diagnostics for a failed solve
integer, intent(in) :: n_y, n_x
type(lasso_result_t) :: r
allocate (r%estimated_beta(n_y, n_x), r%alpha(n_y), r%ss_total(n_y), r%ss_res(n_y), r%r2(n_y))
r%estimated_beta = nan()
r%alpha = nan()
r%ss_total = nan()
r%ss_res = nan()
r%r2 = nan()
r%objective = nan()
r%solved = .false.
end function nan_result

end module fl_solver_common
