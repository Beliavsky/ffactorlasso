! Fortran translation of factorlasso by Artur Sepp, MIT License.
! linear_model/_inspection.py (the text summary of a fitted model) and
! linear_model/_pooled_shrinkage.py (fit_pooled_loading_shrinkage: per-response WLS loadings shrunk
! towards their group means by a ridge penalty lambda ||beta - target||^2 on the weighted-centred
! panel, with a stationarity certificate). The ridge solves are the closed-form normal equations of
! fl_solvers (Python: CLARABEL).
module fl_linear_extras
use fl_kinds, only: dp, nan, pos_inf, is_nan, is_finite, fl_error
use fl_linalg, only: svd_jacobi
use fl_solver_common, only: lasso_result_t
use fl_solvers, only: solve_ridge_problem
use fl_sign_gates, only: pooled_inputs_t, validate_pooled_inputs
use fl_estimator, only: lasso_model_t, model_type_name
implicit none
private
public :: summary, pooled_shrinkage_t, fit_pooled_loading_shrinkage

type :: pooled_shrinkage_t
   ! PooledLoadingShrinkageResult (N x M frames, N / M vectors)
   real(dp), allocatable :: coefficients(:, :), pooled_target(:, :), individual_wls(:, :), intercept(:), &
      target_intercept(:), y_mean(:), x_mean(:), date_weights(:)
   integer, allocatable :: group_of(:)
   real(dp) :: reg_lambda = 0.0_dp, weighted_sse = 0.0_dp, penalty = 0.0_dp, objective = 0.0_dp, &
      stationarity_residual = 0.0_dp, target_violation = 0.0_dp
   logical :: has_objective = .false.
   integer :: design_rank = 0
end type pooled_shrinkage_t

contains

function summary(m) result(text)
! LassoModel.summary(): model type, sizes, penalty, active coefficients (|beta| > 1e-8), clusters,
! sign-gated cells and the mean R^2 (lines separated by new lines)
type(lasso_model_t), intent(in) :: m
character(len=:), allocatable :: text
character(len=120) :: line
integer :: n, k, k_active, ncl, i
integer, allocatable :: labs(:)
real(dp), allocatable :: r2(:)
if (.not. m%fitted) call fl_error('Model not fitted. Call fit() first.')
n = size(m%coef, 1)
k = size(m%coef, 2)
k_active = count(abs(m%coef) > 1.0e-8_dp)
text = 'LassoModel summary'//new_line('a')//repeat('-', 40)
write (line, '(a, a)') 'model_type        : ', trim(model_type_name(m%model_type))
text = text//new_line('a')//trim(line)
write (line, '(a, i0)') 'responses (N)     : ', n
text = text//new_line('a')//trim(line)
write (line, '(a, i0)') 'factors (M)       : ', k
text = text//new_line('a')//trim(line)
write (line, '(a, a)') 'reg_lambda        : ', trim(gfmt(m%reg_lambda))
text = text//new_line('a')//trim(line)
write (line, '(a, a)') 'l1_weight (alpha) : ', trim(gfmt(m%l1_weight))
text = text//new_line('a')//trim(line)
write (line, '(a, i0, a, i0, a, f0.1, a)') 'active coefs      : ', k_active, ' / ', n*k, ' (', 100.0_dp*k_active/(n*k), '%)'
text = text//new_line('a')//trim(line)
if (allocated(m%clusters)) then
   labs = pack(m%clusters, m%clusters /= 0)
   ncl = 0
   do i = 1, size(labs)
      if (count(labs(:i) == labs(i)) == 1) ncl = ncl + 1
   end do
   write (line, '(a, i0)') 'clusters (HCGL)   : ', ncl
   text = text//new_line('a')//trim(line)
end if
if (m%auto_sign_constraints .and. allocated(m%derived_signs)) then
   write (line, '(a, i0)') 'sign-gated cells  : ', count(m%derived_signs == 0.0_dp)
   text = text//new_line('a')//trim(line)
end if
if (allocated(m%estimation_result%r2)) then
   r2 = pack(m%estimation_result%r2, .not. is_nan(m%estimation_result%r2))
   if (size(r2) > 0) then
      write (line, '(a, a)') 'mean R^2          : ', fixed4(sum(r2)/size(r2))
      text = text//new_line('a')//trim(line)
   end if
end if
contains
   function gfmt(v) result(s)
   ! Python's format(v, 'g'): six significant digits, trailing zeros removed
   real(dp), intent(in) :: v
   character(len=32) :: s
   character(len=32) :: mant
   integer :: e
   if (v == 0.0_dp) then
      s = '0'
      return
   end if
   e = floor(log10(abs(v)))
   if (e < -4 .or. e >= 6) then
      write (mant, '(f0.5)') v/10.0_dp**e
      call strip(mant)
      if (mant(1:1) == '.') mant = '0'//mant
      write (s, '(a, a, a, i2.2)') trim(mant), 'e', merge('-', '+', e < 0), abs(e)
   else
      write (mant, '(f0.' // achar(48 + max(0, min(9, 5 - e))) // ')') v
      call strip(mant)
      if (mant(1:1) == '.') mant = '0'//mant
      s = mant
   end if
   end function gfmt
   function fixed4(v) result(s)
   ! Python's format(v, '.4f')
   real(dp), intent(in) :: v
   character(len=32) :: s
   write (s, '(f0.4)') v
   if (s(1:1) == '.') then
      s = '0'//s
   else if (s(1:2) == '-.') then
      s = '-0'//s(2:)
   end if
   end function fixed4
   subroutine strip(t)
   character(len=*), intent(inout) :: t
   integer :: j
   if (index(t, '.') == 0) return
   j = len_trim(t)
   do while (t(j:j) == '0')
      t(j:j) = ' '
      j = j - 1
   end do
   if (t(j:j) == '.') t(j:j) = ' '
   end subroutine strip
end function summary

subroutine weighted_center(values, w, centered, mean)
! _weighted_center: centring on the last row, then on the weighted mean of the shifted panel
real(dp), intent(in) :: values(:, :), w(:)
real(dp), allocatable, intent(out) :: centered(:, :), mean(:)
real(dp), allocatable :: shifted(:, :), offset(:)
integer :: t
t = size(values, 1)
shifted = values - spread(values(t, :), 1, t)
offset = matmul(w, shifted)/sum(w)
centered = shifted - spread(offset, 1, t)
mean = values(t, :) + offset
if (any(.not. is_finite(centered)) .or. any(.not. is_finite(mean))) call fl_error('weighted centering produced nonfinite values')
end subroutine weighted_center

real(dp) function stationarity(beta, target, hessian, cross, penalty) result(normalized)
! _stationarity: the normalised gradient beta H - C + lambda (beta - target) of the shrinkage
! objective (scaled by max(1, lambda)); fails above 1e-7
real(dp), intent(in) :: beta(:, :), target(:, :), hessian(:, :), cross(:, :), penalty
real(dp), allocatable :: fitted(:, :), rhs(:, :), pull(:, :), residual(:, :)
real(dp) :: scale
scale = max(1.0_dp, penalty)
fitted = matmul(beta, hessian/scale)
rhs = cross/scale
pull = penalty/scale*(beta - target)
residual = fitted - rhs + pull
normalized = maxval(abs(residual))/max(1.0_dp, maxval(abs(fitted)), maxval(abs(rhs)), maxval(abs(pull)))
if (normalized > 1.0e-7_dp) call fl_error('Pooled shrinkage failed stationarity certification')
end function stationarity

function ridge(x, y, lam) result(beta)
real(dp), intent(in) :: x(:, :), y(:, :), lam
real(dp), allocatable :: beta(:, :)
type(lasso_result_t) :: r
r = solve_ridge_problem(x, y, reg_lambda=lam, loss_normalization='sample')
beta = r%estimated_beta
if (any(.not. is_finite(beta))) call fl_error('Pooled shrinkage ridge solver returned invalid coefficients')
end function ridge

function fit_pooled_loading_shrinkage(x, y, groups, reg_lambda, weights) result(r)
! fit_pooled_loading_shrinkage: x (T x M), y (T x N) complete, integer groups per response,
! reg_lambda >= 0 or +inf (the group-mean target itself), optional positive date weights
real(dp), intent(in) :: x(:, :), y(:, :), reg_lambda
integer, intent(in) :: groups(:)
real(dp), intent(in), optional :: weights(:)
type(pooled_shrinkage_t) :: r
type(pooled_inputs_t) :: panel
real(dp), allocatable :: w(:), xc(:, :), yc(:, :), root(:), xw(:, :), yw(:, :), hessian(:, :), cross(:, :), u(:, :), &
   s(:), v(:, :), resid(:, :), distance(:, :)
real(dp) :: lam
integer :: t, m, n, g, j
lam = reg_lambda
if (is_nan(lam) .or. lam < 0.0_dp) call fl_error('reg_lambda must be nonnegative or positive infinity')
panel = validate_pooled_inputs(x, y, groups, weights)
t = size(x, 1)
m = size(x, 2)
n = size(y, 2)
if (t <= m) call fl_error('Pooled shrinkage requires T >= M+1 for its joint WLS target')
w = panel%date_weights
call weighted_center(x, w, xc, r%x_mean)
call weighted_center(y, w, yc, r%y_mean)
root = sqrt(w)
xw = spread(root, 2, m)*xc
yw = spread(root, 2, n)*yc
allocate (u(t, m), s(m), v(m, m))
call svd_jacobi(xw, u, s, v)
r%design_rank = count(s > maxval(s)*max(t, m)*epsilon(1.0_dp))
if (r%design_rank /= m) call fl_error('Pooled shrinkage target requires full weighted design rank')
hessian = matmul(transpose(xw), xw)/t
cross = matmul(transpose(yw), xw)/t
r%individual_wls = ridge(xw, yw, 0.0_dp)
r%stationarity_residual = stationarity(r%individual_wls, r%individual_wls, hessian, cross, 0.0_dp)
allocate (r%pooled_target(n, m))
do g = 1, panel%n_groups
   do j = 1, n
      if (panel%group_of(j) == g) r%pooled_target(j, :) = sum(r%individual_wls/count(panel%group_of == g), dim=1, &
         mask=spread(panel%group_of == g, 2, m))
   end do
end do
if (lam == 0.0_dp) then
   r%coefficients = r%individual_wls
else if (lam > huge(1.0_dp)) then
   r%coefficients = r%pooled_target
else
   resid = spread(root, 2, n)*(yc - matmul(xc, transpose(r%pooled_target)))
   r%coefficients = r%pooled_target + ridge(xw, resid, lam)
end if
r%intercept = r%y_mean - matmul(r%coefficients, r%x_mean)
r%target_intercept = r%y_mean - matmul(r%pooled_target, r%x_mean)
resid = yc - matmul(xc, transpose(r%coefficients))
r%weighted_sse = sum(spread(w, 2, n)*resid**2)
distance = r%coefficients - r%pooled_target
r%penalty = sum(distance**2)
r%has_objective = lam <= huge(1.0_dp)
if (r%has_objective) then
   r%objective = r%weighted_sse/t + lam*r%penalty
   r%stationarity_residual = stationarity(r%coefficients, r%pooled_target, hessian, cross, lam)
else
   r%objective = nan()
   r%stationarity_residual = nan()
end if
r%target_violation = maxval(abs(distance))
r%reg_lambda = lam
r%group_of = panel%group_of
r%date_weights = panel%date_weights
end function fit_pooled_loading_shrinkage

end module fl_linear_extras
