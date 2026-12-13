! Fortran translation of factorlasso by Artur Sepp, MIT License.
! linear_model/_solvers: the five estimator solvers, with the CVXPY programmes replaced by the
! exact proximal solver of fl_prox_solver (same objectives, constraints and conventions):
!   solve_lasso_problem           (lasso.py)        weighted-L1 LASSO around a prior
!   solve_group_lasso_problem     (group_lasso.py)  sparse group LASSO, row or cluster x factor
!   solve_group_lasso_path        (group_lasso.py)  the same over a lambda grid, warm-started
!   solve_cooperative_group_lasso (cooperative.py)  cooperative LASSO on cluster x factor blocks
!   solve_ridge_problem           (ridge.py)        zero-centred squared-L2 regression
!   solve_unilasso_problem        (unilasso.py)     two-stage univariate-guided LASSO
! x is (T x M), y is (T x N) with NaN for missing responses (or an explicit valid_mask), beta
! is (N x M). The fit is (1/T) ||W o (X beta' - Y)||_F^2 ('sample') or each response's SSE over
! its valid squared-weight mass ('weight_sum').
module fl_solvers
use fl_kinds, only: dp, nan, pos_inf, neg_inf, is_nan, is_finite, isclose, fl_error, fl_warn
use fl_linalg, only: cholesky_solve, lstsq_min_norm
use fl_solver_common
use fl_prox_solver, only: penalized_problem_t, solve_penalized, objective_value, penalty_value
implicit none
private
public :: solve_lasso_problem, solve_group_lasso_problem, solve_group_lasso_path, &
   solve_cooperative_group_lasso, solve_ridge_problem, solve_unilasso_problem, lasso_result_t, &
   BLOCK_ROW, BLOCK_CLUSTER_FACTOR, GP_NORMALIZED, GP_YUAN_LIN, solver_tolerance

integer, parameter :: BLOCK_ROW = 1, BLOCK_CLUSTER_FACTOR = 2
integer, parameter :: GP_NORMALIZED = 1, GP_YUAN_LIN = 2
real(dp), save :: solver_tolerance = 1.0e-13_dp   ! relative proximal-gradient residual

contains

subroutine prepare(x, y, n_y, n_x, t, y_used, valid, valid_mask)
! y with NaNs zero-filled and the validity mask (derived from y unless given)
real(dp), intent(in) :: x(:, :), y(:, :)
integer, intent(out) :: n_y, n_x, t
real(dp), allocatable, intent(out) :: y_used(:, :), valid(:, :)
real(dp), intent(in), optional :: valid_mask(:, :)
if (size(x, 1) /= size(y, 1)) call fl_error('x and y must have the same number of rows')
t = size(x, 1)
n_x = size(x, 2)
n_y = size(y, 2)
allocate (y_used(t, n_y), valid(t, n_y))
if (present(valid_mask)) then
   if (any(shape(valid_mask) /= shape(y))) call fl_error('valid_mask must match the response shape')
   y_used = y
   valid = valid_mask
else
   call derive_valid_mask_from_y(y, y_used, valid)
end if
end subroutine prepare

subroutine build_fit(x, y, weights, scales, prior, p)
! G_n = s_n X' diag(w_n^2) X and c_n = s_n X' diag(w_n^2) (y_n - X prior_n)
real(dp), intent(in) :: x(:, :), y(:, :), weights(:, :), scales(:), prior(:, :)
type(penalized_problem_t), intent(inout) :: p
real(dp), allocatable :: xw(:, :)
integer :: n
p%n_y = size(y, 2)
p%n_x = size(x, 2)
allocate (p%gram(p%n_x, p%n_x, p%n_y), p%lin(p%n_x, p%n_y), xw(size(x, 1), size(x, 2)))
do n = 1, p%n_y
   xw = x*spread(weights(:, n)**2, 2, p%n_x)
   p%gram(:, :, n) = scales(n)*matmul(transpose(xw), x)
   p%lin(:, n) = scales(n)*matmul(transpose(xw), y(:, n) - matmul(x, prior(n, :)))
end do
end subroutine build_fit

function finish(x, y, beta, weights, iterations, scales, penalty) result(r)
! result with the in-sample diagnostics; with the loss scales and the penalty value, also the
! objective sum_n s_n ||w_n o (X beta_n - y_n)||^2 + penalty
real(dp), intent(in) :: x(:, :), y(:, :), beta(:, :), weights(:, :)
integer, intent(in) :: iterations
real(dp), intent(in), optional :: scales(:), penalty
type(lasso_result_t) :: r
integer :: n_y, n
n_y = size(beta, 1)
r%estimated_beta = beta
allocate (r%alpha(n_y), r%ss_total(n_y), r%ss_res(n_y), r%r2(n_y))
call compute_solver_diagnostics(x, y, beta, weights, r%alpha, r%ss_total, r%ss_res, r%r2)
r%iterations = iterations
r%objective = nan()
if (present(scales) .and. present(penalty)) then
   r%objective = penalty
   do n = 1, n_y
      r%objective = r%objective + scales(n)*sum((weights(:, n)*(matmul(x, beta(n, :)) - y(:, n)))**2)
   end do
end if
end function finish

function solve_lasso_problem(x, y, valid_mask, reg_lambda, span, nonneg, factors_beta_loading_signs, &
   factors_beta_prior, penalty_weights, loss_normalization, beta_lower_bounds, beta_upper_bounds) &
   result(r)
! solve_lasso_cvx_problem: minimise fit + lambda * sum pw |beta - beta0| subject to the sign,
! nonneg and loading-bound constraints. Defaults: lambda 1e-8, no span, 'sample' loss. Fewer than
! 5 observations or infeasible constraints give a NaN result
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), intent(in), optional :: valid_mask(:, :), reg_lambda, span, factors_beta_loading_signs(:, :), &
   factors_beta_prior(:, :), penalty_weights(:, :), beta_lower_bounds(:, :), beta_upper_bounds(:, :)
logical, intent(in), optional :: nonneg
character(len=*), intent(in), optional :: loss_normalization
type(lasso_result_t) :: r
real(dp), allocatable :: y_used(:, :), valid(:, :), weights(:, :), prior(:, :), lo(:, :), hi(:, :), u(:, :)
type(penalized_problem_t) :: p
integer :: n_y, n_x, t, ln, its
real(dp) :: lam
logical :: feasible
call validate_span(span)
lam = 1.0e-8_dp; if (present(reg_lambda)) lam = reg_lambda
ln = LN_SAMPLE; if (present(loss_normalization)) ln = loss_normalization_code(loss_normalization)
call prepare(x, y, n_y, n_x, t, y_used, valid, valid_mask)
if (t < 5) then
   call fl_warn('insufficient observations for lasso')
   r = nan_result(n_y, n_x)
   return
end if
allocate (lo(n_y, n_x), hi(n_y, n_x))
call coefficient_box(n_y, n_x, lo, hi, feasible, nonneg, factors_beta_loading_signs, &
   beta_lower_bounds, beta_upper_bounds)
weights = compute_solver_weights(t, n_y, valid, span)
prior = clean_beta_prior(n_y, n_x, factors_beta_prior)
if (.not. feasible) then
   call fl_warn('lasso problem not solved')
   r = nan_result(n_y, n_x)
   return
end if
call build_fit(x, y_used, weights, loss_scales(weights, t, ln), prior, p)
if (present(penalty_weights)) then
   if (any(shape(penalty_weights) /= [n_y, n_x])) call fl_error('penalty_weights shape != (N, M)')
   p%l1 = lam*penalty_weights
else
   allocate (p%l1(n_y, n_x))
   p%l1 = lam
end if
p%lo = lo - prior
p%hi = hi - prior
allocate (p%block(n_y, n_x))
p%block = 0
allocate (u(n_y, n_x))
u = 0.0_dp
call solve_penalized(p, u, solver_tolerance, iterations=its)
r = finish(x, y_used, prior + u, weights, its, loss_scales(weights, t, ln), penalty_value(p, u))
end function solve_lasso_problem

subroutine group_blocks(group_loadings, n_x, block_mode, group_penalty, lam, l1_weight, row_weights, &
   col_weights, block, block_weight)
! block index of each coefficient and the block weights of the sparse-group penalty
! (1 - alpha) lambda w_g ||.||: row mode, one block per member row (weights of overlapping groups
! add); cluster_factor, one block per (cluster, factor); w_g = sqrt(|g|/G) or sqrt(|g|)
real(dp), intent(in) :: group_loadings(:, :), lam, l1_weight
integer, intent(in) :: n_x, block_mode, group_penalty
real(dp), intent(in), optional :: row_weights(:), col_weights(:, :)
integer, allocatable, intent(out) :: block(:, :)
real(dp), allocatable, intent(out) :: block_weight(:)
integer :: n_y, n_g, g, n, j, b
real(dp) :: wg, gs
logical, allocatable :: member(:, :)
n_y = size(group_loadings, 1)
n_g = size(group_loadings, 2)
member = isclose(group_loadings, 1.0_dp)
allocate (block(n_y, n_x))
block = 0
if (block_mode == BLOCK_ROW) then
   if (present(row_weights)) then
      if (size(row_weights) /= n_y) call fl_error('row_weights shape != (N,)')
   end if
   allocate (block_weight(n_y))
   block_weight = 0.0_dp
   do g = 1, n_g
      gs = count(member(:, g))
      if (group_penalty == GP_YUAN_LIN) then
         wg = sqrt(gs)
      else
         wg = sqrt(gs/n_g)
      end if
      do n = 1, n_y
         if (.not. member(n, g)) cycle
         if (present(row_weights)) then
            block_weight(n) = block_weight(n) + (1.0_dp - l1_weight)*lam*wg*row_weights(n)
         else
            block_weight(n) = block_weight(n) + (1.0_dp - l1_weight)*lam*wg
         end if
         block(n, :) = n
      end do
   end do
else
   if (any(count(member, dim=2) > 1)) &
      call fl_error('cluster_factor blocks need each response in at most one group')
   if (present(col_weights)) then
      if (any(shape(col_weights) /= [n_g, n_x])) call fl_error('col_weights shape != (G, M)')
   end if
   allocate (block_weight(n_g*n_x))
   do g = 1, n_g
      gs = count(member(:, g))
      if (group_penalty == GP_YUAN_LIN) then
         wg = sqrt(gs)
      else
         wg = sqrt(gs/n_g)
      end if
      do j = 1, n_x
         b = (g - 1)*n_x + j
         if (present(col_weights)) then
            block_weight(b) = (1.0_dp - l1_weight)*lam*wg*col_weights(g, j)
         else
            block_weight(b) = (1.0_dp - l1_weight)*lam*wg
         end if
         do n = 1, n_y
            if (member(n, g)) block(n, j) = b
         end do
      end do
   end do
end if
end subroutine group_blocks

function solve_group_lasso_problem(x, y, group_loadings, valid_mask, reg_lambda, span, nonneg, &
   factors_beta_loading_signs, factors_beta_prior, group_penalty, l1_weight, penalty_weights, &
   row_weights, block_mode, col_weights, loss_normalization, beta_lower_bounds, beta_upper_bounds) &
   result(r)
! solve_group_lasso_cvx_problem: fit + (1 - alpha) lambda sum_g w_g sum_{blocks} ||beta - beta0||
! + alpha lambda sum pw |beta - beta0| (alpha = l1_weight in [0, 1]), with the constraints of
! the LASSO. group_loadings (N x G) marks membership with 1; block_mode 'row' (default) or
! 'cluster_factor'; group_penalty 'normalized' (default) or 'yuan_lin'
real(dp), intent(in) :: x(:, :), y(:, :), group_loadings(:, :)
real(dp), intent(in), optional :: valid_mask(:, :), reg_lambda, span, factors_beta_loading_signs(:, :), &
   factors_beta_prior(:, :), l1_weight, penalty_weights(:, :), row_weights(:), col_weights(:, :), &
   beta_lower_bounds(:, :), beta_upper_bounds(:, :)
logical, intent(in), optional :: nonneg
character(len=*), intent(in), optional :: group_penalty, block_mode, loss_normalization
type(lasso_result_t) :: r
type(lasso_result_t), allocatable :: rs(:)
real(dp) :: lam
lam = 1.0e-8_dp; if (present(reg_lambda)) lam = reg_lambda
rs = solve_group_lasso_path(x, y, group_loadings, [lam], valid_mask, span, nonneg, &
   factors_beta_loading_signs, factors_beta_prior, group_penalty, l1_weight, penalty_weights, &
   row_weights, block_mode, col_weights, loss_normalization, beta_lower_bounds, beta_upper_bounds)
r = rs(1)
end function solve_group_lasso_problem

function solve_group_lasso_path(x, y, group_loadings, reg_lambdas, valid_mask, span, nonneg, &
   factors_beta_loading_signs, factors_beta_prior, group_penalty, l1_weight, penalty_weights, &
   row_weights, block_mode, col_weights, loss_normalization, beta_lower_bounds, beta_upper_bounds) &
   result(results)
! solve_group_lasso_path: the sparse group LASSO at each lambda of reg_lambdas (in the given order),
! each solve warm-started from the previous solution
real(dp), intent(in) :: x(:, :), y(:, :), group_loadings(:, :), reg_lambdas(:)
real(dp), intent(in), optional :: valid_mask(:, :), span, factors_beta_loading_signs(:, :), &
   factors_beta_prior(:, :), l1_weight, penalty_weights(:, :), row_weights(:), col_weights(:, :), &
   beta_lower_bounds(:, :), beta_upper_bounds(:, :)
logical, intent(in), optional :: nonneg
character(len=*), intent(in), optional :: group_penalty, block_mode, loss_normalization
type(lasso_result_t), allocatable :: results(:)
real(dp), allocatable :: y_used(:, :), valid(:, :), weights(:, :), prior(:, :), lo(:, :), hi(:, :), &
   u(:, :), pw(:, :)
type(penalized_problem_t) :: p
integer :: n_y, n_x, t, ln, gp, bm, k, its
real(dp) :: alpha
logical :: feasible
call validate_span(span)
if (size(reg_lambdas) == 0) call fl_error('reg_lambdas must be non-empty')
if (minval(reg_lambdas) < 0.0_dp) call fl_error('reg_lambdas must be non-negative')
gp = GP_NORMALIZED
if (present(group_penalty)) then
   select case (group_penalty)
   case ('normalized')
      gp = GP_NORMALIZED
   case ('yuan_lin')
      gp = GP_YUAN_LIN
   case default
      call fl_error("group_penalty must be 'normalized' or 'yuan_lin'")
   end select
end if
alpha = 0.0_dp; if (present(l1_weight)) alpha = l1_weight
if (.not. (alpha >= 0.0_dp .and. alpha <= 1.0_dp)) call fl_error('l1_weight must lie in [0, 1]')
bm = BLOCK_ROW
if (present(block_mode)) then
   select case (block_mode)
   case ('row')
      bm = BLOCK_ROW
   case ('cluster_factor')
      bm = BLOCK_CLUSTER_FACTOR
   case default
      call fl_error("block_mode must be 'row' or 'cluster_factor'")
   end select
end if
ln = LN_SAMPLE; if (present(loss_normalization)) ln = loss_normalization_code(loss_normalization)
call prepare(x, y, n_y, n_x, t, y_used, valid, valid_mask)
if (size(group_loadings, 1) /= n_y) call fl_error('group_loadings must have one row per response')
allocate (results(size(reg_lambdas)))
if (t < 5) then
   call fl_warn('insufficient observations for group lasso')
   do k = 1, size(reg_lambdas)
      results(k) = nan_result(n_y, n_x)
   end do
   return
end if
allocate (lo(n_y, n_x), hi(n_y, n_x))
call coefficient_box(n_y, n_x, lo, hi, feasible, nonneg, factors_beta_loading_signs, &
   beta_lower_bounds, beta_upper_bounds)
weights = compute_solver_weights(t, n_y, valid, span)
prior = clean_beta_prior(n_y, n_x, factors_beta_prior)
if (.not. feasible) then
   call fl_warn('group lasso problem not solved')
   do k = 1, size(reg_lambdas)
      results(k) = nan_result(n_y, n_x)
   end do
   return
end if
allocate (pw(n_y, n_x))
pw = 1.0_dp
if (present(penalty_weights)) then
   if (any(shape(penalty_weights) /= [n_y, n_x])) call fl_error('penalty_weights shape != (N, M)')
   pw = penalty_weights
end if
call build_fit(x, y_used, weights, loss_scales(weights, t, ln), prior, p)
p%lo = lo - prior
p%hi = hi - prior
allocate (u(n_y, n_x))
u = 0.0_dp
do k = 1, size(reg_lambdas)
   call group_blocks(group_loadings, n_x, bm, gp, reg_lambdas(k), alpha, row_weights, col_weights, &
      p%block, p%block_weight)
   if (alpha > 0.0_dp) then
      p%l1 = alpha*reg_lambdas(k)*pw
   else
      ! no elementwise term: the penalty weights are ignored, as in the Python
      if (.not. allocated(p%l1)) allocate (p%l1(n_y, n_x))
      p%l1 = 0.0_dp
   end if
   call solve_penalized(p, u, solver_tolerance, iterations=its)
   results(k) = finish(x, y_used, prior + u, weights, its, loss_scales(weights, t, ln), &
      penalty_value(p, u))
end do
end function solve_group_lasso_path

function solve_cooperative_group_lasso(x, y, group_loadings, valid_mask, reg_lambda, span, &
   factors_beta_prior, group_penalty, l1_weight, col_weights, loss_normalization) result(r)
! solve_cooperative_group_lasso_cvx_problem: fit + (1 - alpha) lambda sum_g w_g sum_j
! (||(beta - beta0)_{g,j}+|| + ||(beta - beta0)_{g,j}-||) + alpha lambda ||beta - beta0||_1 on
! cluster x factor blocks; no sign or bound constraints
real(dp), intent(in) :: x(:, :), y(:, :), group_loadings(:, :)
real(dp), intent(in), optional :: valid_mask(:, :), reg_lambda, span, factors_beta_prior(:, :), &
   l1_weight, col_weights(:, :)
character(len=*), intent(in), optional :: group_penalty, loss_normalization
type(lasso_result_t) :: r
real(dp), allocatable :: y_used(:, :), valid(:, :), weights(:, :), prior(:, :), u(:, :)
type(penalized_problem_t) :: p
integer :: n_y, n_x, t, ln, gp, its
real(dp) :: lam, alpha
call validate_span(span)
lam = 1.0e-8_dp; if (present(reg_lambda)) lam = reg_lambda
gp = GP_NORMALIZED
if (present(group_penalty)) then
   select case (group_penalty)
   case ('normalized')
      gp = GP_NORMALIZED
   case ('yuan_lin')
      gp = GP_YUAN_LIN
   case default
      call fl_error("group_penalty must be 'normalized' or 'yuan_lin'")
   end select
end if
alpha = 0.0_dp; if (present(l1_weight)) alpha = l1_weight
if (.not. (alpha >= 0.0_dp .and. alpha <= 1.0_dp)) call fl_error('l1_weight must lie in [0, 1]')
ln = LN_SAMPLE; if (present(loss_normalization)) ln = loss_normalization_code(loss_normalization)
call prepare(x, y, n_y, n_x, t, y_used, valid, valid_mask)
if (t < 5) then
   call fl_warn('insufficient observations for cooperative lasso')
   r = nan_result(n_y, n_x)
   return
end if
weights = compute_solver_weights(t, n_y, valid, span)
prior = clean_beta_prior(n_y, n_x, factors_beta_prior)
call build_fit(x, y_used, weights, loss_scales(weights, t, ln), prior, p)
call group_blocks(group_loadings, n_x, BLOCK_CLUSTER_FACTOR, gp, lam, alpha, col_weights=col_weights, &
   block=p%block, block_weight=p%block_weight)
allocate (p%l1(n_y, n_x), p%lo(n_y, n_x), p%hi(n_y, n_x), u(n_y, n_x))
p%l1 = alpha*lam
p%lo = neg_inf()
p%hi = pos_inf()
p%cooperative = .true.
u = 0.0_dp
call solve_penalized(p, u, solver_tolerance, iterations=its)
r = finish(x, y_used, prior + u, weights, its, loss_scales(weights, t, ln), penalty_value(p, u))
end function solve_cooperative_group_lasso

function solve_ridge_problem(x, y, valid_mask, reg_lambda, span, loss_normalization) result(r)
! solve_ridge_cvx_problem: fit + lambda ||beta||_F^2 (no factor 1/2), per response the normal
! equations (G_n + lambda I) beta_n = c_n; lambda = 0 gives the minimum-norm weighted least
! squares (numpy lstsq), lambda = +inf zero loadings; empty responses get zero loadings
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), intent(in), optional :: valid_mask(:, :), reg_lambda, span
character(len=*), intent(in), optional :: loss_normalization
type(lasso_result_t) :: r
real(dp), allocatable :: y_used(:, :), valid(:, :), weights(:, :), beta(:, :), a(:, :), xw(:, :), s(:)
type(penalized_problem_t) :: p
integer :: n_y, n_x, t, ln, n, j
real(dp) :: lam
logical :: ok
call validate_span(span)
lam = 1.0e-5_dp; if (present(reg_lambda)) lam = reg_lambda
if (is_nan(lam) .or. lam < 0.0_dp) call fl_error('RIDGE reg_lambda must be nonnegative')
ln = LN_SAMPLE; if (present(loss_normalization)) ln = loss_normalization_code(loss_normalization)
call prepare(x, y, n_y, n_x, t, y_used, valid, valid_mask)
if (t == 0) then
   call fl_warn('insufficient observations for ridge: t=0')
   r = nan_result(n_y, n_x)
   return
end if
weights = compute_solver_weights(t, n_y, valid, span)
allocate (beta(n_y, n_x))
if (.not. is_finite(lam)) then
   beta = 0.0_dp
else if (lam == 0.0_dp) then
   allocate (xw(t, n_x))
   do n = 1, n_y
      xw = x*spread(weights(:, n), 2, n_x)
      beta(n, :) = lstsq_min_norm(xw, y_used(:, n)*weights(:, n))
   end do
else
   s = loss_scales(weights, t, ln)
   beta = 0.0_dp                    ! zero prior for the fit terms (ridge is zero-centred)
   call build_fit(x, y_used, weights, s, beta, p)
   allocate (a(n_x, n_x))
   do n = 1, n_y
      a = p%gram(:, :, n)
      do j = 1, n_x
         a(j, j) = a(j, j) + lam
      end do
      call cholesky_solve(a, p%lin(:, n), beta(n, :), ok)
      if (.not. ok) beta(n, :) = 0.0_dp
   end do
end if
do n = 1, n_y
   if (sum(weights(:, n)**2) == 0.0_dp) beta(n, :) = 0.0_dp
end do
if (is_finite(lam) .and. lam > 0.0_dp) then
   r = finish(x, y_used, beta, weights, 0, s/max(1.0_dp, lam), lam/max(1.0_dp, lam)*sum(beta**2))
else
   r = finish(x, y_used, beta, weights, 0)
end if
end function solve_ridge_problem

function solve_unilasso_problem(x, y, valid_mask, reg_lambda, span, loo, non_negative) result(r)
! solve_unilasso_cvx_problem (Chatterjee, Hastie and Tibshirani 2025), per response on its valid
! rows: univariate slopes s_j = x_j'y / x_j'x_j, leave-one-out (loo, default) or in-sample
! univariate fits eta, then min_theta (1/T_k) ||y - eta theta||^2 + lambda ||theta||_1 with
! theta >= 0 (non_negative, default); beta_j = theta_j s_j. Responses with fewer than 5 valid
! rows keep zero loadings
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), intent(in), optional :: valid_mask(:, :), reg_lambda, span
logical, intent(in), optional :: loo, non_negative
type(lasso_result_t) :: r
real(dp), allocatable :: y_used(:, :), valid(:, :), weights(:, :), beta(:, :), xk(:, :), yk(:), &
   eta(:, :), s_xx(:), s_xy(:), slope(:), theta(:, :)
logical, allocatable :: rows(:)
type(penalized_problem_t) :: p
integer :: n_y, n_x, t, k, tk, i, j, its, it_total
real(dp) :: lam, num, den
logical :: use_loo, nonneg
call validate_span(span)
lam = 1.0e-8_dp; if (present(reg_lambda)) lam = reg_lambda
use_loo = .true.; if (present(loo)) use_loo = loo
nonneg = .true.; if (present(non_negative)) nonneg = non_negative
call prepare(x, y, n_y, n_x, t, y_used, valid, valid_mask)
if (t < 5) then
   call fl_warn('insufficient observations for unilasso')
   r = nan_result(n_y, n_x)
   return
end if
weights = compute_solver_weights(t, n_y, valid, span)
allocate (beta(n_y, n_x), s_xx(n_x), s_xy(n_x), slope(n_x))
beta = 0.0_dp
it_total = 0
do k = 1, n_y
   rows = valid(:, k) > 0.0_dp
   tk = count(rows)
   if (tk < 5) cycle
   xk = x(pack([(i, i=1, t)], rows), :)
   yk = pack(y_used(:, k), rows)
   do j = 1, n_x
      s_xx(j) = sum(xk(:, j)**2)
      s_xy(j) = sum(xk(:, j)*yk)
      slope(j) = merge(s_xy(j)/s_xx(j), 0.0_dp, s_xx(j) > 0.0_dp)
   end do
   allocate (eta(tk, n_x))
   do j = 1, n_x
      do i = 1, tk
         if (use_loo) then
            num = s_xy(j) - xk(i, j)*yk(i)
            den = s_xx(j) - xk(i, j)*xk(i, j)
            eta(i, j) = xk(i, j)*merge(num/den, 0.0_dp, den > 0.0_dp)
         else
            eta(i, j) = xk(i, j)*slope(j)
         end if
      end do
   end do
   ! stage 2: (1/tk) ||eta theta - y||^2 + lambda ||theta||_1, theta >= 0
   p%n_y = 1
   p%n_x = n_x
   if (allocated(p%gram)) deallocate (p%gram, p%lin, p%l1, p%lo, p%hi, p%block)
   allocate (p%gram(n_x, n_x, 1), p%lin(n_x, 1), p%l1(1, n_x), p%lo(1, n_x), p%hi(1, n_x), p%block(1, n_x))
   p%gram(:, :, 1) = matmul(transpose(eta), eta)/tk
   p%lin(:, 1) = matmul(transpose(eta), yk)/tk
   p%l1 = lam
   p%lo = merge(0.0_dp, neg_inf(), nonneg)
   p%hi = pos_inf()
   p%block = 0
   allocate (theta(1, n_x))
   theta = 0.0_dp
   call solve_penalized(p, theta, solver_tolerance, iterations=its)
   it_total = it_total + its
   beta(k, :) = theta(1, :)*slope
   deallocate (eta, theta)
end do
r = finish(x, y_used, beta, weights, it_total)
end function solve_unilasso_problem

end module fl_solvers
