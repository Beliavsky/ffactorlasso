! the five solvers against the Python solvers (CVXPY / CLARABEL at 1e-12 tolerances,
! python/ref_solvers.py). The optimal objective values are compared tightly (relative 1e-11), and
! the Fortran objective must not exceed CLARABEL's; loadings and diagnostics are compared at the
! accuracy an interior-point solve reaches on flat directions of the objective (atol 1e-6)
program test_solvers
use fl_kinds, only: dp, is_nan, pos_inf
use fl_testing, only: ref, check, check_true, report
use fl_solvers
implicit none
real(dp), allocatable :: x(:, :), y(:, :), signs(:, :), prior(:, :), pw(:, :), lower(:, :), upper(:, :), &
   groups(:, :), row_weights(:, :), col_weights(:, :), lams(:, :), pb(:, :)
type(lasso_result_t) :: r
type(lasso_result_t), allocatable :: path(:)
real(dp), parameter :: atol = 1.0e-6_dp, rtol = 1.0e-6_dp
integer :: k, n

x = ref('solvers/x')
y = ref('solvers/y')
signs = ref('solvers/signs')
prior = ref('solvers/prior')
pw = ref('solvers/pw')
lower = ref('solvers/lower')
upper = ref('solvers/upper')
groups = ref('solvers/groups')
row_weights = ref('solvers/row_weights')
col_weights = ref('solvers/col_weights')
n = size(y, 2)

r = solve_lasso_problem(x, y, reg_lambda=0.05_dp)
call compare('lasso_plain', r)
r = solve_lasso_problem(x, y, reg_lambda=0.02_dp, span=24.0_dp, factors_beta_loading_signs=signs, &
   factors_beta_prior=prior, penalty_weights=pw, loss_normalization='weight_sum')
call compare('lasso_full', r)
r = solve_lasso_problem(x, y, reg_lambda=0.01_dp, nonneg=.true., beta_lower_bounds=lower, &
   beta_upper_bounds=upper)
call compare('lasso_bounds', r)
r = solve_lasso_problem(x, y, reg_lambda=1.0e-8_dp, span=60.0_dp)
call compare('lasso_tiny', r)

r = solve_group_lasso_problem(x, y, groups, reg_lambda=0.1_dp)
call compare('group_row', r)
r = solve_group_lasso_problem(x, y, groups, reg_lambda=0.08_dp, group_penalty='yuan_lin', &
   l1_weight=0.3_dp, row_weights=row_weights(1, :), factors_beta_loading_signs=signs, &
   factors_beta_prior=prior, penalty_weights=pw, span=36.0_dp)
call compare('group_sparse', r)
r = solve_group_lasso_problem(x, y, groups, reg_lambda=0.15_dp, block_mode='cluster_factor', &
   col_weights=col_weights, beta_lower_bounds=lower, beta_upper_bounds=upper, &
   loss_normalization='weight_sum')
call compare('group_cluster', r)
lams = ref('solvers/path_lambdas')
path = solve_group_lasso_path(x, y, groups, lams(1, :), block_mode='cluster_factor', &
   l1_weight=0.2_dp, nonneg=.true.)
allocate (pb(size(lams)*n, size(x, 2)))
do k = 1, size(path)
   pb((k - 1)*n + 1:k*n, :) = path(k)%estimated_beta
end do
call check('group lasso path', pb, ref('solvers/path_beta'), rtol, atol)
pb = ref('solvers/path_objective')
call check('group lasso path objectives', [(path(k)%objective, k=1, size(path))], pb(1, :), 1.0e-11_dp)
call check_true('group lasso path objectives <= CLARABEL', &
   all([(path(k)%objective, k=1, size(path))] <= pb(1, :)*(1 + 1.0e-12_dp)))

r = solve_cooperative_group_lasso(x, y, groups, reg_lambda=0.12_dp)
call compare('coop', r)
r = solve_cooperative_group_lasso(x, y, groups, reg_lambda=0.1_dp, l1_weight=0.4_dp, &
   factors_beta_prior=prior, col_weights=col_weights, span=48.0_dp, group_penalty='yuan_lin')
call compare('coop_l1', r)

r = solve_ridge_problem(x, y, reg_lambda=0.1_dp)
call compare('ridge', r)
r = solve_ridge_problem(x, y, reg_lambda=0.05_dp, span=30.0_dp, loss_normalization='weight_sum')
call compare('ridge_ws', r)
r = solve_ridge_problem(x, y, reg_lambda=0.0_dp, span=30.0_dp)
call compare('ridge_zero', r)
r = solve_ridge_problem(x, y, reg_lambda=pos_inf())
call compare('ridge_inf', r)

r = solve_unilasso_problem(x, y, reg_lambda=0.01_dp)
call compare('uni', r)
r = solve_unilasso_problem(x, y, reg_lambda=0.02_dp, loo=.false., non_negative=.false., span=40.0_dp)
call compare('uni_in', r)

! an infeasible box (sign >= 0 with an upper bound below 0) gives a NaN result
signs = 1.0_dp
upper = -1.0_dp
r = solve_lasso_problem(x, y, reg_lambda=0.01_dp, factors_beta_loading_signs=signs, beta_upper_bounds=upper)
call check_true('infeasible constraints give a NaN result', .not. r%solved .and. all(is_nan(r%estimated_beta)))
call report('test_solvers')

contains

subroutine compare(name, res)
character(len=*), intent(in) :: name
type(lasso_result_t), intent(in) :: res
real(dp), allocatable :: obj(:, :)
call check(name//' beta', res%estimated_beta, ref('solvers/'//name//'_beta'), rtol, atol)
call check(name//' diagnostics', reshape([res%alpha, res%ss_total, res%ss_res, res%r2], &
   [size(res%alpha), 4]), ref('solvers/'//name//'_diag'), rtol, atol)
obj = ref('solvers/'//name//'_objective')
if (.not. is_nan(obj(1, 1))) then
   call check(name//' objective', res%objective, obj(1, 1), 1.0e-11_dp)
   call check_true(name//' objective <= CLARABEL', res%objective <= obj(1, 1) + 1.0e-12_dp*abs(obj(1, 1)))
end if
write (*, '(5x, a, i0)') 'iterations: ', res%iterations
end subroutine compare

end program test_solvers
