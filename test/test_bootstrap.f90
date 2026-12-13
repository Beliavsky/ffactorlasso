! nowcasts and the wild bootstrap (fl_bootstrap) against factorlasso.LassoModel.nowcast and
! bootstrap_factor_betas with supplied multipliers (python/ref_bootstrap.py). Bootstrap draws are
! full refits whose loadings carry the interior-point accuracy of the references: in draw 15 the
! CLARABEL loadings differ from the Fortran ones by 4.0e-5, and evaluated in the Python problem the
! Fortran solution is feasible with an objective lower by 6.9e-11 (relative 4e-7). Draws are
! therefore compared with atol 5e-5, and the near-zero frequencies of the intervals (which count
! |draw| <= 1e-7) may differ by one draw
program test_bootstrap
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_estimator
use fl_bootstrap
implicit none
real(dp), allocatable :: x(:, :), y(:, :), target(:, :), mult(:, :), e(:, :), d(:, :), pw(:), a(:, :)
type(lasso_model_t) :: m
type(nowcast_result_t) :: nc
type(bootstrap_result_t) :: bs
integer :: b, n

x = ref('bootstrap/x')
y = ref('bootstrap/y')
target = ref('bootstrap/target')
n = size(y, 2)

m = lasso_model_t(model_type=LASSO, reg_lambda=1.0e-6_dp)
call fit(m, x, y)
nc = nowcast(m, target)
call compare_nowcast('nowcast_uniform', nc)
m = lasso_model_t(model_type=LASSO, reg_lambda=1.0e-6_dp, has_span=.true., span=30.0_dp)
call fit(m, x, y)
nc = nowcast(m, target)
call compare_nowcast('nowcast_ewma', nc)
m = lasso_model_t(model_type=LASSO, reg_lambda=1.0e-6_dp)
call fit(m, x, y)
nc = nowcast(m, target, alpha_span=20.0_dp)
call compare_nowcast('nowcast_alpha', nc)

mult = ref('bootstrap/multipliers')
m = lasso_model_t(model_type=GROUP_LASSO, reg_lambda=3.0e-6_dp, auto_sign_constraints=.true.)
m%group_data = [2, 2, 5, 5, 5, 1]
bs = bootstrap_factor_betas(m, x, y, draws=size(mult, 1), bandwidth=4.0_dp, multipliers=mult)
call check('bootstrap estimate', bs%estimate, ref('bootstrap/estimate'), 1.0e-6_dp, 1.0e-5_dp)
allocate (d(size(mult, 1)*n, size(x, 2)))
do b = 1, size(mult, 1)
   d((b - 1)*n + 1:b*n, :) = bs%draws(b, :, :)
end do
call check('bootstrap draws', d, ref('bootstrap/draws'), 1.0e-6_dp, 5.0e-5_dp)
call check('bootstrap response support', reshape([bs%support_observations, bs%support_effective_observations, &
   bs%support_residual_std], [n, 3]), ref('bootstrap/support'), 1.0e-6_dp, 1.0e-9_dp)
e = ref('bootstrap/audit')
call check_true('bootstrap audits: clusters and sign changes', all(bs%audit_clusters == nint(e(:, 1))) .and. &
   all(bs%sign_cells_changed == nint(e(:, 2))))
call compare_intervals('bootstrap intervals (percentile, 90%)', bootstrap_intervals(bs, 0.9_dp), &
   ref('bootstrap/intervals'))
call compare_intervals('bootstrap intervals (basic)', bootstrap_intervals(bs, method='basic'), &
   ref('bootstrap/intervals_basic'))
pw = [(0.1_dp + 0.2_dp*(b - 1)/(n - 1), b=1, n)]
a = bootstrap_portfolio_intervals(bs, pw)
call compare_intervals('bootstrap portfolio intervals', a, ref('bootstrap/portfolio'))
call report('test_bootstrap')

contains

subroutine compare_intervals(name, actual, expected)
! estimate, bounds, mean and bias at the draws' tolerance; near-zero frequency within one draw
character(len=*), intent(in) :: name
real(dp), intent(in) :: actual(:, :), expected(:, :)
call check(name, actual(:, 1:5), expected(:, 1:5), 1.0e-6_dp, 5.0e-5_dp)
call check_true(name//' near-zero frequency within one draw', &
   all(abs(actual(:, 6) - expected(:, 6)) <= 1.0_dp/size(mult, 1) + 1.0e-12_dp))
end subroutine compare_intervals

subroutine compare_nowcast(name, r)
character(len=*), intent(in) :: name
type(nowcast_result_t), intent(in) :: r
real(dp), allocatable :: v(:, :)
call check(name//' prediction', r%prediction, ref('bootstrap/'//name//'_prediction'), 1.0e-6_dp, 2.0e-7_dp)
v = ref('bootstrap/'//name//'_stat_alpha')
call check(name//' stat_alpha', r%stat_alpha, v(1, :), 1.0e-6_dp, 1.0e-8_dp)
v = ref('bootstrap/'//name//'_effective_n')
call check(name//' effective_n_obs', r%effective_n_obs, v(1, :), 1.0e-13_dp)
end subroutine compare_nowcast

end program test_bootstrap
