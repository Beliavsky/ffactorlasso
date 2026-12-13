! LassoModel (fl_estimator) against factorlasso.LassoModel (python/ref_estimator.py): coef_,
! intercept_, alpha_const_, diagnostics, loss masses, predict and score for the LASSO, GROUP_LASSO,
! COOPERATIVE_GROUP_LASSO, RIDGE and UNILASSO modes and HCGL / FCGL with external clusters,
! explicit signs, priors, exclusions, nonneg, demean=False, both loss normalizations, the
! single-response reduction and the lambda paths.
! The decisive check is the objective: the Fortran objective must not exceed CLARABEL's and must
! agree with it to 1e-8 relative. The panels are daily returns, so the objectives are of order
! 1e-5 and nearly flat along some directions; there even very tight CLARABEL solves stop short of
! the optimum in the loadings. In the expert-budget GROUP_LASSO case, tightening CLARABEL moves its
! objective down toward the Fortran one (still above it) and its loadings toward the Fortran
! loadings (gap 3.4e-5, then 8.5e-6). Loadings are therefore compared with atol 1e-5, and the
! quantities computed from them (predictions, intercepts, diagnostics, score) accordingly
program test_estimator
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_estimator
implicit none
real(dp), allocatable :: x(:, :), y(:, :), gd(:, :), cl(:, :), signs(:, :), prior(:, :), exc(:, :), &
   lams(:, :), pc(:, :), sc(:, :)
type(lasso_model_t) :: m, one
type(lasso_model_t), allocatable :: path(:)
integer, allocatable :: group_data(:), clusters(:)
integer :: k, n
real(dp), parameter :: atol = 1.0e-5_dp, rtol = 1.0e-6_dp

x = ref('estimator/x')
y = ref('estimator/y')
gd = ref('estimator/group_data')
cl = ref('estimator/clusters')
group_data = nint(gd(1, :))
clusters = nint(cl(1, :))
signs = ref('estimator/signs')
prior = ref('estimator/prior')
exc = ref('estimator/excluded')
n = size(y, 2)

m = lasso_model_t(model_type=LASSO, reg_lambda=1.0e-6_dp)
call fit(m, x, y)
call compare('lasso', m)

m = lasso_model_t(model_type=LASSO, reg_lambda=2.0e-6_dp, has_span=.true., span=24.0_dp)
m%factors_beta_loading_signs = signs
m%factors_beta_prior = prior
m%excluded_factors = exc > 0.5_dp
call fit(m, x, y)
call compare('lasso_restr', m)

m = lasso_model_t(model_type=LASSO, reg_lambda=1.0e-6_dp, demean=.false., warmup_period=-1, &
   nonneg=.true., loss_normalization='weight_sum')
call fit(m, x, y)
call compare('lasso_nodemean', m)

m = lasso_model_t(model_type=GROUP_LASSO, reg_lambda=3.0e-6_dp, l1_weight=0.25_dp, &
   group_penalty='yuan_lin', has_span=.true., span=36.0_dp)
m%group_data = group_data
call fit(m, x, y)
call compare('group', m)

m = lasso_model_t(model_type=COOPERATIVE_GROUP_LASSO, reg_lambda=3.0e-6_dp)
m%group_data = group_data
m%factors_beta_prior = prior
call fit(m, x, y)
call compare('coop', m)

m = lasso_model_t(model_type=RIDGE, reg_lambda=1.0e-5_dp, has_span=.true., span=30.0_dp)
call fit(m, x, y)
call compare('ridge', m)

m = lasso_model_t(model_type=UNILASSO, reg_lambda=1.0e-6_dp)
call fit(m, x, y)
call compare('uni', m)

m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=4.0e-6_dp)
call fit(m, x, y, external_clusters=clusters)
call compare('hcgl', m)
call check_true('hcgl clusters_ drop the zeroed response', all(m%clusters == merge(0, clusters, &
   [(k == n, k=1, n)])))

m = lasso_model_t(model_type=FACTOR_CLUSTER_GROUP_LASSO, reg_lambda=4.0e-6_dp, has_span=.true., span=48.0_dp)
m%factors_beta_loading_signs = signs
call fit(m, x, y, external_clusters=clusters)
call compare('fcgl', m)

one = lasso_model_t(model_type=GROUP_LASSO, reg_lambda=1.0e-6_dp)
one%group_data = group_data(1:1)
call fit(one, x, y(:, 1:1))
call check('single response reduces to LASSO', one%coef, ref('estimator/single_coef'), rtol, atol)

lams = ref('estimator/path_lambdas')
m = lasso_model_t(model_type=GROUP_LASSO)
m%group_data = group_data
path = fit_reg_lambda_path(m, x, y, lams(1, :))
pc = path_coef(path)
call check('group lasso lambda path', pc, ref('estimator/path_group_coef'), rtol, atol)
call check_true('path template stays unfitted', .not. m%fitted)
m = lasso_model_t(model_type=LASSO, has_span=.true., span=40.0_dp)
path = fit_reg_lambda_path(m, x, y, lams(1, :))
pc = path_coef(path)
call check('lasso lambda path', pc, ref('estimator/path_lasso_coef'), rtol, atol)

! ---- the prior machinery: automatic signs, adaptive weights, OLS priors, expert bounds
m = lasso_model_t(model_type=LASSO, reg_lambda=2.0e-6_dp, has_span=.true., span=24.0_dp, &
   auto_sign_constraints=.true., auto_sign_use_fit_span=.true., auto_sign_adaptive_weights=.true.)
call fit(m, x, y)
call compare_priors('auto_lasso', m)

m = lasso_model_t(model_type=GROUP_LASSO, reg_lambda=3.0e-6_dp, l1_weight=0.3_dp, auto_sign_constraints=.true., &
   auto_sign_threshold_t=1.0_dp, auto_sign_adaptive_weights=.true., auto_sign_adaptive_gamma=0.5_dp, &
   has_auto_sign_ewma_span=.true., auto_sign_ewma_span=50.0_dp)
m%group_data = group_data
m%auto_sign_excluded_factors = [4]
call fit(m, x, y)
call compare_priors('auto_group', m)

m = lasso_model_t(model_type=FACTOR_CLUSTER_GROUP_LASSO, reg_lambda=4.0e-6_dp, auto_sign_constraints=.true., &
   auto_sign_variance='date', auto_sign_adaptive_weights=.true.)
m%factors_beta_loading_signs = signs
call fit(m, x, y, external_clusters=clusters)
call compare_priors('auto_fcgl', m)

m = lasso_model_t(model_type=LASSO, reg_lambda=2.0e-6_dp, apply_ols_prior=.true., auto_sign_constraints=.true., &
   has_span=.true., span=36.0_dp)
allocate (m%factor_for_prior(n, 2))
m%factor_for_prior = 0
m%factor_for_prior(1, 1) = 1
m%factor_for_prior(2, :) = [1, 3]
m%factor_for_prior(4, :) = [2, 4]
m%factors_beta_prior = prior
call fit(m, x, y)
call compare_priors('ols_prior', m)

m = lasso_model_t(model_type=LASSO, reg_lambda=2.0e-6_dp, apply_ols_prior=.true., &
   has_expert_prior_bound_n_std=.true., expert_prior_bound_n_std=1.0_dp, expert_prior_hac_lags=2, &
   expert_prior_bound_centre='floor')
call fit(m, x, y)
call compare_priors('bounds_nstd', m)

m = lasso_model_t(model_type=GROUP_LASSO, reg_lambda=3.0e-6_dp, apply_ols_prior=.true., &
   expert_prior_bound_scope='named')
m%group_data = group_data
m%expert_prior_exposure_budget = ref('estimator/budget')
allocate (m%factor_for_prior(n, 1))
m%factor_for_prior = 0
m%factor_for_prior(2, 1) = 1
m%factor_for_prior(3, 1) = 3
call fit(m, x, y)
call compare_priors('bounds_budget', m)

m = lasso_model_t(model_type=GROUP_LASSO, reg_lambda=3.0e-6_dp, apply_ols_prior=.true., &
   expert_prior_budget_rule='cluster_mean')
m%group_data = group_data
call fit(m, x, y)
call compare_priors('bounds_cluster_mean', m)

! ---- the multi-factor (conditional) sign rule
m = lasso_model_t(model_type=LASSO, reg_lambda=2.0e-6_dp, has_span=.true., span=30.0_dp, &
   auto_sign_constraints=.true., auto_sign_method='multi_factor_sign_guided', has_auto_sign_threshold_t=.true., &
   auto_sign_threshold_t=1.5_dp, auto_sign_use_fit_span=.true., auto_sign_adaptive_weights=.true.)
call fit(m, x, y)
call compare_priors('cond_lasso', m)
call check_true('cond_lasso adaptive layer is single-factor', m%adaptive_sign_method == 'single_factor_sign_guided' &
   .and. m%auto_sign_method_used == 'multi_factor_sign_guided')
m = lasso_model_t(model_type=FACTOR_CLUSTER_GROUP_LASSO, reg_lambda=4.0e-6_dp, auto_sign_constraints=.true., &
   auto_sign_method='conditional', auto_sign_on_unidentified='release')
call fit(m, x, y, external_clusters=clusters)
call compare_priors('cond_fcgl', m)

! ---- discovered response clusters (dependence matrix, dendrogram cut)
m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=4.0e-6_dp, auto_sign_constraints=.true.)
call fit(m, x, y)
call compare_priors('disc_hcgl', m)
call compare_clusters('disc_hcgl', m)
m = lasso_model_t(model_type=FACTOR_CLUSTER_GROUP_LASSO, reg_lambda=4.0e-6_dp, has_span=.true., span=30.0_dp, &
   dependence_measure=DEP_SPEARMAN, has_cluster_correlation_span=.true., cluster_correlation_span=40.0_dp, &
   has_n_clusters=.true., n_clusters=3, linkage_method='average')
call fit(m, x, y)
call compare_priors('disc_fcgl', m)
call compare_clusters('disc_fcgl', m)
m = lasso_model_t(model_type=COOPERATIVE_CLUSTER_GROUP_LASSO, reg_lambda=3.0e-6_dp, dependence_measure=DEP_GERBER, &
   cluster_correlation_transform=CT_REMOVE_PC1, distance_transform=DT_CHORD, cutoff_fraction=0.6_dp)
call fit(m, x, y)
call compare_priors('disc_coop', m)
call compare_clusters('disc_coop', m)
m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=3.0e-6_dp, apply_ols_prior=.true., &
   expert_prior_budget_rule='cluster_mean')
call fit(m, x, y)
call compare_priors('disc_budget', m)
call compare_clusters('disc_budget', m)
call report('test_estimator')

contains

subroutine compare(name, mm)
character(len=*), intent(in) :: name
type(lasso_model_t), intent(in) :: mm
real(dp), allocatable :: ys(:, :)
call check(name//' coef_', mm%coef, ref('estimator/'//name//'_coef'), rtol, atol)
call check(name//' intercept_', mm%intercept, col(ref('estimator/'//name//'_intercept')), rtol, 1.0e-8_dp)
call check(name//' alpha_const_', mm%alpha_const, col(ref('estimator/'//name//'_alpha_const')), rtol, 1.0e-7_dp)
call check(name//' diagnostics', reshape([mm%estimation_result%alpha, mm%estimation_result%ss_total, &
   mm%estimation_result%ss_res, mm%estimation_result%r2], [size(mm%coef, 1), 4]), &
   ref('estimator/'//name//'_diag'), 1.0e-5_dp, 1.0e-6_dp)
call check(name//' loss masses', reshape([mm%loss_weight_mass, mm%loss_denominator], &
   [size(mm%coef, 1), 2]), ref('estimator/'//name//'_loss'), 1.0e-12_dp)
call check(name//' predict', predict(mm, x), ref('estimator/'//name//'_predict'), rtol, 5.0e-7_dp)
ys = ref('estimator/'//name//'_score')
call check(name//' score', score(mm, x, y), ys(1, 1), 1.0e-6_dp)
ys = ref('estimator/'//name//'_objective')
if (ys(1, 1) == ys(1, 1)) then
   call check(name//' objective', mm%estimation_result%objective, ys(1, 1), 1.0e-8_dp)
   call check_true(name//' objective <= CLARABEL', &
      mm%estimation_result%objective <= ys(1, 1) + 1.0e-12_dp*abs(ys(1, 1)))
end if
end subroutine compare

subroutine compare_clusters(name, mm)
! the discovered partition, its linkage and cutoff
character(len=*), intent(in) :: name
type(lasso_model_t), intent(in) :: mm
real(dp), allocatable :: e(:, :)
e = ref('estimator/'//name//'_clusters')
call check_true(name//' discovered clusters', all(mm%clusters == nint(e(1, :))))
call check(name//' linkage', mm%linkage, ref('estimator/'//name//'_linkage'), 1.0e-12_dp, 1.0e-14_dp)
e = ref('estimator/'//name//'_cutoff')
call check(name//' cutoff', mm%cutoff, e(1, 1), 1.0e-12_dp)
end subroutine compare_clusters

subroutine compare_priors(name, mm)
! the fit, plus the preparation diagnostics the Python case wrote
character(len=*), intent(in) :: name
type(lasso_model_t), intent(in) :: mm
call compare(name, mm)
call opt(name, 'detected_signs', mm%detected_signs, 0.0_dp)
call opt(name, 'sign_slopes', mm%sign_slopes, 1.0e-12_dp)
call opt(name, 'sign_t_stats', mm%sign_t_stats, 1.0e-11_dp)
call opt(name, 'sign_effective_n', mm%sign_effective_n, 1.0e-12_dp)
call opt(name, 'sign_valid_counts', mm%sign_valid_counts, 0.0_dp)
call opt(name, 'sign_penalty_weights', mm%sign_penalty_weights, 1.0e-12_dp)
call opt(name, 'sign_block_weights', mm%sign_block_weights, 1.0e-12_dp)
call opt(name, 'derived_signs', mm%derived_signs, 0.0_dp)
call opt(name, 'ols_betas', mm%ols_betas, 1.0e-11_dp)
call opt(name, 'ols_r2', mm%ols_r2, 1.0e-11_dp)
call opt(name, 'ols_beta_prior', mm%ols_beta_prior, 1.0e-11_dp)
call opt(name, 'effective_beta_prior', mm%effective_beta_prior, 1.0e-11_dp)
! floors from cluster-mean budgets inherit the first-pass loadings' interior-point inaccuracy
! (an absolute 1e-6, below the 1e-5 coefficient tolerance those loadings are compared at)
call opt(name, 'prior_lower_bounds', mm%prior_lower_bounds, 1.0e-8_dp, 1.0e-6_dp)
call opt(name, 'prior_upper_bounds', mm%prior_upper_bounds, 1.0e-8_dp, 1.0e-6_dp)
call opt(name, 'resolved_budgets', mm%resolved_budgets, 1.0e-6_dp, 1.0e-6_dp)
end subroutine compare_priors

subroutine opt(name, attr, actual, tol, abs_tol)
! compare when the Python case wrote the attribute (it exists exactly when it is not None)
character(len=*), intent(in) :: name, attr
real(dp), allocatable, intent(in) :: actual(:, :)
real(dp), intent(in) :: tol
real(dp), intent(in), optional :: abs_tol
real(dp) :: at
logical :: exists
at = 1.0e-14_dp; if (present(abs_tol)) at = abs_tol
inquire (file='data/estimator/'//name//'_'//attr//'.txt', exist=exists)
if (exists .neqv. allocated(actual)) then
   call check_true(name//' '//attr//' present in both', .false.)
else if (exists) then
   call check(name//' '//attr, actual, ref('estimator/'//name//'_'//attr), tol, at)
end if
end subroutine opt

function col(a) result(v)
real(dp), intent(in) :: a(:, :)
real(dp), allocatable :: v(:)
v = reshape(a, [size(a)])
end function col

function path_coef(p) result(c)
type(lasso_model_t), intent(in) :: p(:)
real(dp), allocatable :: c(:, :)
integer :: kk, nr
nr = size(p(1)%coef, 1)
allocate (c(size(p)*nr, size(p(1)%coef, 2)))
do kk = 1, size(p)
   c((kk - 1)*nr + 1:kk*nr, :) = p(kk)%coef
end do
end function path_coef

end program test_estimator
