! Residual diagnostics (fl_diagnostics) and penalty selection (fl_model_selection) against
! factorlasso (data/model_selection, python/ref_model_selection.py). Fold scores come from fits
! whose CLARABEL references are accurate to ~1e-7 in the loadings (see test_estimator), so R^2
! scores are compared at 1e-6 and sphericities at 1e-5 relative; the selections must agree exactly.
program test_model_selection
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_estimator, only: lasso_model_t, LASSO, GROUP_LASSO
use fl_diagnostics
use fl_model_selection
implicit none
real(dp), allocatable :: resid(:, :), tmp(:, :), e(:, :), betas(:, :), x(:, :), y(:, :), ret(:, :)
integer, allocatable :: group_data(:)
type(residual_diagnostics_t) :: d
type(missing_component_t), allocatable :: mf(:)
type(sparsity_t) :: s1, s2
type(lasso_cv_t) :: cv
type(diagonality_cv_t) :: dcv
integer :: i

! ------------------------------------------------------------------ residual diagnostics
resid = ref('model_selection/resid')
d = diagnose_residuals(resid, 2.5_dp, 0.1_dp, 40)
tmp = ref('model_selection/diag')
call check('residual diagnostics', [d%sphericity, d%threshold, d%top_eigenvalue, d%mp_edge, real(d%n_above_edge, dp), &
   d%mean_abs_offdiag, d%max_abs_offdiag, d%raw_offdiag_ss, d%nu, real(d%n_obs, dp), real(d%n_series, dp), &
   real(d%n_pairs, dp), merge(1.0_dp, 0.0_dp, diagnostics_passes(d))], tmp(1, :), 1.0e-12_dp)
call check('residual correlation (min_periods 40)', d%correlation, ref('model_selection/diag_corr'), 1.0e-13_dp)
tmp = ref('model_selection/raw_mass')
call check('raw off-diagonal mass', raw_offdiagonal_mass(resid, 40), tmp(1, 1), 1.0e-13_dp)
mf = missing_factor_components(resid, min_periods=40, loading_floor=0.2_dp)
call check('missing factor components', components(mf), ref('model_selection/missing'), 1.0e-12_dp, 1.0e-14_dp)
mf = missing_factor_components(resid, n_components=2, min_periods=40)
call check('missing factor components (two)', components(mf), ref('model_selection/missing2'), 1.0e-12_dp, 1.0e-14_dp)
betas = ref('model_selection/betas')
s1 = effective_sparsity(betas)
s2 = effective_sparsity(betas, tol=1.0e-3_dp, rtol=0.0_dp)
call check('effective sparsity', transpose(reshape([sparsity_row(s1), sparsity_row(s2)], [9, 2])), &
   ref('model_selection/sparsity'), 1.0e-15_dp)
tmp = ref('model_selection/suggest')
call check('suggested zero tolerance', suggest_tolerance(betas), tmp(1, :), 1.0e-14_dp)
ret = ref('model_selection/ret')
call check('partition variance share', partition_variance_share(ret, nint(ref('model_selection/labels'))), &
   ref('model_selection/partition_share'), 1.0e-13_dp, 1.0e-15_dp)

! ------------------------------------------------------------------ penalty selection
x = ref('estimator/x')
y = ref('estimator/y')
tmp = ref('estimator/group_data'); group_data = nint(tmp(1, :))
tmp = ref('model_selection/lambdas')
cv%lambdas = tmp(1, :)
cv%n_splits = 3
cv%base_model = lasso_model_t(model_type=LASSO)
call lasso_cv_fit(cv, x, y)
call check('LassoModelCV fold scores', cv%cv_scores, ref('model_selection/cv_scores'), 1.0e-5_dp, 1.0e-6_dp)
e = ref('model_selection/cv_best')
call check_true('LassoModelCV best lambda', cv%best_lambda == e(1, 1))
call check('LassoModelCV best score', cv%best_score, e(1, 2), 1.0e-6_dp)
call check('LassoModelCV refit coefficients', cv%best_model%coef, ref('model_selection/cv_coef'), 1.0e-6_dp, 1.0e-5_dp)

cv = lasso_cv_t(lambdas=tmp(1, :), n_splits=3, use_lambda_path=.true., base_model=lasso_model_t(model_type=GROUP_LASSO))
cv%base_model%group_data = group_data
call lasso_cv_fit(cv, x, y)
call check('group LassoModelCV fold scores (path)', cv%cv_scores, ref('model_selection/cvg_scores'), 1.0e-5_dp, 1.0e-6_dp)
e = ref('model_selection/cvg_best')
call check_true('group LassoModelCV best lambda', cv%best_lambda == e(1, 1))

dcv%lambdas = tmp(1, :)
dcv%n_splits = 2
dcv%min_periods = 20
dcv%base_model = lasso_model_t(model_type=LASSO)
call diagonality_cv_fit(dcv, x, y(:, 1:6))
call check('diagonality fold sphericities', dcv%fold_scores, ref('model_selection/dcv_scores'), 1.0e-5_dp)
call check('diagonality diagnostics table', dcv%diagnostics, ref('model_selection/dcv_diag'), 1.0e-5_dp)
e = ref('model_selection/dcv_best')
call check_true('diagonality best lambda and pass flag', dcv%best_lambda == e(1, 1) .and. &
   (dcv%passed .eqv. (e(1, 4) > 0.5_dp)))
call check('diagonality best score and threshold', [dcv%best_score, dcv%threshold], e(1, 2:3), 1.0e-5_dp)
call check_true('diagonality: no missing factors after a pass', size(dcv%missing_factors) == 0)
call report('test_model_selection')
contains
function components(rows) result(a)
type(missing_component_t), intent(in) :: rows(:)
real(dp) :: a(size(rows), 4)
do i = 1, size(rows)
   a(i, :) = [real(rows(i)%component, dp), rows(i)%eigenvalue, real(rows(i)%series - 1, dp), rows(i)%loading]
end do
end function components
function sparsity_row(s) result(r)
type(sparsity_t), intent(in) :: s
real(dp) :: r(9)
r = [real(s%n_nonzero, dp), real(s%n_total, dp), s%density, s%per_asset, real(s%max_per_asset, dp), &
   real(size(s%empty_factors), dp), real(size(s%empty_assets), dp), real(s%n_nonfinite, dp), s%tol_used]
end function sparsity_row
end program test_model_selection
