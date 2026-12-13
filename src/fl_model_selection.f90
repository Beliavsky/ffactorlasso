! Fortran translation of factorlasso by Artur Sepp, MIT License.
! model_selection/_cv.py and _diagonality.py: expanding-window cross-validation of the penalty,
! by the mean out-of-sample R^2 (lasso_cv) or by the residual sphericity of the held-out
! residuals (diagonality_cv: the largest penalty whose mean fold sphericity passes the chi-square
! and Marchenko-Pastur checks, else the smallest mean sphericity; the dominant residual components
! of a failing refit are reported as candidate missing factors).
! Python skips a fold whose solve raises; a Fortran fit stops on error instead.
module fl_model_selection
use fl_kinds, only: dp, nan, is_nan, is_finite, fl_error
use fl_estimator, only: lasso_model_t, fit, fit_reg_lambda_path, predict, score, GROUP_LASSO, &
   HIERARCHICAL_CLUSTER_GROUP_LASSO, FACTOR_CLUSTER_GROUP_LASSO
use fl_diagnostics, only: residual_diagnostics_t, diagnose_residuals, diagnostics_passes, effective_sparsity, &
   sparsity_t, missing_component_t, missing_factor_components
implicit none
private
public :: expanding_window_splits, default_lambda_grid, lasso_cv_t, lasso_cv_fit, diagonality_cv_t, diagonality_cv_fit, &
   diagonality_score

type :: lasso_cv_t
   ! LassoModelCV: settings, then cv_scores (lambdas x folds), best_lambda, best_score, best_model
   real(dp), allocatable :: lambdas(:)
   integer :: n_splits = 5
   type(lasso_model_t) :: base_model
   logical :: refit = .true., use_lambda_path = .false.
   real(dp) :: best_lambda = 0.0_dp, best_score = 0.0_dp
   real(dp), allocatable :: cv_scores(:, :)
   type(lasso_model_t) :: best_model
end type lasso_cv_t

type :: diagonality_cv_t
   ! LassoModelDiagonalityCV: settings, then fold_scores (lambdas x folds), diagnostics (lambdas x
   ! 10: fold_sphericity_mean, threshold, top_eigenvalue, mp_edge, n_above_edge, mean_abs_offdiag,
   ! raw_offdiag_ss, n_nonzero, n_empty_factors, passes), threshold, passed, best_lambda,
   ! best_score, best_model and the missing-factor components
   real(dp), allocatable :: lambdas(:)
   integer :: n_splits = 5, min_periods = 30
   type(lasso_model_t) :: base_model
   logical :: refit = .true., use_lambda_path = .true.
   real(dp) :: significance = 0.05_dp, zero_rtol = 1.0e-4_dp
   real(dp) :: best_lambda = 0.0_dp, best_score = 0.0_dp, threshold = 0.0_dp
   logical :: passed = .false.
   real(dp), allocatable :: fold_scores(:, :), diagnostics(:, :)
   type(lasso_model_t) :: best_model
   type(missing_component_t), allocatable :: missing_factors(:)
end type diagonality_cv_t

contains

subroutine expanding_window_splits(n_samples, n_splits, train_end, test_end)
! expanding_window_splits: fold i trains on rows 1..train_end(i) and tests on
! train_end(i)+1..test_end(i), with test blocks of n_samples / (n_splits + 1) rows
integer, intent(in) :: n_samples, n_splits
integer, allocatable, intent(out) :: train_end(:), test_end(:)
integer :: test_size, i
if (n_splits < 1) call fl_error('n_splits must be >= 1')
test_size = n_samples/(n_splits + 1)
if (test_size < 1) call fl_error('n_samples is too small for n_splits')
allocate (train_end(n_splits), test_end(n_splits))
do i = 1, n_splits
   train_end(i) = test_size*i
   test_end(i) = train_end(i) + test_size
end do
end subroutine expanding_window_splits

function default_lambda_grid() result(g)
! DEFAULT_LAMBDA_GRID: 20 values logarithmically spaced from 1e-6 to 1e-1
real(dp) :: g(20)
integer :: i
g = [(10.0_dp**(-6.0_dp + 5.0_dp*(i - 1)/19.0_dp), i=1, 20)]
end function default_lambda_grid

logical function path_mode(m)
type(lasso_model_t), intent(in) :: m
! _mode_spec(...).lambda_path: the group-penalty modes solved along a warm-started path
path_mode = any(m%model_type == [GROUP_LASSO, HIERARCHICAL_CLUSTER_GROUP_LASSO, FACTOR_CLUSTER_GROUP_LASSO])
end function path_mode

subroutine fold_models(base, x, y, lambdas, use_path, models)
type(lasso_model_t), intent(in) :: base
real(dp), intent(in) :: x(:, :), y(:, :), lambdas(:)
logical, intent(in) :: use_path
type(lasso_model_t), allocatable, intent(out) :: models(:)
integer :: i
if (use_path) then
   models = fit_reg_lambda_path(with_lambda(base, lambdas(1)), x, y, lambdas)
else
   allocate (models(size(lambdas)))
   do i = 1, size(lambdas)
      models(i) = with_lambda(base, lambdas(i))
      call fit(models(i), x, y)
   end do
end if
end subroutine fold_models

function with_lambda(base, lam) result(m)
! _make_model: the base settings with reg_lambda (a fresh, unfitted model)
type(lasso_model_t), intent(in) :: base
real(dp), intent(in) :: lam
type(lasso_model_t) :: m
m = base
m%reg_lambda = lam
m%fitted = .false.
end function with_lambda

real(dp) function mean_skipna(v) result(mv)
real(dp), intent(in) :: v(:)
integer :: n
n = count(.not. is_nan(v))
mv = nan()
if (n > 0) mv = sum(v, mask=.not. is_nan(v))/n
end function mean_skipna

subroutine lasso_cv_fit(cv, x, y)
! LassoModelCV.fit: the mean fold R^2 per penalty; the best penalty is the first maximiser
type(lasso_cv_t), intent(inout) :: cv
real(dp), intent(in) :: x(:, :), y(:, :)
type(lasso_model_t), allocatable :: models(:)
integer, allocatable :: tr(:), te(:)
real(dp), allocatable :: means(:)
integer :: i, j, best
if (size(x, 1) /= size(y, 1)) call fl_error('x and y must share the same index')
if (.not. allocated(cv%lambdas)) cv%lambdas = default_lambda_grid()
if (size(cv%lambdas) == 0) call fl_error('lambdas must be non-empty')
call expanding_window_splits(size(x, 1), cv%n_splits, tr, te)
allocate (cv%cv_scores(size(cv%lambdas), cv%n_splits))
cv%cv_scores = nan()
do j = 1, cv%n_splits
   call fold_models(cv%base_model, x(1:tr(j), :), y(1:tr(j), :), cv%lambdas, &
      cv%use_lambda_path .and. path_mode(cv%base_model), models)
   do i = 1, size(cv%lambdas)
      cv%cv_scores(i, j) = score(models(i), x(tr(j) + 1:te(j), :), y(tr(j) + 1:te(j), :))
   end do
end do
allocate (means(size(cv%lambdas)))
do i = 1, size(cv%lambdas)
   means(i) = mean_skipna(cv%cv_scores(i, :))
end do
if (all(is_nan(means))) call fl_error('All CV folds failed; cannot select a best lambda.')
best = 0
do i = 1, size(means)
   if (is_nan(means(i))) cycle
   if (best == 0) then
      best = i
   else if (means(i) > means(best)) then
      best = i
   end if
end do
cv%best_lambda = cv%lambdas(best)
cv%best_score = means(best)
if (cv%refit) then
   cv%best_model = with_lambda(cv%base_model, cv%best_lambda)
   call fit(cv%best_model, x, y)
end if
end subroutine lasso_cv_fit

function diagonality_score(cv, model, x_test, y_test) result(d)
! _score_fold: the residual diagnostics of y_test - predict, with the effective loadings per asset
! as the fitted degrees of freedom
type(diagonality_cv_t), intent(in) :: cv
type(lasso_model_t), intent(in) :: model
real(dp), intent(in) :: x_test(:, :), y_test(:, :)
type(residual_diagnostics_t) :: d
type(sparsity_t) :: s
s = effective_sparsity(model%coef, rtol=cv%zero_rtol)
d = diagnose_residuals(y_test - predict(model, x_test), s%per_asset, cv%significance, cv%min_periods)
end function diagonality_score

subroutine diagonality_cv_fit(cv, x, y)
! LassoModelDiagonalityCV.fit
type(diagonality_cv_t), intent(inout) :: cv
real(dp), intent(in) :: x(:, :), y(:, :)
type(lasso_model_t), allocatable :: models(:)
type(residual_diagnostics_t) :: d
type(sparsity_t) :: s
integer, allocatable :: tr(:), te(:)
real(dp), allocatable :: means(:), acc(:, :)
integer, allocatable :: nrec(:)
type(lasso_model_t) :: refit_model
integer :: i, j, nl, best
if (size(x, 1) /= size(y, 1)) call fl_error('x and y must share the same index')
if (.not. allocated(cv%lambdas)) cv%lambdas = default_lambda_grid()
nl = size(cv%lambdas)
if (nl == 0) call fl_error('lambdas must be non-empty')
call expanding_window_splits(size(x, 1), cv%n_splits, tr, te)
allocate (cv%fold_scores(nl, cv%n_splits), acc(nl, 8), nrec(nl))
cv%fold_scores = nan()
acc = 0.0_dp
nrec = 0
do j = 1, cv%n_splits
   call fold_models(cv%base_model, x(1:tr(j), :), y(1:tr(j), :), cv%lambdas, &
      cv%use_lambda_path .and. path_mode(cv%base_model), models)
   do i = 1, nl
      d = diagonality_score(cv, models(i), x(tr(j) + 1:te(j), :), y(tr(j) + 1:te(j), :))
      cv%fold_scores(i, j) = d%sphericity
      s = effective_sparsity(models(i)%coef, rtol=cv%zero_rtol)
      acc(i, :) = acc(i, :) + [d%threshold, d%top_eigenvalue, d%mp_edge, real(d%n_above_edge, dp), d%mean_abs_offdiag, &
         d%raw_offdiag_ss, real(s%n_nonzero, dp), real(size(s%empty_factors), dp)]
      nrec(i) = nrec(i) + 1
   end do
end do
allocate (means(nl), cv%diagnostics(nl, 10))
cv%diagnostics = nan()
do i = 1, nl
   means(i) = mean_skipna(cv%fold_scores(i, :))
   cv%diagnostics(i, 1) = means(i)
   cv%diagnostics(i, 10) = 0.0_dp
   if (nrec(i) == 0) cycle
   cv%diagnostics(i, 2:9) = acc(i, :)/nrec(i)
   if (means(i) <= cv%diagnostics(i, 2) .and. cv%diagnostics(i, 3) <= cv%diagnostics(i, 4)) cv%diagnostics(i, 10) = 1.0_dp
end do
if (all(is_nan(means))) call fl_error('All folds failed; cannot select a penalty.')
cv%threshold = nan()
do i = 1, nl
   if (.not. is_nan(cv%diagnostics(i, 2))) then
      cv%threshold = cv%diagnostics(i, 2)
      exit
   end if
end do
cv%passed = any(cv%diagnostics(:, 10) > 0.5_dp)
if (cv%passed) then
   cv%best_lambda = maxval(cv%lambdas, mask=cv%diagnostics(:, 10) > 0.5_dp)
   best = findloc(cv%lambdas, cv%best_lambda, dim=1)
else
   best = 0
   do i = 1, nl
      if (is_nan(means(i))) cycle
      if (best == 0) then
         best = i
      else if (means(i) < means(best)) then
         best = i
      end if
   end do
   cv%best_lambda = cv%lambdas(best)
end if
cv%best_score = means(best)
refit_model = with_lambda(cv%base_model, cv%best_lambda)
if (cv%refit .or. .not. cv%passed) call fit(refit_model, x, y)
if (cv%refit) cv%best_model = refit_model
if (cv%passed) then
   allocate (cv%missing_factors(0))
else
   s = effective_sparsity(refit_model%coef, rtol=cv%zero_rtol)
   cv%missing_factors = missing_factor_components(y - predict(refit_model, x), n_fitted_per_asset=s%per_asset, &
      min_periods=cv%min_periods)
end if
end subroutine diagonality_cv_fit

end module fl_model_selection
