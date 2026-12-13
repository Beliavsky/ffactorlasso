! A factor model end to end on a synthetic panel: discover response clusters, fit a hierarchical
! cluster group LASSO with automatic signs, print the summary, test the residual diagonality and
! assemble the factor covariance of the responses.
program example_factor_model
use fl_kinds, only: dp, nan, is_nan
use fl_estimator, only: lasso_model_t, fit, HIERARCHICAL_CLUSTER_GROUP_LASSO
use fl_linear_extras, only: summary
use fl_diagnostics, only: residual_diagnostics_t, diagnose_residuals, diagnostics_passes, effective_sparsity, sparsity_t
use fl_covariance, only: factor_covar_t, get_y_covar, get_model_vols
implicit none
integer, parameter :: t = 260, m = 3, n = 8
real(dp) :: x(t, m), y(t, n), loadings(n, m), noise(t, n), u1(t, n), u2(t, n), f1(t, m), f2(t, m)
real(dp), allocatable :: resid(:, :), cov(:, :), vols(:, :)
type(lasso_model_t) :: model
type(residual_diagnostics_t) :: d
type(sparsity_t) :: s
type(factor_covar_t) :: fc
integer :: j, i

! three factors; two blocks of responses load on factors 1 and 2, the last two on factor 3
call random_seed(put=[(17*i + 3, i=1, 64)])
call random_number(f1)
call random_number(f2)
x = 0.01_dp*sqrt(-2.0_dp*log(1.0_dp - f1))*cos(6.283185307179586_dp*f2)
call random_number(u1)
call random_number(u2)
noise = 0.004_dp*sqrt(-2.0_dp*log(1.0_dp - u1))*cos(6.283185307179586_dp*u2)
loadings = 0.0_dp
loadings(1:3, 1) = [1.0_dp, 0.9_dp, 1.1_dp]
loadings(4:6, 2) = [0.8_dp, 1.0_dp, 0.7_dp]
loadings(7:8, 3) = [1.2_dp, 0.9_dp]
y = matmul(x, transpose(loadings)) + noise
y(1:40, 8) = nan()                                ! a response that starts late

model = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=2.0e-6_dp, auto_sign_constraints=.true., &
   has_span=.true., span=120.0_dp)
call fit(model, x, y)
write (*, '(a)') summary(model)
write (*, '(/, a)') 'discovered clusters and loadings:'
do j = 1, n
   write (*, '(a, i0, a, i0, 3f9.4)') '  y', j, '  cluster ', model%clusters(j), model%coef(j, :)
end do

resid = y - matmul(x, transpose(model%coef))      ! NaN where y is missing
s = effective_sparsity(model%coef)
d = diagnose_residuals(resid, s%per_asset)
write (*, '(/, a, f9.3, a, f9.3, a, l1)') 'residual sphericity ', d%sphericity, '  vs threshold ', d%threshold, &
   '  passes: ', diagnostics_passes(d)

fc%x_covar = matmul(transpose(x), x)/t
fc%y_betas = model%coef
allocate (fc%residual_vars(0))
do j = 1, n
   fc%residual_vars = [fc%residual_vars, sum(resid(:, j)**2, mask=.not. is_nan(resid(:, j)))/count(.not. is_nan(resid(:, j)))]
end do
cov = get_y_covar(fc)
vols = get_model_vols(fc)
write (*, '(/, a)') 'annualised total / systematic / residual vols (%):'
do j = 1, n
   write (*, '(a, i0, 3f9.2)') '  y', j, 100.0_dp*sqrt(260.0_dp)*vols(j, :)
end do
write (*, '(/, a, f9.4)') 'implied correlation of y1 and y2: ', cov(1, 2)/sqrt(cov(1, 1)*cov(2, 2))
end program example_factor_model
