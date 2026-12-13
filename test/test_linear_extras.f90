! The model summary, pooled loading shrinkage and the factor test inversion (fl_linear_extras,
! fl_test_inversion) against factorlasso (data/linear_extras, python/ref_linear_extras.py).
! Test-inversion p-values count refits that exceed the observed statistic; the refits agree with
! CLARABEL to ~1e-7, so the p-values must agree exactly and the interval endpoints (bisection
! midpoints of the same accept / reject sequence) to rounding.
program test_linear_extras
use fl_kinds, only: dp, nan
use fl_testing, only: ref, check, check_true, report
use fl_special, only: beta_ppf
use fl_estimator, only: lasso_model_t, fit, LASSO, HIERARCHICAL_CLUSTER_GROUP_LASSO
use fl_linear_extras
use fl_test_inversion
implicit none
real(dp), allocatable :: x(:, :), y(:, :), tmp(:, :), e(:, :), wts(:), row(:), contrast(:, :), contrast2(:, :), &
   cs(:, :, :), known(:, :), normals(:, :)
character(len=128), allocatable :: lines(:)
character(len=:), allocatable :: text
type(lasso_model_t) :: m
type(pooled_shrinkage_t) :: ps
type(factor_test_inversion_t) :: ti
type(test_result_t) :: tr
type(inversion_summary_t), allocatable :: iv(:)
type(inversion_calibration_t) :: cb
real(dp), parameter :: lams(4) = [0.0_dp, 0.5_dp, huge(1.0_dp)*10.0_dp, 0.05_dp]
real(dp), parameter :: cands(4) = [0.3_dp, 0.5_dp, 0.9_dp, 1.6_dp]
integer :: k, i, p, q

! ------------------------------------------------------------------ summary
x = ref('estimator/x')
y = ref('estimator/y')
m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, reg_lambda=4.0e-6_dp, auto_sign_constraints=.true.)
call fit(m, x, y)
text = summary(m)
lines = ref_lines('linear_extras/summary')
call check_true('model summary text', text == join(lines))
if (text /= join(lines)) write (*, '(a)') text

! ------------------------------------------------------------------ pooled shrinkage
x = ref('linear_extras/ps_x')
y = ref('linear_extras/ps_y')
tmp = ref('linear_extras/ps_w'); wts = tmp(1, :)
e = ref('linear_extras/ps_out')
do k = 1, 4
   if (k == 2 .or. k == 3) then
      ps = fit_pooled_loading_shrinkage(x, y, [1, 1, 1, 2, 2], lams(k), wts)
   else
      ps = fit_pooled_loading_shrinkage(x, y, [1, 1, 1, 2, 2], lams(k))
   end if
   row = [reshape(transpose(ps%coefficients), [10]), reshape(transpose(ps%pooled_target), [10]), ps%intercept, &
      ps%target_intercept, ps%weighted_sse, ps%penalty, ps%objective, ps%target_violation, real(ps%design_rank, dp)]
   call check('pooled loading shrinkage case '//achar(48 + k), row, e(k, :), 1.0e-8_dp, 1.0e-10_dp)
end do

! ------------------------------------------------------------------ test inversion
x = ref('linear_extras/ti_x')
y = ref('linear_extras/ti_y')
m = lasso_model_t(model_type=LASSO, reg_lambda=1.0e-3_dp, warmup_period=10)
m%factors_beta_loading_signs = ref('linear_extras/ti_signs')
known = ref('linear_extras/ti_known')
normals = ref('linear_extras/ti_normals')
ti = factor_test_inversion(m, x, y, known, 19, 4, normals=normals)
call check('test inversion point estimate', ti%estimate, ref('linear_extras/ti_estimate'), 1.0e-6_dp, 1.0e-7_dp)
allocate (contrast(3, 2), contrast2(3, 2))
contrast = 0.0_dp
contrast(2, 1) = 1.0_dp
contrast2 = 0.0_dp
contrast2(1, 1) = 1.0_dp
contrast2(2, 2) = -1.0_dp
e = ref('linear_extras/ti_tests')
do k = 1, 5
   if (k <= 4) then
      tr = inversion_test(ti, contrast, cands(k))
   else
      tr = inversion_test(ti, contrast2, 2.0_dp, 0.1_dp)
   end if
   call check('conditional test '//achar(48 + k), [tr%estimate, tr%pvalue, tr%pvalue_upper, real(tr%draws_completed, dp)], &
      e(k, :), 1.0e-6_dp, 1.0e-7_dp)
end do
allocate (cs(3, 2, 2))
cs(:, :, 1) = contrast
cs(:, :, 2) = contrast2
iv = inversion_intervals(ti, cs, 0.9_dp, grid_size=5, refinements=2, max_expansions=3)
e = ref('linear_extras/ti_intervals')
call check('test-inversion intervals', transpose(reshape([(iv(k)%estimate, iv(k)%lower, iv(k)%upper, &
   iv(k)%lower_resolution, iv(k)%upper_resolution, real(iv(k)%acceptance_regions, dp), &
   k=1, 2)], [6, 2])), e(:, 1:6), 1.0e-6_dp, 1.0e-7_dp)
! grid points may coincide exactly with earlier candidates (the point estimate, the first edges) in
! one implementation and differ in the last bit in the other (the search width comes from an SVD;
! this varies even with the optimisation level), so the count of distinct candidates may differ by
! up to two while the bounds agree
call check_true('test-inversion candidate counts (within two)', all(abs([(iv(k)%candidates, k=1, 2)] - nint(e(:, 7))) <= 2))
ti = factor_test_inversion(m, x, y, draws=19, seed=4, normals=normals)
tmp = ref('linear_extras/ti_working')
call check('working covariance (rho, shrinkage, REML objective, scales)', [ti%rho, ti%correlation_shrinkage, &
   ti%reml_objective, ti%asset_scales], tmp(1, :), 1.0e-6_dp, 1.0e-9_dp)
call check('working residual correlation', ti%correlation, ref('linear_extras/ti_corr'), 1.0e-10_dp)
tr = inversion_test(ti, contrast, 0.2_dp)
tmp = ref('linear_extras/ti_working_test')
call check('test under the working covariance', [tr%estimate, tr%pvalue, real(tr%draws_completed, dp), real(ti%df, dp), &
   ti%rss], tmp(1, :), 1.0e-6_dp, 1.0e-7_dp)

! ------------------------------------------------------------------ calibration
e = ref('linear_extras/cal_in')
p = size(e, 1)
cb = calibrate_inversion_tests(nint(e(:, 1)), nint(e(:, 2)), [(19, i=1, p)], e(:, 3), nint(e(:, 1)), nint(e(:, 4)), &
   [(19, i=1, p)], e(:, 5), 0.8_dp, 50)
tmp = ref('linear_extras/cal_out')
call check('inversion calibration', [cb%rejection_probability, merge(1.0_dp, 0.0_dp, cb%passed), real(cb%covered, dp), &
   real(cb%experiments, dp), cb%coverage, cb%lower_bound], tmp(1, :), 1.0e-13_dp)
tmp = ref('linear_extras/beta_ppf')
call check('beta quantiles', [beta_ppf(0.025_dp, 40.0_dp, 3.0_dp), beta_ppf(0.5_dp, 2.5_dp, 7.0_dp), &
   beta_ppf(1.0e-4_dp, 100.0_dp, 1.0_dp)], tmp(1, :), 1.0e-13_dp)
q = 0
call report('test_linear_extras')
contains
function join(ls) result(s)
character(len=*), intent(in) :: ls(:)
character(len=:), allocatable :: s
integer :: j
s = trim(ls(1))
do j = 2, size(ls)
   s = s//new_line('a')//trim(ls(j))
end do
end function join
function ref_lines(name) result(ls)
character(len=*), intent(in) :: name
character(len=128), allocatable :: ls(:)
integer :: iu, n, j
open (newunit=iu, file='data/'//name//'_str.txt', status='old', action='read')
read (iu, *) n
allocate (ls(n))
do j = 1, n
   read (iu, '(a)') ls(j)
end do
close (iu)
end function ref_lines
end program test_linear_extras
