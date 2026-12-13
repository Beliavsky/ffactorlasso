! The inference package (fl_inference) against factorlasso (data/inference, python/ref_inference.py).
! Tolerances: closed forms to ~1e-12; values that go through scipy's adaptive quadratures and root
! finders (pivot critical values, weighted chi-square quantiles, Chernoff endpoints) to 1e-7 relative,
! the accuracy those scipy calls are asked for (brentq xtol 1e-9 / 2e-9, quad epsabs 2e-10 / 2e-9).
program test_inference
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_inference
implicit none
real(dp), allocatable :: design(:, :), weights(:), y(:, :), e(:, :), est(:), se(:), tmp(:, :), mean(:), cov(:, :), &
   errors(:, :), rep_se(:, :), row(:), metric(:, :), q(:, :), calendar(:), shape_m(:, :), tru(:, :), expd(:, :), &
   xj(:, :), yflat(:, :), yj(:, :, :), wj(:, :), scale(:, :), cs(:, :), infl(:, :), jac(:, :), tinf(:, :), hcov(:, :), &
   agg(:, :), mexp(:, :), vt(:, :), batch(:, :, :), corrected(:, :, :), transform(:, :), means(:, :), small(:, :), &
   da(:, :), ya(:, :), flat(:)
logical, allocatable :: observed(:, :)
type(linear_hac_geometry_t) :: g
type(linear_interval_t) :: li
type(linear_interval_t), allocatable :: dints(:)
type(quadratic_summary_t) :: qs
type(joint_region_t) :: jrg
type(scalar_summary_t) :: ss
type(ar1_interval_t) :: ar
real(dp) :: rme, cond, crit(3)
integer, allocatable :: periods(:)
character(len=24), parameter :: methods(3) = [character(len=24) :: 'weighted_chi2', 'spectral', 'bootstrap_error_norm']
real(dp), parameter :: probs(5) = [0.01_dp, 0.05_dp, 0.5_dp, 0.95_dp, 0.999_dp]
integer :: i, k, b, n, p, tj, nj

! ------------------------------------------------------------------ WLS HAC geometry
design = ref('inference/design')
tmp = ref('inference/weights'); weights = tmp(1, :)
y = ref('inference/responses')
g = compute_wls_hac_geometry(design, weights, 3, coefficient=2)
tmp = ref('inference/geo1_linear')
call check('wls geometry linear', g%linear, tmp(1, :), 1.0e-11_dp, 1.0e-14_dp)
call check('wls geometry quadratic', g%quadratic, ref('inference/geo1_quadratic'), 1.0e-10_dp, 1.0e-15_dp)
call check('wls geometry residual map', g%residual_map, ref('inference/geo1_residual'), 1.0e-10_dp, 1.0e-14_dp)
call geometry_statistics(g, y, est, se)
call check('wls geometry statistics', reshape([est, se], [size(est), 2]), transpose(ref('inference/geo1_stats')), &
   1.0e-11_dp)
g = compute_wls_hac_geometry(design, weights, 2, contrast=[0.0_dp, 1.0_dp, -1.0_dp])
tmp = ref('inference/geo2_linear')
call check('wls contrast geometry linear', g%linear, tmp(1, :), 1.0e-11_dp, 1.0e-14_dp)
call check('wls contrast geometry quadratic', g%quadratic, ref('inference/geo2_quadratic'), 1.0e-10_dp, 1.0e-15_dp)
call geometry_statistics(g, y, est, se)
call check('wls contrast statistics', reshape([est, se], [size(est), 2]), transpose(ref('inference/geo2_stats')), &
   1.0e-11_dp)

! ------------------------------------------------------------------ Gaussian pivot
small = ref('inference/small_design')
g = compute_wls_hac_geometry(small, hac_lags=2, coefficient=2)
crit = [gaussian_critical_value(g, ar_covariance(size(small, 1), 0.0_dp), 0.05_dp), &
   gaussian_critical_value(g, ar_covariance(size(small, 1), 0.4_dp), 0.05_dp), &
   gaussian_critical_value(g, ar_covariance(size(small, 1), -0.3_dp), 0.10_dp)]
tmp = ref('inference/critical')
call check('Gaussian pivot critical values', crit, tmp(1, :), 1.0e-8_dp)

! ------------------------------------------------------------------ linear intervals
tmp = ref('inference/lin_mean'); mean = tmp(1, :)
cov = ref('inference/lin_cov')
errors = ref('inference/lin_errors')
rep_se = ref('inference/lin_rep_se')
e = ref('inference/lin_out')
do k = 1, 4
   select case (k)
   case (1)
      li = linear_confidence_intervals(mean, cov)
   case (2)
      li = linear_confidence_intervals(mean, cov, confidence=0.9_dp, simultaneous=.true.)
   case (3)
      li = linear_confidence_intervals(mean, cov, method='bootstrap_t', errors=errors, &
         replicate_standard_errors=rep_se)
   case (4)
      li = linear_confidence_intervals(mean, cov, method='bootstrap_t', errors=errors, &
         replicate_standard_errors=rep_se, simultaneous=.true.)
   end select
   row = [li%standard_error, li%lower, li%upper, li%critical_value]
   call check('linear intervals case '//achar(48 + k), row, e(k, :), 1.0e-13_dp)
end do

! ------------------------------------------------------------------ quadratic forms
tmp = ref('inference/quad_quantiles')
call check('weighted chi-square quantiles', [(gaussian_quadratic_quantile([3.0_dp, 1.0_dp, 0.5_dp, 0.2_dp], &
   probs(i)), i=1, 5), gaussian_quadratic_quantile([2.0_dp, 2.0_dp, 0.0_dp], 0.9_dp), &
   gaussian_quadratic_quantile([1.0_dp, 1.0e-3_dp], 0.95_dp)], tmp(1, :), 1.0e-7_dp)
metric = ref('inference/quad_metric')
e = ref('inference/quad_summary')
do k = 1, 3
   qs = quadratic_confidence_summary(mean, cov, metric, method=trim(methods(k)), errors=errors)
   call check('quadratic summary '//trim(methods(k)), [qs%observed, qs%noise, qs%noise_adjusted, qs%lower, qs%upper, &
      qs%error_norm_radius, real(qs%uncertainty_rank, dp)], e(k, :), 1.0e-7_dp)
end do

! ------------------------------------------------------------------ weighted means
q = ref('inference/mean_q')
observed = ref('inference/mean_observed') > 0.5_dp
tmp = ref('inference/mean_calendar'); calendar = tmp(1, :)
g = compute_weighted_mean_hac_geometry(q(:, 1), calendar, 5.0_dp, 2.0_dp)
tmp = ref('inference/mean_linear')
call check('weighted mean geometry linear', g%linear, tmp(1, :), 1.0e-14_dp)
call check('weighted mean geometry quadratic', g%quadratic, ref('inference/mean_quadratic'), 1.0e-11_dp, 1.0e-15_dp)
allocate (shape_m(size(calendar), size(calendar)))
do i = 1, size(calendar)
   shape_m(i, :) = exp(-abs(calendar(i) - calendar)/3.0_dp)
end do
call weighted_mean_hac_expectation(q, observed, calendar, shape_m, tru, expd, 5.0_dp, [1.0_dp, 2.0_dp, 0.5_dp])
call check('weighted mean true covariance', tru, ref('inference/mean_true'), 1.0e-12_dp)
call check('weighted mean expected HAC covariance', expd, ref('inference/mean_expected'), 1.0e-11_dp)

! ------------------------------------------------------------------ joint WLS region
xj = ref('inference/joint_x')
yflat = ref('inference/joint_y')
wj = ref('inference/joint_w')
scale = ref('inference/joint_scale')
tj = size(xj, 1)
nj = size(wj, 2)
allocate (yj(2, tj, nj))
do b = 1, 2
   do i = 1, tj
      yj(b, i, :) = yflat(b, (i - 1)*nj + 1:i*nj)
   end do
end do
cs = ar_covariance(tj, 0.3_dp)
jrg = joint_wls_gaussian_region(xj, yj, wj, cs, 0.9_dp, scale)
p = 3
tmp = ref('inference/joint_coef')
flat = [(((jrg%coefficient_estimate(b, n, i), i=1, p), n=1, nj), b=1, 2), &
   (((jrg%coefficient_lower(b, n, i), i=1, p), n=1, nj), b=1, 2), (((jrg%coefficient_upper(b, n, i), i=1, p), n=1, nj), b=1, 2)]
call check('joint region coefficients and bounds', flat, tmp(1, :), 1.0e-7_dp, 1.0e-12_dp)
tmp = ref('inference/joint_var')
flat = [((jrg%variance_estimate(b, n), n=1, nj), b=1, 2), ((jrg%variance_lower(b, n), n=1, nj), b=1, 2), &
   ((jrg%variance_upper(b, n), n=1, nj), b=1, 2), jrg%effective_n, jrg%coefficient_critical]
call check('joint region variances and bounds', flat, tmp(1, :), 1.0e-7_dp)

! ------------------------------------------------------------------ joint HAC
infl = ref('inference/hac_influence')
jac = ref('inference/hac_jacobian')
call check('HAC covariance', compute_hac_covariance(infl, 4), ref('inference/hac_cov'), 1.0e-13_dp)
call delta_method_hac_intervals([0.4_dp, -1.0_dp], infl, jac, tinf, hcov, dints, 4, [0.9_dp, 0.99_dp])
tmp = ref('inference/hac_delta')
call check('delta-method HAC intervals', [reshape(transpose(hcov), [4]), dints(1)%lower, dints(2)%upper], tmp(1, :), &
   1.0e-13_dp)
tmp = ref('inference/hac_periods')
periods = nint(tmp(1, :))
agg = aggregate_influence_calendar(infl, periods, last_period=2021*4 + 3)
call check('calendar aggregation of influence', agg, ref('inference/hac_aggregate'), 1.0e-14_dp, 1.0e-15_dp)

! ------------------------------------------------------------------ covariance moments
mexp = ref('inference/cm_m')
vt = ref('inference/cm_v')
allocate (batch(3, 3, 2))
batch(:, :, 1) = cov
batch(:, :, 2) = mexp
call calibrate_covariance_moments(batch, mexp, vt, corrected, transform, rme, cond)
tmp = ref('inference/cm_out')
flat = [reshape(transpose(corrected(:, :, 1)), [9]), reshape(transpose(corrected(:, :, 2)), [9]), &
   reshape(transpose(transform), [9]), rme, cond]
call check('covariance moment calibration', flat, tmp(1, :), 1.0e-10_dp, 1.0e-14_dp)

! ------------------------------------------------------------------ scalar capacities
means = ref('inference/scalar_means')
ss = quadratic_scalar_confidence_summary(means, cov, metric, 0.9_dp)
call check('quadratic scalar capacity', transpose(reshape([ss%observed, ss%lower, ss%upper], [size(means, 1), 3])), &
   ref('inference/scalar_quadratic'), 1.0e-7_dp, 1.0e-12_dp)
tmp = ref('inference/scalar_misc')
call check('scalar capacity spectrum summaries', [ss%noise, ss%error_covariance_squared_trace, &
   ss%largest_error_eigenvalue, real(ss%uncertainty_rank, dp)], tmp(1, 1:4), 1.0e-12_dp)
ss = positive_part_confidence_summary(means, cov, [1.0_dp, 0.5_dp, 2.0_dp], 0.9_dp)
call check('positive-part scalar capacity', transpose(reshape([ss%observed, ss%lower, ss%upper], [size(means, 1), 3])), &
   ref('inference/scalar_positive'), 1.0e-7_dp, 1.0e-12_dp)
call check('positive-part error trace', ss%error_covariance_trace, tmp(1, 5), 1.0e-12_dp)

! ------------------------------------------------------------------ AR(1)
da = ref('inference/ar_design')
ya = ref('inference/ar_y')
g = compute_wls_hac_geometry(da, hac_lags=2, coefficient=2)
call check('angular log density', angular_log_density(da, ya, [-0.6_dp, 0.0_dp, 0.3_dp, 0.65_dp]), &
   ref('inference/ar_density'), 1.0e-11_dp, 1.0e-13_dp)
e = ref('inference/ar_out')
do k = 1, 2
   ar = compute_ar1_interval(g, ya, phi_max=0.7_dp, cells=41, alpha=0.05_dp, adaptive=k == 2, delta=0.01_dp)
   row = [ar%estimate, ar%standard_error, ar%lower, ar%upper, ar%critical_value, ar%calibration_alpha]
   call check('AR(1) interval '//merge('adaptive', 'uniform ', k == 2), row, e(k, :), 1.0e-8_dp)
end do
tmp = ref('inference/ar_cells')
call check('AR(1) cell critical values', ar%cell_critical_values, tmp(1, :), 1.0e-8_dp)
call check_true('AR(1) retained cells', all(ar%retained_cells .eqv. (ref('inference/ar_retained') > 0.5_dp)))
call report('test_inference')
end program test_inference
