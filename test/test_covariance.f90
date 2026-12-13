! The covariance package (fl_covariance) against factorlasso (data/covariance,
! python/ref_covariance.py): common-period residual correlation, factor covariance snapshots with
! every residual type, alpha uncertainty and its calibrations.
program test_covariance
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_inference, only: quadratic_summary_t
use fl_covariance
implicit none
real(dp), allocatable :: resid(:, :), tmp(:, :), common(:, :), e(:, :), ra(:, :), cal(:), shapes(:, :, :), z(:, :), &
   row(:)
logical, allocatable :: expected(:, :)
integer, allocatable :: periods(:)
type(residual_correlation_t) :: rc, rcz
type(factor_covar_t) :: d, sub
type(alpha_uncertainty_t) :: au
type(calibrated_alpha_t) :: ca
type(quadratic_summary_t) :: q1, q2
real(dp) :: span
integer :: first, last, np_, i, j, k, n
integer, parameter :: kinds(7) = [RT_ORTHOGONAL, RT_ORTHOGONAL, RT_EMPIRICAL, RT_EMPIRICAL, RT_EXPOSURE_CLUSTER, &
   RT_RESIDUAL_CLUSTER, RT_EMPIRICAL]
real(dp), parameter :: wts(7) = [1.0_dp, 0.5_dp, 1.0_dp, 0.8_dp, 1.0_dp, 1.0_dp, 0.0_dp], &
   cws(7) = [1.0_dp, 1.0_dp, 1.0_dp, 0.5_dp, 1.0_dp, 0.7_dp, 1.0_dp]

! ------------------------------------------------------------------ residual correlation
resid = ref('covariance/residuals')
expected = ref('covariance/expected') > 0.5_dp
tmp = ref('covariance/periods'); periods = nint(tmp(1, :))
tmp = ref('covariance/n_periods'); np_ = nint(tmp(1, 1))
call aggregate_residuals(resid, periods, np_, [1.0_dp, 1.5_dp, 1.0_dp, 0.8_dp, 1.0_dp, 1.2_dp], common, first, last, &
   expected)
call check('common-period residuals', common, ref('covariance/rc_common'), 1.0e-14_dp, 1.0e-17_dp)
span = residual_covar_span(20.0_dp, 4.0_dp, 4.0_dp)
tmp = ref('covariance/rc_span')
call check('default residual covariance span', span, tmp(1, 1), 1.0e-13_dp)
rc = estimate_residual_correlation(common, span, first_period=first, last_period=last)
call check('residual correlation (pairwise ffill)', rc%correlation, ref('covariance/rc_corr'), 1.0e-12_dp, 1.0e-14_dp)
rcz = estimate_residual_correlation(common, 10.0_dp, 'zero_innovation')
call check('residual correlation (zero innovation)', rcz%correlation, ref('covariance/rcz_corr'), 1.0e-12_dp, 1.0e-14_dp)

! ------------------------------------------------------------------ factor covariance snapshot
d%x_covar = ref('covariance/x_covar')
d%y_betas = ref('covariance/betas')
e = ref('covariance/y_var')
d%residual_vars = e(:, 1)
d%ewma_vars = e(:, 2)
d%insample_alpha = e(:, 3)
d%r2 = e(:, 4)
d%residuals = resid(1:96, :)
d%clusters = [1, 1, 2, 2, 2, 3]
d%has_residual_correlation = .true.
d%residual_correlation = rc
n = size(d%y_betas, 1)
e = ref('covariance/y_covars')
do k = 1, 7
   row = reshape(transpose(get_y_covar(d, wts(k), kinds(k), cws(k))), [n*n])
   call check('y covariance case '//achar(48 + k), row, e(k, :), 1.0e-12_dp, 1.0e-17_dp)
end do
call check('empirical residual covariance of a subset', get_residual_covar(d, 1.0_dp, RT_EMPIRICAL, assets=[5, 2, 3]), &
   ref('covariance/resid_covar_subset'), 1.0e-12_dp, 1.0e-17_dp)
call check('model vols', get_model_vols(d), ref('covariance/model_vols'), 1.0e-13_dp)
tmp = ref('covariance/alpha60')
call check('EWMA alpha (span 60)', estimate_alpha(d, [60.0_dp]), tmp(1, :), 1.0e-12_dp, 1.0e-17_dp)
tmp = ref('covariance/alpha_freq')
call check('EWMA alpha (span per frequency)', estimate_alpha(d, [24.0_dp, 24.0_dp, 24.0_dp, 24.0_dp, 24.0_dp, 8.0_dp]), &
   tmp(1, :), 1.0e-12_dp, 1.0e-17_dp)
call check('snapshot table', get_snapshot(d, [36.0_dp]), ref('covariance/snapshot'), 1.0e-12_dp, 1.0e-17_dp)
sub = filter_on_tickers(d, [4, 1, 3, 6])
call check('filtered exposure-cluster residual covariance', get_residual_covar(sub, 1.0_dp, RT_EXPOSURE_CLUSTER), &
   ref('covariance/filtered_exposure'), 1.0e-12_dp, 1.0e-17_dp)
call check('filtered residual-cluster residual covariance', get_residual_covar(sub, 1.0_dp, RT_RESIDUAL_CLUSTER), &
   ref('covariance/filtered_residual'), 1.0e-12_dp, 1.0e-17_dp)

! ------------------------------------------------------------------ alpha uncertainty
ra = ref('covariance/au_residuals')
cal = [(real(i, dp), i=0, size(ra, 1) - 1)]
au = estimate_alpha_uncertainty(ra, [12.0_dp, 24.0_dp, 12.0_dp, 36.0_dp], cal, 4.0_dp, [1.0_dp, 12.0_dp, 1.0_dp, 2.0_dp], &
   0.9_dp)
tmp = ref('covariance/au_estimates')
call check('alpha estimates', au%estimates, tmp(1, :), 1.0e-12_dp, 1.0e-17_dp)
call check('alpha HAC covariance', au%covariance, ref('covariance/au_covariance'), 1.0e-11_dp, 1.0e-19_dp)
call check('alpha EWMA weights', au%weights, ref('covariance/au_weights'), 1.0e-12_dp, 1.0e-17_dp)
call check('alpha diagnostics', reshape([real(au%observations, dp), au%weight_mass, au%effective_n, &
   real(au%missing_inside, dp), au%standard_error, au%lower, au%upper], [4, 7]), ref('covariance/au_diag'), 1.0e-11_dp, &
   1.0e-17_dp)
ca = calibrate_alpha_uncertainty(au, ra, 'normal', 0.9_dp)
call check('alpha calibration normal', reshape([ca%critical_value, ca%lower, ca%upper], [4, 3]), &
   ref('covariance/au_cal_normal'), 1.0e-12_dp, 1.0e-17_dp)
allocate (shapes(size(ra, 1), size(ra, 1), 4))
do k = 1, 4
   do j = 1, size(ra, 1)
      do i = 1, size(ra, 1)
         shapes(i, j, k) = 0.3_dp**abs(i - j)
      end do
   end do
end do
ca = calibrate_alpha_uncertainty(au, ra, 'known_shape', 0.9_dp, covariance_shapes=shapes)
call check('alpha calibration known shape', reshape([ca%critical_value, ca%lower, ca%upper], [4, 3]), &
   ref('covariance/au_cal_known'), 1.0e-8_dp, 1.0e-12_dp)
ca = calibrate_alpha_uncertainty(au, ra, 'ar1', 0.9_dp, cells=21)
call check('alpha calibration AR(1)', reshape([ca%critical_value, ca%lower, ca%upper], [4, 3]), &
   ref('covariance/au_cal_ar1'), 1.0e-8_dp, 1.0e-12_dp)
tmp = ref('covariance/au_cal_ar1_status')
call check_true('AR(1) calibration skips the irregular calendar', &
   all((ca%status == 'unsupported_irregular_calendar') .eqv. (tmp(1, :) > 0.5_dp)))

z = ref('covariance/sample_normals')
call check('Gaussian samples (numpy draws replayed)', sample_gaussian_estimates([0.01_dp, -0.02_dp, 0.005_dp], &
   reshape([4.0_dp, 1.0_dp, 0.5_dp, 1.0_dp, 3.0_dp, 0.2_dp, 0.5_dp, 0.2_dp, 2.0_dp], [3, 3])*1.0e-4_dp, normals=z, &
   root_in=ref('covariance/sample_root')), &
   ref('covariance/sample'), 1.0e-12_dp)
q1 = gaussian_quadratic_summary([0.01_dp, -0.02_dp, 0.005_dp], reshape([4.0_dp, 1.0_dp, 0.5_dp, 1.0_dp, 3.0_dp, 0.2_dp, &
   0.5_dp, 0.2_dp, 2.0_dp], [3, 3])*1.0e-4_dp, reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
   1.0_dp], [3, 3]))
q2 = gaussian_quadratic_summary([0.01_dp, -0.02_dp, 0.005_dp], reshape([4.0_dp, 1.0_dp, 0.5_dp, 1.0_dp, 3.0_dp, 0.2_dp, &
   0.5_dp, 0.2_dp, 2.0_dp], [3, 3])*1.0e-4_dp, reshape([1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, 1.0_dp, 0.0_dp, 0.0_dp, 0.0_dp, &
   1.0_dp], [3, 3]), 0.8_dp, 'weighted_chi2')
e = ref('covariance/quad_summary')
call check('Gaussian quadratic summaries', reshape([q1%observed, q2%observed, q1%noise, q2%noise, q1%noise_adjusted, &
   q2%noise_adjusted, q1%lower, q2%lower, q1%upper, q2%upper], [2, 5]), e, 1.0e-8_dp)
call report('test_covariance')
end program test_covariance
