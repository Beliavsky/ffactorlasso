! Conditional sign gates, conditional Gaussian geometry and sign-gate risk (fl_sign_gates) against
! factorlasso (data/sign_gates, python/ref_sign_gates.py). Risk moments go through scipy's quad_vec
! (epsabs = epsrel = 1e-11), so they are compared at 1e-9.
program test_sign_gates
use fl_kinds, only: dp, pos_inf, verbose_warnings
use fl_testing, only: ref, check, check_true, report
use fl_sign_gates
implicit none
real(dp), allocatable :: x(:, :), y(:, :), wts(:), tmp(:, :), e(:, :), xr(:, :), yr(:, :), flat(:), omega(:, :), &
   a(:, :), gamma(:, :), beta(:, :)
integer, allocatable :: groups(:)
type(sign_gate_result_t) :: r
type(conditional_geometry_t) :: geo
type(gate_risk_t) :: risk
character(len=9), parameter :: actions(3) = [character(len=9) :: 'exclude', 'release', 'zero_only']
real(dp), parameter :: thresholds(3) = [2.0_dp, 1.5_dp, 3.0_dp]
integer :: k, n, i, j, c, t
verbose_warnings = .false.
x = ref('sign_gates/x')
y = ref('sign_gates/y')
tmp = ref('sign_gates/groups'); groups = nint(tmp(1, :))
tmp = ref('sign_gates/weights'); wts = tmp(1, :)
n = size(y, 2)
do k = 1, 3
   r = compute_pooled_sign_gate(x, y, groups, wts, thresholds(k), trim(actions(k)))
   call check('pooled sign gate '//trim(actions(k)), stack(r), ref('sign_gates/pooled'//achar(47 + k)), 1.0e-11_dp, &
      1.0e-13_dp)
   if (k == 1) then
      tmp = ref('sign_gates/pooled_misc')
      call check('pooled gate effective n, HC1, df, date weights', [r%effective_n, r%hc1_correction, &
         real(r%residual_df, dp), r%date_weights], tmp(1, :), 1.0e-13_dp)
   end if
end do
r = compute_pooled_sign_gate(x, y, groups)
call check('pooled sign gate unweighted', reshape([transpose(r%slopes), transpose(r%standard_errors)], [3, 2*n]), &
   transpose(ref('sign_gates/pooled_unweighted')), 1.0e-11_dp, 1.0e-13_dp)

xr = ref('sign_gates/ragged_x')
yr = ref('sign_gates/ragged_y')
r = compute_ragged_pooled_sign_gate(xr, yr, groups, wts, 2.0_dp, 'zero_only', 'release')
call check('ragged sign gate', stack(r), ref('sign_gates/ragged'), 1.0e-11_dp, 1.0e-13_dp)
e = ref('sign_gates/ragged_diag')
call check('ragged gate diagnostics', reshape([real(r%group_observations, dp), real(r%group_residual_df, dp), &
   real(r%group_response_observations, dp), real(r%group_complete_dates, dp), r%group_effective_n, &
   r%group_hc1_correction, merge(1.0_dp, 0.0_dp, r%group_status == 'ok')], [3, 7]), e, 1.0e-12_dp)

! ------------------------------------------------------------------ conditional geometry
a = ref('sign_gates/geo_a')
omega = ref('sign_gates/geo_omega')
t = size(x, 1)
allocate (gamma(t, t))
do j = 1, t
   do i = 1, t
      gamma(i, j) = 0.4_dp**abs(i - j)
   end do
end do
beta = reshape([0.6_dp, 0.5_dp, 0.0_dp, 0.1_dp, -0.5_dp, -0.4_dp, 0.0_dp, 0.05_dp, 0.8_dp, 0.7_dp, 0.0_dp, 0.1_dp, &
   -0.3_dp, -0.4_dp, 0.0_dp, 0.0_dp, 0.3_dp, 0.2_dp], [6, 3])
geo = compute_conditional_gaussian_geometry(x, beta, omega, a, weights=wts, date_covariance=gamma)
call check('conditional geometry coefficient map', geo%coefficient_map, ref('sign_gates/geo_map'), 1.0e-11_dp, 1.0e-15_dp)
call check('conditional geometry factor covariance', geo%factor_covariance, ref('sign_gates/geo_fcov'), 1.0e-11_dp, &
   1.0e-17_dp)
call check('conditional geometry sds and pooled means', reshape([transpose(geo%fit_sd), transpose(geo%gate_sd), &
   transpose(geo%pooled_means)], [3, 12]), transpose(ref('sign_gates/geo_sd')), 1.0e-11_dp, 1.0e-15_dp)
flat = [(((geo%fit_gate_correlation(i, j, c), c=1, 3), j=1, 3), i=1, 6)]
tmp = ref('sign_gates/geo_corr')
call check('conditional geometry correlations', flat, tmp(1, :), 1.0e-11_dp, 1.0e-14_dp)
geo = compute_conditional_gaussian_geometry(x, beta, omega, a, fit_intercept=.false.)
call check('conditional geometry without intercept', geo%factor_covariance, ref('sign_gates/geo2_fcov'), 1.0e-11_dp, &
   1.0e-17_dp)

! ------------------------------------------------------------------ sign-gate risk
e = ref('sign_gates/risk')
do k = 1, size(e, 1)
   risk = gaussian_sign_gate_risk(e(k, 1), e(k, 2), e(k, 3), e(k, 4), e(k, 5), e(k, 6), &
      merge('exclude', 'release', e(k, 7) > 0.5_dp))
   call check('sign-gate risk case '//achar(48 + k), [risk%estimate_mean, risk%estimate_second_moment, risk%bias, &
      risk%variance, risk%mse, risk%baseline_mse, risk%positive_mse, risk%negative_mse, risk%weak_mse, &
      risk%probability_positive, risk%probability_negative, risk%probability_weak, risk%probability_wrong_sign, &
      risk%probability_false_exclusion, risk%probability_false_admission, risk%probability_clipped], e(k, 8:), &
      1.0e-9_dp, 1.0e-12_dp)
end do
call report('test_sign_gates')
contains
function stack(res) result(s)
type(sign_gate_result_t), intent(in) :: res
real(dp), allocatable :: s(:, :)
s = reshape([transpose(res%slopes), transpose(res%standard_errors), transpose(res%t_stats), transpose(res%signs), &
   transpose(res%restrictions)], [size(res%slopes, 2), 5*size(res%slopes, 1)])
s = transpose(s)
end function stack
end program test_sign_gates
