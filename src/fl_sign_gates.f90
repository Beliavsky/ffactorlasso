! Fortran translation of factorlasso by Artur Sepp, MIT License.
! Conditional (multi-factor) sign gates and their Gaussian risk:
!   utils/_pooled_inputs.py      pooled panel validation, group membership by first appearance and
!                                date-weight normalisation (max then mean)
!   inference/_pooled_signs.py   compute_pooled_sign_gate: per group, the WLS (HC1, intercept) of the
!                                mean member response on all factors; t-statistics gated at threshold
!   inference/_ragged_signs.py   compute_ragged_pooled_sign_gate: the observed-cell version on a
!                                ragged panel (date weights times member counts)
!   inference/_conditional_signs.py  the Gaussian geometry of fitted and gated coefficients and the
!                                exact moments / error probabilities of a sign gate
! Group labels are integers; actions are 'exclude', 'release', 'zero_only'.
module fl_sign_gates
use fl_kinds, only: dp, pi, nan, pos_inf, neg_inf, is_nan, is_finite, fl_error, fl_warn
use fl_linalg, only: svd_jacobi, sym_eig
use fl_special, only: ndtr, quad, quad_halfline
use fl_wls, only: wls_hac_t, compute_wls_hac_statistics
implicit none
private
public :: pooled_inputs_t, validate_pooled_inputs, sign_gate_result_t, compute_pooled_sign_gate, &
   compute_ragged_pooled_sign_gate, conditional_geometry_t, compute_conditional_gaussian_geometry, &
   gate_risk_t, gaussian_sign_gate_risk

type :: pooled_inputs_t
   real(dp), allocatable :: date_weights(:)
   integer, allocatable :: group_of(:)      ! group index (1..G, first appearance) of each response
   integer, allocatable :: group_labels(:)  ! label of each group
   integer :: n_groups = 0
end type pooled_inputs_t

type :: sign_gate_result_t
   ! PooledSignGateResult / RaggedPooledSignGateResult, N x M frames; group diagnostics for the ragged
   ! gate (status, observations, residual_df, response_observations, complete_dates, effective_n,
   ! hc1_correction, calendar_gaps per group)
   real(dp), allocatable :: slopes(:, :), standard_errors(:, :), t_stats(:, :), signs(:, :), restrictions(:, :), &
      date_weights(:)
   integer, allocatable :: group_labels(:), group_of(:)
   logical, allocatable :: observation_mask(:, :)
   character(len=32), allocatable :: group_status(:)
   integer, allocatable :: group_observations(:), group_residual_df(:), group_response_observations(:), &
      group_complete_dates(:), group_calendar_gaps(:)
   real(dp), allocatable :: group_effective_n(:), group_hc1_correction(:)
   real(dp) :: threshold = 0.0_dp, effective_n = 0.0_dp, hc1_correction = 0.0_dp
   integer :: observations = 0, residual_df = 0
   character(len=16) :: action = '', on_unidentified = ''
end type sign_gate_result_t

type :: conditional_geometry_t
   ! ConditionalGaussianGeometry: coefficient_map (K x T), factor_covariance (K x K), pooled_means
   ! (G x K), fit_sd (N x K), gate_sd (G x K), fit_gate_covariance / correlation (N x G x K)
   real(dp), allocatable :: coefficient_map(:, :), factor_covariance(:, :), coefficients(:, :), pooling_weights(:, :), &
      residual_covariance(:, :), date_covariance(:, :), pooled_means(:, :), fit_sd(:, :), gate_sd(:, :), &
      fit_gate_covariance(:, :, :), fit_gate_correlation(:, :, :)
end type conditional_geometry_t

type :: gate_risk_t
   real(dp) :: estimate_mean, estimate_second_moment, bias, variance, mse, baseline_mse, positive_mse, negative_mse, &
      weak_mse, probability_positive, probability_negative, probability_weak, probability_wrong_sign, &
      probability_false_exclusion, probability_false_admission, probability_clipped, integration_error
end type gate_risk_t

contains

function validate_pooled_inputs(x, y, groups, weights, allow_missing) result(panel)
! _validate_pooled_inputs: shapes, finiteness (NaN allowed in x and y with allow_missing), group
! membership by first appearance, strictly positive weights normalised to max one then mean one
real(dp), intent(in) :: x(:, :), y(:, :)
integer, intent(in) :: groups(:)
real(dp), intent(in), optional :: weights(:)
logical, intent(in), optional :: allow_missing
type(pooled_inputs_t) :: panel
logical :: missing
integer :: j, g
integer, allocatable :: labels(:)
missing = .false.; if (present(allow_missing)) missing = allow_missing
if (size(x) == 0 .or. size(y) == 0) call fl_error('x and y must have nonempty rows and columns')
if (size(x, 1) /= size(y, 1)) call fl_error('x and y must have identical ordered row indexes')
if (size(groups) /= size(y, 2)) call fl_error('groups.index must equal y.columns in the same order')
if (any(.not. is_finite(x) .and. .not. is_nan(x)) .or. any(.not. is_finite(y) .and. .not. is_nan(y))) &
   call fl_error('x and y must contain complete finite values')
if (.not. missing .and. (any(is_nan(x)) .or. any(is_nan(y)))) call fl_error('x and y must contain complete finite values')
allocate (panel%group_of(size(groups)), labels(0))
do j = 1, size(groups)
   g = findloc(labels, groups(j), dim=1)
   if (g == 0) then
      labels = [labels, groups(j)]
      g = size(labels)
   end if
   panel%group_of(j) = g
end do
panel%group_labels = labels
panel%n_groups = size(labels)
allocate (panel%date_weights(size(x, 1)))
panel%date_weights = 1.0_dp
if (present(weights)) then
   if (size(weights) /= size(x, 1)) call fl_error('weights.index must equal x.index in the same order')
   if (any(.not. is_finite(weights))) call fl_error('weights must contain complete finite values')
   if (any(weights <= 0.0_dp)) call fl_error('weights must be strictly positive')
   panel%date_weights = weights/maxval(weights)
   panel%date_weights = panel%date_weights/(sum(panel%date_weights)/size(panel%date_weights))
   if (any(.not. is_finite(panel%date_weights)) .or. any(panel%date_weights <= 0.0_dp)) &
      call fl_error('weights lose positive support after normalization')
end if
end function validate_pooled_inputs

subroutine check_gate_policy(threshold, action)
real(dp), intent(in) :: threshold
character(len=*), intent(in) :: action
if (.not. is_finite(threshold) .or. threshold < 0.0_dp) call fl_error('threshold must be a finite nonnegative nonboolean real')
if (action /= 'exclude' .and. action /= 'release' .and. action /= 'zero_only') &
   call fl_error('action must be exclude, release or zero_only')
end subroutine check_gate_policy

subroutine gate_group(fit, m, threshold, slopes, errors, stats, signs)
! the slopes, standard errors, t-statistics (+-inf for exact nonzero slopes) and gated signs of a fit
type(wls_hac_t), intent(in) :: fit
integer, intent(in) :: m
real(dp), intent(in) :: threshold
real(dp), intent(out) :: slopes(m), errors(m), stats(m), signs(m)
integer :: k
slopes = fit%coefficients(2:)
errors = fit%standard_error(2:)
if (any(.not. is_finite(slopes)) .or. any(.not. is_finite(errors)) .or. any(errors < 0.0_dp)) &
   call fl_error('conditional pooled WLS returned invalid slopes or standard errors')
do k = 1, m
   if (errors(k) > 0.0_dp) then
      stats(k) = slopes(k)/errors(k)
   else if (slopes(k) /= 0.0_dp) then
      stats(k) = sign(pos_inf(), slopes(k))
   else
      stats(k) = 0.0_dp
   end if
   if (slopes(k) /= 0.0_dp .and. abs(stats(k)) >= threshold) then
      signs(k) = sign(1.0_dp, slopes(k))
   else
      signs(k) = 0.0_dp
   end if
end do
if (any(.not. is_finite(stats) .and. errors > 0.0_dp)) call fl_error('conditional pooled t-statistic is not representable')
end subroutine gate_group

subroutine apply_action(signs, action, restrictions)
real(dp), intent(in) :: signs(:, :)
character(len=*), intent(in) :: action
real(dp), allocatable, intent(out) :: restrictions(:, :)
restrictions = signs
if (action == 'release') then
   where (signs == 0.0_dp) restrictions = nan()
else if (action == 'zero_only') then
   where (abs(signs) == 1.0_dp) restrictions = nan()
end if
end subroutine apply_action

function compute_pooled_sign_gate(x, y, groups, weights, threshold, action) result(r)
! compute_pooled_sign_gate (alias compute_sign_guided_gate) on a complete panel: x (T x M), y (T x N)
real(dp), intent(in) :: x(:, :), y(:, :)
integer, intent(in) :: groups(:)
real(dp), intent(in), optional :: weights(:), threshold
character(len=*), intent(in), optional :: action
type(sign_gate_result_t) :: r
type(pooled_inputs_t) :: panel
type(wls_hac_t) :: fit
real(dp), allocatable :: mean_response(:), s(:), e(:), st(:), sg(:)
real(dp) :: thr
character(len=16) :: act
integer :: t, m, n, g, j, cnt
thr = 2.0_dp; if (present(threshold)) thr = threshold
act = 'exclude'; if (present(action)) act = action
panel = validate_pooled_inputs(x, y, groups, weights)
call check_gate_policy(thr, act)
t = size(x, 1)
m = size(x, 2)
n = size(y, 2)
if (t <= m + 1) call fl_error('conditional gate requires T > M+1 residual degrees of freedom')
allocate (r%slopes(n, m), r%standard_errors(n, m), r%t_stats(n, m), r%signs(n, m), s(m), e(m), st(m), sg(m))
r%slopes = 0.0_dp; r%standard_errors = 0.0_dp; r%t_stats = 0.0_dp; r%signs = 0.0_dp
allocate (mean_response(t))
do g = 1, panel%n_groups
   cnt = count(panel%group_of == g)
   mean_response = 0.0_dp
   do j = 1, n
      if (panel%group_of(j) == g) mean_response = mean_response + y(:, j)
   end do
   mean_response = mean_response/cnt
   fit = compute_wls_hac_statistics(x, mean_response, weights=panel%date_weights, hac_lags=0, fit_intercept=.true.)
   if (fit%status /= 'ok') call fl_error('conditional pooled WLS failed: '//trim(fit%status))
   call gate_group(fit, m, thr, s, e, st, sg)
   do j = 1, n
      if (panel%group_of(j) /= g) cycle
      r%slopes(j, :) = s; r%standard_errors(j, :) = e; r%t_stats(j, :) = st; r%signs(j, :) = sg
   end do
end do
call apply_action(r%signs, act, r%restrictions)
r%group_labels = panel%group_labels
r%group_of = panel%group_of
r%date_weights = panel%date_weights
r%threshold = thr
r%action = act
r%observations = t
r%residual_df = t - m - 1
r%effective_n = sum(panel%date_weights)**2/dot_product(panel%date_weights, panel%date_weights)
r%hc1_correction = real(t, dp)/(t - m - 1)
end function compute_pooled_sign_gate

function compute_ragged_pooled_sign_gate(x, y, groups, weights, threshold, action, on_unidentified) result(r)
! compute_ragged_pooled_sign_gate: NaN cells allowed; per group the response is the mean of the
! observed members, weighted by date weight times member count; unidentified groups raise or are
! released (NaN rows, a warning)
real(dp), intent(in) :: x(:, :), y(:, :)
integer, intent(in) :: groups(:)
real(dp), intent(in), optional :: weights(:), threshold
character(len=*), intent(in), optional :: action, on_unidentified
type(sign_gate_result_t) :: r
type(pooled_inputs_t) :: panel
type(wls_hac_t) :: fit
real(dp), allocatable :: mean_response(:), s(:), e(:), st(:), sg(:)
integer, allocatable :: counts(:)
logical, allocatable :: finite_x(:)
real(dp) :: thr
character(len=16) :: act, onu
character(len=:), allocatable :: released
integer :: t, m, n, g, j, i, nobs
thr = 2.0_dp; if (present(threshold)) thr = threshold
act = 'exclude'; if (present(action)) act = action
onu = 'raise'; if (present(on_unidentified)) onu = on_unidentified
panel = validate_pooled_inputs(x, y, groups, weights, allow_missing=.true.)
call check_gate_policy(thr, act)
if (onu /= 'raise' .and. onu /= 'release') call fl_error('on_unidentified must be raise or release')
t = size(x, 1)
m = size(x, 2)
n = size(y, 2)
allocate (r%slopes(n, m), r%standard_errors(n, m), r%t_stats(n, m), r%signs(n, m), s(m), e(m), st(m), sg(m))
r%slopes = nan(); r%standard_errors = nan(); r%t_stats = nan(); r%signs = nan()
allocate (finite_x(t), r%observation_mask(t, n), counts(t), mean_response(t))
do i = 1, t
   finite_x(i) = all(is_finite(x(i, :)))
end do
r%observation_mask = is_finite(y) .and. spread(finite_x, 2, n)
allocate (r%group_status(panel%n_groups), r%group_observations(panel%n_groups), r%group_residual_df(panel%n_groups), &
   r%group_response_observations(panel%n_groups), r%group_complete_dates(panel%n_groups), &
   r%group_calendar_gaps(panel%n_groups), r%group_effective_n(panel%n_groups), r%group_hc1_correction(panel%n_groups))
released = ''
do g = 1, panel%n_groups
   counts = 0
   mean_response = 0.0_dp
   do j = 1, n
      if (panel%group_of(j) /= g) cycle
      where (r%observation_mask(:, j)) counts = counts + 1
   end do
   do j = 1, n
      if (panel%group_of(j) /= g) cycle
      where (r%observation_mask(:, j)) mean_response = mean_response + y(:, j)/counts
   end do
   where (counts == 0) mean_response = nan()
   fit = compute_wls_hac_statistics(x, mean_response, weights=panel%date_weights*counts, hac_lags=0, &
      fit_intercept=.true.)
   nobs = fit%observations
   r%group_status(g) = fit%status
   r%group_observations(g) = nobs
   r%group_residual_df(g) = nobs - m - 1
   r%group_response_observations(g) = 0
   r%group_complete_dates(g) = 0
   do i = 1, t
      r%group_response_observations(g) = r%group_response_observations(g) + &
         count(r%observation_mask(i, :) .and. panel%group_of == g)
      if (all(r%observation_mask(i, :) .or. panel%group_of /= g)) r%group_complete_dates(g) = r%group_complete_dates(g) + 1
   end do
   r%group_effective_n(g) = fit%effective_n
   r%group_hc1_correction(g) = merge(real(nobs, dp)/max(nobs - m - 1, 1), nan(), nobs > m + 1)
   r%group_calendar_gaps(g) = fit%calendar_gaps
   if (fit%status /= 'ok') then
      if (onu == 'raise') call fl_error('conditional gate unidentified for a group: '//trim(fit%status))
      released = released//' '//trim(fit%status)
      cycle
   end if
   call gate_group(fit, m, thr, s, e, st, sg)
   do j = 1, n
      if (panel%group_of(j) /= g) cycle
      r%slopes(j, :) = s; r%standard_errors(j, :) = e; r%t_stats(j, :) = st; r%signs(j, :) = sg
   end do
end do
call apply_action(r%signs, act, r%restrictions)
if (len(released) > 0) call fl_warn('Conditional sign gate unidentified groups ('//released// &
   '); automatic restrictions released; no marginal fallback')
r%group_labels = panel%group_labels
r%group_of = panel%group_of
r%date_weights = panel%date_weights
r%threshold = thr
r%action = act
r%on_unidentified = onu
end function compute_ragged_pooled_sign_gate

! ======================================================================== Gaussian geometry and risk

function compute_conditional_gaussian_geometry(x, coefficients, residual_covariance, pooling_weights, weights, &
   fit_intercept, date_covariance) result(geo)
! compute_conditional_gaussian_geometry: x (T x K), coefficients (N x K), residual covariance
! (N x N), pooling weights (G x N, rows summing to one), date weights (T) and date covariance (T x T)
real(dp), intent(in) :: x(:, :), coefficients(:, :), residual_covariance(:, :), pooling_weights(:, :)
real(dp), intent(in), optional :: weights(:), date_covariance(:, :)
logical, intent(in), optional :: fit_intercept
type(conditional_geometry_t) :: geo
real(dp), allocatable :: w(:), design(:, :), weighted(:, :), scale(:), u(:, :), s(:), v(:, :), full_map(:, :), &
   gamma(:, :), diag_f(:), pooled_cov(:, :), oa(:, :)
real(dp) :: tol, den
logical :: fi
integer :: n_t, k, n, g, p, i, j, c, ii
fi = .true.; if (present(fit_intercept)) fi = fit_intercept
n_t = size(x, 1)
k = size(x, 2)
n = size(coefficients, 1)
g = size(pooling_weights, 1)
if (min(n_t, k) == 0 .or. any(.not. is_finite(x))) call fl_error('x must be a nonempty finite two-dimensional design')
if (n == 0 .or. size(coefficients, 2) /= k .or. any(.not. is_finite(coefficients))) &
   call fl_error('coefficients must be finite with shape (N, K)')
if (g == 0 .or. size(pooling_weights, 2) /= n .or. any(.not. is_finite(pooling_weights)) .or. &
   any(pooling_weights < 0.0_dp) .or. any(abs(sum(pooling_weights, dim=2) - 1.0_dp) > 1.0e-12_dp)) &
   call fl_error('pooling_weights must have nonnegative rows summing to one')
call check_psd(residual_covariance, n)
if (present(date_covariance)) then
   gamma = date_covariance
else
   allocate (gamma(n_t, n_t))
   gamma = 0.0_dp
   do i = 1, n_t
      gamma(i, i) = 1.0_dp
   end do
end if
call check_psd(gamma, n_t)
allocate (w(n_t))
w = 1.0_dp
if (present(weights)) then
   if (size(weights) /= n_t .or. any(.not. is_finite(weights)) .or. any(weights < 0.0_dp) .or. all(weights <= 0.0_dp)) &
      call fl_error('weights must be finite, nonnegative and have positive support')
   w = weights
end if
w = w/maxval(w)
p = k + merge(1, 0, fi)
allocate (design(n_t, p))
if (fi) then
   design(:, 1) = 1.0_dp
   design(:, 2:) = x
else
   design = x
end if
if (count(w /= 0.0_dp) < p) call fl_error('positive-weight design must have full column rank')
weighted = spread(sqrt(w), 2, p)*design
allocate (scale(p))
do j = 1, p
   scale(j) = sqrt(sum(weighted(:, j)**2))
end do
if (any(scale == 0.0_dp) .or. any(.not. is_finite(scale))) call fl_error('positive-weight design must have finite nonzero columns')
allocate (u(n_t, p), s(p), v(p, p))
call svd_jacobi(weighted/spread(scale, 1, n_t), u, s, v)
tol = maxval(s)*max(n_t, p)*epsilon(1.0_dp)
if (minval(s) <= tol) call fl_error('positive-weight design must have full column rank')
allocate (full_map(p, n_t))
full_map = 0.0_dp
do c = 1, p
   do j = 1, n_t
      full_map(:, j) = full_map(:, j) + v(:, c)*u(j, c)/s(c)
   end do
end do
full_map = full_map*spread(sqrt(w), 1, p)/spread(scale, 2, n_t)
block
   ! np.allclose(full_map @ design, I, atol=2e-8, rtol=2e-8): |a - b| <= atol + rtol |b|
   real(dp) :: prod(p, p), ident(p, p)
   ident = 0.0_dp
   do j = 1, p
      ident(j, j) = 1.0_dp
   end do
   prod = matmul(full_map, design)
   if (any(abs(prod - ident) > 2.0e-8_dp + 2.0e-8_dp*ident)) &
      call fl_error('design is too ill-conditioned for an unbiased numerical WLS map')
end block
if (fi) then
   geo%coefficient_map = full_map(2:, :)
else
   geo%coefficient_map = full_map
end if
geo%factor_covariance = matmul(geo%coefficient_map, matmul(gamma, transpose(geo%coefficient_map)))
geo%factor_covariance = 0.5_dp*(geo%factor_covariance + transpose(geo%factor_covariance))
allocate (diag_f(k))
do j = 1, k
   diag_f(j) = max(geo%factor_covariance(j, j), 0.0_dp)
end do
pooled_cov = matmul(pooling_weights, matmul(residual_covariance, transpose(pooling_weights)))
allocate (geo%fit_sd(n, k), geo%gate_sd(g, k), geo%fit_gate_covariance(n, g, k), geo%fit_gate_correlation(n, g, k))
do i = 1, n
   geo%fit_sd(i, :) = sqrt(max(residual_covariance(i, i), 0.0_dp)*diag_f)
end do
do i = 1, g
   geo%gate_sd(i, :) = sqrt(max(pooled_cov(i, i), 0.0_dp)*diag_f)
end do
oa = matmul(residual_covariance, transpose(pooling_weights))
do c = 1, k
   do ii = 1, g
      do i = 1, n
         geo%fit_gate_covariance(i, ii, c) = oa(i, ii)*diag_f(c)
         den = geo%fit_sd(i, c)*geo%gate_sd(ii, c)
         if (den > 0.0_dp) then
            geo%fit_gate_correlation(i, ii, c) = geo%fit_gate_covariance(i, ii, c)/den
         else
            geo%fit_gate_correlation(i, ii, c) = 0.0_dp
         end if
      end do
   end do
end do
if (maxval([abs(geo%fit_gate_correlation), 0.0_dp]) > 1.0_dp + 1.0e-10_dp) &
   call fl_error('inconsistent Gaussian covariance correlation')
geo%fit_gate_correlation = min(max(geo%fit_gate_correlation, -1.0_dp), 1.0_dp)
geo%coefficients = coefficients
geo%pooling_weights = pooling_weights
geo%residual_covariance = residual_covariance
geo%date_covariance = gamma
geo%pooled_means = matmul(pooling_weights, coefficients)
contains
   subroutine check_psd(a, sz)
   real(dp), intent(in) :: a(:, :)
   integer, intent(in) :: sz
   real(dp), allocatable :: e(:)
   real(dp) :: tl
   if (any(shape(a) /= [sz, sz]) .or. any(.not. is_finite(a))) call fl_error('matrix must be finite, symmetric and match the vector')
   if (any(abs(a - transpose(a)) > 1.0e-12_dp*abs(transpose(a)))) &
      call fl_error('matrix must be finite, symmetric and match the vector')
   allocate (e(sz))
   call sym_eig(a, e)
   tl = 100.0_dp*epsilon(1.0_dp)*max(1, sz)*maxval([abs(e), 0.0_dp])
   if (minval([e, 0.0_dp]) < -tl) call fl_error('matrix must be positive semidefinite; no repair is performed')
   end subroutine check_psd
end function compute_conditional_gaussian_geometry

pure function one_sided_moments(mean, sd, beta, direction) result(r)
! _one_sided_moments: (first, second, bias, mse, rejection probability) of the estimate restricted to
! the gated sign, with a N(mean, sd^2) unrestricted estimate
real(dp), intent(in) :: mean, sd, beta
integer, intent(in) :: direction
real(dp) :: r(5)
real(dp) :: est, q, keep, reject, density, delta
if (sd == 0.0_dp) then
   if (direction > 0) then
      est = max(mean, 0.0_dp)
   else
      est = min(mean, 0.0_dp)
   end if
   r = [est, est**2, est - beta, (est - beta)**2, merge(1.0_dp, 0.0_dp, direction*mean < 0.0_dp)]
   return
end if
q = direction*mean/sd
keep = ndtr(q)
reject = ndtr(-q)
density = exp(-0.5_dp*q*q)/sqrt(2.0_dp*pi)
delta = mean - beta
r(1) = mean*keep + direction*sd*density
r(2) = max((mean*mean + sd*sd)*keep + direction*mean*sd*density, 0.0_dp)
r(3) = delta*keep + direction*sd*density - beta*reject
r(4) = max((delta*delta + sd*sd)*keep + direction*sd*(mean - 2.0_dp*beta)*density + beta*beta*reject, 0.0_dp)
r(5) = reject
end function one_sided_moments

function gaussian_sign_gate_risk(beta, gate_mean, fit_sd, gate_sd, correlation, threshold, action) result(risk)
! gaussian_sign_gate_risk: exact moments of the gated estimate when the fitted coefficient and the
! gate statistic are jointly Gaussian (threshold default 1, action 'exclude' or 'release')
real(dp), intent(in) :: beta, gate_mean, fit_sd, gate_sd, correlation
real(dp), intent(in), optional :: threshold
character(len=*), intent(in), optional :: action
type(gate_risk_t) :: risk
real(dp) :: thr, positive(5), negative(5), weak(5), moments(5), error, pp, pn, pw, standardized, lower, upper, &
   csd, slope, split, err, variance
character(len=8) :: act
logical :: has_split
integer :: direction, sel_dir, sel_comp
logical :: sel_unrestrained
thr = 1.0_dp; if (present(threshold)) thr = threshold
act = 'exclude'; if (present(action)) act = action
if (any(.not. is_finite([beta, gate_mean, fit_sd, gate_sd, correlation]))) &
   call fl_error('means, standard deviations and correlation must be finite scalars')
if (fit_sd < 0.0_dp .or. gate_sd < 0.0_dp .or. abs(correlation) > 1.0_dp) &
   call fl_error('standard deviations must be nonnegative and correlation in [-1, 1]')
if (is_nan(thr) .or. thr < 0.0_dp) call fl_error('threshold must be nonnegative, finite or positive infinity')
if (act /= 'exclude' .and. act /= 'release') call fl_error("action must be 'exclude' or 'release'")
positive = 0.0_dp
negative = 0.0_dp
weak = 0.0_dp
error = 0.0_dp
csd = 0.0_dp
slope = 0.0_dp
sel_dir = 0
sel_comp = 0
sel_unrestrained = .false.
if (.not. is_finite(thr) .or. gate_sd == 0.0_dp) then
   if (.not. is_finite(thr)) then
      direction = 0
   else
      direction = nint(sign(1.0_dp, gate_mean))
      if (gate_mean == 0.0_dp) direction = 0
   end if
   pp = merge(1.0_dp, 0.0_dp, direction > 0)
   pn = merge(1.0_dp, 0.0_dp, direction < 0)
   pw = merge(1.0_dp, 0.0_dp, direction == 0)
   if (direction /= 0) then
      if (direction > 0) then
         positive = one_sided_moments(beta, fit_sd, beta, direction)
      else
         negative = one_sided_moments(beta, fit_sd, beta, direction)
      end if
   else if (act == 'exclude') then
      weak = [0.0_dp, 0.0_dp, -beta, beta*beta, 0.0_dp]
   else
      weak = [beta, beta*beta + fit_sd*fit_sd, 0.0_dp, fit_sd*fit_sd, 0.0_dp]
   end if
else
   standardized = gate_mean/gate_sd
   lower = -thr - standardized
   upper = thr - standardized
   pp = ndtr(-upper)
   pn = ndtr(lower)
   if (lower >= 0.0_dp) then
      pw = ndtr(-lower) - ndtr(-upper)
   else
      pw = ndtr(upper) - ndtr(lower)
   end if
   csd = fit_sd*sqrt(max((1.0_dp - correlation)*(1.0_dp + correlation), 0.0_dp))
   slope = correlation*fit_sd
   has_split = slope /= 0.0_dp
   split = 0.0_dp
   if (has_split) split = -beta/slope
   sel_unrestrained = .false.
   sel_dir = 1
   call integrate_normal(upper, pos_inf(), positive, err)
   error = error + err
   sel_dir = -1
   call integrate_normal(neg_inf(), lower, negative, err)
   error = error + err
   if (act == 'exclude') then
      weak = [0.0_dp, 0.0_dp, -beta*pw, beta*beta*pw, 0.0_dp]
   else
      sel_unrestrained = .true.
      call integrate_normal(lower, upper, weak, err)
      error = error + err
   end if
end if
moments = positive + negative + weak
variance = max(moments(4) - moments(3)**2, 0.0_dp)
if (any(.not. is_finite([moments(1:4), variance, error]))) call fl_error('Gaussian moments exceed finite numerical precision')
risk%estimate_mean = moments(1)
risk%estimate_second_moment = moments(2)
risk%bias = moments(3)
risk%variance = variance
risk%mse = moments(4)
risk%baseline_mse = fit_sd*fit_sd
risk%positive_mse = positive(4)
risk%negative_mse = negative(4)
risk%weak_mse = weak(4)
risk%probability_positive = pp
risk%probability_negative = pn
risk%probability_weak = pw
if (beta > 0.0_dp) then
   risk%probability_wrong_sign = pn
else if (beta < 0.0_dp) then
   risk%probability_wrong_sign = pp
else
   risk%probability_wrong_sign = 0.0_dp
end if
risk%probability_false_exclusion = merge(pw, 0.0_dp, beta /= 0.0_dp .and. act == 'exclude')
risk%probability_false_admission = merge(pp + pn, 0.0_dp, beta == 0.0_dp)
risk%probability_clipped = min(max(moments(5), 0.0_dp), 1.0_dp)
risk%integration_error = error
contains
   subroutine integrate_normal(lo, hi, res, err_out)
   ! _integrate_normal: the integrand times the standard normal density over [lo, hi], split at
   ! -8, -4, -1, 0, 1, 4, 8 and at the sign change -beta / slope
   real(dp), intent(in) :: lo, hi
   real(dp), intent(out) :: res(5), err_out
   real(dp) :: bounds(10), pts(8), v, e, tmp
   integer :: nb, i, j, np, c
   res = 0.0_dp
   err_out = 0.0_dp
   if (lo >= hi) return
   pts(1:7) = [-8.0_dp, -4.0_dp, -1.0_dp, 0.0_dp, 1.0_dp, 4.0_dp, 8.0_dp]
   np = 7
   if (has_split .and. is_finite(split)) then
      if (all(pts(1:7) /= split)) then
         np = 8
         pts(8) = split
      end if
   end if
   do i = 2, np
      tmp = pts(i)
      j = i - 1
      do while (j >= 1)
         if (pts(j) <= tmp) exit
         pts(j + 1) = pts(j)
         j = j - 1
      end do
      pts(j + 1) = tmp
   end do
   nb = 1
   bounds(1) = lo
   do i = 1, np
      if (lo < pts(i) .and. pts(i) < hi) then
         nb = nb + 1
         bounds(nb) = pts(i)
      end if
   end do
   nb = nb + 1
   bounds(nb) = hi
   do i = 1, nb - 1
      do c = 1, 5
         sel_comp = c
         if (.not. is_finite(bounds(i))) then
            call quad_halfline(integrand, bounds(i + 1), .false., v, e, 1.0e-12_dp, 1.0e-11_dp, 200)
         else if (.not. is_finite(bounds(i + 1))) then
            call quad_halfline(integrand, bounds(i), .true., v, e, 1.0e-12_dp, 1.0e-11_dp, 200)
         else
            call quad(integrand, bounds(i), bounds(i + 1), v, e, 1.0e-12_dp, 1.0e-11_dp, 200)
         end if
         res(c) = res(c) + v
         err_out = err_out + e
      end do
   end do
   end subroutine integrate_normal
   real(dp) function integrand(u)
   real(dp), intent(in) :: u
   real(dp) :: vals(5), mean, delta
   if (sel_unrestrained) then
      mean = beta + slope*u
      delta = slope*u
      vals = [mean, mean*mean + csd**2, delta, delta*delta + csd**2, 0.0_dp]
   else
      vals = one_sided_moments(beta + slope*u, csd, beta, sel_dir)
   end if
   integrand = vals(sel_comp)*exp(-0.5_dp*u*u)/sqrt(2.0_dp*pi)
   end function integrand
end function gaussian_sign_gate_risk

end module fl_sign_gates
