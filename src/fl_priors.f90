! Fortran translation of factorlasso by Artur Sepp, MIT License.
! The prior layers of a fit:
!   priors/_signs.py         univariate-slope sign constraints (pooled within a cluster or per
!                            response) with their t statistics, and the adaptive penalty weights
!                            (Zou 2006) with their row (Wang and Leng 2008) and block aggregates
!   priors/_ols.py           highest-R^2 OLS priors, joint OLS priors of a named factor set, and
!                            the removal of priors incompatible with the signs
!   priors/_budget_modes.py  named sets with the weighted-VIF demotion rule, leave-one-out
!                            cluster budgets and the resolution of declared budgets
!   priors/_bounds.py        expert floors / caps around the selected OLS priors (HAC standard
!                            errors or exposure budgets over the competitor geometry)
! Arrays are (T x M) factors and (T x N) responses with NaN for missing values; factor sets are
! index vectors.
module fl_priors
use fl_kinds, only: dp, nan, pos_inf, neg_inf, is_nan, is_finite, isclose, fl_error, fl_warn
use fl_linalg, only: sym_eig, lstsq_min_norm, svd_jacobi
use fl_solver_common, only: validate_span, compute_expanding_power
use fl_wls, only: wls_hac_t, compute_wls_hac_statistics
implicit none
private
public :: sign_observation_weights, sign_stats_t, pooled_sign_statistics, compute_sign_vector, &
   compute_sign_matrix_per_response, adaptive_penalty_weights, aggregate_to_row_weights, &
   aggregate_to_block_weights, compute_ols_prior, compute_joint_ols_prior, zero_incompatible_priors, &
   weighted_max_vif, resolve_named_sets, leave_one_out_budgets, resolve_budgets, competitor_geometry, &
   bound_record_t, compute_expert_prior_bounds, &
   NS_AUTOMATIC, NS_NAMED, NS_ACCEPTED, NS_DEMOTED, NS_DISABLED, &
   BS_DECLARED, BS_DECLARED_ZERO, BS_CLUSTER_MEAN, BS_UNDECLARED_ZERO, BS_N_STD

! NamedStatus
integer, parameter :: NS_AUTOMATIC = 1, NS_NAMED = 2, NS_ACCEPTED = 3, NS_DEMOTED = 4, NS_DISABLED = 5
! BudgetSource
integer, parameter :: BS_DECLARED = 1, BS_DECLARED_ZERO = 2, BS_CLUSTER_MEAN = 3, BS_UNDECLARED_ZERO = 4, &
   BS_N_STD = 5

type :: sign_stats_t
   ! _pooled_sign_statistics / per-response diagnostics
   real(dp), allocatable :: slopes(:), t_stats(:), standard_errors(:), effective_n(:), n_obs(:), weight_mass(:)
end type sign_stats_t

type :: bound_record_t
   ! one row of the expert-bound diagnostics (asset and factor are indices)
   integer :: asset = 0, factor = 0
   real(dp) :: reference_beta = 0.0_dp, se_hac = 0.0_dp, floor = 0.0_dp, direction = 0.0_dp, n_std = 0.0_dp
   integer :: hac_lags = 0
   logical :: imposed = .false.
   character(len=40) :: status = ''
   real(dp) :: observations = 0.0_dp, effective_n = 0.0_dp, calendar_gaps = 0.0_dp, slack = 0.0_dp
   character(len=8) :: slack_source = ''
   integer :: competitor = 0
   real(dp) :: competitor_slope = 0.0_dp, competitor_correlation = 0.0_dp, implied_budget = 0.0_dp
end type bound_record_t

contains

! ======================================================================== signs

function sign_observation_weights(size, ewma_span) result(w)
! (1 - 2/(span + 1))^(T-1-t): weight one on the last date; uniform without a span
integer, intent(in) :: size
real(dp), intent(in), optional :: ewma_span
real(dp) :: w(size)
integer :: i
real(dp) :: lam
if (.not. present(ewma_span)) then
   w = 1.0_dp
   return
end if
if (.not. is_finite(ewma_span) .or. ewma_span < 1.0_dp) call fl_error('ewma_span must be finite and >= 1, or None')
lam = 1.0_dp - 2.0_dp/(ewma_span + 1.0_dp)
do i = 1, size
   w(i) = lam**(size - i)
end do
end function sign_observation_weights

function pooled_sign_statistics(x_arr, y_arr, ewma_span, variance_estimator) result(d)
! _pooled_sign_statistics: the slope of each factor regressed (no intercept) on all responses of
! the pool stacked, with its t statistic ('independent', default: residual variance per response
! cell; 'date': date-clustered sandwich), the effective number of dates and observations
real(dp), intent(in) :: x_arr(:, :), y_arr(:, :)
real(dp), intent(in), optional :: ewma_span
character(len=*), intent(in), optional :: variance_estimator
type(sign_stats_t) :: d
real(dp), allocatable :: w(:), x(:, :), y(:, :), cnt(:), y_sum(:), den(:), num(:), wd(:, :), wm(:), wsq(:), &
   variance(:), corr(:), y_ss(:), ssr(:), res(:, :), meat(:), sw(:), sw2(:), cell_ess(:), q_eff(:), scores(:, :)
logical, allocatable :: vx(:, :), vy(:, :), sufficient(:)
integer :: t, m, j, k
character(len=12) :: ve
ve = 'independent'; if (present(variance_estimator)) ve = variance_estimator
if (ve /= 'date' .and. ve /= 'independent') call fl_error("variance_estimator must be 'date' or 'independent'")
t = size(x_arr, 1)
m = size(x_arr, 2)
if (size(y_arr, 1) /= t) call fl_error('x and y must be 2-D arrays with the same number of rows')
if (any(.not. is_finite(x_arr) .and. .not. is_nan(x_arr)) .or. any(.not. is_finite(y_arr) .and. .not. is_nan(y_arr))) &
   call fl_error('sign analytics require finite observations or NaN')
w = sign_observation_weights(t, ewma_span)
vx = .not. is_nan(x_arr)
vy = .not. is_nan(y_arr)
x = merge(x_arr, 0.0_dp, vx)
y = merge(y_arr, 0.0_dp, vy)
cnt = real(count(vy, dim=2), dp)
y_sum = sum(y, dim=2)
den = matmul(w*cnt, x*x)
num = matmul(w*y_sum, x)
allocate (d%slopes(m))
d%slopes = 0.0_dp
where (den > 0.0_dp) d%slopes = num/den
wd = spread(w, 2, m)*merge(1.0_dp, 0.0_dp, vx .and. spread(cnt > 0.0_dp, 2, m))
wm = sum(wd, dim=1)
wsq = sum(wd**2, dim=1)
allocate (d%effective_n(m))
d%effective_n = 0.0_dp
where (wsq > 0.0_dp) d%effective_n = wm**2/wsq
d%n_obs = matmul(cnt, merge(1.0_dp, 0.0_dp, vx))
allocate (variance(m))
if (ve == 'date') then
   scores = spread(w, 2, m)*x*(spread(y_sum, 2, m) - x*spread(d%slopes, 1, t)*spread(cnt, 2, m))
   meat = sum(scores**2, dim=1)
   corr = merge(d%effective_n/(d%effective_n - 1.0_dp), 1.0_dp, d%effective_n > 1.0_dp + 1.0e-12_dp)
   variance = pos_inf()
   where (den > 0.0_dp) variance = meat*corr/den**2
else
   allocate (q_eff(m))
   do j = 1, m
      q_eff(j) = 0.0_dp
      do k = 1, size(y_arr, 2)
         if (count(vx(:, j) .and. vy(:, k)) > 0) q_eff(j) = q_eff(j) + 1.0_dp
      end do
   end do
   if (.not. present(ewma_span)) then
      y_ss = matmul(sum(y*y, dim=2), merge(1.0_dp, 0.0_dp, vx))
      ssr = max(y_ss - d%slopes**2*den, 0.0_dp)
      variance = pos_inf()
      where (den > 0.0_dp) variance = ssr/(max(d%n_obs - q_eff, 1.0_dp)*den)
   else
      res = spread(sum(y*y, dim=2), 2, m) - 2.0_dp*x*spread(d%slopes, 1, t)*spread(y_sum, 2, m) &
         + x*x*spread(d%slopes**2, 1, t)*spread(cnt, 2, m)
      meat = sum(spread(w**2, 2, m)*x*x*max(res, 0.0_dp), dim=1)
      sw = matmul(w*cnt, merge(1.0_dp, 0.0_dp, vx))
      sw2 = matmul(w**2*cnt, merge(1.0_dp, 0.0_dp, vx))
      allocate (cell_ess(m))
      cell_ess = 0.0_dp
      where (sw2 > 0.0_dp) cell_ess = sw*sw/sw2
      corr = merge(cell_ess/(cell_ess - q_eff), 1.0_dp, cell_ess > q_eff + 1.0e-12_dp)
      variance = pos_inf()
      where (den > 0.0_dp) variance = meat*corr/den**2
   end if
end if
sufficient = d%effective_n > 1.0_dp + 1.0e-12_dp .and. den > 0.0_dp
where (.not. sufficient) variance = pos_inf()
d%standard_errors = sqrt(max(variance, 0.0_dp))
allocate (d%t_stats(m))
d%t_stats = 0.0_dp
where (d%standard_errors > 0.0_dp) d%t_stats = d%slopes/d%standard_errors
where (sufficient .and. d%standard_errors == 0.0_dp .and. d%slopes /= 0.0_dp) &
   d%t_stats = sign(pos_inf(), d%slopes)
d%weight_mass = wm
end function pooled_sign_statistics

subroutine gate_signs(signs, slopes, t_stats, threshold_t)
! np.sign of the slopes, zeroed where |t| < threshold (all zero for an infinite threshold)
real(dp), intent(out) :: signs(:)
real(dp), intent(in) :: slopes(:), t_stats(:)
real(dp), intent(in), optional :: threshold_t
signs = merge(sign(1.0_dp, slopes), 0.0_dp, slopes /= 0.0_dp)
if (present(threshold_t)) then
   if (threshold_t > 0.0_dp) then
      if (threshold_t > huge(1.0_dp)) then
         signs = 0.0_dp
      else
         where (abs(t_stats) < threshold_t) signs = 0.0_dp
      end if
   end if
end if
end subroutine gate_signs

subroutine compute_sign_vector(x_arr, y_arr, signs, slopes, diag, auto_sign_threshold_t, ewma_span, &
   variance_estimator, clusters, master_constraints, master_present)
! _compute_sign_vector: one sign per factor from the pooled univariate slopes of the responses in
! y_arr; with factor clusters the cluster-mean factors are regressed and every member shares its
! cluster's statistics. master_constraints (M) override individual signs: the entries marked in
! master_present (the keys of the Python dict, where NaN sets the sign to NaN), or without
! master_present every non-NaN entry
real(dp), intent(in) :: x_arr(:, :), y_arr(:, :)
real(dp), intent(out) :: signs(:), slopes(:)
type(sign_stats_t), intent(out) :: diag
real(dp), intent(in), optional :: auto_sign_threshold_t, ewma_span, master_constraints(:)
character(len=*), intent(in), optional :: variance_estimator
integer, intent(in), optional :: clusters(:)
logical, intent(in), optional :: master_present(:)
type(sign_stats_t) :: base
logical :: keyed
real(dp), allocatable :: agg(:, :)
integer, allocatable :: ids(:), inv(:)
integer :: m, c, j, i
m = size(x_arr, 2)
if (present(clusters)) then
   if (size(clusters) /= m) call fl_error('clusters length != M')
   ids = sorted_unique(clusters)
   allocate (agg(size(x_arr, 1), size(ids)), inv(m))
   do c = 1, size(ids)
      do i = 1, size(x_arr, 1)
         agg(i, c) = sum(x_arr(i, :), mask=clusters == ids(c))/count(clusters == ids(c))
      end do
   end do
   do j = 1, m
      inv(j) = findloc(ids, clusters(j), dim=1)
   end do
   base = pooled_sign_statistics(agg, y_arr, ewma_span, variance_estimator)
   diag%slopes = base%slopes(inv)
   diag%t_stats = base%t_stats(inv)
   diag%standard_errors = base%standard_errors(inv)
   diag%effective_n = base%effective_n(inv)
   diag%n_obs = base%n_obs(inv)
   diag%weight_mass = base%weight_mass(inv)
else
   diag = pooled_sign_statistics(x_arr, y_arr, ewma_span, variance_estimator)
end if
slopes = diag%slopes
call gate_signs(signs, slopes, diag%t_stats, auto_sign_threshold_t)
if (present(master_constraints)) then
   if (size(master_constraints) /= m) call fl_error('master_constraints must have M entries')
   do j = 1, m
      if (present(master_present)) then
         keyed = master_present(j)
      else
         keyed = .not. is_nan(master_constraints(j))
      end if
      if (.not. keyed) cycle
      if (.not. is_nan(master_constraints(j)) .and. all(master_constraints(j) /= [-1.0_dp, 0.0_dp, 1.0_dp])) &
         call fl_error('master_constraints entries must be in {-1, 0, +1} or NaN')
      signs(j) = master_constraints(j)
   end do
end if
end subroutine compute_sign_vector

subroutine compute_sign_matrix_per_response(x_arr, y_arr, signs, slopes, t_stats, effective_n, n_obs, &
   auto_sign_threshold_t, ewma_span, variance_estimator)
! _compute_sign_matrix_per_response: (N x M) univariate slopes of each response on each factor
! with their t statistics, effective numbers of observations and observation counts
real(dp), intent(in) :: x_arr(:, :), y_arr(:, :)
real(dp), allocatable, intent(out) :: signs(:, :), slopes(:, :), t_stats(:, :), effective_n(:, :), n_obs(:, :)
real(dp), intent(in), optional :: auto_sign_threshold_t, ewma_span
character(len=*), intent(in), optional :: variance_estimator
real(dp), allocatable :: w(:, :), vx(:, :), vy(:, :), x(:, :), y(:, :), d(:, :), sw(:, :), sw2(:, :), &
   variance(:, :), ssr(:, :), meat(:, :), corr(:, :), se(:, :)
logical, allocatable :: sufficient(:, :)
integer :: t, m, n, i
character(len=12) :: ve
ve = 'independent'; if (present(variance_estimator)) ve = variance_estimator
if (ve /= 'date' .and. ve /= 'independent') call fl_error("variance_estimator must be 'date' or 'independent'")
t = size(x_arr, 1)
m = size(x_arr, 2)
n = size(y_arr, 2)
if (size(y_arr, 1) /= t) call fl_error('x and y must be 2-D arrays with the same number of rows')
if (any(.not. is_finite(x_arr) .and. .not. is_nan(x_arr)) .or. any(.not. is_finite(y_arr) .and. .not. is_nan(y_arr))) &
   call fl_error('sign analytics require finite observations or NaN')
w = spread(sign_observation_weights(t, ewma_span), 2, m)
vx = merge(0.0_dp, 1.0_dp, is_nan(x_arr))
vy = merge(0.0_dp, 1.0_dp, is_nan(y_arr))
x = merge(0.0_dp, x_arr, is_nan(x_arr))
y = merge(0.0_dp, y_arr, is_nan(y_arr))
d = matmul(transpose(vy), w*x*x)
allocate (slopes(n, m))
slopes = 0.0_dp
where (d > 0.0_dp) slopes = matmul(transpose(y), w*x)/d
sw = matmul(transpose(vy), w*vx)
sw2 = matmul(transpose(vy), w*w*vx)
allocate (effective_n(n, m))
effective_n = 0.0_dp
where (sw2 > 0.0_dp) effective_n = sw*sw/sw2
n_obs = matmul(transpose(vy), vx)
allocate (variance(n, m))
variance = pos_inf()
if (ve == 'independent' .and. .not. present(ewma_span)) then
   ssr = max(matmul(transpose(y*y), vx) - slopes**2*d, 0.0_dp)
   where (d > 0.0_dp) variance = ssr/(max(n_obs - 1.0_dp, 1.0_dp)*d)
else
   meat = matmul(transpose(y*y), w*w*x*x) - 2.0_dp*slopes*matmul(transpose(y), w*w*x*x*x) &
      + slopes**2*matmul(transpose(vy), w*w*x*x*x*x)
   corr = merge(effective_n/(effective_n - 1.0_dp), 1.0_dp, effective_n > 1.0_dp + 1.0e-12_dp)
   where (d > 0.0_dp) variance = max(meat, 0.0_dp)*corr/(d*d)
end if
sufficient = effective_n > 1.0_dp + 1.0e-12_dp .and. d > 0.0_dp
where (.not. sufficient) variance = pos_inf()
se = sqrt(variance)
allocate (t_stats(n, m), signs(n, m))
t_stats = 0.0_dp
where (se > 0.0_dp) t_stats = slopes/se
where (sufficient .and. se == 0.0_dp .and. slopes /= 0.0_dp) t_stats = sign(pos_inf(), slopes)
do i = 1, n
   call gate_signs(signs(i, :), slopes(i, :), t_stats(i, :), auto_sign_threshold_t)
end do
end subroutine compute_sign_matrix_per_response

function adaptive_penalty_weights(slopes, signs, gamma, floor) result(w)
! 1 / max(|slope|, floor)^gamma for the detected cells, 1 where the sign is zero
real(dp), intent(in) :: slopes(:, :), signs(:, :)
real(dp), intent(in), optional :: gamma, floor
real(dp) :: w(size(slopes, 1), size(slopes, 2))
real(dp) :: g, f
g = 1.0_dp; if (present(gamma)) g = gamma
f = 1.0e-3_dp; if (present(floor)) f = floor
w = 1.0_dp/max(abs(slopes), f)**g
where (signs == 0.0_dp) w = 1.0_dp
end function adaptive_penalty_weights

function aggregate_to_row_weights(cell_weights, signs) result(rw)
! root mean square of the active cells' weights per response (1 when none is active)
real(dp), intent(in) :: cell_weights(:, :), signs(:, :)
real(dp) :: rw(size(cell_weights, 1))
integer :: i, na
do i = 1, size(cell_weights, 1)
   na = count(signs(i, :) /= 0.0_dp)
   if (na > 0) then
      rw(i) = sqrt(sum(cell_weights(i, :)**2, mask=signs(i, :) /= 0.0_dp)/na)
   else
      rw(i) = 1.0_dp
   end if
end do
end function aggregate_to_row_weights

function aggregate_to_block_weights(cell_weights, signs, group_loadings) result(bw)
! root mean square of the active cells' weights per (group, factor) block (1 when none)
real(dp), intent(in) :: cell_weights(:, :), signs(:, :), group_loadings(:, :)
real(dp) :: bw(size(group_loadings, 2), size(cell_weights, 2))
logical :: mem(size(group_loadings, 1))
integer :: g, j, na
bw = 1.0_dp
do g = 1, size(group_loadings, 2)
   mem = isclose(group_loadings(:, g), 1.0_dp)
   if (.not. any(mem)) cycle
   do j = 1, size(cell_weights, 2)
      na = count(mem .and. signs(:, j) /= 0.0_dp)
      if (na > 0) bw(g, j) = sqrt(sum(cell_weights(:, j)**2, mask=mem .and. signs(:, j) /= 0.0_dp)/na)
   end do
end do
end function aggregate_to_block_weights

! ======================================================================== OLS priors

subroutine centred_finite_values(values, centred, finite)
! values minus each column's last finite value, zero where missing, and the finiteness mask
real(dp), intent(in) :: values(:, :)
real(dp), intent(out) :: centred(:, :), finite(:, :)
integer :: j, last
real(dp) :: origin
do j = 1, size(values, 2)
   last = 0
   if (any(is_finite(values(:, j)))) last = findloc(is_finite(values(:, j)), .true., dim=1, back=.true.)
   origin = 0.0_dp
   if (last > 0) origin = values(last, j)
   centred(:, j) = merge(values(:, j) - origin, 0.0_dp, is_finite(values(:, j)))
   finite(:, j) = merge(1.0_dp, 0.0_dp, is_finite(values(:, j)))
end do
end subroutine centred_finite_values

function prior_weights(n, span) result(w)
! the OLS-prior observation weights: uniform, all on the last date for span 1, else the geometric
! sequence ending in one
integer, intent(in) :: n
real(dp), intent(in), optional :: span
real(dp) :: w(n)
if (.not. present(span)) then
   w = 1.0_dp
else if (span == 1.0_dp) then
   w = 0.0_dp
   w(n) = 1.0_dp
else
   w = compute_expanding_power(n, 1.0_dp - 2.0_dp/(span + 1.0_dp), .true.)
end if
end function prior_weights

subroutine compute_ols_prior(x, y, beta, r_squared, prior, span, min_periods, excluded_mask)
! _compute_ols_prior: weighted univariate OLS (with intercept) of every response on every factor
! over their joint observations; beta and R^2 are NaN where unidentified (fewer than
! max(3, min_periods) observations or no variation). The prior keeps, per response, the beta of
! the eligible factor with the highest R^2 (first on ties) and zero elsewhere
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), allocatable, intent(out) :: beta(:, :), r_squared(:, :), prior(:, :)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: min_periods
logical, intent(in), optional :: excluded_mask(:, :)
real(dp), allocatable :: x0(:, :), mx(:, :), y0(:, :), my(:, :), w(:, :), sw(:, :), sx(:, :), sy(:, :), &
   sxx(:, :), syy(:, :), sxy(:, :), nobs(:, :), den(:, :), vx(:, :), vy(:, :), cov(:, :), score(:)
logical, allocatable :: valid(:, :), eligible(:, :)
integer :: t, m, n, mp, i, k
real(dp) :: tol
call validate_span(span)
t = size(x, 1)
m = size(x, 2)
n = size(y, 2)
if (size(y, 1) /= t .or. t == 0 .or. m == 0 .or. n == 0) &
   call fl_error('OLS priors require nonempty aligned two-dimensional panels')
mp = 3; if (present(min_periods)) mp = min_periods
allocate (x0(t, m), mx(t, m), y0(t, n), my(t, n))
call centred_finite_values(x, x0, mx)
call centred_finite_values(y, y0, my)
w = spread(prior_weights(t, span), 2, m)
sw = matmul(transpose(my), w*mx)
sx = matmul(transpose(my), w*x0)
sy = matmul(transpose(y0), w*mx)
sxx = matmul(transpose(my), w*x0*x0)
syy = matmul(transpose(y0*y0), w*mx)
sxy = matmul(transpose(y0), w*x0)
nobs = matmul(transpose(my), mx)
den = merge(sw, 1.0_dp, sw > 0.0_dp)
vx = sxx - sx*sx/den
vy = syy - sy*sy/den
cov = sxy - sx*sy/den
tol = 64.0_dp*epsilon(1.0_dp)
valid = nobs >= max(3, mp) .and. sw > 0.0_dp .and. vx > tol*sxx .and. vy > tol*syy
allocate (beta(n, m), r_squared(n, m), prior(n, m))
beta = nan()
r_squared = nan()
where (valid)
   beta = cov/vx
   r_squared = min(max(cov*cov/(vx*vy), 0.0_dp), 1.0_dp)
end where
prior = 0.0_dp
eligible = valid
if (present(excluded_mask)) then
   if (any(shape(excluded_mask) /= shape(valid))) call fl_error('excluded_mask must be a response-by-factor array')
   eligible = valid .and. .not. excluded_mask
end if
do i = 1, n
   if (.not. any(eligible(i, :))) cycle
   score = merge(r_squared(i, :), neg_inf(), eligible(i, :))
   k = maxloc(score, dim=1)
   prior(i, k) = beta(i, k)
end do
end subroutine compute_ols_prior

function compute_joint_ols_prior(x, y, span, min_periods) result(slopes)
! _compute_joint_ols_prior: weighted multiple OLS slopes (with intercept) of one response on a factor
! set over the rows where all are finite; zeros when unidentified or rank deficient
real(dp), intent(in) :: x(:, :), y(:)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: min_periods
real(dp) :: slopes(size(x, 2))
real(dp), allocatable :: w(:), xx(:, :), yy(:), ww(:), root(:), design(:, :), scales(:), u(:, :), s(:), v(:, :), &
   xm(:)
logical, allocatable :: valid(:)
integer :: mp, i, j, n, k
real(dp) :: ym
call validate_span(span)
if (size(x, 1) /= size(y) .or. size(x, 2) == 0) call fl_error('joint OLS priors require aligned X and one response')
mp = 3; if (present(min_periods)) mp = min_periods
slopes = 0.0_dp
if (present(span)) then
   if (span == 1.0_dp) return
end if
w = prior_weights(size(x, 1), span)
allocate (valid(size(x, 1)))
do i = 1, size(x, 1)
   valid(i) = all(is_finite(x(i, :))) .and. is_finite(y(i)) .and. w(i) > 0.0_dp
end do
n = count(valid)
k = size(x, 2)
if (n < max(mp, k + 1, 3)) return
xx = x(pack([(i, i=1, size(x, 1))], valid), :)
yy = pack(y, valid)
ww = pack(w, valid)
do j = 1, k
   xx(:, j) = xx(:, j) - xx(n, j)
end do
yy = yy - yy(n)
allocate (xm(k))
do j = 1, k
   xm(j) = sum(ww*xx(:, j))/sum(ww)
   xx(:, j) = xx(:, j) - xm(j)
end do
ym = sum(ww*yy)/sum(ww)
yy = yy - ym
root = sqrt(ww/sum(ww))
design = xx*spread(root, 2, k)
allocate (scales(k))
do j = 1, k
   scales(j) = sqrt(sum(design(:, j)**2))
end do
if (any(scales == 0.0_dp)) return
do j = 1, k
   design(:, j) = design(:, j)/scales(j)
end do
allocate (u(n, k), s(k), v(k, k))
call svd_jacobi(design, u, s, v)
if (count(s > epsilon(1.0_dp)*max(n, k)*maxval(s)) /= k) return
slopes = lstsq_min_norm(design, yy*root)/scales
if (any(.not. is_finite(slopes))) slopes = 0.0_dp
end function compute_joint_ols_prior

function zero_incompatible_priors(prior, nonneg, signs) result(p)
! zero the prior cells whose sign constraint is zero or of the opposite sign; without signs,
! nonneg clips the prior at zero
real(dp), intent(in) :: prior(:, :)
logical, intent(in) :: nonneg
real(dp), intent(in), optional :: signs(:, :)
real(dp) :: p(size(prior, 1), size(prior, 2))
if (.not. present(signs)) then
   if (nonneg) then
      p = max(prior, 0.0_dp)
   else
      p = prior
   end if
   return
end if
p = prior
where (signs == 0.0_dp .or. (signs > 0.0_dp .and. prior < 0.0_dp) .or. (signs < 0.0_dp .and. prior > 0.0_dp)) p = 0.0_dp
end function zero_incompatible_priors

! ======================================================================== named sets and budgets

real(dp) function weighted_max_vif(x, y, span, min_periods) result(vif)
! largest variance-inflation factor of the factor set under the observation weights over the rows
! where all factors and the response are finite (+inf when singular or too short)
real(dp), intent(in) :: x(:, :), y(:)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: min_periods
real(dp), allocatable :: w(:), v(:, :), ww(:), cov(:, :), sd(:), corr(:, :), ev(:), evec(:, :), mu(:)
logical, allocatable :: valid(:)
integer :: mp, i, j, n, k
mp = 3; if (present(min_periods)) mp = min_periods
w = sign_observation_weights(size(x, 1), span)
allocate (valid(size(x, 1)))
do i = 1, size(x, 1)
   valid(i) = all(is_finite(x(i, :))) .and. is_finite(y(i)) .and. w(i) > 0.0_dp
end do
n = count(valid)
k = size(x, 2)
vif = pos_inf()
if (n < max(mp, k + 1, 3)) return
v = x(pack([(i, i=1, size(x, 1))], valid), :)
ww = pack(w, valid)
ww = ww/sum(ww)
do j = 1, k
   v(:, j) = v(:, j) - v(n, j)
end do
mu = matmul(ww, v)
v = v - spread(mu, 1, n)
cov = matmul(transpose(v), v*spread(ww, 2, k))
allocate (sd(k))
do j = 1, k
   sd(j) = sqrt(cov(j, j))
end do
if (any(sd <= 0.0_dp)) return
corr = cov/spread(sd, 1, k)/spread(sd, 2, k)
allocate (ev(k), evec(k, k))
call sym_eig(corr, ev, evec)
if (minval(ev) <= epsilon(1.0_dp)*k) return
! diagonal of the inverse correlation: sum_i evec(j, i)^2 / ev(i)
vif = 0.0_dp
do j = 1, k
   vif = max(vif, sum(evec(j, :)**2/ev))
end do
end function weighted_max_vif

subroutine resolve_named_sets(selections, x, y, effective, status, largest_vif, span, min_periods, threshold)
! resolve_named_sets: selections (N x K factor indices, 0 = unused) per response; a two-factor set
! whose weighted VIF exceeds threshold is demoted to its first factor (NamedStatus codes; no
! threshold disables the rule)
integer, intent(in) :: selections(:, :)
real(dp), intent(in) :: x(:, :), y(:, :)
integer, allocatable, intent(out) :: effective(:, :), status(:)
real(dp), allocatable, intent(out) :: largest_vif(:)
real(dp), intent(in), optional :: span, threshold
integer, intent(in), optional :: min_periods
integer :: i, nsel
integer, allocatable :: req(:)
effective = selections
allocate (status(size(selections, 1)), largest_vif(size(selections, 1)))
do i = 1, size(selections, 1)
   req = pack(selections(i, :), selections(i, :) > 0)
   if (any(req > size(x, 2))) call fl_error('factor_for_prior names unknown factors')
   nsel = size(req)
   largest_vif(i) = 1.0_dp
   status(i) = merge(NS_NAMED, NS_AUTOMATIC, nsel > 0)
   if (nsel == 2) then
      largest_vif(i) = weighted_max_vif(x(:, req), y(:, i), span, min_periods)
      status(i) = merge(NS_DISABLED, NS_ACCEPTED, .not. present(threshold))
      if (present(threshold)) then
         if (largest_vif(i) > threshold) then
            effective(i, :) = 0
            effective(i, 1) = req(1)
            status(i) = NS_DEMOTED
         end if
      end if
   end if
end do
if (any(status == NS_DEMOTED)) call fl_warn('named_set_demoted at the VIF threshold')
end subroutine resolve_named_sets

subroutine leave_one_out_budgets(coefficients, clusters, budgets, cluster_ok)
! for each response in a cluster of at least 3 members, the mean absolute first-pass loading of the
! other members (NaN, and cluster_ok false, for smaller clusters or unlabelled responses, 0)
real(dp), intent(in) :: coefficients(:, :)
integer, intent(in) :: clusters(:)
real(dp), allocatable, intent(out) :: budgets(:, :)
logical, allocatable, intent(out) :: cluster_ok(:)
integer :: i, c, nm
real(dp), allocatable :: tot(:)
allocate (budgets(size(coefficients, 1), size(coefficients, 2)), cluster_ok(size(coefficients, 1)))
budgets = nan()
cluster_ok = .false.
do i = 1, size(clusters)
   c = clusters(i)
   if (c == 0) cycle
   nm = count(clusters == c)
   if (nm < 3) cycle
   tot =sum(abs(coefficients), dim=1, mask=spread(clusters == clusters(i), 2, size(coefficients, 2)))
   if (any(.not. is_finite(tot))) call fl_error('nonfinite first-pass loadings in a cluster')
   budgets(i, :) = (tot - abs(coefficients(i, :)))/(nm - 1)
   cluster_ok(i) = .true.
end do
end subroutine leave_one_out_budgets

subroutine resolve_budgets(n_y, n_x, budgets, sources, declared, automatic)
! resolve_budgets: the automatic (cluster-mean) budgets, overlaid per declared response row by the
! declared budgets: finite cells are declared (or declared_zero), cells with neither become
! undeclared_zero; undeclared responses keep the automatic value or n_std (NaN budget)
integer, intent(in) :: n_y, n_x
real(dp), allocatable, intent(out) :: budgets(:, :)
integer, allocatable, intent(out) :: sources(:, :)
real(dp), intent(in), optional :: declared(:, :), automatic(:, :)
integer :: i
allocate (budgets(n_y, n_x), sources(n_y, n_x))
budgets = nan()
sources = BS_N_STD
if (present(automatic)) then
   budgets = automatic
   where (.not. is_nan(budgets)) sources = BS_CLUSTER_MEAN
end if
if (present(declared)) then
   if (any(shape(declared) /= [n_y, n_x])) call fl_error('expert_prior_exposure_budget must be (N x M)')
   if (any(.not. is_finite(declared) .and. .not. is_nan(declared)) .or. any(declared < 0.0_dp)) &
      call fl_error('expert_prior_exposure_budget must be finite and nonnegative or NaN')
   do i = 1, n_y
      if (all(is_nan(declared(i, :)))) cycle
      where (is_nan(budgets(i, :)) .and. is_nan(declared(i, :)))
         budgets(i, :) = 0.0_dp
         sources(i, :) = BS_UNDECLARED_ZERO
      end where
      where (.not. is_nan(declared(i, :)))
         budgets(i, :) = declared(i, :)
         sources(i, :) = BS_DECLARED
      end where
      where (declared(i, :) == 0.0_dp) sources(i, :) = BS_DECLARED_ZERO
   end do
end if
end subroutine resolve_budgets

! ======================================================================== expert bounds

real(dp) function weighted_correlation(a, b, w) result(c)
real(dp), intent(in) :: a(:), b(:), w(:)
real(dp) :: wn(size(w)), aa(size(a)), bb(size(b)), va, vb
wn = w/sum(w)
aa = a - dot_product(wn, a)
bb = b - dot_product(wn, b)
va = dot_product(wn, aa*aa)
vb = dot_product(wn, bb*bb)
if (va <= 0.0_dp .or. vb <= 0.0_dp) then
   c = nan()
else
   c = dot_product(wn, aa*bb)/sqrt(va*vb)
end if
end function weighted_correlation

subroutine competitor_geometry(x, y, factors, others, slopes, correlations, span, min_periods)
! _competitor_geometry: for each factor outside the selected set, its WLS slopes on the selected
! factors (weights of the response's observed dates) and its weighted correlations with them
real(dp), intent(in) :: x(:, :), y(:)
integer, intent(in) :: factors(:)
integer, allocatable, intent(out) :: others(:)
real(dp), allocatable, intent(out) :: slopes(:, :), correlations(:, :)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: min_periods
real(dp), allocatable :: w(:), sel(:, :), vals(:)
logical, allocatable :: valid(:)
type(wls_hac_t) :: st
integer :: k, o, mp, i, nv
mp = 3; if (present(min_periods)) mp = min_periods
others = pack([(i, i=1, size(x, 2))], [(.not. any(factors == i), i=1, size(x, 2))])
allocate (slopes(size(factors), size(others)), correlations(size(factors), size(others)))
slopes = nan()
correlations = nan()
w = sign_observation_weights(size(x, 1), span)*merge(1.0_dp, 0.0_dp, is_finite(y))
sel = x(:, factors)
allocate (valid(size(x, 1)))
do o = 1, size(others)
   vals = x(:, others(o))
   st = compute_wls_hac_statistics(sel, vals, w, 0, mp)
   if (st%status == 'ok') slopes(:, o) = st%coefficients(2:)
   do i = 1, size(x, 1)
      valid(i) = all(is_finite(sel(i, :))) .and. is_finite(vals(i)) .and. w(i) > 0.0_dp
   end do
   nv = count(valid)
   if (nv >= max(3, mp)) then
      do k = 1, size(factors)
         correlations(k, o) = weighted_correlation(pack(sel(:, k), valid), pack(vals, valid), pack(w, valid))
      end do
   end if
end do
end subroutine competitor_geometry

subroutine compute_expert_prior_bounds(x, y, selections, raw_prior, effective_prior, lower, upper, records, &
   span, n_std, hac_lags, min_periods, manual_prior, budget, signs, scope_named, named)
! _compute_expert_prior_bounds: for each response and each factor of its selection (N x K indices),
! a floor max(0, |prior| - slack) on the side of the OLS prior, with slack n_std * HAC standard
! error or, with a declared budget row, sum over competitors of the budget times the (sign-aware)
! competitor slope. Cells keep no bound when the prior is manual, zero / undefined, or overridden
! by a hard constraint, or (scope_named) when the selection was automatic
real(dp), intent(in) :: x(:, :), y(:, :), raw_prior(:, :), effective_prior(:, :)
integer, intent(in) :: selections(:, :)
real(dp), allocatable, intent(out) :: lower(:, :), upper(:, :)
type(bound_record_t), allocatable, intent(out) :: records(:)
real(dp), intent(in), optional :: span, n_std, manual_prior(:, :), budget(:, :), signs(:, :)
integer, intent(in), optional :: hac_lags, min_periods
logical, intent(in), optional :: scope_named, named(:)
type(bound_record_t) :: row
type(wls_hac_t) :: st
integer, allocatable :: factors(:), others(:)
real(dp), allocatable :: g_slopes(:, :), g_corr(:, :), dec(:), sg(:, :), wts(:)
integer :: i, kk, f, hl, mp, o, best
logical :: have_stats, have_geometry, declared, sn
real(dp) :: target, slack, weight, sgn, flr, bestc, nstd
hl = 0; if (present(hac_lags)) hl = hac_lags
mp = 3; if (present(min_periods)) mp = min_periods
sn = .false.; if (present(scope_named)) sn = scope_named
nstd = nan(); if (present(n_std)) nstd = n_std       ! (an absent optional must not be referenced)
allocate (lower(size(y, 2), size(x, 2)), upper(size(y, 2), size(x, 2)), records(0))
lower = nan()
upper = nan()
allocate (sg(size(y, 2), size(x, 2)))
sg = nan()
if (present(signs)) sg = signs
do i = 1, size(y, 2)
   factors = pack(selections(i, :), selections(i, :) > 0)
   if (size(factors) == 0) cycle
   declared = .false.
   if (present(budget)) then
      if (any(.not. is_nan(budget(i, :)))) then
         declared = .true.
         dec = merge(0.0_dp, budget(i, :), is_nan(budget(i, :)))
      end if
   end if
   have_stats = .false.
   have_geometry = .false.
   do kk = 1, size(factors)
      f = factors(kk)
      target = raw_prior(i, f)
      row = bound_record_t(asset=i, factor=f, reference_beta=target, se_hac=nan(), floor=nan(), &
         direction=merge(sign(1.0_dp, target), 0.0_dp, target /= 0.0_dp .and. is_finite(target)), &
         n_std=nstd, hac_lags=hl, slack=nan(), competitor=0, &
         competitor_slope=nan(), competitor_correlation=nan(), implied_budget=nan(), observations=nan(), &
         effective_n=nan(), calendar_gaps=nan())
      if (is_nan(target)) row%direction = nan()
      if (sn .and. present(named)) then
         if (.not. named(i)) then
            row%status = 'automatic_selection_not_floored'
            records = [records, row]
            cycle
         end if
      end if
      if (present(manual_prior)) then
         if (.not. is_nan(manual_prior(i, f))) then
            row%status = 'manual_prior_remains_soft'
            records = [records, row]
            cycle
         end if
      end if
      if (.not. is_finite(target) .or. target == 0.0_dp) then
         row%status = 'undefined_or_zero_OLS_prior'
      else if (effective_prior(i, f) == 0.0_dp) then
         row%status = 'hard_constraint_has_precedence'
      else if (.not. declared .and. .not. present(n_std)) then
         row%status = 'no_exposure_budget'
      else
         if (.not. have_stats) then
            wts = sign_observation_weights(size(x, 1), span)
            st = compute_wls_hac_statistics(x(:, factors), y(:, i), wts, hl, mp)
            have_stats = .true.
         end if
         row%reference_beta = st%coefficients(1 + kk)
         row%se_hac = st%standard_error(1 + kk)
         row%observations = st%observations
         row%effective_n = st%effective_n
         row%calendar_gaps = st%calendar_gaps
         row%status = st%status
         if (row%status == 'ok') then
            if (.not. (abs(row%reference_beta - target) <= 1.0e-10_dp + 1.0e-8_dp*abs(target))) &
               call fl_error('Expert OLS prior and bound regression disagree')
            if (.not. have_geometry) then
               call competitor_geometry(x, y(:, i), factors, others, g_slopes, g_corr, span, mp)
               have_geometry = .true.
            end if
            sgn = sign(1.0_dp, target)
            if (declared) then
               slack = 0.0_dp
               do o = 1, size(others)
                  if (dec(others(o)) == 0.0_dp) cycle
                  if (sg(i, others(o)) == 0.0_dp) cycle
                  if (.not. is_finite(g_slopes(kk, o))) then
                     slack = nan()
                     exit
                  end if
                  if (is_nan(sg(i, others(o)))) then
                     weight = abs(g_slopes(kk, o))
                  else
                     weight = max(sgn*g_slopes(kk, o)*sg(i, others(o)), 0.0_dp)
                  end if
                  slack = slack + weight*dec(others(o))
               end do
               row%slack_source = 'budget'
            else
               slack = n_std*row%se_hac
               row%slack_source = 'n_std'
            end if
            row%slack = slack
            ! the competitor most correlated with the factor among the permitted ones
            best = 0
            bestc = -1.0_dp
            do o = 1, size(others)
               if (sg(i, others(o)) == 0.0_dp .or. .not. is_finite(g_corr(kk, o))) cycle
               if (abs(g_corr(kk, o)) > bestc) then
                  bestc = abs(g_corr(kk, o))
                  best = o
               end if
            end do
            if (best > 0) then
               row%competitor = others(best)
               row%competitor_slope = g_slopes(kk, best)
               row%competitor_correlation = g_corr(kk, best)
               if (is_finite(g_slopes(kk, best)) .and. g_slopes(kk, best) /= 0.0_dp) &
                  row%implied_budget = slack/abs(g_slopes(kk, best))
            end if
            if (.not. is_finite(slack)) then
               row%status = 'budget_slope_undefined'
            else
               flr = max(0.0_dp, abs(target) - slack)
               row%floor = flr
               row%imposed = flr > 0.0_dp
               if (flr > 0.0_dp) then
                  row%status = 'imposed'
                  if (target > 0.0_dp) then
                     lower(i, f) = flr
                  else
                     upper(i, f) = -flr
                  end if
               else
                  row%status = 'zero_floor'
               end if
            end if
         end if
      end if
      records = [records, row]
   end do
end do
end subroutine compute_expert_prior_bounds

function sorted_unique(v) result(u)
integer, intent(in) :: v(:)
integer, allocatable :: u(:)
integer :: i, j, tmp
allocate (u(0))
do i = 1, size(v)
   if (.not. any(u == v(i))) u = [u, v(i)]
end do
do i = 2, size(u)
   tmp = u(i)
   j = i - 1
   do while (j >= 1)
      if (u(j) <= tmp) exit
      u(j + 1) = u(j)
      j = j - 1
   end do
   u(j + 1) = tmp
end do
end function sorted_unique

end module fl_priors
