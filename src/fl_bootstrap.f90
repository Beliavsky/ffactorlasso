! Fortran translation of factorlasso by Artur Sepp, MIT License.
! linear_model/_nowcast.py and linear_model/_bootstrap.py:
!   nowcast                 causal nowcast X_target beta + stat_alpha with stat_alpha the terminal
!                           (EWMA or uniform) mean of the fit-time residuals y - X beta
!   bootstrap_factor_betas  full-estimator dependent wild bootstrap: residuals of the baseline fit,
!                           EWMA-centred, are multiplied by Bartlett-kernel-correlated Gaussian
!                           multipliers and the estimator is refitted per draw; intervals by the
!                           percentile or basic method
!   bartlett_kernel         utils/_hac.py
module fl_bootstrap
use fl_kinds, only: dp, nan, is_nan, is_finite, isclose, fl_error, pi
use fl_linalg, only: sym_eig
use fl_solver_common, only: compute_solver_weights, validate_span
use fl_ewm, only: compute_ewm
use fl_estimator
implicit none
private
public :: nowcast_result_t, nowcast, bartlett_kernel, bootstrap_result_t, bootstrap_factor_betas, &
   bootstrap_intervals, bootstrap_portfolio_intervals, quantile_linear

type :: nowcast_result_t
   ! LassoNowcastResult (diagnostics as arrays per response)
   real(dp), allocatable :: prediction(:, :), factor_component(:, :), target_factors(:, :), stat_alpha(:), &
      betas(:, :), residuals(:, :)
   integer, allocatable :: fit_start_row(:), n_response_obs_to_cutoff(:), n_obs_used(:), n_nonzero_betas(:)
   real(dp), allocatable :: effective_n_obs(:), alpha_const(:), ss_total(:), ss_res(:), r2(:)
   logical :: has_alpha_span = .false.
   real(dp) :: alpha_span = 0.0_dp
end type nowcast_result_t

type :: bootstrap_result_t
   ! FactorBootstrapResult: estimate (N x M), draws (B x N x M), per-draw fit audits, response
   ! support (observations, effective observations, residual std) and metadata
   real(dp), allocatable :: estimate(:, :), draws(:, :, :)
   integer, allocatable :: audit_clusters(:), prior_cells_changed(:), prior_selection_cells_changed(:), &
      sign_cells_changed(:), adaptive_cells_changed(:), block_weights_changed(:)
   logical, allocatable :: partition_changed(:)
   real(dp), allocatable :: support_observations(:), support_effective_observations(:), support_residual_std(:)
   integer :: n_draws = 0, seed = 0
   real(dp) :: bandwidth = 3.0_dp
   logical :: supplied_multipliers = .false.
end type bootstrap_result_t

contains

function nowcast(m, x, alpha_span, fit_dates, target_dates) result(r)
! LassoModel.nowcast: requires a demean=.true. fit with complete factor rows, a fully observed
! final response row and finite betas; x (K x M) holds complete target factor rows. When serial
! dates are given, they must be sorted and unique and every target date after the fit cutoff
type(lasso_model_t), intent(in) :: m
real(dp), intent(in) :: x(:, :)
real(dp), intent(in), optional :: alpha_span
integer, intent(in), optional :: fit_dates(:), target_dates(:)
type(nowcast_result_t) :: r
real(dp), allocatable :: w(:, :), lw(:, :), ws(:), wss(:), hist(:, :), e(:, :)
integer :: n, j, first, k
if (.not. m%fitted) call fl_error('Model not fitted. Call fit() first.')
if (.not. m%fit_demeaned) call fl_error('nowcast requires a model fitted with demean=True')
call validate_span(alpha_span, 'alpha_span')
if (.not. m%nowcast_factors_complete) call fl_error('nowcast requires complete fitted factor rows')
if (.not. m%nowcast_final_response_complete) call fl_error('nowcast requires a fully observed final response row')
if (any(.not. is_finite(m%coef))) call fl_error('nowcast requires finite fitted betas')
if (any(.not. is_finite(m%nowcast_residuals) .and. .not. is_nan(m%nowcast_residuals))) &
   call fl_error('nowcast residual history cannot contain infinite values')
if (any(.not. is_finite(m%nowcast_residuals(size(m%nowcast_residuals, 1), :)))) &
   call fl_error('nowcast requires finite terminal residuals')
if (size(x, 1) == 0) call fl_error('x must contain at least one target factor row')
if (size(x, 2) /= size(m%coef, 2)) call fl_error('x columns must exactly match fitted factor columns')
if (present(fit_dates) .and. present(target_dates)) then
   if (size(fit_dates) /= size(m%nowcast_residuals, 1)) call fl_error('fit_dates must label the fitted rows')
   do k = 2, size(fit_dates)
      if (fit_dates(k) <= fit_dates(k - 1)) call fl_error('fitted dates must be sorted and unique')
   end do
   do k = 2, size(target_dates)
      if (target_dates(k) <= target_dates(k - 1)) call fl_error('x dates must be sorted and unique')
   end do
   if (any(target_dates <= fit_dates(size(fit_dates)))) &
      call fl_error('every x target date must be strictly after the fit cutoff')
end if
if (any(.not. is_finite(x))) call fl_error('x target factor values must all be finite')
n = size(m%coef, 1)
r%betas = m%coef
r%residuals = m%nowcast_residuals
r%target_factors = x
r%has_alpha_span = present(alpha_span) .or. m%has_effective_span
if (present(alpha_span)) then
   r%alpha_span = alpha_span
else if (m%has_effective_span) then
   r%alpha_span = m%effective_span
end if
allocate (r%stat_alpha(n), r%fit_start_row(n))
do j = 1, n
   first = findloc(.not. is_nan(r%residuals(:, j)), .true., dim=1)
   r%fit_start_row(j) = first
   if (.not. r%has_alpha_span) then
      r%stat_alpha(j) = sum(r%residuals(:, j), mask=.not. is_nan(r%residuals(:, j)))/ &
         count(.not. is_nan(r%residuals(:, j)))
   else
      hist = reshape(r%residuals(first:, j), [size(r%residuals, 1) - first + 1, 1])
      e = compute_ewm(hist, r%alpha_span)
      r%stat_alpha(j) = e(size(e, 1), 1)
   end if
end do
r%factor_component = matmul(x, transpose(m%coef))
r%prediction = r%factor_component + spread(r%stat_alpha, 1, size(x, 1))
if (m%has_effective_span) then
   w = compute_solver_weights(size(m%valid_mask, 1), n, m%valid_mask, m%effective_span)
else
   w = compute_solver_weights(size(m%valid_mask, 1), n, m%valid_mask)
end if
lw = w**2
ws = sum(lw, dim=1)
wss = sum(lw**2, dim=1)
allocate (r%effective_n_obs(n))
r%effective_n_obs = nan()
where (wss > 0.0_dp) r%effective_n_obs = ws**2/wss
r%n_response_obs_to_cutoff = count(.not. is_nan(r%residuals), dim=1)
r%n_obs_used = nint(sum(m%valid_mask, dim=1))
r%alpha_const = m%alpha_const
r%ss_total = m%estimation_result%ss_total
r%ss_res = m%estimation_result%ss_res
r%r2 = m%estimation_result%r2
r%n_nonzero_betas = count(.not. isclose(m%coef, 0.0_dp), dim=2)
end function nowcast

function bartlett_kernel(calendar, bandwidth) result(k)
! max(0, 1 - |t_i - t_j| / bandwidth) on a strictly increasing calendar
real(dp), intent(in) :: calendar(:), bandwidth
real(dp) :: k(size(calendar), size(calendar))
integer :: i
if (size(calendar) == 0 .or. any(.not. is_finite(calendar))) call fl_error('calendar must be a finite strictly increasing vector')
do i = 2, size(calendar)
   if (calendar(i) <= calendar(i - 1)) call fl_error('calendar must be a finite strictly increasing vector')
end do
if (.not. is_finite(bandwidth) .or. bandwidth <= 0.0_dp) call fl_error('bandwidth must be finite and positive in calendar units')
do i = 1, size(calendar)
   k(i, :) = max(0.0_dp, 1.0_dp - abs(calendar(i) - calendar)/bandwidth)
end do
end function bartlett_kernel

function partition_matrix(m, n) result(p)
logical :: p(n, n)
type(lasso_model_t), intent(in) :: m
integer, intent(in) :: n
integer :: i
if (.not. allocated(m%clusters)) then
   p = .false.
   do i = 1, n
      p(i, i) = .true.
   end do
else
   p = spread(m%clusters, 2, n) == spread(m%clusters, 1, n)
end if
end function partition_matrix

integer function changed(a, b) result(c)
! number of cells that differ (np.isclose rtol 1e-6, atol 1e-8, NaN equal); one side missing: 1
real(dp), allocatable, intent(in) :: a(:, :), b(:, :)
if (.not. allocated(a) .or. .not. allocated(b)) then
   c = merge(0, 1, allocated(a) .eqv. allocated(b))
   return
end if
if (any(shape(a) /= shape(b))) then
   c = max(size(a), size(b))
   return
end if
c = count(.not. (abs(a - b) <= 1.0e-8_dp + 1.0e-6_dp*abs(b) .or. (is_nan(a) .and. is_nan(b))))
end function changed

subroutine selected_prior(m, s)
! the cells selected by the OLS prior (|prior| > 1e-8); unallocated when the fit had no OLS prior
type(lasso_model_t), intent(in) :: m
real(dp), allocatable, intent(out) :: s(:, :)
if (allocated(m%ols_beta_prior)) s = merge(1.0_dp, 0.0_dp, abs(m%ols_beta_prior) > 1.0e-8_dp)
end subroutine selected_prior

function bootstrap_factor_betas(model, x, y, draws, seed, bandwidth, calendar, multipliers) result(r)
! bootstrap_factor_betas: draws (>= 20) refits of the full estimator on wild-bootstrap responses
! fitted + residual * innovation, innovations correlated across dates by the Bartlett kernel
! (supplied multipliers, draws x T, replace the Gaussian draws). Factor rows must be complete or
! wholly missing (with missing responses); every response needs at least max(warmup, 3) observations
type(lasso_model_t), intent(in) :: model
real(dp), intent(in) :: x(:, :), y(:, :)
integer, intent(in), optional :: draws, seed
real(dp), intent(in), optional :: bandwidth, calendar(:), multipliers(:, :)
type(bootstrap_result_t) :: r
type(lasso_model_t) :: baseline, fitb
real(dp), allocatable :: cal(:), kernel(:, :), innovations(:, :), ev(:), evec(:, :), root(:, :), z(:, :), &
   fitted(:, :), residual(:, :), w(:, :), mass(:), resp(:, :), x0(:, :), sel_base(:, :), sel_fit(:, :)
logical, allocatable :: valid(:, :), base_partition(:, :)
integer, allocatable :: counts(:)
integer :: nd, sd, t, n, i, j, b
real(dp) :: bw
nd = 2000; if (present(draws)) nd = draws
sd = 0; if (present(seed)) sd = seed
bw = 3.0_dp; if (present(bandwidth)) bw = bandwidth
if (nd < 20) call fl_error('draws must be an integer of at least 20')
if (sd < 0) call fl_error('seed must be a nonnegative integer')
t = size(y, 1)
n = size(y, 2)
if (size(x, 1) /= t) call fl_error('x and y indexes must match exactly')
if (any(.not. is_finite(x) .and. .not. is_nan(x)) .or. any(.not. is_finite(y) .and. .not. is_nan(y))) &
   call fl_error('x and y cannot contain infinity')
do i = 1, t
   if (any(is_nan(x(i, :))) .and. .not. all(is_nan(x(i, :)))) &
      call fl_error('factor rows must be complete or wholly missing with missing responses')
   if (all(is_nan(x(i, :))) .and. any(.not. is_nan(y(i, :)))) &
      call fl_error('factor rows must be complete or wholly missing with missing responses')
end do
valid = .not. is_nan(y)
counts = count(valid, dim=1)
if (any(counts < max(model%warmup_period, 3))) &
   call fl_error('every response needs at least warmup_period and three observations')
if (present(calendar)) then
   if (size(calendar) /= t) call fl_error('calendar length must match the panel')
   cal = calendar
else
   cal = [(real(i - 1, dp), i=1, t)]
end if
kernel = bartlett_kernel(cal, bw)
if (present(multipliers)) then
   if (any(shape(multipliers) /= [nd, t]) .or. any(.not. is_finite(multipliers))) &
      call fl_error('multipliers must be finite draws-by-dates')
   innovations = multipliers
else
   allocate (ev(t), evec(t, t))
   call sym_eig(kernel, ev, evec)
   root = evec*spread(sqrt(max(ev, 0.0_dp)), 1, t)
   z = standard_normals(nd, t, sd)
   innovations = matmul(z, transpose(root))
end if
baseline = model
call fit(baseline, x, y)
x0 = merge(0.0_dp, x, is_nan(x))
fitted = predict(baseline, x0)
residual = merge(y - fitted, 0.0_dp, valid)
if (model%has_span) then
   w = compute_solver_weights(t, n, merge(1.0_dp, 0.0_dp, valid), model%span)**2
else
   w = compute_solver_weights(t, n, merge(1.0_dp, 0.0_dp, valid))**2
end if
mass = sum(w, dim=1)
if (any(mass <= 0.0_dp)) call fl_error('every response needs positive observation weight')
residual = residual - spread(sum(w*residual, dim=1)/mass, 1, t)
residual = merge(residual, 0.0_dp, valid)
r%support_observations = real(counts, dp)
r%support_effective_observations = mass**2/sum(w**2, dim=1)
r%support_residual_std = sqrt(sum(w*residual**2, dim=1)/mass)
allocate (r%draws(nd, n, size(x, 2)), r%audit_clusters(nd), r%partition_changed(nd), r%prior_cells_changed(nd), &
   r%prior_selection_cells_changed(nd), r%sign_cells_changed(nd), r%adaptive_cells_changed(nd), &
   r%block_weights_changed(nd))
base_partition = partition_matrix(baseline, n)
allocate (resp(t, n))
do b = 1, nd
   do j = 1, n
      resp(:, j) = merge(fitted(:, j) + residual(:, j)*innovations(b, :), nan(), valid(:, j))
   end do
   fitb = model
   call fit(fitb, x, resp)
   if (any(.not. is_finite(fitb%coef))) call fl_error('bootstrap refit produced nonfinite coefficients')
   r%draws(b, :, :) = fitb%coef
   r%audit_clusters(b) = 0
   if (allocated(fitb%clusters)) r%audit_clusters(b) = count_distinct(fitb%clusters)
   r%partition_changed(b) = any(partition_matrix(fitb, n) .neqv. base_partition)
   r%prior_cells_changed(b) = changed(baseline%effective_beta_prior, fitb%effective_beta_prior)
   call selected_prior(baseline, sel_base)
   call selected_prior(fitb, sel_fit)
   r%prior_selection_cells_changed(b) = changed(sel_base, sel_fit)
   r%sign_cells_changed(b) = changed(baseline%derived_signs, fitb%derived_signs)
   r%adaptive_cells_changed(b) = changed(baseline%sign_penalty_weights, fitb%sign_penalty_weights)
   r%block_weights_changed(b) = changed(baseline%sign_block_weights, fitb%sign_block_weights)
end do
r%estimate = baseline%coef
r%n_draws = nd
r%seed = sd
r%bandwidth = bw
r%supplied_multipliers = present(multipliers)
end function bootstrap_factor_betas

integer function count_distinct(v) result(c)
integer, intent(in) :: v(:)
integer :: i
c = 0
do i = 1, size(v)
   if (findloc(v(1:i), v(i), dim=1) == i) c = c + 1
end do
end function count_distinct

function standard_normals(nr, nc, seed) result(z)
! Gaussian draws (Box-Muller on the intrinsic generator seeded from seed); the Python uses
! numpy.random.default_rng(seed), whose draws are not reproduced
integer, intent(in) :: nr, nc, seed
real(dp) :: z(nr, nc)
real(dp), allocatable :: u1(:, :), u2(:, :)
integer, allocatable :: s(:)
integer :: n, i
call random_seed(size=n)
allocate (s(n), u1(nr, nc), u2(nr, nc))
s = [(seed*7919 + 104729*i + 1, i=1, n)]
call random_seed(put=s)
call random_number(u1)
call random_number(u2)
z = sqrt(-2.0_dp*log(1.0_dp - u1))*cos(2.0_dp*pi*u2)
end function standard_normals

real(dp) function quantile_linear(v, q) result(qv)
! np.quantile with the default linear interpolation
real(dp), intent(in) :: v(:), q
real(dp) :: s(size(v)), h, tmp
integer :: i, j, lo
s = v
do i = 2, size(s)
   tmp = s(i)
   j = i - 1
   do while (j >= 1)
      if (s(j) <= tmp) exit
      s(j + 1) = s(j)
      j = j - 1
   end do
   s(j + 1) = tmp
end do
h = (size(s) - 1)*q
lo = int(floor(h))
if (lo >= size(s) - 1) then
   qv = s(size(s))
else
   qv = s(lo + 1) + (h - lo)*(s(lo + 2) - s(lo + 1))
end if
end function quantile_linear

subroutine summary(draws, estimate, confidence, method, table)
! columns: estimate, lower, upper, bootstrap_mean, bootstrap_bias, near_zero_frequency
real(dp), intent(in) :: draws(:, :), estimate(:)
real(dp), intent(in), optional :: confidence
character(len=*), intent(in), optional :: method
real(dp), allocatable, intent(out) :: table(:, :)
real(dp) :: conf, tail, lo, hi
character(len=16) :: meth
integer :: k
conf = 0.95_dp; if (present(confidence)) conf = confidence
meth = 'percentile'; if (present(method)) meth = method
if (.not. (conf > 0.0_dp .and. conf < 1.0_dp)) call fl_error('confidence must be between zero and one')
if (meth /= 'percentile' .and. meth /= 'basic') call fl_error("method must be 'percentile' or 'basic'")
tail = (1.0_dp - conf)/2.0_dp
allocate (table(size(estimate), 6))
do k = 1, size(estimate)
   lo = quantile_linear(draws(:, k), tail)
   hi = quantile_linear(draws(:, k), 1.0_dp - tail)
   if (meth == 'basic') then
      table(k, 2) = 2*estimate(k) - hi
      table(k, 3) = 2*estimate(k) - lo
   else
      table(k, 2) = lo
      table(k, 3) = hi
   end if
   table(k, 1) = estimate(k)
   table(k, 4) = sum(draws(:, k))/size(draws, 1)
   table(k, 5) = table(k, 4) - estimate(k)
   table(k, 6) = real(count(abs(draws(:, k)) <= 1.0e-7_dp), dp)/size(draws, 1)
end do
end subroutine summary

function bootstrap_intervals(r, confidence, method) result(table)
! FactorBootstrapResult.intervals: one row per (asset, factor) in row-major order (asset outer)
type(bootstrap_result_t), intent(in) :: r
real(dp), intent(in), optional :: confidence
character(len=*), intent(in), optional :: method
real(dp), allocatable :: table(:, :)
real(dp), allocatable :: d(:, :), est(:)
integer :: i, j, k, nd, n, m
nd = r%n_draws
n = size(r%estimate, 1)
m = size(r%estimate, 2)
allocate (d(nd, n*m), est(n*m))
k = 0
do i = 1, n
   do j = 1, m
      k = k + 1
      d(:, k) = r%draws(:, i, j)
      est(k) = r%estimate(i, j)
   end do
end do
call summary(d, est, confidence, method, table)
end function bootstrap_intervals

function bootstrap_portfolio_intervals(r, weights, confidence, method) result(table)
! FactorBootstrapResult.portfolio_intervals: intervals of the portfolio loadings w' beta per factor
type(bootstrap_result_t), intent(in) :: r
real(dp), intent(in) :: weights(:)
real(dp), intent(in), optional :: confidence
character(len=*), intent(in), optional :: method
real(dp), allocatable :: table(:, :)
real(dp), allocatable :: joint(:, :)
integer :: b
if (size(weights) /= size(r%estimate, 1) .or. any(.not. is_finite(weights))) &
   call fl_error('weights must identify every fitted asset exactly once and be finite')
allocate (joint(r%n_draws, size(r%estimate, 2)))
do b = 1, r%n_draws
   joint(b, :) = matmul(weights, r%draws(b, :, :))
end do
call summary(joint, matmul(weights, r%estimate), confidence, method, table)
end function bootstrap_portfolio_intervals

end module fl_bootstrap
