! Fortran translation of factorlasso by Artur Sepp, MIT License.
! linear_model/_test_inversion.py: confidence intervals for linear contrasts of the fitted loadings
! by inverting conditional Monte Carlo tests. Under the linear response model of the observed
! cells with a known (or working REML-AR(1)) covariance, the sufficient statistics of the nuisance
! parameters are held fixed and the response is redrawn on the residual sphere that matches the
! hypothesised contrast; the estimator is refitted on every draw and the p-value is the rank of the
! observed |estimate - candidate|. The intervals search a finite grid with expanding edges and
! bisect their endpoints; an estimated covariance requires a passing calibration of the rejection
! probability on independent synthetic panels (calibrate_inversion_tests).
! Observed cells are ordered by date, then asset (numpy.where); contrasts are N x M arrays; the
! Gaussian draws of numpy's default_rng(seed) are replayed when supplied as normals.
module fl_test_inversion
use fl_kinds, only: dp, nan, pos_inf, neg_inf, is_nan, is_finite, isclose, fl_error
use fl_linalg, only: sym_eig, svd_jacobi, cholesky_factor, qr_reduced, lstsq_min_norm
use fl_special, only: minimize_scalar_bounded, beta_ppf
use fl_estimator, only: lasso_model_t, fit
implicit none
private
public :: inversion_calibration_t, calibrate_inversion_tests, test_result_t, factor_test_inversion_t, &
   factor_test_inversion, inversion_test, inversion_summary_t, inversion_intervals

type :: inversion_calibration_t
   ! TestInversionCalibration: the calibrated rejection probability and, per case (increasing case
   ! id), covered, experiments, coverage, lower confidence bound, passed
   real(dp) :: confidence = 0.0_dp, rejection_probability = 0.0_dp
   integer, allocatable :: cases(:), covered(:), experiments(:)
   real(dp), allocatable :: coverage(:), lower_bound(:)
   logical, allocatable :: case_passed(:)
   logical :: passed = .false.
   integer :: draws = 0
end type inversion_calibration_t

type :: test_result_t
   real(dp) :: estimate = 0.0_dp, candidate = 0.0_dp, pvalue = 1.0_dp, pvalue_upper = 1.0_dp, accept_above = 0.0_dp
   integer :: draws = 0, draws_completed = 0
   logical :: pvalue_exact = .true., has_accept_above = .false., accepted = .false.
end type test_result_t

type :: cache_entry_t
   real(dp), allocatable :: contrast(:)
   real(dp) :: candidate = 0.0_dp, accept_above = 0.0_dp
   logical :: has_accept_above = .false.
   type(test_result_t) :: result
end type cache_entry_t

type :: factor_test_inversion_t
   type(lasso_model_t) :: model
   real(dp), allocatable :: x(:, :), y(:, :), chol(:, :), design(:, :), response(:), u(:, :), s(:), v(:, :), fit_mean(:), &
      residual(:), gamma(:), random(:, :), random_residual(:, :), estimate(:, :)
   integer, allocatable :: col_asset(:), col_factor(:), rows(:), assets(:)
   integer :: draws = 199, seed = 0, df = 0, refits = 0
   real(dp) :: rss = 0.0_dp
   logical :: known_shape = .false.
   ! working covariance metadata
   real(dp) :: rho = 0.0_dp, correlation_shrinkage = 0.0_dp, reml_objective = 0.0_dp
   real(dp), allocatable :: asset_scales(:), correlation(:, :)
   type(cache_entry_t), allocatable :: cache(:)
end type factor_test_inversion_t

type :: inversion_summary_t
   ! one row of the intervals table
   real(dp) :: estimate = 0.0_dp, lower = 0.0_dp, upper = 0.0_dp, confidence = 0.0_dp, rejection_probability = 0.0_dp, &
      lower_resolution = 0.0_dp, upper_resolution = 0.0_dp
   integer :: acceptance_regions = 0, candidates = 0
   character(len=24) :: status = ''
   type(test_result_t), allocatable :: audit(:)
end type inversion_summary_t

contains

! ======================================================================== calibration

function calibrate_inversion_tests(cal_case, cal_seed, cal_draws, cal_pvalue, val_case, val_seed, val_draws, val_pvalue, &
   confidence, minimum_validation, cal_accept_above, val_accept_above) result(r)
! calibrate_inversion_tests: the largest rejection probability a (a multiple of 1/(draws+1), at most
! 1 - confidence and the early-acceptance thresholds) whose calibration coverage reaches
! 1 - (1 - confidence)/2 in every case, then its validation coverage with Clopper-Pearson lower
! bounds at a Bonferroni 0.05 budget
integer, intent(in) :: cal_case(:), cal_seed(:), cal_draws(:), val_case(:), val_seed(:), val_draws(:)
real(dp), intent(in) :: cal_pvalue(:), val_pvalue(:)
real(dp), intent(in), optional :: confidence, cal_accept_above(:), val_accept_above(:)
integer, intent(in), optional :: minimum_validation
type(inversion_calibration_t) :: r
real(dp) :: conf, target, maximum, a, cover, tail
integer :: mv, d, k, j, nc, kk, i
real(dp), allocatable :: selected(:)
conf = 0.95_dp; if (present(confidence)) conf = confidence
mv = 1000; if (present(minimum_validation)) mv = minimum_validation
if (.not. (conf > 0.0_dp .and. conf < 1.0_dp) .or. mv < 20) call fl_error('Invalid confidence or minimum_validation')
call check_table(cal_case, cal_seed, cal_pvalue)
call check_table(val_case, val_seed, val_pvalue)
if (any([(any(val_seed == cal_seed(i)), i=1, size(cal_seed))])) call fl_error('Calibration and validation seeds must be disjoint')
r%cases = sorted_unique(cal_case)
if (size(r%cases) /= size(sorted_unique(val_case))) call fl_error('Calibration and validation must cover the same designs')
if (any(r%cases /= sorted_unique(val_case))) call fl_error('Calibration and validation must cover the same designs')
nc = size(r%cases)
do k = 1, nc
   if (count(val_case == r%cases(k)) < mv) call fl_error('Insufficient independent validation panels')
end do
d = cal_draws(1)
if (any(cal_draws /= d) .or. any(val_draws /= d) .or. d < 19) &
   call fl_error('Calibration and validation require the same Monte Carlo draw count')
target = 1.0_dp - (1.0_dp - conf)/2.0_dp
maximum = 1.0_dp - conf
if (present(cal_accept_above)) then
   if (any(.not. is_nan(cal_accept_above))) maximum = min(maximum, minval(cal_accept_above, mask=.not. is_nan(cal_accept_above)))
end if
if (present(val_accept_above)) then
   if (any(.not. is_nan(val_accept_above))) maximum = min(maximum, minval(val_accept_above, mask=.not. is_nan(val_accept_above)))
end if
allocate (selected(0))
do j = int(floor(maximum*(d + 1) + 1.0e-9_dp)), 1, -1
   a = real(j, dp)/(d + 1)
   if (a + 1.0e-12_dp < 1.0_dp/(d + 1)) cycle
   cover = huge(1.0_dp)
   do k = 1, nc
      cover = min(cover, real(count(cal_case == r%cases(k) .and. cal_pvalue > a + 1.0e-12_dp), dp)/ &
         count(cal_case == r%cases(k)))
   end do
   if (cover >= target) selected = [selected, a]
end do
if (size(selected) == 0) call fl_error('No nonzero test threshold passes calibration; inference unavailable')
r%rejection_probability = maxval(selected)
allocate (r%covered(nc), r%experiments(nc), r%coverage(nc), r%lower_bound(nc), r%case_passed(nc))
tail = 0.05_dp/nc
do k = 1, nc
   r%experiments(k) = count(val_case == r%cases(k))
   r%covered(k) = count(val_case == r%cases(k) .and. val_pvalue > r%rejection_probability + 1.0e-12_dp)
   r%coverage(k) = real(r%covered(k), dp)/r%experiments(k)
   kk = r%covered(k)
   if (kk == 0) then
      r%lower_bound(k) = 0.0_dp
   else
      r%lower_bound(k) = beta_ppf(tail, real(kk, dp), real(r%experiments(k) - kk + 1, dp))
   end if
   r%case_passed(k) = r%lower_bound(k) >= conf
end do
r%passed = all(r%case_passed)
r%confidence = conf
r%draws = d
contains
   subroutine check_table(cs, sd, pv)
   integer, intent(in) :: cs(:), sd(:)
   real(dp), intent(in) :: pv(:)
   integer :: p, q
   if (size(cs) == 0 .or. size(sd) /= size(cs) .or. size(pv) /= size(cs) .or. any(is_nan(pv)) .or. any(pv < 0.0_dp) .or. &
      any(pv > 1.0_dp)) call fl_error('Require unique case/seed and finite pvalues in [0, 1]')
   do p = 1, size(cs)
      do q = 1, p - 1
         if (cs(p) == cs(q) .and. sd(p) == sd(q)) call fl_error('Require unique case/seed and finite pvalues in [0, 1]')
      end do
   end do
   end subroutine check_table
end function calibrate_inversion_tests

function sorted_unique(v) result(u)
integer, intent(in) :: v(:)
integer, allocatable :: u(:)
integer :: i, j, t
u = v
do i = 2, size(u)
   t = u(i)
   j = i - 1
   do while (j >= 1)
      if (u(j) <= t) exit
      u(j + 1) = u(j)
      j = j - 1
   end do
   u(j + 1) = t
end do
j = 0
do i = 1, size(u)
   if (j > 0) then
      if (u(j) == u(i)) cycle
   end if
   j = j + 1
   u(j) = u(i)
end do
u = u(1:j)
end function sorted_unique

! ======================================================================== design and working covariance

integer function matrix_rank(a) result(rk)
! numpy.linalg.matrix_rank: singular values above max(s) * max(shape) * eps
real(dp), intent(in) :: a(:, :)
real(dp), allocatable :: u(:, :), s(:), v(:, :)
integer :: k
k = min(size(a, 1), size(a, 2))
if (k == 0) then
   rk = 0
   return
end if
if (size(a, 1) >= size(a, 2)) then
   allocate (u(size(a, 1), size(a, 2)), s(size(a, 2)), v(size(a, 2), size(a, 2)))
   call svd_jacobi(a, u, s, v)
else
   allocate (u(size(a, 2), size(a, 1)), s(size(a, 1)), v(size(a, 1), size(a, 1)))
   call svd_jacobi(transpose(a), u, s, v)
end if
rk = count(s > maxval(s)*max(size(a, 1), size(a, 2))*epsilon(1.0_dp))
end function matrix_rank

subroutine build_design(x, y, m, d, col_asset, col_factor, rows, assets)
! _design: per asset an intercept dummy and its factors not fixed at zero by the sign matrix, on the
! observed cells
real(dp), intent(in) :: x(:, :), y(:, :)
type(lasso_model_t), intent(in) :: m
real(dp), allocatable, intent(out) :: d(:, :)
integer, allocatable, intent(out) :: col_asset(:), col_factor(:), rows(:), assets(:)
logical, allocatable :: valid_x(:)
integer :: t, n, k, i, a, f, nobs, p, c
t = size(x, 1)
n = size(y, 2)
k = size(x, 2)
allocate (valid_x(t))
do i = 1, t
   valid_x(i) = all(is_finite(x(i, :)))
   if (.not. valid_x(i) .and. (any(is_finite(x(i, :))) .or. any(is_finite(y(i, :))))) &
      call fl_error('Factor rows must be complete or wholly missing with missing responses')
end do
nobs = count(is_finite(y))
allocate (rows(nobs), assets(nobs))
c = 0
do i = 1, t
   do a = 1, n
      if (is_finite(y(i, a))) then
         c = c + 1
         rows(c) = i
         assets(c) = a
      end if
   end do
end do
allocate (col_asset(0), col_factor(0))
do a = 1, n
   if (count(assets == a) < max(m%warmup_period, 0)) call fl_error('Insufficient response history')
   col_asset = [col_asset, a]
   col_factor = [col_factor, 0]
   do f = 1, k
      if (allocated(m%factors_beta_loading_signs)) then
         if (m%factors_beta_loading_signs(a, f) == 0.0_dp) cycle
      end if
      col_asset = [col_asset, a]
      col_factor = [col_factor, f]
   end do
end do
p = size(col_asset)
allocate (d(nobs, p))
d = 0.0_dp
do c = 1, nobs
   do f = 1, p
      if (col_asset(f) /= assets(c)) cycle
      if (col_factor(f) == 0) then
         d(c, f) = 1.0_dp
      else
         d(c, f) = x(rows(c), col_factor(f))
      end if
   end do
end do
end subroutine build_design

subroutine working_covariance(ti, x, y, d, calendar, cov)
! _working_covariance: per-asset residual scales of the unpenalised design, pairwise common-window
! residual correlations shrunk towards the identity (eigenvalues floored at 1e-3), and an AR(1)
! decay rho^|date gap| chosen by the restricted likelihood on [0, 0.85]
type(factor_test_inversion_t), intent(inout) :: ti
real(dp), intent(in) :: x(:, :), y(:, :), d(:, :), calendar(:)
real(dp), allocatable, intent(out) :: cov(:, :)
real(dp), allocatable :: resp(:), coef(:), resid(:), corr(:, :), dd(:, :), yy(:, :), e(:, :), b(:, :), ev(:), vec(:, :), &
   scale(:), cross(:, :), gaps(:, :), sub(:, :)
logical, allocatable :: mask(:), used(:)
integer, allocatable :: idx(:)
real(dp) :: variance, signal, r, xm, fm, var_
integer :: n, a, i, j, k, df, nobs, ncol, c
logical :: ok
n = size(y, 2)
nobs = size(ti%rows)
if (matrix_rank(d) /= size(d, 2)) call fl_error('Unidentified nuisance design')
resp = [(y(ti%rows(c), ti%assets(c)), c=1, nobs)]
coef = lstsq_min_norm(d, resp)
resid = resp - matmul(d, coef)
allocate (ti%asset_scales(n))
do a = 1, n
   idx = pack([(c, c=1, nobs)], ti%assets == a)
   df = size(idx) - matrix_rank(d(idx, :))
   if (df < 3) call fl_error('At least three unpenalized residual degrees of freedom per asset')
   var_ = dot_product(resid(idx), resid(idx))/df
   if (.not. is_finite(var_) .or. var_ <= 1.0e-20_dp) &
      call fl_error('Degenerate residual scale; provide an explicit covariance model')
   ti%asset_scales(a) = sqrt(var_)
end do
allocate (corr(n, n))
corr = 0.0_dp
do a = 1, n
   corr(a, a) = 1.0_dp
end do
variance = 0.0_dp
signal = 0.0_dp
do i = 1, n
   do j = 1, i - 1
      mask = is_finite(y(:, i)) .and. is_finite(y(:, j))
      allocate (used(size(x, 2)))
      do k = 1, size(x, 2)
         used(k) = any(ti%col_factor == k .and. (ti%col_asset == i .or. ti%col_asset == j))
      end do
      idx = pack([(k, k=1, size(x, 1))], mask)
      ncol = 1 + count(used)
      allocate (dd(size(idx), ncol))
      dd(:, 1) = 1.0_dp
      if (count(used) > 0) dd(:, 2:) = x(idx, pack([(k, k=1, size(x, 2))], used))
      yy = reshape([y(idx, i), y(idx, j)], [size(idx), 2])
      df = 0
      if (size(idx) > 0) df = size(idx) - matrix_rank(dd)
      if (df < 3) call fl_error('At least three common-window residual degrees of freedom per asset pair; '// &
         'otherwise supply a covariance model')
      allocate (b(ncol, 2))
      b(:, 1) = lstsq_min_norm(dd, yy(:, 1))
      b(:, 2) = lstsq_min_norm(dd, yy(:, 2))
      e = yy - matmul(dd, b)
      deallocate (b)
      r = pearson(e(:, 1), e(:, 2))
      if (.not. is_finite(r)) call fl_error('Degenerate common-window residual correlation')
      r = min(max(r, -1.0_dp), 1.0_dp)
      corr(i, j) = r
      corr(j, i) = r
      variance = variance + 2.0_dp*(1.0_dp - r*r)**2/max(df - 1, 1)
      signal = signal + 2.0_dp*r*r
      deallocate (dd, used)
   end do
end do
ti%correlation_shrinkage = min(0.5_dp, variance/max(signal, 1.0e-12_dp))
do i = 1, n
   do j = 1, n
      corr(i, j) = (1.0_dp - ti%correlation_shrinkage)*corr(i, j) + merge(ti%correlation_shrinkage, 0.0_dp, i == j)
   end do
end do
allocate (ev(n), vec(n, n))
call sym_eig(corr, ev, vec)
corr = matmul(vec*spread(max(ev, 1.0e-3_dp), 1, n), transpose(vec))
block
   real(dp) :: dg(n)
   do i = 1, n
      dg(i) = corr(i, i)
   end do
   corr = corr/sqrt(spread(dg, 2, n)*spread(dg, 1, n))
end block
ti%correlation = corr
scale = ti%asset_scales(ti%assets)
allocate (cross(nobs, nobs), gaps(nobs, nobs))
do j = 1, nobs
   do i = 1, nobs
      cross(i, j) = corr(ti%assets(i), ti%assets(j))*scale(i)*scale(j)
      gaps(i, j) = abs(calendar(ti%rows(i)) - calendar(ti%rows(j)))
   end do
end do
df = nobs - size(d, 2)
call minimize_scalar_bounded(objective, 0.0_dp, 0.85_dp, xm, fm, ok, 1.0e-4_dp, 40)
if (.not. ok) call fl_error('Working covariance restricted-likelihood profile failed')
ti%rho = 0.0_dp
if (objective(xm) < objective(ti%rho)) ti%rho = xm
if (objective(0.85_dp) < objective(ti%rho)) ti%rho = 0.85_dp
ti%reml_objective = objective(ti%rho)
cov = cross*ti%rho**gaps
if (allocated(sub)) deallocate (sub)
contains
   real(dp) function objective(rho)
   real(dp), intent(in) :: rho
   real(dp), allocatable :: l(:, :), am(:, :), z(:), q(:, :), rr(:, :), ee(:)
   logical :: okc
   integer :: c2
   allocate (l(nobs, nobs))
   call cholesky_factor(cross*rho**gaps, l, okc)
   if (.not. okc) call fl_error('working covariance is not positive definite')
   am = forward_solve(l, d)
   z = reshape(forward_solve(l, reshape(resp, [nobs, 1])), [nobs])
   allocate (q(nobs, size(d, 2)), rr(size(d, 2), size(d, 2)))
   call qr_reduced(am, q, rr)
   ee = z - matmul(q, matmul(transpose(q), z))
   objective = 0.0_dp
   do c2 = 1, nobs
      objective = objective + 2.0_dp*log(l(c2, c2))
   end do
   do c2 = 1, size(d, 2)
      objective = objective + 2.0_dp*log(abs(rr(c2, c2)))
   end do
   objective = objective + df*log(dot_product(ee, ee)/df)
   end function objective
end subroutine working_covariance

real(dp) function pearson(a, b)
! numpy.corrcoef of two vectors (NaN for a constant vector)
real(dp), intent(in) :: a(:), b(:)
real(dp) :: ma, mb, saa, sbb
ma = sum(a)/size(a)
mb = sum(b)/size(b)
saa = sum((a - ma)**2)
sbb = sum((b - mb)**2)
pearson = nan()
if (saa > 0.0_dp .and. sbb > 0.0_dp) pearson = sum((a - ma)*(b - mb))/sqrt(saa*sbb)
end function pearson

function forward_solve(l, b) result(x)
real(dp), intent(in) :: l(:, :), b(:, :)
real(dp) :: x(size(b, 1), size(b, 2))
integer :: i, k
do k = 1, size(b, 2)
   do i = 1, size(b, 1)
      x(i, k) = (b(i, k) - dot_product(l(i, 1:i - 1), x(1:i - 1, k)))/l(i, i)
   end do
end do
end function forward_solve

! ======================================================================== the test inversion object

function factor_test_inversion(model, x, y, covariance, draws, seed, calendar, normals) result(ti)
! FactorTestInversion(model, x, y): the whitened design and response of the observed cells, their
! SVD, the residual sphere and the Gaussian directions, and the point estimate of the model
type(lasso_model_t), intent(in) :: model
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), intent(in), optional :: covariance(:, :), calendar(:), normals(:, :)
integer, intent(in), optional :: draws, seed
type(factor_test_inversion_t) :: ti
real(dp), allocatable :: d(:, :), cal(:), cov(:, :), resp(:), u1(:, :), u2(:, :)
type(lasso_model_t) :: est
integer, allocatable :: sd(:)
integer :: i, nobs, p, ns
logical :: ok
ti%draws = 199; if (present(draws)) ti%draws = draws
ti%seed = 0; if (present(seed)) ti%seed = seed
if (ti%draws < 19 .or. ti%seed < 0) call fl_error('Require draws >= 19 and a nonnegative integer seed')
if (size(x, 1) /= size(y, 1) .or. size(x) == 0 .or. size(y) == 0) call fl_error('x and y indexes must match')
if (any(.not. is_finite(x) .and. .not. is_nan(x)) .or. any(.not. is_finite(y) .and. .not. is_nan(y))) &
   call fl_error('Require finite-or-missing frames with unique ordered labels')
ti%model = model
ti%model%fitted = .false.
ti%x = x
ti%y = y
call build_design(x, y, model, d, ti%col_asset, ti%col_factor, ti%rows, ti%assets)
if (present(calendar)) then
   cal = calendar
else
   cal = [(real(i - 1, dp), i=1, size(x, 1))]
end if
if (size(cal) /= size(x, 1) .or. any(.not. is_finite(cal)) .or. any(abs(cal - anint(cal)) > 1.0e-8_dp)) &
   call fl_error('calendar requires strictly increasing integer native dates')
if (any(cal(2:) - cal(:size(cal) - 1) <= 0.0_dp)) call fl_error('calendar requires strictly increasing integer native dates')
nobs = size(ti%rows)
p = size(d, 2)
ti%known_shape = present(covariance)
if (present(covariance)) then
   cov = covariance
else
   call working_covariance(ti, x, y, d, cal, cov)
end if
if (any(shape(cov) /= [nobs, nobs]) .or. any(.not. is_finite(cov))) &
   call fl_error('covariance must be finite symmetric on observed cells')
if (any(abs(cov - transpose(cov)) > 1.0e-14_dp + 1.0e-10_dp*abs(transpose(cov)))) &
   call fl_error('covariance must be finite symmetric on observed cells')
allocate (ti%chol(nobs, nobs))
call cholesky_factor(cov, ti%chol, ok)
if (.not. ok) call fl_error('covariance must be positive definite')
ti%design = forward_solve(ti%chol, d)
resp = [(y(ti%rows(i), ti%assets(i)), i=1, nobs)]
ti%response = reshape(forward_solve(ti%chol, reshape(resp, [nobs, 1])), [nobs])
allocate (ti%u(nobs, p), ti%s(p), ti%v(p, p))
call svd_jacobi(ti%design, ti%u, ti%s, ti%v)
if (minval(ti%s) <= maxval(ti%s)*1.0e-10_dp .or. nobs - p < 3) &
   call fl_error('Unidentified nuisance design or inadequate residual degrees of freedom')
ti%fit_mean = matmul(ti%u, matmul(transpose(ti%u), ti%response))
ti%residual = ti%response - ti%fit_mean
ti%df = nobs - p
ti%rss = dot_product(ti%residual, ti%residual)
if (ti%rss <= 1.0e-20_dp) call fl_error('Degenerate residual sphere')
ti%gamma = matmul(ti%v, matmul(transpose(ti%u), ti%response)/ti%s)
if (present(normals)) then
   if (any(shape(normals) /= [ti%draws, nobs])) call fl_error('normals must be draws x observed cells')
   ti%random = normals
else
   call random_seed(size=ns)
   allocate (sd(ns), u1(ti%draws, nobs), u2(ti%draws, nobs))
   sd = [(ti%seed*7919 + 104729*i + 1, i=1, ns)]
   call random_seed(put=sd)
   call random_number(u1)
   call random_number(u2)
   ti%random = sqrt(-2.0_dp*log(1.0_dp - u1))*cos(8.0_dp*atan(1.0_dp)*u2)
end if
ti%random_residual = ti%random - matmul(matmul(ti%random, ti%u), transpose(ti%u))
est = ti%model
call fit(est, x, y)
ti%estimate = est%coef
ti%refits = 0
allocate (ti%cache(0))
end function factor_test_inversion

subroutine geometry(ti, contrast, c, scale, direction, nuisance, directions, point)
! _geometry: the contrast on the design columns, its whitened direction, the nuisance mean and the
! normalised random directions of the conditional sphere
type(factor_test_inversion_t), intent(in) :: ti
real(dp), intent(in) :: contrast(:, :)
real(dp), allocatable, intent(out) :: c(:), direction(:), nuisance(:), directions(:, :)
real(dp), intent(out) :: scale, point
real(dp), allocatable :: z(:), proj(:)
integer :: k, b
if (any(shape(contrast) /= shape(ti%estimate)) .or. any(.not. is_finite(contrast))) &
   call fl_error('contrast must be a finite asset-by-factor frame in exact label order')
allocate (c(size(ti%col_asset)))
do k = 1, size(c)
   if (ti%col_factor(k) == 0) then
      c(k) = 0.0_dp
   else
      c(k) = contrast(ti%col_asset(k), ti%col_factor(k))
   end if
end do
if (all(c == 0.0_dp)) call fl_error('Contrast is fixed by specification or identically zero')
z = matmul(transpose(ti%v), c)/ti%s
scale = sqrt(sum(z**2))
direction = matmul(ti%u, z/scale)
nuisance = ti%fit_mean - direction*dot_product(direction, ti%response)
proj = matmul(ti%random, direction)
directions = ti%random_residual + spread(proj, 2, size(direction))*spread(direction, 1, size(proj))
do b = 1, size(directions, 1)
   directions(b, :) = directions(b, :)/sqrt(sum(directions(b, :)**2))
end do
point = sum(contrast*ti%estimate)
end subroutine geometry

function inversion_test(ti, contrast, candidate, accept_above) result(res)
! FactorTestInversion.test: the conditional Monte Carlo p-value of the contrast value candidate
! (draws stop early once the p-value exceeds accept_above)
type(factor_test_inversion_t), intent(inout) :: ti
real(dp), intent(in) :: contrast(:, :), candidate
real(dp), intent(in), optional :: accept_above
type(test_result_t) :: res
real(dp), allocatable :: c(:), direction(:), nuisance(:), directions(:, :), center(:), sample(:), yv(:, :)
type(lasso_model_t) :: refit
real(dp) :: scale, point, observed, radius, simulated
integer :: b, exceed, completed, k, i
if (.not. is_finite(candidate)) call fl_error('candidate must be finite')
if (present(accept_above)) then
   if (.not. (accept_above > 0.0_dp .and. accept_above < 1.0_dp)) call fl_error('candidate must be finite')
end if
call geometry(ti, contrast, c, scale, direction, nuisance, directions, point)
do k = 1, size(ti%cache)
   if (ti%cache(k)%candidate /= candidate .or. (ti%cache(k)%has_accept_above .neqv. present(accept_above))) cycle
   if (present(accept_above)) then
      if (ti%cache(k)%accept_above /= accept_above) cycle
   end if
   if (all(ti%cache(k)%contrast == reshape(contrast, [size(contrast)]))) then
      res = ti%cache(k)%result
      return
   end if
end do
res%estimate = point
res%candidate = candidate
res%has_accept_above = present(accept_above)
if (present(accept_above)) res%accept_above = accept_above
observed = abs(point - candidate)
if (observed <= 1.0e-14_dp) then
   res%pvalue = 1.0_dp
   res%draws = 0
   res%pvalue_upper = 1.0_dp
   res%pvalue_exact = .true.
   res%draws_completed = 0
else
   radius = sqrt(ti%rss + ((dot_product(c, ti%gamma) - candidate)/scale)**2)
   center = nuisance + direction*(candidate/scale)
   exceed = 0
   completed = 0
   do b = 1, ti%draws
      sample = matmul(ti%chol, directions(b, :)*radius + center)
      yv = ti%y
      do i = 1, size(ti%rows)
         yv(ti%rows(i), ti%assets(i)) = sample(i)
      end do
      refit = ti%model
      call fit(refit, ti%x, yv)
      simulated = sum(contrast*refit%coef)
      if (.not. is_finite(simulated)) call fl_error('Nonfinite conditional FCGL statistic')
      if (abs(simulated - candidate) >= observed - 1.0e-10_dp*max(1.0_dp, observed)) exceed = exceed + 1
      ti%refits = ti%refits + 1
      completed = b
      if (present(accept_above)) then
         if (real(1 + exceed, dp)/(ti%draws + 1) > accept_above + 1.0e-12_dp) exit
      end if
   end do
   res%pvalue = real(1 + exceed, dp)/(ti%draws + 1)
   res%draws = ti%draws
   res%pvalue_upper = real(1 + exceed + ti%draws - completed, dp)/(ti%draws + 1)
   res%pvalue_exact = completed == ti%draws
   res%draws_completed = completed
end if
ti%cache = [ti%cache, cache_entry_t(reshape(contrast, [size(contrast)]), candidate, res%accept_above, &
   res%has_accept_above, res)]
end function inversion_test

function inversion_intervals(ti, contrasts, confidence, calibration, grid_size, refinements, max_expansions) result(out)
! FactorTestInversion.intervals for contrasts (N x M x K): the accepted hull of a grid between edges
! expanded until two consecutive rejections, with endpoints bisected refinements times
type(factor_test_inversion_t), intent(inout) :: ti
real(dp), intent(in) :: contrasts(:, :, :)
real(dp), intent(in), optional :: confidence
type(inversion_calibration_t), intent(in), optional :: calibration
integer, intent(in), optional :: grid_size, refinements, max_expansions
type(inversion_summary_t), allocatable :: out(:)
real(dp), allocatable :: c(:), direction(:), nuisance(:), directions(:, :), vals(:), acc_vals(:), outs(:)
logical, allocatable :: acc(:)
type(test_result_t), allocatable :: tests(:)
real(dp) :: conf, alpha, scale, point, width, edge, edges(2), inside, outside, mid, bounds(2), res(2)
logical :: open_tails(2)
integer :: gs, rf, me, k, side, sgn, rejected, it, i, j, t
conf = 0.95_dp; if (present(confidence)) conf = confidence
gs = 13; if (present(grid_size)) gs = grid_size
rf = 6; if (present(refinements)) rf = refinements
me = 8; if (present(max_expansions)) me = max_expansions
if (size(contrasts, 3) == 0 .or. .not. (conf > 0.0_dp .and. conf < 1.0_dp) .or. gs < 5 .or. rf < 0 .or. me < 1) &
   call fl_error('Invalid inversion controls')
if (.not. present(calibration)) then
   if (.not. ti%known_shape) call fl_error('Estimated covariance requires passing independent calibration')
   alpha = 1.0_dp - conf
else
   if (.not. calibration%passed .or. .not. isclose(calibration%confidence, conf)) &
      call fl_error('Calibration did not pass or has different confidence')
   if (calibration%draws /= ti%draws) call fl_error('Draw count differs from the independently validated procedure')
   alpha = calibration%rejection_probability
end if
if (1.0_dp/(ti%draws + 1) > alpha + 1.0e-12_dp) call fl_error('Too few draws to resolve the calibrated rejection probability')
allocate (out(size(contrasts, 3)))
do k = 1, size(contrasts, 3)
   call geometry(ti, contrasts(:, :, k), c, scale, direction, nuisance, directions, point)
   width = max(3.0_dp*scale*sqrt(ti%rss/ti%df), 0.1_dp*abs(point), 1.0e-4_dp)
   allocate (vals(0), acc(0), tests(0))
   if (evaluate(point)) continue
   do side = 1, 2
      sgn = merge(-1, 1, side == 1)
      edge = point + sgn*width
      rejected = 0
      do it = 1, me
         if (evaluate(edge)) then
            rejected = 0
         else
            rejected = rejected + 1
         end if
         if (rejected >= 2) exit
         edge = point + 2.0_dp*(edge - point)
      end do
      edges(side) = edge
      open_tails(side) = rejected < 2
   end do
   do i = 0, gs - 1
      ! numpy.linspace: start + i * step, the last point set to stop
      mid = i*((edges(2) - edges(1))/(gs - 1)) + edges(1)
      if (i == gs - 1) mid = edges(2)
      if (evaluate(mid)) continue
   end do
   acc_vals = pack(vals, acc)
   call sort(acc_vals)
   do side = 1, 2
      if (open_tails(side)) then
         bounds(side) = merge(neg_inf(), pos_inf(), side == 1)
         res(side) = pos_inf()
         cycle
      end if
      if (side == 1) then
         inside = acc_vals(1)
         outs = pack(vals, .not. acc .and. vals < inside)
         outside = maxval(outs)
      else
         inside = acc_vals(size(acc_vals))
         outs = pack(vals, .not. acc .and. vals > inside)
         outside = minval(outs)
      end if
      do it = 1, rf
         mid = 0.5_dp*(inside + outside)
         if (evaluate(mid)) then
            inside = mid
         else
            outside = mid
         end if
      end do
      bounds(side) = outside
      res(side) = abs(inside - outside)
   end do
   ! acceptance regions along the sorted candidates
   block
      integer, allocatable :: order(:)
      order = [(i, i=1, size(vals))]
      do i = 2, size(order)
         t = order(i)
         j = i - 1
         do while (j >= 1)
            if (vals(order(j)) <= vals(t)) exit
            order(j + 1) = order(j)
            j = j - 1
         end do
         order(j + 1) = t
      end do
      out(k)%acceptance_regions = 0
      do i = 1, size(order)
         if (acc(order(i)) .and. (i == 1)) then
            out(k)%acceptance_regions = out(k)%acceptance_regions + 1
         else if (acc(order(i))) then
            if (.not. acc(order(i - 1))) out(k)%acceptance_regions = out(k)%acceptance_regions + 1
         end if
      end do
   end block
   out(k)%estimate = point
   out(k)%lower = bounds(1)
   out(k)%upper = bounds(2)
   out(k)%confidence = conf
   out(k)%rejection_probability = alpha
   out(k)%lower_resolution = res(1)
   out(k)%upper_resolution = res(2)
   out(k)%candidates = size(vals)
   out(k)%status = merge('Unbounded             ', 'Calibrated conditional', any(open_tails))
   out(k)%audit = tests
   deallocate (vals, acc, tests)
end do
contains
   logical function evaluate(value) result(accepted)
   real(dp), intent(in) :: value
   type(test_result_t) :: tr
   integer :: q
   do q = 1, size(vals)
      if (vals(q) == value) then
         accepted = acc(q)
         return
      end if
   end do
   tr = inversion_test(ti, contrasts(:, :, k), value, alpha)
   tr%accepted = tr%pvalue > alpha + 1.0e-12_dp
   vals = [vals, value]
   acc = [acc, tr%accepted]
   tests = [tests, tr]
   accepted = tr%accepted
   end function evaluate
   subroutine sort(a)
   real(dp), intent(inout) :: a(:)
   real(dp) :: tv
   integer :: p, q
   do p = 2, size(a)
      tv = a(p)
      q = p - 1
      do while (q >= 1)
         if (a(q) <= tv) exit
         a(q + 1) = a(q)
         q = q - 1
      end do
      a(q + 1) = tv
   end do
   end subroutine sort
end function inversion_intervals

end module fl_test_inversion
