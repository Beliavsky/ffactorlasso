! Fortran translation of factorlasso by Artur Sepp, MIT License.
! The inference package (inference/_validation, _geometry, _gaussian, _intervals, _quadratic,
! _mean, _joint_regression, _joint_hac, _covariance_moments, _scalar_capacity, _ar1) and the HAC
! utilities (utils/_hac.py):
!   linear HAC geometries of WLS coefficients and weighted means (h, Q, residual map) with their
!   statistics; the exact Gaussian studentised-pivot critical value; normal / bootstrap-t / joint
!   linear intervals; weighted chi-square quantiles (Imhof) and quadratic-form summaries; the joint
!   Gaussian region of WLS coefficients and variances; delta-method HAC intervals and calendar
!   aggregation; covariance moment calibration; Chernoff bounds of quadratic capacities; AR(1)
!   shape-robust intervals.
module fl_inference
use fl_kinds, only: dp, pi, nan, pos_inf, neg_inf, is_nan, is_finite, fl_error
use fl_linalg, only: sym_eig, svd_jacobi, cholesky_factor, qr_reduced, logdet_spd, solve_spd, eye
use fl_special
use fl_wls, only: lag_covariance
implicit none
private
public :: bartlett_kernel, score_covariance, psd_root, linear_hac_geometry_t, make_geometry, &
   geometry_statistics, compute_wls_hac_geometry, gaussian_critical, gaussian_critical_value, pivot_tail, &
   linear_interval_t, linear_confidence_intervals, quadratic_cdf, gaussian_quadratic_quantile, &
   quadratic_summary_t, quadratic_confidence_summary, compute_weighted_mean_hac_geometry, &
   weighted_mean_hac_expectation, joint_region_t, joint_wls_gaussian_region, compute_hac_covariance, &
   aggregate_influence_calendar, delta_method_hac_intervals, calibrate_covariance_moments, &
   scalar_summary_t, quadratic_scalar_confidence_summary, positive_part_confidence_summary, ar1_interval_t, &
   compute_ar1_interval, ar_covariance, angular_log_density, quantile_lin

type :: linear_hac_geometry_t
   ! LinearHacGeometry: estimator h' y of target_contrast' beta, HAC variance form y' R' Q R y
   real(dp), allocatable :: design(:, :), linear(:), quadratic(:, :), residual_map(:, :), target_contrast(:)
end type linear_hac_geometry_t

type :: linear_interval_t
   real(dp), allocatable :: estimate(:), standard_error(:), lower(:), upper(:), critical_value(:)
   real(dp) :: confidence = 0.0_dp
   character(len=24) :: interval_method = '', scope = ''
   character(len=48) :: status = ''
end type linear_interval_t

type :: quadratic_summary_t
   real(dp) :: observed = 0.0_dp, noise = 0.0_dp, noise_adjusted = 0.0_dp, lower = 0.0_dp, upper = 0.0_dp, &
      confidence = 0.0_dp, error_norm_radius = 0.0_dp
   integer :: uncertainty_rank = 0
   character(len=48) :: interval_method = '', status = ''
end type quadratic_summary_t

type :: joint_region_t
   ! joint_wls_gaussian_region: (B x N x P) coefficients and bounds, (B x N) variances and bounds
   real(dp), allocatable :: coefficient_estimate(:, :, :), coefficient_lower(:, :, :), coefficient_upper(:, :, :), &
      variance_estimate(:, :), variance_lower(:, :), variance_upper(:, :), effective_n(:)
   integer, allocatable :: observations(:)
   real(dp) :: confidence = 0.0_dp, coefficient_critical = 0.0_dp, variance_tail_probability = 0.0_dp
end type joint_region_t

type :: scalar_summary_t
   real(dp), allocatable :: observed(:), lower(:), upper(:), noise_adjusted(:)
   real(dp) :: noise = 0.0_dp, confidence = 0.0_dp, error_covariance_trace = 0.0_dp, &
      error_covariance_squared_trace = 0.0_dp, largest_error_eigenvalue = 0.0_dp
   integer :: uncertainty_rank = 0
   character(len=40) :: interval_method = ''
end type scalar_summary_t

type :: ar1_interval_t
   real(dp), allocatable :: estimate(:), standard_error(:), lower(:), upper(:), critical_value(:), phi_centres(:), &
      phi_edges(:), cell_critical_values(:)
   logical, allocatable :: retained_cells(:, :)
   real(dp) :: alpha = 0.0_dp, delta = 0.0_dp, calibration_alpha = 0.0_dp
   logical :: adaptive = .false.
end type ar1_interval_t

contains

! ======================================================================== HAC utilities

function bartlett_kernel(calendar, bandwidth) result(k)
! max(0, 1 - |t_i - t_j| / bandwidth) on a finite strictly increasing calendar
real(dp), intent(in) :: calendar(:), bandwidth
real(dp) :: k(size(calendar), size(calendar))
integer :: i
if (size(calendar) == 0 .or. any(.not. is_finite(calendar))) &
   call fl_error('calendar must be a finite strictly increasing vector')
do i = 2, size(calendar)
   if (calendar(i) <= calendar(i - 1)) call fl_error('calendar must be a finite strictly increasing vector')
end do
if (.not. is_finite(bandwidth) .or. bandwidth <= 0.0_dp) call fl_error('bandwidth must be finite and positive in calendar units')
do i = 1, size(calendar)
   k(i, :) = max(0.0_dp, 1.0_dp - abs(calendar(i) - calendar)/bandwidth)
end do
end function bartlett_kernel

function score_covariance(scores, kernel) result(v)
! (S' K S + its transpose) / 2
real(dp), intent(in) :: scores(:, :), kernel(:, :)
real(dp) :: v(size(scores, 2), size(scores, 2))
v = matmul(transpose(scores), matmul(kernel, scores))
v = 0.5_dp*(v + transpose(v))
end function score_covariance

function arange(n) result(a)
integer, intent(in) :: n
real(dp) :: a(n)
integer :: i
a = [(real(i - 1, dp), i=1, n)]
end function arange

! ======================================================================== validation

subroutine psd_root(matrix, root, eig, tolerance)
! _psd_root: root (V sqrt(max(eig, 0))), eigenvalues (ascending) and the PSD tolerance of a finite
! symmetric positive semidefinite matrix (no repair)
real(dp), intent(in) :: matrix(:, :)
real(dp), allocatable, intent(out) :: root(:, :), eig(:)
real(dp), intent(out) :: tolerance
real(dp), allocatable :: v(:, :)
integer :: n, j
n = size(matrix, 1)
if (size(matrix, 2) /= n .or. any(.not. is_finite(matrix))) &
   call fl_error('matrix must be finite, symmetric and match the vector')
if (any(abs(matrix - transpose(matrix)) > 1.0e-12_dp*abs(transpose(matrix)))) &
   call fl_error('matrix must be finite, symmetric and match the vector')
allocate (eig(n), v(n, n), root(n, n))
call sym_eig(matrix, eig, v)
tolerance = 100.0_dp*epsilon(1.0_dp)*max(1, n)*maxval([abs(eig), 0.0_dp])
if (minval([eig, 0.0_dp]) < -tolerance) call fl_error('matrix must be positive semidefinite; no repair is performed')
do j = 1, n
   root(:, j) = v(:, j)*sqrt(max(eig(j), 0.0_dp))
end do
end subroutine psd_root

function symmetric_checked(matrix, n, name, positive_definite) result(value)
! _symmetric: a finite nonzero symmetric (PSD, or PD) n x n matrix, symmetrised
real(dp), intent(in) :: matrix(:, :)
integer, intent(in) :: n
character(len=*), intent(in) :: name
logical, intent(in), optional :: positive_definite
real(dp) :: value(n, n)
real(dp) :: scale, ev(n), l(n, n)
logical :: pd, ok
pd = .false.; if (present(positive_definite)) pd = positive_definite
if (any(shape(matrix) /= [n, n]) .or. any(.not. is_finite(matrix))) call fl_error(name//' must be a finite square matrix')
scale = maxval(abs(matrix))
if (scale == 0.0_dp .or. any(abs(matrix - transpose(matrix)) > 1.0e-12_dp*scale)) &
   call fl_error(name//' must be nonzero and symmetric')
value = 0.5_dp*(matrix + transpose(matrix))
if (pd) then
   call cholesky_factor(value, l, ok)
   if (.not. ok) call fl_error(name//' must be positive definite')
else
   call sym_eig(value, ev)
   if (ev(1) < -1.0e-10_dp*scale) call fl_error(name//' must be positive semidefinite')
end if
end function symmetric_checked

real(dp) function check_confidence(value) result(c)
real(dp), intent(in) :: value
if (.not. (value > 0.0_dp .and. value < 1.0_dp)) call fl_error('confidence must be strictly between zero and one')
c = value
end function check_confidence

subroutine validate_geometry(g)
! _validate_geometry: full-rank design with positive residual dimension, h estimating the target
! contrast, the residual map and Q annihilating the design, Q R = Q
type(linear_hac_geometry_t), intent(in) :: g
real(dp), allocatable :: d(:, :), u(:, :), s(:), v(:, :), q(:, :)
real(dp) :: tol, rnorm, qnorm
real(dp), allocatable :: scales(:)
integer :: n, p, j
n = size(g%design, 1)
p = size(g%design, 2)
if (min(n, p) == 0 .or. any(.not. is_finite(g%design))) call fl_error('design must be a nonempty finite matrix')
allocate (scales(p))
do j = 1, p
   scales(j) = sqrt(sum(g%design(:, j)**2))
end do
if (n <= p .or. any(scales == 0.0_dp)) call fl_error('design must have full rank and positive residual dimension')
d = g%design/spread(scales, 1, n)
allocate (u(n, p), s(p), v(p, p))
call svd_jacobi(d, u, s, v)
if (minval(s) <= maxval(s)*max(n, p)*epsilon(1.0_dp)) call fl_error('design must have full column rank')
if (size(g%linear) /= n .or. any(.not. is_finite(g%linear)) .or. all(g%linear == 0.0_dp)) &
   call fl_error('linear must be a nonzero finite observation vector')
if (size(g%target_contrast) /= p .or. any(.not. is_finite(g%target_contrast)) .or. all(g%target_contrast == 0.0_dp)) &
   call fl_error('target_contrast must be a nonzero finite coefficient vector')
if (any(shape(g%residual_map) /= [n, n]) .or. any(.not. is_finite(g%residual_map))) &
   call fl_error('residual_map must be a finite square observation matrix')
q = symmetric_checked(g%quadratic, n, 'quadratic')
tol = 1.0e-9_dp
if (any(abs(matmul(g%linear, d) - g%target_contrast/scales) > tol*sqrt(sum(g%linear**2)))) &
   call fl_error('linear does not estimate the declared target_contrast')
rnorm = max(sqrt(sum(g%residual_map**2)), tiny(1.0_dp))
qnorm = max(sqrt(sum(q**2)), tiny(1.0_dp))
if (sqrt(sum(matmul(g%residual_map, d)**2)) > tol*rnorm) call fl_error('residual_map must annihilate the declared mean design')
if (sqrt(sum(matmul(q, d)**2)) > tol*qnorm) call fl_error('quadratic must annihilate the declared mean design')
if (sqrt(sum((matmul(q, g%residual_map) - q)**2)) > tol*qnorm*max(1.0_dp, rnorm)) &
   call fl_error('residual_map must preserve the quadratic variance form')
end subroutine validate_geometry

function make_geometry(design, linear, quadratic, residual_map, target_contrast, validate) result(g)
! LinearHacGeometry(...): validated (unless validate = .false., the PriorHacGeometry of
! priors/_inference.py)
real(dp), intent(in) :: design(:, :), linear(:), quadratic(:, :), residual_map(:, :), target_contrast(:)
logical, intent(in), optional :: validate
type(linear_hac_geometry_t) :: g
logical :: val
val = .true.; if (present(validate)) val = validate
g%design = design
g%linear = linear
g%quadratic = 0.5_dp*(quadratic + transpose(quadratic))
g%residual_map = residual_map
g%target_contrast = target_contrast
if (val) call validate_geometry(g)
end function make_geometry

subroutine geometry_statistics(g, responses, estimate, standard_error)
! LinearHacGeometry.statistics: h' y and sqrt(r' Q r) with r = R y, per response row (N x T)
type(linear_hac_geometry_t), intent(in) :: g
real(dp), intent(in) :: responses(:, :)
real(dp), allocatable, intent(out) :: estimate(:), standard_error(:)
real(dp), allocatable :: resid(:, :)
integer :: i
if (size(responses, 2) /= size(g%design, 1) .or. size(responses, 1) == 0 .or. any(.not. is_finite(responses))) &
   call fl_error('responses must be finite with shape (T,) or (N, T); gaps are unsupported')
resid = matmul(responses, transpose(g%residual_map))
allocate (estimate(size(responses, 1)), standard_error(size(responses, 1)))
do i = 1, size(responses, 1)
   estimate(i) = dot_product(responses(i, :), g%linear)
   standard_error(i) = sqrt(max(dot_product(resid(i, :), matmul(g%quadratic, resid(i, :))), 0.0_dp))
end do
end subroutine geometry_statistics

function compute_wls_hac_geometry(design, weights, hac_lags, coefficient, contrast, validate) result(g)
! compute_wls_hac_geometry: the WLS estimator of one coefficient (1-based index) or of a contrast,
! with its Bartlett HAC variance form (bandwidth hac_lags + 1 dates, n/(n-p) correction)
real(dp), intent(in) :: design(:, :)
real(dp), intent(in), optional :: weights(:), contrast(:)
integer, intent(in), optional :: hac_lags, coefficient
logical, intent(in), optional :: validate
type(linear_hac_geometry_t) :: g
real(dp), allocatable :: w(:), root(:), scales(:), wd(:, :), u(:, :), s(:), v(:, :), hmap(:, :), h(:), resid(:, :), &
   kernel(:, :), infl(:, :), q(:, :), target(:)
integer :: n, p, hl, nobs, j, k
if (present(coefficient) .eqv. present(contrast)) call fl_error('supply exactly one of coefficient or contrast')
n = size(design, 1)
p = size(design, 2)
if (min(n, p) == 0 .or. any(.not. is_finite(design))) call fl_error('design must be a nonempty finite matrix')
hl = 0; if (present(hac_lags)) hl = hac_lags
if (hl < 0) call fl_error('hac_lags must be a nonnegative integer')
allocate (w(n))
w = 1.0_dp
if (present(weights)) then
   if (size(weights) /= n .or. any(.not. is_finite(weights)) .or. any(weights < 0.0_dp)) &
      call fl_error('weights must be finite, nonnegative and match design rows')
   w = weights
end if
nobs = count(w /= 0.0_dp)
if (nobs <= p) call fl_error('positive residual degrees of freedom required')
w = w/maxval(w)
root = sqrt(w)
allocate (scales(p))
do j = 1, p
   scales(j) = sqrt(sum((root*design(:, j))**2))
end do
if (any(scales == 0.0_dp)) call fl_error('design must have full weighted column rank')
wd = spread(root, 2, p)*design/spread(scales, 1, n)
allocate (u(n, p), s(p), v(p, p))
call svd_jacobi(wd, u, s, v)
if (minval(s) <= maxval(s)*max(n, p)*epsilon(1.0_dp)) call fl_error('design must have full weighted column rank')
allocate (hmap(p, n))
hmap = 0.0_dp
do k = 1, p
   do j = 1, n
      hmap(:, j) = hmap(:, j) + v(:, k)*u(j, k)/s(k)
   end do
end do
hmap = hmap*spread(root, 1, p)/spread(scales, 2, n)
if (present(contrast)) then
   if (size(contrast) /= p .or. any(.not. is_finite(contrast)) .or. all(contrast == 0.0_dp)) &
      call fl_error('contrast must be a nonzero finite coefficient vector')
   h = matmul(contrast, hmap)
   target = contrast
else
   if (coefficient < 1 .or. coefficient > p) call fl_error('coefficient must index a design column')
   h = hmap(coefficient, :)
   allocate (target(p))
   target = 0.0_dp
   target(coefficient) = 1.0_dp
end if
resid = eye(n) - matmul(design, hmap)
kernel = bartlett_kernel(arange(n), real(hl + 1, dp))
infl = spread(h, 2, n)*resid
q = real(nobs, dp)/(nobs - p)*score_covariance(infl, kernel)
g = make_geometry(design, h, q, resid, target, validate)
end function compute_wls_hac_geometry

! ======================================================================== Gaussian pivot

real(dp) function pivot_tail(critical, a, b) result(tail)
! P(|a' z| >= critical sqrt(z' B z)) for z ~ N(0, I), by the angular integral of the one positive
! eigenvalue of a a' - c^2 B
real(dp), intent(in) :: critical, a(:), b(:, :)
real(dp), allocatable :: mat(:, :), ev(:), ratios(:)
real(dp) :: tol, pos, val, err
integer :: npos
if (critical == 0.0_dp) then
   tail = 1.0_dp
   return
end if
mat = spread(a, 2, size(a))*spread(a, 1, size(a)) - critical**2*b
mat = 0.5_dp*(mat + transpose(mat))
allocate (ev(size(a)))
call sym_eig(mat, ev)
tol = 1.0e-12_dp*max(maxval(abs(ev)), tiny(1.0_dp))
npos = count(ev > tol)
if (npos == 0) then
   tail = 0.0_dp
   return
end if
if (npos /= 1) call fl_error('Pivot numerator has more than one positive eigenvalue')
pos = maxval(ev)
ratios = -pack(ev, ev < -tol)/pos
call quad(integrand, 0.0_dp, pi/2.0_dp, val, err, 2.0e-10_dp, 2.0e-10_dp, 200)
if (err > 1.0e-7_dp) call fl_error('Gaussian pivot quadrature did not converge')
tail = 2.0_dp/pi*val
contains
   real(dp) function integrand(angle)
   real(dp), intent(in) :: angle
   integrand = exp(-0.5_dp*sum(log1p_v(ratios/sin(angle)**2)))
   end function integrand
end function pivot_tail

elemental real(dp) function log1p_v(x)
real(dp), intent(in) :: x
real(dp) :: u
u = 1.0_dp + x
if (u == 1.0_dp) then
   log1p_v = x
else if (.not. is_finite(u)) then
   log1p_v = log(u)
else
   log1p_v = log(u) - ((u - 1.0_dp) - x)/u
end if
end function log1p_v

real(dp) function gaussian_critical(h, q, covariance, alpha) result(c)
! _gaussian_critical: critical value k with P(|h'y| >= k sqrt(y' Q y)) = alpha, y ~ N(0, covariance)
real(dp), intent(in) :: h(:), q(:, :), covariance(:, :), alpha
real(dp), allocatable :: l(:, :), a(:), b(:, :)
real(dp) :: scale, upper
logical :: ok
allocate (l(size(h), size(h)))
call cholesky_factor(covariance, l, ok)
if (.not. ok) call fl_error('covariance_shape must be positive definite')
a = matmul(transpose(l), h)
b = matmul(transpose(l), matmul(q, l))
scale = sqrt(sum(a**2))
if (.not. is_finite(scale) .or. scale == 0.0_dp) call fl_error('nonzero finite coefficient variance required')
a = a/scale
b = b/scale**2
if (trace(b) <= 0.0_dp) call fl_error('nonzero HAC variance form required')
upper = 2.0_dp
do while (pivot_tail(upper, a, b) > alpha)
   upper = 2.0_dp*upper
   if (upper > 1.0e6_dp) call fl_error('Could not bracket Gaussian pivot critical value')
end do
c = brentq(f, 0.0_dp, upper, xtol=1.0e-9_dp)
contains
   real(dp) function f(k)
   real(dp), intent(in) :: k
   f = pivot_tail(k, a, b) - alpha
   end function f
end function gaussian_critical

pure real(dp) function trace(a)
real(dp), intent(in) :: a(:, :)
integer :: i
trace = 0.0_dp
do i = 1, size(a, 1)
   trace = trace + a(i, i)
end do
end function trace

real(dp) function gaussian_critical_value(g, covariance_shape, alpha, validate) result(c)
! gaussian_critical_value: the exact pivot critical value of a validated geometry under a known
! Gaussian covariance shape (alpha default 0.05); validate = .false. is _known_shape_critical
type(linear_hac_geometry_t), intent(in) :: g
real(dp), intent(in) :: covariance_shape(:, :)
real(dp), intent(in), optional :: alpha
logical, intent(in), optional :: validate
real(dp) :: al
logical :: val
al = 0.05_dp; if (present(alpha)) al = alpha
val = .true.; if (present(validate)) val = validate
if (.not. (al > 0.0_dp .and. al < 1.0_dp)) call fl_error('alpha must be finite and strictly between zero and one')
if (val) call validate_geometry(g)
c = gaussian_critical(g%linear, symmetric_checked(g%quadratic, size(g%linear), 'quadratic'), &
   symmetric_checked(covariance_shape, size(g%linear), 'covariance_shape', .true.), al)
end function gaussian_critical_value

! ======================================================================== linear intervals

function linear_confidence_intervals(mean, covariance, confidence, method, errors, replicate_standard_errors, &
   simultaneous) result(r)
! linear_confidence_intervals: 'normal' (Bonferroni-simultaneous optionally), 'bootstrap_t'
! (quantiles of |error| / replicate SE, per coordinate or of the maximum) or 'unavailable'
real(dp), intent(in) :: mean(:), covariance(:, :)
real(dp), intent(in), optional :: confidence, errors(:, :), replicate_standard_errors(:, :)
character(len=*), intent(in), optional :: method
logical, intent(in), optional :: simultaneous
type(linear_interval_t) :: r
real(dp), allocatable :: root(:, :), eig(:), ratios(:, :), stat(:)
real(dp) :: conf, tol, cq
character(len=16) :: meth
logical :: sim
integer :: n, j, i
conf = 0.95_dp; if (present(confidence)) conf = confidence
conf = check_confidence(conf)
meth = 'normal'; if (present(method)) meth = method
sim = .false.; if (present(simultaneous)) sim = simultaneous
n = size(mean)
if (n == 0 .or. any(.not. is_finite(mean))) call fl_error('mean must be a nonempty finite vector')
call psd_root(covariance, root, eig, tol)
r%estimate = mean
allocate (r%standard_error(n), r%critical_value(n))
do j = 1, n
   r%standard_error(j) = sqrt(max(covariance(j, j), 0.0_dp))
end do
select case (meth)
case ('normal')
   r%critical_value = norm_ppf(1.0_dp - (1.0_dp - conf)/(2.0_dp*merge(n, 1, sim)))
   r%status = 'approximate_conditional'
case ('bootstrap_t')
   if (.not. present(errors) .or. .not. present(replicate_standard_errors)) &
      call fl_error('bootstrap requires at least 100 aligned finite error/SE draws')
   if (size(errors, 2) /= n .or. size(errors, 1) < 100 .or. any(shape(replicate_standard_errors) /= shape(errors)) &
      .or. any(.not. is_finite(errors)) .or. any(.not. is_finite(replicate_standard_errors)) .or. &
      any(replicate_standard_errors < 0.0_dp)) call fl_error('bootstrap requires at least 100 aligned finite error/SE draws')
   allocate (ratios(size(errors, 1), n))
   ratios = pos_inf()
   where (replicate_standard_errors > 0.0_dp) ratios = abs(errors)/replicate_standard_errors
   where (replicate_standard_errors == 0.0_dp .and. errors == 0.0_dp) ratios = 0.0_dp
   if (sim) then
      stat = maxval(ratios, dim=2)
      cq = quantile_lin(stat, conf)
      r%critical_value = cq
   else
      do j = 1, n
         r%critical_value(j) = quantile_lin(ratios(:, j), conf)
      end do
   end if
   if (all(is_finite(r%critical_value))) then
      r%status = 'bootstrap_approximation_unvalidated'
   else
      r%status = 'unsupported_degenerate_studentization'
   end if
case ('unavailable')
   r%critical_value = nan()
   r%status = 'unavailable'
case default
   call fl_error('unknown linear interval method')
end select
r%lower = mean - r%critical_value*r%standard_error
r%upper = mean + r%critical_value*r%standard_error
do i = 1, n
   if (.not. is_finite(r%critical_value(i))) then
      r%lower(i) = nan()
      r%upper(i) = nan()
   end if
end do
r%confidence = conf
r%interval_method = meth
r%scope = merge('simultaneous', 'pointwise   ', sim)
end function linear_confidence_intervals

real(dp) function quantile_lin(v, q) result(qv)
! np.quantile, linear interpolation (infinite values sort last)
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
else if (h == lo) then
   qv = s(lo + 1)
else
   qv = s(lo + 1) + (h - lo)*(s(lo + 2) - s(lo + 1))
end if
end function quantile_lin

! ======================================================================== quadratic forms

real(dp) function quadratic_cdf(value, eigenvalues) result(cdf)
! _quadratic_cdf: P(sum_i lambda_i z_i^2 <= value) for normalized eigenvalues, by the Gil-Pelaez /
! Imhof inversion written as Fourier integrals against a chi-square(1)-like reference term
real(dp), intent(in) :: value, eigenvalues(:)
real(dp) :: sine, cosine, se, ce
if (value <= 0.0_dp) then
   cdf = 0.0_dp
   return
end if
call quad_fourier(amp_sin, value, 'sin', sine, se, 2.0e-11_dp)
call quad_fourier(amp_cos, value, 'cos', cosine, ce, 2.0e-11_dp)
if (se + ce > 2.0e-7_dp) call fl_error('quadratic CDF error exceeds numerical tolerance')
cdf = 0.5_dp + (atan(value) + sine - cosine)/pi
if (.not. is_finite(cdf) .or. cdf < -1.0e-7_dp .or. cdf > 1.0_dp + 1.0e-7_dp) &
   call fl_error('quadratic CDF is outside its numerical probability range')
cdf = min(max(cdf, 0.0_dp), 1.0_dp)
contains
   subroutine amplitudes(t, re, im)
   real(dp), intent(in) :: t
   real(dp), intent(out) :: re, im
   real(dp) :: z(size(eigenvalues)), log_modulus, phase, cm1, rd
   if (t == 0.0_dp) then
      re = 1.0_dp
      im = sum(eigenvalues)
      return
   end if
   z = 2.0_dp*eigenvalues*t
   log_modulus = -0.25_dp*sum(log1p_v(z*z))
   phase = 0.5_dp*sum(atan(z))
   cm1 = -2.0_dp*sin(phase/2.0_dp)**2
   rd = expm1_v(log_modulus)*cos(phase) + cm1 - expm1_v(-t)
   re = rd/t
   im = exp(log_modulus)*sin(phase)/t
   end subroutine amplitudes
   real(dp) function amp_sin(t)
   real(dp), intent(in) :: t
   real(dp) :: re, im
   call amplitudes(t, re, im)
   amp_sin = re
   end function amp_sin
   real(dp) function amp_cos(t)
   real(dp), intent(in) :: t
   real(dp) :: re, im
   call amplitudes(t, re, im)
   amp_cos = im
   end function amp_cos
end function quadratic_cdf

elemental real(dp) function expm1_v(x)
! exp(x) - 1 without cancellation (Kahan)
real(dp), intent(in) :: x
real(dp) :: u
u = exp(x)
if (u == 1.0_dp) then
   expm1_v = x
else if (u - 1.0_dp == -1.0_dp) then
   expm1_v = -1.0_dp
else
   expm1_v = (u - 1.0_dp)*x/log(u)
end if
end function expm1_v

real(dp) function gaussian_quadratic_quantile(eigenvalues, confidence) result(qv)
! gaussian_quadratic_quantile: the confidence quantile of sum_i lambda_i z_i^2 (weighted chi-square)
real(dp), intent(in) :: eigenvalues(:)
real(dp), intent(in), optional :: confidence
real(dp), allocatable :: values(:), normalized(:)
real(dp) :: conf, scale, upper
conf = 0.95_dp; if (present(confidence)) conf = confidence
if (.not. (conf > 0.0_dp .and. conf < 1.0_dp)) call fl_error('confidence must be finite and strictly between zero and one')
if (any(.not. is_finite(eigenvalues)) .or. any(eigenvalues < 0.0_dp)) &
   call fl_error('eigenvalues must be a finite nonnegative vector')
values = pack(eigenvalues, eigenvalues > 0.0_dp)
if (size(values) == 0) then
   qv = 0.0_dp
   return
end if
if (all(values == values(1))) then
   qv = values(1)*chi2_ppf(conf, real(size(values), dp))
   return
end if
scale = sum(values)
if (.not. is_finite(scale)) call fl_error('eigenvalue sum must be finite')
normalized = values/scale
upper = maxval(normalized)*chi2_ppf(conf, real(size(values), dp))
qv = scale*brentq(f, 0.0_dp, upper*(1.0_dp + 1.0e-8_dp), xtol=2.0e-9_dp, rtol=2.0e-10_dp)
contains
   real(dp) function f(x)
   real(dp), intent(in) :: x
   f = quadratic_cdf(x, normalized) - conf
   end function f
end function gaussian_quadratic_quantile

function quadratic_confidence_summary(mean, covariance, metric, confidence, method, errors) result(r)
! quadratic_confidence_summary: m' W m with its plug-in noise trace(W Sigma) and an error-norm
! region ('weighted_chi2' default, 'spectral', or 'bootstrap_error_norm' from >= 100 centred errors)
real(dp), intent(in) :: mean(:), covariance(:, :), metric(:, :)
real(dp), intent(in), optional :: confidence, errors(:, :)
character(len=*), intent(in), optional :: method
type(quadratic_summary_t) :: r
real(dp), allocatable :: root(:, :), eig(:), mroot(:, :), meig(:), projected(:, :), ev(:), norms(:), em(:, :)
real(dp) :: conf, tol, mtol, radius, magnitude
character(len=24) :: meth
integer :: n, i
conf = 0.95_dp; if (present(confidence)) conf = confidence
conf = check_confidence(conf)
meth = 'weighted_chi2'; if (present(method)) meth = method
n = size(mean)
if (n == 0 .or. any(.not. is_finite(mean))) call fl_error('mean must be a nonempty finite vector')
call psd_root(covariance, root, eig, tol)
call psd_root(metric, mroot, meig, mtol)
projected = matmul(transpose(root), matmul(metric, root))
allocate (ev(n))
call sym_eig(0.5_dp*(projected + transpose(projected)), ev)
tol = 100.0_dp*epsilon(1.0_dp)*n*maxval([abs(ev), 0.0_dp])
r%uncertainty_rank = count(ev > tol)
select case (meth)
case ('spectral')
   if (r%uncertainty_rank > 0) then
      radius = sqrt(max(0.0_dp, maxval([ev, 0.0_dp]))*chi2_ppf(conf, real(r%uncertainty_rank, dp)))
   else
      radius = 0.0_dp
   end if
   r%interval_method = 'conservative_Gaussian_region_plugin_covariance'
case ('weighted_chi2')
   radius = sqrt(gaussian_quadratic_quantile(pack(ev, ev > tol), conf))
   r%interval_method = 'weighted_chi2_error_norm_plugin_covariance'
case ('bootstrap_error_norm')
   if (.not. present(errors)) call fl_error('bootstrap requires at least 100 aligned finite centred errors')
   if (size(errors, 2) /= n .or. size(errors, 1) < 100 .or. any(.not. is_finite(errors))) &
      call fl_error('bootstrap requires at least 100 aligned finite centred errors')
   em = matmul(errors, metric)
   allocate (norms(size(errors, 1)))
   do i = 1, size(errors, 1)
      norms(i) = dot_product(em(i, :), errors(i, :))
   end do
   radius = sqrt(max(0.0_dp, quantile_lin(norms, conf)))
   r%interval_method = 'bootstrap_error_norm_unvalidated'
case default
   call fl_error('unknown quadratic interval method')
end select
r%observed = dot_product(mean, matmul(metric, mean))
r%noise = trace(matmul(metric, covariance))
r%noise_adjusted = r%observed - r%noise
magnitude = sqrt(max(0.0_dp, r%observed))
if (radius /= 0.0_dp) then
   r%lower = max(0.0_dp, magnitude - radius)**2
   r%upper = (magnitude + radius)**2
else
   r%lower = r%observed
   r%upper = r%observed
end if
r%confidence = conf
r%error_norm_radius = radius
if (meth == 'bootstrap_error_norm') then
   r%status = 'bootstrap_approximation_unvalidated'
else
   r%status = 'known_covariance_formula_plugin_unvalidated'
end if
end function quadratic_confidence_summary

! ======================================================================== weighted means

function compute_weighted_mean_hac_geometry(weights, calendar, bandwidth, scale) result(g)
! compute_weighted_mean_hac_geometry: the geometry of scale * sum_t q_t y_t (target scale * mass)
! with the Bartlett HAC form on the calendar, n/(n-1) corrected
real(dp), intent(in) :: weights(:), calendar(:)
real(dp), intent(in), optional :: bandwidth, scale
type(linear_hac_geometry_t) :: g
real(dp), allocatable :: kernel(:, :), h(:), resid(:, :), infl(:, :), quadratic(:, :), ones(:, :)
real(dp) :: bw, sc, mass
integer :: n
bw = 6.0_dp; if (present(bandwidth)) bw = bandwidth
sc = 1.0_dp; if (present(scale)) sc = scale
n = size(weights)
if (n < 2 .or. any(.not. is_finite(weights)) .or. any(weights < 0.0_dp) .or. count(weights /= 0.0_dp) < 2) &
   call fl_error('weights require at least two positive finite observed entries')
if (.not. is_finite(sc) .or. sc <= 0.0_dp) call fl_error('scale must be finite and positive')
kernel = bartlett_kernel(calendar, bw)
if (size(kernel, 1) /= n) call fl_error('calendar must match observed weights')
mass = sum(weights)
h = sc*weights
resid = eye(n) - spread(weights/mass, 1, n)
infl = spread(h, 2, n)*resid
quadratic = real(n, dp)/(n - 1)*score_covariance(infl, kernel)
allocate (ones(n, 1))
ones = 1.0_dp
g = make_geometry(ones, h, quadratic, resid, [sc*mass])
end function compute_weighted_mean_hac_geometry

subroutine weighted_mean_hac_expectation(weights, observed, calendar, covariance_shape, true_covariance, &
   expected_hac_covariance, bandwidth, scale)
! weighted_mean_hac_expectation: under a known date covariance shape, the true covariance of the
! scaled weighted means of the assets (columns of weights) and the expectation of their HAC estimator
real(dp), intent(in) :: weights(:, :), calendar(:), covariance_shape(:, :)
logical, intent(in) :: observed(:, :)
real(dp), allocatable, intent(out) :: true_covariance(:, :), expected_hac_covariance(:, :)
real(dp), intent(in), optional :: bandwidth, scale(:)
real(dp), allocatable :: kernel(:, :), root(:, :), eig(:), scales(:), masses(:), p(:, :), rp(:, :), kq(:, :), &
   correction(:), cross(:, :), expected(:, :), truth(:, :), qs(:, :)
real(dp) :: bw, tol
integer :: t, n
bw = 6.0_dp; if (present(bandwidth)) bw = bandwidth
t = size(weights, 1)
n = size(weights, 2)
if (any(shape(observed) /= shape(weights)) .or. any(.not. is_finite(weights)) .or. any(weights < 0.0_dp) .or. &
   any(weights /= 0.0_dp .and. .not. observed) .or. any(count(weights /= 0.0_dp, dim=1) < 2)) &
   call fl_error('weights must be finite nonnegative with exact boolean observed support')
kernel = bartlett_kernel(calendar, bw)
if (size(kernel, 1) /= t) call fl_error('calendar must match weight rows')
call psd_root(covariance_shape, root, eig, tol)
allocate (scales(n))
scales = 1.0_dp
if (present(scale)) then
   if (size(scale) == 1) then
      scales = scale(1)
   else
      scales = scale
   end if
end if
if (size(scales) /= n .or. any(.not. is_finite(scales)) .or. any(scales <= 0.0_dp)) &
   call fl_error('scale must be positive finite and scalar or match the asset count')
masses = sum(weights, dim=1)
p = weights/spread(masses, 1, t)
rp = matmul(covariance_shape, p)
kq = matmul(kernel, weights)
correction = scales*sqrt(real(count(observed, dim=1), dp)/(count(observed, dim=1) - 1))
cross = matmul(transpose(weights), rp*kq)
expected = matmul(transpose(weights), matmul(kernel*covariance_shape, weights)) - cross - transpose(cross) + &
   matmul(transpose(p), rp)*matmul(transpose(weights), kq)
expected = expected*spread(correction, 2, n)*spread(correction, 1, n)
qs = weights*spread(scales, 1, t)
truth = matmul(transpose(qs), matmul(covariance_shape, qs))
true_covariance = 0.5_dp*(truth + transpose(truth))
expected_hac_covariance = 0.5_dp*(expected + transpose(expected))
end subroutine weighted_mean_hac_expectation

! ======================================================================== joint WLS region

function joint_wls_gaussian_region(x, responses, weights, covariance_shape, confidence, coefficient_scale) result(r)
! joint_wls_gaussian_region: simultaneous Gaussian bounds of all WLS coefficients (intercept first)
! and residual variances of every asset, responses (B x T x N) batched on fixed missing masks
! (NaN), weights (T x N), a unit-diagonal date covariance shape (T x T)
real(dp), intent(in) :: x(:, :), responses(:, :, :), weights(:, :), covariance_shape(:, :)
real(dp), intent(in), optional :: confidence, coefficient_scale(:, :)
type(joint_region_t) :: r
logical, allocatable :: observed(:, :), valid(:)
real(dp), allocatable :: shape_m(:, :), scales(:, :), w(:), design(:, :), h(:, :), resid(:, :), rr(:, :), q(:, :), &
   root(:, :), tr(:, :), eigen(:), noise_var(:), panel(:, :), errs(:, :), v(:)
type(linear_hac_geometry_t) :: geo
real(dp) :: conf, failure, crit, tol, expectation, qlo, qhi
integer :: b, t, n, p, j, k, nv, i
logical :: ok
integer, allocatable :: idx(:)
conf = 0.95_dp; if (present(confidence)) conf = confidence
conf = check_confidence(conf)
b = size(responses, 1)
t = size(responses, 2)
n = size(responses, 3)
p = size(x, 2) + 1
if (size(x, 1) /= t .or. any(shape(weights) /= [t, n]) .or. b == 0) &
   call fl_error('x, responses and weights must have aligned nonempty panel shapes')
if (any(.not. is_finite(responses) .and. .not. is_nan(responses))) &
   call fl_error('x, responses and weights must have aligned nonempty panel shapes')
observed = is_finite(responses(1, :, :))
do k = 2, b
   if (any(is_finite(responses(k, :, :)) .neqv. observed)) call fl_error('batched responses must share fixed missing masks')
end do
if (any(.not. is_finite(weights)) .or. any(weights < 0.0_dp) .or. any(weights /= 0.0_dp .and. .not. observed)) &
   call fl_error('finite nonnegative weights and regressors must respect observed support')
allocate (scales(n, p))
scales = 1.0_dp
if (present(coefficient_scale)) then
   if (any(shape(coefficient_scale) /= [n, p]) .or. any(.not. is_finite(coefficient_scale)) .or. &
      any(coefficient_scale <= 0.0_dp)) call fl_error('coefficient_scale must be positive finite with shape (N, M+1)')
   scales = coefficient_scale
end if
shape_m = symmetric_checked(covariance_shape, t, 'covariance_shape', .true.)
do i = 1, t
   if (abs(shape_m(i, i) - 1.0_dp) > 1.0e-12_dp) &
      call fl_error('covariance_shape must have unit diagonal for marginal variance targets')
end do
failure = 1.0_dp - conf
r%variance_tail_probability = failure/(4.0_dp*n)
crit = norm_isf(failure/(4.0_dp*n*p))
allocate (r%coefficient_estimate(b, n, p), r%coefficient_lower(b, n, p), r%coefficient_upper(b, n, p), &
   r%variance_estimate(b, n), r%variance_lower(b, n), r%variance_upper(b, n), r%observations(n), r%effective_n(n))
do k = 1, n
   valid = observed(:, k) .and. weights(:, k) > 0.0_dp
   idx = pack([(i, i=1, t)], valid)
   nv = size(idx)
   r%observations(k) = nv
   if (nv <= p) call fl_error('positive residual degrees of freedom required for every asset')
   w = weights(idx, k)
   w = w/maxval(w)
   r%effective_n(k) = sum(w)**2/dot_product(w, w)
   allocate (design(nv, p))
   design(:, 1) = 1.0_dp
   design(:, 2:) = x(idx, :)
   allocate (h(p, nv))
   do j = 1, p
      geo = compute_wls_hac_geometry(design, w, coefficient=j)
      h(j, :) = geo%linear
      if (j == 1) resid = geo%residual_map
   end do
   rr = shape_m(idx, idx)
   q = matmul(transpose(resid), spread(w/sum(w), 2, nv)*resid)
   allocate (root(nv, nv))
   call cholesky_factor(rr, root, ok)
   tr = matmul(transpose(root), matmul(q, root))
   allocate (eigen(nv))
   call sym_eig(0.5_dp*(tr + transpose(tr)), eigen)
   tol = 100.0_dp*epsilon(1.0_dp)*nv*maxval(abs(eigen))
   if (minval(eigen) < -tol) call fl_error('weighted residual form is numerically indefinite')
   eigen = max(eigen, 0.0_dp)
   expectation = sum(eigen)
   qlo = gaussian_quadratic_quantile(eigen/expectation, r%variance_tail_probability)
   qhi = gaussian_quadratic_quantile(eigen/expectation, 1.0_dp - r%variance_tail_probability)
   allocate (noise_var(p))
   do j = 1, p
      noise_var(j) = dot_product(h(j, :), matmul(rr, h(j, :)))
   end do
   panel = responses(:, idx, k)
   errs = matmul(panel, transpose(resid))
   v = matmul(errs**2, w/sum(w))/expectation
   if (any(.not. is_finite(v)) .or. any(v <= 0.0_dp)) &
      call fl_error('positive finite residual scale required; degenerate fits unsupported')
   r%variance_estimate(:, k) = v
   r%variance_lower(:, k) = v/qhi
   r%variance_upper(:, k) = v/qlo
   r%coefficient_estimate(:, k, :) = matmul(panel, transpose(h))*spread(scales(k, :), 1, b)
   do j = 1, p
      r%coefficient_lower(:, k, j) = r%coefficient_estimate(:, k, j) - &
         crit*sqrt(r%variance_upper(:, k)*noise_var(j))*scales(k, j)
      r%coefficient_upper(:, k, j) = r%coefficient_estimate(:, k, j) + &
         crit*sqrt(r%variance_upper(:, k)*noise_var(j))*scales(k, j)
   end do
   deallocate (design, h, root, eigen, noise_var)
end do
r%confidence = conf
r%coefficient_critical = crit
end function joint_wls_gaussian_region

! ======================================================================== joint HAC

function compute_hac_covariance(influence, hac_lags) result(v)
! compute_hac_covariance: the Bartlett HAC covariance of influence functions (T x P)
real(dp), intent(in) :: influence(:, :)
integer, intent(in), optional :: hac_lags
real(dp), allocatable :: v(:, :)
integer :: hl
hl = 0; if (present(hac_lags)) hl = hac_lags
if (size(influence, 1) == 0 .or. any(.not. is_finite(influence))) &
   call fl_error('influence must be a finite (T, P) array with T > 0')
if (hl < 0) call fl_error('hac_lags must be a nonnegative integer')
v = lag_covariance(influence, hl)
end function compute_hac_covariance

function aggregate_influence_calendar(influence, periods, first_period, last_period) result(agg)
! aggregate_influence_calendar: influence rows summed within calendar periods (integer period ids,
! nondecreasing, e.g. quarter numbers), reindexed on every period from first_period (default the
! first id) to last_period (default the last) with zeros for empty periods
real(dp), intent(in) :: influence(:, :)
integer, intent(in) :: periods(:)
integer, intent(in), optional :: first_period, last_period
real(dp), allocatable :: agg(:, :)
integer :: first, last, i
if (size(influence, 1) == 0 .or. size(periods) /= size(influence, 1) .or. any(.not. is_finite(influence))) &
   call fl_error('influence requires finite columns on a nonempty ordered unique calendar')
do i = 2, size(periods)
   if (periods(i) < periods(i - 1)) call fl_error('influence requires an ordered calendar')
end do
first = minval(periods); if (present(first_period)) first = first_period
last = maxval(periods); if (present(last_period)) last = last_period
if (first > minval(periods) .or. last < maxval(periods)) call fl_error('calendar bounds cannot discard input observations')
allocate (agg(last - first + 1, size(influence, 2)))
agg = 0.0_dp
do i = 1, size(periods)
   agg(periods(i) - first + 1, :) = agg(periods(i) - first + 1, :) + influence(i, :)
end do
end function aggregate_influence_calendar

subroutine delta_method_hac_intervals(estimate, influence, jacobian, target_influence, covariance, intervals, &
   hac_lags, confidence_levels)
! delta_method_hac_intervals: influence of the targets (influence @ jacobian'), their HAC covariance
! and normal intervals at each confidence level (default 0.95)
real(dp), intent(in) :: estimate(:), influence(:, :), jacobian(:, :)
real(dp), allocatable, intent(out) :: target_influence(:, :), covariance(:, :)
type(linear_interval_t), allocatable, intent(out) :: intervals(:)
integer, intent(in), optional :: hac_lags
real(dp), intent(in), optional :: confidence_levels(:)
real(dp), allocatable :: levels(:)
integer :: k
if (size(estimate) == 0 .or. any(.not. is_finite(estimate))) call fl_error('estimate must be a nonempty finite vector')
if (size(influence, 1) == 0 .or. any(.not. is_finite(influence))) &
   call fl_error('influence must be a finite (T, P) array with T > 0')
if (any(shape(jacobian) /= [size(estimate), size(influence, 2)]) .or. any(.not. is_finite(jacobian))) &
   call fl_error('jacobian must be finite with shape (K, P)')
levels = [0.95_dp]
if (present(confidence_levels)) levels = confidence_levels
if (size(levels) == 0) call fl_error('confidence_levels must be nonempty and distinct')
target_influence = matmul(influence, transpose(jacobian))
covariance = compute_hac_covariance(target_influence, hac_lags)
allocate (intervals(size(levels)))
do k = 1, size(levels)
   intervals(k) = linear_confidence_intervals(estimate, covariance, confidence=levels(k))
end do
end subroutine delta_method_hac_intervals

! ======================================================================== covariance moments

subroutine calibrate_covariance_moments(covariance, expected_covariance, target_covariance, corrected, transform, &
   relative_moment_error, expected_condition_number)
! calibrate_covariance_moments: the transform T = V^(1/2) M^(-1/2) mapping the expected covariance M
! onto the target V, applied to covariance (K x K x B batch) as T C T'
real(dp), intent(in) :: covariance(:, :, :), expected_covariance(:, :), target_covariance(:, :)
real(dp), allocatable, intent(out) :: corrected(:, :, :), transform(:, :)
real(dp), intent(out) :: relative_moment_error, expected_condition_number
real(dp), allocatable :: root_m(:, :), eig_m(:), root_v(:, :), eig_v(:), vm(:, :), inv_root_m(:, :), sqrt_v(:), &
   vv(:, :), sym_root_v(:, :), c(:, :), r0(:, :), e0(:)
real(dp) :: tol_m, tol_v, tol0, den
integer :: k, b, j
k = size(covariance, 1)
if (size(covariance, 2) /= k .or. k == 0 .or. size(covariance, 3) == 0) &
   call fl_error('covariance must be a nonempty square matrix or batch')
do b = 1, size(covariance, 3)
   call psd_root(covariance(:, :, b), r0, e0, tol0)
end do
call psd_root(expected_covariance, root_m, eig_m, tol_m)
if (minval(eig_m) <= tol_m) call fl_error('expected_covariance must be numerically positive definite')
call psd_root(target_covariance, root_v, eig_v, tol_v)
vm = root_m/spread(sqrt(eig_m), 1, k)
inv_root_m = matmul(vm/spread(sqrt(eig_m), 1, k), transpose(vm))
sqrt_v = sqrt(max(eig_v, 0.0_dp))
allocate (vv(k, k))
vv = 0.0_dp
do j = 1, k
   if (sqrt_v(j) > 0.0_dp) vv(:, j) = root_v(:, j)/sqrt_v(j)
end do
sym_root_v = matmul(root_v, transpose(vv))
transform = matmul(sym_root_v, inv_root_m)
allocate (corrected(k, k, size(covariance, 3)))
do b = 1, size(covariance, 3)
   c = matmul(transform, matmul(covariance(:, :, b), transpose(transform)))
   corrected(:, :, b) = 0.5_dp*(c + transpose(c))
end do
den = sqrt(sum(target_covariance**2))
relative_moment_error = sqrt(sum((matmul(transform, matmul(expected_covariance, transpose(transform))) - &
   target_covariance)**2))
if (den /= 0.0_dp) relative_moment_error = relative_moment_error/den
expected_condition_number = eig_m(k)/eig_m(1)
end subroutine calibrate_covariance_moments

! ======================================================================== scalar capacities

real(dp) function chernoff_endpoint(observed, eigenvalues, log_tail, upper) result(endpoint)
! _endpoint: the Chernoff (Gaussian MGF) bound on the quadratic capacity, optimised over u
real(dp), intent(in) :: observed, eigenvalues(:), log_tail
logical, intent(in) :: upper
real(dp) :: largest, q, xm, fm, padding, cands(8)
real(dp), parameter :: us(7) = [0.001_dp, 0.01_dp, 0.1_dp, 0.5_dp, 0.9_dp, 0.99_dp, 0.999_dp]
real(dp), allocatable :: ratios(:)
logical :: ok
integer :: k
largest = maxval(eigenvalues)
ratios = eigenvalues/largest
q = observed/largest
call minimize_scalar_bounded(signed, 1.0e-10_dp, 1.0_dp - 1.0e-10_dp, xm, fm, ok, 2.0e-12_dp, 200)
if (.not. ok .or. .not. is_finite(fm)) call fl_error('scalar Gaussian tail inversion failed')
cands(1) = value(xm)
do k = 1, 7
   cands(k + 1) = value(us(k))
end do
if (upper) then
   endpoint = minval(cands)*largest
else
   endpoint = maxval(cands)*largest
end if
padding = 1.0e-10_dp*(observed + sum(eigenvalues) + largest)
if (upper) then
   endpoint = max(0.0_dp, endpoint + padding)
else
   endpoint = max(0.0_dp, endpoint - padding)
end if
contains
   real(dp) function value(u)
   real(dp), intent(in) :: u
   if (upper) then
      value = q/(1.0_dp - u) - 2.0_dp/u*(log_tail + 0.5_dp*sum(log1p_v(-u*(1.0_dp - ratios)) - log1p_v(-u)))
   else
      value = (1.0_dp - u)*(q + 2.0_dp/u*(log_tail + 0.5_dp*sum(log1p_v(-u*ratios))))
   end if
   end function value
   real(dp) function signed(u)
   real(dp), intent(in) :: u
   signed = merge(1.0_dp, -1.0_dp, upper)*value(u)
   end function signed
end function chernoff_endpoint

function scalar_summary(observed, eigenvalues, confidence, positive_part) result(r)
! _summary / _bounds of the scalar capacity summaries
real(dp), intent(in) :: observed(:), eigenvalues(:), confidence
logical, intent(in) :: positive_part
type(scalar_summary_t) :: r
real(dp) :: largest, log_tail, tol
integer :: i
largest = maxval([eigenvalues, 0.0_dp])
allocate (r%lower(size(observed)), r%upper(size(observed)))
if (largest == 0.0_dp) then
   r%lower = observed
   r%upper = observed
else
   log_tail = log((1.0_dp - confidence)/2.0_dp)
   do i = 1, size(observed)
      r%lower(i) = chernoff_endpoint(observed(i), eigenvalues, log_tail, .false.)
   end do
   if (positive_part) then
      r%upper = (sqrt(observed) + norm_isf((1.0_dp - confidence)/2.0_dp)*sqrt(largest))**2
   else
      do i = 1, size(observed)
         r%upper(i) = chernoff_endpoint(observed(i), eigenvalues, log_tail, .true.)
      end do
   end if
   if (any(r%lower > r%upper)) call fl_error('scalar Gaussian interval endpoints are inconsistent')
end if
r%observed = observed
r%confidence = confidence
r%error_covariance_trace = sum(eigenvalues)
r%error_covariance_squared_trace = dot_product(eigenvalues, eigenvalues)
r%largest_error_eigenvalue = largest
tol = 100.0_dp*epsilon(1.0_dp)*size(eigenvalues)*largest
r%uncertainty_rank = count(eigenvalues > tol)
if (positive_part) then
   r%noise = nan()
   allocate (r%noise_adjusted(size(observed)))
   r%noise_adjusted = nan()
   r%interval_method = 'scalar_gaussian_positive_part_support'
else
   r%noise = sum(eigenvalues)
   r%noise_adjusted = observed - r%noise
   r%interval_method = 'scalar_gaussian_quadratic_chernoff'
end if
end function scalar_summary

function spectrum_of(matrix) result(ev)
real(dp), intent(in) :: matrix(:, :)
real(dp), allocatable :: ev(:), root(:, :)
real(dp) :: tol
call psd_root(0.5_dp*(matrix + transpose(matrix)), root, ev, tol)
ev = max(ev, 0.0_dp)
end function spectrum_of

function quadratic_scalar_confidence_summary(mean, covariance, metric, confidence) result(r)
! quadratic_scalar_confidence_summary: Chernoff interval of m' W m for each row of mean (draws x N)
real(dp), intent(in) :: mean(:, :), covariance(:, :), metric(:, :)
real(dp), intent(in), optional :: confidence
type(scalar_summary_t) :: r
real(dp), allocatable :: root(:, :), eig(:), r2(:, :), e2(:), tr(:, :), spectrum(:)
real(dp) :: conf, tol, tol2
conf = 0.95_dp; if (present(confidence)) conf = confidence
conf = check_confidence(conf)
if (any(.not. is_finite(mean)) .or. size(mean) == 0) call fl_error('mean must be finite with shape (N,) or (draws, N)')
call psd_root(covariance, r2, e2, tol2)
call psd_root(metric, root, eig, tol)
tr = matmul(mean, root)
spectrum = spectrum_of(matmul(transpose(root), matmul(covariance, root)))
r = scalar_summary(sum(tr**2, dim=2), spectrum, conf, .false.)
end function quadratic_scalar_confidence_summary

function positive_part_confidence_summary(mean, covariance, weights, confidence) result(r)
! positive_part_confidence_summary: interval of sum_i w_i max(m_i, 0)^2 for each row of mean
real(dp), intent(in) :: mean(:, :), covariance(:, :), weights(:)
real(dp), intent(in), optional :: confidence
type(scalar_summary_t) :: r
real(dp), allocatable :: r2(:, :), e2(:), root(:), spectrum(:)
real(dp) :: conf, tol2
conf = 0.95_dp; if (present(confidence)) conf = confidence
conf = check_confidence(conf)
call psd_root(covariance, r2, e2, tol2)
if (size(weights) /= size(mean, 2) .or. any(.not. is_finite(weights)) .or. any(weights < 0.0_dp)) &
   call fl_error('weights must be a finite nonnegative vector matching mean columns')
root = sqrt(weights)
spectrum = spectrum_of(covariance*spread(root, 2, size(root))*spread(root, 1, size(root)))
r = scalar_summary(matmul(max(mean, 0.0_dp)**2, weights), spectrum, conf, .true.)
end function positive_part_confidence_summary

! ======================================================================== AR(1)

function ar_covariance(n, phi) result(c)
integer, intent(in) :: n
real(dp), intent(in) :: phi
real(dp) :: c(n, n)
integer :: i, j
do j = 1, n
   do i = 1, n
      c(i, j) = phi**abs(i - j)
   end do
end do
end function ar_covariance

function angular_log_density(design, responses, phis) result(dens)
! _angular_log_density: log density of the residual direction under AR(1) with coefficient phi,
! relative to independence, for each response row and phi
real(dp), intent(in) :: design(:, :), responses(:, :), phis(:)
real(dp), allocatable :: dens(:, :)
real(dp), allocatable :: d(:, :), rq(:, :), y(:, :), yy(:), adj(:), inter(:), dt0(:, :), dt1(:, :), dt2(:, :), &
   m0(:, :), m1(:, :), m2(:, :), mat(:, :), vec(:, :), rss(:), sol(:, :)
real(dp) :: logdet0
integer :: n, p, k, i, nr
n = size(design, 1)
p = size(design, 2)
nr = size(responses, 1)
allocate (d(n, p), rq(p, p))
call qr_reduced(design, d, rq)
y = responses - matmul(matmul(responses, d), transpose(d))
yy = sum(y*y, dim=2)
if (any(yy <= epsilon(1.0_dp)**2*sum(responses*responses, dim=2)) .or. any(yy <= tiny(1.0_dp))) &
   call fl_error('AR shape inference requires a nonzero residual direction')
adj = sum(y(:, 2:)*y(:, :n - 1), dim=2)
inter = sum(y(:, 2:n - 1)**2, dim=2)
dt0 = matmul(y, d)
dt1 = matmul(y(:, 2:), d(:n - 1, :)) + matmul(y(:, :n - 1), d(2:, :))
dt2 = matmul(y(:, 2:n - 1), d(2:n - 1, :))
m0 = matmul(transpose(d), d)
m1 = matmul(transpose(d(2:, :)), d(:n - 1, :)) + matmul(transpose(d(:n - 1, :)), d(2:, :))
m2 = matmul(transpose(d(2:n - 1, :)), d(2:n - 1, :))
logdet0 = logdet_spd(m0)
allocate (dens(nr, size(phis)))
do k = 1, size(phis)
   mat = m0 - phis(k)*m1 + phis(k)**2*m2
   vec = dt0 - phis(k)*dt1 + phis(k)**2*dt2
   rss = yy - 2.0_dp*phis(k)*adj + phis(k)**2*inter
   sol = transpose(solve_spd(mat, transpose(vec)))
   do i = 1, nr
      rss(i) = rss(i) - dot_product(vec(i, :), sol(i, :))
   end do
   if (any(rss <= 0.0_dp)) call fl_error('Nonpositive profiled residual quadratic form')
   dens(:, k) = 0.5_dp*log1p_v(-phis(k)**2) - 0.5_dp*logdet_spd(mat) + 0.5_dp*logdet0 - &
      0.5_dp*(n - p)*log(rss/yy)
end do
end function angular_log_density

function compute_ar1_interval(g, responses, phi_max, cells, alpha, adaptive, delta, validate) result(r)
! compute_ar1_interval: intervals robust to an AR(1) error shape with |phi| <= phi_max: the largest
! pivot critical value over a fine phi grid (artanh-uniform cells, calibrated alpha), optionally
! restricted to the cells retained by the angular likelihood ratio (adaptive)
type(linear_hac_geometry_t), intent(in) :: g
real(dp), intent(in) :: responses(:, :)
real(dp), intent(in), optional :: phi_max, alpha, delta
integer, intent(in), optional :: cells
logical, intent(in), optional :: adaptive, validate
type(ar1_interval_t) :: r
real(dp), allocatable :: psi_edges(:), dens(:, :), mixture(:), q(:, :)
real(dp) :: pm, al, de, endpoint, half_width, corrected, allowance
integer :: nc, n, k, i
logical :: ad
pm = 0.7_dp; if (present(phi_max)) pm = phi_max
nc = 401; if (present(cells)) nc = cells
al = 0.05_dp; if (present(alpha)) al = alpha
ad = .false.; if (present(adaptive)) ad = adaptive
de = 0.01_dp; if (present(delta)) de = delta
if (present(validate)) then
   if (validate) call validate_geometry(g)
else
   call validate_geometry(g)
end if
if (.not. (al > 0.0_dp .and. al < 1.0_dp)) call fl_error('alpha must be finite and strictly between zero and one')
if (ad) then
   if (.not. (de > 0.0_dp .and. de < 1.0_dp)) call fl_error('delta must be finite and strictly between zero and one')
else
   de = 0.0_dp
end if
if (de >= al) call fl_error('adaptive delta must be smaller than alpha')
if (.not. (pm > 0.0_dp .and. pm < 1.0_dp)) call fl_error('phi_max must be finite and strictly between zero and one')
if (nc < 3) call fl_error('cells must be an integer at least three')
n = size(g%design, 1)
endpoint = atanh(pm)
allocate (psi_edges(nc + 1), r%phi_centres(nc), r%cell_critical_values(nc))
do k = 1, nc + 1
   psi_edges(k) = -endpoint + 2.0_dp*endpoint*(k - 1)/nc
end do
psi_edges(nc + 1) = endpoint
r%phi_centres = tanh(0.5_dp*(psi_edges(:nc) + psi_edges(2:)))
half_width = endpoint/nc
corrected = (al - de)*exp(-2.0_dp*n*half_width)
if (corrected <= 1.0e-9_dp) call fl_error('cells too coarse for stable calibration; increase cells')
q = symmetric_checked(g%quadratic, n, 'quadratic')
do k = 1, nc
   r%cell_critical_values(k) = gaussian_critical(g%linear, q, ar_covariance(n, r%phi_centres(k)), corrected)
end do
allocate (r%retained_cells(size(responses, 1), nc))
if (ad) then
   dens = angular_log_density(g%design, responses, r%phi_centres)
   allocate (mixture(size(responses, 1)))
   do i = 1, size(responses, 1)
      mixture(i) = logsumexp(dens(i, :)) - log(real(nc, dp))
   end do
   allowance = 2.0_dp*(n - size(g%design, 2))*half_width
   r%retained_cells = dens + allowance >= log(de) + spread(mixture, 2, nc)
   if (.not. all(any(r%retained_cells, dim=2))) call fl_error('Empty AR confidence cover')
else
   r%retained_cells = .true.
end if
allocate (r%critical_value(size(responses, 1)))
do i = 1, size(responses, 1)
   r%critical_value(i) = maxval(r%cell_critical_values, mask=r%retained_cells(i, :))
end do
call geometry_statistics(g, responses, r%estimate, r%standard_error)
r%lower = r%estimate - r%critical_value*r%standard_error
r%upper = r%estimate + r%critical_value*r%standard_error
r%phi_edges = tanh(psi_edges)
r%alpha = al
r%delta = de
r%calibration_alpha = corrected
r%adaptive = ad
end function compute_ar1_interval

end module fl_inference
