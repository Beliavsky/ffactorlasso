! Fortran translation of factorlasso by Artur Sepp, MIT License.
! inference/_wls.py and inference/_sandwich.py: weighted least squares with Bartlett (Newey-West)
! HAC standard errors on the observed rows, the regression behind the expert prior bounds, the
! competitor geometry and the inference modules.
module fl_wls
use fl_kinds, only: dp, nan, is_finite, fl_error
use fl_linalg, only: svd_jacobi
implicit none
private
public :: wls_hac_t, lag_covariance_diag, lag_covariance, compute_wls_hac_statistics

type :: wls_hac_t
   ! WlsHacStatistics: coefficients (intercept first when fitted), HAC standard errors, optional
   ! covariance and influence, sample sizes and the status 'ok', 'insufficient_observations' or
   ! 'rank_deficient'
   real(dp), allocatable :: coefficients(:), standard_error(:), covariance(:, :), influence(:, :)
   integer :: observations = 0, calendar_gaps = 0, hac_lags = 0
   real(dp) :: effective_n = 0.0_dp, condition_number = 0.0_dp
   character(len=32) :: status = 'ok'
end type wls_hac_t

contains

function lag_covariance_diag(influence, hac_lags) result(v)
! lag_covariance(..., diagonal=True): sum_t z_t^2 + 2 sum_l (1 - l/(L+1)) sum_t z_t z_{t-l}
real(dp), intent(in) :: influence(:, :)
integer, intent(in) :: hac_lags
real(dp) :: v(size(influence, 2))
integer :: lag, n, j
real(dp) :: w
n = size(influence, 1)
do j = 1, size(influence, 2)
   v(j) = sum(influence(:, j)**2)
end do
do lag = 1, min(hac_lags, n - 1)
   w = 1.0_dp - real(lag, dp)/(hac_lags + 1)
   do j = 1, size(influence, 2)
      v(j) = v(j) + 2.0_dp*w*sum(influence(lag + 1:, j)*influence(:n - lag, j))
   end do
end do
end function lag_covariance_diag

function lag_covariance(influence, hac_lags) result(v)
! lag_covariance: Z'Z + sum_l (1 - l/(L+1)) (Z_l' Z_{-l} + transpose)
real(dp), intent(in) :: influence(:, :)
integer, intent(in) :: hac_lags
real(dp) :: v(size(influence, 2), size(influence, 2))
real(dp), allocatable :: cross(:, :)
integer :: lag, n
real(dp) :: w
n = size(influence, 1)
v = matmul(transpose(influence), influence)
do lag = 1, min(hac_lags, n - 1)
   w = 1.0_dp - real(lag, dp)/(hac_lags + 1)
   cross = matmul(transpose(influence(lag + 1:, :)), influence(:n - lag, :))
   v = v + w*(cross + transpose(cross))
end do
end function lag_covariance

function compute_wls_hac_statistics(x, y, weights, hac_lags, min_periods, fit_intercept, &
   return_covariance, return_influence) result(r)
! compute_wls_hac_statistics: rows with finite x, y and positive weight are used; weights are
! scaled to a maximum of one; with an intercept the data are centred on the last valid row and
! then on the weighted means; the scaled design is solved by SVD, the influence functions give the
! HAC variance (times n/(n - p)); estimates and standard errors are returned in original units
real(dp), intent(in) :: x(:, :), y(:)
real(dp), intent(in), optional :: weights(:)
integer, intent(in), optional :: hac_lags, min_periods
logical, intent(in), optional :: fit_intercept, return_covariance, return_influence
type(wls_hac_t) :: r
real(dp), allocatable :: w(:), ox(:, :), oy(:), design(:, :), response(:), root(:), wd(:, :), u(:, :), &
   s(:), v(:, :), coef(:), bread(:, :), resid(:), scores(:, :), infl(:, :), variance(:), scales(:), &
   x_mean(:), x_offset(:), ii(:), oinfl(:, :), od(:, :), us(:, :), ss(:), vs(:, :)
logical, allocatable :: valid(:)
integer, allocatable :: pos(:)
integer :: hl, mp, t, m, p, n, start, i, j, k
real(dp) :: y_mean, y_offset, wsum, iv
logical :: fi, rc, ri
t = size(x, 1)
m = size(x, 2)
if (size(y) /= t .or. t == 0) call fl_error('x and y must have shapes (T, M) and (T,) with T > 0')
hl = 0; if (present(hac_lags)) hl = hac_lags
mp = 3; if (present(min_periods)) mp = min_periods
if (hl < 0 .or. mp < 0) call fl_error('hac_lags and min_periods must be nonnegative integers')
fi = .true.; if (present(fit_intercept)) fi = fit_intercept
rc = .false.; if (present(return_covariance)) rc = return_covariance
ri = .false.; if (present(return_influence)) ri = return_influence
p = m + merge(1, 0, fi)
if (p == 0) call fl_error('at least one coefficient is required')
allocate (w(t))
w = 1.0_dp
if (present(weights)) then
   if (size(weights) /= t .or. any(.not. is_finite(weights)) .or. any(weights < 0.0_dp)) &
      call fl_error('weights must be finite, nonnegative and match rows')
   w = weights
end if
allocate (valid(t))
do i = 1, t
   valid(i) = all(is_finite(x(i, :))) .and. is_finite(y(i)) .and. w(i) > 0.0_dp
end do
w = merge(w, 0.0_dp, valid)
n = count(valid)
pos = pack([(i, i=1, t)], valid)
r%calendar_gaps = 0
if (n > 0) then
   r%calendar_gaps = pos(n) - pos(1) + 1 - n
   w = w/maxval(w)
   r%effective_n = sum(w)**2/dot_product(w, w)
else
   r%effective_n = 0.0_dp
end if
r%observations = n
r%hac_lags = hl
r%condition_number = nan()
allocate (r%coefficients(p), r%standard_error(p))
r%coefficients = nan()
r%standard_error = nan()
if (n < max(3, mp) .or. n <= p) then
   call unidentified('insufficient_observations')
   return
end if
ox = x(pos, :)
oy = y(pos)
allocate (x_mean(m), x_offset(m))
x_mean = 0.0_dp
y_mean = 0.0_dp
wsum = sum(w(pos))
if (fi) then
   do j = 1, m
      ox(:, j) = ox(:, j) - x(pos(n), j)
   end do
   oy = oy - y(pos(n))
   do j = 1, m
      x_offset(j) = sum(w(pos)*ox(:, j))/wsum
   end do
   y_offset = sum(w(pos)*oy)/wsum
   x_mean = x(pos(n), :) + x_offset
   y_mean = y(pos(n)) + y_offset
   do j = 1, m
      ox(:, j) = ox(:, j) - x_offset(j)
   end do
   oy = oy - y_offset
end if
allocate (scales(m))
do j = 1, m
   scales(j) = sqrt(sum(w(pos)*ox(:, j)**2)/wsum)
end do
if (any(scales == 0.0_dp)) then
   call unidentified('rank_deficient')
   return
end if
start = merge(1, 0, fi)
allocate (design(t, p), response(t))
design = 0.0_dp
response = 0.0_dp
if (fi) design(pos, 1) = 1.0_dp
do j = 1, m
   design(pos, start + j) = ox(:, j)/scales(j)
end do
response(pos) = oy
root = sqrt(w)
wd = design*spread(root, 2, p)
allocate (u(t, p), s(p), v(p, p))
call svd_jacobi(wd, u, s, v)
if (minval(s) <= maxval(s)*max(t, p)*epsilon(1.0_dp)) then
   call unidentified('rank_deficient')
   return
end if
allocate (coef(p), bread(p, p))
coef = 0.0_dp
do k = 1, p
   coef = coef + v(:, k)*(dot_product(u(:, k), root*response)/s(k))
end do
bread = 0.0_dp
do k = 1, p
   do j = 1, p
      bread(:, j) = bread(:, j) + v(:, k)*v(j, k)/s(k)**2
   end do
end do
resid = response - matmul(design, coef)
scores = design*spread(w*resid, 2, p)
infl = matmul(scores, bread)
variance = lag_covariance_diag(infl, hl)*n/(n - p)
r%coefficients = coef
r%coefficients(start + 1:) = coef(start + 1:)/scales
r%standard_error = sqrt(max(variance, 0.0_dp))
r%standard_error(start + 1:) = r%standard_error(start + 1:)/scales
if (fi) then
   r%coefficients(1) = r%coefficients(1) + y_mean - dot_product(x_mean, r%coefficients(2:))
   ii = infl(:, 1) - matmul(infl(:, 2:), x_mean/scales)
   iv = sum(lag_covariance_diag(reshape(ii, [t, 1]), hl))*n/(n - p)
   r%standard_error(1) = sqrt(max(iv, 0.0_dp))
end if
if (rc .or. ri) then
   oinfl = infl
   do j = 1, m
      oinfl(:, start + j) = oinfl(:, start + j)/scales(j)
   end do
   if (fi) oinfl(:, 1) = ii
end if
if (rc) r%covariance = lag_covariance(oinfl, hl)*n/(n - p)
if (ri) then
   r%influence = oinfl*sqrt(real(n, dp)/(n - p))
   allocate (od(n, p))
   if (fi) then
      od(:, 1) = 1.0_dp
      od(:, 2:) = x(pos, :)
   else
      od = x(pos, :)
   end if
   od = od*spread(sqrt(w(pos)), 2, p)
   allocate (us(n, p), ss(p), vs(p, p))
   call svd_jacobi(od, us, ss, vs)
   r%condition_number = maxval(ss)/minval(ss)
end if
r%status = 'ok'
contains
   subroutine unidentified(status)
   character(len=*), intent(in) :: status
   r%status = status
   if (rc) then
      allocate (r%covariance(p, p))
      r%covariance = nan()
   end if
   if (ri) then
      allocate (r%influence(t, p))
      r%influence = nan()
   end if
   end subroutine unidentified
end function compute_wls_hac_statistics

end module fl_wls
