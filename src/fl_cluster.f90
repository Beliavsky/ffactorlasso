! Fortran translation of factorlasso by Artur Sepp, MIT License.
! Response clustering (cluster/_dependence.py, _hierarchical.py, _response.py and
! utils/_ewm.compute_ewm_covar):
!   dependence matrices: pairwise-complete Pearson (pandas DataFrame.corr), Spearman (Pearson of
!   average ranks), the EWMA correlation recursion, and the Gerber statistic;
!   the PC1-removal correlation transform; correlation-to-distance maps;
!   agglomerative linkage (scipy.cluster.hierarchy.linkage: single, complete, average, weighted,
!   centroid, median, ward via the Lance-Williams updates, merges sorted by height except for the
!   non-monotone centroid / median, and relabelled as scipy does) and flat clusters (fcluster 'distance' and 'maxclust', labels numbered left to right
!   from the root).
! Measures: DEP_PEARSON, DEP_SPEARMAN, DEP_GERBER; distance transforms: DT_ONE_MINUS_RHO, DT_CHORD,
! DT_ARCCOS; transforms: CT_NONE, CT_REMOVE_PC1.
module fl_cluster
use fl_kinds, only: dp, nan, is_nan, is_finite, fl_error
use fl_linalg, only: sym_eig
use fl_ewm, only: NB_FFILL, NB_DEFLATED_FFILL, NB_ZERO_FILL
implicit none
private
public :: DEP_PEARSON, DEP_SPEARMAN, DEP_GERBER, DT_ONE_MINUS_RHO, DT_CHORD, DT_ARCCOS, CT_NONE, CT_REMOVE_PC1, &
   compute_ewm_covar, normalised_ewm_weights, compute_gerber_matrix, pandas_corr, average_ranks, &
   compute_dependence_matrix, pc1_result_t, remove_first_principal_component, apply_cluster_correlation_transform, &
   corr_to_distance, linkage, fcluster_distance, fcluster_maxclust, linkage_and_cut, compute_clusters_from_corr_matrix, &
   prepared_response_dependence, linkage_method_valid

integer, parameter :: DEP_PEARSON = 1, DEP_SPEARMAN = 2, DEP_GERBER = 3
integer, parameter :: DT_ONE_MINUS_RHO = 1, DT_CHORD = 2, DT_ARCCOS = 3
integer, parameter :: CT_NONE = 0, CT_REMOVE_PC1 = 1
real(dp), parameter :: CORRELATION_TOLERANCE = 1.0e-10_dp, RESIDUAL_VARIANCE_FLOOR = 1.0e-12_dp

type :: pc1_result_t
   ! ClusterCorrelationTransformResult
   real(dp), allocatable :: correlation(:, :)
   real(dp) :: removed_eigenvalue = 0.0_dp, removed_variance_share = 0.0_dp, minimum_residual_variance = 1.0_dp, &
      eigengap = 0.0_dp
   logical :: dominant_component_unique = .true.
   integer :: missing_offdiagonal_pairs = 0
   logical, allocatable :: isolated(:)
end type pc1_result_t

contains

! ======================================================================== dependence

function compute_ewm_covar(a, span, ewm_lambda, is_corr, nan_backfill) result(covar)
! compute_ewm_covar (b = a, covar0 = 0): the EWMA recursion of outer products a_t a_t', NaN
! products replaced by the previous value (FFILL), lambda times it, or zero; optionally normalised
! to a correlation (unit diagonal where the variance is not positive; identity when all vanish)
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: span, ewm_lambda
logical, intent(in), optional :: is_corr
integer, intent(in), optional :: nan_backfill
real(dp) :: covar(size(a, 2), size(a, 2))
real(dp) :: last(size(a, 2), size(a, 2)), new(size(a, 2), size(a, 2)), d(size(a, 2)), inv_vol(size(a, 2))
real(dp) :: lam
integer :: t, nb, j
logical :: corr
lam = 0.94_dp; if (present(ewm_lambda)) lam = ewm_lambda
if (present(span)) lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
corr = .false.; if (present(is_corr)) corr = is_corr
nb = NB_FFILL; if (present(nan_backfill)) nb = nan_backfill
last = 0.0_dp
do t = 1, size(a, 1)
   new = (1.0_dp - lam)*spread(a(t, :), 2, size(a, 2))*spread(a(t, :), 1, size(a, 2)) + lam*last
   select case (nb)
   case (NB_FFILL)
      where (is_finite(new)) last = new
   case (NB_DEFLATED_FFILL)
      last = merge(new, lam*last, is_finite(new))
   case default
      last = merge(new, 0.0_dp, is_finite(new))
   end select
end do
if (corr) then
   do j = 1, size(a, 2)
      d(j) = last(j, j)
   end do
   if (sum(d, mask=.not. is_nan(d)) > 1.0e-10_dp) then
      inv_vol = 0.0_dp
      where (d > 1.0e-12_dp) inv_vol = 1.0_dp/sqrt(d)
      covar = last*spread(inv_vol, 2, size(a, 2))*spread(inv_vol, 1, size(a, 2))
      do j = 1, size(a, 2)
         if (.not. d(j) > 1.0e-12_dp) covar(j, j) = 1.0_dp
      end do
   else
      covar = 0.0_dp
      do j = 1, size(a, 2)
         covar(j, j) = 1.0_dp
      end do
   end if
else
   covar = last
end if
end function compute_ewm_covar

function normalised_ewm_weights(n_obs, span) result(w)
! _normalised_ewm_weights: EWMA weights lambda^age normalised to one (uniform without a span)
integer, intent(in) :: n_obs
real(dp), intent(in), optional :: span
real(dp) :: w(n_obs)
real(dp) :: lam
integer :: i
if (n_obs <= 0) call fl_error('n_obs must be positive')
if (.not. present(span)) then
   w = 1.0_dp/n_obs
   return
end if
lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
w = [(lam**(n_obs - i), i=1, n_obs)]
if (.not. is_finite(sum(w)) .or. sum(w) <= 0.0_dp) call fl_error('degenerate EWMA weights for span')
w = w/sum(w)
end function normalised_ewm_weights

function compute_gerber_matrix(a, span, gerber_threshold) result(g)
! compute_gerber_matrix: the (EWMA-weighted) Gerber statistic with threshold c * sigma, NaN-aware
real(dp), intent(in) :: a(:, :)
real(dp), intent(in), optional :: span, gerber_threshold
real(dp) :: g(size(a, 2), size(a, 2))
real(dp) :: w(size(a, 1)), filled(size(a, 1), size(a, 2)), vf(size(a, 1), size(a, 2)), sgn(size(a, 1), size(a, 2)), &
   noise(size(a, 1), size(a, 2)), wsum(size(a, 2)), mean(size(a, 2)), var(size(a, 2)), thr(size(a, 2)), &
   num(size(a, 2), size(a, 2)), pw(size(a, 2), size(a, 2)), bn(size(a, 2), size(a, 2)), den(size(a, 2), size(a, 2))
logical :: valid(size(a, 1), size(a, 2)), up(size(a, 1), size(a, 2)), down(size(a, 1), size(a, 2))
real(dp) :: c
integer :: j, n
c = 0.5_dp; if (present(gerber_threshold)) c = gerber_threshold
if (.not. (c >= 0.0_dp .and. c <= 1.0_dp)) call fl_error('gerber_threshold must lie in [0, 1]')
n = size(a, 2)
if (present(span)) then
   w = normalised_ewm_weights(size(a, 1), span)
else
   w = normalised_ewm_weights(size(a, 1))
end if
valid = is_finite(a)
filled = merge(a, 0.0_dp, valid)
vf = merge(1.0_dp, 0.0_dp, valid)
wsum = matmul(w, vf)
mean = 0.0_dp
var = 0.0_dp
do j = 1, n
   if (wsum(j) > 0.0_dp) then
      mean(j) = dot_product(w, filled(:, j)*vf(:, j))/wsum(j)
      var(j) = dot_product(w, ((filled(:, j) - mean(j))*vf(:, j))**2)/wsum(j)
   end if
end do
thr = c*sqrt(max(var, 0.0_dp))
up = valid .and. filled >= spread(thr, 1, size(a, 1))
down = valid .and. filled <= -spread(thr, 1, size(a, 1))
sgn = merge(1.0_dp, 0.0_dp, up) - merge(1.0_dp, 0.0_dp, down)
noise = merge(1.0_dp, 0.0_dp, valid .and. .not. up .and. .not. down)
num = matmul(transpose(sgn*spread(w, 2, n)), sgn)
pw = matmul(transpose(vf*spread(w, 2, n)), vf)
bn = matmul(transpose(noise*spread(w, 2, n)), noise)
den = pw - bn
g = 0.0_dp
where (den > 0.0_dp) g = num/den
g = 0.5_dp*(g + transpose(g))
do j = 1, n
   g(j, j) = 1.0_dp
end do
g = min(max(g, -1.0_dp), 1.0_dp)
end function compute_gerber_matrix

function pandas_corr(a, min_periods) result(c)
! DataFrame.corr(min_periods): pairwise-complete Pearson by Welford's recursion (pandas nancorr);
! NaN with fewer than min_periods (default 1) common observations or a zero variance
real(dp), intent(in) :: a(:, :)
integer, intent(in), optional :: min_periods
real(dp) :: c(size(a, 2), size(a, 2))
integer :: minp
real(dp) :: meanx, meany, ssx, ssy, cxy, dx, dy, vx, vy, divisor
logical :: valid(size(a, 1), size(a, 2))
integer :: xi, yi, i, nobs
minp = 1; if (present(min_periods)) minp = max(min_periods, 1)
valid = is_finite(a)
do xi = 1, size(a, 2)
   do yi = 1, xi
      nobs = 0
      meanx = 0.0_dp; meany = 0.0_dp; ssx = 0.0_dp; ssy = 0.0_dp; cxy = 0.0_dp
      do i = 1, size(a, 1)
         if (.not. (valid(i, xi) .and. valid(i, yi))) cycle
         vx = a(i, xi)
         vy = a(i, yi)
         nobs = nobs + 1
         dx = vx - meanx
         dy = vy - meany
         meanx = meanx + dx/nobs
         meany = meany + dy/nobs
         ssx = ssx + (vx - meanx)*dx
         ssy = ssy + (vy - meany)*dy
         cxy = cxy + (vx - meanx)*dy
      end do
      if (nobs < max(minp, 2)) then
         c(xi, yi) = nan()
      else
         divisor = sqrt(ssx*ssy)
         if (divisor /= 0.0_dp) then
            c(xi, yi) = cxy/divisor
         else
            c(xi, yi) = nan()
         end if
      end if
      c(yi, xi) = c(xi, yi)
   end do
end do
end function pandas_corr

function average_ranks(a) result(r)
! DataFrame.rank(): average ranks of the finite values of each column, NaN kept
real(dp), intent(in) :: a(:, :)
real(dp) :: r(size(a, 1), size(a, 2))
integer :: j, i, k, lo, hi
integer, allocatable :: idx(:)
real(dp), allocatable :: v(:)
r = nan()
do j = 1, size(a, 2)
   idx = pack([(i, i=1, size(a, 1))], is_finite(a(:, j)))
   v = a(idx, j)
   call sort_by_value(v, idx)
   lo = 1
   do while (lo <= size(v))
      hi = lo
      do while (hi < size(v))
         if (v(hi + 1) /= v(lo)) exit
         hi = hi + 1
      end do
      do k = lo, hi
         r(idx(k), j) = 0.5_dp*(lo + hi)
      end do
      lo = hi + 1
   end do
end do
end function average_ranks

subroutine sort_by_value(v, idx)
! stable insertion sort of v carrying idx
real(dp), intent(inout) :: v(:)
integer, intent(inout) :: idx(:)
real(dp) :: tv
integer :: i, j, ti
do i = 2, size(v)
   tv = v(i)
   ti = idx(i)
   j = i - 1
   do while (j >= 1)
      if (v(j) <= tv) exit
      v(j + 1) = v(j)
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   v(j + 1) = tv
   idx(j + 1) = ti
end do
end subroutine sort_by_value

function compute_dependence_matrix(a, dependence_measure, span, gerber_threshold, nan_backfill) result(c)
! compute_dependence_matrix: Pearson / Spearman (sample correlation without a span, the EWMA
! correlation with one) or Gerber
real(dp), intent(in) :: a(:, :)
integer, intent(in), optional :: dependence_measure, nan_backfill
real(dp), intent(in), optional :: span, gerber_threshold
real(dp) :: c(size(a, 2), size(a, 2))
real(dp) :: b(size(a, 1), size(a, 2))
integer :: dm
dm = DEP_PEARSON; if (present(dependence_measure)) dm = dependence_measure
if (dm < DEP_PEARSON .or. dm > DEP_GERBER) call fl_error('dependence_measure must be pearson, spearman or gerber')
if (dm == DEP_GERBER) then
   c = compute_gerber_matrix(a, span, gerber_threshold)
   return
end if
b = a
if (dm == DEP_SPEARMAN) b = average_ranks(a)
if (.not. present(span)) then
   c = pandas_corr(b)
else
   c = compute_ewm_covar(b, span=span, is_corr=.true., nan_backfill=nan_backfill)
end if
end function compute_dependence_matrix

function prepared_response_dependence(y_np, valid, dependence_measure, span, gerber_threshold) result(c)
! prepared_response_dependence: the dependence of the solver panel with missing cells restored to NaN
real(dp), intent(in) :: y_np(:, :), valid(:, :)
integer, intent(in) :: dependence_measure
real(dp), intent(in), optional :: span, gerber_threshold
real(dp) :: c(size(y_np, 2), size(y_np, 2))
c = compute_dependence_matrix(merge(y_np, nan(), valid > 0.0_dp), dependence_measure, span, gerber_threshold)
end function prepared_response_dependence

! ======================================================================== correlation transform

subroutine validated_correlation(corr, values, missing_pairs)
! _validated_clustering_correlation: NaN pairs zeroed, symmetrised, unit diagonal, clipped
real(dp), intent(in) :: corr(:, :)
real(dp), allocatable, intent(out) :: values(:, :)
integer, intent(out) :: missing_pairs
logical, allocatable :: missing(:, :)
integer :: n, i, j
n = size(corr, 1)
if (size(corr, 2) /= n) call fl_error('corr_matrix must be square')
if (n == 0) call fl_error('corr_matrix must contain at least one asset')
do i = 1, n
   if (.not. is_finite(corr(i, i))) call fl_error('corr_matrix diagonal must be finite')
end do
values = corr
missing = is_nan(values)
missing = missing .or. transpose(missing)
missing_pairs = 0
do j = 1, n
   do i = 1, j - 1
      if (missing(i, j)) missing_pairs = missing_pairs + 1
      if (.not. is_finite(values(i, j)) .and. .not. is_nan(values(i, j))) &
         call fl_error('corr_matrix off-diagonal values must be finite or NaN')
   end do
end do
where (missing) values = 0.0_dp
values = 0.5_dp*(values + transpose(values))
do i = 1, n
   values(i, i) = 1.0_dp
end do
if (maxval(abs(values)) > 1.0_dp + CORRELATION_TOLERANCE) &
   call fl_error('corr_matrix contains a correlation materially outside [-1, 1]')
values = min(max(values, -1.0_dp), 1.0_dp)
end subroutine validated_correlation

function remove_first_principal_component(corr) result(r)
! remove_first_principal_component: the residual correlation after the dominant eigenvector
real(dp), intent(in) :: corr(:, :)
type(pc1_result_t) :: r
real(dp), allocatable :: values(:, :), ev(:), vec(:, :), residual(:, :), rv(:), scale(:)
logical, allocatable :: active(:)
integer :: n, i, j
call validated_correlation(corr, values, r%missing_offdiagonal_pairs)
n = size(values, 1)
if (n == 1) then
   r%correlation = reshape([1.0_dp], [1, 1])
   r%eigengap = nan()
   allocate (r%isolated(1))
   r%isolated = .false.
   return
end if
allocate (ev(n), vec(n, n))
call sym_eig(values, ev, vec)
r%removed_eigenvalue = ev(n)
residual = values - ev(n)*spread(vec(:, n), 2, n)*spread(vec(:, n), 1, n)
residual = 0.5_dp*(residual + transpose(residual))
allocate (rv(n))
do i = 1, n
   rv(i) = residual(i, i)
end do
r%minimum_residual_variance = minval(rv)
if (r%minimum_residual_variance < -CORRELATION_TOLERANCE) &
   call fl_error('PC1 removal produced a materially negative residual variance')
rv = max(rv, 0.0_dp)
active = rv > RESIDUAL_VARIANCE_FLOOR
allocate (r%correlation(n, n))
r%correlation = 0.0_dp
scale = sqrt(rv)
do j = 1, n
   do i = 1, n
      if (active(i) .and. active(j)) r%correlation(i, j) = residual(i, j)/(scale(i)*scale(j))
   end do
end do
r%correlation = 0.5_dp*(r%correlation + transpose(r%correlation))
do i = 1, n
   r%correlation(i, i) = 1.0_dp
end do
if (maxval(abs(r%correlation)) > 1.0_dp + CORRELATION_TOLERANCE) &
   call fl_error('PC1 removal produced a correlation materially outside [-1, 1]')
r%correlation = min(max(r%correlation, -1.0_dp), 1.0_dp)
r%eigengap = ev(n) - ev(n - 1)
r%dominant_component_unique = r%eigengap > CORRELATION_TOLERANCE*max(1.0_dp, abs(ev(n)))
r%removed_variance_share = ev(n)/real(n, dp)
r%isolated = .not. active
end function remove_first_principal_component

function apply_cluster_correlation_transform(corr, transform) result(c)
real(dp), intent(in) :: corr(:, :)
integer, intent(in) :: transform
real(dp), allocatable :: c(:, :)
type(pc1_result_t) :: r
select case (transform)
case (CT_NONE)
   c = corr
case (CT_REMOVE_PC1)
   r = remove_first_principal_component(corr)
   c = r%correlation
case default
   call fl_error('cluster correlation transform must be none or remove_pc1')
end select
end function apply_cluster_correlation_transform

function corr_to_distance(corr, distance_transform) result(d)
! _corr_to_distance: 1 - rho, sqrt(2 (1 - rho)) or arccos(rho), zero diagonal
real(dp), intent(in) :: corr(:, :)
integer, intent(in), optional :: distance_transform
real(dp) :: d(size(corr, 1), size(corr, 2))
real(dp) :: rho(size(corr, 1), size(corr, 2))
integer :: dt, i
dt = DT_ONE_MINUS_RHO; if (present(distance_transform)) dt = distance_transform
rho = min(max(corr, -1.0_dp), 1.0_dp)
select case (dt)
case (DT_ONE_MINUS_RHO)
   d = 1.0_dp - rho
case (DT_CHORD)
   d = sqrt(max(2.0_dp*(1.0_dp - rho), 0.0_dp))
case (DT_ARCCOS)
   d = acos(rho)
case default
   call fl_error('distance_transform must be one_minus_rho, chord or arccos')
end select
do i = 1, size(d, 1)
   d(i, i) = 0.0_dp
end do
end function corr_to_distance

! ======================================================================== linkage and flat clusters

logical function linkage_method_valid(method)
character(len=*), intent(in) :: method
select case (method)
case ('single', 'complete', 'average', 'weighted', 'centroid', 'median', 'ward')
   linkage_method_valid = .true.
case default
   linkage_method_valid = .false.
end select
end function linkage_method_valid

function linkage(dist, method) result(z)
! scipy.cluster.hierarchy.linkage of a square distance matrix: repeatedly merge the closest pair of
! active clusters with the Lance-Williams update of the method, then sort the merges by height
! (stable) and relabel them (cluster n + i for merge i, smaller id first, size in column 4)
real(dp), intent(in) :: dist(:, :)
character(len=*), intent(in) :: method
real(dp), allocatable :: z(:, :)
real(dp), allocatable :: d(:, :), heights(:)
integer, allocatable :: sizes(:), ra(:), rb(:), order(:), parent(:)
logical, allocatable :: active(:)
real(dp) :: best, dij, dik, djk, ni, nj, nk, dnew
integer :: n, step, i, j, k, bi, bj, xr, yr, nxt
n = size(dist, 1)
if (.not. linkage_method_valid(method)) call fl_error('linkage_method must be single, complete, average, '// &
   'weighted, centroid, median or ward')
allocate (z(n - 1, 4), heights(n - 1), ra(n - 1), rb(n - 1), sizes(n), active(n))
d = dist
sizes = 1
active = .true.
do step = 1, n - 1
   best = huge(1.0_dp)
   bi = 0
   bj = 0
   do j = 1, n
      if (.not. active(j)) cycle
      do i = 1, j - 1
         if (.not. active(i)) cycle
         if (d(i, j) < best .or. bi == 0) then
            best = d(i, j)
            bi = i
            bj = j
         end if
      end do
   end do
   ra(step) = bi
   rb(step) = bj
   heights(step) = best
   ni = sizes(bi)
   nj = sizes(bj)
   dij = d(bi, bj)
   do k = 1, n
      if (.not. active(k) .or. k == bi .or. k == bj) cycle
      nk = sizes(k)
      dik = d(bi, k)
      djk = d(bj, k)
      select case (method)
      case ('single')
         dnew = min(dik, djk)
      case ('complete')
         dnew = max(dik, djk)
      case ('average')
         dnew = (ni*dik + nj*djk)/(ni + nj)
      case ('weighted')
         dnew = 0.5_dp*(dik + djk)
      case ('centroid')
         dnew = sqrt(max(((ni*dik**2 + nj*djk**2) - ni*nj*dij**2/(ni + nj))/(ni + nj), 0.0_dp))
      case ('median')
         dnew = sqrt(max(0.5_dp*dik**2 + 0.5_dp*djk**2 - 0.25_dp*dij**2, 0.0_dp))
      case default
         dnew = sqrt(max(((ni + nk)*dik**2 + (nj + nk)*djk**2 - nk*dij**2)/(ni + nj + nk), 0.0_dp))
      end select
      d(bj, k) = dnew
      d(k, bj) = dnew
   end do
   active(bi) = .false.
   sizes(bj) = sizes(bi) + sizes(bj)
end do
! stable sort by height (not for centroid / median, whose heights may invert: scipy keeps the order
! of the merges), then scipy's label()
allocate (order(n - 1))
order = [(i, i=1, n - 1)]
if (method /= 'centroid' .and. method /= 'median') call stable_order(heights, order)
allocate (parent(2*n - 1))
parent = [(i - 1, i=1, 2*n - 1)]          ! 0-based ids
sizes = 1
nxt = n
block
   integer :: csize(0:2*n - 2)
   csize = 1
   do step = 1, n - 1
      xr = find(ra(order(step)) - 1)
      yr = find(rb(order(step)) - 1)
      z(step, 1) = real(min(xr, yr), dp)
      z(step, 2) = real(max(xr, yr), dp)
      z(step, 3) = heights(order(step))
      csize(nxt) = csize(xr) + csize(yr)
      z(step, 4) = real(csize(nxt), dp)
      parent(xr + 1) = nxt
      parent(yr + 1) = nxt
      nxt = nxt + 1
   end do
end block
contains
   recursive integer function find(x) result(root)
   integer, intent(in) :: x
   if (parent(x + 1) == x) then
      root = x
   else
      root = find(parent(x + 1))
   end if
   end function find
end function linkage

subroutine stable_order(v, order)
real(dp), intent(in) :: v(:)
integer, intent(inout) :: order(:)
integer :: i, j, t
do i = 2, size(order)
   t = order(i)
   j = i - 1
   do while (j >= 1)
      if (v(order(j)) <= v(t)) exit
      order(j + 1) = order(j)
      j = j - 1
   end do
   order(j + 1) = t
end do
end subroutine stable_order

function max_dists(z) result(md)
! get_max_dist_for_each_cluster: the largest merge height within each subtree
real(dp), intent(in) :: z(:, :)
real(dp) :: md(size(z, 1))
integer :: i, n, a, b
n = size(z, 1) + 1
do i = 1, size(z, 1)
   md(i) = z(i, 3)
   a = nint(z(i, 1))
   b = nint(z(i, 2))
   if (a >= n) md(i) = max(md(i), md(a - n + 1))
   if (b >= n) md(i) = max(md(i), md(b - n + 1))
end do
end function max_dists

function flat_clusters(z, md, threshold) result(labels)
! cluster_monocrit: depth-first from the root, left child first; a subtree whose max height is at
! most the threshold becomes the next flat cluster
real(dp), intent(in) :: z(:, :), md(:), threshold
integer :: labels(size(z, 1) + 1)
integer :: n, ncl
n = size(z, 1) + 1
ncl = 0
labels = 0
if (n == 1) then
   labels = 1
   return
end if
call visit(2*n - 2)
contains
   recursive subroutine visit(node)
   integer, intent(in) :: node
   integer :: row
   if (node < n) then
      ncl = ncl + 1
      labels(node + 1) = ncl
      return
   end if
   row = node - n + 1
   if (md(row) <= threshold) then
      ncl = ncl + 1
      call mark(node)
   else
      ! scipy's cluster_monocrit descends the non-leaf children first (left, then right) and
      ! numbers singleton leaf children afterwards
      if (nint(z(row, 1)) >= n) call visit(nint(z(row, 1)))
      if (nint(z(row, 2)) >= n) call visit(nint(z(row, 2)))
      if (nint(z(row, 1)) < n) call visit(nint(z(row, 1)))
      if (nint(z(row, 2)) < n) call visit(nint(z(row, 2)))
   end if
   end subroutine visit
   recursive subroutine mark(node)
   integer, intent(in) :: node
   integer :: row
   if (node < n) then
      labels(node + 1) = ncl
   else
      row = node - n + 1
      call mark(nint(z(row, 1)))
      call mark(nint(z(row, 2)))
   end if
   end subroutine mark
end function flat_clusters

function fcluster_distance(z, t) result(labels)
real(dp), intent(in) :: z(:, :), t
integer :: labels(size(z, 1) + 1)
labels = flat_clusters(z, max_dists(z), t)
end function fcluster_distance

function fcluster_maxclust(z, k) result(labels)
! fcluster(criterion='maxclust'): the smallest subtree height threshold giving at most k clusters
integer, intent(in) :: k
real(dp), intent(in) :: z(:, :)
integer :: labels(size(z, 1) + 1)
real(dp) :: md(size(z, 1)), s(size(z, 1))
integer :: order(size(z, 1)), i
md = max_dists(z)
if (k >= size(z, 1) + 1) then
   labels = [(i, i=1, size(z, 1) + 1)]
   return
end if
order = [(i, i=1, size(md))]
call stable_order(md, order)
s = md(order)
do i = 1, size(s)
   labels = flat_clusters(z, md, s(i))
   if (maxval(labels) <= k) return
end do
end function fcluster_maxclust

subroutine linkage_and_cut(dist, method, cutoff_fraction, labels, z, cutoff, n_clusters)
! linkage_and_cut: the dendrogram and its cut at cutoff_fraction * max distance, or into at most
! n_clusters clusters (cutoff = the height of the last merge kept)
real(dp), intent(in) :: dist(:, :), cutoff_fraction
character(len=*), intent(in) :: method
integer, allocatable, intent(out) :: labels(:)
real(dp), allocatable, intent(out) :: z(:, :)
real(dp), intent(out) :: cutoff
integer, intent(in), optional :: n_clusters
integer :: n, n_merges, i, j, nu
real(dp) :: dmax
n = size(dist, 1)
z = linkage(dist, method)
if (.not. present(n_clusters)) then
   dmax = 0.0_dp
   do j = 1, n
      do i = 1, j - 1
         dmax = max(dmax, dist(i, j))
      end do
   end do
   cutoff = cutoff_fraction*dmax
   labels = fcluster_distance(z, cutoff)
else
   labels = fcluster_maxclust(z, n_clusters)
   nu = maxval(labels)
   n_merges = n - nu
   if (n_merges > 0) then
      cutoff = z(n_merges, 3)
   else
      cutoff = 0.0_dp
   end if
end if
end subroutine linkage_and_cut

subroutine compute_clusters_from_corr_matrix(corr, labels, z, cutoff, cutoff_fraction, linkage_method, &
   distance_transform, n_clusters)
! compute_clusters_from_corr_matrix: NaN correlations count as zero; one asset is its own cluster
real(dp), intent(in) :: corr(:, :)
integer, allocatable, intent(out) :: labels(:)
real(dp), allocatable, intent(out) :: z(:, :)
real(dp), intent(out) :: cutoff
real(dp), intent(in), optional :: cutoff_fraction
character(len=*), intent(in), optional :: linkage_method
integer, intent(in), optional :: distance_transform, n_clusters
real(dp) :: cf
character(len=16) :: lm
integer :: n
cf = 0.5_dp; if (present(cutoff_fraction)) cf = cutoff_fraction
lm = 'ward'; if (present(linkage_method)) lm = linkage_method
if (.not. (cf > 0.0_dp .and. cf <= 1.0_dp)) call fl_error('cutoff_fraction must lie in (0, 1]')
if (.not. linkage_method_valid(trim(lm))) call fl_error('linkage_method must be single, complete, average, '// &
   'weighted, centroid, median or ward')
n = size(corr, 1)
if (present(n_clusters)) then
   if (n_clusters < 1) call fl_error('n_clusters must be at least 1')
end if
if (n == 1) then
   labels = [1]
   allocate (z(0, 4))
   cutoff = 0.0_dp
   return
end if
if (present(n_clusters)) then
   call linkage_and_cut(corr_to_distance(merge(corr, 0.0_dp, .not. is_nan(corr)), distance_transform), trim(lm), cf, &
      labels, z, cutoff, min(n_clusters, n))
else
   call linkage_and_cut(corr_to_distance(merge(corr, 0.0_dp, .not. is_nan(corr)), distance_transform), trim(lm), cf, &
      labels, z, cutoff)
end if
end subroutine compute_clusters_from_corr_matrix

end module fl_cluster
