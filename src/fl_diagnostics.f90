! Fortran translation of factorlasso by Artur Sepp, MIT License.
! diagnostics/_residuals.py: residual diagonality of a factor model (the sphericity statistic
! nu * sum of squared off-diagonal residual correlations against its chi-square null, the top
! eigenvalue against the Marchenko-Pastur edge), the dominant components of the residual
! correlation (missing factors), effective sparsity of a loading matrix and its suggested zero
! tolerance, and the share of cross-sectional variance explained by a partition.
module fl_diagnostics
use fl_kinds, only: dp, nan, is_nan, is_finite, fl_error
use fl_linalg, only: sym_eig
use fl_special, only: chi2_ppf
use fl_cluster, only: pandas_corr
implicit none
private
public :: residual_diagnostics_t, residual_correlation, marchenko_pastur_edge, null_threshold, raw_offdiagonal_mass, &
   diagnose_residuals, diagnostics_passes, missing_component_t, missing_factor_components, sparsity_t, suggest_tolerance, &
   effective_sparsity, partition_variance_share

type :: residual_diagnostics_t
   real(dp) :: sphericity = 0.0_dp, threshold = 0.0_dp, top_eigenvalue = 0.0_dp, mp_edge = 0.0_dp, &
      mean_abs_offdiag = 0.0_dp, max_abs_offdiag = 0.0_dp, raw_offdiag_ss = 0.0_dp, nu = 0.0_dp
   integer :: n_above_edge = 0, n_obs = 0, n_series = 0, n_pairs = 0
   real(dp), allocatable :: correlation(:, :)
end type residual_diagnostics_t

type :: missing_component_t
   ! one row of missing_factor_components: component rank, eigenvalue, series index, loading
   integer :: component = 0, series = 0
   real(dp) :: eigenvalue = 0.0_dp, loading = 0.0_dp
end type missing_component_t

type :: sparsity_t
   integer :: n_nonzero = 0, n_total = 0, max_per_asset = 0, n_nonfinite = 0
   real(dp) :: density = 0.0_dp, per_asset = 0.0_dp, tol_used = 0.0_dp
   integer, allocatable :: per_factor(:), empty_factors(:), empty_assets(:)
end type sparsity_t

contains

function residual_correlation(resid, min_periods) result(c)
! residual_correlation: pairwise-complete correlation with min_periods (default 30) common rows
real(dp), intent(in) :: resid(:, :)
integer, intent(in), optional :: min_periods
real(dp) :: c(size(resid, 2), size(resid, 2))
integer :: mp
mp = 30; if (present(min_periods)) mp = min_periods
if (size(resid, 2) < 2) call fl_error('residual panel needs at least 2 series')
c = pandas_corr(resid, mp)
end function residual_correlation

real(dp) function marchenko_pastur_edge(n_series, nu) result(edge)
integer, intent(in) :: n_series
real(dp), intent(in) :: nu
if (nu <= 0.0_dp) call fl_error('nu must be positive')
edge = (1.0_dp + sqrt(n_series/nu))**2
end function marchenko_pastur_edge

real(dp) function null_threshold(n_pairs, significance) result(t)
integer, intent(in) :: n_pairs
real(dp), intent(in), optional :: significance
real(dp) :: sig
sig = 0.05_dp; if (present(significance)) sig = significance
if (.not. (sig > 0.0_dp .and. sig < 1.0_dp)) call fl_error('significance must lie in (0, 1)')
if (n_pairs < 1) call fl_error('n_pairs must be positive')
t = chi2_ppf(1.0_dp - sig, real(n_pairs, dp))
end function null_threshold

function upper_offdiagonal(c) result(off)
real(dp), intent(in) :: c(:, :)
real(dp), allocatable :: off(:)
integer :: i, j, k
allocate (off(size(c, 1)*(size(c, 1) - 1)/2))
k = 0
do i = 1, size(c, 1)
   do j = i + 1, size(c, 1)
      k = k + 1
      off(k) = c(i, j)
   end do
end do
off = pack(off, is_finite(off))
end function upper_offdiagonal

real(dp) function raw_offdiagonal_mass(resid, min_periods) result(m)
real(dp), intent(in) :: resid(:, :)
integer, intent(in), optional :: min_periods
m = sum(upper_offdiagonal(residual_correlation(resid, min_periods))**2)
end function raw_offdiagonal_mass

function diagnose_residuals(resid, n_fitted_per_asset, significance, min_periods) result(d)
! diagnose_residuals: nu = min series observations - loadings per series - 1, the sphericity
! nu * sum r_ij^2 against chi2(1 - significance, pairs), the eigenvalues of the NaN-zeroed residual
! correlation against the Marchenko-Pastur edge
real(dp), intent(in) :: resid(:, :)
real(dp), intent(in), optional :: n_fitted_per_asset, significance
integer, intent(in), optional :: min_periods
type(residual_diagnostics_t) :: d
real(dp), allocatable :: off(:), filled(:, :), ev(:)
real(dp) :: nf
integer :: i, n
nf = 0.0_dp; if (present(n_fitted_per_asset)) nf = n_fitted_per_asset
d%correlation = residual_correlation(resid, min_periods)
n = size(d%correlation, 1)
off = upper_offdiagonal(d%correlation)
if (size(off) == 0) call fl_error('no pair of the series has min_periods overlapping observations')
d%n_obs = minval(count(.not. is_nan(resid), dim=1))
d%nu = d%n_obs - nf - 1.0_dp
if (d%nu <= 1.0_dp) call fl_error('fit leaves too few degrees of freedom for the residual diagnostics')
filled = merge(d%correlation, 0.0_dp, .not. is_nan(d%correlation))
do i = 1, n
   filled(i, i) = 1.0_dp
end do
allocate (ev(n))
call sym_eig(filled, ev)
d%mp_edge = marchenko_pastur_edge(n, d%nu)
d%sphericity = d%nu*sum(off**2)
d%threshold = null_threshold(size(off), significance)
d%top_eigenvalue = ev(n)
d%n_above_edge = count(ev > d%mp_edge)
d%mean_abs_offdiag = sum(abs(off))/size(off)
d%max_abs_offdiag = maxval(abs(off))
d%raw_offdiag_ss = sum(off**2)
d%n_series = n
d%n_pairs = size(off)
end function diagnose_residuals

logical function diagnostics_passes(d)
type(residual_diagnostics_t), intent(in) :: d
diagnostics_passes = d%sphericity <= d%threshold .and. d%top_eigenvalue <= d%mp_edge
end function diagnostics_passes

function missing_factor_components(resid, n_components, loading_floor, min_periods, n_fitted_per_asset) result(rows)
! missing_factor_components: the leading eigenvectors of the residual correlation (as many as
! eigenvalues above the edge, at least one, or n_components), sign-normalised so the largest
! loading is positive, listing the loadings of magnitude at least loading_floor (default 0.25)
real(dp), intent(in) :: resid(:, :)
integer, intent(in), optional :: n_components, min_periods
real(dp), intent(in), optional :: loading_floor, n_fitted_per_asset
type(missing_component_t), allocatable :: rows(:)
type(residual_diagnostics_t) :: d
real(dp), allocatable :: values(:, :), ev(:), vec(:, :), v(:)
integer, allocatable :: order(:)
real(dp) :: floor_
integer :: n, cnt, rank, i, j, t, idx
floor_ = 0.25_dp; if (present(loading_floor)) floor_ = loading_floor
d = diagnose_residuals(resid, n_fitted_per_asset, min_periods=min_periods)
n = size(d%correlation, 1)
values = merge(d%correlation, 0.0_dp, .not. is_nan(d%correlation))
do i = 1, n
   values(i, i) = 1.0_dp
end do
allocate (ev(n), vec(n, n))
call sym_eig(values, ev, vec)
cnt = max(d%n_above_edge, 1)
if (present(n_components)) cnt = n_components
allocate (rows(0))
do rank = 1, min(cnt, n)
   idx = n - rank + 1                         ! ascending eigenvalues: largest last
   v = vec(:, idx)
   if (v(maxloc(abs(v), dim=1)) < 0.0_dp) v = -v
   order = [(i, i=1, n)]
   do i = 2, n
      t = order(i)
      j = i - 1
      do while (j >= 1)
         if (abs(v(order(j))) >= abs(v(t))) exit
         order(j + 1) = order(j)
         j = j - 1
      end do
      order(j + 1) = t
   end do
   do i = 1, n
      if (abs(v(order(i))) >= floor_) rows = [rows, missing_component_t(rank, order(i), ev(idx), v(order(i)))]
   end do
end do
end function missing_factor_components

function suggest_tolerance(betas) result(r)
! suggest_tolerance: the widest gap (in log10) between consecutive sorted nonzero magnitudes:
! gap_lo, gap_hi, gap_orders, suggested_tol = sqrt(lo hi), suggested_rtol = tol / largest
real(dp), intent(in) :: betas(:, :)
real(dp) :: r(5)
real(dp), allocatable :: v(:), steps(:)
real(dp) :: t
integer :: i, j, k
v = pack(abs(betas), is_finite(betas) .and. abs(betas) > 0.0_dp)
if (size(v) < 2) call fl_error('need at least 2 non-zero loadings')
do i = 2, size(v)
   t = v(i)
   j = i - 1
   do while (j >= 1)
      if (v(j) <= t) exit
      v(j + 1) = v(j)
      j = j - 1
   end do
   v(j + 1) = t
end do
steps = log10(v(2:)) - log10(v(:size(v) - 1))
k = maxloc(steps, dim=1)
r(1) = v(k)
r(2) = v(k + 1)
r(3) = steps(k)
r(4) = sqrt(v(k)*v(k + 1))
r(5) = r(4)/v(size(v))
end function suggest_tolerance

function effective_sparsity(betas, tol, rtol, raise_on_nonfinite) result(s)
! effective_sparsity: loadings above max(tol, rtol * largest magnitude) (default rtol 1e-4), with
! the counts per factor and asset and the empty factors / assets
real(dp), intent(in) :: betas(:, :)
real(dp), intent(in), optional :: tol, rtol
logical, intent(in), optional :: raise_on_nonfinite
type(sparsity_t) :: s
real(dp), allocatable :: mag(:, :)
logical, allocatable :: kept(:, :)
integer, allocatable :: per_row(:)
real(dp) :: t, rt
integer :: i
t = 0.0_dp; if (present(tol)) t = tol
rt = 1.0e-4_dp; if (present(rtol)) rt = rtol
if (t < 0.0_dp) call fl_error('tol must be non-negative')
if (rt < 0.0_dp) call fl_error('rtol must be non-negative')
s%n_nonfinite = count(.not. is_finite(betas))
if (present(raise_on_nonfinite)) then
   if (raise_on_nonfinite .and. s%n_nonfinite > 0) &
      call fl_error('coefficients are not finite; a failed solve is not a sparse one')
end if
mag = abs(merge(betas, 0.0_dp, is_finite(betas)))
if (size(mag) > 0) then
   s%tol_used = max(t, rt*maxval(mag))
else
   s%tol_used = t
end if
kept = mag > s%tol_used
s%per_factor = count(kept, dim=1)
per_row = count(kept, dim=2)
s%n_total = size(betas)
s%n_nonzero = count(kept)
s%density = nan()
if (s%n_total > 0) s%density = real(s%n_nonzero, dp)/s%n_total
s%per_asset = nan()
if (size(betas, 1) > 0) s%per_asset = real(s%n_nonzero, dp)/size(betas, 1)
s%max_per_asset = 0
if (size(per_row) > 0) s%max_per_asset = maxval(per_row)
s%empty_factors = pack([(i, i=1, size(betas, 2))], s%per_factor == 0)
s%empty_assets = pack([(i, i=1, size(betas, 1))], per_row == 0)
end function effective_sparsity

function partition_variance_share(returns, labels) result(out)
! partition_variance_share: per row, the between-group share of the cross-sectional sum of squares
! (finite returns with a label; labels 0 = missing), the floor (G - 1)/(n - 1) of a random
! partition, the adjusted share and the counts (columns share, floor, adjusted_share, n_names,
! n_groups)
real(dp), intent(in) :: returns(:, :)
integer, intent(in) :: labels(:, :)
real(dp) :: out(size(returns, 1), 5)
real(dp), allocatable :: v(:), dev(:)
integer, allocatable :: lab(:), u(:)
real(dp) :: total, share, gs
integer :: t, n, g, k, i
if (any(shape(labels) /= shape(returns))) call fl_error('labels must align with the returns')
do t = 1, size(returns, 1)
   v = pack(returns(t, :), is_finite(returns(t, :)) .and. labels(t, :) /= 0)
   lab = pack(labels(t, :), is_finite(returns(t, :)) .and. labels(t, :) /= 0)
   n = size(v)
   allocate (u(0))
   do i = 1, n
      if (.not. any(u == lab(i))) u = [u, lab(i)]
   end do
   g = size(u)
   out(t, :) = [nan(), nan(), nan(), real(n, dp), real(g, dp)]
   if (n >= 2) then
      dev = v - sum(v)/n
      total = dot_product(dev, dev)
      if (total > 0.0_dp) then
         share = 0.0_dp
         do k = 1, g
            gs = sum(dev, mask=lab == u(k))
            share = share + gs**2/count(lab == u(k))
         end do
         share = share/total
         out(t, 1) = share
         out(t, 2) = real(g - 1, dp)/(n - 1)
         if (n > g) out(t, 3) = 1.0_dp - (1.0_dp - share)*(n - 1)/(n - g)
      end if
   end if
   deallocate (u)
end do
end function partition_variance_share

end module fl_diagnostics
