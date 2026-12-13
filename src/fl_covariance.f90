! Fortran translation of factorlasso by Artur Sepp, MIT License.
! The covariance package (covariance/_residual_correlation.py, _factor_covar.py,
! _alpha_uncertainty.py):
!   common-period residual correlation: native residuals scaled and summed over complete common
!   periods, EWMA-demeaned and turned into an EWMA correlation;
!   the factor covariance snapshot Sigma_y = B Sigma_x B' + D with orthogonal, empirical and
!   cluster-structured (exposure or residual clusters) residual blocks, model vols, EWMA alphas and
!   the snapshot table; a rolling container selects the snapshot in force at a date;
!   alpha uncertainty: initialised EWMA alphas with a joint Bartlett-HAC covariance and their
!   normal, known-shape Gaussian or AR(1)-robust intervals.
! Calendars: pandas offsets are not reproduced. Common periods are given as a period index per
! native row (0 = after the last complete common period end) and an optional mask of the native
! observation dates each asset expects (the grid must contain every expected date, NaN when
! missing); residual types are RT_ORTHOGONAL, RT_EMPIRICAL, RT_EXPOSURE_CLUSTER, RT_RESIDUAL_CLUSTER.
module fl_covariance
use fl_kinds, only: dp, nan, is_nan, is_finite, isclose, fl_error
use fl_linalg, only: sym_eig
use fl_ewm, only: compute_ewm
use fl_special, only: norm_ppf
use fl_cluster, only: compute_clusters_from_corr_matrix, compute_ewm_covar, DT_ONE_MINUS_RHO
use fl_inference, only: psd_root, bartlett_kernel, score_covariance, linear_hac_geometry_t, &
   compute_weighted_mean_hac_geometry, geometry_statistics, gaussian_critical_value, ar1_interval_t, &
   compute_ar1_interval, quadratic_summary_t, quadratic_confidence_summary
implicit none
private
public :: RT_ORTHOGONAL, RT_EMPIRICAL, RT_EXPOSURE_CLUSTER, RT_RESIDUAL_CLUSTER, residual_covar_span, &
   aggregate_residuals, residual_correlation_t, estimate_residual_correlation, moment_to_correlation, &
   factor_covar_t, get_residual_covar, get_y_covar, cluster_residual_correlation, get_model_vols, estimate_alpha, &
   get_snapshot, filter_on_tickers, rolling_factor_covar_t, snapshot_asof, alpha_uncertainty_t, &
   estimate_alpha_uncertainty, calibrated_alpha_t, calibrate_alpha_uncertainty, sample_gaussian_estimates, &
   gaussian_quadratic_summary

integer, parameter :: RT_ORTHOGONAL = 1, RT_EMPIRICAL = 2, RT_EXPOSURE_CLUSTER = 3, RT_RESIDUAL_CLUSTER = 4

type :: residual_correlation_t
   ! ResidualCorrelationData: the correlation, the common-period residual returns (periods x N,
   ! periods first_period..last_period) and the span
   real(dp), allocatable :: correlation(:, :), residual_returns(:, :)
   integer :: first_period = 0, last_period = 0
   real(dp) :: span = 0.0_dp
end type residual_correlation_t

type :: factor_covar_t
   ! CurrentFactorCovarData: x_covar (K x K), y_betas (N x K) and the y_variances columns
   ! residual_var, ewma_var, insample_alpha, r2 (N); clusters (N, 0 = none), residuals (T x N),
   ! the prepared residual correlation and, after filter_on_tickers, the cluster targets computed
   ! on the full universe
   real(dp), allocatable :: x_covar(:, :), y_betas(:, :), residual_vars(:), ewma_vars(:), insample_alpha(:), r2(:), &
      residuals(:, :)
   integer, allocatable :: clusters(:)
   logical :: has_residual_correlation = .false.
   type(residual_correlation_t) :: residual_correlation
   real(dp), allocatable :: exposure_target(:, :), residual_target(:, :)
end type factor_covar_t

type :: rolling_factor_covar_t
   ! RollingFactorCovarData: snapshots keyed by increasing day numbers
   real(dp), allocatable :: dates(:)
   type(factor_covar_t), allocatable :: snapshots(:)
end type rolling_factor_covar_t

type :: alpha_uncertainty_t
   ! AlphaUncertainty: estimates (N), covariance (N x N), EWMA weights (T x N), overlap counts and
   ! the diagnostics per asset (observations, span, weight_mass, effective_n, first / last
   ! observation row, missing rows inside the history, last calendar distance, initialised from an
   ! observation, standard_error, lower, upper)
   real(dp), allocatable :: estimates(:), covariance(:, :), weights(:, :), spans(:), weight_mass(:), effective_n(:), &
      last_calendar_distance(:), standard_error(:), lower(:), upper(:), calendar(:), scales(:)
   integer, allocatable :: overlap(:, :), observations(:), first_observation(:), last_observation(:), missing_inside(:)
   logical, allocatable :: initialised_from_observation(:)
   real(dp) :: bandwidth = 0.0_dp, confidence = 0.0_dp
end type alpha_uncertainty_t

type :: calibrated_alpha_t
   ! calibrate_alpha_uncertainty: per asset estimate, standard_error, critical_value, lower, upper
   ! and status
   real(dp), allocatable :: estimate(:), standard_error(:), critical_value(:), lower(:), upper(:)
   character(len=32), allocatable :: status(:)
end type calibrated_alpha_t

contains

! ======================================================================== residual correlation

real(dp) function residual_covar_span(beta_span, native_annualisation, common_annualisation) result(span)
! the default common-period span: the beta EWMA decay compounded over the native periods of one
! common period, decay^(native/common), as the equivalent span (1 + decay) / (1 - decay)
real(dp), intent(in) :: beta_span, native_annualisation, common_annualisation
real(dp) :: decay
if (.not. is_finite(beta_span) .or. beta_span < 1.0_dp) call fl_error('beta_span must be at least one')
decay = (1.0_dp - 2.0_dp/(beta_span + 1.0_dp))**(native_annualisation/common_annualisation)
span = (1.0_dp + decay)/(1.0_dp - decay)
end function residual_covar_span

subroutine aggregate_residuals(residuals, periods, n_periods, residual_scale, common, first_period, last_period, expected)
! _aggregate_residuals: the native residuals divided by their scale and summed over each common
! period (1..n_periods) when every expected native observation of the period is finite; the panel
! is trimmed to the periods with at least one valid sum
real(dp), intent(in) :: residuals(:, :), residual_scale(:)
integer, intent(in) :: periods(:), n_periods
real(dp), allocatable, intent(out) :: common(:, :)
integer, intent(out) :: first_period, last_period
logical, intent(in), optional :: expected(:, :)
real(dp), allocatable :: full(:, :)
logical, allocatable :: exp_mask(:, :), valid(:, :)
real(dp) :: s
integer :: p, j, i, cnt
logical :: ok
if (size(periods) /= size(residuals, 1) .or. size(residual_scale) /= size(residuals, 2)) &
   call fl_error('periods and residual scales must match the residual panel')
if (any(.not. is_finite(residual_scale)) .or. any(residual_scale <= 0.0_dp)) &
   call fl_error('Residual metadata residual_scale must be finite and positive')
allocate (exp_mask(size(residuals, 1), size(residuals, 2)))
exp_mask = .true.
if (present(expected)) exp_mask = expected
allocate (full(n_periods, size(residuals, 2)))
full = nan()
do p = 1, n_periods
   do j = 1, size(residuals, 2)
      cnt = 0
      s = 0.0_dp
      ok = .true.
      do i = 1, size(residuals, 1)
         if (periods(i) /= p .or. .not. exp_mask(i, j)) cycle
         cnt = cnt + 1
         if (.not. is_finite(residuals(i, j))) then
            ok = .false.
         else
            s = s + residuals(i, j)/residual_scale(j)
         end if
      end do
      if (cnt == 0) call fl_error('Common residual frequency must not be finer than native returns')
      if (ok) full(p, j) = s
   end do
end do
valid = is_finite(full)
if (any(count(valid, dim=1) < 2)) call fl_error('Residual covariance requires at least two complete common periods per asset')
first_period = 0
last_period = 0
do p = 1, n_periods
   if (any(valid(p, :))) then
      if (first_period == 0) first_period = p
      last_period = p
   end if
end do
common = full(first_period:last_period, :)
end subroutine aggregate_residuals

function moment_to_correlation(moment) result(corr)
! _moment_to_correlation: requires finite values and positive variances
real(dp), intent(in) :: moment(:, :)
real(dp) :: corr(size(moment, 1), size(moment, 2))
real(dp) :: vol(size(moment, 1))
integer :: i
do i = 1, size(moment, 1)
   if (.not. moment(i, i) > 0.0_dp) call fl_error('Residual correlation requires finite positive residual variance')
   vol(i) = sqrt(moment(i, i))
end do
if (any(.not. is_finite(moment))) call fl_error('Residual correlation requires finite positive residual variance')
corr = moment/spread(vol, 2, size(vol))/spread(vol, 1, size(vol))
corr = 0.5_dp*(corr + transpose(corr))
do i = 1, size(corr, 1)
   corr(i, i) = 1.0_dp
end do
end function moment_to_correlation

function estimate_residual_correlation(common, span, missing_policy, first_period, last_period) result(r)
! estimate_residual_correlation on the common-period residuals: EWMA demeaning (the first period
! dropped), NaN innovations forward-filled pairwise ('pairwise_ffill') or zero ('zero_innovation')
! in the EWMA moment, then its correlation
real(dp), intent(in) :: common(:, :), span
character(len=*), intent(in), optional :: missing_policy
integer, intent(in), optional :: first_period, last_period
type(residual_correlation_t) :: r
real(dp), allocatable :: centered(:, :)
real(dp) :: ev(size(common, 2))
character(len=16) :: mp
mp = 'pairwise_ffill'; if (present(missing_policy)) mp = missing_policy
if (mp /= 'pairwise_ffill' .and. mp /= 'zero_innovation') call fl_error('unknown residual correlation missing_policy')
if (.not. is_finite(span) .or. span < 1.0_dp) call fl_error('residual_covar_span must be at least one')
centered = common - compute_ewm(common, span=span)
centered = centered(2:, :)
if (mp == 'zero_innovation') where (.not. is_finite(centered)) centered = 0.0_dp
r%correlation = moment_to_correlation(compute_ewm_covar(centered, span=span))
call sym_eig(r%correlation, ev)
if (ev(1) < -1.0e-8_dp) call fl_error('Residual correlation must be finite, symmetric, PSD with unit diagonal')
r%residual_returns = common
r%span = span
r%first_period = 1; if (present(first_period)) r%first_period = first_period
r%last_period = size(common, 1); if (present(last_period)) r%last_period = last_period
end function estimate_residual_correlation

! ======================================================================== factor covariance snapshot

subroutine validate_residual_options(residual_type, weight, corr_weight)
integer, intent(in) :: residual_type
real(dp), intent(in) :: weight, corr_weight
if (residual_type < RT_ORTHOGONAL .or. residual_type > RT_RESIDUAL_CLUSTER) call fl_error('unknown residual type')
if (.not. is_finite(corr_weight) .or. corr_weight < 0.0_dp .or. corr_weight > 1.0_dp) &
   call fl_error('residual_corr_weight must be finite and in [0, 1]')
if (residual_type == RT_ORTHOGONAL .and. corr_weight /= 1.0_dp) &
   call fl_error('residual_corr_weight applies only to empirical, not orthogonal residuals')
if (residual_type /= RT_ORTHOGONAL .and. (.not. is_finite(weight) .or. weight < 0.0_dp)) &
   call fl_error('Empirical residual_var_weight must be finite and nonnegative')
end subroutine validate_residual_options

function selection(d, assets) result(idx)
type(factor_covar_t), intent(in) :: d
integer, intent(in), optional :: assets(:)
integer, allocatable :: idx(:)
integer :: i
if (present(assets)) then
   idx = assets
else
   idx = [(i, i=1, size(d%y_betas, 1))]
end if
end function selection

function cluster_residual_correlation(d, kind) result(target)
! _cluster_residual_correlation: the residual correlation averaged within the exposure clusters or
! within ward clusters (cutoff 0.6) of the residual correlation itself, over the assets with a
! positive residual variance and more than one common residual return; identity elsewhere
type(factor_covar_t), intent(in) :: d
integer, intent(in) :: kind
real(dp), allocatable :: target(:, :), corr(:, :), z(:, :)
integer, allocatable :: names(:), labels(:), lab_u(:), ids(:)
logical, allocatable :: eligible(:)
real(dp) :: s, cutoff
integer :: n, i, j, k, cnt
if (kind == RT_EXPOSURE_CLUSTER .and. allocated(d%exposure_target)) then
   target = d%exposure_target
   return
end if
if (kind == RT_RESIDUAL_CLUSTER .and. allocated(d%residual_target)) then
   target = d%residual_target
   return
end if
if (.not. d%has_residual_correlation) call fl_error('Empirical residual covariance requires prepared residual correlation')
corr = d%residual_correlation%correlation
n = size(corr, 1)
eligible = d%residual_vars > 0.0_dp .and. count(.not. is_nan(d%residual_correlation%residual_returns), dim=1) > 1
names = pack([(i, i=1, n)], eligible)
allocate (target(n, n))
target = 0.0_dp
do i = 1, n
   target(i, i) = 1.0_dp
end do
if (size(names) < 2) return
if (kind == RT_EXPOSURE_CLUSTER) then
   if (.not. allocated(d%clusters)) call fl_error('exposure_cluster requires exposure cluster labels for eligible assets')
   if (any(d%clusters(names) == 0)) call fl_error('exposure_cluster requires exposure cluster labels for eligible assets')
   labels = d%clusters(names)
else
   call compute_clusters_from_corr_matrix(corr(names, names), labels, z, cutoff, cutoff_fraction=0.6_dp, &
      linkage_method='ward', distance_transform=DT_ONE_MINUS_RHO)
end if
lab_u = labels
do k = 1, size(lab_u)
   if (count(lab_u(:k) == lab_u(k)) > 1) cycle
   ids = names(pack([(i, i=1, size(labels))], labels == lab_u(k)))
   if (size(ids) < 2) cycle
   s = 0.0_dp
   cnt = 0
   do j = 1, size(ids)
      do i = 1, j - 1
         s = s + corr(ids(i), ids(j))
         cnt = cnt + 1
      end do
   end do
   target(ids, ids) = s/cnt
end do
do i = 1, n
   target(i, i) = 1.0_dp
end do
end function cluster_residual_correlation

function get_residual_covar(d, residual_var_weight, residual_type, residual_corr_weight, assets) result(cov)
! get_residual_covar: weight times diag(residual_var) (orthogonal) or the empirical / cluster
! residual correlation scaled by the residual vols with a corr_weight on the off-diagonal
type(factor_covar_t), intent(in) :: d
real(dp), intent(in), optional :: residual_var_weight, residual_corr_weight
integer, intent(in), optional :: residual_type, assets(:)
real(dp), allocatable :: cov(:, :), corr(:, :), vol(:), values(:)
integer, allocatable :: idx(:)
real(dp) :: w, cw
integer :: kind, i
w = 1.0_dp; if (present(residual_var_weight)) w = residual_var_weight
cw = 1.0_dp; if (present(residual_corr_weight)) cw = residual_corr_weight
kind = RT_ORTHOGONAL; if (present(residual_type)) kind = residual_type
call validate_residual_options(kind, w, cw)
idx = selection(d, assets)
values = d%residual_vars(idx)
allocate (cov(size(idx), size(idx)))
cov = 0.0_dp
if (isclose(w, 0.0_dp)) return
do i = 1, size(idx)
   cov(i, i) = values(i)
end do
if (kind /= RT_ORTHOGONAL) then
   if (any(.not. is_finite(values)) .or. any(values < 0.0_dp)) &
      call fl_error('MATF residual variances must be finite and nonnegative')
   if (cw > 0.0_dp) then
      if (.not. d%has_residual_correlation .and. .not. (kind == RT_EXPOSURE_CLUSTER .and. &
         allocated(d%exposure_target)) .and. .not. (kind == RT_RESIDUAL_CLUSTER .and. allocated(d%residual_target))) &
         call fl_error('Empirical residual covariance requires prepared residual correlation')
      if (kind == RT_EMPIRICAL) then
         corr = d%residual_correlation%correlation
      else
         corr = cluster_residual_correlation(d, kind)
      end if
      corr = corr(idx, idx)
      vol = sqrt(values)
      cov = cw*corr*spread(vol, 2, size(vol))*spread(vol, 1, size(vol))
      do i = 1, size(idx)
         cov(i, i) = values(i)
      end do
   end if
end if
cov = w*cov
end function get_residual_covar

function get_y_covar(d, residual_var_weight, residual_type, residual_corr_weight, assets) result(cov)
! get_y_covar: B Sigma_x B' plus the residual covariance (unless the weight is ~0)
type(factor_covar_t), intent(in) :: d
real(dp), intent(in), optional :: residual_var_weight, residual_corr_weight
integer, intent(in), optional :: residual_type, assets(:)
real(dp), allocatable :: cov(:, :), resid(:, :), b(:, :)
integer, allocatable :: idx(:)
real(dp) :: w
w = 1.0_dp; if (present(residual_var_weight)) w = residual_var_weight
resid = get_residual_covar(d, residual_var_weight, residual_type, residual_corr_weight, assets)
idx = selection(d, assets)
b = d%y_betas(idx, :)
cov = matmul(b, matmul(d%x_covar, transpose(b)))
if (.not. isclose(w, 0.0_dp)) cov = cov + resid
end function get_y_covar

function get_model_vols(d, assets) result(v)
! get_model_vols: total, systematic and residual vols (columns)
type(factor_covar_t), intent(in) :: d
integer, intent(in), optional :: assets(:)
real(dp), allocatable :: v(:, :), b(:, :), sv(:)
integer, allocatable :: idx(:)
integer :: i
idx = selection(d, assets)
b = d%y_betas(idx, :)
allocate (sv(size(idx)), v(size(idx), 3))
do i = 1, size(idx)
   sv(i) = dot_product(b(i, :), matmul(d%x_covar, b(i, :)))
end do
v(:, 1) = sqrt(sv + d%residual_vars(idx))
v(:, 2) = sqrt(sv)
v(:, 3) = sqrt(d%residual_vars(idx))
end function get_model_vols

function estimate_alpha(d, alpha_span) result(alpha)
! estimate_alpha: the last EWMA of each residual column, with one span or a span per asset (the
! per-frequency span dictionary resolved by the caller)
type(factor_covar_t), intent(in) :: d
real(dp), intent(in) :: alpha_span(:)
real(dp), allocatable :: alpha(:), e(:, :)
integer :: j, n
if (.not. allocated(d%residuals)) call fl_error('Residuals required for alpha estimation')
n = size(d%residuals, 2)
allocate (alpha(n))
do j = 1, n
   if (size(alpha_span) == 1) then
      e = compute_ewm(d%residuals(:, j:j), span=real(int(alpha_span(1)), dp))
   else
      e = compute_ewm(d%residuals(:, j:j), span=real(int(alpha_span(j)), dp))
   end if
   alpha(j) = e(size(e, 1), 1)
end do
end function estimate_alpha

function get_snapshot(d, alpha_span, assets) result(t)
! get_snapshot: betas, r2, stat_alpha (EWMA of the residuals, else the in-sample alpha),
! insample_alpha, total / systematic / residual vols
type(factor_covar_t), intent(in) :: d
real(dp), intent(in), optional :: alpha_span(:)
integer, intent(in), optional :: assets(:)
real(dp), allocatable :: t(:, :), alpha(:)
integer, allocatable :: idx(:)
integer :: k
if (.not. allocated(d%r2) .or. .not. allocated(d%insample_alpha)) &
   call fl_error('get_snapshot needs y_variances columns r2 and insample_alpha')
idx = selection(d, assets)
k = size(d%y_betas, 2)
if (allocated(d%residuals)) then
   if (present(alpha_span)) then
      alpha = estimate_alpha(d, alpha_span)
   else
      alpha = estimate_alpha(d, [120.0_dp])
   end if
   alpha = alpha(idx)
else
   alpha = d%insample_alpha(idx)
end if
allocate (t(size(idx), k + 6))
t(:, 1:k) = d%y_betas(idx, :)
t(:, k + 1) = d%r2(idx)
t(:, k + 2) = alpha
t(:, k + 3) = d%insample_alpha(idx)
t(:, k + 4:k + 6) = get_model_vols(d, idx)
end function get_snapshot

function filter_on_tickers(d, assets) result(s)
! filter_on_tickers: the snapshot of a subset of assets; with a residual correlation, the cluster
! targets are computed on the full universe first and then restricted
type(factor_covar_t), intent(in) :: d
integer, intent(in) :: assets(:)
type(factor_covar_t) :: s
integer, allocatable :: names(:)
logical, allocatable :: eligible(:)
integer :: i
s%x_covar = d%x_covar
s%y_betas = d%y_betas(assets, :)
s%residual_vars = d%residual_vars(assets)
if (allocated(d%ewma_vars)) s%ewma_vars = d%ewma_vars(assets)
if (allocated(d%insample_alpha)) s%insample_alpha = d%insample_alpha(assets)
if (allocated(d%r2)) s%r2 = d%r2(assets)
if (allocated(d%residuals)) s%residuals = d%residuals(:, assets)
if (allocated(d%clusters)) s%clusters = d%clusters(assets)
s%has_residual_correlation = d%has_residual_correlation
if (d%has_residual_correlation) then
   s%residual_correlation = d%residual_correlation
   s%residual_correlation%correlation = d%residual_correlation%correlation(assets, assets)
   s%residual_correlation%residual_returns = d%residual_correlation%residual_returns(:, assets)
   eligible = d%residual_vars > 0.0_dp .and. count(.not. is_nan(d%residual_correlation%residual_returns), dim=1) > 1
   names = pack([(i, i=1, size(eligible))], eligible)
   block
      logical :: skip_exposure
      real(dp), allocatable :: tgt(:, :)
      skip_exposure = .false.
      if (size(names) > 1) then
         if (.not. allocated(d%clusters)) then
            skip_exposure = .true.
         else
            skip_exposure = any(d%clusters(names) == 0)
         end if
      end if
      if (.not. skip_exposure) then
         tgt = cluster_residual_correlation(d, RT_EXPOSURE_CLUSTER)
         s%exposure_target = tgt(assets, assets)
      end if
      tgt = cluster_residual_correlation(d, RT_RESIDUAL_CLUSTER)
      s%residual_target = tgt(assets, assets)
   end block
end if
end function filter_on_tickers

integer function snapshot_asof(r, date) result(k)
! RollingFactorCovarData._snapshots_asof: the last snapshot dated on or before date
type(rolling_factor_covar_t), intent(in) :: r
real(dp), intent(in) :: date
integer :: i
k = 0
do i = 1, size(r%dates)
   if (r%dates(i) <= date) k = i
end do
if (k == 0) call fl_error('No fitted covariance was available at the requested date')
end function snapshot_asof

! ======================================================================== alpha uncertainty

function estimate_alpha_uncertainty(residuals, spans, calendar, bandwidth, scale, confidence, min_observations, &
   min_overlap) result(r)
! estimate_alpha_uncertainty: residuals (T x N, NaN missing), spans and scales (one value or one per
! asset); the EWMA (initialised at the first observation, zero before inception) weights of each
! asset's observations, the alphas, their joint Bartlett-HAC covariance and normal intervals
real(dp), intent(in) :: residuals(:, :), spans(:), calendar(:)
real(dp), intent(in), optional :: bandwidth, scale(:), confidence
integer, intent(in), optional :: min_observations, min_overlap
type(alpha_uncertainty_t) :: r
logical, allocatable :: valid(:, :)
real(dp), allocatable :: kernel(:, :), impulses(:, :), e(:, :), q(:), scores(:, :), center(:), masses(:), root(:, :), &
   eig(:)
integer, allocatable :: idx(:), counts(:)
real(dp) :: conf, crit, tol
integer :: t, n, j, mo, mv, k
conf = 0.95_dp; if (present(confidence)) conf = confidence
if (.not. (conf > 0.0_dp .and. conf < 1.0_dp)) call fl_error('confidence must be strictly between zero and one')
mo = 3; if (present(min_observations)) mo = min_observations
mv = 3; if (present(min_overlap)) mv = min_overlap
if (mo < 2 .or. mv < 2) call fl_error('min_observations and min_overlap must be integers at least two')
t = size(residuals, 1)
n = size(residuals, 2)
if (t == 0 .or. n == 0) call fl_error('residuals must have ordered unique rows and unique columns')
if (any(.not. is_finite(residuals) .and. .not. is_nan(residuals))) call fl_error('infinite residuals are not missing observations')
valid = is_finite(residuals)
counts = count(valid, dim=1)
if (any(counts < mo)) call fl_error('insufficient residual observations')
r%overlap = matmul(transpose(merge(1, 0, valid)), merge(1, 0, valid))
if (any(r%overlap < mv)) call fl_error('insufficient overlapping history for joint alpha covariance')
r%spans = per_asset(spans, n, 'spans')
r%scales = [(1.0_dp, j=1, n)]
if (present(scale)) r%scales = per_asset(scale, n, 'scale')
if (any(r%spans < 1.0_dp)) call fl_error('span must be at least one')
if (any(r%scales <= 0.0_dp)) call fl_error('scale must be positive')
r%bandwidth = 6.0_dp; if (present(bandwidth)) r%bandwidth = bandwidth
kernel = bartlett_kernel(calendar, r%bandwidth)
if (size(kernel, 1) /= t) call fl_error('calendar must match residual rows')
allocate (r%weights(t, n), r%estimates(n), r%weight_mass(n), r%effective_n(n), r%first_observation(n), &
   r%last_observation(n), r%missing_inside(n), r%last_calendar_distance(n), r%initialised_from_observation(n))
r%weights = 0.0_dp
do j = 1, n
   idx = pack([(k, k=1, t)], valid(:, j))
   allocate (impulses(t, counts(j)))
   impulses = nan()
   do k = 1, counts(j)
      impulses(idx, k) = 0.0_dp
      impulses(idx(k), k) = 1.0_dp
   end do
   e = compute_ewm(impulses, span=r%spans(j))
   q = e(t, :)
   deallocate (impulses)
   r%weights(idx, j) = q
   r%estimates(j) = dot_product(q, residuals(idx, j))
   r%weight_mass(j) = sum(q)
   if (r%weight_mass(j) <= 0.0_dp .or. count(q /= 0.0_dp) < 2) &
      call fl_error('EWMA has insufficient positive-weight observations')
   r%effective_n(j) = r%weight_mass(j)**2/dot_product(q, q)
   r%first_observation(j) = idx(1)
   r%last_observation(j) = idx(size(idx))
   r%missing_inside(j) = idx(size(idx)) - idx(1) + 1 - counts(j)
   r%last_calendar_distance(j) = calendar(t) - calendar(idx(size(idx)))
   r%initialised_from_observation(j) = valid(1, j)
end do
masses = sum(r%weights, dim=1)
center = r%estimates/masses
scores = r%weights*merge(residuals - spread(center, 1, t), 0.0_dp, valid)
scores = scores*spread(r%scales*sqrt(real(counts, dp)/(counts - 1)), 1, t)
r%covariance = score_covariance(scores, kernel)
call psd_root(r%covariance, root, eig, tol)
r%estimates = r%estimates*r%scales
allocate (r%standard_error(n))
do j = 1, n
   r%standard_error(j) = sqrt(max(r%covariance(j, j), 0.0_dp))
end do
crit = norm_ppf((1.0_dp + conf)/2.0_dp)
r%lower = r%estimates - crit*r%standard_error
r%upper = r%estimates + crit*r%standard_error
r%observations = counts
r%calendar = calendar
r%confidence = conf
end function estimate_alpha_uncertainty

function per_asset(v, n, name) result(r)
real(dp), intent(in) :: v(:)
integer, intent(in) :: n
character(len=*), intent(in) :: name
real(dp) :: r(n)
if (size(v) == 1) then
   r = v(1)
else if (size(v) == n) then
   r = v
else
   call fl_error(name//' must be a scalar or aligned Series')
end if
if (any(.not. is_finite(r))) call fl_error(name//' must be finite')
end function per_asset

function calibrate_alpha_uncertainty(res, residuals, method, confidence, covariance_shapes, phi_max, cells, adaptive, &
   delta) result(c)
! calibrate_alpha_uncertainty: the intervals of the saved alphas by the normal quantile, the exact
! Gaussian pivot under a known covariance shape per asset (covariance_shapes(:, :, j) on the
! asset's observed rows, leading block), or the AR(1)-robust critical value on a regular calendar
type(alpha_uncertainty_t), intent(in) :: res
real(dp), intent(in) :: residuals(:, :)
character(len=*), intent(in), optional :: method
real(dp), intent(in), optional :: confidence, phi_max, delta, covariance_shapes(:, :, :)
integer, intent(in), optional :: cells
logical, intent(in), optional :: adaptive
type(calibrated_alpha_t) :: c
character(len=12) :: meth
logical, allocatable :: valid(:, :)
integer, allocatable :: idx(:)
real(dp), allocatable :: replay(:), cal(:), est(:), se(:), d(:)
type(linear_hac_geometry_t) :: g
type(ar1_interval_t) :: ar
real(dp) :: conf, crit
integer :: j, n, nobs
meth = 'normal'; if (present(method)) meth = method
conf = 0.95_dp; if (present(confidence)) conf = confidence
if (.not. (conf > 0.0_dp .and. conf < 1.0_dp)) call fl_error('confidence must be strictly between zero and one')
if (meth /= 'normal' .and. meth /= 'known_shape' .and. meth /= 'ar1') call fl_error('unknown alpha interval method')
n = size(res%estimates)
if (any(shape(residuals) /= shape(res%weights))) call fl_error('residual panel must match the saved row and asset axes')
if (meth == 'known_shape' .and. .not. present(covariance_shapes)) call fl_error('known_shape requires one covariance shape per asset')
valid = is_finite(residuals)
if (any(count(valid, dim=1) /= res%observations)) call fl_error('residual support differs from the saved estimator')
if (any(res%weights /= 0.0_dp .and. .not. valid)) call fl_error('residual gaps differ from the saved estimator')
replay = sum(res%weights*merge(residuals, 0.0_dp, valid), dim=1)*res%scales
if (any(abs(replay - res%estimates) > 1.0e-14_dp + 1.0e-12_dp*abs(res%estimates))) &
   call fl_error('residual values do not replay the saved alpha estimates')
allocate (c%estimate(n), c%standard_error(n), c%critical_value(n), c%lower(n), c%upper(n), c%status(n))
c%estimate = res%estimates
c%standard_error = res%standard_error
c%critical_value = nan()
c%lower = nan()
c%upper = nan()
c%status = 'approximate_conditional'
do j = 1, n
   idx = pack([(nobs, nobs=1, size(residuals, 1))], valid(:, j))
   cal = res%calendar(idx)
   if (meth == 'ar1') then
      d = cal(2:) - cal(:size(cal) - 1)
      if (any(abs(d - d(1)) > 1.0e-8_dp + 1.0e-5_dp*abs(d(1)))) then
         c%status(j) = 'unsupported_irregular_calendar'
         cycle
      end if
   end if
   if (meth == 'normal') then
      crit = norm_ppf((1.0_dp + conf)/2.0_dp)
   else
      g = compute_weighted_mean_hac_geometry(res%weights(idx, j), cal, res%bandwidth, res%scales(j))
      call geometry_statistics(g, reshape(residuals(idx, j), [1, size(idx)]), est, se)
      if (abs(est(1) - c%estimate(j)) > 1.0e-14_dp + 1.0e-11_dp*abs(c%estimate(j)) .or. &
         abs(se(1) - c%standard_error(j)) > 1.0e-14_dp + 1.0e-10_dp*abs(c%standard_error(j))) &
         call fl_error('alpha geometry does not replay saved statistics')
      if (meth == 'known_shape') then
         nobs = size(idx)
         crit = gaussian_critical_value(g, covariance_shapes(1:nobs, 1:nobs, j), 1.0_dp - conf)
         c%status(j) = 'known_shape_gaussian_model'
      else
         ar = compute_ar1_interval(g, reshape(residuals(idx, j), [1, size(idx)]), phi_max, cells, 1.0_dp - conf, adaptive, &
            delta)
         crit = ar%critical_value(1)
         c%status(j) = 'bounded_ar1_gaussian_model'
      end if
   end if
   c%critical_value(j) = crit
   c%lower(j) = c%estimate(j) - crit*c%standard_error(j)
   c%upper(j) = c%estimate(j) + crit*c%standard_error(j)
   if (c%standard_error(j) == 0.0_dp) then
      c%status(j) = 'zero_sample_variance'
      c%lower(j) = nan()
      c%upper(j) = nan()
   end if
end do
end function calibrate_alpha_uncertainty

function sample_gaussian_estimates(mean, covariance, draws, seed, normals, root_in) result(x)
! sample_gaussian_estimates: mean + z root' with the PSD root of the covariance (numpy's draws are
! replayed when normals, draws x N, and numpy's eigh root, whose eigenvector signs are LAPACK
! conventions, are supplied)
real(dp), intent(in) :: mean(:), covariance(:, :)
integer, intent(in), optional :: draws, seed
real(dp), intent(in), optional :: normals(:, :), root_in(:, :)
real(dp), allocatable :: x(:, :), root(:, :), eig(:), z(:, :), u1(:, :), u2(:, :)
integer, allocatable :: s(:)
real(dp) :: tol
integer :: nd, sd, ns, i
nd = 1000; if (present(draws)) nd = draws
sd = 0; if (present(seed)) sd = seed
if (size(mean) == 0 .or. any(.not. is_finite(mean))) call fl_error('mean must be a nonempty finite vector')
if (nd < 1) call fl_error('draws must be a positive integer')
call psd_root(covariance, root, eig, tol)
if (present(root_in)) root = root_in
if (present(normals)) then
   z = normals
else
   call random_seed(size=ns)
   allocate (s(ns), u1(nd, size(mean)), u2(nd, size(mean)))
   s = [(sd*7919 + 104729*i + 1, i=1, ns)]
   call random_seed(put=s)
   call random_number(u1)
   call random_number(u2)
   z = sqrt(-2.0_dp*log(1.0_dp - u1))*cos(8.0_dp*atan(1.0_dp)*u2)
end if
x = spread(mean, 1, size(z, 1)) + matmul(z, transpose(root))
end function sample_gaussian_estimates

function gaussian_quadratic_summary(mean, covariance, metric, confidence, method) result(r)
! gaussian_quadratic_summary: quadratic_confidence_summary with the spectral (default) or weighted
! chi-square region
real(dp), intent(in) :: mean(:), covariance(:, :), metric(:, :)
real(dp), intent(in), optional :: confidence
character(len=*), intent(in), optional :: method
type(quadratic_summary_t) :: r
character(len=16) :: meth
meth = 'spectral'; if (present(method)) meth = method
if (meth /= 'spectral' .and. meth /= 'weighted_chi2') call fl_error('unknown quadratic interval method')
r = quadratic_confidence_summary(mean, covariance, metric, confidence, trim(meth))
end function gaussian_quadratic_summary

end module fl_covariance
