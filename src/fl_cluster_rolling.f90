! Fortran translation of factorlasso by Artur Sepp, MIT License.
! Rolling response partitions and their stability (cluster/_smoothing.py, _stability.py,
! _standardization.py):
!   compute_rolling_smoothed_clusters  causal partitions at each estimation date with optional
!                                      temporal smoothing (HOLD between recluster dates, a distance
!                                      bonus for the previous partition, an EWMA of the similarity)
!   co-association panels              how often an asset shared its cluster with its current peers
!                                      (window or EWMA), and the stability statistics built on them
!   score_with_stability_pooled_clusters  cross-sectional z-scores within clusters, the cluster
!                                      variance optionally pooled with the global one by stability
! Representation: dates are row positions of y (estimation dates) or day numbers (signal, cluster
! and stability dates); a partition is an integer label per response with 0 for an asset outside
! the universe (NaN in Python); recluster schedules are logical flags per estimation date, built
! from pandas anchor dates by recluster_schedule. Co-association columns follow the response order
! (pandas sorts them by asset label).
module fl_cluster_rolling
use fl_kinds, only: dp, nan, is_nan, is_finite, fl_error
use fl_ewm, only: get_x_y_np
use fl_cluster, only: CT_NONE, prepared_response_dependence, apply_cluster_correlation_transform, &
   compute_clusters_from_corr_matrix, corr_to_distance, linkage_and_cut
use fl_estimator, only: lasso_model_t
implicit none
private
public :: SMOOTHER_NONE, SMOOTHER_HOLD, SMOOTHER_PARTITION_BONUS, SMOOTHER_SIMILARITY_EWMA, POOL_NONE, &
   POOL_CLUSTER_VARIANCE, POOL_ASSET_VARIANCE, linkage_t, rolling_clusters_t, smooth_similarity_ewma, &
   apply_partition_distance_bonus, recluster_schedule, compute_rolling_smoothed_clusters, co_association_panel, &
   ewma_co_association_panel, compute_co_association_panel, stability_t, compute_cluster_stability_statistics, &
   boundary_statistics, size_vs_w_correlation, within_cluster_asset_w_dispersion, score_with_stability_pooled_clusters

integer, parameter :: SMOOTHER_NONE = 1, SMOOTHER_HOLD = 2, SMOOTHER_PARTITION_BONUS = 3, SMOOTHER_SIMILARITY_EWMA = 4
integer, parameter :: POOL_NONE = 0, POOL_CLUSTER_VARIANCE = 1, POOL_ASSET_VARIANCE = 2

type :: linkage_t
   real(dp), allocatable :: z(:, :)
end type linkage_t

type :: rolling_clusters_t
   ! RollingClusterData: partitions (dates x N, 0 = outside the universe), linkages, cutoffs and
   ! the window-6 co-association panel (dates x N, NaN outside the universe)
   integer, allocatable :: clusters(:, :)
   type(linkage_t), allocatable :: linkages(:)
   real(dp), allocatable :: cutoffs(:), co_association(:, :)
end type rolling_clusters_t

type :: stability_t
   ! ClusterStabilityStatistics: frequency 'ME' or 'QE', the span used, asset weights w_i (dates x
   ! N), cluster weights w_g (dates x clusters, columns cluster_ids) and the coverage table (dates x
   ! 7: active_assets, observed_weights, coverage, active_clusters, observed_cluster_weights,
   ! cluster_coverage, short_history_fallback)
   integer, allocatable :: partitions(:, :), cluster_ids(:)
   character(len=2) :: frequency = ''
   integer :: span = 0, min_history = 0
   real(dp), allocatable :: w_i(:, :), w_g(:, :), coverage(:, :)
end type stability_t

contains

! ======================================================================== smoothing primitives

function smooth_similarity_ewma(corr, prior, smoother_lambda) result(state)
! smooth_similarity_ewma: (1 - lambda) corr + lambda prior, the prior filled by corr where it is NaN
! (an asset new to the universe), unit diagonal
real(dp), intent(in) :: corr(:, :), prior(:, :), smoother_lambda
real(dp) :: state(size(corr, 1), size(corr, 2))
integer :: i
if (.not. (smoother_lambda >= 0.0_dp .and. smoother_lambda < 1.0_dp)) call fl_error('smoother_lambda must lie in [0, 1)')
state = (1.0_dp - smoother_lambda)*corr + smoother_lambda*merge(corr, prior, is_nan(prior))
do i = 1, size(state, 1)
   state(i, i) = 1.0_dp
end do
end function smooth_similarity_ewma

function apply_partition_distance_bonus(dist, prev_labels, delta) result(d)
! apply_partition_distance_bonus: distances between assets of the same previous cluster reduced by
! delta (floored at zero); labels 0 are new assets
real(dp), intent(in) :: dist(:, :), delta
integer, intent(in) :: prev_labels(:)
real(dp) :: d(size(dist, 1), size(dist, 2))
integer :: i, j
if (delta < 0.0_dp) call fl_error('delta must be non-negative')
if (size(dist, 1) /= size(prev_labels)) call fl_error('dist shape does not match the cluster labels')
d = dist
do j = 1, size(d, 2)
   do i = 1, size(d, 1)
      if (prev_labels(i) /= 0 .and. prev_labels(i) == prev_labels(j)) d(i, j) = max(d(i, j) - delta, 0.0_dp)
   end do
end do
do i = 1, size(d, 1)
   d(i, i) = 0.0_dp
end do
end function apply_partition_distance_bonus

function recluster_schedule(dates, anchors) result(flags)
! _is_recluster_date for every schedule date: the last schedule date in each window
! (previous anchor, anchor], the anchors being pd.date_range(first, last, freq) (day numbers)
real(dp), intent(in) :: dates(:), anchors(:)
logical :: flags(size(dates))
real(dp) :: prior
integer :: a, i, last
flags = .false.
if (size(dates) == 0) return
prior = dates(1) - 1.0e-9_dp
do a = 1, size(anchors)
   last = 0
   do i = 1, size(dates)
      if (prior < dates(i) .and. dates(i) <= anchors(a)) last = i
   end do
   if (last > 0) flags(last) = .true.
   prior = anchors(a)
end do
end function recluster_schedule

! ======================================================================== rolling partitions

function correlation_input(y, m) result(corr)
! _correlation_input: the dependence of a response prefix at the clustering span (zero factors)
real(dp), intent(in) :: y(:, :)
type(lasso_model_t), intent(in) :: m
real(dp), allocatable :: corr(:, :), x0(:, :), x_np(:, :), y_np(:, :), valid(:, :)
allocate (x0(size(y, 1), 1))
x0 = 0.0_dp
if (m%has_cluster_correlation_span) then
   call get_x_y_np(x0, y, x_np, y_np, valid, span=m%cluster_correlation_span, demean=m%demean)
   corr = prepared_response_dependence(y_np, valid, m%dependence_measure, m%cluster_correlation_span, m%gerber_threshold)
else if (m%has_span) then
   call get_x_y_np(x0, y, x_np, y_np, valid, span=m%span, demean=m%demean)
   corr = prepared_response_dependence(y_np, valid, m%dependence_measure, m%span, m%gerber_threshold)
else
   call get_x_y_np(x0, y, x_np, y_np, valid, demean=m%demean)
   corr = prepared_response_dependence(y_np, valid, m%dependence_measure, gerber_threshold=m%gerber_threshold)
end if
end function correlation_input

subroutine cluster_bundle(corr, m, labels, z, cutoff)
real(dp), intent(in) :: corr(:, :)
type(lasso_model_t), intent(in) :: m
integer, allocatable, intent(out) :: labels(:)
real(dp), allocatable, intent(out) :: z(:, :)
real(dp), intent(out) :: cutoff
if (m%has_n_clusters) then
   call compute_clusters_from_corr_matrix(corr, labels, z, cutoff, m%cutoff_fraction, trim(m%linkage_method), &
      m%distance_transform, m%n_clusters)
else
   call compute_clusters_from_corr_matrix(corr, labels, z, cutoff, m%cutoff_fraction, trim(m%linkage_method), &
      m%distance_transform)
end if
end subroutine cluster_bundle

function join_entrants(held, corr, members_idx) result(assigned)
! _join_entrants: held labels (over the eligible assets members_idx, 0 = none) kept; an entrant
! joins the held cluster with the highest mean correlation (first in label order on ties)
integer, intent(in) :: held(:), members_idx(:)
real(dp), intent(in) :: corr(:, :)                ! over members_idx
integer :: assigned(size(held))
integer, allocatable :: labels(:)
real(dp) :: best, mean_c, s
integer :: i, k, j, cnt, best_label
assigned = held
labels = sorted_unique_positive(held)
do i = 1, size(held)
   if (held(i) /= 0) cycle
   best_label = 0
   best = nan()
   do k = 1, size(labels)
      s = 0.0_dp
      cnt = 0
      do j = 1, size(held)
         if (held(j) == labels(k) .and. .not. is_nan(corr(i, j))) then
            s = s + corr(i, j)
            cnt = cnt + 1
         end if
      end do
      mean_c = nan()
      if (cnt > 0) mean_c = s/cnt
      if (k == 1) then
         best = mean_c
         best_label = labels(k)
      else if (mean_c > best) then
         best = mean_c
         best_label = labels(k)
      end if
   end do
   assigned(i) = best_label
end do
end function join_entrants

function sorted_unique_positive(v) result(u)
integer, intent(in) :: v(:)
integer, allocatable :: u(:)
integer :: i, j, t
u = pack(v, v /= 0)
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
end function sorted_unique_positive

function compute_rolling_smoothed_clusters(y, date_rows, m, eligibility, recluster) result(r)
! compute_rolling_smoothed_clusters: y (T x N, NaN missing), estimation dates as increasing row
! positions of y, the clustering settings of m; eligibility (dates x N) restricts the universe;
! recluster flags (dates) schedule the partition updates (recluster_freq), the held partition
! absorbing entrants in between
real(dp), intent(in) :: y(:, :)
integer, intent(in) :: date_rows(:)
type(lasso_model_t), intent(in) :: m
logical, intent(in), optional :: eligibility(:, :), recluster(:)
type(rolling_clusters_t) :: r
real(dp), allocatable :: corr(:, :), cu(:, :), dist(:, :), prev_sim(:, :), sim(:, :), held_z(:, :), z(:, :), sub(:, :)
integer, allocatable :: labels(:), idx(:), elig_idx(:), prev(:), held_part(:), held_elig(:), assigned(:), bl(:), pos(:)
logical, allocatable :: eligible(:)
real(dp) :: cutoff, held_cutoff
logical :: restrict, scheduled, update, have_held, have_prev, have_sim
integer :: nd, n, k, j, row
nd = size(date_rows)
n = size(y, 2)
if (m%cluster_smoother_type < SMOOTHER_NONE .or. m%cluster_smoother_type > SMOOTHER_SIMILARITY_EWMA) &
   call fl_error('cluster_smoother_type must be NONE, HOLD, PARTITION_BONUS or SIMILARITY_EWMA')
if (m%smoother_delta < 0.0_dp) call fl_error('smoother_delta must be non-negative')
if (.not. (m%smoother_lambda >= 0.0_dp .and. m%smoother_lambda < 1.0_dp)) call fl_error('smoother_lambda must lie in [0, 1)')
scheduled = present(recluster)
if (m%cluster_smoother_type == SMOOTHER_HOLD .and. .not. scheduled) call fl_error('recluster_freq must be set for HOLD')
if (m%cluster_smoother_type == SMOOTHER_NONE .and. scheduled) &
   call fl_error('recluster_freq requires a cluster smoother other than NONE')
if (scheduled) then
   if (size(recluster) /= nd) call fl_error('recluster flags must match the estimation dates')
end if
if (present(eligibility)) then
   if (any(shape(eligibility) /= [nd, n])) call fl_error('eligibility must have exactly the columns of y and the dates')
end if
allocate (r%clusters(nd, n), r%linkages(nd), r%cutoffs(nd), prev(n), held_elig(n), prev_sim(n, n))
r%clusters = 0
r%cutoffs = 0.0_dp
prev = 0
held_elig = 0
prev_sim = nan()
have_held = .false.
have_prev = .false.
have_sim = .false.
held_cutoff = 0.0_dp
restrict = present(eligibility) .or. m%cluster_correlation_transform /= CT_NONE
allocate (eligible(n))
do k = 1, nd
   row = date_rows(k)
   if (row < 1) call fl_error('no response observations at or before the date')
   if (k > 1) then
      if (row <= date_rows(k - 1)) call fl_error('estimation dates must be increasing')
   end if
   corr = correlation_input(y(1:row, :), m)
   if (m%warmup_period < 0) then
      eligible = .true.
   else
      do j = 1, n
         eligible(j) = count(.not. is_nan(y(1:row, j))) >= m%warmup_period
      end do
   end if
   if (present(eligibility)) eligible = eligible .and. eligibility(k, :)
   if (.not. any(eligible)) call fl_error('no eligible response assets at an estimation date')
   elig_idx = pack([(j, j=1, n)], eligible)
   if (restrict) then
      idx = elig_idx
   else
      idx = [(j, j=1, n)]
   end if
   cu = apply_cluster_correlation_transform(corr(idx, idx), m%cluster_correlation_transform)
   update = .not. scheduled .or. .not. have_held
   if (scheduled .and. .not. update) update = recluster(k)
   if (.not. update) then
      ! the held partition, entrants joining their closest held cluster
      allocate (pos(size(elig_idx)))
      do j = 1, size(elig_idx)
         pos(j) = findloc(idx, elig_idx(j), dim=1)
      end do
      sub = cu(pos, pos)
      assigned = join_entrants(held_elig(elig_idx), sub, elig_idx)
      deallocate (pos)
      if (restrict) then
         held_part = 0
         held_part(elig_idx) = assigned
      else
         held_part(elig_idx) = assigned
      end if
      held_elig = 0
      held_elig(elig_idx) = assigned
      bl = held_part(idx)
      z = held_z
      cutoff = held_cutoff
   else if (m%cluster_smoother_type == SMOOTHER_PARTITION_BONUS .and. have_prev) then
      dist = corr_to_distance(merge(cu, 0.0_dp, .not. is_nan(cu)), m%distance_transform)
      dist = apply_partition_distance_bonus(dist, prev(idx), m%smoother_delta)
      if (m%has_n_clusters) then
         call linkage_and_cut(dist, trim(m%linkage_method), m%cutoff_fraction, labels, z, cutoff, &
            min(m%n_clusters, size(idx)))
      else
         call linkage_and_cut(dist, trim(m%linkage_method), m%cutoff_fraction, labels, z, cutoff)
      end if
      bl = labels
   else if (m%cluster_smoother_type == SMOOTHER_SIMILARITY_EWMA) then
      if (have_sim) then
         sim = smooth_similarity_ewma(cu, prev_sim(idx, idx), m%smoother_lambda)
      else
         sim = cu
      end if
      prev_sim = nan()
      prev_sim(idx, idx) = sim
      have_sim = .true.
      call cluster_bundle(sim, m, labels, z, cutoff)
      bl = labels
   else
      call cluster_bundle(cu, m, labels, z, cutoff)
      bl = labels
   end if
   if (scheduled .and. update) then
      if (.not. allocated(held_part)) allocate (held_part(n))
      held_part = 0
      held_part(idx) = bl
      held_z = z
      held_cutoff = cutoff
      held_elig = 0
      held_elig(elig_idx) = held_part(elig_idx)
      have_held = .true.
   end if
   r%clusters(k, :) = 0
   r%clusters(k, idx) = bl
   r%linkages(k)%z = z
   r%cutoffs(k) = cutoff
   prev = 0
   prev(elig_idx) = r%clusters(k, elig_idx)
   have_prev = .true.
end do
r%co_association = co_association_panel(r%clusters, 6)
end function compute_rolling_smoothed_clusters

! ======================================================================== co-association

function co_association_panel(clusters, window) result(panel)
! _co_association_panel: for each date and active asset, the share of (date, peer) observations in
! the last window dates where a current peer shared the asset's cluster; 1 for a singleton; NaN
! outside the universe or without observations
integer, intent(in) :: clusters(:, :), window
real(dp) :: panel(size(clusters, 1), size(clusters, 2))
integer :: i, a, p, h, nobs, nmatch
panel = nan()
do i = 1, size(clusters, 1)
   do a = 1, size(clusters, 2)
      if (clusters(i, a) == 0) cycle
      if (count(clusters(i, :) == clusters(i, a)) == 1) then
         panel(i, a) = 1.0_dp
         cycle
      end if
      nobs = 0
      nmatch = 0
      do h = max(1, i - window + 1), i
         if (clusters(h, a) == 0) cycle
         do p = 1, size(clusters, 2)
            if (p == a .or. clusters(i, p) /= clusters(i, a)) cycle
            if (clusters(h, p) == 0) cycle
            nobs = nobs + 1
            if (clusters(h, p) == clusters(h, a)) nmatch = nmatch + 1
         end do
      end do
      if (nobs > 0) panel(i, a) = real(nmatch, dp)/nobs
   end do
end do
end function co_association_panel

function ewma_co_association_panel(clusters, span, adjust) result(panel)
! _ewma_co_association_panel: per date, the share of observed current peers in the asset's cluster,
! averaged over the past dates with EWMA weights (adjust: normalised weights on the observed dates;
! otherwise pandas ewm(adjust=False) with gaps), clipped to [0, 1]
integer, intent(in) :: clusters(:, :), span
logical, intent(in) :: adjust
real(dp) :: panel(size(clusters, 1), size(clusters, 2))
real(dp), allocatable :: obs(:)
real(dp) :: decay, sw, swo, weighted, old_wt, alpha
integer :: i, a, p, h, cnt, nm
logical :: started
decay = 1.0_dp - 2.0_dp/(span + 1.0_dp)
alpha = 1.0_dp - decay
panel = nan()
allocate (obs(size(clusters, 1)))
do i = 1, size(clusters, 1)
   do a = 1, size(clusters, 2)
      if (clusters(i, a) == 0) cycle
      if (count(clusters(i, :) == clusters(i, a)) == 1) then
         panel(i, a) = 1.0_dp
         cycle
      end if
      obs(1:i) = nan()
      do h = 1, i
         if (clusters(h, a) == 0) cycle
         cnt = 0
         nm = 0
         do p = 1, size(clusters, 2)
            if (p == a .or. clusters(i, p) /= clusters(i, a)) cycle
            if (clusters(h, p) == 0) cycle
            cnt = cnt + 1
            if (clusters(h, p) == clusters(h, a)) nm = nm + 1
         end do
         if (cnt > 0) obs(h) = real(nm, dp)/cnt
      end do
      if (all(is_nan(obs(1:i)))) cycle
      if (adjust) then
         sw = 0.0_dp
         swo = 0.0_dp
         do h = 1, i
            if (is_nan(obs(h))) cycle
            sw = sw + decay**(i - h)
            swo = swo + obs(h)*decay**(i - h)
         end do
         panel(i, a) = swo/sw
      else
         started = .false.
         weighted = nan()
         old_wt = 1.0_dp
         do h = 1, i
            if (.not. started) then
               if (.not. is_nan(obs(h))) then
                  weighted = obs(h)
                  started = .true.
               end if
               cycle
            end if
            old_wt = old_wt*(1.0_dp - alpha)
            if (.not. is_nan(obs(h))) then
               if (weighted /= obs(h)) weighted = (old_wt*weighted + alpha*obs(h))/(old_wt + alpha)
               old_wt = 1.0_dp
            end if
         end do
         panel(i, a) = weighted
      end if
      panel(i, a) = min(max(panel(i, a), 0.0_dp), 1.0_dp)
   end do
end do
end function ewma_co_association_panel

function compute_co_association_panel(clusters, window, min_history, span, adjust) result(panel)
! compute_co_association_panel: window (default 6) or EWMA (span) co-association, set to one on
! the first min_history - 1 dates
integer, intent(in) :: clusters(:, :)
integer, intent(in), optional :: window, min_history, span
logical, intent(in), optional :: adjust
real(dp) :: panel(size(clusters, 1), size(clusters, 2))
integer :: wn, mh, i
logical :: adj
wn = 6; if (present(window)) wn = window
mh = 1; if (present(min_history)) mh = min_history
adj = .true.; if (present(adjust)) adj = adjust
if (wn <= 0) call fl_error('window must be a positive integer')
if (mh <= 0) call fl_error('min_history must be a positive integer')
if (present(span)) then
   if (span <= 0) call fl_error('span must be a positive integer or None')
   panel = ewma_co_association_panel(clusters, span, adj)
else
   panel = co_association_panel(clusters, wn)
end if
do i = 1, min(mh - 1, size(clusters, 1))
   where (clusters(i, :) /= 0) panel(i, :) = 1.0_dp
end do
end function compute_co_association_panel

! ======================================================================== stability statistics

function compute_cluster_stability_statistics(partitions, month_numbers, span_me, span_qe, min_history) result(s)
! compute_cluster_stability_statistics: partitions (dates x N) on a monthly or quarterly schedule
! (month_numbers = 12 year + month of each date), the EWMA co-association weights of the span of
! the inferred frequency (span_me / span_qe, 0 = not given), cluster weights and coverage
integer, intent(in) :: partitions(:, :), month_numbers(:)
integer, intent(in), optional :: span_me, span_qe, min_history
type(stability_t) :: s
integer :: nd, i, k, nact, nobs, ncl, nclobs, sme, sqe
real(dp) :: tot
integer :: c
nd = size(partitions, 1)
if (nd == 0) call fl_error('partitions must not be empty')
s%min_history = 12; if (present(min_history)) s%min_history = min_history
if (s%min_history <= 0) call fl_error('min_history must be a positive integer')
sme = 0; if (present(span_me)) sme = span_me
sqe = 0; if (present(span_qe)) sqe = span_qe
if (sme < 0 .or. sqe < 0) call fl_error('span must be a positive integer')
if (sme == 0 .and. sqe == 0) call fl_error('span_by_freq must contain at least one span')
if (size(month_numbers) /= nd) call fl_error('month numbers must match the partitions')
if (nd < 2) call fl_error('at least two partition dates are required to infer frequency')
if (all(month_numbers(2:) - month_numbers(:nd - 1) == 1)) then
   s%frequency = 'ME'
   s%span = sme
else if (all(month_numbers(2:) - month_numbers(:nd - 1) == 3)) then
   s%frequency = 'QE'
   s%span = sqe
else
   call fl_error('partition dates must form a regular ME or QE schedule')
end if
if (s%span == 0) call fl_error('span_by_freq has no entry for inferred frequency '//s%frequency)
s%partitions = partitions
s%w_i = compute_co_association_panel(partitions, min_history=s%min_history, span=s%span, adjust=.true.)
s%cluster_ids = sorted_unique_positive(reshape(partitions, [size(partitions)]))
allocate (s%w_g(nd, size(s%cluster_ids)), s%coverage(nd, 7))
s%w_g = nan()
do i = 1, nd
   do k = 1, size(s%cluster_ids)
      c = s%cluster_ids(k)
      if (.not. any(partitions(i, :) == c)) cycle
      nobs = count(partitions(i, :) == c .and. .not. is_nan(s%w_i(i, :)))
      if (nobs > 0) then
         tot = sum(s%w_i(i, :), mask=partitions(i, :) == c .and. .not. is_nan(s%w_i(i, :)))
         s%w_g(i, k) = tot/nobs
      end if
   end do
   nact = count(partitions(i, :) /= 0)
   nobs = count(partitions(i, :) /= 0 .and. .not. is_nan(s%w_i(i, :)))
   ncl = 0
   nclobs = 0
   do k = 1, size(s%cluster_ids)
      if (.not. any(partitions(i, :) == s%cluster_ids(k))) cycle
      ncl = ncl + 1
      if (.not. is_nan(s%w_g(i, k))) nclobs = nclobs + 1
   end do
   s%coverage(i, :) = [real(nact, dp), real(nobs, dp), ratio(nobs, nact), real(ncl, dp), real(nclobs, dp), &
      ratio(nclobs, ncl), merge(1.0_dp, 0.0_dp, i < s%min_history)]
end do
contains
   real(dp) function ratio(a, b)
   integer, intent(in) :: a, b
   if (b > 0) then
      ratio = real(a, dp)/b
   else
      ratio = nan()
   end if
   end function ratio
end function compute_cluster_stability_statistics

function boundary_statistics(s, membership) result(b)
! ClusterStabilityStatistics.boundary_statistics: over the asset-dates with w_asset < 1 (all if
! none), the mean weight of reassigned / stable assets (membership changes against the previous
! date), the reassignment rates of the bottom / top weight quartiles and the quartile cuts
type(stability_t), intent(in) :: s
real(dp), intent(in) :: membership(:, :)          ! derived cluster ids (dates x N, NaN unknown)
real(dp) :: b(6)
real(dp), allocatable :: w(:)
logical, allocatable :: re(:), sel(:)
integer :: i, a, k, nrow
real(dp) :: lower, upper, prior
nrow = count(s%partitions /= 0)
allocate (w(nrow), re(nrow))
k = 0
do i = 1, size(s%partitions, 1)
   do a = 1, size(s%partitions, 2)
      ! rows in cluster order then asset order give the same multiset of statistics
      if (s%partitions(i, a) == 0) cycle
      k = k + 1
      w(k) = s%w_i(i, a)
      prior = nan()
      if (i > 1) prior = membership(i - 1, a)
      re(k) = .not. is_nan(membership(i, a)) .and. .not. is_nan(prior) .and. membership(i, a) /= prior
   end do
end do
sel = w < 1.0_dp
if (.not. any(sel)) sel = [(.true., i=1, nrow)]
lower = quantile_skipna(pack(w, sel), 0.25_dp)
upper = quantile_skipna(pack(w, sel), 0.75_dp)
b(1) = mean_skipna(pack(w, sel .and. re))
b(2) = mean_skipna(pack(w, sel .and. .not. re))
b(3) = mean_skipna(merge(1.0_dp, 0.0_dp, pack(re, sel .and. w <= lower)))
b(4) = mean_skipna(merge(1.0_dp, 0.0_dp, pack(re, sel .and. w >= upper)))
b(5) = lower
b(6) = upper
end function boundary_statistics

function size_vs_w_correlation(s) result(t)
! size_vs_w_correlation: per date the number of clusters, the correlation of cluster size with
! cluster weight (NaN with fewer than two clusters) and whether its magnitude exceeds 0.5
type(stability_t), intent(in) :: s
real(dp), allocatable :: t(:, :)
real(dp), allocatable :: sz(:), wg(:)
integer :: i, k
allocate (t(size(s%partitions, 1), 3))
do i = 1, size(s%partitions, 1)
   sz = [real(dp) ::]
   wg = [real(dp) ::]
   do k = 1, size(s%cluster_ids)
      if (.not. any(s%partitions(i, :) == s%cluster_ids(k))) cycle
      sz = [sz, real(count(s%partitions(i, :) == s%cluster_ids(k)), dp)]
      wg = [wg, s%w_g(i, k)]
   end do
   t(i, 1) = size(sz)
   t(i, 2) = nan()
   if (size(sz) >= 2) t(i, 2) = series_corr(sz, wg)
   t(i, 3) = merge(1.0_dp, 0.0_dp, .not. is_nan(t(i, 2)) .and. abs(t(i, 2)) > 0.5_dp)
end do
end function size_vs_w_correlation

function within_cluster_asset_w_dispersion(s) result(t)
! within_cluster_asset_w_dispersion: for the dates past the short-history fallback, per cluster the
! size and the sample standard deviation of the member weights (rows: date index, cluster id, size,
! std)
type(stability_t), intent(in) :: s
real(dp), allocatable :: t(:, :)
integer :: i, k, nrow
real(dp), allocatable :: v(:)
nrow = 0
do i = s%min_history, size(s%partitions, 1)
   do k = 1, size(s%cluster_ids)
      if (any(s%partitions(i, :) == s%cluster_ids(k))) nrow = nrow + 1
   end do
end do
allocate (t(nrow, 4))
nrow = 0
do i = s%min_history, size(s%partitions, 1)
   do k = 1, size(s%cluster_ids)
      if (.not. any(s%partitions(i, :) == s%cluster_ids(k))) cycle
      nrow = nrow + 1
      v = pack(s%w_i(i, :), s%partitions(i, :) == s%cluster_ids(k) .and. .not. is_nan(s%w_i(i, :)))
      t(nrow, :) = [real(i, dp), real(s%cluster_ids(k), dp), real(count(s%partitions(i, :) == s%cluster_ids(k)), dp), &
         std_ddof1(v)]
   end do
end do
end function within_cluster_asset_w_dispersion

real(dp) function mean_skipna(v)
real(dp), intent(in) :: v(:)
integer :: n
n = count(.not. is_nan(v))
if (n == 0) then
   mean_skipna = nan()
else
   mean_skipna = sum(v, mask=.not. is_nan(v))/n
end if
end function mean_skipna

real(dp) function std_ddof1(v) result(sd)
real(dp), intent(in) :: v(:)
real(dp) :: m
integer :: n
n = count(.not. is_nan(v))
if (n < 2) then
   sd = nan()
   return
end if
m = sum(v, mask=.not. is_nan(v))/n
sd = sqrt(sum((v - m)**2, mask=.not. is_nan(v))/(n - 1))
end function std_ddof1

real(dp) function series_corr(a, b) result(c)
! Series.corr: Pearson over the pairs with both values present (NaN if fewer than two or constant)
real(dp), intent(in) :: a(:), b(:)
logical :: ok(size(a))
real(dp) :: ma, mb, saa, sbb, sab
integer :: n
ok = .not. is_nan(a) .and. .not. is_nan(b)
n = count(ok)
c = nan()
if (n < 2) return
ma = sum(a, mask=ok)/n
mb = sum(b, mask=ok)/n
saa = sum((a - ma)**2, mask=ok)
sbb = sum((b - mb)**2, mask=ok)
sab = sum((a - ma)*(b - mb), mask=ok)
if (saa > 0.0_dp .and. sbb > 0.0_dp) c = sab/sqrt(saa*sbb)
end function series_corr

real(dp) function quantile_skipna(v, q) result(qv)
real(dp), intent(in) :: v(:), q
real(dp), allocatable :: s(:)
real(dp) :: h, t
integer :: i, j, lo
s = pack(v, .not. is_nan(v))
if (size(s) == 0) then
   qv = nan()
   return
end if
do i = 2, size(s)
   t = s(i)
   j = i - 1
   do while (j >= 1)
      if (s(j) <= t) exit
      s(j + 1) = s(j)
      j = j - 1
   end do
   s(j + 1) = t
end do
h = (size(s) - 1)*q
lo = int(floor(h))
if (lo >= size(s) - 1) then
   qv = s(size(s))
else
   qv = s(lo + 1) + (h - lo)*(s(lo + 2) - s(lo + 1))
end if
end function quantile_skipna

! ======================================================================== stability-pooled scoring

function score_with_stability_pooled_clusters(raw_signal, signal_dates, cluster_dates, clusters, stability_weights, &
   stability_dates, min_cluster_size, pooling_type) result(scores)
! score_with_stability_pooled_clusters: z-scores of each signal row within the clusters of the last
! partition on or before its date (small clusters use the global moments); with pooling, the
! cluster variance is blended with the global one by the stability weights of the last stability
! row on or before the partition date (missing weights count as 1)
real(dp), intent(in) :: raw_signal(:, :), signal_dates(:), cluster_dates(:)
integer, intent(in) :: clusters(:, :)
real(dp), intent(in), optional :: stability_weights(:, :), stability_dates(:)
integer, intent(in), optional :: min_cluster_size, pooling_type
real(dp) :: scores(size(raw_signal, 1), size(raw_signal, 2))
real(dp), allocatable :: row(:), weights(:), gv(:), cv(:), cw(:), pooled(:)
integer, allocatable :: labels(:), valid(:), members(:)
real(dp) :: gmean, gstd, gvar, cmean, cstd, cvar, wbar
integer :: mcs, pt, t, n, cd, sd, k, j
mcs = 3; if (present(min_cluster_size)) mcs = min_cluster_size
pt = POOL_NONE; if (present(pooling_type)) pt = pooling_type
if (pt /= POOL_NONE .and. .not. present(stability_weights)) &
   call fl_error('stability_weights are required when stability pooling is enabled')
n = size(raw_signal, 2)
if (size(cluster_dates) == 0) then
   do t = 1, size(raw_signal, 1)
      scores(t, :) = global_zscore(raw_signal(t, :), [(j, j=1, n)], .false.)
   end do
   return
end if
scores = 0.0_dp
do t = 1, size(raw_signal, 1)
   row = raw_signal(t, :)
   cd = last_on_or_before(cluster_dates, signal_dates(t))
   if (cd == 0) cycle
   valid = pack([(j, j=1, n)], clusters(cd, :) /= 0)
   labels = sorted_unique_positive(clusters(cd, valid))
   if (size(valid) < 2 .or. size(labels) < 2) then
      scores(t, :) = 0.0_dp
      if (size(valid) > 0) then
         scores(t, valid) = global_zscore(row(valid), [(j, j=1, size(valid))], .true.)
      end if
      cycle
   end if
   gv = pack(row(valid), .not. is_nan(row(valid)))
   if (size(gv) >= 2) then
      gmean = sum(gv)/size(gv)
      gvar = sum((gv - gmean)**2)/(size(gv) - 1)
      gstd = sqrt(gvar)
   else
      gmean = 0.0_dp
      gstd = 1.0_dp
      gvar = 1.0_dp
   end if
   allocate (weights(n))
   weights = 1.0_dp
   if (present(stability_weights)) then
      sd = last_on_or_before(stability_dates, cluster_dates(cd))
      if (sd > 0) then
         weights = merge(1.0_dp, stability_weights(sd, :), is_nan(stability_weights(sd, :)))
         if (any((weights(valid) < 0.0_dp .or. weights(valid) > 1.0_dp))) call fl_error('stability weights must lie in [0, 1]')
      end if
   end if
   do k = 1, size(labels)
      members = pack([(j, j=1, n)], clusters(cd, :) == labels(k))
      if (size(members) <= mcs) then
         if (gstd > 0.0_dp) scores(t, members) = (row(members) - gmean)/gstd
      else if (pt == POOL_NONE) then
         cv = pack(row(members), .not. is_nan(row(members)))
         if (size(cv) >= 2) then
            cmean = sum(cv)/size(cv)
            cstd = sqrt(sum((cv - cmean)**2)/(size(cv) - 1))
            if (cstd > 0.0_dp) scores(t, members) = (row(members) - cmean)/cstd
         end if
      else
         ! _pooled_cluster_score
         scores(t, members) = 0.0_dp
         cv = pack(row(members), .not. is_nan(row(members)))
         if (size(cv) < 2) cycle
         cmean = sum(cv)/size(cv)
         cvar = sum((cv - cmean)**2)/(size(cv) - 1)
         cstd = sqrt(cvar)
         if (cstd <= 0.0_dp) cycle
         cw = weights(members)
         if (pt /= POOL_ASSET_VARIANCE) then
            wbar = sum(cw)/size(cw)
            cw = wbar
         end if
         if (all(cw == 1.0_dp)) then
            scores(t, members) = (row(members) - cmean)/cstd
         else
            pooled = sqrt(cw*cvar + (1.0_dp - cw)*gvar)
            do j = 1, size(members)
               if (pooled(j) > 0.0_dp) scores(t, members(j)) = (row(members(j)) - cmean)/pooled(j)
            end do
         end if
      end if
   end do
   deallocate (weights)
end do
contains
   function global_zscore(v, cols, fill) result(z)
   ! _global_zscore over v(cols); NaN entries stay NaN unless fill (the rolling fallback fills 0)
   real(dp), intent(in) :: v(:)
   integer, intent(in) :: cols(:)
   logical, intent(in) :: fill
   real(dp) :: z(size(cols))
   real(dp), allocatable :: g(:)
   real(dp) :: mu, sdv
   z = 0.0_dp
   if (size(cols) < 2) return
   g = pack(v(cols), .not. is_nan(v(cols)))
   if (size(g) < 2) return
   mu = sum(g)/size(g)
   sdv = sqrt(sum((g - mu)**2)/(size(g) - 1))
   if (sdv == 0.0_dp) return
   z = (v(cols) - mu)/sdv
   if (fill) where (is_nan(z)) z = 0.0_dp
   end function global_zscore
   integer function last_on_or_before(dates, date) result(pos)
   real(dp), intent(in) :: dates(:), date
   integer :: i
   pos = 0
   do i = 1, size(dates)
      if (dates(i) <= date) pos = i
   end do
   end function last_on_or_before
end function score_with_stability_pooled_clusters

end module fl_cluster_rolling
