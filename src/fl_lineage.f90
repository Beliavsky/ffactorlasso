! Fortran translation of factorlasso by Artur Sepp, MIT License.
! diagnostics/_lineage.py: persistent labels for the risk clusters of a rolling covariance history.
! Each dated cluster gets a fingerprint (weighted loadings, factor / idiosyncratic / total variance,
! R^2, dominant factor); clusters of consecutive (or bridged) dates are linked when their member
! overlap and the volatility of their loading spread qualify; the links are resolved either by a
! global maximum-weight matching over all dates ('mcf', default) or date by date with the linear
! assignment ('greedy'), giving births, continuations, bridges, splits, merges and deaths. Tracks
! are classified by dominant factor, beta stability, persistence and volatility regime, and
! labelled by factor exposure or by asset metadata.
! Assignment problems are solved exactly by the Hungarian algorithm (scipy linear_sum_assignment /
! min_weight_full_bipartite_matching); exact ties between candidate links may be broken differently.
! Derived ids are integers (Python 'd001' -> 1); raw cluster labels are positive integers.
module fl_lineage
use fl_kinds, only: dp, nan, is_nan, is_finite, fl_error
use fl_linalg, only: sym_eig
use fl_covariance, only: factor_covar_t, rolling_factor_covar_t, get_model_vols
implicit none
private
public :: taxonomy_t, fingerprint_t, lineage_event_t, track_t, track_class_t, lineage_report_t, linear_sum_assignment, &
   solve_max_weight_matching, analyze_cluster_lineage, factor_labels, label_tracks, membership_panel, labels_at

type :: taxonomy_t
   character(len=32) :: equity_factor = 'Equity'
   real(dp) :: high_beta = 0.7_dp, defensive_beta = 0.3_dp, mixed_dominant_frac = 0.5_dp, stable_spread_vol = 0.015_dp, &
      drifting_spread_vol = 0.03_dp, core_coverage = 0.7_dp, transient_coverage = 0.3_dp, vol_low = 0.05_dp, &
      vol_high = 0.12_dp
end type taxonomy_t

type :: fingerprint_t
   integer :: label = 0
   integer, allocatable :: members(:)
   real(dp), allocatable :: beta(:)
   real(dp) :: factor_var = 0.0_dp, idio_var = 0.0_dp, total_var = 0.0_dp, r2 = 0.0_dp
   integer :: dominant = 0                       ! factor index, 0 = 'Idio'
end type fingerprint_t

type :: snapshot_fps_t
   type(fingerprint_t), allocatable :: fps(:)
end type snapshot_fps_t

type :: lineage_event_t
   integer :: parent = 0, child = 0, date = 0     ! 0 = None; date = index into the snapshot dates
   character(len=8) :: event = ''
end type lineage_event_t

type :: track_t
   ! TrackPanel of one derived id: per live date (date indices), the fingerprint statistics
   integer, allocatable :: dates(:), size(:), dominant(:), raw_label(:)
   real(dp), allocatable :: betas(:, :), factor_vol(:), idio_vol(:), total_vol(:), r2(:)
   type(fingerprint_t), allocatable :: fp(:)
end type track_t

type :: track_class_t
   character(len=40) :: track_type = '', stability_label = '', persistence = '', vol_regime = '', modal_dom = ''
   real(dp) :: beta_stability = 0.0_dp, coverage = 0.0_dp, mean_factor_vol = 0.0_dp, vol_trend = 0.0_dp
   integer :: lifetime = 0
end type track_class_t

type :: lineage_report_t
   ! RiskClusterReport: relabel rows (date index, raw label, derived id), lineage events, tracks and
   ! their classification by derived id, beta-break transitions (derived id, date index, spread vol)
   ! and the average factor covariance
   integer, allocatable :: relabel(:, :)
   type(lineage_event_t), allocatable :: lineage(:)
   type(track_t), allocatable :: tracks(:)
   type(track_class_t), allocatable :: classification(:)
   real(dp), allocatable :: transitions(:, :), factor_covar(:, :)
   character(len=32), allocatable :: factor_names(:)
   integer :: n_dates = 0, n_assets = 0
end type lineage_report_t

contains

! ======================================================================== assignment

subroutine hungarian(cost, assign)
! minimum-cost assignment of every row of an n x m cost matrix (n <= m) to a distinct column
! (shortest augmenting paths with potentials)
real(dp), intent(in) :: cost(:, :)
integer, intent(out) :: assign(:)
real(dp), allocatable :: u(:), v(:), minv(:)
integer, allocatable :: p(:), way(:)
logical, allocatable :: used(:)
real(dp) :: delta, cur
integer :: n, m, i, j, i0, j0, j1
n = size(cost, 1)
m = size(cost, 2)
allocate (u(0:n), v(0:m), minv(0:m), p(0:m), way(0:m), used(0:m))
u = 0.0_dp
v = 0.0_dp
p = 0
way = 0
do i = 1, n
   p(0) = i
   j0 = 0
   minv = huge(1.0_dp)
   used = .false.
   do
      used(j0) = .true.
      i0 = p(j0)
      delta = huge(1.0_dp)
      j1 = 0
      do j = 1, m
         if (used(j)) cycle
         cur = cost(i0, j) - u(i0) - v(j)
         if (cur < minv(j)) then
            minv(j) = cur
            way(j) = j0
         end if
         if (minv(j) < delta) then
            delta = minv(j)
            j1 = j
         end if
      end do
      do j = 0, m
         if (used(j)) then
            u(p(j)) = u(p(j)) + delta
            v(j) = v(j) - delta
         else
            minv(j) = minv(j) - delta
         end if
      end do
      j0 = j1
      if (p(j0) == 0) exit
   end do
   do
      j1 = way(j0)
      p(j0) = p(j1)
      j0 = j1
      if (j0 == 0) exit
   end do
end do
assign = 0
do j = 1, m
   if (p(j) /= 0) assign(p(j)) = j
end do
end subroutine hungarian

subroutine linear_sum_assignment(cost, rows, cols)
! scipy.optimize.linear_sum_assignment: min(n, m) pairs (rows increasing) of minimum total cost
real(dp), intent(in) :: cost(:, :)
integer, allocatable, intent(out) :: rows(:), cols(:)
integer, allocatable :: a(:)
integer :: i, k
if (size(cost, 1) <= size(cost, 2)) then
   allocate (a(size(cost, 1)))
   call hungarian(cost, a)
   rows = [(i, i=1, size(cost, 1))]
   cols = a
else
   allocate (a(size(cost, 2)))
   call hungarian(transpose(cost), a)
   allocate (rows(size(cost, 2)), cols(size(cost, 2)))
   k = 0
   do i = 1, size(cost, 1)
      if (any(a == i)) then
         k = k + 1
         rows(k) = i
         cols(k) = findloc(a, i, dim=1)
      end if
   end do
end if
end subroutine linear_sum_assignment

function solve_max_weight_matching(n_left, n_right, edge_left, edge_right, edge_weight) result(match)
! solve_max_weight_matching: a maximum-weight matching of the positive edges (weights normalised by
! the largest and decreased by 1e-12 per edge position to make the optimum unique); match(left) =
! right or 0
integer, intent(in) :: n_left, n_right, edge_left(:), edge_right(:)
real(dp), intent(in) :: edge_weight(:)
integer :: match(n_left)
real(dp), allocatable :: cost(:, :)
integer, allocatable :: a(:)
real(dp) :: wmax, adj
integer :: e, i
match = 0
if (any(edge_left < 1 .or. edge_left > n_left) .or. any(edge_right < 1 .or. edge_right > n_right)) &
   call fl_error('matching edge index out of range')
if (any(.not. is_finite(edge_weight)) .or. any(edge_weight <= 0.0_dp)) call fl_error('edge weights must be finite and positive')
if (size(edge_weight) == 0 .or. n_left == 0 .or. n_right == 0) return
wmax = maxval(edge_weight)
allocate (cost(n_left, n_right + n_left), a(n_left))
cost = 2.0_dp
do i = 1, n_left
   cost(i, n_right + i) = 0.0_dp
end do
do e = 1, size(edge_weight)
   adj = edge_weight(e)/wmax - (e - 1)*1.0e-12_dp
   if (adj > 0.0_dp) cost(edge_left(e), edge_right(e)) = -adj
end do
call hungarian(cost, a)
do i = 1, n_left
   if (a(i) <= n_right .and. cost(i, max(a(i), 1)) < 0.0_dp) match(i) = a(i)
end do
end function solve_max_weight_matching

! ======================================================================== fingerprints and links

function psd_clip(m) result(c)
real(dp), intent(in) :: m(:, :)
real(dp) :: c(size(m, 1), size(m, 2))
real(dp) :: w(size(m, 1)), v(size(m, 1), size(m, 1))
integer :: j
call sym_eig(0.5_dp*(m + transpose(m)), w, v)
c = 0.0_dp
do j = 1, size(w)
   c = c + max(w(j), 0.0_dp)*spread(v(:, j), 2, size(w))*spread(v(:, j), 1, size(w))
end do
end function psd_clip

function snapshot_fingerprints(cd, weighting) result(fps)
! _snapshot_fingerprints: per cluster label (increasing), the equal- or inverse-vol-weighted loadings
type(factor_covar_t), intent(in) :: cd
character(len=*), intent(in) :: weighting
type(fingerprint_t), allocatable :: fps(:)
real(dp), allocatable :: sigma(:, :), w(:), tv(:, :), contrib(:)
integer, allocatable :: labels(:), members(:)
integer :: k, n, j, i, t
if (.not. allocated(cd%clusters)) call fl_error('lineage requires the cluster labels of every snapshot')
sigma = psd_clip(cd%x_covar)
labels = pack(cd%clusters, cd%clusters /= 0)
do i = 2, size(labels)
   t = labels(i)
   j = i - 1
   do while (j >= 1)
      if (labels(j) <= t) exit
      labels(j + 1) = labels(j)
      j = j - 1
   end do
   labels(j + 1) = t
end do
allocate (fps(0))
do k = 1, size(labels)
   if (k > 1) then
      if (labels(k) == labels(k - 1)) cycle
   end if
   members = pack([(i, i=1, size(cd%clusters))], cd%clusters == labels(k))
   n = size(members)
   if (weighting == 'inv_vol') then
      tv = get_model_vols(cd, members)
      w = merge(1.0_dp/tv(:, 1), 0.0_dp, tv(:, 1) > 0.0_dp)
      if (sum(w) > 0.0_dp) then
         w = w/sum(w)
      else
         w = [(1.0_dp/n, i=1, n)]
      end if
   else
      w = [(1.0_dp/n, i=1, n)]
   end if
   block
      type(fingerprint_t) :: f
      f%label = labels(k)
      f%members = members
      f%beta = matmul(w, cd%y_betas(members, :))
      f%factor_var = dot_product(f%beta, matmul(sigma, f%beta))
      f%idio_var = sum(w**2*cd%residual_vars(members))
      f%total_var = f%factor_var + f%idio_var
      f%r2 = 0.0_dp
      if (f%total_var > 0.0_dp) f%r2 = f%factor_var/f%total_var
      contrib = f%beta*matmul(sigma, f%beta)
      f%dominant = 0
      if (any(contrib > 0.0_dp)) f%dominant = maxloc(contrib, dim=1)
      fps = [fps, f]
   end block
end do
end function snapshot_fingerprints

real(dp) function overlap(a, b, common, metric)
integer, intent(in) :: a(:), b(:)
logical, intent(in) :: common(:)
character(len=*), intent(in) :: metric
integer :: na, nb, inter, uni, i
logical :: ina, inb
na = 0; nb = 0; inter = 0; uni = 0
do i = 1, size(common)
   if (.not. common(i)) cycle
   ina = any(a == i)
   inb = any(b == i)
   if (ina) na = na + 1
   if (inb) nb = nb + 1
   if (ina .and. inb) inter = inter + 1
   if (ina .or. inb) uni = uni + 1
end do
overlap = 0.0_dp
if (na == 0 .or. nb == 0) return
if (metric == 'jaccard') then
   overlap = real(inter, dp)/uni
else
   overlap = real(inter, dp)/min(na, nb)
end if
end function overlap

subroutine qualifies(fa, fb, common, sigma_bar, metric, combine, band, cut, w_overlap, ok, wt)
! _qualifies: gated (overlap above the band's top, or within it with a small spread vol) or
! blended (w_overlap * overlap + (1 - w_overlap) * exp(-spread_vol^2 / (2 cut^2)) >= 0.5)
type(fingerprint_t), intent(in) :: fa, fb
logical, intent(in) :: common(:)
real(dp), intent(in) :: sigma_bar(:, :), band(2), cut, w_overlap
character(len=*), intent(in) :: metric, combine
logical, intent(out) :: ok
real(dp), intent(out) :: wt
real(dp) :: ov, sv, sb, a
real(dp), allocatable :: d(:)
ov = overlap(fa%members, fb%members, common, metric)
d = fb%beta - fa%beta
sv = sqrt(max(dot_product(d, matmul(sigma_bar, d)), 0.0_dp))
sb = exp(-sv**2/(2.0_dp*cut**2))
if (combine == 'blend') then
   a = w_overlap*ov + (1.0_dp - w_overlap)*sb
   ok = a >= 0.5_dp
   wt = a
   return
end if
if (ov >= band(2)) then
   ok = .true.
   wt = ov + sb
else if (ov >= band(1) .and. sv <= cut) then
   ok = .true.
   wt = w_overlap*ov + (1.0_dp - w_overlap)*sb
else
   ok = .false.
   wt = 0.0_dp
end if
end subroutine qualifies

function members_mask(fps, n) result(mask)
type(fingerprint_t), intent(in) :: fps(:)
integer, intent(in) :: n
logical :: mask(n)
integer :: k
mask = .false.
do k = 1, size(fps)
   mask(fps(k)%members) = .true.
end do
end function members_mask

! ======================================================================== matching panels

subroutine add_event(ev, parent, child, date, kind)
type(lineage_event_t), allocatable, intent(inout) :: ev(:)
integer, intent(in) :: parent, child, date
character(len=*), intent(in) :: kind
ev = [ev, lineage_event_t(parent, child, date, kind)]
end subroutine add_event

subroutine match_panel_mcf(snaps, xc, n_assets, metric, combine, band, cut, w_overlap, bridge_window, bridge_decay, &
   relabel, ev)
! _match_panel_mcf: the qualifying links between dates up to bridge_window + 1 apart (weights decayed
! by bridge_decay per extra step, rounded on a 1e4 grid), one global maximum-weight matching, chains
! of matched nodes as derived ids
type(snapshot_fps_t), intent(in) :: snaps(:)
real(dp), intent(in) :: xc(:, :, :), band(2), cut, w_overlap, bridge_decay
integer, intent(in) :: n_assets, bridge_window
character(len=*), intent(in) :: metric, combine
integer, allocatable, intent(out) :: relabel(:, :)
type(lineage_event_t), allocatable, intent(out) :: ev(:)
integer, allocatable :: node_date(:), node_k(:), first_node(:), el(:), er(:), match(:), pred(:), did(:), order(:)
real(dp), allocatable :: ew(:), ewt(:), sbar(:, :)
logical, allocatable :: common(:)
logical :: ok
real(dp) :: wt, scaled
integer :: nd, nn, i, j, gap, a, b, e, v, cur, counter, best, t, jj
nd = size(snaps)
allocate (first_node(nd + 1))
nn = 0
do i = 1, nd
   first_node(i) = nn + 1
   nn = nn + size(snaps(i)%fps)
end do
first_node(nd + 1) = nn + 1
allocate (node_date(nn), node_k(nn))
do i = 1, nd
   do a = 1, size(snaps(i)%fps)
      node_date(first_node(i) + a - 1) = i
      node_k(first_node(i) + a - 1) = a
   end do
end do
allocate (el(0), er(0), ew(0), ewt(0))
do i = 1, nd
   do gap = 1, bridge_window + 1
      j = i + gap
      if (j > nd) exit
      sbar = psd_clip(0.5_dp*(xc(:, :, i) + xc(:, :, j)))
      common = members_mask(snaps(i)%fps, n_assets) .and. members_mask(snaps(j)%fps, n_assets)
      do a = 1, size(snaps(i)%fps)
         do b = 1, size(snaps(j)%fps)
            call qualifies(snaps(i)%fps(a), snaps(j)%fps(b), common, sbar, metric, combine, band, cut, w_overlap, ok, wt)
            if (.not. ok) cycle
            el = [el, first_node(i) + a - 1]
            er = [er, first_node(j) + b - 1]
            ew = [ew, wt*bridge_decay**(gap - 1)]
         end do
      end do
   end do
end do
! the integer-rounded weights handed to the matching (round half to even)
block
   integer, allocatable :: kl(:), kr(:)
   real(dp), allocatable :: kw(:)
   allocate (kl(0), kr(0), kw(0))
   do e = 1, size(ew)
      scaled = round_half_even(ew(e)*10000.0_dp)
      if (scaled > 0.0_dp) then
         kl = [kl, el(e)]
         kr = [kr, er(e)]
         kw = [kw, scaled]
      end if
   end do
   match = solve_max_weight_matching(nn, nn, kl, kr, kw)
end block
allocate (pred(nn), did(nn))
pred = 0
do v = 1, nn
   if (match(v) /= 0) pred(match(v)) = v
end do
! derived ids along the chains, starting nodes in (date, str(label)) order
order = [(v, v=1, nn)]
do i = 2, nn
   t = order(i)
   jj = i - 1
   do while (jj >= 1)
      if (.not. node_after(order(jj), t)) exit
      order(jj + 1) = order(jj)
      jj = jj - 1
   end do
   order(jj + 1) = t
end do
did = 0
counter = 0
allocate (relabel(0, 3))
do i = 1, nn
   v = order(i)
   if (pred(v) /= 0) cycle
   counter = counter + 1
   cur = v
   do while (cur /= 0)
      did(cur) = counter
      relabel = reshape([reshape(transpose(relabel), [size(relabel)]), node_date(cur), &
         snaps(node_date(cur))%fps(node_k(cur))%label, counter], [3, size(relabel, 1) + 1])
      relabel = transpose(relabel)
      cur = match(cur)
   end do
end do
allocate (ev(0))
do v = 1, nn
   if (pred(v) == 0) then
      best = best_edge(er, v, el)
      if (best > 0) then
         call add_event(ev, did(el(best)), did(v), node_date(v), 'split')
      else
         call add_event(ev, 0, did(v), node_date(v), 'birth')
      end if
   else
      if (node_date(v) - node_date(pred(v)) == 1) then
         call add_event(ev, did(pred(v)), did(v), node_date(v), 'continue')
      else
         call add_event(ev, did(pred(v)), did(v), node_date(v), 'bridge')
      end if
   end if
   if (match(v) == 0) then
      best = best_edge(el, v, er)
      if (best > 0) then
         call add_event(ev, did(v), did(er(best)), node_date(er(best)), 'merge')
      else
         call add_event(ev, did(v), 0, node_date(v), 'death')
      end if
   end if
end do
contains
   integer function best_edge(side, node, other) result(best)
   ! the first edge of largest weight among those with side == node
   integer, intent(in) :: side(:), node, other(:)
   integer :: e2
   best = 0
   do e2 = 1, size(side)
      if (side(e2) /= node) cycle
      if (best == 0) then
         best = e2
      else if (ew(e2) > ew(best)) then
         best = e2
      end if
   end do
   if (size(other) < 0) best = 0
   end function best_edge
   logical function node_after(p, q)
   ! (date, str(label)) ordering of the starting nodes
   integer, intent(in) :: p, q
   character(len=16) :: sp, sq
   if (node_date(p) /= node_date(q)) then
      node_after = node_date(p) > node_date(q)
   else
      write (sp, '(i0)') snaps(node_date(p))%fps(node_k(p))%label
      write (sq, '(i0)') snaps(node_date(q))%fps(node_k(q))%label
      node_after = lgt(trim(sp), trim(sq))
   end if
   end function node_after
end subroutine match_panel_mcf

real(dp) function round_half_even(x) result(r)
real(dp), intent(in) :: x
r = anint(x)
if (abs(x - aint(x)) == 0.5_dp) r = 2.0_dp*anint(x/2.0_dp)
end function round_half_even

subroutine match_panel_greedy(snaps, xc, dates, n_assets, metric, combine, band, cut, w_overlap, bridge_window, relabel, ev)
! _match_panel: date by date, the linear assignment of the qualifying links, unmatched clusters
! taking their best link (a split when its parent is already used), else reviving a dormant track
! within the bridge window, else a birth; unmatched parents merge into their best child or die
type(snapshot_fps_t), intent(in) :: snaps(:)
real(dp), intent(in) :: xc(:, :, :), dates(:), band(2), cut, w_overlap
integer, intent(in) :: n_assets, bridge_window
character(len=*), intent(in) :: metric, combine
integer, allocatable, intent(out) :: relabel(:, :)
type(lineage_event_t), allocatable, intent(out) :: ev(:)
integer, allocatable :: prev_ids(:), next_ids(:), rows(:), cols(:), mt(:), dorm_id(:), dorm_date(:), dorm_k(:)
real(dp), allocatable :: links(:, :), cost(:, :), sbar(:, :)
logical, allocatable :: islink(:, :), consumed(:), common(:), keep(:)
logical :: ok
real(dp) :: wt, big, best_wt
integer :: nd, di, na, nb, a, b, r, counter, best, revived, k, q
nd = size(snaps)
counter = 0
allocate (relabel(0, 3), ev(0), dorm_id(0), dorm_date(0), dorm_k(0))
do di = 1, nd
   nb = size(snaps(di)%fps)
   if (di == 1) then
      allocate (prev_ids(nb))
      do b = 1, nb
         counter = counter + 1
         prev_ids(b) = counter
         call add_relabel(di, snaps(di)%fps(b)%label, counter)
         call add_event(ev, 0, counter, di, 'birth')
      end do
      cycle
   end if
   na = size(snaps(di - 1)%fps)
   sbar = psd_clip(0.5_dp*(xc(:, :, di - 1) + xc(:, :, di)))
   common = members_mask(snaps(di - 1)%fps, n_assets) .and. members_mask(snaps(di)%fps, n_assets)
   allocate (links(na, nb), islink(na, nb))
   links = 0.0_dp
   islink = .false.
   do a = 1, na
      do b = 1, nb
         call qualifies(snaps(di - 1)%fps(a), snaps(di)%fps(b), common, sbar, metric, combine, band, cut, w_overlap, ok, wt)
         islink(a, b) = ok
         if (ok) links(a, b) = wt
      end do
   end do
   allocate (mt(na))
   mt = 0
   if (any(islink)) then
      big = maxval(links, mask=islink) + 1.0_dp
      cost = merge(big - links, big, islink)
      call linear_sum_assignment(cost, rows, cols)
      do r = 1, size(rows)
         if (islink(rows(r), cols(r))) mt(rows(r)) = cols(r)
      end do
   end if
   allocate (next_ids(nb), consumed(na))
   next_ids = 0
   consumed = .false.
   do a = 1, na
      if (mt(a) == 0) cycle
      next_ids(mt(a)) = prev_ids(a)
      consumed(a) = .true.
      call add_event(ev, prev_ids(a), prev_ids(a), di, 'continue')
   end do
   do b = 1, nb
      if (next_ids(b) /= 0) cycle
      best = 0
      do a = 1, na
         if (.not. islink(a, b)) cycle
         if (best == 0) then
            best = a
         else if (links(a, b) > links(best, b)) then
            best = a
         end if
      end do
      if (best > 0) then
         if (consumed(best)) then
            counter = counter + 1
            next_ids(b) = counter
            call add_event(ev, prev_ids(best), counter, di, 'split')
         else
            next_ids(b) = prev_ids(best)
            consumed(best) = .true.
            call add_event(ev, prev_ids(best), prev_ids(best), di, 'continue')
         end if
         cycle
      end if
      revived = 0
      best_wt = -huge(1.0_dp)
      do k = 1, size(dorm_id)
         if (dates(di) - dates(dorm_date(k)) <= 0.0_dp) cycle
         if (di - dorm_date(k) > bridge_window + 1) cycle
         block
            logical :: uni(n_assets)
            uni = .false.
            uni(snaps(dorm_date(k))%fps(dorm_k(k))%members) = .true.
            uni(snaps(di)%fps(b)%members) = .true.
            call qualifies(snaps(dorm_date(k))%fps(dorm_k(k)), snaps(di)%fps(b), uni, sbar, metric, combine, band, cut, &
               w_overlap, ok, wt)
         end block
         if (ok .and. wt > best_wt) then
            revived = k
            best_wt = wt
         end if
      end do
      if (revived > 0) then
         next_ids(b) = dorm_id(revived)
         call add_event(ev, dorm_id(revived), dorm_id(revived), di, 'continue')
         dorm_id = [dorm_id(:revived - 1), dorm_id(revived + 1:)]
         dorm_date = [dorm_date(:revived - 1), dorm_date(revived + 1:)]
         dorm_k = [dorm_k(:revived - 1), dorm_k(revived + 1:)]
      else
         counter = counter + 1
         next_ids(b) = counter
         call add_event(ev, 0, counter, di, 'birth')
      end if
   end do
   do a = 1, na
      if (consumed(a)) cycle
      best = 0
      do b = 1, nb
         if (.not. islink(a, b)) cycle
         if (best == 0) then
            best = b
         else if (links(a, b) > links(a, best)) then
            best = b
         end if
      end do
      if (best > 0) then
         call add_event(ev, prev_ids(a), next_ids(best), di, 'merge')
         consumed(a) = .true.
      end if
   end do
   do a = 1, na
      if (consumed(a)) cycle
      q = findloc(dorm_id, prev_ids(a), dim=1)
      if (q > 0) then
         dorm_date(q) = di - 1
         dorm_k(q) = a
      else
         dorm_id = [dorm_id, prev_ids(a)]
         dorm_date = [dorm_date, di - 1]
         dorm_k = [dorm_k, a]
      end if
      call add_event(ev, prev_ids(a), 0, di, 'death')
   end do
   keep = di - dorm_date <= bridge_window + 1
   dorm_id = pack(dorm_id, keep)
   dorm_date = pack(dorm_date, keep)
   dorm_k = pack(dorm_k, keep)
   do b = 1, nb
      call add_relabel(di, snaps(di)%fps(b)%label, next_ids(b))
   end do
   prev_ids = next_ids
   deallocate (links, islink, mt, next_ids, consumed)
end do
contains
   subroutine add_relabel(d, label, id)
   integer, intent(in) :: d, label, id
   integer, allocatable :: tmp(:, :)
   allocate (tmp(size(relabel, 1) + 1, 3))
   tmp(:size(relabel, 1), :) = relabel
   tmp(size(tmp, 1), :) = [d, label, id]
   call move_alloc(tmp, relabel)
   end subroutine add_relabel
end subroutine match_panel_greedy

! ======================================================================== tracks and classification

function analyze_cluster_lineage(covar_data, factor_names, overlap_metric, combine, overlap_band, spread_vol_cut, &
   bridge_window, bridge_decay, w_overlap, weighting, taxonomy, method) result(rep)
! analyze_cluster_lineage on a rolling covariance history whose snapshots carry cluster labels
type(rolling_factor_covar_t), intent(in) :: covar_data
character(len=*), intent(in) :: factor_names(:)
character(len=*), intent(in), optional :: overlap_metric, combine, weighting, method
real(dp), intent(in), optional :: overlap_band(2), spread_vol_cut, bridge_decay, w_overlap
integer, intent(in), optional :: bridge_window
type(taxonomy_t), intent(in), optional :: taxonomy
type(lineage_report_t) :: rep
type(snapshot_fps_t), allocatable :: snaps(:)
type(taxonomy_t) :: cfg
real(dp), allocatable :: xc(:, :, :)
character(len=16) :: om, cb, wg, me
real(dp) :: band(2), cut, decay, wo
integer :: nd, i, bw, k, nf
om = 'overlap'; if (present(overlap_metric)) om = overlap_metric
cb = 'gated'; if (present(combine)) cb = combine
wg = 'equal'; if (present(weighting)) wg = weighting
me = 'mcf'; if (present(method)) me = method
band = [0.15_dp, 0.6_dp]; if (present(overlap_band)) band = overlap_band
cut = 0.015_dp; if (present(spread_vol_cut)) cut = spread_vol_cut
decay = 0.5_dp; if (present(bridge_decay)) decay = bridge_decay
wo = 0.6_dp; if (present(w_overlap)) wo = w_overlap
bw = 6; if (present(bridge_window)) bw = bridge_window
if (present(taxonomy)) cfg = taxonomy
nd = size(covar_data%snapshots)
nf = size(factor_names)
rep%n_dates = nd
rep%n_assets = size(covar_data%snapshots(1)%y_betas, 1)
rep%factor_names = factor_names
allocate (snaps(nd), xc(nf, nf, nd))
do i = 1, nd
   snaps(i)%fps = snapshot_fingerprints(covar_data%snapshots(i), trim(wg))
   xc(:, :, i) = psd_clip(covar_data%snapshots(i)%x_covar)
end do
if (me == 'mcf' .or. me == 'graph') then
   call match_panel_mcf(snaps, xc, rep%n_assets, trim(om), trim(cb), band, cut, wo, bw, decay, rep%relabel, rep%lineage)
else
   call match_panel_greedy(snaps, xc, covar_data%dates, rep%n_assets, trim(om), trim(cb), band, cut, wo, bw, rep%relabel, &
      rep%lineage)
end if
call build_tracks(rep, snaps)
call classify(rep, xc, cfg)
rep%factor_covar = sum(xc, dim=3)/nd
k = 0
end function analyze_cluster_lineage

subroutine build_tracks(rep, snaps)
! _build_tracks: per derived id (increasing), its fingerprints in date order
type(lineage_report_t), intent(inout) :: rep
type(snapshot_fps_t), intent(in) :: snaps(:)
integer, allocatable :: rows(:)
integer :: ntr, d, i, r, k
ntr = maxval(rep%relabel(:, 3))
allocate (rep%tracks(ntr))
do d = 1, ntr
   rows = pack([(i, i=1, size(rep%relabel, 1))], rep%relabel(:, 3) == d)
   call sort_rows_by_date(rows)
   associate (tp => rep%tracks(d))
      allocate (tp%dates(size(rows)), tp%size(size(rows)), tp%dominant(size(rows)), tp%raw_label(size(rows)), &
         tp%betas(size(rows), size(rep%factor_names)), tp%factor_vol(size(rows)), tp%idio_vol(size(rows)), &
         tp%total_vol(size(rows)), tp%r2(size(rows)), tp%fp(size(rows)))
      do r = 1, size(rows)
         k = findloc([(snaps(rep%relabel(rows(r), 1))%fps(i)%label, i=1, size(snaps(rep%relabel(rows(r), 1))%fps))], &
            rep%relabel(rows(r), 2), dim=1)
         tp%fp(r) = snaps(rep%relabel(rows(r), 1))%fps(k)
         tp%dates(r) = rep%relabel(rows(r), 1)
         tp%raw_label(r) = rep%relabel(rows(r), 2)
         tp%betas(r, :) = tp%fp(r)%beta
         tp%factor_vol(r) = sqrt(tp%fp(r)%factor_var)
         tp%idio_vol(r) = sqrt(tp%fp(r)%idio_var)
         tp%total_vol(r) = sqrt(tp%fp(r)%total_var)
         tp%r2(r) = tp%fp(r)%r2
         tp%size(r) = size(tp%fp(r)%members)
         tp%dominant(r) = tp%fp(r)%dominant
      end do
   end associate
end do
contains
   subroutine sort_rows_by_date(rr)
   integer, intent(inout) :: rr(:)
   integer :: a, b, t
   do a = 2, size(rr)
      t = rr(a)
      b = a - 1
      do while (b >= 1)
         if (rep%relabel(rr(b), 1) <= rep%relabel(t, 1)) exit
         rr(b + 1) = rr(b)
         b = b - 1
      end do
      rr(b + 1) = t
   end do
   end subroutine sort_rows_by_date
end subroutine build_tracks

function factor_name(rep, k) result(s)
type(lineage_report_t), intent(in) :: rep
integer, intent(in) :: k
character(len=32) :: s
if (k == 0) then
   s = 'Idio'
else
   s = rep%factor_names(k)
end if
end function factor_name

subroutine classify(rep, xc, cfg)
! _classify: track type from the modal dominant factor and the mean equity loading, beta stability
! (median Mahalanobis distance of the loadings from their mean), persistence from coverage, the
! volatility regime and trend of the factor vol; beta breaks where the distance reaches the
! drifting cut
type(lineage_report_t), intent(inout) :: rep
real(dp), intent(in) :: xc(:, :, :)
type(taxonomy_t), intent(in) :: cfg
real(dp), allocatable :: mb(:), sig(:, :), dists(:), dv(:), xs(:)
integer :: d, nl, k, modal, best_count, cnt, ie, i
real(dp) :: eq, s, modal_frac, mfv
allocate (rep%classification(size(rep%tracks)), rep%transitions(0, 3))
ie = 0
do k = 1, size(rep%factor_names)
   if (rep%factor_names(k) == cfg%equity_factor) ie = k
end do
do d = 1, size(rep%tracks)
   associate (tp => rep%tracks(d), c => rep%classification(d))
      nl = size(tp%dates)
      c%coverage = real(nl, dp)/rep%n_dates
      c%lifetime = nl
      ! value_counts: the most frequent dominant factor (first seen on ties)
      modal = tp%dominant(1)
      best_count = 0
      do i = 1, nl
         cnt = count(tp%dominant == tp%dominant(i))
         if (cnt > best_count) then
            best_count = cnt
            modal = tp%dominant(i)
         end if
      end do
      modal_frac = real(best_count, dp)/nl
      mb = sum(tp%betas, dim=1)/nl
      eq = 0.0_dp
      if (ie > 0) eq = mb(ie)
      if (modal_frac < cfg%mixed_dominant_frac) then
         c%track_type = 'Mixed'
      else if (factor_name(rep, modal) == cfg%equity_factor) then
         if (eq >= cfg%high_beta) then
            c%track_type = 'Equity-HighBeta'
         else if (eq <= cfg%defensive_beta) then
            c%track_type = 'Equity-Defensive'
         else
            c%track_type = 'Equity-Core'
         end if
      else
         c%track_type = factor_name(rep, modal)
      end if
      c%modal_dom = factor_name(rep, modal)
      sig = 0.0_dp*xc(:, :, 1)
      do i = 1, nl
         sig = sig + xc(:, :, tp%dates(i))
      end do
      sig = psd_clip(sig/nl)
      allocate (dists(nl))
      do i = 1, nl
         dv = tp%betas(i, :) - mb
         dists(i) = sqrt(max(dot_product(dv, matmul(sig, dv)), 0.0_dp))
      end do
      s = median(dists)
      c%beta_stability = s
      if (s <= cfg%stable_spread_vol) then
         c%stability_label = 'Stable'
      else if (s >= cfg%drifting_spread_vol) then
         c%stability_label = 'Drifting'
      else
         c%stability_label = 'Transitioning'
      end if
      if (c%coverage >= cfg%core_coverage) then
         c%persistence = 'Core'
      else if (c%coverage < cfg%transient_coverage) then
         c%persistence = 'Transient'
      else
         c%persistence = 'Episodic'
      end if
      mfv = sum(tp%factor_vol)/nl
      c%mean_factor_vol = mfv
      if (mfv < cfg%vol_low) then
         c%vol_regime = 'Low'
      else if (mfv > cfg%vol_high) then
         c%vol_regime = 'High'
      else
         c%vol_regime = 'Mid'
      end if
      c%vol_trend = 0.0_dp
      if (nl >= 3) then
         xs = [(real(i - 1, dp), i=1, nl)]
         c%vol_trend = sum((xs - sum(xs)/nl)*(tp%factor_vol - mfv))/sum((xs - sum(xs)/nl)**2)
      end if
      do i = 1, nl
         if (dists(i) >= cfg%drifting_spread_vol) then
            rep%transitions = transpose(reshape([reshape(transpose(rep%transitions), [size(rep%transitions)]), &
               real(d, dp), real(tp%dates(i), dp), dists(i)], [3, size(rep%transitions, 1) + 1]))
         end if
      end do
      deallocate (dists)
   end associate
end do
contains
   real(dp) function median(v)
   real(dp), intent(in) :: v(:)
   real(dp) :: w(size(v)), t
   integer :: a, b, n
   n = size(v)
   if (n == 0) then
      median = 0.0_dp
      return
   end if
   w = v
   do a = 2, n
      t = w(a)
      b = a - 1
      do while (b >= 1)
         if (w(b) <= t) exit
         w(b + 1) = w(b)
         b = b - 1
      end do
      w(b + 1) = t
   end do
   if (mod(n, 2) == 1) then
      median = w((n + 1)/2)
   else
      median = 0.5_dp*(w(n/2) + w(n/2 + 1))
   end if
   end function median
end subroutine classify

! ======================================================================== labels and panels

function factor_labels(rep, hi_beta, lo_beta, secondary_share, vol_low, vol_high) result(labels)
! RiskClusterReport.factor_labels: primary (and a large enough secondary) factor of the variance
! contributions of the mean loadings, a description for Equity / Rates / short exposures, and the
! volatility band
type(lineage_report_t), intent(in) :: rep
real(dp), intent(in), optional :: hi_beta, lo_beta, secondary_share, vol_low, vol_high
character(len=80), allocatable :: labels(:)
real(dp), allocatable :: b(:), contrib(:), shares(:)
integer, allocatable :: order(:)
character(len=40) :: desc, vol
character(len=80) :: lab
real(dp) :: hb, lb, ss, vl, vh, fv
integer :: d, nf, i, j, t, ie, ir
hb = 0.7_dp; if (present(hi_beta)) hb = hi_beta
lb = 0.3_dp; if (present(lo_beta)) lb = lo_beta
ss = 0.35_dp; if (present(secondary_share)) ss = secondary_share
vl = 0.05_dp; if (present(vol_low)) vl = vol_low
vh = 0.12_dp; if (present(vol_high)) vh = vol_high
nf = size(rep%factor_names)
ie = findloc([(rep%factor_names(i) == 'Equity', i=1, nf)], .true., dim=1)
ir = findloc([(rep%factor_names(i) == 'Rates', i=1, nf)], .true., dim=1)
allocate (labels(size(rep%tracks)))
do d = 1, size(rep%tracks)
   b = sum(rep%tracks(d)%betas, dim=1)/size(rep%tracks(d)%dates)
   contrib = max(b*matmul(rep%factor_covar, b), 0.0_dp)
   if (sum(contrib) <= 0.0_dp) then
      labels(d) = 'Idiosyncratic'
      cycle
   end if
   ! np.argsort(contrib)[::-1]: descending, the later index first among equal contributions
   order = [(i, i=1, nf)]
   do i = 2, nf
      t = order(i)
      j = i - 1
      do while (j >= 1)
         if (contrib(order(j)) > contrib(t)) exit
         order(j + 1) = order(j)
         j = j - 1
      end do
      order(j + 1) = t
   end do
   shares = contrib/sum(contrib)
   if (order(1) == ie .and. ie > 0) then
      if (b(ie) >= hb) then
         desc = 'high-β'
      else if (b(ie) <= lb) then
         desc = 'defensive'
      else
         desc = 'core'
      end if
   else if (order(1) == ir .and. ir > 0) then
      if (b(ir) > 0.0_dp) then
         desc = 'long-duration'
      else
         desc = 'short-duration'
      end if
   else if (b(order(1)) < 0.0_dp) then
      desc = 'short'
   else
      desc = ''
   end if
   fv = sum(rep%tracks(d)%factor_vol)/size(rep%tracks(d)%dates)
   if (fv < vl) then
      vol = 'low-vol'
   else if (fv > vh) then
      vol = 'high-vol'
   else
      vol = 'mid-vol'
   end if
   lab = trim(rep%factor_names(order(1)))
   if (len_trim(desc) > 0) lab = trim(lab)//' '//trim(desc)
   if (nf > 1) then
      if (shares(order(2)) >= ss) lab = trim(lab)//' + '//trim(rep%factor_names(order(2)))
   end if
   labels(d) = trim(lab)//' · '//trim(vol)
end do
end function factor_labels

function label_tracks(rep, sub_class, asset_class, equity_factor, purity_cut) result(labels)
! RiskClusterReport.label_tracks: the dominant sub asset class of a track's members over its life
! (if its share reaches purity_cut, else 'Diversified <modal class>'), with the equity character or
! the modal dominant factor
type(lineage_report_t), intent(in) :: rep
character(len=*), intent(in) :: sub_class(:), asset_class(:)
character(len=*), intent(in), optional :: equity_factor
real(dp), intent(in), optional :: purity_cut
character(len=120), allocatable :: labels(:)
character(len=64), allocatable :: sv(:), av(:)
character(len=64) :: theme, top_s, modal_a, ch
character(len=32) :: ef
real(dp) :: pc, eq
integer :: d, r, k, ie, i
ef = 'Equity'; if (present(equity_factor)) ef = equity_factor
pc = 0.5_dp; if (present(purity_cut)) pc = purity_cut
ie = 0
do i = 1, size(rep%factor_names)
   if (rep%factor_names(i) == ef) ie = i
end do
allocate (labels(size(rep%tracks)))
do d = 1, size(rep%tracks)
   allocate (sv(0), av(0))
   do r = 1, size(rep%tracks(d)%dates)
      do k = 1, size(rep%tracks(d)%fp(r)%members)
         i = rep%tracks(d)%fp(r)%members(k)
         if (len_trim(sub_class(i)) > 0 .and. trim(sub_class(i)) /= '---') sv = [sv, sub_class(i)(1:min(64, len(sub_class)))]
         if (len_trim(asset_class(i)) > 0) av = [av, asset_class(i)(1:min(64, len(asset_class)))]
      end do
   end do
   if (size(sv) == 0) then
      labels(d) = rep%classification(d)%track_type
      deallocate (sv, av)
      cycle
   end if
   call mode_of(sv, top_s, k)
   modal_a = ''
   if (size(av) > 0) call mode_of(av, modal_a, i)
   if (real(k, dp)/size(sv) >= pc) then
      theme = top_s
   else if (size(av) > 0) then
      theme = 'Diversified '//trim(modal_a)
   else
      theme = 'Mixed'
   end if
   if (size(av) > 0 .and. trim(modal_a) == trim(ef)) then
      eq = 0.0_dp
      if (ie > 0) eq = sum(rep%tracks(d)%betas(:, ie))/size(rep%tracks(d)%dates)
      if (.not. is_finite(eq)) eq = 0.0_dp
      if (eq >= 0.7_dp) then
         ch = 'high-β'
      else if (eq <= 0.3_dp) then
         ch = 'defensive'
      else
         ch = 'core'
      end if
   else
      ch = rep%classification(d)%modal_dom
   end if
   labels(d) = trim(theme)//' · '//trim(ch)
   deallocate (sv, av)
end do
contains
   subroutine mode_of(v, top, cnt)
   ! the most frequent value: value_counts order for the share, Series.mode (smallest) for ties
   character(len=*), intent(in) :: v(:)
   character(len=*), intent(out) :: top
   integer, intent(out) :: cnt
   integer :: a, c
   cnt = 0
   top = ''
   do a = 1, size(v)
      c = count(v == v(a))
      if (c > cnt .or. (c == cnt .and. llt(trim(v(a)), trim(top)))) then
         cnt = c
         top = v(a)
      end if
   end do
   end subroutine mode_of
end function label_tracks

function membership_panel(rep) result(panel)
! to_membership_panel: the derived id of every asset at every date (0 = unclustered)
type(lineage_report_t), intent(in) :: rep
integer, allocatable :: panel(:, :)
integer :: d, r
allocate (panel(rep%n_dates, rep%n_assets))
panel = 0
do d = 1, size(rep%tracks)
   do r = 1, size(rep%tracks(d)%dates)
      panel(rep%tracks(d)%dates(r), rep%tracks(d)%fp(r)%members) = d
   end do
end do
end function membership_panel

function labels_at(rep, dates, date, labels) result(asset_labels)
! labels_at: the label of each asset's track at the last panel date on or before date ('' when the
! asset is unclustered or no date precedes)
type(lineage_report_t), intent(in) :: rep
real(dp), intent(in) :: dates(:), date
character(len=*), intent(in) :: labels(:)
character(len=len(labels)), allocatable :: asset_labels(:)
integer, allocatable :: panel(:, :)
integer :: k, i, j
allocate (asset_labels(rep%n_assets))
asset_labels = ''
k = 0
do i = 1, size(dates)
   if (dates(i) <= date) k = i
end do
if (k == 0) return
panel = membership_panel(rep)
do j = 1, rep%n_assets
   if (panel(k, j) > 0) asset_labels(j) = labels(panel(k, j))
end do
end function labels_at

end module fl_lineage
