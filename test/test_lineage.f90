! Risk-cluster lineage (fl_lineage) against factorlasso (data/lineage, python/ref_lineage.py):
! the assignment primitives, then the mcf, greedy and blended matchings of an evolving cluster
! history (relabels, events, tracks, classification, labels, membership panel).
program test_lineage
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_covariance, only: rolling_factor_covar_t
use fl_lineage
implicit none
type(rolling_factor_covar_t) :: roll
type(lineage_report_t) :: rep
real(dp), allocatable :: tmp(:, :), labels(:, :), e(:, :)
integer, allocatable :: rows(:), cols(:), m(:)
character(len=128), allocatable :: sub_class(:), asset_class(:)
character(len=1) :: c1
character(len=8), parameter :: names(3) = [character(len=8) :: 'mcf', 'greedy', 'blend']
real(dp), parameter :: cost(3, 4) = reshape([4.0_dp, 2.0_dp, 3.0_dp, 1.0_dp, 0.5_dp, 2.0_dp, 3.0_dp, 5.0_dp, 2.0_dp, &
   2.5_dp, 1.0_dp, 0.1_dp], [3, 4])
integer :: i, k, nd

! ------------------------------------------------------------------ assignment primitives
call linear_sum_assignment(cost, rows, cols)
tmp = ref('lineage/lsa')
call check('linear_sum_assignment (3 x 4)', real(cols - 1, dp), tmp(1, 1:3), 0.0_dp)
call linear_sum_assignment(transpose(cost), rows, cols)
call check('linear_sum_assignment (4 x 3)', real([rows - 1, cols - 1], dp), tmp(1, 5:10), 0.0_dp)
m = solve_max_weight_matching(4, 3, [1, 1, 2, 3, 3, 4], [2, 3, 2, 1, 3, 3], [3.0_dp, 2.0_dp, 2.5_dp, 1.0_dp, 4.0_dp, 1.0_dp])
tmp = ref('lineage/matching')
call check('maximum-weight matching', real(m - 1, dp), tmp(1, :), 0.0_dp)

! ------------------------------------------------------------------ the rolling history
labels = ref('lineage/labels')
tmp = ref('lineage/days')
nd = size(labels, 1)
roll%dates = tmp(1, :)
allocate (roll%snapshots(nd))
do i = 1, nd
   write (c1, '(i1)') i - 1
   roll%snapshots(i)%x_covar = ref('lineage/x_covar'//c1)
   roll%snapshots(i)%y_betas = ref('lineage/betas'//c1)
   tmp = ref('lineage/rv'//c1)
   roll%snapshots(i)%residual_vars = tmp(1, :)
   roll%snapshots(i)%clusters = nint(labels(i, :))
end do
sub_class = ref_lines('lineage/sub_class')
asset_class = ref_lines('lineage/asset_class')
do k = 1, 3
   select case (k)
   case (1)
      rep = analyze_cluster_lineage(roll, [character(len=8) :: 'Equity', 'Rates', 'Credit'])
   case (2)
      rep = analyze_cluster_lineage(roll, [character(len=8) :: 'Equity', 'Rates', 'Credit'], method='greedy')
   case (3)
      rep = analyze_cluster_lineage(roll, [character(len=8) :: 'Equity', 'Rates', 'Credit'], combine='blend', &
         weighting='inv_vol', overlap_metric='jaccard', bridge_window=2)
   end select
   call compare(trim(names(k)))
end do
call report('test_lineage')
contains
subroutine compare(name)
character(len=*), intent(in) :: name
character(len=128), allocatable :: s(:)
character(len=80), allocatable :: fl(:)
character(len=120), allocatable :: lt(:)
real(dp), allocatable :: rl(:, :), vols(:, :), tr(:, :)
integer :: j, n
logical :: ok
rl = real(rep%relabel, dp)
call sort_relabel(rl)
call check(name//' relabel (date, raw label, derived id)', rl, ref('lineage/'//name//'_relabel'), 0.0_dp)
e = ref('lineage/'//name//'_lineage')
s = ref_lines('lineage/'//name//'_events')
ok = size(rep%lineage) == size(e, 1)
if (ok) then
   do j = 1, size(rep%lineage)
      ok = ok .and. rep%lineage(j)%parent == nint(e(j, 1)) .and. rep%lineage(j)%child == nint(e(j, 2)) .and. &
         rep%lineage(j)%date == nint(e(j, 3)) .and. trim(rep%lineage(j)%event) == trim(s(j))
   end do
end if
if (.not. ok) then
   write (*, '(a, 2i5)') '  events: ', size(rep%lineage), size(e, 1)
   do j = 1, min(size(rep%lineage), size(e, 1))
      if (rep%lineage(j)%parent /= nint(e(j, 1)) .or. rep%lineage(j)%child /= nint(e(j, 2)) .or. &
         rep%lineage(j)%date /= nint(e(j, 3)) .or. trim(rep%lineage(j)%event) /= trim(s(j))) then
         write (*, '(a, i4, 3i5, 1x, a, 3i5, 1x, a)') '  first mismatch ', j, rep%lineage(j)%parent, rep%lineage(j)%child, &
            rep%lineage(j)%date, trim(rep%lineage(j)%event), nint(e(j, :)), trim(s(j))
         exit
      end if
   end do
end if
call check_true(name//' lineage events', ok)
e = ref('lineage/'//name//'_class')
n = size(rep%classification)
call check(name//' classification numbers', reshape([(rep%classification(j)%beta_stability, j=1, n), &
   (rep%classification(j)%coverage, j=1, n), (real(rep%classification(j)%lifetime, dp), j=1, n), &
   (rep%classification(j)%mean_factor_vol, j=1, n), (rep%classification(j)%vol_trend, j=1, n)], [n, 5]), e, 1.0e-12_dp, &
   1.0e-15_dp)
s = ref_lines('lineage/'//name//'_class')
ok = size(s) == n
do j = 1, min(n, size(s))
   ok = ok .and. trim(rep%classification(j)%track_type)//'|'//trim(rep%classification(j)%stability_label)//'|'// &
      trim(rep%classification(j)%persistence)//'|'//trim(rep%classification(j)%vol_regime)//'|'// &
      trim(rep%classification(j)%modal_dom) == trim(s(j))
end do
call check_true(name//' classification labels', ok)
tr = ref('lineage/'//name//'_transitions')
if (size(rep%transitions, 1) == 0) then
   call check_true(name//' no beta breaks', all(tr == 0.0_dp))
else
   ! the Python detail string keeps three decimals of the spread vol
   call check(name//' beta breaks', rep%transitions, tr, 0.0_dp, 5.1e-4_dp)
end if
call check(name//' average factor covariance', rep%factor_covar, ref('lineage/'//name//'_factor_covar'), 1.0e-13_dp)
fl = factor_labels(rep)
s = ref_lines('lineage/'//name//'_factor_labels')
call check_true(name//' factor labels', all([(trim(fl(j)) == trim(s(j)), j=1, size(fl))]) .and. size(fl) == size(s))
lt = label_tracks(rep, sub_class, asset_class)
s = ref_lines('lineage/'//name//'_meta_labels')
call check_true(name//' metadata labels', all([(trim(lt(j)) == trim(s(j)), j=1, size(lt))]) .and. size(lt) == size(s))
call check(name//' membership panel', real(membership_panel(rep), dp), ref('lineage/'//name//'_membership'), 0.0_dp)
allocate (vols(0, 4))
do j = 1, size(rep%tracks)
   vols = reshape([reshape(transpose(vols), [size(vols)]), reshape(transpose(reshape([rep%tracks(j)%factor_vol, &
      rep%tracks(j)%idio_vol, rep%tracks(j)%total_vol, rep%tracks(j)%r2], [size(rep%tracks(j)%dates), 4])), &
      [4*size(rep%tracks(j)%dates)])], [4, size(vols, 1) + size(rep%tracks(j)%dates)])
   vols = transpose(vols)
end do
call check(name//' track vols and R2', vols, ref('lineage/'//name//'_track_vols'), 1.0e-12_dp)
end subroutine compare

subroutine sort_relabel(a)
real(dp), intent(inout) :: a(:, :)
real(dp) :: t(size(a, 2))
integer :: i2, j2
do i2 = 2, size(a, 1)
   t = a(i2, :)
   j2 = i2 - 1
   do while (j2 >= 1)
      if (a(j2, 1) < t(1) .or. (a(j2, 1) == t(1) .and. a(j2, 2) <= t(2))) exit
      a(j2 + 1, :) = a(j2, :)
      j2 = j2 - 1
   end do
   a(j2 + 1, :) = t
end do
end subroutine sort_relabel

function ref_lines(name) result(lines)
! the string reference data/<name>_str.txt: a count, then one value per line
character(len=*), intent(in) :: name
character(len=128), allocatable :: lines(:)
integer :: iu, n, j
open (newunit=iu, file='data/'//name//'_str.txt', status='old', action='read')
read (iu, *) n
allocate (lines(n))
do j = 1, n
   read (iu, '(a)') lines(j)
end do
close (iu)
end function ref_lines
end program test_lineage
