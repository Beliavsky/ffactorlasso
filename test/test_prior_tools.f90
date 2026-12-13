! Prior risk bounds, prior inference wrappers and the expert factor map (fl_prior_tools) against
! factorlasso (data/prior_tools, python/ref_prior_tools.py).
program test_prior_tools
use fl_kinds, only: dp, verbose_warnings
use fl_testing, only: ref, check, check_true, report
use fl_inference, only: linear_hac_geometry_t, geometry_statistics, ar1_interval_t
use fl_prior_tools
implicit none
real(dp), allocatable :: e(:, :), f(:, :), cov(:, :), tmp(:, :), y(:, :), design(:, :), est(:), se(:), a(:, :)
character(len=128), allocatable :: names(:), classes(:), sel(:), src(:), rul(:), tickers(:)
type(dominance_info_t) :: g
type(linear_hac_geometry_t) :: geo
type(ar1_interval_t) :: ar
type(expert_resolution_t) :: r
character(len=16), parameter :: factors(7) = [character(len=16) :: 'Equity', 'Rates', 'Credit IG', 'Credit HY', &
   'Credit EM', 'Inflation', 'Gold']
integer :: i, j, t
integer, allocatable :: idx(:, :)
verbose_warnings = .false.
e = ref('prior_tools/risk')
allocate (a(size(e, 1), 3))
do i = 1, size(e, 1)
   a(i, 1) = two_factor_minimax_radius(e(i, 1), e(i, 2), e(i, 3))
   a(i, 2) = two_factor_limit_risk(a(i, 1), e(i, 1), e(i, 2), e(i, 3))
   a(i, 3) = two_factor_limit_risk(0.3_dp, e(i, 1), e(i, 2), e(i, 3), 2.0_dp, 0.2_dp)
end do
call check('two-factor minimax radius and limit risks', a, e(:, 4:6), 1.0e-14_dp, 1.0e-16_dp)
f = ref('prior_tools/factors')
t = size(f, 1)
allocate (cov(t, t))
do j = 1, t
   do i = 1, t
      cov(i, j) = 0.3_dp**abs(i - j)
   end do
end do
g = gaussian_dominance_information(f, cov)
tmp = ref('prior_tools/dominance')
call check('Gaussian dominance information', [g%information(1, 1), g%information(1, 2), g%information(2, 2), &
   g%sole_variance, g%coupling, g%secondary_variance, risk_rate(g, 0.1_dp), risk_rate(g, 10.0_dp)], tmp(1, :), 1.0e-12_dp)
allocate (design(t, 3))
design(:, 1) = 1.0_dp
design(:, 2:) = f
tmp = ref('prior_tools/wts')
geo = compute_prior_hac_geometry(design, tmp(1, :), 2, 2)
y = ref('prior_tools/y')
tmp = ref('prior_tools/geo_linear')
call check('prior HAC geometry', geo%linear, tmp(1, :), 1.0e-11_dp, 1.0e-15_dp)
call geometry_statistics(geo, y, est, se)
call check('prior geometry statistics', transpose(reshape([est, se], [2, 2])), ref('prior_tools/geo_stats'), 1.0e-11_dp)
ar = compute_ar1_prior_interval(geo, y, cells=31)
tmp = ref('prior_tools/crit')
call check('prior Gaussian and AR(1) critical values', [gaussian_prior_critical_value(geo, cov, 0.1_dp), &
   ar%critical_value, ar%lower], tmp(1, :), 1.0e-8_dp, 1.0e-12_dp)

! ------------------------------------------------------------------ expert map
names = ref_lines('prior_tools/names')
classes = ref_lines('prior_tools/classes')
allocate (tickers(size(names)))
do i = 1, size(names)
   write (tickers(i), '(a, i0)') 't', i - 1
end do
r = map_expert_factor_priors(tickers, names, factors, classes, [character(len=8) :: 'T25'], &
   [character(len=16) :: 'Rates'], [character(len=16) :: 'Credit IG'])
sel = ref_lines('prior_tools/selection')
src = ref_lines('prior_tools/source')
rul = ref_lines('prior_tools/rule')
call check_true('expert map selections (with asset classes)', same(r%selection, sel))
call check_true('expert map sources', same(r%source, src))
call check_true('expert map rules', same(r%rule, rul))
r = map_expert_factor_priors(tickers, names, [factors, 'Oil             '])
call check_true('expert map selections (names only)', same(r%selection, ref_lines('prior_tools/selection_noclass')))
call check_true('expert map rules (names only)', same(r%rule, ref_lines('prior_tools/rule_noclass')))
idx = expert_selection_indices(r, [factors, 'Oil             '])
call check_true('expert selections as factor indices', all(idx(15, :) == [2, 1]))
call report('test_prior_tools')
contains
logical function same(got, want)
character(len=*), intent(in) :: got(:), want(:)
integer :: k
character(len=128) :: w
same = size(got) == size(want)
do k = 1, min(size(got), size(want))
   w = want(k)
   if (w == 'nan') w = ''
   if (trim(got(k)) /= trim(w)) then
      write (*, '(a, i0, 4a)') '  mismatch ', k, ': ', trim(got(k)), ' vs ', trim(w)
      same = .false.
   end if
end do
end function same
function ref_lines(name) result(lines)
character(len=*), intent(in) :: name
character(len=128), allocatable :: lines(:)
integer :: iu, n, k
open (newunit=iu, file='data/'//name//'_str.txt', status='old', action='read')
read (iu, *) n
allocate (lines(n))
do k = 1, n
   read (iu, '(a)') lines(k)
end do
close (iu)
end function ref_lines
end program test_prior_tools
