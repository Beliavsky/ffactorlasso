! Fortran translation of factorlasso by Artur Sepp, MIT License.
! priors/_risk.py, priors/_inference.py and priors/_expert_map.py:
!   two-factor minimax radius and limit risk of a penalised prior, the Gaussian dominance
!   information of a two-factor design under a known covariance;
!   the prior HAC geometry (unvalidated WLS geometry), its Gaussian and AR(1) critical values;
!   the rule-based map from asset names (and asset classes) to the expert factors of the prior
!   ('Equity', 'Rates' + 'Equity' for listed real estate and convertibles, 'Rates' + 'Inflation',
!   'Credit IG', 'Credit HY', 'Credit EM', 'Rates', 'Gold', 'Oil'), with reviewed overrides and an
!   audit of the rule behind every selection.
! The name rules are regular expressions on normalised names (lowercase alphanumeric tokens joined by
! single spaces); a word-bounded pattern is matched as a token phrase.
module fl_prior_tools
use fl_kinds, only: dp, pi, nan, is_finite, fl_error, fl_warn
use fl_linalg, only: cholesky_factor, svd_jacobi
use fl_inference, only: linear_hac_geometry_t, compute_wls_hac_geometry, gaussian_critical_value, ar1_interval_t, &
   compute_ar1_interval
implicit none
private
public :: two_factor_minimax_radius, two_factor_limit_risk, dominance_info_t, gaussian_dominance_information, risk_rate, &
   compute_prior_hac_geometry, gaussian_prior_critical_value, compute_ar1_prior_interval, expert_resolution_t, &
   map_expert_factor_priors, normalise_name, expert_selection_indices

type :: dominance_info_t
   real(dp) :: information(2, 2) = 0.0_dp, sole_variance = 0.0_dp, coupling = 0.0_dp, secondary_variance = 0.0_dp
end type dominance_info_t

type :: expert_resolution_t
   ! ExpertPriorResolution: up to two selected factors per ticker ('' = none) and the audit columns
   ! selection (factors joined by ' + '), source and rule
   character(len=32), allocatable :: first(:), second(:)
   character(len=80), allocatable :: selection(:)
   character(len=16), allocatable :: source(:)
   character(len=40), allocatable :: rule(:)
end type expert_resolution_t

character(len=*), parameter :: MSCI_MARKERS(7) = [character(len=24) :: ' net total return ', ' net return ', &
   ' gross total return ', ' 100 hedged to ', ' hedged to ', ' net ', ' index']

contains

! ======================================================================== risk

real(dp) function nonneg(value, name)
real(dp), intent(in) :: value
character(len=*), intent(in) :: name
if (.not. is_finite(value) .or. value < 0.0_dp) call fl_error(name//' must be a finite nonnegative scalar')
nonneg = value
end function nonneg

real(dp) function two_factor_minimax_radius(secondary_bound, bias_bound, penalty) result(r)
! two_factor_minimax_radius: the largest prior radius keeping the penalised estimator's limit risk
! below the unpenalised one, zero when the penalty is no larger than twice the secondary bound
real(dp), intent(in) :: secondary_bound, bias_bound, penalty
real(dp) :: d, tau, lam, scale, numerator
d = nonneg(secondary_bound, 'secondary_bound')
tau = nonneg(bias_bound, 'bias_bound')
lam = nonneg(penalty, 'penalty')
scale = max(d, tau, lam)
r = 0.0_dp
if (scale == 0.0_dp) return
d = d/scale
tau = tau/scale
lam = lam/scale
numerator = (lam - 2.0_dp*d)*tau - lam*(lam - d)
if (lam == 0.0_dp .or. d >= lam/2.0_dp .or. numerator <= 0.0_dp) return
r = scale*numerator/(4.0_dp*tau + 2.0_dp*d - lam)
end function two_factor_minimax_radius

real(dp) function two_factor_limit_risk(radius, secondary_bound, bias_bound, penalty, score_variance, cross_moment) result(risk)
! two_factor_limit_risk: the worst limit risk over the bias interval endpoints (and the penalty
! when inside) and the secondary loading 0 or its bound
real(dp), intent(in) :: radius, secondary_bound, bias_bound, penalty
real(dp), intent(in), optional :: score_variance, cross_moment
real(dp) :: r, d, tau, lam, var, cm, left, right, a, eta, value, cands(3)
integer :: nc, i, k
r = nonneg(radius, 'radius')
d = nonneg(secondary_bound, 'secondary_bound')
tau = nonneg(bias_bound, 'bias_bound')
lam = nonneg(penalty, 'penalty')
var = 1.0_dp; if (present(score_variance)) var = nonneg(score_variance, 'score_variance')
cm = 0.0_dp; if (present(cross_moment)) cm = cross_moment
if (var == 0.0_dp) call fl_error('score_variance must be positive')
if (.not. is_finite(cm) .or. abs(cm) > sqrt(var/(2.0_dp*pi))) call fl_error('cross_moment violates the Gaussian covariance bound')
left = d + r - tau
right = d + r + tau
cands(1:2) = [left, right]
nc = 2
if (left <= lam .and. lam <= right) then
   nc = 3
   cands(3) = lam
end if
risk = -huge(1.0_dp)
do i = 1, nc
   a = cands(i)
   do k = 1, 2
      eta = merge(0.0_dp, d, k == 1)
      value = var + (eta - a)**2 + eta**2
      if (a > lam) value = value + lam*(lam - a) - 2.0_dp*cm*(a - lam)
      risk = max(risk, value)
   end do
end do
end function two_factor_limit_risk

function gaussian_dominance_information(factors, covariance) result(g)
! gaussian_dominance_information: the GLS information of the two factor coefficients after the
! intercept, the variance of the first coefficient alone, the coupling and the secondary variance
real(dp), intent(in) :: factors(:, :), covariance(:, :)
type(dominance_info_t) :: g
real(dp), allocatable :: l(:, :), one(:), wh(:, :), resid(:, :), u(:, :), s(:), v(:, :), contrast(:)
real(dp) :: scales(2)
logical :: ok
integer :: t, i
t = size(factors, 1)
if (size(factors, 2) /= 2 .or. t < 3 .or. any(.not. is_finite(factors))) &
   call fl_error('factors must be a finite T by 2 matrix with T >= 3')
if (any(shape(covariance) /= [t, t]) .or. any(.not. is_finite(covariance))) call fl_error('covariance must be a finite T by T matrix')
allocate (l(t, t))
call cholesky_factor(0.5_dp*(covariance + transpose(covariance)), l, ok)
if (.not. ok) call fl_error('covariance must be positive definite')
one = forward(l, [(1.0_dp, i=1, t)])
allocate (wh(t, 2))
wh(:, 1) = forward(l, factors(:, 1))
wh(:, 2) = forward(l, factors(:, 2))
resid = wh - spread(one, 2, 2)*spread(matmul(one, wh), 1, t)/dot_product(one, one)
scales = sqrt(sum(resid**2, dim=1))
if (any(scales == 0.0_dp)) call fl_error('intercept and both factor coefficients must be identifiable')
allocate (u(t, 2), s(2), v(2, 2))
call svd_jacobi(resid/spread(scales, 1, t), u, s, v)
if (minval(s) <= maxval(s)*t*epsilon(1.0_dp)) call fl_error('intercept and both factor coefficients must be identifiable')
g%information = matmul(transpose(resid), resid)
g%coupling = g%information(1, 2)/g%information(1, 1)
contrast = resid(:, 2) - g%coupling*resid(:, 1)
g%sole_variance = 1.0_dp/g%information(1, 1)
g%secondary_variance = 1.0_dp/dot_product(contrast, contrast)
contains
   function forward(lo, b) result(x)
   real(dp), intent(in) :: lo(:, :), b(:)
   real(dp) :: x(size(b))
   integer :: k
   do k = 1, size(b)
      x(k) = (b(k) - sum(lo(k, 1:k - 1)*x(1:k - 1)))/lo(k, k)
   end do
   end function forward
end function gaussian_dominance_information

real(dp) function risk_rate(g, secondary_bound)
type(dominance_info_t), intent(in) :: g
real(dp), intent(in) :: secondary_bound
real(dp) :: d
d = nonneg(secondary_bound, 'secondary_bound')
risk_rate = g%sole_variance + (1.0_dp + g%coupling**2)*min(d**2, g%secondary_variance)
end function risk_rate

! ======================================================================== prior inference

function compute_prior_hac_geometry(design, weights, hac_lags, coefficient) result(g)
! compute_prior_hac_geometry: the WLS HAC geometry of one coefficient (default the second column,
! Python's index 1) without the geometry validation
real(dp), intent(in) :: design(:, :)
real(dp), intent(in), optional :: weights(:)
integer, intent(in), optional :: hac_lags, coefficient
type(linear_hac_geometry_t) :: g
integer :: c
c = 2; if (present(coefficient)) c = coefficient
g = compute_wls_hac_geometry(design, weights, hac_lags, coefficient=c, validate=.false.)
end function compute_prior_hac_geometry

real(dp) function gaussian_prior_critical_value(g, covariance_shape, alpha) result(c)
type(linear_hac_geometry_t), intent(in) :: g
real(dp), intent(in) :: covariance_shape(:, :)
real(dp), intent(in), optional :: alpha
c = gaussian_critical_value(g, covariance_shape, alpha, validate=.false.)
end function gaussian_prior_critical_value

function compute_ar1_prior_interval(g, responses, phi_max, cells, alpha, adaptive, delta) result(r)
type(linear_hac_geometry_t), intent(in) :: g
real(dp), intent(in) :: responses(:, :)
real(dp), intent(in), optional :: phi_max, alpha, delta
integer, intent(in), optional :: cells
logical, intent(in), optional :: adaptive
type(ar1_interval_t) :: r
r = compute_ar1_interval(g, responses, phi_max, cells, alpha, adaptive, delta, validate=.false.)
end function compute_ar1_prior_interval

! ======================================================================== expert map

function normalise_name(value) result(name)
! _normalise_name: lowercase, every run of characters other than a-z0-9 a single space, trimmed
character(len=*), intent(in) :: value
character(len=:), allocatable :: name
character(len=len(value)) :: buf
character :: ch
integer :: i, n
logical :: gap
n = 0
gap = .false.
do i = 1, len_trim(value)
   ch = value(i:i)
   if (ch >= 'A' .and. ch <= 'Z') ch = achar(iachar(ch) + 32)
   if ((ch >= 'a' .and. ch <= 'z') .or. (ch >= '0' .and. ch <= '9')) then
      if (gap .and. n > 0) then
         n = n + 1
         buf(n:n) = ' '
      end if
      n = n + 1
      buf(n:n) = ch
      gap = .false.
   else
      gap = .true.
   end if
end do
name = buf(1:n)
end function normalise_name

function normalise_ticker(value) result(t)
! _normalise_ticker: upper case, whitespace runs collapsed
character(len=*), intent(in) :: value
character(len=:), allocatable :: t
character(len=len(value)) :: buf
character :: ch
integer :: i, n
logical :: gap
n = 0
gap = .false.
do i = 1, len_trim(value)
   ch = value(i:i)
   if (ch >= 'a' .and. ch <= 'z') ch = achar(iachar(ch) - 32)
   if (ch == ' ' .or. ch == achar(9)) then
      gap = .true.
   else
      if (gap .and. n > 0) then
         n = n + 1
         buf(n:n) = ' '
      end if
      n = n + 1
      buf(n:n) = ch
      gap = .false.
   end if
end do
t = buf(1:n)
end function normalise_ticker

logical function has(name, phrases)
! \b(?:phrase|...)\b on a normalised name: any phrase occurring as whole tokens
character(len=*), intent(in) :: name, phrases(:)
integer :: k
has = .false.
do k = 1, size(phrases)
   if (index(' '//name//' ', ' '//trim(phrases(k))//' ') > 0) then
      has = .true.
      return
   end if
end do
end function has

logical function starts_with(name, prefix)
character(len=*), intent(in) :: name, prefix
starts_with = .false.
if (len(name) >= len(prefix)) starts_with = name(1:len(prefix)) == prefix
end function starts_with

logical function non_equity(name)
! _NON_EQUITY_NAME
character(len=*), intent(in) :: name
non_equity = has(name, [character(len=16) :: 'bond', 'bonds', 'debt', 'credit', 'fixed income', 'treasury', 'cash', &
   'commodity', 'commodities', 'hedge fund'])
end function non_equity

logical function broad_equity(name)
! _BROAD_EQUITY_NAME.fullmatch: optional 'eq ', a broad market, then any of the allowed suffixes
character(len=*), intent(in) :: name
character(len=*), parameter :: bases(14) = [character(len=16) :: 'acwi', 'us', 'uk', 'europe', 'eu', 'japan', 'swiss', &
   'ac asia', 'asia', 'em', 'world', 'north america', 'global equity', '']
character(len=:), allocatable :: rest
integer :: k
rest = name
if (starts_with(rest, 'eq ')) then
   broad_equity = match_base(rest(4:)) .or. match_base(rest)
else
   broad_equity = match_base(rest)
end if
contains
   logical function match_base(s)
   character(len=*), intent(in) :: s
   match_base = .false.
   do k = 1, 13
      if (starts_with(s, trim(bases(k)))) then
         if (suffixes(s(len_trim(bases(k)) + 1:))) then
            match_base = .true.
            return
         end if
      end if
   end do
   end function match_base
end function broad_equity

recursive logical function suffixes(s) result(ok)
! (?: chf| xuk| xswiss| sli| msci| xjp| xasia| ex japan| ex asia| dm| hedged)*$
character(len=*), intent(in) :: s
character(len=*), parameter :: suf(11) = [character(len=12) :: ' chf', ' xuk', ' xswiss', ' sli', ' msci', ' xjp', &
   ' xasia', ' ex japan', ' ex asia', ' dm', ' hedged']
integer :: k, n
ok = len(s) == 0
if (ok) return
do k = 1, size(suf)
   n = len_trim(suf(k))
   if (len(s) >= n) then
      if (s(1:n) == suf(k)(1:n)) then
         if (suffixes(s(n + 1:))) then
            ok = .true.
            return
         end if
      end if
   end if
end do
end function suffixes

logical function broad_msci(market)
character(len=*), intent(in) :: market
character(len=48), parameter :: markets(40) = [character(len=48) :: 'acwi', 'ac world', 'world', 'usa', 'us', 'uk', &
   'europe', 'emu', 'japan', 'switzerland', 'canada', 'france', 'germany', 'netherlands', 'italy', 'spain', 'norway', &
   'australia', 'hong kong', 'singapore free', 'china', 'brazil', 'saudi arabia', 'emerging', 'em asia', 'em ex asia', &
   'emerging markets', 'emerging latin america', 'emerging markets india', 'emerging markets korea', &
   'emerging markets taiwan', 'emerging markets mexico', 'emerging markets south africa', 'emerging markets poland', &
   'emerging markets europe middle east africa', 'europe ex uk ex switzerland', 'europe ex switzerland ex uk', &
   'ac asia pacific ex japan', 'pacific ex japan', '']
integer :: k
broad_msci = .false.
do k = 1, 39
   if (market == trim(markets(k))) broad_msci = .true.
end do
end function broad_msci

logical function equity_index_name(name)
! _is_equity_index_name
character(len=*), intent(in) :: name
character(len=:), allocatable :: desc
integer :: k, p
if (broad_equity(name)) then
   equity_index_name = .true.
   return
end if
if (non_equity(name)) then
   equity_index_name = .false.
   return
end if
if (starts_with(name, 'msci ')) then
   desc = name(6:)
   do k = 1, size(MSCI_MARKERS)
      p = index(desc, trim_marker(k))
      if (p > 0) then
         equity_index_name = broad_msci(desc(1:p - 1))
         return
      end if
   end do
end if
equity_index_name = has(name, [character(len=56) :: 'united kingdom large mid cap net return index', &
   'united kingdom large and mid cap net return index']) .or. name == 'sli swiss leader perform'
end function equity_index_name

function trim_marker(k) result(m)
! the marker with its significant leading / trailing spaces
integer, intent(in) :: k
character(len=:), allocatable :: m
select case (k)
case (1)
   m = ' net total return '
case (2)
   m = ' net return '
case (3)
   m = ' gross total return '
case (4)
   m = ' 100 hedged to '
case (5)
   m = ' hedged to '
case (6)
   m = ' net '
case default
   m = ' index'
end select
end function trim_marker

logical function listed_real_estate(name)
! _is_listed_real_estate_name
character(len=*), intent(in) :: name
integer :: k
listed_real_estate = .false.
if (non_equity(name) .or. has(name, [character(len=8) :: 'private', 'mortgage'])) return
if (has(name, [character(len=16) :: 'listed reit', 'listed reits', 'equity reit', 'equity reits'])) then
   listed_real_estate = .true.
   return
end if
do k = 1, size(MSCI_MARKERS)
   if (starts_with(name, 'msci world real estate'//trim_marker(k))) listed_real_estate = .true.
end do
end function listed_real_estate

subroutine commodity_selection(name, f1, rule)
character(len=*), intent(in) :: name
character(len=*), intent(out) :: f1, rule
logical :: gold, oil
f1 = ''
if (has(name, [character(len=12) :: 'mining', 'miner', 'miners', 'producer', 'producers', 'equity', 'gas', 'silver', &
   'agriculture', 'metals'])) then
   rule = 'unsupported_or_mixed_commodity'
   return
end if
gold = has(name, [character(len=4) :: 'gold'])
oil = has(name, [character(len=4) :: 'oil'])
if (gold .and. oil) then
   rule = 'mixed_factor_name'
else if (gold) then
   f1 = 'Gold'
   rule = 'dedicated_commodity'
else if (oil) then
   f1 = 'Oil'
   rule = 'dedicated_commodity'
else
   rule = 'no_rule'
end if
end subroutine commodity_selection

subroutine selection_from_name(name, f1, f2, rule)
! _selection_from_name: bond / hybrid names to their rate and credit factors
character(len=*), intent(in) :: name
character(len=*), intent(out) :: f1, f2, rule
logical :: il, hy, em, explicit_ig, descriptive_ig, government, municipal, securitized, coco, convertible, preferred, &
   floating, ig
integer :: nm
character(len=32) :: m1, m2, mrule
f1 = ''
f2 = ''
il = has(name, [character(len=16) :: 'il bond', 'il bonds', 'inflation linked', 'inflation note', 'inflation notes', 'tips'])
hy = has(name, [character(len=12) :: 'hy', 'high yield'])
em = has(name, [character(len=20) :: 'em', 'emerging market', 'emerging markets', 'embi', 'cembi'])
explicit_ig = has(name, [character(len=20) :: 'ig', 'investment grade'])
descriptive_ig = has(name, [character(len=20) :: 'corporate', 'corporates', 'global aggregate', 'global agg', 'aaa bbb'])
government = has(name, [character(len=12) :: 'treasury', 'treasuries', 'government', 'govt', 'sovereign'])
municipal = has(name, [character(len=16) :: 'municipal bond', 'municipal bonds', 'muni bond', 'muni bonds'])
securitized = has(name, [character(len=20) :: 'securitised bond', 'securitised bonds', 'securitized bond', &
   'securitized bonds'])
coco = has(name, [character(len=24) :: 'coco', 'cocos', 'contingent convertible', 'contingent convertibles'])
convertible = has(name, [character(len=12) :: 'convertible', 'convertibles']) .and. .not. coco
preferred = has(name, [character(len=12) :: 'preferred'])
floating = has(name, [character(len=16) :: 'floating rate', 'floater', 'floaters'])
if (em .and. has(name, [character(len=16) :: 'local currency', 'local rate', 'local rates'])) then
   rule = 'unsupported_em_local_currency'
   return
end if
if ((government .and. has(name, [character(len=12) :: 'corporate', 'corporates'])) .or. &
   ((municipal .or. securitized) .and. (hy .or. em))) then
   rule = 'mixed_factor_name'
   return
end if
ig = explicit_ig .or. (descriptive_ig .and. .not. (il .or. hy .or. em .or. government .or. municipal .or. securitized .or. &
   convertible .or. preferred))
nm = count([il, ig, hy, em])
m1 = ''; m2 = ''; mrule = ''
if (il) then
   m1 = 'Rates'; m2 = 'Inflation'; mrule = 'inflation_linked'
else if (ig) then
   m1 = 'Credit IG'
   mrule = merge('investment_grade           ', 'investment_grade_index_name', explicit_ig)
else if (hy) then
   m1 = 'Credit HY'; mrule = 'high_yield'
else if (em) then
   m1 = 'Credit EM'; mrule = 'em_bonds'
end if
if (nm > 1) then
   rule = 'mixed_factor_name'
   return
end if
if (coco) then
   if (nm == 1) then
      f1 = m1; f2 = m2; rule = mrule
   else
      rule = 'coco_rating_unspecified'
   end if
   return
end if
if (convertible .or. preferred) then
   if (nm > 0 .or. floating .or. has(name, [character(len=10) :: 'arbitrage'])) then
      rule = 'mixed_factor_name'
      return
   end if
   f1 = 'Rates'
   f2 = 'Equity'
   rule = merge('convertible', 'preferred  ', convertible)
   return
end if
if (nm == 1) then
   f1 = m1; f2 = m2; rule = mrule
   return
end if
if (floating) then
   rule = 'floating_rate_quality_unspecified'
   return
end if
if (government .or. municipal .or. securitized) then
   f1 = 'Rates'
   if (government) then
      rule = 'government_rates'
   else if (municipal) then
      rule = 'municipal_rates_proxy'
   else
      rule = 'securitized_rates_proxy'
   end if
   return
end if
rule = 'no_rule'
end subroutine selection_from_name

function map_expert_factor_priors(tickers, names, factor_names, asset_class, override_tickers, override_first, &
   override_second) result(r)
! map_expert_factor_priors: the expert factors of each ticker from its name and asset class
! (equities: broad indices -> Equity, listed real estate -> Rates + Equity; bonds / hybrids / no
! class: the bond rules; commodities: Gold or Oil), overrides first; selections of factors absent
! from factor_names are dropped with a warning
character(len=*), intent(in) :: tickers(:), names(:), factor_names(:)
character(len=*), intent(in), optional :: asset_class(:), override_tickers(:), override_first(:), override_second(:)
type(expert_resolution_t) :: r
character(len=32) :: f1, f2
character(len=40) :: rule
character(len=16) :: source
character(len=:), allocatable :: name, category, absent
integer :: n, i, j, k
logical :: overridden
n = size(tickers)
if (size(names) /= n) call fl_error('ticker_to_name must name every ticker')
do i = 1, n
   name = normalise_ticker(tickers(i))
   if (len(name) == 0 .or. name == 'NAN' .or. name == 'NONE') &
      call fl_error('expert-prior tickers must be nonempty and unique after normalisation')
   do j = 1, i - 1
      if (normalise_ticker(tickers(i)) == normalise_ticker(tickers(j))) &
         call fl_error('expert-prior tickers must be nonempty and unique after normalisation')
   end do
end do
if (size(factor_names) == 0) call fl_error('factor names must be nonempty, distinct string labels')
if (present(asset_class)) then
   if (size(asset_class) /= n) call fl_error('asset_class must uniquely cover every requested ticker')
end if
allocate (r%first(n), r%second(n), r%selection(n), r%source(n), r%rule(n))
absent = ''
do i = 1, n
   name = normalise_name(names(i))
   f1 = ''
   f2 = ''
   overridden = .false.
   if (present(override_tickers)) then
      do k = 1, size(override_tickers)
         if (normalise_ticker(override_tickers(k)) == normalise_ticker(tickers(i))) then
            overridden = .true.
            f1 = override_first(k)
            if (present(override_second)) f2 = override_second(k)
            if (len_trim(f1) == 0 .or. f1 == f2) call fl_error('expert-prior selections require distinct factor names')
         end if
      end do
   end if
   if (overridden) then
      source = 'override'
      rule = 'reviewed_override'
   else
      rule = 'no_rule'
      category = ''
      if (present(asset_class)) category = normalise_name(asset_class(i))
      if (category == 'equity' .or. category == 'equities' .or. (len(category) == 0 .and. starts_with(name, 'eq '))) then
         if (equity_index_name(name)) then
            f1 = 'Equity'
            rule = 'broad_equity_name'
         else if (listed_real_estate(name)) then
            f1 = 'Rates'
            f2 = 'Equity'
            rule = 'listed_real_estate'
         end if
      else if (any(category == [character(len=12) :: '', 'bonds', 'bond', 'fixed income', 'hybrid', 'hybrids'])) then
         call selection_from_name(name, f1, f2, rule)
      else if (category == 'commodity' .or. category == 'commodities') then
         call commodity_selection(name, f1, rule)
      end if
      if (len_trim(f1) > 0) then
         source = 'name'
      else if (rule == 'mixed_factor_name') then
         source = 'ambiguous'
      else
         source = 'automatic'
      end if
   end if
   if ((len_trim(f1) > 0 .and. .not. any(factor_names == f1)) .or. (len_trim(f2) > 0 .and. .not. any(factor_names == f2))) &
      then
      absent = absent//' '//trim(tickers(i))
      f1 = ''
      f2 = ''
      source = 'unavailable'
      rule = 'factor_absent_from_model'
   end if
   r%first(i) = f1
   r%second(i) = f2
   if (len_trim(f2) > 0) then
      r%selection(i) = trim(f1)//' + '//trim(f2)
   else
      r%selection(i) = f1
   end if
   r%source(i) = source
   r%rule(i) = rule
end do
if (len(absent) > 0) call fl_warn('expert prior factors absent from this model; retaining automatic selection for'//absent)
end function map_expert_factor_priors

function expert_selection_indices(r, factor_names) result(idx)
! the selections as the (N, 2) factor_for_prior indices of lasso_model_t (0 = none)
type(expert_resolution_t), intent(in) :: r
character(len=*), intent(in) :: factor_names(:)
integer :: idx(size(r%first), 2)
integer :: i
idx = 0
do i = 1, size(r%first)
   if (len_trim(r%first(i)) > 0) idx(i, 1) = findloc(factor_names, r%first(i), dim=1)
   if (len_trim(r%second(i)) > 0) idx(i, 2) = findloc(factor_names, r%second(i), dim=1)
end do
end function expert_selection_indices

end module fl_prior_tools
