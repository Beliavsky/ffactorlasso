! Fortran translation of factorlasso by Artur Sepp, MIT License.
! The scipy functions used by the inference and covariance modules:
!   scipy.stats   norm (cdf / sf / pdf / logpdf / ppf / isf), halfnorm and lognorm (cdf, ppf,
!                 logpdf), chi2 (cdf, ppf), chi (cdf, sf) - from erfc and the regularized
!                 incomplete gamma function
!   scipy.special ndtr, logsumexp, logaddexp
!   scipy.optimize brentq (port of the C routine) and minimize_scalar(method='bounded') (port
!                 of _minimize_scalar_bounded)
!   scipy.integrate quad on finite intervals (adaptive 21-point Gauss-Kronrod) and the Fourier
!                 integrals of quad(weight='sin'/'cos') on [0, inf) (integration cycle by cycle
!                 with Wynn's epsilon acceleration, the method of QUADPACK's QAWF)
!   numpy.polynomial.legendre.leggauss
module fl_special
use fl_kinds, only: dp, pi, nan, pos_inf, neg_inf, is_nan, is_finite, fl_error
implicit none
private
public :: scalar_fn, norm_cdf, norm_sf, norm_pdf, norm_logpdf, norm_ppf, norm_isf, ndtr, halfnorm_cdf, &
   halfnorm_ppf, halfnorm_logpdf, lognorm_cdf, lognorm_ppf, lognorm_logpdf, gammainc_p, gammainc_q, &
   chi2_cdf, chi2_ppf, chi_cdf, chi_sf, logsumexp, logaddexp, brentq, minimize_scalar_bounded, quad, &
   quad_fourier, quad_halfline, leggauss, betainc, beta_ppf

abstract interface
   real(dp) function scalar_fn(x)
      import :: dp
      real(dp), intent(in) :: x
   end function scalar_fn
end interface

real(dp), parameter :: SQRT2 = 1.4142135623730950488_dp

contains

! ======================================================================== distributions

pure elemental real(dp) function norm_cdf(x)
real(dp), intent(in) :: x
norm_cdf = 0.5_dp*erfc(-x/SQRT2)
end function norm_cdf

pure elemental real(dp) function ndtr(x)
real(dp), intent(in) :: x
ndtr = 0.5_dp*erfc(-x/SQRT2)
end function ndtr

pure elemental real(dp) function norm_sf(x)
real(dp), intent(in) :: x
norm_sf = 0.5_dp*erfc(x/SQRT2)
end function norm_sf

pure elemental real(dp) function norm_pdf(x)
real(dp), intent(in) :: x
norm_pdf = exp(-0.5_dp*x*x)/sqrt(2.0_dp*pi)
end function norm_pdf

pure elemental real(dp) function norm_logpdf(x)
real(dp), intent(in) :: x
norm_logpdf = -0.5_dp*x*x - 0.5_dp*log(2.0_dp*pi)
end function norm_logpdf

pure elemental real(dp) function norm_ppf(p) result(q)
! inverse normal cdf: Acklam's rational approximation refined by one Halley step against the lower
! tail (double precision); NaN outside [0, 1], -inf / +inf at 0 / 1
real(dp), intent(in) :: p
real(dp) :: lp, t, r, e, u
logical :: upper
if (is_nan(p) .or. p < 0.0_dp .or. p > 1.0_dp) then
   q = nan()
   return
end if
if (p == 0.0_dp) then
   q = neg_inf()
   return
end if
if (p == 1.0_dp) then
   q = pos_inf()
   return
end if
upper = p > 0.5_dp
lp = merge(1.0_dp - p, p, upper)
if (lp < 0.02425_dp) then
   t = sqrt(-2.0_dp*log(lp))
   q = (((((-7.784894002430293e-03_dp*t - 3.223964580411365e-01_dp)*t - 2.400758277161838_dp)*t &
      - 2.549732539343734_dp)*t + 4.374664141464968_dp)*t + 2.938163982698783_dp) &
      /((((7.784695709041462e-03_dp*t + 3.224671290700398e-01_dp)*t + 2.445134137142996_dp)*t &
      + 3.754408661907416_dp)*t + 1.0_dp)
else
   t = lp - 0.5_dp
   r = t*t
   q = (((((-3.969683028665376e+01_dp*r + 2.209460984245205e+02_dp)*r - 2.759285104469687e+02_dp)*r &
      + 1.383577518672690e+02_dp)*r - 3.066479806614716e+01_dp)*r + 2.506628277459239_dp)*t &
      /(((((-5.447609879822406e+01_dp*r + 1.615858368580409e+02_dp)*r - 1.556989798598866e+02_dp)*r &
      + 6.680131188771972e+01_dp)*r - 1.328068155288572e+01_dp)*r + 1.0_dp)
end if
e = 0.5_dp*erfc(-q/SQRT2) - lp
u = e*sqrt(2.0_dp*pi)*exp(0.5_dp*q*q)
q = q - u/(1.0_dp + 0.5_dp*q*u)
if (upper) q = -q
end function norm_ppf

pure elemental real(dp) function norm_isf(p)
real(dp), intent(in) :: p
norm_isf = -norm_ppf(p)
end function norm_isf

pure elemental real(dp) function halfnorm_cdf(x, scale)
real(dp), intent(in) :: x, scale
if (x <= 0.0_dp) then
   halfnorm_cdf = 0.0_dp
else
   halfnorm_cdf = erf(x/scale/SQRT2)
end if
end function halfnorm_cdf

pure elemental real(dp) function halfnorm_ppf(p, scale)
real(dp), intent(in) :: p, scale
halfnorm_ppf = scale*norm_ppf((1.0_dp + p)/2.0_dp)
end function halfnorm_ppf

pure elemental real(dp) function halfnorm_logpdf(x, scale)
real(dp), intent(in) :: x, scale
if (x < 0.0_dp) then
   halfnorm_logpdf = neg_inf()
else
   halfnorm_logpdf = 0.5_dp*log(2.0_dp/pi) - 0.5_dp*(x/scale)**2 - log(scale)
end if
end function halfnorm_logpdf

pure elemental real(dp) function lognorm_cdf(x, s, scale)
real(dp), intent(in) :: x, s, scale
if (x <= 0.0_dp) then
   lognorm_cdf = 0.0_dp
else
   lognorm_cdf = norm_cdf(log(x/scale)/s)
end if
end function lognorm_cdf

pure elemental real(dp) function lognorm_ppf(p, s, scale)
real(dp), intent(in) :: p, s, scale
lognorm_ppf = scale*exp(s*norm_ppf(p))
end function lognorm_ppf

pure elemental real(dp) function lognorm_logpdf(x, s, scale)
real(dp), intent(in) :: x, s, scale
real(dp) :: z
if (x <= 0.0_dp) then
   lognorm_logpdf = neg_inf()
else
   z = log(x/scale)/s
   lognorm_logpdf = -0.5_dp*z*z - log(s*x*sqrt(2.0_dp*pi))
end if
end function lognorm_logpdf

pure real(dp) function gammainc_p(a, x) result(p)
! regularized lower incomplete gamma P(a, x): series for x < a + 1, else 1 - continued fraction
real(dp), intent(in) :: a, x
if (x <= 0.0_dp) then
   p = 0.0_dp
else if (x < a + 1.0_dp) then
   p = gser(a, x)
else
   p = 1.0_dp - gcf(a, x)
end if
end function gammainc_p

pure real(dp) function gammainc_q(a, x) result(q)
! regularized upper incomplete gamma Q(a, x) = 1 - P(a, x)
real(dp), intent(in) :: a, x
if (x <= 0.0_dp) then
   q = 1.0_dp
else if (x < a + 1.0_dp) then
   q = 1.0_dp - gser(a, x)
else
   q = gcf(a, x)
end if
end function gammainc_q

pure real(dp) function gser(a, x)
real(dp), intent(in) :: a, x
real(dp) :: ap, del, s
integer :: n
ap = a
del = 1.0_dp/a
s = del
do n = 1, 10000
   ap = ap + 1.0_dp
   del = del*x/ap
   s = s + del
   if (abs(del) < abs(s)*1.0e-17_dp) exit
end do
gser = s*exp(-x + a*log(x) - log_gamma(a))
end function gser

pure real(dp) function gcf(a, x)
! Lentz's continued fraction for Q(a, x)
real(dp), intent(in) :: a, x
real(dp) :: b, c, d, h, an, del
real(dp), parameter :: fpmin = tiny(1.0_dp)/epsilon(1.0_dp)
integer :: i
b = x + 1.0_dp - a
c = 1.0_dp/fpmin
d = 1.0_dp/b
h = d
do i = 1, 10000
   an = -i*(i - a)
   b = b + 2.0_dp
   d = an*d + b
   if (abs(d) < fpmin) d = fpmin
   c = b + an/c
   if (abs(c) < fpmin) c = fpmin
   d = 1.0_dp/d
   del = d*c
   h = h*del
   if (abs(del - 1.0_dp) < 1.0e-17_dp) exit
end do
gcf = exp(-x + a*log(x) - log_gamma(a))*h
end function gcf

pure real(dp) function chi2_cdf(x, df)
real(dp), intent(in) :: x, df
chi2_cdf = gammainc_p(0.5_dp*df, 0.5_dp*x)
end function chi2_cdf

real(dp) function chi2_ppf(p, df) result(x)
! chi-square quantile: bisection bracket then Newton-safeguarded refinement of P(df/2, x/2) = p
real(dp), intent(in) :: p, df
real(dp) :: lo, hi, f, dens, xn
integer :: it
if (p <= 0.0_dp) then
   x = 0.0_dp
   return
end if
if (p >= 1.0_dp) then
   x = pos_inf()
   return
end if
lo = 0.0_dp
hi = max(1.0_dp, df)
do while (chi2_cdf(hi, df) < p)
   hi = 2.0_dp*hi
end do
x = 0.5_dp*(lo + hi)
do it = 1, 300
   f = chi2_cdf(x, df) - p
   if (f > 0.0_dp) then
      hi = x
   else
      lo = x
   end if
   dens = exp((0.5_dp*df - 1.0_dp)*log(x) - 0.5_dp*x - 0.5_dp*df*log(2.0_dp) - log_gamma(0.5_dp*df))
   xn = x - f/dens
   if (.not. (xn > lo .and. xn < hi) .or. .not. is_finite(xn)) xn = 0.5_dp*(lo + hi)
   if (abs(xn - x) <= 4.0_dp*epsilon(1.0_dp)*max(abs(x), 1.0e-300_dp)) then
      x = xn
      exit
   end if
   x = xn
end do
end function chi2_ppf

pure real(dp) function chi_cdf(x, df)
real(dp), intent(in) :: x, df
if (x <= 0.0_dp) then
   chi_cdf = 0.0_dp
else
   chi_cdf = gammainc_p(0.5_dp*df, 0.5_dp*x*x)
end if
end function chi_cdf

pure real(dp) function chi_sf(x, df)
real(dp), intent(in) :: x, df
if (x <= 0.0_dp) then
   chi_sf = 1.0_dp
else
   chi_sf = gammainc_q(0.5_dp*df, 0.5_dp*x*x)
end if
end function chi_sf

pure real(dp) function logsumexp(v) result(s)
real(dp), intent(in) :: v(:)
real(dp) :: m
m = maxval(v)
if (.not. is_finite(m)) then
   s = m
   return
end if
s = m + log(sum(exp(v - m)))
end function logsumexp

pure elemental real(dp) function logaddexp(a, b)
real(dp), intent(in) :: a, b
real(dp) :: m
m = max(a, b)
if (.not. is_finite(m)) then
   logaddexp = m
else
   logaddexp = m + log(exp(a - m) + exp(b - m))
end if
end function logaddexp

pure real(dp) function betacf(a, b, x)
! continued fraction of the incomplete beta function (modified Lentz)
real(dp), intent(in) :: a, b, x
real(dp), parameter :: fpmin = tiny(1.0_dp)/epsilon(1.0_dp)
real(dp) :: c, d, h, aa, del, qab, qap, qam
integer :: m, m2
qab = a + b
qap = a + 1.0_dp
qam = a - 1.0_dp
c = 1.0_dp
d = 1.0_dp - qab*x/qap
if (abs(d) < fpmin) d = fpmin
d = 1.0_dp/d
h = d
do m = 1, 10000
   m2 = 2*m
   aa = m*(b - m)*x/((qam + m2)*(a + m2))
   d = 1.0_dp + aa*d
   if (abs(d) < fpmin) d = fpmin
   c = 1.0_dp + aa/c
   if (abs(c) < fpmin) c = fpmin
   d = 1.0_dp/d
   h = h*d*c
   aa = -(a + m)*(qab + m)*x/((a + m2)*(qap + m2))
   d = 1.0_dp + aa*d
   if (abs(d) < fpmin) d = fpmin
   c = 1.0_dp + aa/c
   if (abs(c) < fpmin) c = fpmin
   d = 1.0_dp/d
   del = d*c
   h = h*del
   if (abs(del - 1.0_dp) < 1.0e-16_dp) exit
end do
betacf = h
end function betacf

pure real(dp) function betainc(a, b, x) result(ib)
! regularized incomplete beta function I_x(a, b) (scipy.special.betainc, the beta cdf)
real(dp), intent(in) :: a, b, x
real(dp) :: bt
if (x <= 0.0_dp) then
   ib = 0.0_dp
   return
end if
if (x >= 1.0_dp) then
   ib = 1.0_dp
   return
end if
bt = exp(log_gamma(a + b) - log_gamma(a) - log_gamma(b) + a*log(x) + b*log(1.0_dp - x))
if (x < (a + 1.0_dp)/(a + b + 2.0_dp)) then
   ib = bt*betacf(a, b, x)/a
else
   ib = 1.0_dp - bt*betacf(b, a, 1.0_dp - x)/b
end if
end function betainc

pure real(dp) function beta_ppf(p, a, b) result(x)
! scipy.stats.beta.ppf: the quantile of Beta(a, b) by bisection on the regularized incomplete beta
real(dp), intent(in) :: p, a, b
real(dp) :: lo, hi
integer :: it
if (p <= 0.0_dp) then
   x = 0.0_dp
   return
end if
if (p >= 1.0_dp) then
   x = 1.0_dp
   return
end if
lo = 0.0_dp
hi = 1.0_dp
do it = 1, 200
   x = 0.5_dp*(lo + hi)
   if (betainc(a, b, x) < p) then
      lo = x
   else
      hi = x
   end if
   if (hi - lo <= 4.0_dp*epsilon(1.0_dp)*max(x, tiny(1.0_dp))) exit
end do
x = 0.5_dp*(lo + hi)
end function beta_ppf

! ======================================================================== root finding and minimisation

real(dp) function brentq(f, xa, xb, xtol, rtol, maxiter) result(xroot)
! scipy.optimize.brentq (the C routine brentq.c); defaults xtol 2e-12, rtol 4 eps, maxiter 100
procedure(scalar_fn) :: f
real(dp), intent(in) :: xa, xb
real(dp), intent(in), optional :: xtol, rtol
integer, intent(in), optional :: maxiter
real(dp) :: xpre, xcur, xblk, fpre, fcur, fblk, spre, scur, sbis, delta, stry, dpre, dblk, xt, rt
integer :: i, mi
xt = 2.0e-12_dp; if (present(xtol)) xt = xtol
rt = 4.0_dp*epsilon(1.0_dp); if (present(rtol)) rt = rtol
mi = 100; if (present(maxiter)) mi = maxiter
xpre = xa
xcur = xb
fpre = f(xpre)
fcur = f(xcur)
xblk = 0.0_dp; fblk = 0.0_dp; spre = 0.0_dp; scur = 0.0_dp
if (fpre*fcur > 0.0_dp) call fl_error('brentq: f(a) and f(b) must have different signs')
if (fpre == 0.0_dp) then
   xroot = xpre
   return
end if
if (fcur == 0.0_dp) then
   xroot = xcur
   return
end if
do i = 1, mi
   if (fpre /= 0.0_dp .and. fcur /= 0.0_dp .and. (sign(1.0_dp, fpre) /= sign(1.0_dp, fcur))) then
      xblk = xpre; fblk = fpre
      spre = xcur - xpre; scur = spre
   end if
   if (abs(fblk) < abs(fcur)) then
      xpre = xcur; xcur = xblk; xblk = xpre
      fpre = fcur; fcur = fblk; fblk = fpre
   end if
   delta = 0.5_dp*(xt + rt*abs(xcur))
   sbis = 0.5_dp*(xblk - xcur)
   if (fcur == 0.0_dp .or. abs(sbis) < delta) then
      xroot = xcur
      return
   end if
   if (abs(spre) > delta .and. abs(fcur) < abs(fpre)) then
      if (xpre == xblk) then
         stry = -fcur*(xcur - xpre)/(fcur - fpre)
      else
         dpre = (fpre - fcur)/(xpre - xcur)
         dblk = (fblk - fcur)/(xblk - xcur)
         stry = -fcur*(fblk*dblk - fpre*dpre)/(dblk*dpre*(fblk - fpre))
      end if
      if (2.0_dp*abs(stry) < min(abs(spre), 3.0_dp*abs(sbis) - delta)) then
         spre = scur; scur = stry
      else
         spre = sbis; scur = sbis
      end if
   else
      spre = sbis; scur = sbis
   end if
   xpre = xcur; fpre = fcur
   if (abs(scur) > delta) then
      xcur = xcur + scur
   else
      xcur = xcur + sign(delta, sbis)
   end if
   fcur = f(xcur)
end do
xroot = xcur
end function brentq

subroutine minimize_scalar_bounded(f, x1, x2, xmin, fmin, success, xatol, maxiter)
! scipy.optimize.minimize_scalar(method='bounded'): Brent's golden-section / parabolic search on
! [x1, x2] (port of _minimize_scalar_bounded; defaults xatol 1e-5, maxiter 500)
procedure(scalar_fn) :: f
real(dp), intent(in) :: x1, x2
real(dp), intent(out) :: xmin, fmin
logical, intent(out) :: success
real(dp), intent(in), optional :: xatol
integer, intent(in), optional :: maxiter
real(dp) :: xa, sqrt_eps, golden_mean, a, b, fulc, nfc, xf, rat, e, x, fx, fu, ffulc, fnfc, xm, tol1, &
   tol2, r, q, p, si
integer :: mf, num, flag
logical :: golden
xa = 1.0e-5_dp; if (present(xatol)) xa = xatol
mf = 500; if (present(maxiter)) mf = maxiter
if (.not. (is_finite(x1) .and. is_finite(x2))) call fl_error('Optimization bounds must be finite scalars.')
if (x1 > x2) call fl_error('The lower bound exceeds the upper bound.')
flag = 0
sqrt_eps = sqrt(2.2e-16_dp)
golden_mean = 0.5_dp*(3.0_dp - sqrt(5.0_dp))
a = x1
b = x2
fulc = a + golden_mean*(b - a)
nfc = fulc
xf = fulc
rat = 0.0_dp
e = 0.0_dp
x = xf
fx = f(x)
num = 1
fu = pos_inf()
ffulc = fx
fnfc = fx
xm = 0.5_dp*(a + b)
tol1 = sqrt_eps*abs(xf) + xa/3.0_dp
tol2 = 2.0_dp*tol1
do while (abs(xf - xm) > (tol2 - 0.5_dp*(b - a)))
   golden = .true.
   if (abs(e) > tol1) then
      golden = .false.
      r = (xf - nfc)*(fx - ffulc)
      q = (xf - fulc)*(fx - fnfc)
      p = (xf - fulc)*q - (xf - nfc)*r
      q = 2.0_dp*(q - r)
      if (q > 0.0_dp) p = -p
      q = abs(q)
      r = e
      e = rat
      if ((abs(p) < abs(0.5_dp*q*r)) .and. (p > q*(a - xf)) .and. (p < q*(b - xf))) then
         rat = (p + 0.0_dp)/q
         x = xf + rat
         if (((x - a) < tol2) .or. ((b - x) < tol2)) then
            si = sgn(xm - xf) + merge(1.0_dp, 0.0_dp, (xm - xf) == 0.0_dp)
            rat = tol1*si
         end if
      else
         golden = .true.
      end if
   end if
   if (golden) then
      if (xf >= xm) then
         e = a - xf
      else
         e = b - xf
      end if
      rat = golden_mean*e
   end if
   si = sgn(rat) + merge(1.0_dp, 0.0_dp, rat == 0.0_dp)
   x = xf + si*max(abs(rat), tol1)
   fu = f(x)
   num = num + 1
   if (fu <= fx) then
      if (x >= xf) then
         a = xf
      else
         b = xf
      end if
      fulc = nfc; ffulc = fnfc
      nfc = xf; fnfc = fx
      xf = x; fx = fu
   else
      if (x < xf) then
         a = x
      else
         b = x
      end if
      if ((fu <= fnfc) .or. (nfc == xf)) then
         fulc = nfc; ffulc = fnfc
         nfc = x; fnfc = fu
      else if ((fu <= ffulc) .or. (fulc == xf) .or. (fulc == nfc)) then
         fulc = x; ffulc = fu
      end if
   end if
   xm = 0.5_dp*(a + b)
   tol1 = sqrt_eps*abs(xf) + xa/3.0_dp
   tol2 = 2.0_dp*tol1
   if (num >= mf) then
      flag = 1
      exit
   end if
end do
if (is_nan(xf) .or. is_nan(fx) .or. is_nan(fu)) flag = 2
xmin = xf
fmin = fx
success = flag == 0
contains
   pure real(dp) function sgn(v)
   real(dp), intent(in) :: v
   if (v > 0.0_dp) then
      sgn = 1.0_dp
   else if (v < 0.0_dp) then
      sgn = -1.0_dp
   else
      sgn = 0.0_dp
   end if
   end function sgn
end subroutine minimize_scalar_bounded

! ======================================================================== quadrature

subroutine gk21(f, a, b, result, abserr)
! 21-point Gauss-Kronrod rule with its 10-point Gauss error estimate (QUADPACK qk21)
procedure(scalar_fn) :: f
real(dp), intent(in) :: a, b
real(dp), intent(out) :: result, abserr
real(dp), parameter :: xgk(11) = [0.995657163025808080735527280689003_dp, 0.973906528517171720077964012084452_dp, &
   0.930157491355708226001207180059508_dp, 0.865063366688984510732096688423493_dp, &
   0.780817726586416897063717578345042_dp, 0.679409568299024406234327365114874_dp, &
   0.562757134668604683339000099272694_dp, 0.433395394129247190799265943165784_dp, &
   0.294392862701460198131126603103866_dp, 0.148874338981631210884826001129720_dp, 0.0_dp]
real(dp), parameter :: wgk(11) = [0.011694638867371874278064396062192_dp, 0.032558162307964727478818972459390_dp, &
   0.054755896574351996031381300244580_dp, 0.075039674810919952767043140916190_dp, &
   0.093125454583697605535065465083366_dp, 0.109387158802297641899210590325805_dp, &
   0.123491976262065851077600525452990_dp, 0.134709217311473325928054001771707_dp, &
   0.142775938577060080797094273138717_dp, 0.147739104901338491374841515972068_dp, &
   0.149445554002916905664936468389821_dp]
real(dp), parameter :: wg(5) = [0.066671344308688137593568809893332_dp, 0.149451349150580593145776339657697_dp, &
   0.219086362515982043995534934228163_dp, 0.269266719309996355091226921569469_dp, &
   0.295524224714752870173892994651338_dp]
real(dp) :: centr, hlgth, fc, resg, resk, absc, fval1, fval2
integer :: j
centr = 0.5_dp*(a + b)
hlgth = 0.5_dp*(b - a)
fc = f(centr)
resg = 0.0_dp
resk = wgk(11)*fc
do j = 1, 5
   absc = hlgth*xgk(2*j)
   fval1 = f(centr - absc)
   fval2 = f(centr + absc)
   resg = resg + wg(j)*(fval1 + fval2)
   resk = resk + wgk(2*j)*(fval1 + fval2)
end do
do j = 1, 5
   absc = hlgth*xgk(2*j - 1)
   fval1 = f(centr - absc)
   fval2 = f(centr + absc)
   resk = resk + wgk(2*j - 1)*(fval1 + fval2)
end do
result = resk*hlgth
abserr = abs((resk - resg)*hlgth)
end subroutine gk21

subroutine quad(f, a, b, result, abserr, epsabs, epsrel, limit)
! adaptive Gauss-Kronrod integration of f over the finite [a, b], bisecting the interval with the
! largest error until max(epsabs, epsrel |result|) is met (defaults 1.49e-8 both, limit 50)
procedure(scalar_fn) :: f
real(dp), intent(in) :: a, b
real(dp), intent(out) :: result, abserr
real(dp), intent(in), optional :: epsabs, epsrel
integer, intent(in), optional :: limit
real(dp), allocatable :: lo(:), hi(:), val(:), err(:)
real(dp) :: ea, er, mid, v1, e1, v2, e2
integer :: lim, n, k
ea = 1.49e-8_dp; if (present(epsabs)) ea = epsabs
er = 1.49e-8_dp; if (present(epsrel)) er = epsrel
lim = 50; if (present(limit)) lim = limit
allocate (lo(lim), hi(lim), val(lim), err(lim))
n = 1
lo(1) = a
hi(1) = b
call gk21(f, a, b, val(1), err(1))
do while (sum(err(1:n)) > max(ea, er*abs(sum(val(1:n)))) .and. n < lim)
   k = maxloc(err(1:n), dim=1)
   mid = 0.5_dp*(lo(k) + hi(k))
   call gk21(f, lo(k), mid, v1, e1)
   call gk21(f, mid, hi(k), v2, e2)
   n = n + 1
   lo(n) = mid; hi(n) = hi(k); val(n) = v2; err(n) = e2
   hi(k) = mid; val(k) = v1; err(k) = e1
end do
result = sum(val(1:n))
abserr = sum(err(1:n))
end subroutine quad

subroutine quad_halfline(f, a, upward, result, abserr, epsabs, epsrel, limit)
! integral of f over [a, inf) (upward) or (-inf, a], by the substitution u = a +- t / (1 - t) on
! [0, 1) and adaptive Gauss-Kronrod (the open rule never evaluates t = 1)
procedure(scalar_fn) :: f
real(dp), intent(in) :: a
logical, intent(in) :: upward
real(dp), intent(out) :: result, abserr
real(dp), intent(in), optional :: epsabs, epsrel
integer, intent(in), optional :: limit
call quad(g, 0.0_dp, 1.0_dp, result, abserr, epsabs, epsrel, limit)
contains
   real(dp) function g(t)
   real(dp), intent(in) :: t
   real(dp) :: s
   s = t/(1.0_dp - t)
   if (upward) then
      g = f(a + s)/(1.0_dp - t)**2
   else
      g = f(a - s)/(1.0_dp - t)**2
   end if
   end function g
end subroutine quad_halfline

subroutine quad_fourier(f, omega, weight, result, abserr, epsabs, maxcycles)
! integral over [0, inf) of f(t) sin(omega t) (weight 'sin') or f(t) cos(omega t) ('cos'), f
! decaying: the contributions of the half periods pi/omega are integrated adaptively and the series
! of partial sums is accelerated by Wynn's epsilon algorithm (QUADPACK QAWF)
procedure(scalar_fn) :: f
real(dp), intent(in) :: omega
character(len=*), intent(in) :: weight
real(dp), intent(out) :: result, abserr
real(dp), intent(in), optional :: epsabs
integer, intent(in), optional :: maxcycles
real(dp), allocatable :: partial(:)
real(dp) :: ea, period, a, b, v, e, best, prev_best, total_err
integer :: mc, k
logical :: use_sin
ea = 1.0e-10_dp; if (present(epsabs)) ea = epsabs
mc = 400; if (present(maxcycles)) mc = maxcycles
use_sin = weight == 'sin'
if (.not. use_sin .and. weight /= 'cos') call fl_error("quad_fourier weight must be 'sin' or 'cos'")
if (omega <= 0.0_dp) call fl_error('quad_fourier needs a positive frequency')
period = pi/omega
allocate (partial(0))
total_err = 0.0_dp
best = 0.0_dp
prev_best = pos_inf()
do k = 0, mc - 1
   a = k*period
   b = (k + 1)*period
   call quad(g, a, b, v, e, epsabs=ea*1.0e-3_dp, epsrel=1.0e-13_dp, limit=200)
   total_err = total_err + e
   if (size(partial) == 0) then
      partial = [v]
   else
      partial = [partial, partial(size(partial)) + v]
   end if
   if (size(partial) >= 5) then
      best = wynn_epsilon(partial)
      if (abs(best - prev_best) < ea .and. k > 10) exit
      prev_best = best
   else
      best = partial(size(partial))
   end if
end do
result = best
abserr = abs(best - prev_best) + total_err
contains
   real(dp) function g(t)
   real(dp), intent(in) :: t
   if (use_sin) then
      g = f(t)*sin(omega*t)
   else
      g = f(t)*cos(omega*t)
   end if
   end function g
end subroutine quad_fourier

real(dp) function wynn_epsilon(s) result(best)
! Wynn's epsilon algorithm applied to the partial sums s; returns the last even-column entry
real(dp), intent(in) :: s(:)
real(dp), allocatable :: e0(:), e1(:), e2(:)
real(dp) :: d
integer :: n, k, i
n = size(s)
allocate (e0(n + 1), e1(n), e2(n))
e0 = 0.0_dp
e1 = s
best = s(n)
k = 0
do while (n - k >= 2)
   do i = 1, n - k - 1
      d = e1(i + 1) - e1(i)
      if (d == 0.0_dp) then
         best = e1(i + 1)
         return
      end if
      e2(i) = e0(i + 1) + 1.0_dp/d
   end do
   e0(1:n - k) = e1(1:n - k)
   e1(1:n - k - 1) = e2(1:n - k - 1)
   k = k + 1
   if (mod(k, 2) == 0) best = e1(n - k)
end do
end function wynn_epsilon

subroutine leggauss(n, x, w)
! Gauss-Legendre nodes and weights on [-1, 1] (Newton iteration on P_n), ascending nodes
integer, intent(in) :: n
real(dp), intent(out) :: x(n), w(n)
real(dp) :: z, z1, p1, p2, p3, pp
integer :: i, j, it
do i = 1, (n + 1)/2
   z = cos(pi*(i - 0.25_dp)/(n + 0.5_dp))
   do it = 1, 100
      p1 = 1.0_dp
      p2 = 0.0_dp
      do j = 1, n
         p3 = p2
         p2 = p1
         p1 = ((2.0_dp*j - 1.0_dp)*z*p2 - (j - 1.0_dp)*p3)/j
      end do
      pp = n*(z*p1 - p2)/(z*z - 1.0_dp)
      z1 = z
      z = z1 - p1/pp
      if (abs(z - z1) <= 1.0e-16_dp) exit
   end do
   x(i) = -z
   x(n + 1 - i) = z
   w(i) = 2.0_dp/((1.0_dp - z*z)*pp*pp)
   w(n + 1 - i) = w(i)
end do
end subroutine leggauss

end module fl_special
