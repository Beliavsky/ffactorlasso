! the scipy replacements of fl_special against scipy (data/special, python/ref_special.py)
program test_special
use fl_kinds, only: dp, pi
use fl_testing, only: ref, check, report
use fl_special
implicit none
real(dp), allocatable :: e(:, :), a(:, :), xg(:), wg(:)
real(dp) :: r, err, xm, fm
logical :: ok
integer :: i
e = ref('special/norm')
call check('norm.ppf', norm_ppf(e(1, :)), e(2, :), 1.0e-14_dp)
call check('norm.isf', norm_isf(e(1, :)), e(3, :), 1.0e-14_dp)
e = ref('special/normcdf')
call check('norm cdf/sf/pdf/logpdf', reshape([norm_cdf(e(1, :)), norm_sf(e(1, :)), norm_pdf(e(1, :)), &
   norm_logpdf(e(1, :))], [size(e, 2), 4]), transpose(e(2:, :)), 5.0e-14_dp, 1.0e-300_dp)
e = ref('special/chi')
allocate (a(size(e, 1), 4))
do i = 1, size(e, 1)
   a(i, :) = [chi2_ppf(e(i, 2), e(i, 1)), chi2_cdf(e(i, 3)*1.1_dp, e(i, 1)), chi_cdf(sqrt(e(i, 3)), e(i, 1)), &
      chi_sf(sqrt(e(i, 3))*1.2_dp, e(i, 1))]
end do
call check('chi2 ppf/cdf, chi cdf/sf', a, e(:, 3:6), 1.0e-12_dp, 1.0e-300_dp)
e = ref('special/halflog')
call check('halfnorm and lognorm', reshape([halfnorm_ppf(e(1, :), 2.0_dp), halfnorm_cdf([0.3_dp, 1.0_dp, 5.0_dp], 2.0_dp), &
   halfnorm_logpdf([0.3_dp, 1.0_dp, 5.0_dp], 2.0_dp), lognorm_ppf(e(1, :), 0.7_dp, 1.5_dp), &
   lognorm_cdf([0.3_dp, 1.0_dp, 5.0_dp], 0.7_dp, 1.5_dp), lognorm_logpdf([0.3_dp, 1.0_dp, 5.0_dp], 0.7_dp, 1.5_dp)], &
   [3, 6]), transpose(e(2:, :)), 1.0e-14_dp)
e = ref('special/misc')
call check('brentq', brentq(f_root, 0.0_dp, 1.0_dp, xtol=1.0e-14_dp), e(1, 1), 1.0e-14_dp)
call minimize_scalar_bounded(f_min, 1.0e-10_dp, 1.0_dp - 1.0e-10_dp, xm, fm, ok, 2.0e-12_dp, 200)
call check('minimize_scalar bounded', xm, e(1, 2), 1.0e-12_dp)
call quad(f_quad, -1.0_dp, 2.0_dp, r, err, 1.0e-13_dp, 1.0e-13_dp)
call check('quad', r, e(1, 3), 1.0e-13_dp)
call quad_fourier(f_lorentz, 1.0_dp, 'cos', r, err, 1.0e-12_dp)
call check('fourier cos integral = pi/(2e)', r, pi/(2*exp(1.0_dp)), 1.0e-9_dp)
call quad_fourier(f_slow, 2.0_dp, 'sin', r, err, 2.0e-11_dp)
call check('fourier sin integral, slow t^(-3/2) tail', r, e(1, 5), 1.0e-8_dp)
call check('logsumexp', logsumexp([-1000.0_dp, -1001.0_dp, -999.5_dp]), e(1, 6), 1.0e-15_dp)
e = ref('special/leggauss')
allocate (xg(24), wg(24))
call leggauss(24, xg, wg)
call check('leggauss', reshape([xg, wg], [24, 2]), transpose(e), 5.0e-13_dp, 1.0e-15_dp)
call report('test_special')
contains
real(dp) function f_root(t)
real(dp), intent(in) :: t
f_root = cos(t) - t
end function f_root
real(dp) function f_min(u)
real(dp), intent(in) :: u
f_min = (u - 0.3_dp)**2 + 0.1_dp*sin(9*u)
end function f_min
real(dp) function f_quad(t)
real(dp), intent(in) :: t
f_quad = exp(-t*t)*cos(3*t)
end function f_quad
real(dp) function f_lorentz(t)
real(dp), intent(in) :: t
f_lorentz = 1/(1 + t*t)
end function f_lorentz
real(dp) function f_slow(t)
real(dp), intent(in) :: t
f_slow = (1 + 4*t*t)**(-0.25_dp)/sqrt(1 + t)
end function f_slow
end program test_special
