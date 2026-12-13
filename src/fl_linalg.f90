! Fortran translation of factorlasso by Artur Sepp, MIT License.
! Dense linear algebra for the small factor dimensions of the package: symmetric eigenvalues
! (cyclic Jacobi), Cholesky solves, and the minimum-norm least-squares solution of
! numpy.linalg.lstsq (one-sided Jacobi SVD with numpy's default rcond).
module fl_linalg
use fl_kinds, only: dp, fl_error
implicit none
private
public :: sym_eig, max_eigenvalue, cholesky_solve, lstsq_min_norm, svd_jacobi, cholesky_factor, &
   qr_reduced, logdet_spd, solve_spd, eye

contains

subroutine sym_eig(a, w, v)
! eigenvalues w (ascending) and optional eigenvectors v (columns) of the symmetric matrix a
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: w(:)
real(dp), intent(out), optional :: v(:, :)
real(dp) :: b(size(a, 1), size(a, 1)), q(size(a, 1), size(a, 1)), off, theta, t, c, s, tau, &
   app, aqq, apq, tmp
integer :: n, p, r, k, sweep, i, j
n = size(a, 1)
b = 0.5_dp*(a + transpose(a))
q = 0.0_dp
do i = 1, n
   q(i, i) = 1.0_dp
end do
do sweep = 1, 100
   off = 0.0_dp
   do j = 2, n
      off = off + sum(b(1:j - 1, j)**2)
   end do
   if (off <= 1.0e-30_dp*max(sum([(b(i, i)**2, i=1, n)]), tiny(1.0_dp))) exit
   do p = 1, n - 1
      do r = p + 1, n
         apq = b(p, r)
         if (apq == 0.0_dp) cycle
         app = b(p, p)
         aqq = b(r, r)
         theta = (aqq - app)/(2.0_dp*apq)
         t = sign(1.0_dp, theta)/(abs(theta) + sqrt(theta*theta + 1.0_dp))
         c = 1.0_dp/sqrt(t*t + 1.0_dp)
         s = t*c
         tau = s/(1.0_dp + c)
         b(p, p) = app - t*apq
         b(r, r) = aqq + t*apq
         b(p, r) = 0.0_dp
         b(r, p) = 0.0_dp
         do k = 1, n
            if (k /= p .and. k /= r) then
               tmp = b(k, p)
               b(k, p) = tmp - s*(b(k, r) + tau*tmp)
               b(k, r) = b(k, r) + s*(tmp - tau*b(k, r))
               b(p, k) = b(k, p)
               b(r, k) = b(k, r)
            end if
            tmp = q(k, p)
            q(k, p) = tmp - s*(q(k, r) + tau*tmp)
            q(k, r) = q(k, r) + s*(tmp - tau*q(k, r))
         end do
      end do
   end do
end do
do i = 1, n
   w(i) = b(i, i)
end do
! sort ascending
do i = 2, n
   tmp = w(i)
   j = i - 1
   b(:, 1) = q(:, i)
   do while (j >= 1)
      if (w(j) <= tmp) exit
      w(j + 1) = w(j)
      q(:, j + 1) = q(:, j)
      j = j - 1
   end do
   w(j + 1) = tmp
   q(:, j + 1) = b(:, 1)
end do
if (present(v)) v = q
end subroutine sym_eig

real(dp) function max_eigenvalue(a) result(lmax)
! largest eigenvalue of the symmetric matrix a
real(dp), intent(in) :: a(:, :)
real(dp) :: w(size(a, 1))
if (size(a, 1) == 0) then
   lmax = 0.0_dp
   return
end if
call sym_eig(a, w)
lmax = w(size(w))
end function max_eigenvalue

subroutine cholesky_solve(a, b, x, ok)
! solve a x = b for symmetric positive definite a by Cholesky factorisation
real(dp), intent(in) :: a(:, :), b(:)
real(dp), intent(out) :: x(:)
logical, intent(out) :: ok
real(dp) :: l(size(a, 1), size(a, 1)), s
integer :: n, i, j
n = size(a, 1)
l = 0.0_dp
ok = .true.
do j = 1, n
   s = a(j, j) - sum(l(j, 1:j - 1)**2)
   if (.not. s > 0.0_dp) then
      ok = .false.
      x = 0.0_dp
      return
   end if
   l(j, j) = sqrt(s)
   do i = j + 1, n
      l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
   end do
end do
do i = 1, n                         ! forward substitution l y = b
   x(i) = (b(i) - sum(l(i, 1:i - 1)*x(1:i - 1)))/l(i, i)
end do
do i = n, 1, -1                     ! back substitution l' x = y
   x(i) = (x(i) - sum(l(i + 1:n, i)*x(i + 1:n)))/l(i, i)
end do
end subroutine cholesky_solve

subroutine svd_jacobi(a, u, s, v)
! thin SVD a = u diag(s) v' of an m x n matrix (m >= n assumed for efficiency; works for any)
! by one-sided Jacobi rotations; s is not sorted
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: u(:, :), s(:), v(:, :)
real(dp) :: alpha, beta, gamma, zeta, t, c, sn, tmp(size(a, 1)), tv(size(a, 2))
integer :: n, i, j, sweep
logical :: rotated
n = size(a, 2)
u = a
v = 0.0_dp
do i = 1, n
   v(i, i) = 1.0_dp
end do
do sweep = 1, 100
   rotated = .false.
   do i = 1, n - 1
      do j = i + 1, n
         alpha = sum(u(:, i)**2)
         beta = sum(u(:, j)**2)
         gamma = sum(u(:, i)*u(:, j))
         if (abs(gamma) <= 1.0e-15_dp*sqrt(alpha*beta) .or. gamma == 0.0_dp) cycle
         rotated = .true.
         zeta = (beta - alpha)/(2.0_dp*gamma)
         t = sign(1.0_dp, zeta)/(abs(zeta) + sqrt(1.0_dp + zeta*zeta))
         c = 1.0_dp/sqrt(1.0_dp + t*t)
         sn = c*t
         tmp = u(:, i)
         u(:, i) = c*tmp - sn*u(:, j)
         u(:, j) = sn*tmp + c*u(:, j)
         tv = v(:, i)
         v(:, i) = c*tv - sn*v(:, j)
         v(:, j) = sn*tv + c*v(:, j)
      end do
   end do
   if (.not. rotated) exit
end do
do i = 1, n
   s(i) = sqrt(sum(u(:, i)**2))
   if (s(i) > 0.0_dp) u(:, i) = u(:, i)/s(i)
end do
end subroutine svd_jacobi

function lstsq_min_norm(a, b) result(x)
! numpy.linalg.lstsq(a, b, rcond=None)[0]: minimum-norm least-squares solution, singular values
! below eps * max(m, n) * s_max treated as zero
real(dp), intent(in) :: a(:, :), b(:)
real(dp) :: x(size(a, 2))
real(dp) :: u(size(a, 1), size(a, 2)), s(size(a, 2)), v(size(a, 2), size(a, 2)), cutoff
integer :: i
if (size(a, 1) /= size(b)) call fl_error('lstsq_min_norm: incompatible shapes')
x = 0.0_dp
if (size(a, 2) == 0) return
call svd_jacobi(a, u, s, v)
cutoff = epsilon(1.0_dp)*max(size(a, 1), size(a, 2))*maxval(s)
do i = 1, size(a, 2)
   if (s(i) > cutoff) x = x + v(:, i)*(dot_product(u(:, i), b)/s(i))
end do
end function lstsq_min_norm

function eye(n) result(a)
integer, intent(in) :: n
real(dp) :: a(n, n)
integer :: i
a = 0.0_dp
do i = 1, n
   a(i, i) = 1.0_dp
end do
end function eye

subroutine cholesky_factor(a, l, ok)
! lower Cholesky factor l (a = l l') of a symmetric positive definite matrix
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: l(:, :)
logical, intent(out) :: ok
real(dp) :: s
integer :: n, i, j
n = size(a, 1)
l = 0.0_dp
ok = .true.
do j = 1, n
   s = a(j, j) - sum(l(j, 1:j - 1)**2)
   if (.not. s > 0.0_dp) then
      ok = .false.
      return
   end if
   l(j, j) = sqrt(s)
   do i = j + 1, n
      l(i, j) = (a(i, j) - sum(l(i, 1:j - 1)*l(j, 1:j - 1)))/l(j, j)
   end do
end do
end subroutine cholesky_factor

function solve_spd(a, b) result(x)
! solve a x = b (several right-hand sides) for symmetric positive definite a
real(dp), intent(in) :: a(:, :), b(:, :)
real(dp) :: x(size(b, 1), size(b, 2))
real(dp) :: l(size(a, 1), size(a, 1))
logical :: ok
integer :: n, i, k
n = size(a, 1)
call cholesky_factor(a, l, ok)
if (.not. ok) call fl_error('solve_spd: matrix is not positive definite')
do k = 1, size(b, 2)
   do i = 1, n
      x(i, k) = (b(i, k) - sum(l(i, 1:i - 1)*x(1:i - 1, k)))/l(i, i)
   end do
   do i = n, 1, -1
      x(i, k) = (x(i, k) - sum(l(i + 1:n, i)*x(i + 1:n, k)))/l(i, i)
   end do
end do
end function solve_spd

real(dp) function logdet_spd(a) result(ld)
! log determinant of a symmetric positive definite matrix
real(dp), intent(in) :: a(:, :)
real(dp) :: l(size(a, 1), size(a, 1))
logical :: ok
integer :: i
call cholesky_factor(a, l, ok)
if (.not. ok) call fl_error('logdet_spd: matrix is not positive definite')
ld = 0.0_dp
do i = 1, size(a, 1)
   ld = ld + 2.0_dp*log(l(i, i))
end do
end function logdet_spd

subroutine qr_reduced(a, q, r)
! reduced QR a = q r (m x n, m >= n) by Householder reflections; the signs follow LAPACK (r may
! have negative diagonal entries), so q spans the column space of a
real(dp), intent(in) :: a(:, :)
real(dp), intent(out) :: q(:, :), r(:, :)
real(dp), allocatable :: w(:, :), v(:)
real(dp) :: alpha, nrm
integer :: m, n, k, j
m = size(a, 1)
n = size(a, 2)
w = a
allocate (v(m))
q = 0.0_dp
do k = 1, n
   q(k, k) = 1.0_dp
end do
r = 0.0_dp
block
   real(dp) :: vs(m, n), betas(n)
   do k = 1, n
      nrm = sqrt(sum(w(k:, k)**2))
      v = 0.0_dp
      if (nrm == 0.0_dp) then
         betas(k) = 0.0_dp
         vs(:, k) = 0.0_dp
         cycle
      end if
      alpha = -sign(nrm, w(k, k))
      v(k:) = w(k:, k)
      v(k) = v(k) - alpha
      betas(k) = 2.0_dp/sum(v(k:)**2)
      do j = k, n
         w(k:, j) = w(k:, j) - betas(k)*v(k:)*sum(v(k:)*w(k:, j))
      end do
      vs(:, k) = v
   end do
   do j = 1, n
      r(1:j, j) = w(1:j, j)
   end do
   do k = n, 1, -1
      do j = 1, n
         q(k:, j) = q(k:, j) - betas(k)*vs(k:, k)*sum(vs(k:, k)*q(k:, j))
      end do
   end do
end block
end subroutine qr_reduced

end module fl_linalg
