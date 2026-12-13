! Fortran translation of factorlasso by Artur Sepp, MIT License.
! The convex solver that replaces CVXPY / CLARABEL in the factorlasso solvers. Every problem
! of the package has the form, in the shifted loadings u = beta - beta0 (N x M),
!    minimize  sum_n [ u_n' G_n u_n - 2 c_n' u_n ]                         (weighted LS fit)
!            + sum_{n,j} l1_nj |u_nj|                                          (weighted L1)
!            + sum_b  w_b ||u_b||_2        or, cooperative, w_b (||u_b+|| + ||u_b-||)
!    subject to lo_nj <= u_nj <= hi_nj                                         (signs, bounds)
! with G_n = s_n X' W_n^2 X, c_n = s_n X' W_n^2 (y_n - X beta0_n), and disjoint blocks b of
! coefficients (a response row, or a cluster x factor block). The fit separates by response, so
! rows coupled only through blocks form independent components, each solved by FISTA with
! adaptive restart (Beck-Teboulle 2009, O'Donoghue-Candes 2015) and step 1/L, L = 2 max
! lambda_max(G_n). The proximal operators are exact:
!   * L1 + box: soft-threshold then clip;
!   * L1 + group L2 + box: zero when the projected soft-thresholded vector lies in the dual ball,
!     otherwise u = clip(S(v)/(1 + tau w/r)) with r = ||u||, a monotone scalar root found by
!     bisection;
!   * cooperative (no box): soft-threshold, then group shrinkage of the positive and the
!     negative parts separately.
! The iteration stops when the proximal-gradient residual max |u+ - y| falls below
! tol * (1 + max |u|).
module fl_prox_solver
use fl_kinds, only: dp, is_finite, fl_error, fl_warn
use fl_linalg, only: max_eigenvalue
implicit none
private
public :: penalized_problem_t, solve_penalized, objective_value, penalty_value, prox_block

type :: penalized_problem_t
   integer :: n_y = 0, n_x = 0
   real(dp), allocatable :: gram(:, :, :)   ! (M, M, N): G_n
   real(dp), allocatable :: lin(:, :)       ! (M, N): c_n
   real(dp), allocatable :: l1(:, :)        ! (N, M): elementwise L1 weights (already x lambda)
   real(dp), allocatable :: lo(:, :), hi(:, :)   ! (N, M): box of u
   integer, allocatable :: block(:, :)      ! (N, M): block index, 0 = no group term
   real(dp), allocatable :: block_weight(:) ! (n_blocks): w_b (already x lambda)
   logical :: cooperative = .false.         ! positive / negative block norms, no box
end type penalized_problem_t

contains

pure real(dp) function soft(v, a)
real(dp), intent(in) :: v, a
soft = sign(max(abs(v) - a, 0.0_dp), v)
end function soft

pure real(dp) function clip(v, lo, hi)
real(dp), intent(in) :: v, lo, hi
clip = min(max(v, lo), hi)
end function clip

subroutine prox_block(v, tau, w, l1, lo, hi, cooperative, u)
! exact proximal operator of tau*(w ||u||_2 + sum l1_j |u_j|) + indicator(lo <= u <= hi) at v
! (cooperative: tau*(w (||u+|| + ||u-||) + sum l1_j |u_j|), no box)
real(dp), intent(in) :: v(:), tau, w, l1(:), lo(:), hi(:)
logical, intent(in) :: cooperative
real(dp), intent(out) :: u(:)
real(dp) :: s(size(v)), q(size(v)), nq, tc, r_lo, r_hi, r, f
integer :: j, it
do j = 1, size(v)
   s(j) = soft(v(j), tau*l1(j))
end do
tc = tau*w
if (cooperative) then
   q = max(s, 0.0_dp)
   nq = sqrt(sum(q**2))
   if (nq > tc) then
      u = q*(1.0_dp - tc/nq)
   else
      u = 0.0_dp
   end if
   q = min(s, 0.0_dp)
   nq = sqrt(sum(q**2))
   if (nq > tc) u = u + q*(1.0_dp - tc/nq)
   return
end if
if (tc <= 0.0_dp) then
   do j = 1, size(v)
      u(j) = clip(s(j), lo(j), hi(j))
   end do
   return
end if
! zero solution: 0 feasible and the soft-thresholded vector projected on the tangent cone of the
! box at 0 has norm <= tau w
if (all(lo <= 0.0_dp .and. hi >= 0.0_dp)) then
   do j = 1, size(v)
      if (lo(j) == 0.0_dp .and. hi(j) == 0.0_dp) then
         q(j) = 0.0_dp
      else if (lo(j) == 0.0_dp) then
         q(j) = max(s(j), 0.0_dp)
      else if (hi(j) == 0.0_dp) then
         q(j) = min(s(j), 0.0_dp)
      else
         q(j) = s(j)
      end if
   end do
   if (sqrt(sum(q**2)) <= tc) then
      u = 0.0_dp
      return
   end if
end if
! r = ||clip(s / (1 + tc/r))||: f(r) = ||u(r)|| - r is positive near 0 and <= 0 at
! r = ||clip(s)||; bisection to full precision
do j = 1, size(v)
   u(j) = clip(s(j), lo(j), hi(j))
end do
r_hi = sqrt(sum(u**2))
r_lo = 0.0_dp
if (r_hi <= 0.0_dp) return
do it = 1, 200
   r = 0.5_dp*(r_lo + r_hi)
   if (r <= r_lo .or. r >= r_hi) exit
   do j = 1, size(v)
      u(j) = clip(s(j)*r/(r + tc), lo(j), hi(j))
   end do
   f = sqrt(sum(u**2)) - r
   if (f > 0.0_dp) then
      r_lo = r
   else
      r_hi = r
   end if
end do
r = 0.5_dp*(r_lo + r_hi)
do j = 1, size(v)
   u(j) = clip(s(j)*r/(r + tc), lo(j), hi(j))
end do
end subroutine prox_block

real(dp) function objective_value(p, u) result(obj)
! value of the objective at u, without the constant of the fit
type(penalized_problem_t), intent(in) :: p
real(dp), intent(in) :: u(:, :)
integer :: n
obj = penalty_value(p, u)
do n = 1, p%n_y
   obj = obj + dot_product(u(n, :), matmul(p%gram(:, :, n), u(n, :))) - 2*dot_product(p%lin(:, n), u(n, :))
end do
end function objective_value

real(dp) function penalty_value(p, u) result(obj)
! value of the penalty terms at u
type(penalized_problem_t), intent(in) :: p
real(dp), intent(in) :: u(:, :)
integer :: b
real(dp) :: up, un
obj = sum(p%l1*abs(u))
if (.not. allocated(p%block_weight)) return
do b = 1, size(p%block_weight)
   if (p%cooperative) then
      up = sqrt(sum(max(u, 0.0_dp)**2, mask=p%block == b))
      un = sqrt(sum(min(u, 0.0_dp)**2, mask=p%block == b))
      obj = obj + p%block_weight(b)*(up + un)
   else
      obj = obj + p%block_weight(b)*sqrt(sum(u**2, mask=p%block == b))
   end if
end do
end function penalty_value

subroutine solve_penalized(p, u, tol, max_iter, iterations, converged)
! minimise the problem p from the warm start u (overwritten with the solution)
type(penalized_problem_t), intent(in) :: p
real(dp), intent(inout) :: u(:, :)
real(dp), intent(in), optional :: tol
integer, intent(in), optional :: max_iter
integer, intent(out), optional :: iterations
logical, intent(out), optional :: converged
integer, allocatable :: comp(:), rows(:)
integer :: n, n2, b, nb, it_total, c, ncomp
real(dp) :: tl
integer :: mi
logical :: conv_all, conv
tl = 1.0e-13_dp; if (present(tol)) tl = tol
mi = 200000; if (present(max_iter)) mi = max_iter
nb = 0
if (allocated(p%block_weight)) nb = size(p%block_weight)
! components: rows sharing a block are coupled (union-find on rows)
allocate (comp(p%n_y))
comp = [(n, n=1, p%n_y)]
do b = 1, nb
   n2 = 0
   do n = 1, p%n_y
      if (any(p%block(n, :) == b)) then
         if (n2 == 0) then
            n2 = n
         else
            call union(comp, n2, n)
         end if
      end if
   end do
end do
do n = 1, p%n_y
   comp(n) = find(comp, n)
end do
it_total = 0
conv_all = .true.
ncomp = 0
do c = 1, p%n_y
   if (count(comp == c) == 0) cycle
   ncomp = ncomp + 1
   rows = pack([(n, n=1, p%n_y)], comp == c)
   call solve_component(p, rows, u, tl, mi, it_total, conv)
   conv_all = conv_all .and. conv
end do
if (present(iterations)) iterations = it_total
if (present(converged)) converged = conv_all
if (.not. conv_all) call fl_warn('penalized solver reached the iteration limit')
contains
   recursive integer function find(parent, i) result(root)
   integer, intent(inout) :: parent(:)
   integer, intent(in) :: i
   if (parent(i) == i) then
      root = i
   else
      root = find(parent, parent(i))
      parent(i) = root
   end if
   end function find
   subroutine union(parent, i, j)
   integer, intent(inout) :: parent(:)
   integer, intent(in) :: i, j
   integer :: ri, rj
   ri = find(parent, i)
   rj = find(parent, j)
   if (ri /= rj) parent(max(ri, rj)) = min(ri, rj)
   end subroutine union
end subroutine solve_penalized

subroutine solve_component(p, rows, u, tol, max_iter, it_total, converged)
! FISTA with adaptive (gradient) restart on the rows of one component
type(penalized_problem_t), intent(in) :: p
integer, intent(in) :: rows(:), max_iter
real(dp), intent(inout) :: u(:, :)
real(dp), intent(in) :: tol
integer, intent(inout) :: it_total
logical, intent(out) :: converged
real(dp) :: lmax, step, theta, theta_new, resid, umax
real(dp), allocatable :: x(:, :), xo(:, :), y(:, :), v(:, :)
integer :: k, i, n, it, m
m = p%n_x
lmax = 0.0_dp
do i = 1, size(rows)
   lmax = max(lmax, max_eigenvalue(p%gram(:, :, rows(i))))
end do
allocate (x(size(rows), m), xo(size(rows), m), y(size(rows), m), v(size(rows), m))
do i = 1, size(rows)
   x(i, :) = u(rows(i), :)
end do
converged = .true.
if (lmax <= 0.0_dp) then
   ! no data: the penalty alone is minimised by the projection of 0 on the box
   v = 0.0_dp
   call prox_all(p, rows, v, 1.0_dp, x)
   do i = 1, size(rows)
      u(rows(i), :) = x(i, :)
   end do
   return
end if
step = 1.0_dp/(2.0_dp*lmax*(1.0_dp + 1.0e-12_dp))
! start from a feasible point
call prox_all(p, rows, x, 0.0_dp, xo)
x = xo
y = x
theta = 1.0_dp
converged = .false.
do it = 1, max_iter
   do i = 1, size(rows)
      n = rows(i)
      v(i, :) = y(i, :) - step*2.0_dp*(matmul(p%gram(:, :, n), y(i, :)) - p%lin(:, n))
   end do
   xo = x
   call prox_all(p, rows, v, step, x)
   resid = maxval(abs(x - y))
   umax = maxval(abs(x))
   if (resid <= tol*(1.0_dp + umax)) then
      converged = .true.
      exit
   end if
   ! adaptive restart when the momentum points uphill
   if (sum((y - x)*(x - xo)) > 0.0_dp) then
      theta = 1.0_dp
      y = x
      cycle
   end if
   theta_new = 0.5_dp*(1.0_dp + sqrt(1.0_dp + 4.0_dp*theta*theta))
   y = x + ((theta - 1.0_dp)/theta_new)*(x - xo)
   theta = theta_new
end do
it_total = it_total + min(it, max_iter)
do i = 1, size(rows)
   u(rows(i), :) = x(i, :)
end do
end subroutine solve_component

subroutine prox_all(p, rows, v, tau, x)
! proximal operator of tau * penalty + box on the rows of a component
type(penalized_problem_t), intent(in) :: p
integer, intent(in) :: rows(:)
real(dp), intent(in) :: v(:, :), tau
real(dp), intent(out) :: x(:, :)
integer :: i, j, n, b, k, cnt
real(dp), allocatable :: vb(:), ub(:), l1b(:), lob(:), hib(:)
integer, allocatable :: ii(:), jj(:)
! elementwise coordinates
do i = 1, size(rows)
   n = rows(i)
   do j = 1, p%n_x
      if (p%block(n, j) == 0) then
         if (p%cooperative) then
            x(i, j) = soft(v(i, j), tau*p%l1(n, j))
         else
            x(i, j) = clip(soft(v(i, j), tau*p%l1(n, j)), p%lo(n, j), p%hi(n, j))
         end if
      end if
   end do
end do
if (.not. allocated(p%block_weight)) return
! blocks present in these rows
do b = 1, size(p%block_weight)
   cnt = count(p%block(rows, :) == b)
   if (cnt == 0) cycle
   allocate (vb(cnt), ub(cnt), l1b(cnt), lob(cnt), hib(cnt), ii(cnt), jj(cnt))
   k = 0
   do i = 1, size(rows)
      n = rows(i)
      do j = 1, p%n_x
         if (p%block(n, j) == b) then
            k = k + 1
            ii(k) = i
            jj(k) = j
            vb(k) = v(i, j)
            l1b(k) = p%l1(n, j)
            lob(k) = p%lo(n, j)
            hib(k) = p%hi(n, j)
         end if
      end do
   end do
   call prox_block(vb, tau, p%block_weight(b), l1b, lob, hib, p%cooperative, ub)
   do k = 1, cnt
      x(ii(k), jj(k)) = ub(k)
   end do
   deallocate (vb, ub, l1b, lob, hib, ii, jj)
end do
end subroutine prox_all

end module fl_prox_solver
