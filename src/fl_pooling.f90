! Fortran translation of factorlasso by Artur Sepp, MIT License.
! inference/_pooling.py and inference/_resampling.py:
!   pool_gaussian_means       Gaussian hierarchy of asset means within groups (group means with
!                             normal priors, group dispersions with half-normal priors): tensor
!                             quadrature over the dispersions (prior-CDF Gauss-Legendre nodes, adapted
!                             to a pilot posterior), exact conditional Gaussian simulation of the means
!   bootstrap_weighted_means  dependent wild bootstrap of weighted means (Bartlett-kernel multipliers)
!                             with the HAC standard error of every replicate
! Randomness: numpy.random.default_rng(seed) is not reproduced by the intrinsic generator; to replay a
! Python run exactly, pass its streams (uniforms = rng.random(draws) for the node choice, normals =
! the standard normal stream the routine consumes, in row-major order) and, for the pooling, the
! covariance root of numpy's eigh (eigenvector signs are LAPACK conventions).
module fl_pooling
use fl_kinds, only: dp, pi, nan, pos_inf, is_nan, is_finite, fl_error
use fl_linalg, only: cholesky_factor, eye
use fl_special, only: norm_ppf, halfnorm_cdf, halfnorm_ppf, halfnorm_logpdf, lognorm_cdf, lognorm_ppf, &
   lognorm_logpdf, logsumexp, logaddexp, brentq, leggauss
use fl_inference, only: psd_root, bartlett_kernel, score_covariance, quantile_lin
implicit none
private
public :: pooling_result_t, pool_gaussian_means, wild_bootstrap_t, bootstrap_weighted_means

type :: pooling_result_t
   ! HierarchicalMeanPosterior. estimates columns: raw_mean, raw_standard_error, posterior_mean,
   ! posterior_sd, lower, upper (N x 6); groups columns: N, mean, mean_sd, mean_lower, mean_upper,
   ! dispersion_mean, dispersion_median, dispersion_lower, dispersion_upper (G x 9); quadrature: the
   ! dispersion grid (nodes x G) and its posterior weights
   real(dp), allocatable :: estimates(:, :), covariance(:, :), draws(:, :), group_mean_draws(:, :), &
      group_scale_draws(:, :), groups(:, :), grid(:, :), grid_weights(:)
   integer, allocatable :: group_labels(:), group_of(:)
   real(dp) :: confidence = 0.0_dp, log_evidence = 0.0_dp, effective_grid_nodes = 0.0_dp, maximum_grid_weight = 0.0_dp
   integer :: nodes = 0
end type pooling_result_t

type :: wild_bootstrap_t
   ! bootstrap_weighted_means: estimate (C), covariance (C x C), errors and standard_errors
   ! (draws x C), optional residual draws (draws x T x N) and covariance draws (draws x C x C)
   real(dp), allocatable :: estimate(:), covariance(:, :), errors(:, :), standard_errors(:, :), &
      residual_draws(:, :, :), covariance_draws(:, :, :)
   real(dp) :: bandwidth = 0.0_dp
   integer :: draws = 0, seed = 0
end type wild_bootstrap_t

! the random streams of one call (supplied, or generated)
real(dp), allocatable, save :: stream_normals(:)
integer, save :: stream_pos = 0

contains

! ======================================================================== random streams

subroutine init_streams(seed, n_normals, normals)
integer, intent(in) :: seed, n_normals
real(dp), intent(in), optional :: normals(:)
real(dp), allocatable :: u1(:), u2(:)
if (present(normals)) then
   if (size(normals) < n_normals) call fl_error('supplied normal stream is too short')
   stream_normals = normals
else
   call seed_generator(seed)
   allocate (u1(n_normals), u2(n_normals))
   call random_number(u1)
   call random_number(u2)
   stream_normals = sqrt(-2.0_dp*log(1.0_dp - u1))*cos(2.0_dp*pi*u2)
end if
stream_pos = 0
end subroutine init_streams

subroutine seed_generator(seed)
integer, intent(in) :: seed
integer, allocatable :: s(:)
integer :: n, i
call random_seed(size=n)
allocate (s(n))
s = [(seed*7919 + 104729*i + 1, i=1, n)]
call random_seed(put=s)
end subroutine seed_generator

function next_normals(nr, nc) result(z)
! the next nr x nc draws of the stream, filled row by row (numpy's C order)
integer, intent(in) :: nr, nc
real(dp) :: z(nr, nc)
integer :: i
do i = 1, nr
   z(i, :) = stream_normals(stream_pos + 1:stream_pos + nc)
   stream_pos = stream_pos + nc
end do
end function next_normals

! ======================================================================== hierarchical pooling

function group_parameter(value, g, label, positive) result(r)
real(dp), intent(in) :: value(:)
integer, intent(in) :: g
character(len=*), intent(in) :: label
logical, intent(in) :: positive
real(dp) :: r(g)
if (size(value) == 1) then
   r = value(1)
else if (size(value) == g) then
   r = value
else
   call fl_error(label//' must be finite and match groups; scales must be positive')
end if
if (any(.not. is_finite(r)) .or. (positive .and. any(r <= 0.0_dp))) &
   call fl_error(label//' must be finite and match groups; scales must be positive')
end function group_parameter

subroutine marginal_factor(base, variances, delta, factor, loglik)
! _marginal_factor: Cholesky factor of base + diag(variances) and the Gaussian log likelihood of delta
real(dp), intent(in) :: base(:, :), variances(:), delta(:)
real(dp), intent(out) :: factor(:, :), loglik
real(dp) :: matrix(size(delta), size(delta)), solved(size(delta))
logical :: ok
integer :: i, n
n = size(delta)
matrix = base
do i = 1, n
   matrix(i, i) = matrix(i, i) + variances(i)
end do
call cholesky_factor(matrix, factor, ok)
if (.not. ok) call fl_error('marginal covariance is not positive definite')
solved = cho_solve(factor, delta)
loglik = 0.0_dp
do i = 1, n
   loglik = loglik + 2.0_dp*log(factor(i, i))
end do
loglik = -0.5_dp*(n*log(2.0_dp*pi) + loglik + dot_product(delta, solved))
end subroutine marginal_factor

pure function cho_solve(l, b) result(x)
real(dp), intent(in) :: l(:, :), b(:)
real(dp) :: x(size(b))
integer :: i, n
n = size(b)
do i = 1, n
   x(i) = (b(i) - sum(l(i, 1:i - 1)*x(1:i - 1)))/l(i, i)
end do
do i = n, 1, -1
   x(i) = (x(i) - sum(l(i + 1:n, i)*x(i + 1:n)))/l(i, i)
end do
end function cho_solve

subroutine evaluate_grid(axes, log_w, codes, base, delta, grid, weights, evidence)
! _evaluate_grid: the tensor grid of dispersions (last group fastest), its log prior-times-likelihood
! weights normalised to posterior weights, and the log evidence
real(dp), intent(in) :: axes(:, :), log_w(:, :)      ! (order x G)
integer, intent(in) :: codes(:)
real(dp), intent(in) :: base(:, :), delta(:)
real(dp), allocatable, intent(out) :: grid(:, :), weights(:)
real(dp), intent(out) :: evidence
real(dp), allocatable :: logs(:), factor(:, :)
integer, allocatable :: idx(:)
real(dp) :: ll
integer :: k, g, ng, nn, i, rem
k = size(axes, 1)
ng = size(axes, 2)
nn = k**ng
allocate (grid(nn, ng), logs(nn), idx(ng), factor(size(delta), size(delta)))
do i = 1, nn
   rem = i - 1
   do g = ng, 1, -1
      idx(g) = mod(rem, k) + 1
      rem = rem/k
   end do
   logs(i) = 0.0_dp
   do g = 1, ng
      grid(i, g) = axes(idx(g), g)
      logs(i) = logs(i) + log_w(idx(g), g)
   end do
   call marginal_factor(base, grid(i, codes)**2, delta, factor, ll)
   logs(i) = logs(i) + ll
end do
evidence = logsumexp(logs)
weights = exp(logs - evidence)
weights = weights/sum(weights)
end subroutine evaluate_grid

subroutine adaptive_axes(probabilities, prior_scales, pilot, pilot_weights, axes, corrections)
! _adaptive_axes: quantiles of the 0.2 half-normal prior + 0.8 log-normal (pilot posterior) mixture
! at the Gauss-Legendre probabilities, with the importance corrections log prior - log proposal
real(dp), intent(in) :: probabilities(:), prior_scales(:), pilot(:, :), pilot_weights(:)
real(dp), allocatable, intent(out) :: axes(:, :), corrections(:, :)
real(dp) :: centre, spread, scale, sigma, proposal_scale, upper, p_target
integer :: g, j
allocate (axes(size(probabilities), size(prior_scales)), corrections(size(probabilities), size(prior_scales)))
do g = 1, size(prior_scales)
   centre = dot_product(pilot_weights, log(pilot(:, g)))
   spread = max(0.35_dp, 1.5_dp*sqrt(dot_product(pilot_weights, (log(pilot(:, g)) - centre)**2)))
   scale = prior_scales(g)
   sigma = spread
   proposal_scale = exp(centre)
   do j = 1, size(probabilities)
      p_target = probabilities(j)
      upper = max(halfnorm_ppf(p_target, scale), lognorm_ppf(p_target, sigma, proposal_scale))
      axes(j, g) = brentq(f, 0.0_dp, upper, xtol=max(scale, proposal_scale)*1.0e-13_dp)
   end do
   do j = 1, size(probabilities)
      corrections(j, g) = halfnorm_logpdf(axes(j, g), scale) - logaddexp(log(0.2_dp) + halfnorm_logpdf(axes(j, g), scale), &
         log(0.8_dp) + lognorm_logpdf(axes(j, g), sigma, proposal_scale))
   end do
end do
contains
   real(dp) function f(x)
   real(dp), intent(in) :: x
   f = 0.2_dp*halfnorm_cdf(x, scale) + 0.8_dp*lognorm_cdf(x, sigma, proposal_scale) - p_target
   end function f
end subroutine adaptive_axes

function grid_quantiles(column, weights, probabilities) result(q)
! _grid_quantiles: interpolation of the mid-point CDF of the distinct grid values (np.interp clamps)
real(dp), intent(in) :: column(:), weights(:), probabilities(:)
real(dp) :: q(size(probabilities))
real(dp), allocatable :: values(:), mass(:), cdf(:)
integer :: i, j, k
values = sorted_distinct(column)
allocate (mass(size(values)))
mass = 0.0_dp
do i = 1, size(column)
   k = findloc(values, column(i), dim=1)
   mass(k) = mass(k) + weights(i)
end do
allocate (cdf(size(values)))
cdf(1) = mass(1)
do i = 2, size(values)
   cdf(i) = cdf(i - 1) + mass(i)
end do
cdf = cdf - mass/2.0_dp
do j = 1, size(probabilities)
   if (probabilities(j) <= cdf(1)) then
      q(j) = values(1)
   else if (probabilities(j) >= cdf(size(cdf))) then
      q(j) = values(size(values))
   else
      do i = 1, size(cdf) - 1
         if (probabilities(j) < cdf(i + 1)) exit
      end do
      q(j) = values(i) + (probabilities(j) - cdf(i))*(values(i + 1) - values(i))/(cdf(i + 1) - cdf(i))
   end if
end do
end function grid_quantiles

function sorted_distinct(v) result(u)
real(dp), intent(in) :: v(:)
real(dp), allocatable :: u(:)
real(dp) :: s(size(v)), tmp
integer :: i, j, n
s = v
do i = 2, size(s)
   tmp = s(i)
   j = i - 1
   do while (j >= 1)
      if (s(j) <= tmp) exit
      s(j + 1) = s(j)
      j = j - 1
   end do
   s(j + 1) = tmp
end do
allocate (u(size(s)))
n = 0
do i = 1, size(s)
   if (n > 0) then
      if (u(n) == s(i)) cycle
   end if
   n = n + 1
   u(n) = s(i)
end do
u = u(1:n)
end function sorted_distinct

function pool_gaussian_means(mean, covariance, groups, mean_prior_scale, dispersion_prior_scale, mean_prior_location, &
   quadrature_order, draws, confidence, seed, max_nodes, adapt_quadrature, uniforms, normals, noise_root) result(r)
! pool_gaussian_means: mean (N), its covariance (N x N), integer group labels (N); scales and
! locations are scalars (size 1) or one value per group (first-appearance order)
real(dp), intent(in) :: mean(:), covariance(:, :), mean_prior_scale(:), dispersion_prior_scale(:)
integer, intent(in) :: groups(:)
real(dp), intent(in), optional :: mean_prior_location(:), confidence, uniforms(:), normals(:), noise_root(:, :)
integer, intent(in), optional :: quadrature_order, draws, seed, max_nodes
logical, intent(in), optional :: adapt_quadrature
type(pooling_result_t) :: r
real(dp), allocatable :: root(:, :), eig(:), noise(:, :), design(:, :), base(:, :), delta(:), ms(:), ts(:), loc(:), &
   nodes(:), wts(:), probabilities(:), prior_weights(:), axes(:, :), log_w(:, :), pnodes(:), pwts(:), paxes(:, :), &
   plog_w(:, :), pilot(:, :), pilot_mass(:), corrections(:, :), u(:), cdf(:), factor(:, :), tau(:), centres(:, :), &
   latent(:, :), pseudo(:, :), corr(:, :), shift(:, :), samples(:, :), cm(:), v(:)
integer, allocatable :: codes(:), labels(:), selected(:), rows(:), counts(:)
real(dp) :: conf, tol, tail, evidence, ll, qs(3)
integer :: qo, nd, sd, mn, n, ng, i, j, g, node, nr, k
logical :: adapt
conf = 0.95_dp; if (present(confidence)) conf = confidence
qo = 24; if (present(quadrature_order)) qo = quadrature_order
nd = 8192; if (present(draws)) nd = draws
sd = 0; if (present(seed)) sd = seed
mn = 250000; if (present(max_nodes)) mn = max_nodes
adapt = .true.; if (present(adapt_quadrature)) adapt = adapt_quadrature
if (.not. (conf > 0.0_dp .and. conf < 1.0_dp)) call fl_error('confidence must be strictly between zero and one')
if (qo < 2) call fl_error('quadrature_order must be at least 2')
if (nd < 2) call fl_error('draws must be at least 2')
if (mn < 1) call fl_error('max_nodes must be at least 1')
if (sd < 0) call fl_error('seed must be at least 0')
n = size(mean)
if (n == 0 .or. any(.not. is_finite(mean))) call fl_error('mean must be a nonempty Series with unique asset labels')
if (any(shape(covariance) /= [n, n])) call fl_error('covariance must have the exact ordered mean axes')
call psd_root(covariance, root, eig, tol)
if (present(noise_root)) root = noise_root
if (size(groups) /= n) call fl_error('groups must have complete labels on the exact ordered mean index')
allocate (codes(n), labels(0))
do i = 1, n
   g = findloc(labels, groups(i), dim=1)
   if (g == 0) then
      labels = [labels, groups(i)]
      g = size(labels)
   end if
   codes(i) = g
end do
ng = size(labels)
if (real(qo, dp)**ng > mn) call fl_error('tensor quadrature exceeds max_nodes; reduce groups or order')
ms = group_parameter(mean_prior_scale, ng, 'mean_prior_scale', .true.)
ts = group_parameter(dispersion_prior_scale, ng, 'dispersion_prior_scale', .true.)
if (present(mean_prior_location)) then
   loc = group_parameter(mean_prior_location, ng, 'mean_prior_location', .false.)
else
   allocate (loc(ng))
   loc = 0.0_dp
end if
design = eye(ng)
design = design(codes, :)
noise = matmul(root, transpose(root))
base = noise + matmul(design*spread(ms**2, 1, n), transpose(design))
delta = mean - matmul(design, loc)
allocate (nodes(qo), wts(qo))
call leggauss(qo, nodes, wts)
probabilities = (nodes + 1.0_dp)/2.0_dp
prior_weights = wts/2.0_dp
allocate (axes(qo, ng), log_w(qo, ng))
do g = 1, ng
   axes(:, g) = norm_ppf((1.0_dp + probabilities)/2.0_dp)*ts(g)
   log_w(:, g) = log(prior_weights)
end do
if (adapt) then
   k = min(qo, 12)
   allocate (pnodes(k), pwts(k), paxes(k, ng), plog_w(k, ng))
   call leggauss(k, pnodes, pwts)
   do g = 1, ng
      paxes(:, g) = norm_ppf((3.0_dp + pnodes)/4.0_dp)*ts(g)
      plog_w(:, g) = log(pwts/2.0_dp)
   end do
   call evaluate_grid(paxes, plog_w, codes, base, delta, pilot, pilot_mass, evidence)
   call adaptive_axes(probabilities, ts, pilot, pilot_mass, axes, corrections)
   do g = 1, ng
      log_w(:, g) = log(prior_weights) + corrections(:, g)
   end do
end if
call evaluate_grid(axes, log_w, codes, base, delta, r%grid, r%grid_weights, r%log_evidence)
! node choice: searchsorted(cdf, uniform, side='right')
if (present(uniforms)) then
   if (size(uniforms) < nd) call fl_error('supplied uniform stream is too short')
   u = uniforms(1:nd)
else
   call seed_generator(sd + 1)
   allocate (u(nd))
   call random_number(u)
end if
allocate (cdf(size(r%grid_weights)))
cdf(1) = r%grid_weights(1)
do i = 2, size(cdf)
   cdf(i) = cdf(i - 1) + r%grid_weights(i)
end do
cdf = cdf/cdf(size(cdf))
allocate (selected(nd))
do j = 1, nd
   selected(j) = count(cdf <= u(j)) + 1
   selected(j) = min(selected(j), size(cdf))
end do
call init_streams(sd, nd*(ng + 2*n), normals)
allocate (samples(nd, n), r%group_mean_draws(nd, ng), factor(n, n))
do node = 1, size(cdf)
   rows = pack([(j, j=1, nd)], selected == node)
   nr = size(rows)
   if (nr == 0) cycle
   tau = r%grid(node, :)
   call marginal_factor(base, tau(codes)**2, delta, factor, ll)
   centres = spread(loc, 1, nr) + next_normals(nr, ng)*spread(ms, 1, nr)
   latent = matmul(centres, transpose(design)) + next_normals(nr, n)*spread(tau(codes), 1, nr)
   pseudo = latent + matmul(next_normals(nr, n), transpose(root))
   allocate (corr(nr, n))
   do i = 1, nr
      corr(i, :) = cho_solve(factor, mean - pseudo(i, :))
   end do
   shift = matmul(corr, design)*spread(ms**2, 1, nr)
   samples(rows, :) = latent + corr*spread(tau(codes)**2, 1, nr) + matmul(shift, transpose(design))
   r%group_mean_draws(rows, :) = centres + shift
   deallocate (corr)
end do
r%group_scale_draws = r%grid(selected, :)
tail = (1.0_dp - conf)/2.0_dp
allocate (r%estimates(n, 6))
do i = 1, n
   v = samples(:, i)
   r%estimates(i, :) = [mean(i), sqrt(noise(i, i)), sum(v)/nd, sqrt(sum((v - sum(v)/nd)**2)/(nd - 1)), &
      quantile_lin(v, tail), quantile_lin(v, 1.0_dp - tail)]
end do
allocate (cm(n), r%covariance(n, n))
cm = sum(samples, dim=1)/nd
do j = 1, n
   do i = 1, n
      r%covariance(i, j) = sum((samples(:, i) - cm(i))*(samples(:, j) - cm(j)))/(nd - 1)
   end do
end do
allocate (r%groups(ng, 9), counts(ng))
do g = 1, ng
   counts(g) = count(codes == g)
   v = r%group_mean_draws(:, g)
   qs = grid_quantiles(r%grid(:, g), r%grid_weights, [tail, 0.5_dp, 1.0_dp - tail])
   r%groups(g, :) = [real(counts(g), dp), sum(v)/nd, sqrt(sum((v - sum(v)/nd)**2)/(nd - 1)), quantile_lin(v, tail), &
      quantile_lin(v, 1.0_dp - tail), dot_product(r%grid_weights, r%grid(:, g)), qs(2), qs(1), qs(3)]
end do
r%draws = samples
r%group_labels = labels
r%group_of = codes
r%confidence = conf
r%nodes = size(r%grid_weights)
r%effective_grid_nodes = 1.0_dp/dot_product(r%grid_weights, r%grid_weights)
r%maximum_grid_weight = maxval(r%grid_weights)
end function pool_gaussian_means

! ======================================================================== wild bootstrap

function bootstrap_weighted_means(residuals, weights, calendar, bandwidth, scale, contrasts, draws, seed, batch_size, &
   return_residuals, return_covariances, normals) result(r)
! bootstrap_weighted_means: residuals (T x N, NaN = missing), nonnegative weights respecting the
! missing cells, a strictly increasing calendar; contrasts (C x N, default the identity)
real(dp), intent(in) :: residuals(:, :), weights(:, :), calendar(:)
real(dp), intent(in), optional :: bandwidth, scale(:), contrasts(:, :), normals(:)
integer, intent(in), optional :: draws, seed, batch_size
logical, intent(in), optional :: return_residuals, return_covariances
type(wild_bootstrap_t) :: r
logical, allocatable :: valid(:, :)
real(dp), allocatable :: x0(:, :), masses(:), scales(:), c(:, :), kernel(:, :), root(:, :), centre(:), innov(:, :), &
   h(:, :), correction(:), scores(:, :), cov(:, :), mult(:, :), idraw(:, :), shift(:), sdraw(:, :), target(:, :), &
   weighted(:, :)
integer, allocatable :: counts(:)
real(dp) :: bw
integer :: t, n, nc, nd, sd, bs, start, stop, b, j
logical :: rr, rc, ok
bw = 6.0_dp; if (present(bandwidth)) bw = bandwidth
nd = 1000; if (present(draws)) nd = draws
sd = 0; if (present(seed)) sd = seed
bs = 32; if (present(batch_size)) bs = batch_size
rr = .false.; if (present(return_residuals)) rr = return_residuals
rc = .false.; if (present(return_covariances)) rc = return_covariances
t = size(residuals, 1)
n = size(residuals, 2)
if (min(t, n) == 0 .or. any(shape(weights) /= [t, n]) .or. any(.not. is_finite(residuals) .and. .not. is_nan(residuals)) &
   .or. any(.not. is_finite(weights)) .or. any(weights < 0.0_dp)) &
   call fl_error('residuals and finite nonnegative weights must share a panel shape')
valid = is_finite(residuals)
counts = count(valid, dim=1)
masses = sum(weights, dim=1)
if (any(counts < 3) .or. any(masses <= 0.0_dp) .or. any(count(weights /= 0.0_dp, dim=1) < 2) .or. &
   any(weights /= 0.0_dp .and. .not. valid)) call fl_error('weights must respect missing cells and sufficient observed support')
if (any(matmul(transpose(merge(1, 0, valid)), merge(1, 0, valid)) < 3)) &
   call fl_error('insufficient overlapping observations for joint resampling')
allocate (scales(n))
scales = 1.0_dp
if (present(scale)) then
   if (size(scale) == 1) then
      scales = scale(1)
   else
      scales = scale
   end if
end if
if (size(scales) /= n .or. any(.not. is_finite(scales)) .or. any(scales <= 0.0_dp)) &
   call fl_error('scale must be positive and finite for every asset')
if (present(contrasts)) then
   c = contrasts
else
   c = eye(n)
end if
if (size(c, 2) /= n .or. size(c, 1) == 0 .or. any(.not. is_finite(c))) &
   call fl_error('contrasts must be a finite matrix with one column per asset')
nc = size(c, 1)
if (nd < 100) call fl_error('draws must be an integer at least 100')
if (bs < 1) call fl_error('batch_size must be an integer at least 1')
kernel = bartlett_kernel(calendar, bw)
if (size(kernel, 1) /= t) call fl_error('calendar must match residual rows')
allocate (root(t, t))
call cholesky_factor(kernel, root, ok)
if (.not. ok) call fl_error('the Bartlett kernel of the calendar is not positive definite')
x0 = merge(residuals, 0.0_dp, valid)
centre = sum(weights*x0, dim=1)/masses
innov = merge(x0 - spread(centre, 1, t), 0.0_dp, valid)
h = weights*spread(scales, 1, t)
correction = sqrt(real(counts, dp)/(counts - 1))
scores = h*innov*spread(correction, 1, t)
cov = score_covariance(scores, kernel)
r%covariance = matmul(c, matmul(cov, transpose(c)))
r%covariance = 0.5_dp*(r%covariance + transpose(r%covariance))
allocate (r%errors(nd, nc), r%standard_errors(nd, nc))
if (rr) allocate (r%residual_draws(nd, t, n))
if (rc) allocate (r%covariance_draws(nd, nc, nc))
call init_streams(sd, nd*t, normals)
do start = 1, nd, bs
   stop = min(start + bs - 1, nd)
   mult = matmul(next_normals(stop - start + 1, t), transpose(root))
   do b = 1, stop - start + 1
      idraw = innov*spread(mult(b, :), 2, n)
      if (rr) r%residual_draws(start + b - 1, :, :) = merge(spread(centre, 1, t) + idraw, nan(), valid)
      shift = sum(weights*idraw, dim=1)/masses
      r%errors(start + b - 1, :) = matmul(c, shift*masses*scales)
      sdraw = h*(idraw - spread(shift, 1, t))*spread(correction, 1, t)
      target = matmul(sdraw, transpose(c))
      weighted = matmul(kernel, target)
      do j = 1, nc
         r%standard_errors(start + b - 1, j) = sqrt(max(sum(target(:, j)*weighted(:, j)), 0.0_dp))
      end do
      if (rc) then
         r%covariance_draws(start + b - 1, :, :) = matmul(transpose(target), weighted)
         r%covariance_draws(start + b - 1, :, :) = 0.5_dp*(r%covariance_draws(start + b - 1, :, :) + &
            transpose(r%covariance_draws(start + b - 1, :, :)))
      end if
   end do
end do
r%estimate = matmul(c, centre*masses*scales)
r%bandwidth = bw
r%draws = nd
r%seed = sd
end function bootstrap_weighted_means

end module fl_pooling
