! pool_gaussian_means and bootstrap_weighted_means (fl_pooling) against factorlasso
! (data/pooling, python/ref_pooling.py). The numpy random streams and eigh covariance root are
! supplied, so the draws are replayed exactly: the deterministic quadrature agrees to rounding,
! the simulated summaries to the rounding of the grid (the mixture-quantile axes come from brentq
! at xtol 1e-13 relative).
program test_pooling
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_pooling
implicit none
real(dp), allocatable :: mean(:), cov(:, :), root(:, :), tmp(:, :), u(:, :), z(:, :), e(:, :), x(:, :), q(:, :), &
   calendar(:), contrasts(:, :)
integer, allocatable :: groups(:)
type(pooling_result_t) :: r
type(wild_bootstrap_t) :: b
character(len=1) :: k1
integer :: k, draws(2), seeds(2), orders(2)
tmp = ref('pooling/mean'); mean = tmp(1, :)
cov = ref('pooling/cov')
tmp = ref('pooling/groups'); groups = nint(tmp(1, :))
root = ref('pooling/root')
draws = [4000, 3000]
seeds = [3, 5]
orders = [10, 8]
do k = 1, 2
   write (k1, '(i1)') k - 1
   u = ref('pooling/pool'//k1//'_uniforms')
   z = ref('pooling/pool'//k1//'_normals')
   if (k == 1) then
      r = pool_gaussian_means(mean, cov, groups, [0.2_dp], [0.1_dp, 0.05_dp, 0.2_dp], quadrature_order=orders(k), &
         draws=draws(k), confidence=0.9_dp, seed=seeds(k), adapt_quadrature=.true., uniforms=u(1, :), normals=z(1, :), &
         noise_root=root)
   else
      r = pool_gaussian_means(mean, cov, groups, [0.2_dp], [0.1_dp, 0.05_dp, 0.2_dp], [0.1_dp, 0.0_dp, -0.05_dp], &
         quadrature_order=orders(k), draws=draws(k), confidence=0.9_dp, seed=seeds(k), adapt_quadrature=.false., &
         uniforms=u(1, :), normals=z(1, :), noise_root=root)
   end if
   e = ref('pooling/pool'//k1//'_grid')
   call check('pooling '//k1//' dispersion grid', r%grid, e(:, 1:3), 1.0e-11_dp)
   call check('pooling '//k1//' grid posterior weights', r%grid_weights, e(:, 4), 1.0e-9_dp, 1.0e-15_dp)
   tmp = ref('pooling/pool'//k1//'_diag')
   call check('pooling '//k1//' evidence and grid summaries', [r%log_evidence, r%effective_grid_nodes, &
      r%maximum_grid_weight, real(r%nodes, dp)], tmp(1, :), 1.0e-9_dp)
   call check('pooling '//k1//' first draws', r%draws(1:5, :), ref('pooling/pool'//k1//'_draws_head'), 1.0e-9_dp, &
      1.0e-12_dp)
   call check('pooling '//k1//' asset estimates', r%estimates, ref('pooling/pool'//k1//'_estimates'), 1.0e-9_dp, &
      1.0e-12_dp)
   call check('pooling '//k1//' posterior covariance', r%covariance, ref('pooling/pool'//k1//'_covariance'), 1.0e-8_dp, &
      1.0e-13_dp)
   call check('pooling '//k1//' group summaries', r%groups, ref('pooling/pool'//k1//'_groups'), 1.0e-9_dp, 1.0e-12_dp)
end do

! ------------------------------------------------------------------ wild bootstrap
x = ref('pooling/boot_x')
q = ref('pooling/boot_q')
tmp = ref('pooling/boot_calendar'); calendar = tmp(1, :)
z = ref('pooling/boot_normals')
contrasts = reshape([1.0_dp, 0.5_dp, -1.0_dp, 0.25_dp, 0.0_dp, 0.25_dp], [2, 3])
b = bootstrap_weighted_means(x, q, calendar, 5.0_dp, [1.0_dp, 2.0_dp, 0.5_dp], contrasts, 150, 9, 32, .true., .true., &
   normals=z(1, :))
tmp = ref('pooling/boot_estimate')
call check('wild bootstrap estimate', b%estimate, tmp(1, :), 1.0e-13_dp)
call check('wild bootstrap covariance', b%covariance, ref('pooling/boot_covariance'), 1.0e-12_dp)
call check('wild bootstrap errors', b%errors, ref('pooling/boot_errors'), 1.0e-11_dp, 1.0e-15_dp)
call check('wild bootstrap standard errors', b%standard_errors, ref('pooling/boot_se'), 1.0e-11_dp)
call check('wild bootstrap residual draw', b%residual_draws(8, :, :), ref('pooling/boot_resid7'), 1.0e-13_dp)
call check('wild bootstrap covariance draw', b%covariance_draws(12, :, :), ref('pooling/boot_cov11'), 1.0e-11_dp, &
   1.0e-18_dp)
b = bootstrap_weighted_means(x, q, calendar, 5.0_dp, [1.0_dp], draws=400, seed=1)
call check_true('wild bootstrap own draws: errors centred within 4 Monte Carlo SE', &
   all(abs(sum(b%errors, dim=1)/400) <= 4.0_dp*sqrt([(b%covariance(k, k), k=1, 3)]/400)))
call report('test_pooling')
end program test_pooling
