! the prior-layer functions (fl_priors, fl_wls) against factorlasso.priors and inference._wls
! (python/ref_priors.py)
program test_priors
use fl_kinds, only: dp, nan
use fl_testing, only: ref, check, check_true, report
use fl_priors
use fl_wls
implicit none
real(dp), allocatable :: x(:, :), y(:, :), e(:, :), sg(:, :), sl(:, :), ts(:, :), en(:, :), no(:, :), &
   pw(:, :), groups(:, :), b(:, :), r2(:, :), p(:, :), lo(:, :), up(:, :), bud(:, :), loo(:, :), g1(:, :), &
   g2(:, :), sv(:), slv(:), raw(:, :), eff(:, :), signs(:, :), manual(:, :), budget(:, :), recs(:, :)
logical, allocatable :: excl(:, :), ok(:)
integer, allocatable :: srcs(:, :), effsel(:, :), status(:), others(:), sel(:, :)
real(dp), allocatable :: vifs(:)
type(sign_stats_t) :: d
type(wls_hac_t) :: st
type(bound_record_t), allocatable :: rec(:)
character(len=12) :: ves(2) = [character(len=12) :: 'independent', 'date']
character(len=24) :: tag
integer :: iv, k, n, m

x = ref('priors/x')
y = ref('priors/y')
n = size(y, 2)
m = size(x, 2)

! pooled and per-response sign statistics, both variance estimators, with and without a span
do iv = 1, 2
   do k = 1, 2
      if (k == 1) then
         tag = trim(ves(iv))//'_none'
         d = pooled_sign_statistics(x, y(:, 1:3), variance_estimator=trim(ves(iv)))
         call compute_sign_matrix_per_response(x, y, sg, sl, ts, en, no, 0.75_dp, &
            variance_estimator=trim(ves(iv)))
      else
         tag = trim(ves(iv))//'_30'
         d = pooled_sign_statistics(x, y(:, 1:3), 30.0_dp, trim(ves(iv)))
         call compute_sign_matrix_per_response(x, y, sg, sl, ts, en, no, 0.75_dp, 30.0_dp, trim(ves(iv)))
      end if
      call check('pooled '//trim(tag), reshape([d%slopes, d%t_stats, d%standard_errors, d%effective_n, &
         d%n_obs, d%weight_mass], [m, 6]), transpose(ref('priors/pooled_'//trim(tag))), 1.0e-12_dp)
      call check('matrix '//trim(tag), reshape([sg, sl, ts, en, no], [n, m*5], order=[1, 2]), &
         stack_rows(ref('priors/matrix_'//trim(tag)), n), 1.0e-12_dp)
   end do
end do
allocate (sv(m), slv(m))
call compute_sign_vector(x, y(:, [1, 4]), sv, slv, d, 1.0_dp, clusters=[2, 1, 2, 3], &
   master_constraints=[nan(), -1.0_dp, nan(), nan()], master_present=[.false., .true., .false., .true.])
call check('sign vector with factor clusters and master constraints', reshape([sv, slv, d%t_stats], &
   [m, 3]), transpose(ref('priors/vector_clusters')), 1.0e-12_dp)

! adaptive weights
sg = ref('priors/adaptive_signs')
call compute_sign_matrix_per_response(x, y, sg, sl, ts, en, no, 0.75_dp)
pw = adaptive_penalty_weights(sl, sg, 1.5_dp, 0.05_dp)
groups = ref('priors/groups')
call check('adaptive cell weights', pw, ref('priors/adaptive_cells'), 1.0e-12_dp)
e = ref('priors/adaptive_rows')
call check('adaptive row weights', aggregate_to_row_weights(pw, sg), e(1, :), 1.0e-12_dp)
call check('adaptive block weights', aggregate_to_block_weights(pw, sg, groups), &
   ref('priors/adaptive_blocks'), 1.0e-12_dp)

! OLS priors
allocate (excl(n, m))
excl = .false.
excl(2, 1) = .true.
call compute_ols_prior(x, y, b, r2, p, min_periods=5, excluded_mask=excl)
call check('ols prior, no span', vstack([b, r2, p], n, 3), ref('priors/ols_none'), 1.0e-12_dp)
call compute_ols_prior(x, y, b, r2, p, 25.0_dp, 5, excl)
call check('ols prior, span 25', vstack([b, r2, p], n, 3), ref('priors/ols_25'), 1.0e-12_dp)
call compute_ols_prior(x, y, b, r2, p, 1.0_dp, 5, excl)
call check('ols prior, span 1', vstack([b, r2, p], n, 3), ref('priors/ols_1'), 1.0e-12_dp)
e = ref('priors/joint')
call check('joint ols prior', [compute_joint_ols_prior(x(:, [1, 3]), y(:, 4)), &
   compute_joint_ols_prior(x(:, [1, 3]), y(:, 4), 20.0_dp)], [e(1, :), e(2, :)], 1.0e-12_dp)
e = ref('priors/incompat_in')
call check('incompatible priors', vstack([zero_incompatible_priors(e(n + 1:, :), .false., e(1:n, :)), &
   zero_incompatible_priors(e(n + 1:, :), .true.)], n, 2), ref('priors/incompat'), 0.0_dp)

! named sets and VIF
e = ref('priors/vif')
call check('weighted max VIF', [weighted_max_vif(x(:, [1, 4]), y(:, 1)), &
   weighted_max_vif(x(:, [1, 2]), y(:, 3), 15.0_dp), weighted_max_vif(x(:, [1, 3, 4]), y(:, 2))], &
   e(1, :), 1.0e-11_dp)
allocate (sel(n, 2))
sel = 0
sel(1, :) = [1, 4]
sel(2, 1) = 2
sel(4, :) = [3, 2]
call resolve_named_sets(sel, x, y, effsel, status, vifs, min_periods=3, threshold=1.5_dp)
e = ref('priors/named')
call check('named sets', reshape([real(count(effsel > 0, dim=2), dp), real(status, dp), vifs], [n, 3]), &
   e, 1.0e-11_dp)

! budgets
call leave_one_out_budgets(ref('priors/loo_in'), [1, 1, 2, 1, 2], loo, ok)
call check('leave-one-out budgets', loo, ref('priors/loo'), 1.0e-14_dp)
e = ref('priors/loo_ok')
call check_true('leave-one-out cluster status', all(ok .eqv. e(1, :) > 0.5_dp))
call resolve_budgets(n, m, bud, srcs, ref('priors/budgets_declared'), loo)
call check('resolved budgets', vstack([bud, real(srcs, dp)], n, 2), ref('priors/budgets'), 1.0e-14_dp)

! WLS with HAC standard errors
st = compute_wls_hac_statistics(x(:, 1:2), y(:, 1), sign_observation_weights(size(x, 1), 40.0_dp), 3, 3, &
   return_covariance=.true., return_influence=.true.)
call check('wls coefficients and HAC errors', [st%coefficients, st%standard_error], &
   col(transpose(ref('priors/wls_coef'))), 1.0e-11_dp)
call check('wls covariance', st%covariance, ref('priors/wls_cov'), 1.0e-11_dp, 1.0e-16_dp)
call check('wls influence', st%influence, ref('priors/wls_influence'), 1.0e-10_dp, 1.0e-14_dp)
e = ref('priors/wls_scalars')
call check('wls observations, effective n, gaps, condition', [real(st%observations, dp), st%effective_n, &
   real(st%calendar_gaps, dp), st%condition_number], e(1, :), 1.0e-10_dp)
st = compute_wls_hac_statistics(x(:, [2, 4]), y(:, 5), fit_intercept=.false.)
call check('wls without intercept', [st%coefficients, st%standard_error], &
   col(transpose(ref('priors/wls_nointercept'))), 1.0e-11_dp)

! competitor geometry and expert bounds
call competitor_geometry(x, y(:, 2), [1, 3], others, g1, g2, 30.0_dp, 3)
call check('competitor geometry', vstack([g1, g2], size(g1, 1), 2), ref('priors/geometry'), 1.0e-11_dp)
raw = ref('priors/bounds_raw')
eff = ref('priors/bounds_eff')
signs = ref('priors/bounds_signs')
manual = ref('priors/bounds_manual')
budget = ref('priors/bounds_budget')
sel = 0
sel(1, 1) = 1
sel(2, :) = [1, 3]
sel(3, 1) = 4
sel(4, 1) = 1
sel(5, 1) = 2
call compute_expert_prior_bounds(x, y, sel, raw, eff, lo, up, rec, n_std=1.5_dp, hac_lags=2, min_periods=5, &
   manual_prior=manual, budget=budget, signs=signs)
call check('expert lower bounds', lo, ref('priors/bounds_lower'), 1.0e-11_dp)
call check('expert upper bounds', up, ref('priors/bounds_upper'), 1.0e-11_dp)
allocate (recs(size(rec), 5))
do k = 1, size(rec)
   recs(k, :) = [rec(k)%reference_beta, rec(k)%se_hac, rec(k)%floor, rec(k)%slack, rec(k)%implied_budget]
end do
call check('expert bound records', recs, ref('priors/bounds_records'), 1.0e-10_dp)
call check_true('expert bound statuses', rec(1)%status == 'imposed' .and. rec(2)%status == 'imposed' .and. &
   rec(3)%status == 'imposed' .and. rec(4)%status == 'zero_floor' .and. &
   rec(5)%status == 'undefined_or_zero_OLS_prior' .and. rec(6)%status == 'manual_prior_remains_soft')
call report('test_priors')

contains

function col(a) result(v)
! column-major flattening of the transpose: the row-major order of the Python array
real(dp), intent(in) :: a(:, :)
real(dp), allocatable :: v(:)
v = reshape(a, [size(a)])
end function col

function stack_rows(a, nr) result(s)
! a (k*nr x m) stacked blocks -> (nr x k*m) with block j in columns (j-1)*m+1 : j*m
real(dp), intent(in) :: a(:, :)
integer, intent(in) :: nr
real(dp), allocatable :: s(:, :)
integer :: j, kb, mm
mm = size(a, 2)
kb = size(a, 1)/nr
allocate (s(nr, kb*mm))
do j = 1, kb
   s(:, (j - 1)*mm + 1:j*mm) = a((j - 1)*nr + 1:j*nr, :)
end do
end function stack_rows

function vstack(flat, nr, kb) result(s)
! the column-major concatenation [a1, ..., a_kb] of kb equally shaped (nr x m) blocks, stacked
! vertically as numpy.vstack does
real(dp), intent(in) :: flat(:)
integer, intent(in) :: nr, kb
real(dp), allocatable :: s(:, :)
integer :: j, mm, blk
mm = size(flat)/(nr*kb)
allocate (s(nr*kb, mm))
blk = nr*mm
do j = 1, kb
   s((j - 1)*nr + 1:j*nr, :) = reshape(flat((j - 1)*blk + 1:j*blk), [nr, mm])
end do
end function vstack

end program test_priors
