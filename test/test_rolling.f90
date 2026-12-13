! Rolling partitions, co-association, stability statistics and stability-pooled scores
! (fl_cluster_rolling) against factorlasso (data/rolling, python/ref_rolling.py).
program test_rolling
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_estimator, only: lasso_model_t, HIERARCHICAL_CLUSTER_GROUP_LASSO, DEP_SPEARMAN, CT_REMOVE_PC1
use fl_cluster_rolling
implicit none
real(dp), allocatable :: y(:, :), tmp(:, :), est_days(:), anchors(:), sig(:, :), sig_days(:), e(:, :)
integer, allocatable :: rows(:), months(:)
logical, allocatable :: flags(:), elig(:, :)
type(lasso_model_t) :: m
type(rolling_clusters_t) :: r, base
type(stability_t) :: s
character(len=16), parameter :: pools(3) = [character(len=16) :: 'none', 'cluster_variance', 'asset_variance']
integer :: k, nd
y = ref('rolling/y')
tmp = ref('rolling/date_rows'); rows = nint(tmp(1, :))
tmp = ref('rolling/est_days'); est_days = tmp(1, :)
tmp = ref('rolling/anchors'); anchors = tmp(1, :)
nd = size(rows)
flags = recluster_schedule(est_days, anchors)
tmp = ref('rolling/recluster')
call check_true('recluster schedule (QE anchors)', all(flags .eqv. (tmp(1, :) > 0.5_dp)))
allocate (elig(nd, size(y, 2)))
elig = .true.
elig(5:7, 2) = .false.

m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO)
base = compute_rolling_smoothed_clusters(y, rows, m)
call compare('none', base)
m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, has_span=.true., span=20.0_dp, &
   cluster_smoother_type=SMOOTHER_HOLD)
r = compute_rolling_smoothed_clusters(y, rows, m, recluster=flags)
call compare('hold', r)
m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, dependence_measure=DEP_SPEARMAN, &
   cluster_smoother_type=SMOOTHER_PARTITION_BONUS, smoother_delta=0.1_dp, linkage_method='average', cutoff_fraction=0.6_dp)
r = compute_rolling_smoothed_clusters(y, rows, m)
call compare('bonus', r)
m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, has_cluster_correlation_span=.true., &
   cluster_correlation_span=40.0_dp, cluster_smoother_type=SMOOTHER_SIMILARITY_EWMA, smoother_lambda=0.6_dp, &
   cluster_correlation_transform=CT_REMOVE_PC1, has_n_clusters=.true., n_clusters=3)
r = compute_rolling_smoothed_clusters(y, rows, m, eligibility=elig)
call compare('ewma', r)
m = lasso_model_t(model_type=HIERARCHICAL_CLUSTER_GROUP_LASSO, warmup_period=15, &
   cluster_smoother_type=SMOOTHER_PARTITION_BONUS, smoother_delta=0.2_dp)
r = compute_rolling_smoothed_clusters(y, rows, m, eligibility=elig, recluster=flags)
call compare('bonus_sched', r)

! ------------------------------------------------------------------ co-association
call check('co-association window 3, min_history 2', compute_co_association_panel(base%clusters, window=3, &
   min_history=2), ref('rolling/co_window3'), 1.0e-14_dp)
call check('EWMA co-association (adjust)', compute_co_association_panel(base%clusters, span=3), ref('rolling/co_ewma'), &
   1.0e-13_dp)
call check('EWMA co-association (adjust=False)', compute_co_association_panel(base%clusters, span=3, adjust=.false.), &
   ref('rolling/co_ewma_noadj'), 1.0e-13_dp)

! ------------------------------------------------------------------ stability statistics
tmp = ref('rolling/months'); months = nint(tmp(1, :))
s = compute_cluster_stability_statistics(base%clusters, months, span_me=4, span_qe=2, min_history=3)
call check_true('stability frequency and span', s%frequency == 'ME' .and. s%span == 4)
call check('stability asset weights w_i', s%w_i, ref('rolling/stab_wi'), 1.0e-13_dp)
tmp = ref('rolling/stab_cluster_ids')
call check_true('stability cluster ids', all(s%cluster_ids == nint(tmp(1, :))))
call check('stability cluster weights w_g', s%w_g, ref('rolling/stab_wg'), 1.0e-13_dp)
call check('stability coverage', s%coverage, ref('rolling/stab_coverage'), 1.0e-14_dp)
tmp = ref('rolling/stab_boundary')
call check('stability boundary statistics', boundary_statistics(s, real(base%clusters, dp)), tmp(1, :), 1.0e-13_dp)
call check('size vs weight correlation', size_vs_w_correlation(s), ref('rolling/stab_size'), 1.0e-12_dp)
call check('within-cluster weight dispersion', within_cluster_asset_w_dispersion(s), ref('rolling/stab_disp'), 1.0e-12_dp)

! ------------------------------------------------------------------ stability-pooled scores
sig = ref('rolling/signal')
tmp = ref('rolling/signal_days'); sig_days = tmp(1, :)
do k = 1, 3
   e = ref('rolling/score_'//trim(pools(k)))
   call check('stability-pooled score '//trim(pools(k)), score_with_stability_pooled_clusters(sig, sig_days, est_days, &
      base%clusters, s%w_i, est_days, 2, k - 1), e, 1.0e-12_dp, 1.0e-14_dp)
end do
call check('global panel score', score_with_stability_pooled_clusters(sig, sig_days, [real(dp) ::], &
   reshape([integer ::], [0, size(sig, 2)])), ref('rolling/score_global'), 1.0e-12_dp, 1.0e-14_dp)
call report('test_rolling')
contains
subroutine compare(name, rr)
character(len=*), intent(in) :: name
type(rolling_clusters_t), intent(in) :: rr
real(dp), allocatable :: t1(:, :)
t1 = ref('rolling/'//name//'_clusters')
call check_true(name//' rolling partitions', all(rr%clusters == nint(t1)))
t1 = ref('rolling/'//name//'_cutoffs')
call check(name//' rolling cutoffs', rr%cutoffs, t1(1, :), 1.0e-12_dp)
call check(name//' last linkage', rr%linkages(size(rr%linkages))%z, ref('rolling/'//name//'_linkage_last'), 1.0e-12_dp, &
   1.0e-14_dp)
call check(name//' co-association', rr%co_association, ref('rolling/'//name//'_co'), 1.0e-14_dp)
end subroutine compare
end program test_rolling
