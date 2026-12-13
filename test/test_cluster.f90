! Response clustering (fl_cluster) against factorlasso and scipy.cluster.hierarchy
! (data/cluster, python/ref_cluster.py): dependence matrices, PC1 removal, the linkages of all
! seven methods under three distance transforms, and their flat clusters by distance and maxclust.
program test_cluster
use fl_kinds, only: dp
use fl_testing, only: ref, check, check_true, report
use fl_cluster
implicit none
real(dp), allocatable :: a(:, :), corr(:, :), dist(:, :), zs(:, :), ls(:, :), z(:, :), e(:, :), tmp(:, :), row(:)
integer, allocatable :: labels(:)
type(pc1_result_t) :: r
character(len=8), parameter :: methods(7) = [character(len=8) :: 'single', 'complete', 'average', 'weighted', &
   'centroid', 'median', 'ward']
real(dp), parameter :: fracs(3) = [0.3_dp, 0.5_dp, 0.8_dp]
real(dp) :: cutoff
integer :: n, k, it, im, i, j, nbad_z, nbad_l
a = ref('cluster/a')
n = size(a, 2)
call check('pandas average ranks', average_ranks(a), ref('cluster/ranks'), 1.0e-15_dp)
call check('Pearson pairwise-complete correlation', compute_dependence_matrix(a), ref('cluster/pearson'), 1.0e-13_dp)
call check('Spearman correlation', compute_dependence_matrix(a, DEP_SPEARMAN), ref('cluster/spearman'), 1.0e-13_dp)
call check('EWMA correlation', compute_dependence_matrix(a, span=20.0_dp), ref('cluster/ewm'), 1.0e-13_dp)
call check('EWMA Spearman correlation', compute_dependence_matrix(a, DEP_SPEARMAN, span=30.0_dp), &
   ref('cluster/spearman_ewm'), 1.0e-13_dp)
call check('Gerber matrix', compute_dependence_matrix(a, DEP_GERBER, gerber_threshold=0.4_dp), ref('cluster/gerber'), &
   1.0e-13_dp, 1.0e-14_dp)
call check('EWMA Gerber matrix', compute_dependence_matrix(a, DEP_GERBER, span=25.0_dp), ref('cluster/gerber_span'), &
   1.0e-13_dp, 1.0e-14_dp)
corr = compute_dependence_matrix(a)
r = remove_first_principal_component(corr)
call check('PC1-removed correlation', r%correlation, ref('cluster/pc1'), 1.0e-11_dp, 1.0e-13_dp)
tmp = ref('cluster/pc1_misc')
call check('PC1 removal summaries', [r%removed_eigenvalue, r%removed_variance_share, r%minimum_residual_variance, &
   r%eigengap, real(r%missing_offdiagonal_pairs, dp)], tmp(1, :), 1.0e-12_dp)
call check('one-minus-rho distance', corr_to_distance(corr), ref('cluster/dist'), 1.0e-15_dp)

zs = ref('cluster/linkages')
ls = ref('cluster/labels')
nbad_z = 0
nbad_l = 0
k = 0
do it = 1, 3
   dist = corr_to_distance(corr, it)
   do im = 1, 7
      k = k + 1
      z = linkage(dist, trim(methods(im)))
      row = reshape(transpose(z), [size(z)])
      if (any(abs(row - zs(k, :)) > 1.0e-12_dp*max(1.0_dp, abs(zs(k, :))))) then
         nbad_z = nbad_z + 1
         write (*, '(a, i0, 1x, a)') '  linkage mismatch: transform ', it, trim(methods(im))
      end if
      e = reshape(ls(k, :), [n, 3 + n])
      do i = 1, 3
         labels = fcluster_distance(z, fracs(i)*maxval(dist))
         if (any(labels /= nint(e(:, i)))) nbad_l = nbad_l + 1
      end do
      do j = 1, n
         labels = fcluster_maxclust(z, j)
         if (any(labels /= nint(e(:, 3 + j)))) then
            nbad_l = nbad_l + 1
            write (*, '(a, i0, 1x, a, a, i0)') '  maxclust mismatch: transform ', it, trim(methods(im)), ' k=', j
         end if
      end do
   end do
end do
call check_true('linkages of 7 methods x 3 transforms match scipy', nbad_z == 0)
call check_true('fcluster distance / maxclust labels match scipy (273 cuts)', nbad_l == 0)

e = ref('cluster/clusters')
do k = 1, 5
   select case (k)
   case (1)
      call compute_clusters_from_corr_matrix(corr, labels, z, cutoff)
   case (2)
      call compute_clusters_from_corr_matrix(corr, labels, z, cutoff, cutoff_fraction=0.7_dp, linkage_method='average')
   case (3)
      call compute_clusters_from_corr_matrix(corr, labels, z, cutoff, n_clusters=3)
   case (4)
      call compute_clusters_from_corr_matrix(corr, labels, z, cutoff, linkage_method='complete', &
         distance_transform=DT_CHORD, n_clusters=4)
   case (5)
      call compute_clusters_from_corr_matrix(r%correlation, labels, z, cutoff)
   end select
   call check('clusters from correlation case '//achar(48 + k), [real(labels, dp), cutoff], e(k, :), 1.0e-12_dp)
end do
call report('test_cluster')
end program test_cluster
