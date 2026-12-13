! Fortran translation of factorlasso by Artur Sepp, MIT License.
! linear_model/_estimator.py (LassoModel) with _preparation.py, _dispatch.py, _state.py,
! _restrictions.py, _exclusions.py and _settings.py. A fit prepares the loading restrictions in
! the documented precedence order:
!   1. automatic signs from univariate slopes (pooled within the clusters of the group modes);
!   2. auto_sign_excluded_factors removes columns from the automatic layer only;
!   3. explicit factors_beta_loading_signs cells win over the automatic layer, and factor
!      exclusions are hard zeros above both;
!   4. an OLS prior (factor_for_prior named sets, VIF demotion), overlaid by explicit
!      factors_beta_prior cells;
!   5. a nonzero prior overrides a conflicting automatically detected sign;
!   6. priors incompatible with the signs are zeroed; expert floors / caps (HAC n_std, declared
!      or cluster-mean exposure budgets) and the floor-centred penalty;
!   7. adaptive penalty weights from the detected slopes (cells, rows, cluster x factor blocks),
! then dispatches to the solver of the mode and installs the fitted state.
! Supported modes: LASSO, UNILASSO, GROUP_LASSO, COOPERATIVE_GROUP_LASSO, RIDGE, and the cluster
! modes HCGL / FCGL / COOPERATIVE_CLUSTER_GROUP_LASSO, whose response partition is discovered from
! the response dependence (fl_cluster) or, for HCGL / FCGL, supplied as external_clusters. The automatic sign rule is
! 'single_factor_sign_guided' (the default) or 'multi_factor_sign_guided' (the ragged pooled
! conditional gate of fl_sign_gates; the adaptive penalty still uses the single-factor layer).
! Panels are arrays: x (T x M factors) and y (T x N responses) with NaN for missing values;
! labels (group_data, clusters) are integer arrays aligned with the response columns; factor sets
! are index arrays.
module fl_estimator
use fl_kinds, only: dp, nan, is_nan, is_finite, fl_error, fl_warn
use fl_solver_common, only: lasso_result_t, compute_solver_weights, validate_span
use fl_solvers
use fl_ewm, only: get_x_y_np, set_group_loadings, unique_in_order
use fl_priors
use fl_sign_gates, only: sign_gate_result_t, compute_ragged_pooled_sign_gate
use fl_cluster, only: DEP_PEARSON, DEP_SPEARMAN, DEP_GERBER, DT_ONE_MINUS_RHO, DT_CHORD, DT_ARCCOS, CT_NONE, &
   CT_REMOVE_PC1, prepared_response_dependence, apply_cluster_correlation_transform, &
   compute_clusters_from_corr_matrix, linkage_method_valid
implicit none
private
public :: lasso_model_t, contribution_t, fit, fit_reg_lambda_path, predict, score, economic_intercept, &
   LASSO, UNILASSO, GROUP_LASSO, HIERARCHICAL_CLUSTER_GROUP_LASSO, FACTOR_CLUSTER_GROUP_LASSO, &
   COOPERATIVE_GROUP_LASSO, COOPERATIVE_CLUSTER_GROUP_LASSO, RIDGE, model_type_name, DEP_PEARSON, DEP_SPEARMAN, &
   DEP_GERBER, DT_ONE_MINUS_RHO, DT_CHORD, DT_ARCCOS, CT_NONE, CT_REMOVE_PC1

! LassoModelType
integer, parameter :: LASSO = 1, UNILASSO = 2, GROUP_LASSO = 3, HIERARCHICAL_CLUSTER_GROUP_LASSO = 4, &
   FACTOR_CLUSTER_GROUP_LASSO = 5, COOPERATIVE_GROUP_LASSO = 6, COOPERATIVE_CLUSTER_GROUP_LASSO = 7, &
   RIDGE = 8

type :: contribution_t
   ! one row of prior_bound_contributions_: the budget contribution of a competitor factor to the
   ! slack of a named factor's floor (indices of response, named factor and competitor)
   integer :: response = 0, named_factor = 0, competitor = 0, budget_source = 0
   real(dp) :: prior = 0.0_dp, se_hac = 0.0_dp, gamma = 0.0_dp, sign = 0.0_dp, budget = 0.0_dp, &
      contribution = 0.0_dp, slack = 0.0_dp, implied_one_se_budget = 0.0_dp, floor = 0.0_dp, &
      direction = 0.0_dp
   logical :: binding = .false.
   character(len=40) :: bound_status = ''
end type contribution_t

type :: lasso_model_t
   ! ---- settings (Python defaults; has_* = .false. stands for None)
   integer :: model_type = LASSO
   real(dp) :: reg_lambda = 1.0e-5_dp
   logical :: has_span = .false.
   real(dp) :: span = 0.0_dp
   logical :: demean = .true.
   ! response clustering (the cluster modes)
   real(dp) :: cutoff_fraction = 0.5_dp
   character(len=16) :: linkage_method = 'ward'
   integer :: distance_transform = DT_ONE_MINUS_RHO
   integer :: cluster_correlation_transform = CT_NONE
   integer :: dependence_measure = DEP_PEARSON
   real(dp) :: gerber_threshold = 0.5_dp
   logical :: has_n_clusters = .false.
   integer :: n_clusters = 0
   logical :: has_cluster_correlation_span = .false.
   real(dp) :: cluster_correlation_span = 0.0_dp
   ! rolling partitions (fl_cluster_rolling): smoother SMOOTHER_NONE, SMOOTHER_HOLD,
   ! SMOOTHER_PARTITION_BONUS or SMOOTHER_SIMILARITY_EWMA
   integer :: cluster_smoother_type = 1
   real(dp) :: smoother_delta = 0.05_dp
   real(dp) :: smoother_lambda = 0.7_dp
   integer :: warmup_period = 12              ! negative = None
   logical :: nonneg = .false.
   real(dp) :: l1_weight = 0.0_dp
   character(len=16) :: group_penalty = 'normalized'
   character(len=16) :: loss_normalization = 'sample'
   logical :: unilasso_loo = .true.
   logical :: unilasso_non_negative = .true.
   integer, allocatable :: group_data(:)                    ! (N) user groups
   real(dp), allocatable :: factors_beta_loading_signs(:, :) ! (N, M), NaN = free
   real(dp), allocatable :: factors_beta_prior(:, :)         ! (N, M), NaN = none
   logical, allocatable :: excluded_factors(:, :)            ! (N, M) hard zeros
   ! automatic signs and adaptive weights
   logical :: auto_sign_constraints = .false.
   logical :: has_auto_sign_threshold_t = .true.
   real(dp) :: auto_sign_threshold_t = 0.75_dp
   logical :: auto_sign_adaptive_weights = .false.
   real(dp) :: auto_sign_adaptive_gamma = 1.0_dp
   real(dp) :: auto_sign_adaptive_floor = 1.0e-3_dp
   integer, allocatable :: auto_sign_excluded_factors(:)     ! factor indices
   logical :: has_auto_sign_ewma_span = .false.
   real(dp) :: auto_sign_ewma_span = 0.0_dp
   logical :: auto_sign_use_fit_span = .false.
   character(len=16) :: auto_sign_variance = 'independent'
   character(len=32) :: auto_sign_method = 'single_factor_sign_guided'
   character(len=8) :: auto_sign_on_unidentified = 'raise'
   ! OLS priors and expert bounds
   logical :: apply_ols_prior = .false.
   character(len=16) :: prior_selection_type = 'highest_r2'
   integer, allocatable :: factor_for_prior(:, :)            ! (N, K) factor indices, 0 = none
   integer :: max_named_factors = 2
   logical :: has_named_set_max_vif = .true.
   real(dp) :: named_set_max_vif = 2.5_dp
   logical :: has_expert_prior_bound_n_std = .false.
   real(dp) :: expert_prior_bound_n_std = 0.0_dp
   integer :: expert_prior_hac_lags = 0
   real(dp), allocatable :: expert_prior_exposure_budget(:, :)  ! (N, M), NaN = undeclared
   character(len=8) :: expert_prior_bound_centre = 'prior'
   character(len=8) :: expert_prior_bound_scope = 'all'
   character(len=16) :: expert_prior_budget_rule = 'n_std'
   ! ---- fitted attributes
   logical :: fitted = .false.
   real(dp), allocatable :: coef(:, :)            ! coef_ (N, M)
   real(dp), allocatable :: intercept(:)          ! intercept_: solver alpha on demeaned data
   real(dp), allocatable :: alpha_const(:)        ! alpha_const_: economic intercept
   type(lasso_result_t) :: estimation_result
   real(dp), allocatable :: valid_mask(:, :)
   logical :: has_effective_span = .false.
   real(dp) :: effective_span = 0.0_dp
   integer, allocatable :: clusters(:)            ! clusters_ (0 = dropped)
   real(dp), allocatable :: linkage(:, :)         ! linkage_ of a discovered partition
   logical :: has_cutoff = .false.
   real(dp) :: cutoff = 0.0_dp                    ! cutoff_ of a discovered partition
   logical :: has_effective_cluster_correlation_span = .false.
   real(dp) :: effective_cluster_correlation_span = 0.0_dp
   real(dp), allocatable :: loss_weight_mass(:), loss_denominator(:)
   integer :: n_loss_rows = 0
   real(dp), allocatable :: derived_signs(:, :)
   real(dp), allocatable :: nowcast_residuals(:, :)
   logical :: fit_demeaned = .false., nowcast_factors_complete = .false., &
      nowcast_final_response_complete = .false.
   ! preparation diagnostics
   logical :: has_effective_sign_span = .false.
   real(dp) :: effective_sign_span = 0.0_dp
   real(dp), allocatable :: detected_signs(:, :), sign_slopes(:, :), sign_t_stats(:, :), &
      sign_effective_n(:, :), sign_valid_counts(:, :), sign_penalty_weights(:, :), sign_block_weights(:, :), &
      adaptive_detected_signs(:, :), adaptive_sign_slopes(:, :)
   character(len=32) :: auto_sign_method_used = '', adaptive_sign_method = ''
   type(sign_gate_result_t) :: sign_group_diagnostics   ! the conditional gate (multi-factor rule)
   real(dp), allocatable :: ols_betas(:, :), ols_r2(:, :), ols_beta_prior(:, :), effective_beta_prior(:, :)
   integer, allocatable :: effective_factor_for_prior(:, :), named_set_status(:)
   real(dp), allocatable :: named_set_vif(:)
   real(dp), allocatable :: prior_lower_bounds(:, :), prior_upper_bounds(:, :)
   type(bound_record_t), allocatable :: prior_bound_diagnostics(:)
   type(contribution_t), allocatable :: prior_bound_contributions(:)
   real(dp), allocatable :: resolved_budgets(:, :), budget_first_pass_coef(:, :)
   integer, allocatable :: budget_sources(:, :)
   logical, allocatable :: budget_cluster_ok(:)
end type lasso_model_t

type :: prep_t
   ! _PreparedFit: the solver inputs of one fit (unallocated = None)
   integer, allocatable :: partition(:)
   real(dp), allocatable :: linkage(:, :)
   logical :: has_cutoff = .false.
   real(dp) :: cutoff = 0.0_dp
   logical :: is_lasso_mode = .false.
   real(dp), allocatable :: signs(:, :), prior(:, :), penalty_weights(:, :), row_weights(:), &
      col_weights(:, :), lower(:, :), upper(:, :)
end type prep_t

contains

function model_type_name(mt) result(s)
integer, intent(in) :: mt
character(len=:), allocatable :: s
select case (mt)
case (LASSO); s = 'LASSO'
case (UNILASSO); s = 'UNILASSO'
case (GROUP_LASSO); s = 'GROUP_LASSO'
case (HIERARCHICAL_CLUSTER_GROUP_LASSO); s = 'HIERARCHICAL_CLUSTER_GROUP_LASSO'
case (FACTOR_CLUSTER_GROUP_LASSO); s = 'FACTOR_CLUSTER_GROUP_LASSO'
case (COOPERATIVE_GROUP_LASSO); s = 'COOPERATIVE_GROUP_LASSO'
case (COOPERATIVE_CLUSTER_GROUP_LASSO); s = 'COOPERATIVE_CLUSTER_GROUP_LASSO'
case (RIDGE); s = 'RIDGE'
case default; s = 'UNKNOWN'
end select
end function model_type_name

! ---- the mode table (_MODE_SPECS)
logical function hard_constraints(mt)
integer, intent(in) :: mt
hard_constraints = any(mt == [LASSO, GROUP_LASSO, HIERARCHICAL_CLUSTER_GROUP_LASSO, FACTOR_CLUSTER_GROUP_LASSO])
end function hard_constraints

logical function single_response_lasso(mt)
integer, intent(in) :: mt
single_response_lasso = any(mt == [GROUP_LASSO, HIERARCHICAL_CLUSTER_GROUP_LASSO, FACTOR_CLUSTER_GROUP_LASSO])
end function single_response_lasso

logical function user_grouping(mt)
integer, intent(in) :: mt
user_grouping = mt == GROUP_LASSO .or. mt == COOPERATIVE_GROUP_LASSO
end function user_grouping

logical function discovered_grouping(mt)
integer, intent(in) :: mt
discovered_grouping = any(mt == [HIERARCHICAL_CLUSTER_GROUP_LASSO, FACTOR_CLUSTER_GROUP_LASSO, &
   COOPERATIVE_CLUSTER_GROUP_LASSO])
end function discovered_grouping

logical function expert_bounds_enabled(m)
type(lasso_model_t), intent(in) :: m
expert_bounds_enabled = m%has_expert_prior_bound_n_std .or. allocated(m%expert_prior_exposure_budget) .or. &
   m%expert_prior_budget_rule == 'cluster_mean'
end function expert_bounds_enabled

integer function min_prior_periods(m)
! max(3, warmup_period or 0)
type(lasso_model_t), intent(in) :: m
min_prior_periods = max(3, max(m%warmup_period, 0))
end function min_prior_periods

subroutine validate_fit_modes(m, n_y, n_x)
! validate_fit_modes, validate_sign_settings, validate_ols_prior_mode and the shapes of the inputs
type(lasso_model_t), intent(in) :: m
integer, intent(in) :: n_y, n_x
integer :: i
if (m%loss_normalization /= 'sample' .and. m%loss_normalization /= 'weight_sum') &
   call fl_error("loss_normalization must be 'sample' or 'weight_sum'")
if (m%model_type == UNILASSO .and. m%loss_normalization /= 'sample') call fl_error( &
   'UNILASSO uses its existing unweighted two-stage loss; loss_normalization must be sample')
if (m%model_type == RIDGE) then
   if (is_nan(m%reg_lambda) .or. m%reg_lambda < 0.0_dp) &
      call fl_error('RIDGE reg_lambda must be nonnegative (positive infinity is allowed)')
   if (m%auto_sign_constraints .or. m%auto_sign_adaptive_weights .or. m%apply_ols_prior .or. m%nonneg) &
      call fl_error('automatic signs, OLS priors and nonneg are not supported by the RIDGE baseline')
   if (allocated(m%factors_beta_loading_signs) .or. allocated(m%factors_beta_prior) .or. &
      allocated(m%factor_for_prior) .or. allocated(m%group_data) .or. allocated(m%excluded_factors) .or. &
      allocated(m%auto_sign_excluded_factors) .or. m%has_expert_prior_bound_n_std .or. &
      allocated(m%expert_prior_exposure_budget)) &
      call fl_error('restrictions, priors and groups are not supported by the RIDGE baseline')
   if (m%l1_weight /= 0.0_dp .or. m%group_penalty /= 'normalized') &
      call fl_error('RIDGE takes no group or L1 penalty; keep their default settings')
   if (m%expert_prior_budget_rule /= 'n_std') &
      call fl_error('expert_prior_budget_rule is not supported by the RIDGE baseline')
end if
! OLS prior mode
if (m%max_named_factors /= 1 .and. m%max_named_factors /= 2) call fl_error('max_named_factors must be 1 or 2')
if (m%has_named_set_max_vif) then
   if (.not. is_finite(m%named_set_max_vif) .or. m%named_set_max_vif < 1.0_dp) &
      call fl_error('named_set_max_vif must be finite and >= 1 or None')
end if
if (m%expert_prior_budget_rule /= 'n_std' .and. m%expert_prior_budget_rule /= 'cluster_mean') &
   call fl_error('unknown expert_prior_budget_rule')
if (m%expert_prior_budget_rule == 'cluster_mean') then
   if (.not. m%apply_ols_prior) call fl_error('expert_prior_budget_rule=cluster_mean requires apply_ols_prior=True')
   if (.not. (user_grouping(m%model_type) .or. discovered_grouping(m%model_type))) &
      call fl_error('cluster_mean requires clusters')
end if
if (m%has_expert_prior_bound_n_std) then
   if (.not. is_finite(m%expert_prior_bound_n_std) .or. m%expert_prior_bound_n_std < 0.0_dp) &
      call fl_error('expert_prior_bound_n_std must be finite, nonnegative or None')
   if (.not. m%apply_ols_prior) call fl_error('expert_prior_bound_n_std requires apply_ols_prior=True')
end if
if (m%expert_prior_hac_lags < 0) call fl_error('expert_prior_hac_lags must be a nonnegative integer')
if (allocated(m%expert_prior_exposure_budget)) then
   if (.not. m%apply_ols_prior) call fl_error('expert_prior_exposure_budget requires apply_ols_prior=True')
end if
if (m%expert_prior_bound_centre /= 'prior' .and. m%expert_prior_bound_centre /= 'floor') &
   call fl_error("expert_prior_bound_centre must be one of ('prior', 'floor')")
if (m%expert_prior_bound_scope /= 'all' .and. m%expert_prior_bound_scope /= 'named') &
   call fl_error("expert_prior_bound_scope must be one of ('all', 'named')")
if (expert_bounds_enabled(m) .and. .not. hard_constraints(m%model_type)) &
   call fl_error('expert prior bounds require LASSO, group LASSO, HCGL or FCGL')
if (m%prior_selection_type /= 'highest_r2') call fl_error("prior_selection_type must be one of ('highest_r2',)")
if (allocated(m%factor_for_prior)) then
   if (.not. m%apply_ols_prior) call fl_error('factor_for_prior requires apply_ols_prior=True')
   if (size(m%factor_for_prior, 1) /= n_y) call fl_error('factor_for_prior must have one row per response')
   do i = 1, n_y
      if (count(m%factor_for_prior(i, :) > 0) > m%max_named_factors) &
         call fl_error('factor_for_prior has more factors than max_named_factors')
   end do
   if (any(m%factor_for_prior > n_x) .or. any(m%factor_for_prior < 0)) &
      call fl_error('factor_for_prior names unknown factors')
end if
if (m%model_type == UNILASSO) then
   if (m%apply_ols_prior) call fl_error('apply_ols_prior is not supported by the UNILASSO solver')
   if (allocated(m%factors_beta_prior)) &
      call fl_error('factors_beta_prior is not supported by the UNILASSO solver, which takes no beta prior')
end if
! sign inputs
if (.not. hard_constraints(m%model_type)) then
   if (allocated(m%factors_beta_loading_signs)) call fl_error('factors_beta_loading_signs is not '// &
      'supported by the '//model_type_name(m%model_type)//' solver, which takes no sign constraint')
   if (m%nonneg) call fl_error('nonneg=True is not supported by the '//model_type_name(m%model_type)// &
      ' solver, which takes no sign constraint')
   if (allocated(m%excluded_factors)) then
      if (any(m%excluded_factors)) call fl_error('excluded_factors requires a solver supporting hard constraints')
   end if
end if
! sign settings
if (m%auto_sign_method /= 'single_factor_sign_guided' .and. m%auto_sign_method /= 'ols_sign_guided' .and. &
   m%auto_sign_method /= 'marginal' .and. m%auto_sign_method /= 'multi_factor_sign_guided' .and. &
   m%auto_sign_method /= 'sign_guided' .and. m%auto_sign_method /= 'conditional') &
   call fl_error('auto_sign_method must be multi_factor_sign_guided or single_factor_sign_guided')
if (m%auto_sign_on_unidentified /= 'raise' .and. m%auto_sign_on_unidentified /= 'release') &
   call fl_error("auto_sign_on_unidentified must be 'raise' or 'release'")
if (m%has_auto_sign_ewma_span) call validate_span(m%auto_sign_ewma_span, 'auto_sign_ewma_span')
if (m%auto_sign_variance /= 'date' .and. m%auto_sign_variance /= 'independent') &
   call fl_error("auto_sign_variance must be 'date' or 'independent'")
if (m%auto_sign_use_fit_span .and. m%has_auto_sign_ewma_span) &
   call fl_error('select either auto_sign_use_fit_span or auto_sign_ewma_span')
if (allocated(m%auto_sign_excluded_factors)) then
   if (any(m%auto_sign_excluded_factors < 1 .or. m%auto_sign_excluded_factors > n_x)) &
      call fl_error('auto_sign_excluded_factors not present in x')
   do i = 1, size(m%auto_sign_excluded_factors)
      if (count(m%auto_sign_excluded_factors == m%auto_sign_excluded_factors(i)) > 1) &
         call fl_error('auto_sign_excluded_factors must be unique factor names')
   end do
end if
! grouping and shapes
if (user_grouping(m%model_type) .and. .not. allocated(m%group_data)) &
   call fl_error('group_data must be provided for '//model_type_name(m%model_type))
if (allocated(m%group_data)) then
   if (size(m%group_data) /= n_y) call fl_error('group_data must have one label per response')
end if
if (allocated(m%factors_beta_loading_signs)) then
   if (any(shape(m%factors_beta_loading_signs) /= [n_y, n_x])) &
      call fl_error('factors_beta_loading_signs must be (N responses x M factors)')
end if
if (allocated(m%factors_beta_prior)) then
   if (any(shape(m%factors_beta_prior) /= [n_y, n_x])) call fl_error('factors_beta_prior must be (N x M)')
end if
if (allocated(m%expert_prior_exposure_budget)) then
   if (any(shape(m%expert_prior_exposure_budget) /= [n_y, n_x])) &
      call fl_error('expert_prior_exposure_budget must be (N x M)')
end if
if (allocated(m%excluded_factors)) then
   if (any(shape(m%excluded_factors) /= [n_y, n_x])) call fl_error('excluded_factors must be (N x M)')
   if (allocated(m%factors_beta_prior)) then
      if (any(m%excluded_factors .and. .not. is_nan(m%factors_beta_prior) .and. m%factors_beta_prior /= 0.0_dp)) &
         call fl_error('excluded factors have a nonzero explicit prior')
   end if
   if (allocated(m%factor_for_prior)) then
      do i = 1, n_y
         if (any(m%factor_for_prior(i, :) > 0)) then
            if (any(m%excluded_factors(i, pack(m%factor_for_prior(i, :), m%factor_for_prior(i, :) > 0)))) &
               call fl_error('excluded factors also named as prior')
         end if
      end do
   end if
end if
end subroutine validate_fit_modes

recursive subroutine prepare(m, x, y, x_np, y_np, valid, eff_span, external_clusters, p)
! prepare_fit: the solver inputs of one fit, with the preparation diagnostics stored on m
type(lasso_model_t), intent(inout) :: m
real(dp), intent(in) :: x(:, :), y(:, :), x_np(:, :), y_np(:, :), valid(:, :)
real(dp), allocatable, intent(in) :: eff_span
integer, intent(in), optional :: external_clusters(:)
type(prep_t), intent(out) :: p
type(lasso_model_t) :: first
real(dp), allocatable :: adaptive_signs(:, :), adaptive_slopes(:, :)
real(dp), allocatable :: sign_x(:, :), sign_y(:, :), auto_signs(:, :), auto_slopes(:, :), auto_constraint(:, :), &
   explicit(:, :), prior(:, :), ols_beta(:, :), ols_r2(:, :), raw_prior(:, :), automatic_budgets(:, :), &
   bsigns(:, :), sv(:), slv(:), ts(:, :), en(:, :), no(:, :), sel_scores(:), sign_span, lo(:, :), up(:, :)
integer, allocatable :: members(:), cl(:), selections(:, :), effsel(:, :)
logical, allocatable :: named(:)
type(sign_stats_t) :: d
type(bound_record_t), allocatable :: recs(:)
integer :: n_y, n_x, offset, i, c, k, kmax
real(dp) :: n_std
logical :: excluded_any
n_y = size(y, 2)
n_x = size(x, 2)
call clear_preparation_state(m)
! ---- the response partition
p%is_lasso_mode = m%model_type == LASSO .or. (n_y == 1 .and. single_response_lasso(m%model_type))
if (.not. p%is_lasso_mode) then
   if (user_grouping(m%model_type)) then
      p%partition = m%group_data
   else if (discovered_grouping(m%model_type)) then
      if (present(external_clusters)) then
         if (m%model_type == COOPERATIVE_CLUSTER_GROUP_LASSO) &
            call fl_error('external_clusters is supported only for HCGL and FCGL')
         if (size(external_clusters) /= n_y) call fl_error('external_clusters must label every response')
         p%partition = external_clusters
      else
         call discover_response_clusters(m, x, y, y_np, valid, eff_span, p)
      end if
   end if
end if
! ---- cluster-mean exposure budgets from a first-pass fit
if (m%expert_prior_budget_rule == 'cluster_mean') then
   if (.not. allocated(p%partition)) call fl_error('cluster_mean requires a response partition')
   first = m
   first%expert_prior_budget_rule = 'n_std'
   first%has_expert_prior_bound_n_std = .false.
   if (allocated(first%expert_prior_exposure_budget)) deallocate (first%expert_prior_exposure_budget)
   first%apply_ols_prior = .false.
   if (allocated(first%factor_for_prior)) deallocate (first%factor_for_prior)
   if (allocated(first%factors_beta_prior)) deallocate (first%factors_beta_prior)
   if (allocated(eff_span)) then
      if (any(m%model_type == [HIERARCHICAL_CLUSTER_GROUP_LASSO, FACTOR_CLUSTER_GROUP_LASSO])) then
         call fit(first, x, y, eff_span, p%partition)
      else
         call fit(first, x, y, eff_span)
      end if
   else
      if (any(m%model_type == [HIERARCHICAL_CLUSTER_GROUP_LASSO, FACTOR_CLUSTER_GROUP_LASSO])) then
         call fit(first, x, y, external_clusters=p%partition)
      else
         call fit(first, x, y)
      end if
   end if
   m%budget_first_pass_coef = first%coef
   cl = first%clusters
   call leave_one_out_budgets(first%coef, cl, automatic_budgets, m%budget_cluster_ok)
   if (allocated(m%expert_prior_exposure_budget)) then
      call resolve_budgets(n_y, n_x, m%resolved_budgets, m%budget_sources, m%expert_prior_exposure_budget, &
         automatic_budgets)
   else
      call resolve_budgets(n_y, n_x, m%resolved_budgets, m%budget_sources, automatic=automatic_budgets)
   end if
end if
! ---- automatic signs
if (m%auto_sign_constraints) then
   if (m%auto_sign_use_fit_span) then
      if (allocated(eff_span)) sign_span = eff_span
   else if (m%has_auto_sign_ewma_span) then
      sign_span = m%auto_sign_ewma_span
   end if
   m%has_effective_sign_span = allocated(sign_span)
   if (allocated(sign_span)) m%effective_sign_span = sign_span
   ! the solver arrays are zero-filled; the signs see the original masks
   offset = size(x, 1) - size(x_np, 1)
   sign_x = merge(x_np, nan(), .not. is_nan(x(offset + 1:, :)))
   sign_y = merge(y_np, nan(), valid > 0.0_dp)
   if (allocated(p%partition)) then
      allocate (auto_signs(n_y, n_x), auto_slopes(n_y, n_x), m%sign_t_stats(n_y, n_x), &
         m%sign_effective_n(n_y, n_x), m%sign_valid_counts(n_y, n_x), sv(n_x), slv(n_x))
      cl = unique_in_order(p%partition)
      do c = 1, size(cl)
         members = pack([(i, i=1, n_y)], p%partition == cl(c))
         if (m%has_auto_sign_threshold_t) then
            call compute_sign_vector(sign_x, sign_y(:, members), sv, slv, d, m%auto_sign_threshold_t, sign_span, &
               trim(m%auto_sign_variance))
         else
            call compute_sign_vector(sign_x, sign_y(:, members), sv, slv, d, ewma_span=sign_span, &
               variance_estimator=trim(m%auto_sign_variance))
         end if
         do k = 1, size(members)
            auto_signs(members(k), :) = sv
            auto_slopes(members(k), :) = slv
            m%sign_t_stats(members(k), :) = d%t_stats
            m%sign_effective_n(members(k), :) = d%effective_n
            m%sign_valid_counts(members(k), :) = d%n_obs
         end do
      end do
   else
      if (m%has_auto_sign_threshold_t) then
         call compute_sign_matrix_per_response(sign_x, sign_y, auto_signs, auto_slopes, ts, en, no, &
            m%auto_sign_threshold_t, sign_span, trim(m%auto_sign_variance))
      else
         call compute_sign_matrix_per_response(sign_x, sign_y, auto_signs, auto_slopes, ts, en, no, &
            ewma_span=sign_span, variance_estimator=trim(m%auto_sign_variance))
      end if
      m%sign_t_stats = ts
      m%sign_effective_n = en
      m%sign_valid_counts = no
   end if
   ! the adaptive penalty always uses the single-factor zero gates and slopes; multi-factor evidence
   ! changes only the hard constraints
   adaptive_signs = auto_signs
   adaptive_slopes = auto_slopes
   m%auto_sign_method_used = resolved_sign_method(m%auto_sign_method)
   if (m%auto_sign_method_used == 'multi_factor_sign_guided') &
      call conditional_signs(m, sign_x, sign_y, p%partition, sign_span, auto_signs, auto_slopes)
   if (m%auto_sign_adaptive_weights) then
      m%adaptive_sign_method = 'single_factor_sign_guided'
      m%adaptive_detected_signs = adaptive_signs
      m%adaptive_sign_slopes = adaptive_slopes
   end if
   m%detected_signs = auto_signs
   m%sign_slopes = auto_slopes
end if
! ---- explicit signs with the exclusions overlaid, combined with the automatic layer
if (allocated(m%factors_beta_loading_signs)) explicit = m%factors_beta_loading_signs
excluded_any = .false.
if (allocated(m%excluded_factors)) excluded_any = any(m%excluded_factors)
if (excluded_any) then
   if (.not. allocated(explicit)) then
      allocate (explicit(n_y, n_x))
      explicit = nan()
   end if
   where (m%excluded_factors) explicit = 0.0_dp
end if
if (allocated(auto_signs)) then
   auto_constraint = auto_signs
   if (allocated(m%auto_sign_excluded_factors)) then
      if (size(m%auto_sign_excluded_factors) > 0) auto_constraint(:, m%auto_sign_excluded_factors) = nan()
   end if
end if
if (allocated(auto_constraint) .and. allocated(explicit)) then
   p%signs = merge(auto_constraint, explicit, is_nan(explicit))
else if (allocated(auto_constraint)) then
   p%signs = auto_constraint
else if (allocated(explicit)) then
   p%signs = explicit
end if
! ---- OLS prior with named sets
if (m%apply_ols_prior) then
   if (allocated(m%excluded_factors)) then
      call compute_ols_prior(x, y, ols_beta, ols_r2, prior, eff_span, min_prior_periods(m), m%excluded_factors)
   else
      call compute_ols_prior(x, y, ols_beta, ols_r2, prior, eff_span, min_prior_periods(m))
   end if
   kmax = 2
   allocate (selections(n_y, kmax))
   selections = 0
   if (allocated(m%factor_for_prior)) selections(:, 1:min(kmax, size(m%factor_for_prior, 2))) = &
      m%factor_for_prior(:, 1:min(kmax, size(m%factor_for_prior, 2)))
   if (m%has_named_set_max_vif) then
      call resolve_named_sets(selections, x, y, effsel, m%named_set_status, m%named_set_vif, eff_span, &
         min_prior_periods(m), m%named_set_max_vif)
   else
      call resolve_named_sets(selections, x, y, effsel, m%named_set_status, m%named_set_vif, eff_span, &
         min_prior_periods(m))
   end if
   m%effective_factor_for_prior = effsel
   do i = 1, n_y
      members = pack(effsel(i, :), effsel(i, :) > 0)
      if (size(members) == 0) cycle
      prior(i, :) = 0.0_dp
      if (size(members) == 1) then
         if (is_finite(ols_beta(i, members(1)))) prior(i, members(1)) = ols_beta(i, members(1))
      else
         prior(i, members) = compute_joint_ols_prior(x(:, members), y(:, i), eff_span, min_prior_periods(m))
      end if
   end do
   m%ols_betas = ols_beta
   m%ols_r2 = ols_r2
   m%ols_beta_prior = prior
   raw_prior = prior
end if
! ---- explicit prior cells
if (allocated(m%factors_beta_prior)) then
   if (m%apply_ols_prior) then
      if (any(.not. is_finite(m%factors_beta_prior) .and. .not. is_nan(m%factors_beta_prior))) &
         call fl_error('OLS prior overrides must be finite or NaN')
      prior = merge(prior, m%factors_beta_prior, is_nan(m%factors_beta_prior))
   else
      prior = m%factors_beta_prior
   end if
end if
! ---- a nonzero prior overrides a conflicting automatically detected sign
if (allocated(auto_constraint) .and. allocated(prior)) then
   do k = 1, n_x
      do i = 1, n_y
         if (.not. is_finite(prior(i, k)) .or. prior(i, k) == 0.0_dp .or. .not. is_finite(auto_constraint(i, k))) cycle
         if (sign(1.0_dp, prior(i, k)) == auto_constraint(i, k)) cycle
         if (allocated(explicit)) then
            if (.not. is_nan(explicit(i, k))) cycle
         end if
         p%signs(i, k) = sign(1.0_dp, prior(i, k))
      end do
   end do
end if
if (allocated(p%signs) .and. hard_constraints(m%model_type)) m%derived_signs = p%signs
if (m%apply_ols_prior) then
   prior = zero_incompatible_priors(prior, m%nonneg, p%signs)
   m%effective_beta_prior = prior
end if
if (allocated(prior)) p%prior = prior
! ---- expert floors and caps
if (expert_bounds_enabled(m)) then
   if (allocated(selections)) deallocate (selections)
   allocate (selections(n_y, 2), named(n_y))
   selections = 0
   named = .false.
   do i = 1, n_y
      members = pack(m%effective_factor_for_prior(i, :), m%effective_factor_for_prior(i, :) > 0)
      if (size(members) > 0) then
         named(i) = .true.
         selections(i, 1:size(members)) = members
      else
         sel_scores = m%ols_r2(i, :)
         if (allocated(m%excluded_factors)) where (m%excluded_factors(i, :)) sel_scores = nan()
         if (any(.not. is_nan(sel_scores))) selections(i, 1) = maxloc(sel_scores, dim=1, &
            mask=.not. is_nan(sel_scores))
      end if
   end do
   if (allocated(p%signs)) then
      bsigns = p%signs
   else
      allocate (bsigns(n_y, n_x))
      bsigns = merge(1.0_dp, nan(), m%nonneg)
   end if
   if (m%expert_prior_budget_rule /= 'cluster_mean') then
      if (allocated(m%expert_prior_exposure_budget)) then
         call resolve_budgets(n_y, n_x, m%resolved_budgets, m%budget_sources, m%expert_prior_exposure_budget)
      else
         call resolve_budgets(n_y, n_x, m%resolved_budgets, m%budget_sources)
      end if
   end if
   n_std = m%expert_prior_bound_n_std
   if (m%expert_prior_budget_rule == 'cluster_mean' .and. .not. m%has_expert_prior_bound_n_std) n_std = 1.0_dp
   if (m%has_expert_prior_bound_n_std .or. m%expert_prior_budget_rule == 'cluster_mean') then
      call compute_expert_prior_bounds(x, y, selections, raw_prior, m%effective_beta_prior, lo, up, recs, &
         eff_span, n_std, m%expert_prior_hac_lags, min_prior_periods(m), m%factors_beta_prior, &
         m%resolved_budgets, bsigns, m%expert_prior_bound_scope == 'named', named)
   else
      call compute_expert_prior_bounds(x, y, selections, raw_prior, m%effective_beta_prior, lo, up, recs, &
         eff_span, hac_lags=m%expert_prior_hac_lags, min_periods=min_prior_periods(m), &
         manual_prior=m%factors_beta_prior, budget=m%resolved_budgets, signs=bsigns, &
         scope_named=m%expert_prior_bound_scope == 'named', named=named)
   end if
   m%prior_lower_bounds = lo
   m%prior_upper_bounds = up
   m%prior_bound_diagnostics = recs
   m%prior_bound_contributions = contribution_diagnostics(m, x, y, recs, selections, bsigns, eff_span)
   p%lower = lo
   p%upper = up
   if (m%expert_prior_bound_centre == 'floor') then
      where (is_finite(lo)) p%prior = lo
      where (is_finite(up)) p%prior = up
   end if
end if
! ---- adaptive penalty weights from the detected layer
if (m%auto_sign_constraints .and. m%auto_sign_adaptive_weights .and. allocated(adaptive_slopes)) then
   p%penalty_weights = adaptive_penalty_weights(adaptive_slopes, adaptive_signs, m%auto_sign_adaptive_gamma, &
      m%auto_sign_adaptive_floor)
   p%row_weights = aggregate_to_row_weights(p%penalty_weights, adaptive_signs)
   if (m%model_type == FACTOR_CLUSTER_GROUP_LASSO .and. .not. p%is_lasso_mode) &
      p%col_weights = aggregate_to_block_weights(p%penalty_weights, adaptive_signs, set_group_loadings(p%partition))
   m%sign_penalty_weights = p%penalty_weights
   if (allocated(p%col_weights)) m%sign_block_weights = p%col_weights
end if
end subroutine prepare

function contribution_diagnostics(m, x, y, recs, selections, signs, eff_span) result(rows)
! contribution_diagnostics: for every bound record, the budget contribution of each competitor to
! the named factor's slack (NaN under the n_std rule)
type(lasso_model_t), intent(in) :: m
real(dp), intent(in) :: x(:, :), y(:, :), signs(:, :)
type(bound_record_t), intent(in) :: recs(:)
integer, intent(in) :: selections(:, :)
real(dp), allocatable, intent(in) :: eff_span
type(contribution_t), allocatable :: rows(:)
integer, allocatable :: factors(:), others(:)
real(dp), allocatable :: g_slopes(:, :), g_corr(:, :)
type(contribution_t) :: row
integer :: r, i, kk, o, last_asset, src
real(dp) :: weight, sgn, budget
allocate (rows(0))
last_asset = 0
do r = 1, size(recs)
   i = recs(r)%asset
   factors = pack(selections(i, :), selections(i, :) > 0)
   if (i /= last_asset) then
      call competitor_geometry(x, y(:, i), factors, others, g_slopes, g_corr, eff_span, min_prior_periods(m))
      last_asset = i
   end if
   kk = findloc(factors, recs(r)%factor, dim=1)
   do o = 1, size(others)
      sgn = signs(i, others(o))
      if (sgn == 0.0_dp) then
         weight = 0.0_dp
      else if (is_nan(sgn)) then
         weight = abs(g_slopes(kk, o))
      else
         weight = py_max(recs(r)%direction*g_slopes(kk, o)*sgn, 0.0_dp)
      end if
      budget = m%resolved_budgets(i, others(o))
      src = m%budget_sources(i, others(o))
      row = contribution_t(response=i, named_factor=recs(r)%factor, competitor=others(o), budget_source=src, &
         prior=recs(r)%reference_beta, se_hac=recs(r)%se_hac, gamma=g_slopes(kk, o), sign=sgn, budget=budget, &
         slack=recs(r)%slack, floor=recs(r)%floor, direction=recs(r)%direction, bound_status=recs(r)%status)
      if (src == BS_N_STD) then
         row%contribution = nan()
      else if (budget == 0.0_dp .or. weight == 0.0_dp) then
         row%contribution = 0.0_dp
      else
         row%contribution = weight*budget
      end if
      if (weight > 0.0_dp) then
         row%implied_one_se_budget = recs(r)%se_hac/weight
      else
         row%implied_one_se_budget = nan()
      end if
      if (src == BS_UNDECLARED_ZERO .and. weight > 0.0_dp) call fl_warn('undeclared_zero for a permitted competitor')
      rows = [rows, row]
   end do
end do
end function contribution_diagnostics

pure real(dp) function py_max(a, b)
! Python's max(a, b): b if b > a else a (a NaN first argument is returned)
real(dp), intent(in) :: a, b
if (b > a) then
   py_max = b
else
   py_max = a
end if
end function py_max

subroutine discover_response_clusters(m, x, y, y_np, valid, eff_span, p)
! discover_response_clusters: the dependence of the solver panel (missing cells restored to NaN) at
! the clustering span (cluster_correlation_span, else the beta span; a distinct span re-demeans the
! panel), the optional PC1 removal, then the dendrogram cut
type(lasso_model_t), intent(in) :: m
real(dp), intent(in) :: x(:, :), y(:, :), y_np(:, :), valid(:, :)
real(dp), allocatable, intent(in) :: eff_span
type(prep_t), intent(inout) :: p
real(dp), allocatable :: cspan, cy(:, :), cvalid(:, :), cx(:, :), corr(:, :)
logical :: same
if (m%has_cluster_correlation_span) then
   cspan = m%cluster_correlation_span
else if (allocated(eff_span)) then
   cspan = eff_span
end if
same = allocated(cspan) .eqv. allocated(eff_span)
if (same .and. allocated(cspan)) same = cspan == eff_span
if (same) then
   cy = y_np
   cvalid = valid
else if (allocated(cspan)) then
   call get_x_y_np(x, y, cx, cy, cvalid, span=cspan, demean=m%demean)
else
   call get_x_y_np(x, y, cx, cy, cvalid, demean=m%demean)
end if
if (allocated(cspan)) then
   corr = prepared_response_dependence(cy, cvalid, m%dependence_measure, cspan, m%gerber_threshold)
else
   corr = prepared_response_dependence(cy, cvalid, m%dependence_measure, gerber_threshold=m%gerber_threshold)
end if
corr = apply_cluster_correlation_transform(corr, m%cluster_correlation_transform)
if (m%has_n_clusters) then
   call compute_clusters_from_corr_matrix(corr, p%partition, p%linkage, p%cutoff, m%cutoff_fraction, &
      trim(m%linkage_method), m%distance_transform, m%n_clusters)
else
   call compute_clusters_from_corr_matrix(corr, p%partition, p%linkage, p%cutoff, m%cutoff_fraction, &
      trim(m%linkage_method), m%distance_transform)
end if
p%has_cutoff = .true.
end subroutine discover_response_clusters

pure function resolved_sign_method(method) result(r)
! resolve_sign_method: the aliases sign_guided / conditional and ols_sign_guided / marginal
character(len=*), intent(in) :: method
character(len=32) :: r
select case (method)
case ('multi_factor_sign_guided', 'sign_guided', 'conditional')
   r = 'multi_factor_sign_guided'
case default
   r = 'single_factor_sign_guided'
end select
end function resolved_sign_method

subroutine conditional_signs(m, sign_x, sign_y, partition, sign_span, signs, slopes)
! conditional_automatic_signs: the ragged pooled conditional gate of all factors jointly, pooled
! within the partition (each response its own group without one), date weights of the sign span;
! threshold None -> 0, +inf -> every identified cell excluded
type(lasso_model_t), intent(inout) :: m
real(dp), intent(in) :: sign_x(:, :), sign_y(:, :)
integer, allocatable, intent(in) :: partition(:)
real(dp), allocatable, intent(in) :: sign_span
real(dp), allocatable, intent(inout) :: signs(:, :), slopes(:, :)
integer, allocatable :: groups(:)
real(dp), allocatable :: weights(:)
real(dp) :: threshold
logical :: exclude_all
integer :: i, n_y, n_x
n_y = size(sign_y, 2)
n_x = size(sign_x, 2)
if (allocated(partition)) then
   groups = partition
else
   groups = [(i, i=1, n_y)]
end if
if (allocated(sign_span)) then
   weights = sign_observation_weights(size(sign_x, 1), sign_span)
else
   weights = sign_observation_weights(size(sign_x, 1))
end if
exclude_all = .false.
threshold = 0.0_dp
if (m%has_auto_sign_threshold_t) then
   exclude_all = m%auto_sign_threshold_t > huge(1.0_dp)
   if (.not. exclude_all) threshold = m%auto_sign_threshold_t
end if
m%sign_group_diagnostics = compute_ragged_pooled_sign_gate(sign_x, sign_y, groups, weights, threshold, 'exclude', &
   trim(m%auto_sign_on_unidentified))
signs = m%sign_group_diagnostics%restrictions
if (exclude_all) where (is_finite(signs)) signs = 0.0_dp
slopes = m%sign_group_diagnostics%slopes
m%sign_t_stats = m%sign_group_diagnostics%t_stats
if (allocated(m%sign_effective_n)) deallocate (m%sign_effective_n)
if (allocated(m%sign_valid_counts)) deallocate (m%sign_valid_counts)
allocate (m%sign_effective_n(n_y, n_x), m%sign_valid_counts(n_y, n_x))
do i = 1, n_y
   m%sign_effective_n(i, :) = m%sign_group_diagnostics%group_effective_n(m%sign_group_diagnostics%group_of(i))
   m%sign_valid_counts(i, :) = real(m%sign_group_diagnostics%group_response_observations( &
      m%sign_group_diagnostics%group_of(i)), dp)
end do
end subroutine conditional_signs

subroutine clear_preparation_state(m)
type(lasso_model_t), intent(inout) :: m
m%has_effective_sign_span = .false.
if (allocated(m%detected_signs)) deallocate (m%detected_signs)
if (allocated(m%sign_slopes)) deallocate (m%sign_slopes)
if (allocated(m%sign_t_stats)) deallocate (m%sign_t_stats)
if (allocated(m%sign_effective_n)) deallocate (m%sign_effective_n)
if (allocated(m%sign_valid_counts)) deallocate (m%sign_valid_counts)
if (allocated(m%adaptive_detected_signs)) deallocate (m%adaptive_detected_signs)
if (allocated(m%adaptive_sign_slopes)) deallocate (m%adaptive_sign_slopes)
m%auto_sign_method_used = ''
m%adaptive_sign_method = ''
m%sign_group_diagnostics = sign_gate_result_t()
if (allocated(m%sign_penalty_weights)) deallocate (m%sign_penalty_weights)
if (allocated(m%sign_block_weights)) deallocate (m%sign_block_weights)
if (allocated(m%ols_betas)) deallocate (m%ols_betas)
if (allocated(m%ols_r2)) deallocate (m%ols_r2)
if (allocated(m%ols_beta_prior)) deallocate (m%ols_beta_prior)
if (allocated(m%effective_beta_prior)) deallocate (m%effective_beta_prior)
if (allocated(m%effective_factor_for_prior)) deallocate (m%effective_factor_for_prior)
if (allocated(m%named_set_status)) deallocate (m%named_set_status)
if (allocated(m%named_set_vif)) deallocate (m%named_set_vif)
if (allocated(m%prior_lower_bounds)) deallocate (m%prior_lower_bounds)
if (allocated(m%prior_upper_bounds)) deallocate (m%prior_upper_bounds)
if (allocated(m%prior_bound_diagnostics)) deallocate (m%prior_bound_diagnostics)
if (allocated(m%prior_bound_contributions)) deallocate (m%prior_bound_contributions)
if (allocated(m%resolved_budgets)) deallocate (m%resolved_budgets)
if (allocated(m%budget_sources)) deallocate (m%budget_sources)
if (allocated(m%budget_first_pass_coef)) deallocate (m%budget_first_pass_coef)
if (allocated(m%budget_cluster_ok)) deallocate (m%budget_cluster_ok)
if (allocated(m%derived_signs)) deallocate (m%derived_signs)
end subroutine clear_preparation_state

function solve_at(m, p, lambdas, x_np, y_np, valid, eff_span) result(results)
! solve_prepared / solve_prepared_path: the solver of the mode at each lambda (unallocated
! components of p and eff_span are passed as absent optional arguments, i.e. None)
type(lasso_model_t), intent(in) :: m
type(prep_t), intent(in) :: p
real(dp), intent(in) :: lambdas(:), x_np(:, :), y_np(:, :), valid(:, :)
real(dp), allocatable, intent(in) :: eff_span
type(lasso_result_t), allocatable :: results(:)
real(dp), allocatable :: gl(:, :)
character(len=16) :: block_mode
integer :: k
allocate (results(size(lambdas)))
block_mode = 'row'
if (m%model_type == FACTOR_CLUSTER_GROUP_LASSO) block_mode = 'cluster_factor'
if (m%model_type == RIDGE) then
   do k = 1, size(lambdas)
      results(k) = solve_ridge_problem(x_np, y_np, valid, lambdas(k), eff_span, trim(m%loss_normalization))
   end do
else if (p%is_lasso_mode) then
   do k = 1, size(lambdas)
      results(k) = solve_lasso_problem(x_np, y_np, valid, lambdas(k), eff_span, m%nonneg, p%signs, p%prior, &
         p%penalty_weights, trim(m%loss_normalization), p%lower, p%upper)
   end do
else if (m%model_type == UNILASSO) then
   do k = 1, size(lambdas)
      results(k) = solve_unilasso_problem(x_np, y_np, valid, lambdas(k), eff_span, m%unilasso_loo, &
         m%unilasso_non_negative)
   end do
else if (m%model_type == COOPERATIVE_GROUP_LASSO .or. m%model_type == COOPERATIVE_CLUSTER_GROUP_LASSO) then
   gl = set_group_loadings(p%partition)
   do k = 1, size(lambdas)
      results(k) = solve_cooperative_group_lasso(x_np, y_np, gl, valid, lambdas(k), eff_span, p%prior, &
         trim(m%group_penalty), m%l1_weight, loss_normalization=trim(m%loss_normalization))
   end do
else
   gl = set_group_loadings(p%partition)
   if (m%model_type == FACTOR_CLUSTER_GROUP_LASSO) then
      results = solve_group_lasso_path(x_np, y_np, gl, lambdas, valid, eff_span, m%nonneg, p%signs, p%prior, &
         trim(m%group_penalty), m%l1_weight, p%penalty_weights, block_mode=trim(block_mode), &
         col_weights=p%col_weights, loss_normalization=trim(m%loss_normalization), beta_lower_bounds=p%lower, &
         beta_upper_bounds=p%upper)
   else
      results = solve_group_lasso_path(x_np, y_np, gl, lambdas, valid, eff_span, m%nonneg, p%signs, p%prior, &
         trim(m%group_penalty), m%l1_weight, p%penalty_weights, p%row_weights, trim(block_mode), &
         loss_normalization=trim(m%loss_normalization), beta_lower_bounds=p%lower, beta_upper_bounds=p%upper)
   end if
end if
end function solve_at

function economic_intercept(x, y, est_beta, short, span) result(alpha_const)
! alpha_const_: alpha = ybar - xbar . beta with the means weighted like the loss (EWMA weights
! lambda^(T-1-t), uniform without a span) over the rows where the response is observed and the
! factor row is not all NaN; NaN for responses zeroed by the warmup rule
real(dp), intent(in) :: x(:, :), y(:, :), est_beta(:, :)
logical, intent(in) :: short(:)
real(dp), intent(in), optional :: span
real(dp) :: alpha_const(size(y, 2))
real(dp) :: w_sq(size(x, 1)), wj(size(x, 1)), xs(size(x, 1), size(x, 2)), ys(size(y, 1)), lam, tot, &
   xm(size(x, 2)), ym
logical :: xrow(size(x, 1))
integer :: t, i, j
t = size(x, 1)
if (present(span)) then
   lam = 1.0_dp - 2.0_dp/(span + 1.0_dp)
   do i = 1, t
      w_sq(i) = lam**(t - i)
   end do
else
   w_sq = 1.0_dp
end if
do i = 1, t
   xrow(i) = .not. all(is_nan(x(i, :)))
end do
xs = merge(0.0_dp, x, is_nan(x))
do j = 1, size(y, 2)
   wj = merge(w_sq, 0.0_dp, .not. is_nan(y(:, j)) .and. xrow)
   tot = sum(wj)
   ys = merge(0.0_dp, y(:, j), is_nan(y(:, j)))
   if (tot > 0.0_dp) then
      xm = matmul(wj/tot, xs)
      ym = dot_product(wj/tot, ys)
      alpha_const(j) = ym - dot_product(merge(0.0_dp, est_beta(j, :), is_nan(est_beta(j, :))), xm)
   else
      alpha_const(j) = nan()
   end if
   if (short(j)) alpha_const(j) = nan()
end do
end function economic_intercept

subroutine install_state(m, result, x, y, valid, p, eff_span)
! fitted_state: exclusion roundoff cleanup, warmup zeroing, loss masses, coefficients, binding
! flags of the bound contributions, nowcast residual panel, intercepts and clusters
type(lasso_model_t), intent(inout) :: m
type(lasso_result_t), intent(in) :: result
real(dp), intent(in) :: x(:, :), y(:, :), valid(:, :)
type(prep_t), intent(in) :: p
real(dp), allocatable, intent(in) :: eff_span
real(dp), allocatable :: w(:, :), beta(:, :)
logical, allocatable :: short(:)
integer :: n_y, j
n_y = size(y, 2)
m%estimation_result = result
beta = result%estimated_beta
if (allocated(m%excluded_factors)) then
   if (any(m%excluded_factors .and. is_finite(beta) .and. abs(beta) > 1.0e-7_dp)) &
      call fl_error('Solver did not satisfy excluded-factor zero constraints')
   where (m%excluded_factors .and. is_finite(beta)) beta = 0.0_dp
end if
allocate (short(n_y))
short = .false.
if (m%warmup_period >= 0) then
   do j = 1, n_y
      short(j) = count(.not. is_nan(y(:, j))) < m%warmup_period
   end do
   if (any(short)) then
      call fl_warn('responses with fewer than warmup_period valid observations were zeroed')
      do j = 1, n_y
         if (short(j)) then
            beta(j, :) = 0.0_dp
            m%estimation_result%alpha(j) = nan()
            m%estimation_result%ss_total(j) = nan()
            m%estimation_result%ss_res(j) = nan()
            m%estimation_result%r2(j) = nan()
         end if
      end do
   end if
end if
m%estimation_result%estimated_beta = beta
m%valid_mask = valid
m%n_loss_rows = size(valid, 1)
w = compute_solver_weights(size(valid, 1), n_y, valid, eff_span)
if (allocated(m%loss_denominator)) deallocate (m%loss_denominator)
if (m%model_type == UNILASSO) then
   m%loss_weight_mass = sum(valid, dim=1)
   m%loss_denominator = m%loss_weight_mass
else
   m%loss_weight_mass = sum(w**2, dim=1)
   if (m%loss_normalization == 'weight_sum') then
      m%loss_denominator = m%loss_weight_mass
   else
      allocate (m%loss_denominator(n_y))
      m%loss_denominator = real(size(valid, 1), dp)
   end if
end if
m%has_effective_span = allocated(eff_span)
m%effective_span = 0.0_dp
if (allocated(eff_span)) m%effective_span = eff_span
m%coef = beta
if (allocated(m%prior_bound_contributions)) then
   do j = 1, size(m%prior_bound_contributions)
      associate (c => m%prior_bound_contributions(j))
         c%binding = c%bound_status == 'imposed' .and. &
            beta(c%response, c%named_factor)*c%direction - c%floor < 1.0e-6_dp
      end associate
   end do
end if
m%fit_demeaned = m%demean
m%nowcast_residuals = y - matmul(x, transpose(beta))
m%nowcast_factors_complete = all(is_finite(x))
m%nowcast_final_response_complete = size(y, 1) > 0
if (size(y, 1) > 0) m%nowcast_final_response_complete = all(is_finite(y(size(y, 1), :)))
m%intercept = m%estimation_result%alpha
m%alpha_const = economic_intercept(x, y, beta, short, eff_span)
if (allocated(p%partition)) then
   m%clusters = merge(0, p%partition, short)
else if (allocated(m%clusters)) then
   deallocate (m%clusters)
end if
if (allocated(m%linkage)) deallocate (m%linkage)
if (allocated(p%linkage)) m%linkage = p%linkage
m%has_cutoff = p%has_cutoff
m%cutoff = p%cutoff
m%has_effective_cluster_correlation_span = m%has_cluster_correlation_span .or. allocated(eff_span)
if (m%has_cluster_correlation_span) then
   m%effective_cluster_correlation_span = m%cluster_correlation_span
else if (allocated(eff_span)) then
   m%effective_cluster_correlation_span = eff_span
else
   m%effective_cluster_correlation_span = 0.0_dp
end if
m%fitted = .true.
end subroutine install_state

recursive subroutine fit(m, x, y, span, external_clusters)
! LassoModel.fit: demean, prepare the restrictions, solve at reg_lambda and install the fitted
! state. span overrides the model's span for this fit; external_clusters (labels per response)
! supplies the partition of HCGL / FCGL
type(lasso_model_t), intent(inout) :: m
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: external_clusters(:)
type(lasso_model_t), allocatable :: models(:)
call fit_path_core(m, x, y, [m%reg_lambda], models, span, external_clusters, single=.true.)
end subroutine fit

function fit_reg_lambda_path(m, x, y, reg_lambdas, span, external_clusters) result(models)
! LassoModel.fit_reg_lambda_path: one fitted copy of the template m per lambda (m is unchanged);
! the group-penalty modes solve the grid warm-started, the others fit each lambda
type(lasso_model_t), intent(in) :: m
real(dp), intent(in) :: x(:, :), y(:, :), reg_lambdas(:)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: external_clusters(:)
type(lasso_model_t), allocatable :: models(:)
type(lasso_model_t) :: template
integer :: k
if (size(reg_lambdas) == 0) call fl_error('reg_lambdas must be non-empty')
template = m
if (m%expert_prior_budget_rule == 'cluster_mean') then
   ! no path solver for this rule: a full fit per lambda
   allocate (models(size(reg_lambdas)))
   do k = 1, size(reg_lambdas)
      models(k) = m
      models(k)%reg_lambda = reg_lambdas(k)
      call fit(models(k), x, y, span, external_clusters)
   end do
   return
end if
call fit_path_core(template, x, y, reg_lambdas, models, span, external_clusters, single=.false.)
end function fit_reg_lambda_path

recursive subroutine fit_path_core(m, x, y, lambdas, models, span, external_clusters, single)
type(lasso_model_t), intent(inout) :: m
real(dp), intent(in) :: x(:, :), y(:, :), lambdas(:)
type(lasso_model_t), allocatable, intent(out) :: models(:)
real(dp), intent(in), optional :: span
integer, intent(in), optional :: external_clusters(:)
logical, intent(in) :: single
real(dp), allocatable :: x_np(:, :), y_np(:, :), valid(:, :), eff_span
type(prep_t) :: p
type(lasso_result_t), allocatable :: results(:)
integer :: k, n_y, n_x
if (size(x, 1) /= size(y, 1)) call fl_error('x and y must share the same index')
n_y = size(y, 2)
n_x = size(x, 2)
if (present(external_clusters) .and. .not. any(m%model_type == [HIERARCHICAL_CLUSTER_GROUP_LASSO, &
   FACTOR_CLUSTER_GROUP_LASSO])) call fl_error('external_clusters is supported only for HCGL and FCGL')
! effective span: the per-call span, else the model's
if (present(span)) then
   eff_span = span
else if (m%has_span) then
   eff_span = m%span
end if
if (allocated(eff_span)) call validate_span(eff_span)
call validate_fit_modes(m, n_y, n_x)
call get_x_y_np(x, y, x_np, y_np, valid, eff_span, m%demean)
call prepare(m, x, y, x_np, y_np, valid, eff_span, external_clusters, p)
results = solve_at(m, p, lambdas, x_np, y_np, valid, eff_span)
if (single) then
   call install_state(m, results(1), x, y, valid, p, eff_span)
   allocate (models(0))
else
   allocate (models(size(lambdas)))
   do k = 1, size(lambdas)
      models(k) = m
      models(k)%reg_lambda = lambdas(k)
      call install_state(models(k), results(k), x, y, valid, p, eff_span)
   end do
end if
end subroutine fit_path_core

function predict(m, x) result(y_hat)
! LassoModel.predict: X beta' + alpha_const_ (no constant for a demean=.false. fit)
type(lasso_model_t), intent(in) :: m
real(dp), intent(in) :: x(:, :)
real(dp), allocatable :: y_hat(:, :)
integer :: j
if (.not. m%fitted) call fl_error('Model not fitted. Call fit() first.')
if (size(x, 2) /= size(m%coef, 2)) call fl_error('x must have the fitted factor columns')
y_hat = matmul(x, transpose(m%coef))
if (m%demean) then
   do j = 1, size(y_hat, 2)
      y_hat(:, j) = y_hat(:, j) + m%alpha_const(j)
   end do
end if
end function predict

real(dp) function score(m, x, y) result(r2_mean)
! LassoModel.score: mean over responses of R^2 = 1 - SS_res/SS_tot of the predictions (pandas
! sums skip NaN; a response with SS_tot = 0 is excluded from the mean)
type(lasso_model_t), intent(in) :: m
real(dp), intent(in) :: x(:, :), y(:, :)
real(dp), allocatable :: y_hat(:, :)
real(dp) :: ss_res, ss_tot, ym, total
integer :: j, n, cnt
logical, allocatable :: ok(:)
y_hat = predict(m, x)
total = 0.0_dp
cnt = 0
do j = 1, size(y, 2)
   ok = .not. (is_nan(y(:, j)) .or. is_nan(y_hat(:, j)))
   ss_res = sum((y(:, j) - y_hat(:, j))**2, mask=ok)
   n = count(.not. is_nan(y(:, j)))
   if (n == 0) cycle
   ym = sum(y(:, j), mask=.not. is_nan(y(:, j)))/n
   ss_tot = sum((y(:, j) - ym)**2, mask=.not. is_nan(y(:, j)))
   if (ss_tot == 0.0_dp) cycle
   total = total + (1.0_dp - ss_res/ss_tot)
   cnt = cnt + 1
end do
if (cnt > 0) then
   r2_mean = total/cnt
else
   r2_mean = nan()
end if
end function score

end module fl_estimator
