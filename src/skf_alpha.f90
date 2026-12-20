!> Translation of skfolio/alpha (_base.py BaseAlpha, BaseAlphaDescriptorComposition,
!> ForecastUnit, _neutralize_scores; _fixed_weighted_alpha.py FixedWeightedAlpha;
!> _ew_sharpe_optimal_alpha.py EWSharpeOptimalAlpha; _predictor_alpha.py PredictorAlpha):
!> idiosyncratic return forecasts built from descriptor scores.
!>
!> Each descriptor score is outlier-treated and scored cross-sectionally (with the estimation
!> mask as weights), optionally neutralized against factor exposures (the 3D "exposures"
!> field), and combined into an alpha forecast. alpha (skfolio alpha_) is the forecast of the
!> last observation; it is not allocated when skfolio's alpha_ is None.
!>
!> Differences from skfolio: the predictor of PredictorAlpha is a class(base_weighted_regressor)
!> of skf_cs_linear_model (ridge_regressor; alpha = 0 gives LinearRegression), fitted on the
!> pooled (observation, asset) samples with unit sample weights; such predictors have no
!> partial_fit, so partial_fit after the predictor is fitted raises an error (as skfolio does
!> for a predictor without partial_fit); cv is the number of KFold splits (0 = None, 5 folds);
!> the online buffers keep the needed arrays rather than an AssetPanel; neutralize_against
!> not allocated and transform_by_group = '' stand for None; n_jobs is not translated.
module skf_alpha
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_value_error, skf_type_error
use skf_io, only: label_len
use skf_linalg, only: solve
use skf_stats, only: safe_divide, forward_mean_return
use skf_asset_panel, only: asset_panel, field_kind_3d
use skf_moments_base, only: half_life_to_decay_factor
use skf_cs_linear_model, only: base_weighted_regressor, cs_neutralize
use skf_descriptor_base, only: base_asset_panel_transformer, named_descriptor, &
   validate_asset_panel, validate_descriptor_names, name_len, check_positive_real, &
   check_positive_integer, check_unit_interval, check_non_negative_real
use skf_factor_tools, only: cs_transformer, expand_factor_names, cs_kind_winsorizer, &
   cs_kind_standard_scaler, cs_kind_passthrough
implicit none
private
public :: forecast_unit_idio_return, forecast_unit_idio_sharpe, base_alpha, &
   base_alpha_descriptor_composition, fixed_weighted_alpha, ew_sharpe_optimal_alpha, &
   predictor_alpha, neutralize_scores

! ForecastUnit
integer, parameter :: forecast_unit_idio_return = 1  !< forecasts of idiosyncratic returns
integer, parameter :: forecast_unit_idio_sharpe = 2  !< forecasts of idiosyncratic Sharpe ratios

integer, parameter :: min_samples_per_fold = 2
integer, parameter :: min_valid_assets_for_calibration = 2
real(kind=dp), parameter :: calibration_ridge_scale = 1.0e-6_dp

!> base type of the alpha estimators (skfolio BaseAlpha)
type, abstract, extends(base_asset_panel_transformer) :: base_alpha
   real(kind=dp), allocatable :: alpha(:)  !< forecast of the last observation (alpha_)
   logical :: fitted = .false.
contains
   procedure(alpha_fit_iface), deferred :: fit_impl
   procedure :: fit => alpha_fit
   procedure :: partial_fit => alpha_partial_fit
   procedure :: fit_transform => alpha_fit_transform
   procedure :: partial_fit_transform => alpha_partial_fit_transform
end type base_alpha

abstract interface
   !> fit (partial: continue from the current state); if transform, return the historical
   !> alphas (n_observations, n_assets) in out
   subroutine alpha_fit_iface(self, x, partial, transform, out, stat)
      import :: base_alpha, asset_panel, dp
      class(base_alpha), intent(inout) :: self
      type(asset_panel), intent(in) :: x
      logical, intent(in) :: partial, transform
      real(kind=dp), allocatable, intent(out) :: out(:, :)
      integer, intent(out), optional :: stat
   end subroutine alpha_fit_iface
end interface

!> descriptor-based alphas (skfolio BaseAlphaDescriptorComposition)
type, abstract, extends(base_alpha) :: base_alpha_descriptor_composition
   type(named_descriptor), allocatable :: descriptors(:)
   integer :: horizon = 1
   integer :: signal_lag = 1
   character(len=name_len), allocatable :: neutralize_against(:)  !< not allocated: None
   type(cs_transformer) :: outlier_transformer   !< default CSWinsorizer
   type(cs_transformer) :: scoring_transformer   !< default CSStandardScaler
   character(len=name_len) :: transform_by_group = ''
   integer :: forecast_unit = forecast_unit_idio_return
   real(kind=dp) :: forecast_scale = 1.0_dp
   ! fitted
   type(named_descriptor), allocatable :: fitted_descriptors(:)  !< skfolio descriptors_
   type(cs_transformer) :: fitted_outlier_transformer, fitted_scoring_transformer
   ! online buffers: the last signal_lag + horizon - 1 observations
   real(kind=dp), allocatable :: buffer_idio_returns(:, :), buffer_idio_variances(:, :), &
      buffer_scores(:, :, :)
   logical, allocatable :: buffer_estimation(:, :)
   integer, allocatable :: buffer_groups(:, :)
contains
   procedure :: compute_scores => composition_compute_scores
   procedure :: init_common => composition_init_common
end type base_alpha_descriptor_composition

!> fixed-weight combination of the descriptor scores times forecast_scale (skfolio
!> FixedWeightedAlpha); weights are normalized by the sum of their absolute values
type, extends(base_alpha_descriptor_composition) :: fixed_weighted_alpha
   real(kind=dp), allocatable :: weights(:)   !< default: equal weights
   real(kind=dp) :: min_coverage = 0.0_dp
   real(kind=dp), allocatable :: descriptor_weights(:)  !< skfolio descriptor_weights_
   real(kind=dp), allocatable :: composite_score(:, :)  !< skfolio composite_score_
contains
   procedure :: fit_impl => fwa_fit_impl
end type fixed_weighted_alpha

!> exponentially weighted least-squares regression of the matured forward idiosyncratic
!> returns on the lagged descriptor scores (skfolio EWSharpeOptimalAlpha)
type, extends(base_alpha_descriptor_composition) :: ew_sharpe_optimal_alpha
   real(kind=dp) :: half_life = 20.0_dp
   real(kind=dp) :: ridge_scale = 1.0e-6_dp
   logical :: normalize_weights = .true.
   real(kind=dp), allocatable :: coef(:)  !< skfolio coef_
   real(kind=dp), private :: decay = 0.0_dp
   real(kind=dp), allocatable, private :: ew_normal_matrix(:, :), ew_target_cross_product(:)
   integer, private :: n_valid_regression_obs = 0
contains
   procedure :: fit_impl => ewsa_fit_impl
end type ew_sharpe_optimal_alpha

!> regressor fitted on the pooled matured (descriptor scores, forward target) samples,
!> optionally calibrated to return units by an EW regression of the forward returns on the
!> uncalibrated forecasts (skfolio PredictorAlpha)
type, extends(base_alpha_descriptor_composition) :: predictor_alpha
   class(base_weighted_regressor), allocatable :: predictor
   type(cs_transformer) :: target_outlier_transformer   !< default CSWinsorizer
   type(cs_transformer) :: target_scoring_transformer   !< default passthrough
   logical :: calibrate_to_return_units = .true.
   real(kind=dp) :: half_life = 20.0_dp
   integer :: cv = 0                                    !< KFold splits; 0: None (5)
   ! fitted
   class(base_weighted_regressor), allocatable :: fitted_predictor  !< skfolio predictor_
   real(kind=dp) :: calibration_coef = 0.0_dp                      !< calibration_coef_
   type(cs_transformer) :: fitted_target_outlier_transformer, fitted_target_scoring_transformer
   logical, private :: predictor_fitted = .false.
   real(kind=dp), private :: calibration_decay = 0.0_dp, calibration_normal = 0.0_dp, &
      calibration_cross = 0.0_dp
   integer, private :: n_valid_calibration_obs = 0
contains
   procedure :: fit_impl => pa_fit_impl
end type predictor_alpha

contains

! ------------------------------------------------------------------------------------------
! BaseAlpha
! ------------------------------------------------------------------------------------------

!> fit from a clean state
subroutine alpha_fit(self, x, stat)
class(base_alpha), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: out(:, :)
self%fitted = .false.
call self%fit_impl(x, .false., .false., out, stat)
end subroutine alpha_fit

!> update the fit with new observations
subroutine alpha_partial_fit(self, x, stat)
class(base_alpha), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: out(:, :)
call self%fit_impl(x, .true., .false., out, stat)
end subroutine alpha_partial_fit

!> fit from a clean state and return the historical (out-of-sample) alphas
function alpha_fit_transform(self, x, stat) result(out)
class(base_alpha), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: out(:, :)
self%fitted = .false.
call self%fit_impl(x, .false., .true., out, stat)
end function alpha_fit_transform

function alpha_partial_fit_transform(self, x, stat) result(out)
class(base_alpha), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: out(:, :)
call self%fit_impl(x, .true., .true., out, stat)
end function alpha_partial_fit_transform

! ------------------------------------------------------------------------------------------
! BaseAlphaDescriptorComposition
! ------------------------------------------------------------------------------------------

!> validate the descriptors and resolve the transformers (first call)
subroutine composition_init_common(self, ierr, stat)
class(base_alpha_descriptor_composition), intent(inout) :: self
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
if (ierr /= 0) return
if (.not. allocated(self%descriptors)) then
   ierr = 1
   call raise_error(skf_value_error, 'descriptors cannot be empty', stat)
   return
end if
call validate_descriptor_names(self%descriptors, ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'descriptors must be nonempty unique (name, descriptor) pairs', stat)
   return
end if
if (self%forecast_unit /= forecast_unit_idio_return .and. &
   self%forecast_unit /= forecast_unit_idio_sharpe) then
   ierr = 1
   call raise_error(skf_type_error, 'forecast_unit must be of type `ForecastUnit`', stat)
   return
end if
self%fitted_descriptors = self%descriptors
self%fitted_outlier_transformer = self%outlier_transformer%resolve(cs_kind_winsorizer)
self%fitted_scoring_transformer = self%scoring_transformer%resolve(cs_kind_standard_scaler)
if (allocated(self%buffer_scores)) deallocate (self%buffer_scores)
end subroutine composition_init_common

!> descriptor scores (n_observations, n_assets, n_descriptors): each descriptor transformed,
!> outlier-treated and scored with the estimation mask as weights, then optionally neutralized
!> against the selected factor exposures and rescored
function composition_compute_scores(self, x, partial, first_call, ierr, stat) result(scores)
class(base_alpha_descriptor_composition), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial, first_call
integer, intent(inout) :: ierr
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: scores(:, :, :), w(:, :), s(:, :)
integer, allocatable :: groups(:, :)
integer :: k, nd, j
nd = size(self%fitted_descriptors)
allocate (scores(x%n_observations(), x%n_assets(), nd))
w = merge(1.0_dp, 0.0_dp, x%estimation_mask)
if (len_trim(self%transform_by_group) > 0) groups = x%get_codes(trim(self%transform_by_group))
do k = 1, nd
   associate (d => self%fitted_descriptors(k)%descriptor)
      if (partial .and. .not. first_call) then
         s = d%partial_fit_transform(x, ierr)
      else
         s = d%fit_transform(x, ierr)
      end if
   end associate
   if (ierr /= 0) then
      call raise_error(ierr, 'Descriptor '''//self%fitted_descriptors(k)%name//''' failed', &
         stat)
      return
   end if
   s = apply_cs(self%fitted_outlier_transformer, s, w, groups)
   s = apply_cs(self%fitted_scoring_transformer, s, w, groups)
   scores(:, :, k) = s
end do
if (allocated(self%neutralize_against)) then
   j = x%field_index('exposures')
   if (x%fields(j)%kind /= field_kind_3d) then
      ierr = 1
      call raise_error(skf_type_error, 'Field "exposures" must be a Field3D to neutralize '// &
         'scores', stat)
      return
   end if
   if (allocated(x%fields(j)%third_axis_groups)) then
      call neutralize_scores(self%neutralize_against, scores, x%fields(j)%values_3d, w, &
         x%fields(j)%third_axis_labels, x%fields(j)%third_axis_groups, ierr)
   else
      call neutralize_scores(self%neutralize_against, scores, x%fields(j)%values_3d, w, &
         x%fields(j)%third_axis_labels, stat=ierr)
   end if
   if (ierr /= 0) then
      call raise_error(ierr, 'neutralize_against names are neither factor nor family names', &
         stat)
      return
   end if
   if (.not. self%fitted_scoring_transformer%is_passthrough()) then
      do k = 1, nd
         scores(:, :, k) = apply_cs(self%fitted_scoring_transformer, scores(:, :, k), w, groups)
      end do
   end if
end if
end function composition_compute_scores

!> neutralize each descriptor score against the exposures of the factors (or families) named
!> in neutralize_against by cross-sectional weighted least squares (skfolio _neutralize_scores)
subroutine neutralize_scores(neutralize_against, scores, exposures, cs_weights, factor_names, &
   factor_families, stat)
character(len=*), intent(in) :: neutralize_against(:)
real(kind=dp), intent(inout) :: scores(:, :, :)
real(kind=dp), intent(in) :: exposures(:, :, :), cs_weights(:, :)
character(len=*), intent(in) :: factor_names(:)
character(len=*), intent(in), optional :: factor_families(:)
integer, intent(out), optional :: stat
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: neutralized(:, :), w_out(:, :), xs(:, :, :)
integer :: i, ierr
if (present(stat)) stat = 0
idx = expand_factor_names(neutralize_against, factor_names, factor_families, ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'neutralize_against contains an unknown factor or family name', stat)
   return
end if
if (size(idx) == 0) return
xs = exposures(:, :, idx)
do i = 1, size(scores, 3)
   call cs_neutralize(scores(:, :, i), xs, cs_weights, neutralized, w_out)
   scores(:, :, i) = neutralized
end do
end subroutine neutralize_scores

!> apply a resolved transformer with optional group codes
function apply_cs(t, x, cs_weights, cs_groups) result(y)
type(cs_transformer), intent(in) :: t
real(kind=dp), intent(in) :: x(:, :), cs_weights(:, :)
integer, allocatable, intent(in) :: cs_groups(:, :)
real(kind=dp), allocatable :: y(:, :)
if (allocated(cs_groups)) then
   y = t%fit_transform(x, cs_weights, cs_groups)
else
   y = t%fit_transform(x, cs_weights)
end if
end function apply_cs

!> rows of a, then rows of b (b alone when a is not allocated)
function vstack2(a, b) result(c)
real(kind=dp), allocatable, intent(in) :: a(:, :)
real(kind=dp), intent(in) :: b(:, :)
real(kind=dp), allocatable :: c(:, :)
if (.not. allocated(a)) then
   c = b
   return
end if
allocate (c(size(a, 1) + size(b, 1), size(b, 2)))
c(1:size(a, 1), :) = a
c(size(a, 1) + 1:, :) = b
end function vstack2

function vstack3(a, b) result(c)
real(kind=dp), allocatable, intent(in) :: a(:, :, :)
real(kind=dp), intent(in) :: b(:, :, :)
real(kind=dp), allocatable :: c(:, :, :)
if (.not. allocated(a)) then
   c = b
   return
end if
allocate (c(size(a, 1) + size(b, 1), size(b, 2), size(b, 3)))
c(1:size(a, 1), :, :) = a
c(size(a, 1) + 1:, :, :) = b
end function vstack3

function vstack_l(a, b) result(c)
logical, allocatable, intent(in) :: a(:, :)
logical, intent(in) :: b(:, :)
logical, allocatable :: c(:, :)
if (.not. allocated(a)) then
   c = b
   return
end if
allocate (c(size(a, 1) + size(b, 1), size(b, 2)))
c(1:size(a, 1), :) = a
c(size(a, 1) + 1:, :) = b
end function vstack_l

function vstack_i(a, b) result(c)
integer, allocatable, intent(in) :: a(:, :)
integer, intent(in) :: b(:, :)
integer, allocatable :: c(:, :)
if (.not. allocated(a)) then
   c = b
   return
end if
allocate (c(size(a, 1) + size(b, 1), size(b, 2)))
c(1:size(a, 1), :) = a
c(size(a, 1) + 1:, :) = b
end function vstack_i

!> combined (buffer + current) training arrays; ir, iv and groups are filled when requested
subroutine combine(self, x, scores, use_iv, ir, iv, sc, est, groups)
class(base_alpha_descriptor_composition), intent(in) :: self
type(asset_panel), intent(in) :: x
real(kind=dp), intent(in) :: scores(:, :, :)
logical, intent(in) :: use_iv
real(kind=dp), allocatable, intent(out) :: ir(:, :), iv(:, :), sc(:, :, :)
logical, allocatable, intent(out) :: est(:, :)
integer, allocatable, intent(out) :: groups(:, :)
ir = vstack2(self%buffer_idio_returns, x%get_values('idio_returns'))
if (use_iv) iv = vstack2(self%buffer_idio_variances, x%get_values('idio_variances'))
sc = vstack3(self%buffer_scores, scores)
est = vstack_l(self%buffer_estimation, x%estimation_mask)
if (len_trim(self%transform_by_group) > 0) groups = vstack_i(self%buffer_groups, &
   x%get_codes(trim(self%transform_by_group)))
end subroutine combine

!> keep the rows needed to mature future targets (skfolio _update_buffers)
subroutine update_buffers(self, ir, iv, sc, est, groups)
class(base_alpha_descriptor_composition), intent(inout) :: self
real(kind=dp), allocatable, intent(in) :: ir(:, :), iv(:, :), sc(:, :, :)
logical, intent(in) :: est(:, :)
integer, allocatable, intent(in) :: groups(:, :)
integer :: n, s
n = size(ir, 1)
s = max(0, n - (self%signal_lag + self%horizon - 1)) + 1
self%buffer_idio_returns = ir(s:n, :)
if (allocated(iv)) self%buffer_idio_variances = iv(s:n, :)
self%buffer_scores = sc(s:n, :, :)
self%buffer_estimation = est(s:n, :)
if (allocated(groups)) self%buffer_groups = groups(s:n, :)
end subroutine update_buffers

!> required fields of the descriptor alphas
subroutine validate_alpha_panel(self, x, base_fields, positive_fields, ierr, stat)
class(base_alpha_descriptor_composition), intent(inout) :: self
type(asset_panel), intent(in) :: x
character(len=*), intent(in) :: base_fields(:), positive_fields(:)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
character(len=name_len), allocatable :: req(:), pos(:)
integer :: k, n
n = size(base_fields)
if (allocated(self%neutralize_against)) n = n + 1
if (len_trim(self%transform_by_group) > 0) n = n + 1
allocate (req(n), pos(size(positive_fields)))
do k = 1, size(base_fields)
   req(k) = base_fields(k)
end do
n = size(base_fields)
if (allocated(self%neutralize_against)) then
   n = n + 1
   req(n) = 'exposures'
end if
if (len_trim(self%transform_by_group) > 0) req(n + 1) = self%transform_by_group
do k = 1, size(positive_fields)
   pos(k) = positive_fields(k)
end do
call validate_asset_panel(self, x, ierr, stat, required=req, strictly_positive_or_nan=pos, &
   reset=.not. self%fitted)
end subroutine validate_alpha_panel

! ------------------------------------------------------------------------------------------
! FixedWeightedAlpha
! ------------------------------------------------------------------------------------------

subroutine fwa_fit_impl(self, x, partial, transform, out, stat)
class(fixed_weighted_alpha), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial, transform
real(kind=dp), allocatable, intent(out) :: out(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: scores(:, :, :), ws(:, :), aw(:, :), coverage(:, :), w(:, :), &
   alphas(:, :)
integer, allocatable :: groups(:, :)
real(kind=dp) :: abs_sum
logical :: first_call, sharpe
integer :: ierr, k, nd
first_call = .not. self%fitted
sharpe = self%forecast_unit == forecast_unit_idio_sharpe
if (sharpe) then
   call validate_alpha_panel(self, x, ['idio_variances'], ['idio_variances'], ierr, stat)
else
   call validate_alpha_panel(self, x, [character(len=1) ::], [character(len=1) ::], ierr, stat)
end if
if (ierr /= 0) return
if (first_call) then
   call self%init_common(ierr, stat)
   call check_positive_real(self%forecast_scale, 'forecast_scale', ierr, stat)
   call check_unit_interval(self%min_coverage, 'min_coverage', ierr, stat)
   if (ierr /= 0) return
   nd = size(self%fitted_descriptors)
   if (.not. allocated(self%weights)) then
      self%descriptor_weights = [(1.0_dp/nd, k=1, nd)]
   else
      if (size(self%weights) /= nd) then
         call raise_error(skf_value_error, 'weights should have the same length as '// &
            'descriptors', stat)
         return
      end if
      if (.not. all(is_finite(self%weights))) then
         call raise_error(skf_value_error, 'weights should contain only finite values', stat)
         return
      end if
      abs_sum = sum(abs(self%weights))
      call check_positive_real(abs_sum, 'sum(abs(weights))', ierr, stat)
      if (ierr /= 0) return
      self%descriptor_weights = self%weights/abs_sum
   end if
end if
scores = self%compute_scores(x, partial, first_call, ierr, stat)
if (ierr /= 0) return
nd = size(self%fitted_descriptors)
allocate (ws(x%n_observations(), x%n_assets()), aw(x%n_observations(), x%n_assets()))
ws = 0.0_dp
aw = 0.0_dp
do k = 1, nd
   where (is_finite(scores(:, :, k)))
      ws = ws + self%descriptor_weights(k)*scores(:, :, k)
      aw = aw + abs(self%descriptor_weights(k))
   end where
end do
self%composite_score = safe_divide(ws, aw, fill_value=nan())
coverage = safe_divide(aw, sum(abs(self%descriptor_weights)), fill_value=0.0_dp)
where (coverage < self%min_coverage) self%composite_score = nan()
if (nd > 1 .and. .not. self%fitted_scoring_transformer%is_passthrough()) then
   w = merge(1.0_dp, 0.0_dp, x%estimation_mask)
   if (len_trim(self%transform_by_group) > 0) groups = x%get_codes(trim(self%transform_by_group))
   self%composite_score = apply_cs(self%fitted_scoring_transformer, self%composite_score, w, &
      groups)
end if
alphas = self%forecast_scale*self%composite_score
if (sharpe) alphas = alphas*sqrt(x%get_values('idio_variances'))
self%alpha = alphas(size(alphas, 1), :)
self%fitted = .true.
if (transform) out = alphas
end subroutine fwa_fit_impl

! ------------------------------------------------------------------------------------------
! EWSharpeOptimalAlpha
! ------------------------------------------------------------------------------------------

subroutine ewsa_fit_impl(self, x, partial, transform, out, stat)
class(ew_sharpe_optimal_alpha), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial, transform
real(kind=dp), allocatable, intent(out) :: out(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: scores(:, :, :), ir(:, :), iv(:, :), sc(:, :, :), fwd(:, :), &
   hist_coef(:, :)
logical, allocatable :: est(:, :)
integer, allocatable :: groups(:, :)
logical :: first_call
integer :: ierr, nd, no, na, n_comb, n_buffered, n_trainable, f, c, gap
first_call = .not. self%fitted
call validate_alpha_panel(self, x, ['idio_returns  ', 'idio_variances'], ['idio_variances'], &
   ierr, stat)
if (ierr /= 0) return
if (first_call) then
   call self%init_common(ierr, stat)
   call check_positive_integer(self%horizon, 'horizon', ierr, stat)
   call check_positive_integer(self%signal_lag, 'signal_lag', ierr, stat)
   call check_positive_real(self%half_life, 'half_life', ierr, stat)
   call check_positive_real(self%forecast_scale, 'forecast_scale', ierr, stat)
   call check_non_negative_real(self%ridge_scale, 'ridge_scale', ierr, stat)
   if (ierr /= 0) return
   nd = size(self%fitted_descriptors)
   self%decay = half_life_to_decay_factor(self%half_life)
   if (allocated(self%ew_normal_matrix)) deallocate (self%ew_normal_matrix, &
      self%ew_target_cross_product)
   allocate (self%ew_normal_matrix(nd, nd), self%ew_target_cross_product(nd))
   self%ew_normal_matrix = 0.0_dp
   self%ew_target_cross_product = 0.0_dp
   self%n_valid_regression_obs = 0
   self%coef = [(nan(), f=1, nd)]
   call clear_buffers(self)
end if
no = x%n_observations()
na = x%n_assets()
gap = self%signal_lag + self%horizon - 1
scores = self%compute_scores(x, partial, first_call, ierr, stat)
if (ierr /= 0) return
call combine(self, x, scores, .true., ir, iv, sc, est, groups)
n_comb = size(ir, 1)
n_buffered = n_comb - no
n_trainable = max(0, n_comb - gap)
if (transform) then
   allocate (out(no, na))
   out = nan()
end if
self%fitted = .true.
if (n_trainable == 0) then
   if (allocated(self%alpha)) deallocate (self%alpha)
   call update_buffers(self, ir, iv, sc, est, groups)
   return
end if
fwd = forward_mean_return(ir, horizon=self%horizon, lag=self%signal_lag)
hist_coef = ewls_update(self, iv(1:n_trainable, :), sc(1:n_trainable, :, :), &
   est(1:n_trainable, :), fwd(1:n_trainable, :))
if (transform) then
   do f = 1, no
      c = n_buffered + f
      if (c - gap >= 1 .and. c - gap <= n_trainable) &
         out(f, :) = ewsa_alpha(self, sc(c, :, :), hist_coef(c - gap, :), iv(c, :))
   end do
end if
if (self%n_valid_regression_obs == 0) then
   if (allocated(self%alpha)) deallocate (self%alpha)
else
   self%alpha = ewsa_alpha(self, scores(no, :, :), self%coef, iv(n_comb, :))
end if
call update_buffers(self, ir, iv, sc, est, groups)
end subroutine ewsa_fit_impl

subroutine clear_buffers(self)
class(base_alpha_descriptor_composition), intent(inout) :: self
if (allocated(self%buffer_idio_returns)) deallocate (self%buffer_idio_returns)
if (allocated(self%buffer_idio_variances)) deallocate (self%buffer_idio_variances)
if (allocated(self%buffer_scores)) deallocate (self%buffer_scores)
if (allocated(self%buffer_estimation)) deallocate (self%buffer_estimation)
if (allocated(self%buffer_groups)) deallocate (self%buffer_groups)
end subroutine clear_buffers

!> EW least-squares updates over the trainable observations; the coefficients after each
!> observation (NaN before the first valid one)
function ewls_update(self, iv, scores, est, fwd) result(hist)
class(ew_sharpe_optimal_alpha), intent(inout) :: self
real(kind=dp), intent(in) :: iv(:, :), scores(:, :, :), fwd(:, :)
logical, intent(in) :: est(:, :)
real(kind=dp), allocatable :: hist(:, :), target(:, :), weights(:, :), w(:), s(:, :), y(:), &
   a(:, :), b(:)
logical, allocatable :: valid_target(:, :), valid(:)
real(kind=dp) :: scale, ridge
integer :: t, nd, i, k
nd = size(scores, 3)
allocate (hist(size(iv, 1), nd))
hist = nan()
valid_target = is_finite(fwd) .and. is_finite(iv) .and. est
if (self%forecast_unit == forecast_unit_idio_sharpe) then
   target = safe_divide(fwd, sqrt(iv), fill_value=nan())
   weights = merge(1.0_dp, 0.0_dp, valid_target .and. est)
else
   target = fwd
   weights = merge(safe_divide(1.0_dp, iv, fill_value=0.0_dp), 0.0_dp, valid_target .and. est)
end if
do t = 1, size(iv, 1)
   valid = valid_target(t, :)
   do i = 1, size(valid)
      if (valid(i)) valid(i) = all(is_finite(scores(t, i, :)))
   end do
   if (any(valid)) then
      w = pack(weights(t, :), valid)
      y = pack(target(t, :), valid)
      allocate (s(size(w), nd))
      do k = 1, nd
         s(:, k) = pack(scores(t, :, k), valid)
      end do
      if (self%normalize_weights) then
         scale = sum(w)/size(w)
         if (is_finite(scale) .and. scale > 0.0_dp) w = w/scale
      end if
      w = sqrt(w)
      do k = 1, nd
         s(:, k) = s(:, k)*w
      end do
      y = y*w
      self%ew_normal_matrix = self%decay*self%ew_normal_matrix + &
         (1.0_dp - self%decay)*matmul(transpose(s), s)
      self%ew_target_cross_product = self%decay*self%ew_target_cross_product + &
         (1.0_dp - self%decay)*matmul(transpose(s), y)
      self%n_valid_regression_obs = self%n_valid_regression_obs + 1
      a = self%ew_normal_matrix
      if (self%ridge_scale > 0.0_dp) then
         ridge = 0.0_dp
         do k = 1, nd
            ridge = ridge + abs(a(k, k))
         end do
         ridge = self%ridge_scale*max(ridge/nd, epsilon(1.0_dp))
         do k = 1, nd
            a(k, k) = a(k, k) + ridge
         end do
      end if
      b = self%ew_target_cross_product
      self%coef = solve(a, b)
      deallocate (s)
   end if
   if (self%n_valid_regression_obs > 0) hist(t, :) = self%coef
end do
end function ewls_update

function ewsa_alpha(self, scores, coefficient, iv) result(a)
class(ew_sharpe_optimal_alpha), intent(in) :: self
real(kind=dp), intent(in) :: scores(:, :), coefficient(:), iv(:)
real(kind=dp), allocatable :: a(:)
a = matmul(scores, coefficient)
if (self%forecast_unit == forecast_unit_idio_sharpe) a = a*sqrt(iv)
a = self%forecast_scale*a
end function ewsa_alpha

! ------------------------------------------------------------------------------------------
! PredictorAlpha
! ------------------------------------------------------------------------------------------

subroutine pa_fit_impl(self, x, partial, transform, out, stat)
class(predictor_alpha), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial, transform
real(kind=dp), allocatable, intent(out) :: out(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: scores(:, :, :), ir(:, :), iv(:, :), sc(:, :, :), fwd(:, :), &
   target(:, :), xf(:, :), yf(:), uncal(:, :), cw(:, :), latest_iv(:)
logical, allocatable :: est(:, :), train(:)
integer, allocatable :: groups(:, :)
logical :: first_call, needs_iv, has_samples, have_uncal
integer :: ierr, no, na, nd, n_trainable, t, i, k, m
if (transform) then
   call raise_error(skf_type_error, 'PredictorAlpha does not expose fit_transform', stat)
   return
end if
first_call = .not. self%fitted
needs_iv = self%calibrate_to_return_units .or. self%forecast_unit == forecast_unit_idio_sharpe
if (needs_iv) then
   call validate_alpha_panel(self, x, ['idio_returns  ', 'idio_variances'], &
      ['idio_variances'], ierr, stat)
else
   call validate_alpha_panel(self, x, ['idio_returns'], [character(len=1) ::], ierr, stat)
end if
if (ierr /= 0) return
if (first_call) then
   call self%init_common(ierr, stat)
   call check_positive_integer(self%horizon, 'horizon', ierr, stat)
   call check_positive_integer(self%signal_lag, 'signal_lag', ierr, stat)
   call check_positive_real(self%half_life, 'half_life', ierr, stat)
   call check_positive_real(self%forecast_scale, 'forecast_scale', ierr, stat)
   if (ierr /= 0) return
   if (.not. allocated(self%predictor)) then
      call raise_error(skf_value_error, 'predictor cannot be None', stat)
      return
   end if
   if (allocated(self%fitted_predictor)) deallocate (self%fitted_predictor)
   allocate (self%fitted_predictor, source=self%predictor)
   self%fitted_target_outlier_transformer = &
      self%target_outlier_transformer%resolve(cs_kind_winsorizer)
   self%fitted_target_scoring_transformer = &
      self%target_scoring_transformer%resolve(cs_kind_passthrough)
   call clear_buffers(self)
   self%predictor_fitted = .false.
   if (self%calibrate_to_return_units) then
      self%calibration_decay = half_life_to_decay_factor(self%half_life)
      self%calibration_normal = 0.0_dp
      self%calibration_cross = 0.0_dp
      self%n_valid_calibration_obs = 0
      self%calibration_coef = nan()
   end if
else if (self%predictor_fitted) then
   call raise_error(skf_type_error, 'predictor does not support partial_fit. For online '// &
      'mode use a predictor with partial_fit. For batch mode, use fit() instead.', stat)
   return
end if
no = x%n_observations()
na = x%n_assets()
nd = size(self%fitted_descriptors)
scores = self%compute_scores(x, partial, first_call, ierr, stat)
if (ierr /= 0) return
call combine(self, x, scores, needs_iv, ir, iv, sc, est, groups)
self%fitted = .true.
n_trainable = max(0, size(ir, 1) - (self%signal_lag + self%horizon - 1))
if (needs_iv) latest_iv = iv(size(iv, 1), :)
has_samples = .false.
if (n_trainable > 0) then
   fwd = forward_mean_return(ir, horizon=self%horizon, lag=self%signal_lag)
   if (self%forecast_unit == forecast_unit_idio_sharpe) then
      target = safe_divide(fwd, sqrt(iv), fill_value=nan())
   else
      target = fwd
   end if
   cw = merge(1.0_dp, 0.0_dp, est)
   target = apply_cs(self%fitted_target_outlier_transformer, target, cw, groups)
   target = apply_cs(self%fitted_target_scoring_transformer, target, cw, groups)
   ! pooled samples in (observation, asset) row-major order
   allocate (xf(n_trainable*na, nd), yf(n_trainable*na), train(n_trainable*na))
   do t = 1, n_trainable
      do i = 1, na
         m = (t - 1)*na + i
         xf(m, :) = sc(t, i, :)
         yf(m) = target(t, i)
         train(m) = is_finite(yf(m)) .and. all(is_finite(xf(m, :))) .and. est(t, i)
      end do
   end do
   has_samples = any(train)
end if
if (.not. has_samples) then
   if (self%predictor_fitted) then
      call set_alpha(self, predict_uncalibrated(self, sc(size(sc, 1):size(sc, 1), :, :), &
         latest_iv))
   else
      if (allocated(self%alpha)) deallocate (self%alpha)
   end if
   call update_buffers(self, ir, iv, sc, est, groups)
   return
end if
have_uncal = .false.
if (self%calibrate_to_return_units) then
   call uncalibrated_before_update(self, xf, yf, train, n_trainable, na, &
      iv(1:n_trainable, :), partial, uncal, have_uncal, ierr, stat)
   if (ierr /= 0) return
end if
call self%fitted_predictor%fit(xf_rows(xf, train), pack(yf, train), &
   [(1.0_dp, k=1, count(train))])
self%predictor_fitted = .true.
if (self%calibrate_to_return_units) then
   if (.not. have_uncal) uncal = predict_uncalibrated(self, sc(1:n_trainable, :, :), &
      iv(1:n_trainable, :))
   call update_calibration(self, uncal, fwd(1:n_trainable, :), iv(1:n_trainable, :), &
      est(1:n_trainable, :))
end if
call set_alpha(self, predict_uncalibrated(self, sc(size(sc, 1):size(sc, 1), :, :), latest_iv))
call update_buffers(self, ir, iv, sc, est, groups)
end subroutine pa_fit_impl

!> rows of x selected by mask
function xf_rows(x, mask) result(y)
real(kind=dp), intent(in) :: x(:, :)
logical, intent(in) :: mask(:)
real(kind=dp), allocatable :: y(:, :)
integer :: k
allocate (y(count(mask), size(x, 2)))
do k = 1, size(x, 2)
   y(:, k) = pack(x(:, k), mask)
end do
end function xf_rows

!> predictions x coef + intercept of a fitted regressor
function predict_rows(reg, x) result(p)
class(base_weighted_regressor), intent(in) :: reg
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: p(:)
p = matmul(x, reg%coef) + reg%intercept
end function predict_rows

!> uncalibrated alpha of scores (n_t, n_assets, n_descriptors), NaN where a score is missing;
!> times sqrt(idio variance) for IDIO_SHARPE (iv(n_t, n_assets) or iv(n_assets) for n_t = 1)
function predict_uncalibrated(self, scores, iv) result(a)
class(predictor_alpha), intent(in) :: self
real(kind=dp), intent(in) :: scores(:, :, :)
real(kind=dp), intent(in), optional :: iv(..)
real(kind=dp), allocatable :: a(:, :)
real(kind=dp) :: p(1)
integer :: t, i
allocate (a(size(scores, 1), size(scores, 2)))
a = nan()
do t = 1, size(scores, 1)
   do i = 1, size(scores, 2)
      if (all(is_finite(scores(t, i, :)))) then
         p = predict_rows(self%fitted_predictor, reshape(scores(t, i, :), [1, size(scores, 3)]))
         a(t, i) = p(1)
      end if
   end do
end do
if (self%forecast_unit /= forecast_unit_idio_sharpe) return
select rank (iv)
rank (1)
   a(1, :) = a(1, :)*sqrt(iv)
rank (2)
   a = a*sqrt(iv)
end select
end function predict_uncalibrated

!> uncalibrated forecasts of the training rows before the predictor update: in-sample
!> predictions of an already fitted predictor, or KFold out-of-sample predictions on the first
!> batch fit (skfolio _predict_uncalibrated_alpha_before_update)
subroutine uncalibrated_before_update(self, xf, yf, train, n_trainable, na, iv, partial, &
   uncal, have, ierr, stat)
class(predictor_alpha), intent(inout) :: self
real(kind=dp), intent(in) :: xf(:, :), yf(:), iv(:, :)
logical, intent(in) :: train(:), partial
integer, intent(in) :: n_trainable, na
real(kind=dp), allocatable, intent(out) :: uncal(:, :)
logical, intent(out) :: have
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
class(base_weighted_regressor), allocatable :: fold
real(kind=dp), allocatable :: xs(:, :), ys(:), oos(:), flat(:)
logical, allocatable :: in_test(:)
integer :: n_splits, n_valid, k, start, size_k, j, m
ierr = 0
have = .false.
if (self%predictor_fitted) then
   block
      real(kind=dp), allocatable :: sc3(:, :, :)
      allocate (sc3(n_trainable, na, size(xf, 2)))
      do m = 1, n_trainable*na
         sc3((m - 1)/na + 1, mod(m - 1, na) + 1, :) = xf(m, :)
      end do
      uncal = predict_uncalibrated(self, sc3, iv)
   end block
   have = .true.
   return
end if
if (partial) return
n_splits = self%cv
if (n_splits == 0) n_splits = 5
n_valid = count(train)
if (n_valid >= n_splits*min_samples_per_fold) then
   xs = xf_rows(xf, train)
   ys = pack(yf, train)
   allocate (oos(n_valid), in_test(n_valid))
   start = 0
   do k = 1, n_splits
      size_k = n_valid/n_splits
      if (k <= mod(n_valid, n_splits)) size_k = size_k + 1
      in_test = .false.
      in_test(start + 1:start + size_k) = .true.
      allocate (fold, source=self%predictor)
      call fold%fit(xf_rows(xs, .not. in_test), pack(ys, .not. in_test), &
         [(1.0_dp, j=1, n_valid - size_k)])
      oos(start + 1:start + size_k) = predict_rows(fold, xs(start + 1:start + size_k, :))
      deallocate (fold)
      start = start + size_k
   end do
   allocate (flat(size(yf)))
   flat = nan()
   flat = unpack(oos, train, flat)
   allocate (uncal(n_trainable, na))
   do m = 1, n_trainable*na
      uncal((m - 1)/na + 1, mod(m - 1, na) + 1) = flat(m)
   end do
   if (self%forecast_unit == forecast_unit_idio_sharpe) uncal = uncal*sqrt(iv)
   have = .true.
   return
end if
if (self%cv /= 0) then
   ierr = 1
   call raise_error(skf_value_error, 'cv requires more valid training samples', stat)
end if
end subroutine uncalibrated_before_update

!> EW regression through the origin of the forward returns on the uncalibrated forecasts
subroutine update_calibration(self, uncal, fwd, iv, est)
class(predictor_alpha), intent(inout) :: self
real(kind=dp), intent(in) :: uncal(:, :), fwd(:, :), iv(:, :)
logical, intent(in) :: est(:, :)
logical, allocatable :: valid(:)
real(kind=dp), allocatable :: w(:), a(:), y(:)
real(kind=dp) :: scale, obs_normal, obs_cross, ridge
integer :: t
do t = 1, size(uncal, 1)
   valid = est(t, :) .and. is_finite(iv(t, :)) .and. is_finite(uncal(t, :)) .and. &
      is_finite(fwd(t, :))
   if (count(valid) < min_valid_assets_for_calibration) cycle
   w = pack(safe_divide(1.0_dp, iv(t, :), fill_value=0.0_dp), valid)
   a = pack(uncal(t, :), valid)
   y = pack(fwd(t, :), valid)
   scale = sum(w)/size(w)
   if (is_finite(scale) .and. scale > 0.0_dp) w = w/scale
   obs_normal = sum(w*a*a)
   obs_cross = sum(w*a*y)
   if (.not. is_finite(obs_normal) .or. .not. is_finite(obs_cross) .or. &
      obs_normal <= epsilon(1.0_dp)) cycle
   self%calibration_normal = self%calibration_decay*self%calibration_normal + &
      (1.0_dp - self%calibration_decay)*obs_normal
   self%calibration_cross = self%calibration_decay*self%calibration_cross + &
      (1.0_dp - self%calibration_decay)*obs_cross
   self%n_valid_calibration_obs = self%n_valid_calibration_obs + 1
   ridge = calibration_ridge_scale*max(abs(self%calibration_normal), epsilon(1.0_dp))
   self%calibration_coef = self%calibration_cross/(self%calibration_normal + ridge)
end do
end subroutine update_calibration

subroutine set_alpha(self, uncal)
class(predictor_alpha), intent(inout) :: self
real(kind=dp), intent(in) :: uncal(:, :)
if (.not. self%calibrate_to_return_units) then
   self%alpha = self%forecast_scale*uncal(1, :)
else if (is_finite(self%calibration_coef)) then
   self%alpha = self%forecast_scale*self%calibration_coef*uncal(1, :)
else
   if (allocated(self%alpha)) deallocate (self%alpha)
end if
end subroutine set_alpha

end module skf_alpha
