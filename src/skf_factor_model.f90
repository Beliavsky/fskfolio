!> Translation of skfolio/prior/_model/_factor_model.py: FactorModel, the factor model
!> decomposition of asset returns produced by TimeSeriesFactorModel and
!> CharacteristicsFactorModel (loading matrix, factor moments, idiosyncratic covariance and the
!> optional time series of exposures, factor returns and idiosyncratic returns), with the
!> factor-structured covariance square root, asset/observation selection and the
!> cross-sectional regression, exposure and idiosyncratic diagnostics (all methods except
!> plotting and enrich_asset_panel, which needs skfolio's AssetPanel container).
!>
!> Pandas outputs become arrays: Series -> vectors indexed like the observations (or factors),
!> DataFrames -> matrices whose columns are documented with each procedure.
!> Optional fields are unallocated when skfolio has None. The idiosyncratic covariance is
!> either diagonal (idio_covariance_diag) or full (idio_covariance_full).
!> Indices are 1-based; observation index arguments default to the last observation.
!>
!> Factor attribution (predicted/realized/rolling) is delegated to skf_attribution
!> (skfolio.attribution).
module skf_factor_model
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_warn, skf_value_error
use skf_prior_base, only: base_factor_structure
use skf_covariance_sqrt, only: covariance_sqrt, make_covariance_sqrt
use skf_family_constraint_basis, only: family_constraint_basis
use skf_stats, only: safe_divide, safe_cholesky, cov_to_corr, cs_spearman_correlation, &
   cs_pearson_correlation, forward_mean_return, correlation_pearson, correlation_spearman, &
   cs_weighting_benchmark, cs_weighting_regression, cs_weighting_inverse_idio_variance, &
   cs_weighting_identity
use skf_linalg, only: lu_solve, pinv, eye
use skf_linalg_extra, only: eigvalsh
use skf_attribution, only: attribution, rolling_attribution, predicted_factor_attribution, &
   realized_factor_attribution, rolling_realized_factor_attribution, &
   attr_fcb => family_constraint_basis, make_attr_fcb => make_family_constraint_basis
implicit none
private
public :: factor_model, name_len, currency_family, resolve_factor_subset, cs_kurtosis, &
   cs_skewness, lag1_autocorr, nanmean, nanstd, nanmedian

integer, parameter :: name_len = 64                    !< length of the label strings
character(len=*), parameter :: currency_family = 'currency'

!> summary column order (see factor_model%summary)
integer, parameter, public :: summary_annualized_mean = 1, summary_annualized_vol = 2, &
   summary_annualized_sharpe = 3, summary_autocorrelation = 4, summary_mean_abs_t_stat = 5, &
   summary_t_stat_exceedance_rate = 6, summary_mean_vif = 7, summary_stability = 8, &
   summary_coverage = 9

type, extends(base_factor_structure) :: factor_model
   character(len=name_len), allocatable :: observations(:)     !< (n_observations)
   character(len=name_len), allocatable :: asset_names(:)      !< (n_assets)
   character(len=name_len), allocatable :: factor_names(:)     !< (n_factors)
   character(len=name_len), allocatable :: factor_families(:)  !< (n_factors), optional
   real(kind=dp), allocatable :: loading_matrix(:, :)           !< (n_assets, n_factors)
   real(kind=dp), allocatable :: exposures(:, :, :)             !< (n_obs, n_assets, n_factors)
   real(kind=dp), allocatable :: factor_covariance(:, :)        !< (n_factors, n_factors)
   real(kind=dp), allocatable :: factor_mu(:)                   !< (n_factors)
   real(kind=dp), allocatable :: factor_returns(:, :)           !< (n_obs, n_factors)
   real(kind=dp), allocatable :: idio_covariance_diag(:)        !< (n_assets) if diagonal
   real(kind=dp), allocatable :: idio_covariance_full(:, :)     !< (n_assets, n_assets) if full
   real(kind=dp), allocatable :: idio_mu(:)                     !< (n_assets)
   real(kind=dp), allocatable :: idio_returns(:, :)             !< (n_obs, n_assets)
   real(kind=dp), allocatable :: idio_variances(:, :)           !< (n_obs, n_assets)
   integer :: exposure_lag = 1
   real(kind=dp), allocatable :: regression_weights(:, :)       !< (n_obs, n_assets)
   real(kind=dp), allocatable :: benchmark_weights(:, :)        !< (n_obs, n_assets)
   type(family_constraint_basis), allocatable :: family_constraint_basis
contains
   procedure :: n_assets => fm_n_assets
   procedure :: n_factors => fm_n_factors
   procedure :: n_observations => fm_n_observations
   procedure :: validate => fm_validate
   procedure :: idio_covariance => fm_idio_covariance
   procedure :: covariance => fm_covariance
   procedure :: covariance_sqrt => fm_covariance_sqrt
   procedure :: covariance_sqrt_struct => fm_covariance_sqrt_struct
   procedure :: select_assets => fm_select_assets
   procedure :: select_assets_model => fm_select_assets_model
   procedure :: select_observations => fm_select_observations
   procedure :: effective_loading_matrix => fm_effective_loading_matrix
   procedure :: effective_exposures => fm_effective_exposures
   procedure :: effective_factor_names => fm_effective_factor_names
   procedure :: effective_factor_families => fm_effective_factor_families
   procedure :: effective_factor_covariance => fm_effective_factor_covariance
   procedure :: factor_forecast_correlation => fm_factor_forecast_correlation
   procedure :: summary => fm_summary
   procedure :: idio_vol_ic => fm_idio_vol_ic
   procedure :: idio_vol_residual_dependence => fm_idio_vol_residual_dependence
   procedure :: idio_calibration => fm_idio_calibration
   procedure :: idio_tail_rate => fm_idio_tail_rate
   procedure :: idio_kurtosis => fm_idio_kurtosis
   procedure :: idio_skewness => fm_idio_skewness
   procedure :: idio_calibration_summary => fm_idio_calibration_summary
   procedure :: standardized_idio_returns => fm_standardized_idio_returns
   procedure :: cs_regression_scores => fm_cs_regression_scores
   procedure :: cs_regression_t_stats => fm_cs_regression_t_stats
   procedure :: cs_regression_t_stat_exceedance_rate => fm_t_stat_exceedance_rate
   procedure :: exposure_vif => fm_exposure_vif
   procedure :: exposure_condition_number => fm_exposure_condition_number
   procedure :: exposure_correlation => fm_exposure_correlation
   procedure :: exposure_ic_summary => fm_exposure_ic_summary
   procedure :: ic => fm_ic
   procedure :: exposure_stability => fm_exposure_stability
   procedure :: regression_observations => fm_regression_observations
   procedure :: reduced_factor_names => fm_reduced_factor_names
   procedure :: reduced_factor_families => fm_reduced_factor_families
   procedure :: reduced_regression_factor_names => fm_reduced_regression_factor_names
   procedure :: n_regressors => fm_n_regressors
   procedure :: resolve_cs_weighting => fm_resolve_cs_weighting
   procedure :: resolve_factor_subset => fm_resolve_factor_subset
   procedure :: predicted_attribution => fm_predicted_attribution
   procedure :: realized_attribution => fm_realized_attribution
   procedure :: rolling_realized_attribution => fm_rolling_realized_attribution
   procedure, private :: regression_data => fm_regression_data
   procedure, private :: gram_diagnostics => fm_gram_diagnostics
end type factor_model

contains

! ------------------------------------------------------------------- basic structure

integer function fm_n_assets(self)
class(factor_model), intent(in) :: self
fm_n_assets = 0
if (allocated(self%loading_matrix)) fm_n_assets = size(self%loading_matrix, 1)
end function fm_n_assets

integer function fm_n_factors(self)
class(factor_model), intent(in) :: self
fm_n_factors = 0
if (allocated(self%loading_matrix)) fm_n_factors = size(self%loading_matrix, 2)
end function fm_n_factors

integer function fm_n_observations(self)
class(factor_model), intent(in) :: self
fm_n_observations = 0
if (allocated(self%observations)) fm_n_observations = size(self%observations)
end function fm_n_observations

!> validation of the optional weight arrays (skfolio's __post_init__)
subroutine fm_validate(self, stat)
class(factor_model), intent(in) :: self
integer, intent(out), optional :: stat
if (present(stat)) stat = 0
call check_w(self%regression_weights, allocated(self%regression_weights), 'regression_weights')
call check_w(self%benchmark_weights, allocated(self%benchmark_weights), 'benchmark_weights')
contains
subroutine check_w(w, has, name)
real(kind=dp), intent(in) :: w(:, :)
logical, intent(in) :: has
character(len=*), intent(in) :: name
if (.not. has) return
if (size(w, 1) /= self%n_observations() .or. size(w, 2) /= self%n_assets()) then
   call raise_error(skf_value_error, '`'//name//'` must have shape (n_observations, n_assets).',&
      stat)
else if (.not. all(is_finite(w))) then
   call raise_error(skf_value_error, '`'//name//'` must contain only finite values.', stat)
else if (any(w < 0.0_dp)) then
   call raise_error(skf_value_error, '`'//name//'` must be non-negative.', stat)
end if
end subroutine check_w
end subroutine fm_validate

!> full idiosyncratic covariance matrix (diagonal expanded when stored as a vector)
function fm_idio_covariance(self) result(c)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: c(:, :)
integer :: i
if (allocated(self%idio_covariance_full)) then
   c = self%idio_covariance_full
else
   allocate (c(size(self%idio_covariance_diag), size(self%idio_covariance_diag)))
   c = 0.0_dp
   do i = 1, size(c, 1)
      c(i, i) = self%idio_covariance_diag(i)
   end do
end if
end function fm_idio_covariance

!> asset covariance B Sigma_f B' + idiosyncratic covariance
function fm_covariance(self) result(c)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: c(:, :)
c = matmul(self%loading_matrix, matmul(self%factor_covariance, transpose(self%loading_matrix))) &
   + self%idio_covariance()
end function fm_covariance

!> covariance square root exploiting the factor structure: systematic component
!> B_eff chol(Sigma_f,eff) and diagonal sqrt(idio) (or the Cholesky factor of a full idio)
function fm_covariance_sqrt_struct(self) result(cs)
class(factor_model), intent(in) :: self
type(covariance_sqrt) :: cs
real(kind=dp), allocatable :: systematic(:, :)
systematic = matmul(self%effective_loading_matrix(), &
   safe_cholesky(self%effective_factor_covariance()))
if (allocated(self%idio_covariance_diag)) then
   cs = make_covariance_sqrt(a1=systematic, diagonal=sqrt(self%idio_covariance_diag))
else
   cs = make_covariance_sqrt(a1=systematic, a2=safe_cholesky(self%idio_covariance_full))
end if
end function fm_covariance_sqrt_struct

!> dense covariance square root B with cov = B B' (the components of covariance_sqrt_struct
!> stacked horizontally)
function fm_covariance_sqrt(self) result(b)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: b(:, :)
type(covariance_sqrt) :: cs
cs = self%covariance_sqrt_struct()
b = cs%dense()
end function fm_covariance_sqrt

!> factor model restricted to the assets where mask is true (base_factor_structure interface)
subroutine fm_select_assets(self, mask, out, slim)
class(factor_model), intent(in) :: self
logical, intent(in) :: mask(:)
class(base_factor_structure), allocatable, intent(out) :: out
logical, intent(in), optional :: slim
integer :: i
allocate (out, source=self%select_assets_model([(i, i=1, size(mask))], mask, slim))
end subroutine fm_select_assets

!> factor model restricted to selected assets: positions(:) (1-based, duplicate-free) or a
!> mask; per-asset fields are subsetted, per-factor and time-only fields passed through.
!> With slim, exposures, idio_returns, idio_variances and benchmark_weights are dropped.
function fm_select_assets_model(self, positions, mask, slim) result(fm)
class(factor_model), intent(in) :: self
integer, intent(in), optional :: positions(:)
logical, intent(in), optional :: mask(:)
logical, intent(in), optional :: slim
type(factor_model) :: fm
integer, allocatable :: p(:)
integer :: i, j
logical :: sl
sl = .false.
if (present(slim)) sl = slim
if (present(mask)) then
   if (size(mask) /= self%n_assets()) call raise_error(skf_value_error, &
      'Boolean `assets` selector must have length n_assets.')
   p = pack([(i, i=1, size(mask))], mask)
else if (present(positions)) then
   p = positions
else
   p = [(i, i=1, self%n_assets())]
end if
if (any(p < 1 .or. p > self%n_assets())) call raise_error(skf_value_error, &
   'Integer `assets` selector contains out-of-bounds positions.')
do i = 1, size(p)
   do j = i + 1, size(p)
      if (p(i) == p(j)) call raise_error(skf_value_error, &
         '`assets` must be a duplicate-free selector.')
   end do
end do
fm = self
if (allocated(fm%asset_names)) fm%asset_names = self%asset_names(p)
fm%loading_matrix = self%loading_matrix(p, :)
if (allocated(self%idio_covariance_diag)) fm%idio_covariance_diag = self%idio_covariance_diag(p)
if (allocated(self%idio_covariance_full)) &
   fm%idio_covariance_full = self%idio_covariance_full(p, p)
if (allocated(self%idio_mu)) fm%idio_mu = self%idio_mu(p)
if (allocated(self%regression_weights)) fm%regression_weights = self%regression_weights(:, p)
if (sl) then
   if (allocated(fm%exposures)) deallocate (fm%exposures)
   if (allocated(fm%idio_returns)) deallocate (fm%idio_returns)
   if (allocated(fm%idio_variances)) deallocate (fm%idio_variances)
   if (allocated(fm%benchmark_weights)) deallocate (fm%benchmark_weights)
else
   if (allocated(self%exposures)) fm%exposures = self%exposures(:, p, :)
   if (allocated(self%idio_returns)) fm%idio_returns = self%idio_returns(:, p)
   if (allocated(self%idio_variances)) fm%idio_variances = self%idio_variances(:, p)
   if (allocated(self%benchmark_weights)) fm%benchmark_weights = self%benchmark_weights(:, p)
end if
end function fm_select_assets_model

!> factor model restricted to the observations idx(:) (1-based, strictly increasing): the
!> time-varying fields are sliced, static fields (loading matrix, moments) passed through
function fm_select_observations(self, idx, mask) result(fm)
class(factor_model), intent(in) :: self
integer, intent(in), optional :: idx(:)
logical, intent(in), optional :: mask(:)
type(factor_model) :: fm
integer, allocatable :: p(:)
integer :: i
if (present(mask)) then
   if (size(mask) /= self%n_observations()) call raise_error(skf_value_error, &
      'Boolean `observations` selector must have length n_observations.')
   p = pack([(i, i=1, size(mask))], mask)
else
   p = idx
end if
if (any(p < 1 .or. p > self%n_observations())) call raise_error(skf_value_error, &
   'Integer `observations` selector contains out-of-bounds positions.')
do i = 2, size(p)
   if (p(i) <= p(i - 1)) call raise_error(skf_value_error, '`observations` must be a '// &
      'duplicate-free subset of `self.observations` in the same relative order.')
end do
fm = self
fm%observations = self%observations(p)
if (allocated(self%exposures)) fm%exposures = self%exposures(p, :, :)
if (allocated(self%factor_returns)) fm%factor_returns = self%factor_returns(p, :)
if (allocated(self%idio_returns)) fm%idio_returns = self%idio_returns(p, :)
if (allocated(self%idio_variances)) fm%idio_variances = self%idio_variances(p, :)
if (allocated(self%regression_weights)) fm%regression_weights = self%regression_weights(p, :)
if (allocated(self%benchmark_weights)) fm%benchmark_weights = self%benchmark_weights(p, :)
if (allocated(self%family_constraint_basis)) &
   fm%family_constraint_basis = self%family_constraint_basis%select_observations(p)
end function fm_select_observations

! ------------------------------------------------------------------- effective basis

function fm_effective_loading_matrix(self) result(b)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: b(:, :)
if (allocated(self%family_constraint_basis)) then
   b = self%family_constraint_basis%reduce_loading_matrix(self%loading_matrix)
else
   b = self%loading_matrix
end if
end function fm_effective_loading_matrix

function fm_effective_exposures(self) result(e)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: e(:, :, :)
call require(allocated(self%exposures), 'effective_exposures', 'exposures')
if (allocated(self%family_constraint_basis)) then
   e = self%family_constraint_basis%reduce_exposures(self%exposures)
else
   e = self%exposures
end if
end function fm_effective_exposures

function fm_effective_factor_names(self) result(names)
class(factor_model), intent(in) :: self
character(len=name_len), allocatable :: names(:)
if (allocated(self%family_constraint_basis)) then
   names = self%family_constraint_basis%reduced_factor_names(self%factor_names)
else
   names = self%factor_names
end if
end function fm_effective_factor_names

!> factor families in the effective basis (unallocated when factor_families is not set)
function fm_effective_factor_families(self) result(names)
class(factor_model), intent(in) :: self
character(len=name_len), allocatable :: names(:)
if (.not. allocated(self%factor_families)) return
if (allocated(self%family_constraint_basis)) then
   names = self%family_constraint_basis%reduced_factor_names(self%factor_families)
else
   names = self%factor_families
end if
end function fm_effective_factor_families

function fm_effective_factor_covariance(self) result(c)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: c(:, :)
if (allocated(self%family_constraint_basis)) then
   c = self%family_constraint_basis%reduce_factor_covariance(self%factor_covariance)
else
   c = self%factor_covariance
end if
end function fm_effective_factor_covariance

!> factor return correlation forecast from factor_covariance for a subset of factors
!> (explicit names take precedence over families; all factors by default)
function fm_factor_forecast_correlation(self, factors, families) result(corr)
class(factor_model), intent(in) :: self
character(len=*), intent(in), optional :: factors(:), families(:)
real(kind=dp), allocatable :: corr(:, :)
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: std(:)
idx = self%resolve_factor_subset(factors, families)
allocate (corr(size(idx), size(idx)), std(size(idx)))
call cov_to_corr(self%factor_covariance(idx, idx), corr, std)
end function fm_factor_forecast_correlation

! ------------------------------------------------------------------- helpers

subroutine require(ok, caller, field)
logical, intent(in) :: ok
character(len=*), intent(in) :: caller, field
if (.not. ok) call raise_error(skf_value_error, '`'//caller//'` requires `'//field// &
   '` which is not available in this FactorModel. The prior estimator used to fit this '// &
   'model does not populate `'//field//'`.')
end subroutine require

!> resolve a factor subset from explicit names or families into 1-based indices
function resolve_factor_subset(factor_names, factor_families, factors, families) result(idx)
character(len=*), intent(in) :: factor_names(:)
character(len=*), intent(in), optional :: factor_families(:)
character(len=*), intent(in), optional :: factors(:), families(:)
integer, allocatable :: idx(:)
integer :: i, k
if (present(factors)) then
   allocate (idx(size(factors)))
   do i = 1, size(factors)
      k = findloc(factor_names, factors(i), dim=1)
      if (k == 0) call raise_error(skf_value_error, 'Unknown factor(s): '//trim(factors(i)))
      idx(i) = k
   end do
   return
end if
if (.not. present(families)) then
   idx = [(i, i=1, size(factor_names))]
   return
end if
if (.not. present(factor_families)) call raise_error(skf_value_error, &
   '`family_names_to_keep` was specified but `factor_families` is None.')
do i = 1, size(families)
   if (.not. any(factor_families == families(i))) call raise_error(skf_value_error, &
      'Unknown family/families: '//trim(families(i)))
end do
allocate (idx(0))
do i = 1, size(factor_names)
   if (any(families == factor_families(i))) idx = [idx, i]
end do
end function resolve_factor_subset

function fm_resolve_factor_subset(self, factors, families) result(idx)
class(factor_model), intent(in) :: self
character(len=*), intent(in), optional :: factors(:), families(:)
integer, allocatable :: idx(:)
if (allocated(self%factor_families)) then
   idx = resolve_factor_subset(self%factor_names, self%factor_families, factors, families)
else
   idx = resolve_factor_subset(self%factor_names, factors=factors, families=families)
end if
end function fm_resolve_factor_subset

function fm_reduced_factor_names(self) result(names)
class(factor_model), intent(in) :: self
character(len=name_len), allocatable :: names(:)
names = self%effective_factor_names()
end function fm_reduced_factor_names

function fm_reduced_factor_families(self) result(names)
class(factor_model), intent(in) :: self
character(len=name_len), allocatable :: names(:)
if (allocated(self%factor_families)) names = self%effective_factor_families()
end function fm_reduced_factor_families

!> mask of the reduced-basis factors estimated by cross-sectional regression (non-currency)
function regression_mask(self) result(mask)
class(factor_model), intent(in) :: self
logical, allocatable :: mask(:)
character(len=name_len), allocatable :: fam(:)
allocate (mask(size(self%reduced_factor_names())))
mask = .true.
if (allocated(self%factor_families)) then
   fam = self%reduced_factor_families()
   mask = fam /= currency_family
end if
end function regression_mask

function fm_reduced_regression_factor_names(self) result(names)
class(factor_model), intent(in) :: self
character(len=name_len), allocatable :: names(:)
names = pack(self%reduced_factor_names(), regression_mask(self))
end function fm_reduced_regression_factor_names

integer function fm_n_regressors(self)
class(factor_model), intent(in) :: self
fm_n_regressors = count(regression_mask(self))
end function fm_n_regressors

!> observations of the cross-sectional regressions (observations(exposure_lag+1:))
function fm_regression_observations(self) result(obs)
class(factor_model), intent(in) :: self
character(len=name_len), allocatable :: obs(:)
obs = self%observations(self%exposure_lag + 1:)
end function fm_regression_observations

!> cross-sectional weights (t, n) for a CSWeighting (unallocated for IDENTITY); unavailable
!> weights fall back to fallback (with a warning) when given, otherwise raise
recursive subroutine fm_resolve_cs_weighting(self, cs_weighting, weights, latest, fallback)
class(factor_model), intent(in) :: self
integer, intent(in) :: cs_weighting
real(kind=dp), allocatable, intent(out) :: weights(:, :)
logical, intent(in), optional :: latest
integer, intent(in), optional :: fallback
logical :: lt, available
integer :: fb, t
character(len=:), allocatable :: name
real(kind=dp), allocatable :: iv(:)
lt = .false.
if (present(latest)) lt = latest
fb = 0
if (present(fallback)) fb = fallback
if (fb == cs_weighting) fb = 0
select case (cs_weighting)
case (cs_weighting_identity)
   return
case (cs_weighting_benchmark)
   name = 'benchmark_weights'
   available = allocated(self%benchmark_weights)
   if (available) weights = self%benchmark_weights
case (cs_weighting_regression)
   name = 'regression_weights'
   available = allocated(self%regression_weights)
   if (available) weights = self%regression_weights
case default
   if (lt) then
      name = 'idio_covariance'
      if (allocated(self%idio_covariance_diag)) then
         iv = self%idio_covariance_diag
      else
         iv = [(self%idio_covariance_full(t, t), t=1, size(self%idio_covariance_full, 1))]
      end if
      if (any(iv <= 0.0_dp)) call raise_error(skf_value_error, 'Idiosyncratic variances '// &
         'must be positive for `cs_weighting=CSWeighting.INVERSE_IDIO_VARIANCE`.')
      allocate (weights(self%n_observations(), size(iv)))
      do t = 1, size(weights, 1)
         weights(t, :) = 1.0_dp/iv
      end do
   else
      name = 'idio_variances'
      if (.not. allocated(self%idio_variances)) call raise_error(skf_value_error, &
         '`cs_weighting=CSWeighting.INVERSE_IDIO_VARIANCE` with `latest=False` requires '// &
         '`idio_variances`.')
      if (any(self%idio_variances <= 0.0_dp)) call raise_error(skf_value_error, &
         'Idiosyncratic variances must be positive for '// &
         '`cs_weighting=CSWeighting.INVERSE_IDIO_VARIANCE`.')
      weights = 1.0_dp/self%idio_variances
   end if
   available = .true.
end select
if (.not. available) then
   if (fb /= 0) then
      call skf_warn('`cs_weighting` requires `'//name//'`, which is not available. '// &
         'Falling back to the fallback weighting.')
      call self%resolve_cs_weighting(fb, weights, latest=lt)
      return
   end if
   call raise_error(skf_value_error, '`cs_weighting` requires `'//name//'`.')
end if
end subroutine fm_resolve_cs_weighting

! ------------------------------------------------------------------- summary

!> Summary statistics of the (selected) factors, values(n_selected, 9) with columns
!> summary_annualized_mean, _vol, _sharpe, _autocorrelation, _mean_abs_t_stat,
!> _t_stat_exceedance_rate, _mean_vif, _stability, _coverage (NaN when unavailable).
subroutine fm_summary(self, values, names, factors, families, annualization_factor, &
   stability_step, stability_cs_weighting, t_stat_threshold)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable, intent(out) :: values(:, :)
character(len=name_len), allocatable, intent(out), optional :: names(:)
character(len=*), intent(in), optional :: factors(:), families(:)
real(kind=dp), intent(in), optional :: annualization_factor, t_stat_threshold
integer, intent(in), optional :: stability_step, stability_cs_weighting
real(kind=dp) :: af, thr
integer :: step, csw, nt, ns, i, j, k, t
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: fr(:, :), tst(:, :), vif(:, :), cond(:), rate(:), &
   csvar(:, :), stab(:, :), cov_ratio(:, :), e(:, :, :)
character(len=name_len), allocatable :: rnames(:), fnames(:)
logical, allocatable :: is_constant(:), in_universe(:, :)
real(kind=dp) :: ne
af = 252.0_dp
if (present(annualization_factor)) af = annualization_factor
thr = 2.0_dp
if (present(t_stat_threshold)) thr = t_stat_threshold
step = 21
if (present(stability_step)) step = stability_step
csw = cs_weighting_benchmark
if (present(stability_cs_weighting)) csw = stability_cs_weighting
call require(allocated(self%factor_returns), 'summary', 'factor_returns')
idx = self%resolve_factor_subset(factors, families)
fnames = self%factor_names(idx)
if (present(names)) names = fnames
fr = self%factor_returns(:, idx)
nt = size(fr, 1)
ns = size(idx)
allocate (values(ns, 9))
values = nan()
do j = 1, ns
   values(j, summary_annualized_mean) = nanmean(fr(:, j))*af
   values(j, summary_annualized_vol) = nanstd(fr(:, j), 1)*sqrt(af)
   values(j, summary_annualized_sharpe) = safe_divide(values(j, 1), values(j, 2), nan())
end do
if (nt > 1) values(:, summary_autocorrelation) = lag1_autocorr(fr)
if (allocated(self%exposures) .and. allocated(self%idio_returns)) then
   call self%gram_diagnostics(tst, vif, cond)
   rate = self%cs_regression_t_stat_exceedance_rate(thr)
   rnames = self%reduced_regression_factor_names()
   do j = 1, ns
      k = findloc(rnames, fnames(j), dim=1)
      if (k > 0) then
         values(j, summary_mean_abs_t_stat) = nanmean(abs(tst(:, k)))
         values(j, summary_t_stat_exceedance_rate) = rate(k)
         values(j, summary_mean_vif) = nanmean(vif(:, k))
      end if
   end do
end if
if (allocated(self%exposures)) then
   if (allocated(self%regression_weights)) then
      in_universe = self%regression_weights > 0.0_dp
   else
      allocate (in_universe(size(self%exposures, 1), size(self%exposures, 2)))
      in_universe = .true.
   end if
   allocate (cov_ratio(size(self%exposures, 1), ns))
   do j = 1, ns
      do t = 1, size(self%exposures, 1)
         ne = count(in_universe(t, :))
         cov_ratio(t, j) = safe_divide(real(count(is_finite(self%exposures(t, :, idx(j))) &
            .and. in_universe(t, :)), dp), ne, 0.0_dp)
      end do
      values(j, summary_coverage) = nanmean(cov_ratio(:, j))
   end do
   e = self%exposures(:, :, idx)
   allocate (csvar(nt, ns), is_constant(ns))
   do j = 1, ns
      do t = 1, size(e, 1)
         csvar(t, j) = nanvar0(e(t, :, j))
      end do
      is_constant(j) = nanmax(csvar(:, j)) < 1.0e-12_dp
   end do
   if (size(e, 1) > step) then
      stab = self%exposure_stability(e, step, csw)
      do j = 1, ns
         if (is_constant(j)) stab(:, j) = 1.0_dp
         values(j, summary_stability) = nanmedian(stab(:, j))
      end do
   else
      do j = 1, ns
         values(j, summary_stability) = merge(1.0_dp, nan(), is_constant(j))
      end do
   end if
end if
i = 0
end subroutine fm_summary

! ------------------------------------------------------------------- idiosyncratic

!> z = idio_returns / sqrt(max(idio_variances, 0)) (NaN where undefined)
function fm_standardized_idio_returns(self) result(z)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: z(:, :)
call require(allocated(self%idio_returns), 'standardized_idio_returns', 'idio_returns')
call require(allocated(self%idio_variances), 'standardized_idio_returns', 'idio_variances')
z = safe_divide(self%idio_returns, sqrt(max(self%idio_variances, 0.0_dp)), nan())
where (is_nan(self%idio_variances)) z = nan()
end function fm_standardized_idio_returns

!> Spearman IC of predicted idio volatility at t and |idio return| at t+1, indexed by
!> observations(2:)
function fm_idio_vol_ic(self) result(ic)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: ic(:)
real(kind=dp), allocatable :: pv(:, :), an(:, :)
integer :: n
call require(allocated(self%idio_returns), 'idio_vol_ic', 'idio_returns')
call require(allocated(self%idio_variances), 'idio_vol_ic', 'idio_variances')
n = size(self%idio_returns, 1)
pv = predicted_vol(self%idio_variances(1:n - 1, :))
an = abs(self%idio_returns(2:n, :))
ic = cs_spearman_correlation(pv, an, dim=2, min_count=5)
end function fm_idio_vol_ic

function predicted_vol(v) result(pv)
real(kind=dp), intent(in) :: v(:, :)
real(kind=dp), allocatable :: pv(:, :)
pv = sqrt(max(v, 0.0_dp))
where (is_nan(v)) pv = nan()
end function predicted_vol

!> Spearman correlation of predicted idio volatility at t and |z| at t+1
function fm_idio_vol_residual_dependence(self) result(ic)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: ic(:)
real(kind=dp), allocatable :: pv(:, :), an(:, :)
integer :: n
call require(allocated(self%idio_returns), 'idio_vol_residual_dependence', 'idio_returns')
call require(allocated(self%idio_variances), 'idio_vol_residual_dependence', 'idio_variances')
n = size(self%idio_returns, 1)
pv = predicted_vol(self%idio_variances(1:n - 1, :))
an = abs(self%idio_returns(2:n, :))
an = safe_divide(an, pv, nan())
where (is_nan(pv)) an = nan()
ic = cs_spearman_correlation(pv, an, dim=2, min_count=5)
end function fm_idio_vol_residual_dependence

!> cross-sectional std (ddof=1) of the standardized idiosyncratic returns per observation
function fm_idio_calibration(self) result(s)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: s(:)
real(kind=dp), allocatable :: z(:, :)
integer :: t
z = self%standardized_idio_returns()
allocate (s(size(z, 1)))
do t = 1, size(z, 1)
   s(t) = nanstd(z(t, :), 1)
end do
end function fm_idio_calibration

!> fraction of finite standardized idiosyncratic returns with |z| > threshold (default 3)
function fm_idio_tail_rate(self, threshold) result(r)
class(factor_model), intent(in) :: self
real(kind=dp), intent(in), optional :: threshold
real(kind=dp), allocatable :: r(:)
real(kind=dp), allocatable :: z(:, :)
real(kind=dp) :: thr
integer :: t
thr = 3.0_dp
if (present(threshold)) thr = threshold
z = self%standardized_idio_returns()
allocate (r(size(z, 1)))
do t = 1, size(z, 1)
   r(t) = safe_divide(real(count(abs(z(t, :)) > thr .and. is_finite(z(t, :))), dp), &
      real(count(is_finite(z(t, :))), dp), nan())
end do
end function fm_idio_tail_rate

function fm_idio_kurtosis(self) result(k)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: k(:)
k = cs_kurtosis(self%standardized_idio_returns())
end function fm_idio_kurtosis

function fm_idio_skewness(self) result(k)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: k(:)
k = cs_skewness(self%standardized_idio_returns())
end function fm_idio_skewness

!> [mean_cs_std, median_cs_std, mean_cs_excess_kurtosis, mean_cs_skewness,
!>  mean_tail_rate_3sigma]
function fm_idio_calibration_summary(self) result(s)
class(factor_model), intent(in) :: self
real(kind=dp) :: s(5)
real(kind=dp), allocatable :: c(:)
c = self%idio_calibration()
s(1) = nanmean(c)
s(2) = nanmedian(c)
s(3) = nanmean(self%idio_kurtosis())
s(4) = nanmean(self%idio_skewness())
s(5) = nanmean(self%idio_tail_rate())
end function fm_idio_calibration_summary

!> cross-sectional bias-corrected excess kurtosis per row (NaN with fewer than 4 values)
function cs_kurtosis(z) result(k)
real(kind=dp), intent(in) :: z(:, :)
real(kind=dp), allocatable :: k(:)
real(kind=dp) :: n, m, m2, m4, raw
integer :: t
allocate (k(size(z, 1)))
k = nan()
do t = 1, size(z, 1)
   n = count(is_finite(z(t, :)))
   if (n < 4) cycle
   m = sum(z(t, :), mask=is_finite(z(t, :)))/n
   m2 = sum((z(t, :) - m)**2, mask=is_finite(z(t, :)))/n
   m4 = sum((z(t, :) - m)**4, mask=is_finite(z(t, :)))/n
   raw = m4/m2**2 - 3.0_dp
   k(t) = ((n + 1)*raw + 6)*(n - 1)/((n - 2)*(n - 3))
end do
end function cs_kurtosis

!> cross-sectional bias-corrected skewness per row (NaN with fewer than 3 values)
function cs_skewness(z) result(k)
real(kind=dp), intent(in) :: z(:, :)
real(kind=dp), allocatable :: k(:)
real(kind=dp) :: n, m, m2, m3
integer :: t
allocate (k(size(z, 1)))
k = nan()
do t = 1, size(z, 1)
   n = count(is_finite(z(t, :)))
   if (n < 3) cycle
   m = sum(z(t, :), mask=is_finite(z(t, :)))/n
   m2 = sum((z(t, :) - m)**2, mask=is_finite(z(t, :)))/n
   m3 = sum((z(t, :) - m)**3, mask=is_finite(z(t, :)))/n
   k(t) = m3/m2**1.5_dp*sqrt(n*(n - 1))/(n - 2)
end do
end function cs_skewness

! ------------------------------------------------------------------- regression diagnostics

!> lag-aligned data of the cross-sectional regressions (reduced basis, non-currency factors)
subroutine fm_regression_data(self, x, f, e, w, has_w)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable, intent(out) :: x(:, :, :), f(:, :), e(:, :), w(:, :)
logical, intent(out) :: has_w
integer :: lag, n
logical, allocatable :: mask(:)
type(family_constraint_basis) :: bl
call require(allocated(self%exposures), 'cs_regression_scores', 'exposures')
call require(allocated(self%factor_returns), 'cs_regression_scores', 'factor_returns')
call require(allocated(self%idio_returns), 'cs_regression_scores', 'idio_returns')
lag = self%exposure_lag
n = size(self%exposures, 1)
x = self%exposures(1:n - lag, :, :)
f = self%factor_returns(lag + 1:, :)
e = self%idio_returns(lag + 1:, :)
has_w = allocated(self%regression_weights)
if (has_w) w = self%regression_weights(lag + 1:, :)
if (allocated(self%family_constraint_basis)) then
   if (lag > 0) then
      bl = self%family_constraint_basis%slice_observations(1, &
         self%family_constraint_basis%n_observations() - lag)
   else
      bl = self%family_constraint_basis
   end if
   x = bl%reduce_exposures(x)
   f = self%family_constraint_basis%reduce_factor_returns(f)
end if
mask = regression_mask(self)
if (.not. all(mask)) then
   x = x(:, :, pack([(n, n=1, size(mask))], mask))
   f = f(:, pack([(n, n=1, size(mask))], mask))
end if
if (size(f, 2) == 0) call raise_error(skf_value_error, 'No cross-sectional regression '// &
   'factors are available. Currency factors are direct factors and do not have regression '// &
   'diagnostics.')
end subroutine fm_regression_data

!> per-regression t-statistics, VIF (n_reg_obs, n_regressors) and condition numbers
subroutine fm_gram_diagnostics(self, t_stats, vif, condition_number)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable, intent(out) :: t_stats(:, :), vif(:, :), condition_number(:)
real(kind=dp), allocatable :: x(:, :, :), f(:, :), e(:, :), w(:, :), ew(:), xw(:, :), &
   g(:, :), gi(:, :), ev(:)
logical, allocatable :: em(:)
logical :: has_w, ok
real(kind=dp) :: rss, dof
integer :: nt, na, k, t, i
call self%regression_data(x, f, e, w, has_w)
nt = size(x, 1)
na = size(x, 2)
k = size(x, 3)
allocate (t_stats(nt, k), vif(nt, k), condition_number(nt), gi(k, k))
t_stats = nan()
vif = nan()
condition_number = nan()
do t = 1, nt
   em = is_finite(e(t, :))
   do i = 1, na
      em(i) = em(i) .and. all(is_finite(x(t, i, :)))
   end do
   if (has_w) then
      em = em .and. w(t, :) > 0.0_dp
      ew = merge(w(t, :), 0.0_dp, em)
   else
      ew = merge(1.0_dp, 0.0_dp, em)
   end if
   rss = sum(ew*merge(e(t, :), 0.0_dp, em)**2)
   allocate (xw(na, k))
   do i = 1, k
      xw(:, i) = merge(x(t, :, i), 0.0_dp, em)*sqrt(ew)
   end do
   g = matmul(transpose(xw), xw)
   deallocate (xw)
   dof = count(em) - k
   if (dof <= 0.0_dp) cycle
   call lu_solve(g, eye(k), gi, ok)
   if (.not. ok) gi = pinv(g)
   do i = 1, k
      vif(t, i) = g(i, i)*gi(i, i)
   end do
   ev = abs(eigvalsh(g))
   condition_number(t) = maxval(ev)/minval(ev)
   if (all(is_finite(f(t, :)))) then
      do i = 1, k
         associate (se => sqrt(max(rss/dof*gi(i, i), 0.0_dp)))
            if (se > 0.0_dp) t_stats(t, i) = f(t, i)/se
         end associate
      end do
   end if
end do
end subroutine fm_gram_diagnostics

!> cross-sectional regression scores (n_obs - exposure_lag, 4): r2, adjusted_r2, aic, bic
function fm_cs_regression_scores(self) result(s)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: s(:, :)
real(kind=dp), allocatable :: x(:, :, :), f(:, :), e(:, :), w(:, :), ar(:), ew(:), nw(:)
logical, allocatable :: em(:)
logical :: has_w
real(kind=dp) :: rss, mean, tss, r2, nv, logm
integer :: nt, na, k, t, i
call self%regression_data(x, f, e, w, has_w)
nt = size(x, 1)
na = size(x, 2)
k = self%n_regressors()
allocate (s(nt, 4), ar(na))
s = nan()
do t = 1, nt
   do i = 1, na
      ar(i) = sum(x(t, i, :)*f(t, :)) + e(t, i)
   end do
   em = is_finite(ar)
   if (has_w) then
      em = em .and. w(t, :) > 0.0_dp
      ew = merge(w(t, :), 0.0_dp, em)
   else
      ew = merge(1.0_dp, 0.0_dp, em)
   end if
   nv = count(em)
   nw = safe_divide(ew, sum(ew), 0.0_dp)
   rss = sum(nw*merge(e(t, :), 0.0_dp, em)**2)
   mean = sum(nw*merge(ar, 0.0_dp, em))
   tss = sum(nw*(merge(ar, 0.0_dp, em) - mean)**2)
   r2 = 1.0_dp - safe_divide(rss, tss, nan())
   s(t, 1) = r2
   if (nv > k + 1) s(t, 2) = 1.0_dp - (1.0_dp - r2)*(nv - 1)/(nv - k - 1)
   if (nv > k) then
      if (rss > 0.0_dp) then
         logm = log(rss)
      else if (rss == 0.0_dp) then
         logm = -huge(1.0_dp)
      else
         logm = nan()
      end if
      s(t, 3) = nv*logm + 2*k
      s(t, 4) = nv*logm + k*log(nv)
   end if
end do
end function fm_cs_regression_scores

!> t-statistics of the cross-sectional regression coefficients (n_obs - lag, n_regressors)
function fm_cs_regression_t_stats(self) result(ts)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: ts(:, :)
real(kind=dp), allocatable :: vif(:, :), cond(:)
call self%gram_diagnostics(ts, vif, cond)
end function fm_cs_regression_t_stats

!> fraction of observations with |t| > threshold (default 2) per regression factor
function fm_t_stat_exceedance_rate(self, threshold) result(r)
class(factor_model), intent(in) :: self
real(kind=dp), intent(in), optional :: threshold
real(kind=dp), allocatable :: r(:)
real(kind=dp), allocatable :: ts(:, :), vif(:, :), cond(:)
real(kind=dp) :: thr
integer :: j
thr = 2.0_dp
if (present(threshold)) thr = threshold
call self%gram_diagnostics(ts, vif, cond)
allocate (r(size(ts, 2)))
do j = 1, size(ts, 2)
   r(j) = safe_divide(real(count(abs(ts(:, j)) > thr .and. is_finite(ts(:, j))), dp), &
      real(count(is_finite(ts(:, j))), dp), 0.0_dp)
end do
end function fm_t_stat_exceedance_rate

!> variance inflation factors of the exposure design (n_obs - lag, n_regressors)
function fm_exposure_vif(self) result(vif)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: vif(:, :)
real(kind=dp), allocatable :: ts(:, :), cond(:)
call self%gram_diagnostics(ts, vif, cond)
end function fm_exposure_vif

!> condition number of the exposure Gram matrix per regression (n_obs - lag)
function fm_exposure_condition_number(self) result(cond)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable :: cond(:)
real(kind=dp), allocatable :: ts(:, :), vif(:, :)
call self%gram_diagnostics(ts, vif, cond)
end function fm_exposure_condition_number

!> time-average pairwise (weighted) correlation matrix of the factor exposures; pairs with
!> degenerate cross-sectional variance are 0 by convention, never estimable pairs NaN
function fm_exposure_correlation(self, factors, families, cs_weighting) result(corr)
class(factor_model), intent(in) :: self
character(len=*), intent(in), optional :: factors(:), families(:)
integer, intent(in), optional :: cs_weighting
real(kind=dp), allocatable :: corr(:, :)
real(kind=dp), parameter :: eps = 1.0e-12_dp, rel_tol = 1.0e-9_dp
integer, allocatable :: idx(:)
real(kind=dp), allocatable :: e(:, :, :), w(:, :), wt(:), sum_c(:, :), ce(:, :)
integer, allocatable :: cnt(:, :)
logical, allocatable :: fin(:, :), deg_any(:, :)
logical :: has_w, insufficient, degenerate
real(kind=dp) :: ws, wsk, wsl, wssk, wssl, cross, cov, vk, vl, pc
integer :: csw, nt, na, ns, t, k, l, nv
csw = cs_weighting_benchmark
if (present(cs_weighting)) csw = cs_weighting
call require(allocated(self%exposures), 'exposure_correlation', 'exposures')
idx = self%resolve_factor_subset(factors, families)
e = self%exposures(:, :, idx)
call self%resolve_cs_weighting(csw, w, latest=.false., fallback=cs_weighting_identity)
has_w = allocated(w)
nt = size(e, 1)
na = size(e, 2)
ns = size(idx)
allocate (sum_c(ns, ns), cnt(ns, ns), deg_any(ns, ns), fin(na, ns), ce(na, ns))
sum_c = 0.0_dp
cnt = 0
deg_any = .false.
do t = 1, nt
   fin = is_finite(e(t, :, :))
   ce = merge(e(t, :, :), 0.0_dp, fin)
   if (has_w) then
      wt = w(t, :)
   else
      wt = [(1.0_dp, k=1, na)]
   end if
   do l = 1, ns
      do k = 1, ns
         nv = count(fin(:, k) .and. fin(:, l))
         ws = sum(merge(wt, 0.0_dp, fin(:, k) .and. fin(:, l)))
         wsk = sum(wt*ce(:, k)*merge(1.0_dp, 0.0_dp, fin(:, l)))
         wsl = sum(wt*ce(:, l)*merge(1.0_dp, 0.0_dp, fin(:, k)))
         wssk = sum(wt*ce(:, k)**2*merge(1.0_dp, 0.0_dp, fin(:, l)))
         wssl = sum(wt*ce(:, l)**2*merge(1.0_dp, 0.0_dp, fin(:, k)))
         cross = sum(wt*ce(:, k)*ce(:, l))
         cov = cross - safe_divide(wsk*wsl, ws, nan())
         vk = wssk - safe_divide(wsk**2, ws, nan())
         vl = wssl - safe_divide(wsl**2, ws, nan())
         if (.not. is_nan(vk)) vk = max(vk, 0.0_dp)
         if (.not. is_nan(vl)) vl = max(vl, 0.0_dp)
         pc = safe_divide(cov, sqrt(vk*vl), nan(), eps)
         if (is_nan(vk) .or. is_nan(vl)) pc = nan()
         insufficient = nv < 3
         degenerate = (vk <= eps + rel_tol*wssk) .or. (vl <= eps + rel_tol*wssl)
         if (insufficient .or. degenerate) pc = nan()
         if (degenerate .and. .not. insufficient) deg_any(k, l) = .true.
         if (.not. is_nan(pc)) then
            sum_c(k, l) = sum_c(k, l) + pc
            cnt(k, l) = cnt(k, l) + 1
         end if
      end do
   end do
end do
allocate (corr(ns, ns))
do l = 1, ns
   do k = 1, ns
      if (cnt(k, l) > 0) then
         corr(k, l) = sum_c(k, l)/cnt(k, l)
      else if (deg_any(k, l)) then
         corr(k, l) = 0.0_dp
      else
         corr(k, l) = nan()
      end if
   end do
   corr(l, l) = 1.0_dp
end do
end function fm_exposure_correlation

!> predictive information coefficient of exposures at t with the forward mean return from t+1
!> to t+horizon, ic(n_pairs, n_selected); obs_offset gives the observation of ic(1, :)
!> (observations(obs_offset + i) for row i)
subroutine fm_ic(self, ic, obs_offset, correlation_method, horizon, factor_indices, &
   reduced_basis)
class(factor_model), intent(in) :: self
real(kind=dp), allocatable, intent(out) :: ic(:, :)
integer, intent(out), optional :: obs_offset
integer, intent(in), optional :: correlation_method, horizon
integer, intent(in), optional :: factor_indices(:)
logical, intent(in), optional :: reduced_basis
real(kind=dp), allocatable :: ar(:, :), fwd(:, :), ex(:, :, :), win(:, :, :), w(:, :)
integer :: cm, h, lag, n, start_t, n_pairs, t, i, k
integer, allocatable :: idx(:)
logical :: rb
cm = correlation_spearman
if (present(correlation_method)) cm = correlation_method
h = 1
if (present(horizon)) h = horizon
rb = .false.
if (present(reduced_basis)) rb = reduced_basis
call require(allocated(self%exposures), '_ic', 'exposures')
call require(allocated(self%factor_returns), '_ic', 'factor_returns')
call require(allocated(self%idio_returns), '_ic', 'idio_returns')
if (h < 1) call raise_error(skf_value_error, '`horizon` must be >= 1.')
lag = self%exposure_lag
n = size(self%exposures, 1)
allocate (ar(n - lag, size(self%exposures, 2)))
do t = 1, n - lag
   do i = 1, size(ar, 2)
      ar(t, i) = sum(self%exposures(t, i, :)*self%factor_returns(t + lag, :)) + &
         self%idio_returns(t + lag, i)
   end do
end do
start_t = max(0, lag - 1)
n_pairs = n - h - start_t
if (n_pairs < 1) call raise_error(skf_value_error, &
   'Not enough observations for the horizon with the exposure lag.')
fwd = forward_mean_return(ar, horizon=h, lag=max(1 - lag, 0))
fwd = fwd(1:n_pairs, :)
if (rb .and. allocated(self%family_constraint_basis)) then
   ex = self%family_constraint_basis%reduce_exposures(self%exposures)
else
   ex = self%exposures
end if
if (present(factor_indices)) then
   idx = factor_indices
else
   idx = [(k, k=1, size(ex, 3))]
end if
win = ex(start_t + 1:start_t + n_pairs, :, idx)
allocate (ic(n_pairs, size(idx)))
if (cm == correlation_spearman) then
   do k = 1, size(idx)
      ic(:, k) = cs_spearman_correlation(fwd, win(:, :, k), dim=2)
   end do
else
   if (allocated(self%regression_weights)) then
      w = self%regression_weights(start_t + 1:start_t + n_pairs, :)
      ic = cs_pearson_correlation(fwd, win, weight_matrix=w)
   else
      ic = cs_pearson_correlation(fwd, win)
   end if
end if
if (present(obs_offset)) obs_offset = start_t
end subroutine fm_ic

!> exposure information coefficient summary (n_selected, 4): mean_ic, std_ic, ic_ir, hit_rate
function fm_exposure_ic_summary(self, correlation_method, horizon, factors, families) result(s)
class(factor_model), intent(in) :: self
integer, intent(in), optional :: correlation_method, horizon
character(len=*), intent(in), optional :: factors(:), families(:)
real(kind=dp), allocatable :: s(:, :)
real(kind=dp), allocatable :: ic(:, :)
integer, allocatable :: idx(:)
integer :: j
idx = self%resolve_factor_subset(factors, families)
call self%ic(ic, correlation_method=correlation_method, horizon=horizon, factor_indices=idx)
allocate (s(size(idx), 4))
do j = 1, size(idx)
   s(j, 1) = nanmean(ic(:, j))
   s(j, 2) = nanstd(ic(:, j), 1)
   s(j, 3) = safe_divide(s(j, 1), s(j, 2), nan())
   s(j, 4) = real(count(ic(:, j) > 0.0_dp .and. is_finite(ic(:, j))), dp)/size(ic, 1)
end do
end function fm_exposure_ic_summary

!> weighted cross-sectional correlation of the exposures e(t, n, k) between t and t + step,
!> (n_obs - step, k)
function fm_exposure_stability(self, e, step, cs_weighting) result(st)
class(factor_model), intent(in) :: self
real(kind=dp), intent(in) :: e(:, :, :)
integer, intent(in), optional :: step, cs_weighting
real(kind=dp), allocatable :: st(:, :)
real(kind=dp), allocatable :: w(:, :)
integer :: s, csw, n, k
s = 21
if (present(step)) s = step
csw = cs_weighting_benchmark
if (present(cs_weighting)) csw = cs_weighting
call self%resolve_cs_weighting(csw, w, latest=.false., fallback=cs_weighting_identity)
n = size(e, 1)
allocate (st(n - s, size(e, 3)))
do k = 1, size(e, 3)
   if (allocated(w)) then
      st(:, k) = cs_pearson_correlation(e(1:n - s, :, k), e(s + 1:n, :, k), dim=2, &
         weight_matrix=w(1:n - s, :))
   else
      st(:, k) = cs_pearson_correlation(e(1:n - s, :, k), e(s + 1:n, :, k), dim=2)
   end if
end do
end function fm_exposure_stability

! ------------------------------------------------------------------- attribution

!> dense family basis of skf_attribution from the compact FamilyConstraintBasis
function attribution_basis(self) result(ab)
class(factor_model), intent(in) :: self
type(attr_fcb) :: ab
integer, allocatable :: family_of(:), dropped(:)
integer :: f
allocate (family_of(self%family_constraint_basis%n_full_factors))
family_of = 0
dropped = self%family_constraint_basis%dropped_full_indices()
do f = 1, self%family_constraint_basis%n_constraints()
   family_of(self%family_constraint_basis%family_constraints(f)%full_factor_indices) = f
end do
ab = make_attr_fcb(family_of, dropped, self%family_constraint_basis%constraint_ratios)
end function attribution_basis

function asset_labels(self) result(an)
class(factor_model), intent(in) :: self
character(len=name_len), allocatable :: an(:)
integer :: i
if (allocated(self%asset_names)) then
   an = self%asset_names
else
   allocate (an(self%n_assets()))
   do i = 1, size(an)
      write (an(i), '(a,i0)') 'x', i - 1
   end do
end if
end function asset_labels

!> ex-ante (predicted) factor volatility and return attribution
!> (skfolio.attribution.predicted_factor_attribution through skf_attribution)
subroutine fm_predicted_attribution(self, attr, weights, annualization_factor, &
   compute_asset_breakdowns, stat)
class(factor_model), intent(in) :: self
type(attribution), intent(out) :: attr
real(kind=dp), intent(in) :: weights(:)
real(kind=dp), intent(in), optional :: annualization_factor
logical, intent(in), optional :: compute_asset_breakdowns
integer, intent(out), optional :: stat
character(len=name_len), allocatable :: an(:)
an = asset_labels(self)
if (allocated(self%idio_covariance_diag)) then
   call predicted_factor_attribution(attr, weights, self%loading_matrix, &
      self%factor_covariance, an, self%factor_names, idio_variances=self%idio_covariance_diag, &
      factor_families=self%factor_families, factor_mu=self%factor_mu, idio_mu=self%idio_mu, &
      annualization_factor=annualization_factor, &
      compute_asset_breakdowns=compute_asset_breakdowns, stat=stat)
else
   call predicted_factor_attribution(attr, weights, self%loading_matrix, &
      self%factor_covariance, an, self%factor_names, &
      idio_covariance=self%idio_covariance_full, factor_families=self%factor_families, &
      factor_mu=self%factor_mu, idio_mu=self%idio_mu, &
      annualization_factor=annualization_factor, &
      compute_asset_breakdowns=compute_asset_breakdowns, stat=stat)
end if
end subroutine fm_predicted_attribution

!> check the inputs of the realized attributions; uncertainty (default true) requires
!> regression_weights and idio_variances
logical function attribution_uncertainty(self, caller, compute_uncertainty, stat) result(unc)
class(factor_model), intent(in) :: self
character(len=*), intent(in) :: caller
logical, intent(in), optional :: compute_uncertainty
integer, intent(out), optional :: stat
if (present(stat)) stat = 0
call require(allocated(self%factor_returns), caller, 'factor_returns')
call require(allocated(self%exposures), caller, 'exposures')
call require(allocated(self%idio_returns), caller, 'idio_returns')
unc = .true.
if (present(compute_uncertainty)) unc = compute_uncertainty
if (unc .and. .not. (allocated(self%regression_weights) .and. &
   allocated(self%idio_variances))) call raise_error(skf_value_error, &
   '`compute_uncertainty=True` requires both `regression_weights` and `idio_variances` to '// &
   'be available in the factor model.', stat)
end function attribution_uncertainty

!> realized (ex-post) factor attribution with weights(n_assets) or weights_2d(n_obs, n_assets)
!> (skfolio.attribution.realized_factor_attribution through skf_attribution)
subroutine fm_realized_attribution(self, attr, portfolio_returns, weights, weights_2d, &
   annualization_factor, compute_asset_breakdowns, compute_uncertainty, stat)
class(factor_model), intent(in) :: self
type(attribution), intent(out) :: attr
real(kind=dp), intent(in) :: portfolio_returns(:)
real(kind=dp), intent(in), optional :: weights(:), weights_2d(:, :)
real(kind=dp), intent(in), optional :: annualization_factor
logical, intent(in), optional :: compute_asset_breakdowns, compute_uncertainty
integer, intent(out), optional :: stat
logical :: unc
integer :: ierr
unc = attribution_uncertainty(self, 'realized_attribution', compute_uncertainty, ierr)
if (ierr /= 0) then
   call raise_error(ierr, '`compute_uncertainty=True` requires both `regression_weights` '// &
      'and `idio_variances` to be available in the factor model.', stat)
   return
end if
if (.not. unc) then
   call realized_factor_attribution(attr, asset_labels(self), self%factor_names, &
      self%factor_returns, portfolio_returns, self%idio_returns, exposures_3d=self%exposures, &
      weights=weights, weights_2d=weights_2d, factor_families=self%factor_families, &
      exposure_lag=self%exposure_lag, annualization_factor=annualization_factor, &
      compute_asset_breakdowns=compute_asset_breakdowns, compute_uncertainty=.false., &
      stat=stat)
else if (allocated(self%family_constraint_basis)) then
   call realized_factor_attribution(attr, asset_labels(self), self%factor_names, &
      self%factor_returns, portfolio_returns, self%idio_returns, exposures_3d=self%exposures, &
      weights=weights, weights_2d=weights_2d, factor_families=self%factor_families, &
      exposure_lag=self%exposure_lag, idio_variances=self%idio_variances, &
      regression_weights=self%regression_weights, family_basis=attribution_basis(self), &
      annualization_factor=annualization_factor, &
      compute_asset_breakdowns=compute_asset_breakdowns, compute_uncertainty=.true., stat=stat)
else
   call realized_factor_attribution(attr, asset_labels(self), self%factor_names, &
      self%factor_returns, portfolio_returns, self%idio_returns, exposures_3d=self%exposures, &
      weights=weights, weights_2d=weights_2d, factor_families=self%factor_families, &
      exposure_lag=self%exposure_lag, idio_variances=self%idio_variances, &
      regression_weights=self%regression_weights, annualization_factor=annualization_factor, &
      compute_asset_breakdowns=compute_asset_breakdowns, compute_uncertainty=.true., stat=stat)
end if
end subroutine fm_realized_attribution

!> rolling realized factor attribution over windows of window_size (default 60) advancing
!> by step (default 21) (skfolio.attribution.rolling_realized_factor_attribution)
subroutine fm_rolling_realized_attribution(self, res, portfolio_returns, weights, weights_2d, &
   annualization_factor, window_size, step, compute_asset_breakdowns, &
   compute_asset_factor_contribs, compute_uncertainty, stat)
class(factor_model), intent(in) :: self
type(rolling_attribution), intent(out) :: res
real(kind=dp), intent(in) :: portfolio_returns(:)
real(kind=dp), intent(in), optional :: weights(:), weights_2d(:, :)
real(kind=dp), intent(in), optional :: annualization_factor
integer, intent(in), optional :: window_size, step
logical, intent(in), optional :: compute_asset_breakdowns, compute_asset_factor_contribs, &
   compute_uncertainty
integer, intent(out), optional :: stat
logical :: unc
character(len=name_len), allocatable :: obs(:)
integer :: i, ierr
unc = attribution_uncertainty(self, 'rolling_realized_attribution', compute_uncertainty, ierr)
if (ierr /= 0) then
   call raise_error(ierr, '`compute_uncertainty=True` requires both `regression_weights` '// &
      'and `idio_variances` to be available in the factor model.', stat)
   return
end if
if (allocated(self%observations)) then
   obs = self%observations
else
   allocate (obs(size(self%factor_returns, 1)))
   do i = 1, size(obs)
      write (obs(i), '(i0)') i - 1
   end do
end if
if (.not. unc) then
   call rolling_realized_factor_attribution(res, obs, asset_labels(self), self%factor_names, &
      self%factor_returns, portfolio_returns, self%idio_returns, exposures_3d=self%exposures, &
      weights=weights, weights_2d=weights_2d, window_size=window_size, step=step, &
      factor_families=self%factor_families, exposure_lag=self%exposure_lag, &
      annualization_factor=annualization_factor, &
      compute_asset_breakdowns=compute_asset_breakdowns, &
      compute_asset_factor_contribs=compute_asset_factor_contribs, &
      compute_uncertainty=.false., stat=stat)
else if (allocated(self%family_constraint_basis)) then
   call rolling_realized_factor_attribution(res, obs, asset_labels(self), self%factor_names, &
      self%factor_returns, portfolio_returns, self%idio_returns, exposures_3d=self%exposures, &
      weights=weights, weights_2d=weights_2d, window_size=window_size, step=step, &
      factor_families=self%factor_families, exposure_lag=self%exposure_lag, &
      idio_variances=self%idio_variances, regression_weights=self%regression_weights, &
      family_basis=attribution_basis(self), annualization_factor=annualization_factor, &
      compute_asset_breakdowns=compute_asset_breakdowns, &
      compute_asset_factor_contribs=compute_asset_factor_contribs, compute_uncertainty=.true., &
      stat=stat)
else
   call rolling_realized_factor_attribution(res, obs, asset_labels(self), self%factor_names, &
      self%factor_returns, portfolio_returns, self%idio_returns, exposures_3d=self%exposures, &
      weights=weights, weights_2d=weights_2d, window_size=window_size, step=step, &
      factor_families=self%factor_families, exposure_lag=self%exposure_lag, &
      idio_variances=self%idio_variances, regression_weights=self%regression_weights, &
      annualization_factor=annualization_factor, &
      compute_asset_breakdowns=compute_asset_breakdowns, &
      compute_asset_factor_contribs=compute_asset_factor_contribs, compute_uncertainty=.true., &
      stat=stat)
end if
end subroutine fm_rolling_realized_attribution

! ------------------------------------------------------------------- NaN statistics

real(kind=dp) function nanmean(x)
real(kind=dp), intent(in) :: x(:)
integer :: n
n = count(is_finite(x))
if (n == 0) then
   nanmean = nan()
else
   nanmean = sum(x, mask=is_finite(x))/n
end if
end function nanmean

!> NaN-ignoring standard deviation with ddof
real(kind=dp) function nanstd(x, ddof)
real(kind=dp), intent(in) :: x(:)
integer, intent(in) :: ddof
real(kind=dp) :: m
integer :: n
n = count(is_finite(x))
if (n - ddof <= 0) then
   nanstd = nan()
   return
end if
m = sum(x, mask=is_finite(x))/n
nanstd = sqrt(sum((x - m)**2, mask=is_finite(x))/(n - ddof))
end function nanstd

real(kind=dp) function nanvar0(x)
real(kind=dp), intent(in) :: x(:)
nanvar0 = nanstd(x, 0)**2
end function nanvar0

real(kind=dp) function nanmax(x)
real(kind=dp), intent(in) :: x(:)
if (count(is_finite(x)) == 0) then
   nanmax = nan()
else
   nanmax = maxval(x, mask=is_finite(x))
end if
end function nanmax

real(kind=dp) function nanmedian(x)
use skf_linalg_extra, only: sort_values
real(kind=dp), intent(in) :: x(:)
real(kind=dp), allocatable :: v(:)
integer :: n
v = pack(x, is_finite(x))
n = size(v)
if (n == 0) then
   nanmedian = nan()
   return
end if
v = sort_values(v)
if (mod(n, 2) == 1) then
   nanmedian = v((n + 1)/2)
else
   nanmedian = 0.5_dp*(v(n/2) + v(n/2 + 1))
end if
end function nanmedian

!> column-wise lag-1 Pearson autocorrelation
function lag1_autocorr(x) result(r)
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: r(:), a(:), b(:)
integer :: j, n
n = size(x, 1)
allocate (r(size(x, 2)))
do j = 1, size(x, 2)
   a = x(1:n - 1, j) - sum(x(1:n - 1, j))/(n - 1)
   b = x(2:n, j) - sum(x(2:n, j))/(n - 1)
   r(j) = sum(a*b)/sqrt(sum(a*a)*sum(b*b))
end do
end function lag1_autocorr

end module skf_factor_model
