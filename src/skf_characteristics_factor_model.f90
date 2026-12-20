!> Translation of skfolio/prior/_characteristics_factor_model.py: CharacteristicsFactorModel,
!> a point-in-time cross-sectional factor model estimated from asset characteristics.
!>
!> skfolio builds the factor exposures from an AssetPanel with descriptor and factor exposure
!> estimators; here the factor exposures are given directly as a 3-D array
!> characteristics(n_observations, n_assets, n_factors) with factor names and families
!> (e.g. a global factor of ones, standardized style exposures and one-hot industry
!> exposures; the outputs of skfolio's GlobalFactor, FixedWeightedFactor and
!> OneHotCategoricalFactors). The remaining steps follow skfolio:
!>
!> 1. inactive assets get NaN exposures; leading observations without any eligible asset
!>    (descriptor warm-up) are dropped;
!> 2. exposures are orthogonalized (neutralize_against) by weighted cross-sectional regressions
!>    on benchmark weights followed by a weighted cross-sectional standardization;
!> 3. constrained families are reparameterized with a FamilyConstraintBasis (zero-sum
!>    constraints on benchmark-weighted factor returns);
!> 4. exposures (and market caps) are lagged by exposure_lag and factor returns are estimated by
!>    weighted cross-sectional regressions (weights mcap^regression_mcap_power on the
!>    estimation universe, optionally blended with inverse idiosyncratic variance weights in a
!>    second pass);
!> 5. the factor prior estimator (default EmpiricalPrior(EWMu, RegimeAdjustedEWCovariance)) is
!>    fitted on the factor returns (with optional currency factor returns appended);
!> 6. idiosyncratic variances are estimated recursively with the idiosyncratic variance
!>    estimator (default RegimeAdjustedEWVariance) and the idiosyncratic covariance is diagonal
!>    or correlation-thresholded (idio_corr_threshold > 0);
!> 7. an optional alpha forecast (alpha_forecast, replacing skfolio's alpha estimators which
!>    need an AssetPanel) is decomposed into spanned and orthogonal alpha;
!> 8. mu = B (lambda mu_f + (1 - lambda) g) + c alpha_perp, Sigma = B Sigma_f B' + idio, return
!>    scenarios from the factor return scenarios and the rescaled standardized idiosyncratic
!>    returns, and the FactorModel with the full histories.
!>
!> Only fit is translated (partial_fit and the restriction to an investment universe given by
!> X column names are not).
module skf_characteristics_factor_model
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error
use skf_prior_base, only: base_prior, make_return_distribution
use skf_empirical_prior, only: empirical_prior
use skf_expected_returns, only: ew_mu
use skf_covariance_regime, only: regime_adjusted_ew_covariance
use skf_covariance_ew, only: ew_covariance
use skf_moments_base, only: base_variance_estimator, base_covariance_estimator
use skf_variance, only: regime_adjusted_ew_variance, ew_variance
use skf_cs_linear_model, only: base_cs_linear_model, cs_linear_regression, cs_neutralize
use skf_cs_transformers, only: cs_standard_scaler, cs_winsorizer
use skf_family_constraint_basis, only: family_constraint_basis, compute_family_constraint_basis
use skf_factor_model, only: factor_model, name_len, currency_family, nanmedian
use skf_stats, only: safe_divide, cov_to_corr, corr_to_cov, cov_nearest
implicit none
private
public :: characteristics_factor_model, cap_weights_from_mask, one_hot_exposures

type, extends(base_prior) :: characteristics_factor_model
   ! data (set before fit; x of fit are the asset returns)
   real(kind=dp), allocatable :: characteristics(:, :, :)   !< factor exposures (T, N, K)
   character(len=name_len), allocatable :: factor_names(:), factor_families(:)
   real(kind=dp), allocatable :: market_cap(:, :)            !< (T, N), needed if powers /= 0
   logical, allocatable :: estimation_mask(:, :), active_mask(:, :)  !< default all true
   character(len=name_len), allocatable :: observations(:), asset_names(:)
   real(kind=dp), allocatable :: currency_exposures(:, :, :) !< optional (T, N, C) one-hot
   character(len=name_len), allocatable :: currency_names(:)
   real(kind=dp), allocatable :: currency_excess_returns(:, :) !< (T, C)
   real(kind=dp), allocatable :: alpha_forecast(:)           !< optional alpha (N)
   ! parameters
   integer :: exposure_lag = 1
   class(base_cs_linear_model), allocatable :: cs_regressor  !< default CSLinearRegression
   !> neutralize_against: key(i) is neutralized against the names targets(i, :) (blank padded)
   character(len=name_len), allocatable :: neutralize_keys(:), neutralize_targets(:, :)
   !> constrained families and factor to drop (blank: automatic)
   character(len=name_len), allocatable :: constrained_families(:), factors_to_drop(:)
   real(kind=dp) :: benchmark_mcap_power = 1.0_dp
   real(kind=dp) :: regression_mcap_power = 0.5_dp
   real(kind=dp) :: inv_idio_variance_weight_shrinkage = 0.0_dp
   real(kind=dp) :: inv_idio_variance_max_weight_ratio = 20.0_dp
   class(base_prior), allocatable :: factor_prior_estimator
   real(kind=dp) :: spanned_alpha_shrinkage = 1.0_dp
   real(kind=dp) :: orthogonal_alpha_confidence = 1.0_dp
   class(base_variance_estimator), allocatable :: idio_variance_estimator
   class(base_covariance_estimator), allocatable :: idio_corr_estimator
   real(kind=dp) :: idio_corr_threshold = 0.0_dp
   integer :: max_history = 0             !< 0: None
   integer :: min_regression_assets = 0   !< 0: None (max(2 n_factors, 30))
   ! fitted
   type(factor_model) :: factor_model
   character(len=name_len), allocatable :: resolved_factors_to_drop(:)
contains
   procedure :: fit => cfm_fit
end type characteristics_factor_model

contains

!> one-hot exposures (T, N, n_levels) of integer codes (T, N) in 1..n_levels (0: missing
!> category, NaN exposures), as OneHotCategoricalFactors
function one_hot_exposures(codes, n_levels) result(e)
integer, intent(in) :: codes(:, :), n_levels
real(kind=dp), allocatable :: e(:, :, :)
integer :: t, i
allocate (e(size(codes, 1), size(codes, 2), n_levels))
e = 0.0_dp
do i = 1, size(codes, 2)
   do t = 1, size(codes, 1)
      if (codes(t, i) < 1) then
         e(t, i, :) = nan()
      else
         e(t, i, codes(t, i)) = 1.0_dp
      end if
   end do
end do
end function one_hot_exposures

!> weights mcap^power on weight_mask (mask as 0/1 when power = 0), zero elsewhere
function cap_weights_from_mask(power, market_cap, weight_mask) result(w)
real(kind=dp), intent(in) :: power
real(kind=dp), intent(in), optional :: market_cap(:, :)
logical, intent(in) :: weight_mask(:, :)
real(kind=dp), allocatable :: w(:, :)
allocate (w(size(weight_mask, 1), size(weight_mask, 2)))
if (power == 0.0_dp) then
   w = merge(1.0_dp, 0.0_dp, weight_mask)
   return
end if
if (.not. present(market_cap)) call raise_error(skf_value_error, &
   'market_cap must be provided when power != 0')
w = 0.0_dp
if (power == 1.0_dp) then
   where (weight_mask) w = market_cap
else
   where (weight_mask) w = market_cap**power
end if
end function cap_weights_from_mask

subroutine cfm_fit(self, x, y, stat)
class(characteristics_factor_model), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: ret(:, :), e(:, :, :), mcap(:, :), bw(:, :), ccy(:, :, :), &
   ccy_ret(:, :), red(:, :, :), lag_red(:, :, :), lag_mcap(:, :), w_reg(:, :), idio(:, :), &
   fr_red(:, :), fr_all(:, :), iv(:, :), idio_cov_d(:), idio_cov_f(:, :), alpha(:), &
   fmu_red(:), orth(:), fmu_all(:), mu(:), lm_all(:, :), asset_cov(:, :), fr_full(:, :), &
   fmu_full(:), fcov_full(:, :), z(:, :), scen(:, :), sw(:), ratios_hist(:, :)
logical, allocatable :: est(:, :), act(:, :), eligible(:, :), cold(:)
character(len=name_len), allocatable :: obs(:), red_names(:), red_fams(:), names_all(:), &
   fams_all(:), names_red_all(:)
type(family_constraint_basis), allocatable :: basis, lag_basis, basis_c, lag_basis_c
type(factor_model) :: fm
integer :: nt, na, nk, nkr, nc, t, i, k, w0, lag, ierr, min_assets, h0, nh, ns
logical :: has_ccy, has_basis
if (present(stat)) stat = 0
if (present(y)) continue
! ---------------------------------------------------------------- validation
if (.not. allocated(self%characteristics)) then
   call raise_error(skf_value_error, '`characteristics` (factor exposures) must be set', stat)
   return
end if
nt = size(x, 1)
na = size(x, 2)
nk = size(self%characteristics, 3)
if (size(self%characteristics, 1) /= nt .or. size(self%characteristics, 2) /= na) then
   call raise_error(skf_value_error, '`characteristics` must have shape (n_observations, '// &
      'n_assets, n_factors)', stat)
   return
end if
if (.not. allocated(self%factor_names) .or. .not. allocated(self%factor_families)) then
   call raise_error(skf_value_error, '`factor_names` and `factor_families` must be set', stat)
   return
end if
if (size(self%factor_names) /= nk .or. size(self%factor_families) /= nk) then
   call raise_error(skf_value_error, 'factor_names and factor_families must have n_factors '// &
      'entries', stat)
   return
end if
if (any(self%factor_families == currency_family)) then
   call raise_error(skf_value_error, "Factor family 'currency' is reserved for "// &
      '`currency_factor`.', stat)
   return
end if
if (self%exposure_lag < 1) then
   call raise_error(skf_value_error, '`exposure_lag` must be a positive integer', stat)
   return
end if
if (self%benchmark_mcap_power < 0 .or. self%regression_mcap_power < 0) then
   call raise_error(skf_value_error, 'mcap powers must be non-negative', stat)
   return
end if
if (any([self%inv_idio_variance_weight_shrinkage, self%spanned_alpha_shrinkage, &
   self%orthogonal_alpha_confidence, self%idio_corr_threshold] < 0.0_dp) .or. &
   any([self%inv_idio_variance_weight_shrinkage, self%spanned_alpha_shrinkage, &
   self%orthogonal_alpha_confidence, self%idio_corr_threshold] > 1.0_dp)) then
   call raise_error(skf_value_error, 'shrinkage, confidence and threshold parameters must '// &
      'be in [0, 1]', stat)
   return
end if
if (.not. (self%inv_idio_variance_max_weight_ratio > 0.0_dp)) then
   call raise_error(skf_value_error, '`inv_idio_variance_max_weight_ratio` must be positive', &
      stat)
   return
end if
if (self%benchmark_mcap_power /= 0 .or. self%regression_mcap_power /= 0) then
   if (.not. allocated(self%market_cap)) then
      call raise_error(skf_value_error, '`market_cap` is required', stat)
      return
   end if
end if
if (allocated(self%constrained_families)) then
   if (any(self%constrained_families == currency_family)) then
      call raise_error(skf_value_error, "constrained_families cannot target the reserved "// &
         "'currency' family.", stat)
      return
   end if
end if
has_ccy = allocated(self%currency_exposures)
if (has_ccy .neqv. allocated(self%currency_excess_returns)) then
   call raise_error(skf_value_error, '`currency_excess_returns` is required with and only '// &
      'with currency exposures.', stat)
   return
end if
! ---------------------------------------------------------------- defaults
if (.not. allocated(self%cs_regressor)) allocate (cs_linear_regression :: self%cs_regressor)
if (self%cs_regressor%fit_intercept) then
   call raise_error(skf_value_error, '`cs_regressor.fit_intercept` must be set to `False`.', &
      stat)
   return
end if
if (.not. allocated(self%factor_prior_estimator)) then
   allocate (empirical_prior :: self%factor_prior_estimator)
   select type (p => self%factor_prior_estimator)
   type is (empirical_prior)
      allocate (ew_mu :: p%mu_estimator)
      allocate (regime_adjusted_ew_covariance :: p%covariance_estimator)
   end select
end if
if (.not. allocated(self%idio_variance_estimator)) &
   allocate (regime_adjusted_ew_variance :: self%idio_variance_estimator)
if (.not. allocated(self%idio_corr_estimator)) then
   allocate (ew_covariance :: self%idio_corr_estimator)
   self%idio_corr_estimator%nearest = .false.
end if
! ---------------------------------------------------------------- data
lag = self%exposure_lag
ret = x
if (allocated(self%active_mask)) then
   act = self%active_mask
else
   allocate (act(nt, na))
   act = .true.
end if
if (allocated(self%estimation_mask)) then
   est = self%estimation_mask .and. act
else
   est = act
end if
where (.not. act) ret = nan()
do t = 1, nt
   if (.not. any(is_finite(ret(t, :)) .and. est(t, :))) then
      call raise_error(skf_value_error, 'Found observation(s) where all returns in the '// &
         'estimation universe are non-finite (e.g. common holidays), which prevents '// &
         'cross-sectional regression', stat)
      return
   end if
end do
if (allocated(self%observations)) then
   obs = self%observations
else
   allocate (obs(nt))
   do t = 1, nt
      write (obs(t), '(i0)') t - 1
   end do
end if
if (allocated(self%market_cap)) mcap = self%market_cap
bw = cap_weights_from_mask(self%benchmark_mcap_power, mcap, is_finite(ret) .and. est)
where (.not. act) bw = 0.0_dp
e = self%characteristics
do k = 1, nk
   where (.not. act) e(:, :, k) = nan()
end do
if (has_ccy) then
   ccy = self%currency_exposures
   nc = size(ccy, 3)
   do k = 1, nc
      where (.not. act) ccy(:, :, k) = nan()
   end do
   ccy_ret = self%currency_excess_returns
else
   nc = 0
end if
! warm-up
allocate (cold(nt))
do t = 1, nt
   cold(t) = .true.
   do i = 1, na
      if (all(is_finite(e(t, i, :))) .and. is_finite(ret(t, i)) .and. est(t, i)) then
         cold(t) = .false.
         exit
      end if
   end do
end do
if (all(cold)) then
   call raise_error(skf_value_error, 'Not enough observations to estimate the factor model. '//&
      'All observations were consumed by descriptor warmup and/or exposure lag.', stat)
   return
end if
w0 = findloc(cold, .false., dim=1)
if (w0 > 1) then
   obs = obs(w0:)
   e = e(w0:, :, :)
   ret = ret(w0:, :)
   est = est(w0:, :)
   act = act(w0:, :)
   bw = bw(w0:, :)
   if (allocated(mcap)) mcap = mcap(w0:, :)
   if (has_ccy) then
      ccy = ccy(w0:, :, :)
      ccy_ret = ccy_ret(w0:, :)
   end if
   nt = nt - w0 + 1
end if
! ---------------------------------------------------------------- neutralization
if (allocated(self%neutralize_keys)) then
   call neutralize(self, e, bw, ierr)
   if (ierr /= 0) then
      call raise_error(ierr, 'invalid `neutralize_against`', stat)
      return
   end if
end if
! ---------------------------------------------------------------- family constraints
has_basis = allocated(self%constrained_families)
if (has_basis) then
   allocate (basis)
   if (.not. allocated(self%factors_to_drop)) then
      allocate (self%factors_to_drop(size(self%constrained_families)))
      self%factors_to_drop = ''
   end if
   call compute_family_constraint_basis(self%constrained_families, self%factors_to_drop, e, bw, &
      self%factor_names, self%factor_families, basis, self%resolved_factors_to_drop, stat=ierr)
   if (ierr /= 0) then
      call raise_error(ierr, 'compute_family_constraint_basis failed', stat)
      return
   end if
   red_names = basis%reduced_factor_names(self%factor_names)
   red_fams = basis%reduced_factor_names(self%factor_families)
   red = basis%reduce_exposures(e)
else
   red_names = self%factor_names
   red_fams = self%factor_families
   red = e
end if
nkr = size(red, 3)
! ---------------------------------------------------------------- lag
if (nt - lag < 1) then
   call raise_error(skf_value_error, 'Not enough observations to estimate the factor model '//&
      'after exposure lag.', stat)
   return
end if
lag_red = red(1:nt - lag, :, :)
if (has_basis) then
   allocate (lag_basis)
   lag_basis = basis%with_constraint_ratios(basis%constraint_ratios(1:nt - lag, :))
end if
if (self%regression_mcap_power /= 0.0_dp) lag_mcap = mcap(1:nt - lag, :)
obs = obs(lag + 1:)
ret = ret(lag + 1:, :)
est = est(lag + 1:, :)
act = act(lag + 1:, :)
e = e(lag + 1:, :, :)
red = red(lag + 1:, :, :)
bw = bw(lag + 1:, :)
if (has_ccy) then
   ccy = ccy(lag + 1:, :, :)
   ccy_ret = ccy_ret(lag + 1:, :)
end if
if (has_basis) basis = basis%slice_observations(lag + 1, basis%n_observations())
nt = nt - lag
! ---------------------------------------------------------------- regression
allocate (eligible(nt, na))
do t = 1, nt
   do i = 1, na
      eligible(t, i) = is_finite(ret(t, i)) .and. est(t, i) .and. all(is_finite(lag_red(t, i, :)))
   end do
end do
min_assets = self%min_regression_assets
if (min_assets <= 0) min_assets = max(2*nkr, 30)
if (any(count(eligible, dim=2) < min_assets)) then
   call raise_error(skf_value_error, 'observation(s) after warmup have fewer than '// &
      'min_regression_assets regression-eligible assets.', stat)
   return
end if
call cross_sectional_regression(self, lag_red, ret, lag_mcap, eligible, est, act, idio, &
   fr_red, w_reg)
! ---------------------------------------------------------------- factor returns distribution
if (has_ccy) then
   if (.not. all(is_finite(ccy_ret))) then
      call raise_error(skf_value_error, '`currency_excess_returns` must contain only finite '//&
         'values for the fitted observations.', stat)
      return
   end if
   allocate (fr_all(nt, nkr + nc), lm_all(na, nkr + nc))
   fr_all(:, 1:nkr) = fr_red
   fr_all(:, nkr + 1:) = ccy_ret
   lm_all(:, 1:nkr) = red(nt, :, :)
   lm_all(:, nkr + 1:) = ccy(nt, :, :)
   names_red_all = [red_names, self%currency_names]
   if (has_basis) then
      allocate (basis_c, lag_basis_c)
      basis_c = basis%append_passthrough_factors(nc)
      lag_basis_c = lag_basis%append_passthrough_factors(nc)
   end if
else
   fr_all = fr_red
   lm_all = red(nt, :, :)
   names_red_all = red_names
   if (has_basis) then
      allocate (basis_c, lag_basis_c)
      basis_c = basis
      lag_basis_c = lag_basis
   end if
end if
call self%factor_prior_estimator%fit(fr_all, stat=ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'CharacteristicsFactorModel: factor prior estimator fit failed', stat)
   return
end if
! ---------------------------------------------------------------- idiosyncratic
allocate (iv(nt, na))
do t = 1, nt
   select type (v => self%idio_variance_estimator)
   type is (regime_adjusted_ew_variance)
      call v%partial_fit(idio(t:t, :), active_mask=act(t:t, :), estimation_mask=est(t:t, :))
   type is (ew_variance)
      call v%partial_fit(idio(t:t, :), active_mask=act(t:t, :))
   class default
      call raise_error(skf_value_error, 'idio_variance_estimator does not implement '// &
         '`partial_fit`. Use an estimator with incremental learning support (e.g., '// &
         'RegimeAdjustedEWVariance).', stat)
      return
   end select
   iv(t, :) = self%idio_variance_estimator%variance
end do
if (self%idio_corr_threshold == 0.0_dp) then
   idio_cov_d = iv(nt, :)
else
   call idio_covariance(self, idio, iv, act, idio_cov_f)
end if
! ---------------------------------------------------------------- alpha
allocate (alpha(na))
alpha = 0.0_dp
if (allocated(self%alpha_forecast)) alpha = self%alpha_forecast
call decompose_alpha(self, alpha, red(nt, :, :), w_reg(nt, :), fmu_red, orth)
! ---------------------------------------------------------------- moments
associate (fd => self%factor_prior_estimator%return_distribution)
   if (.not. all(is_finite(fd%covariance))) then
      call raise_error(skf_value_error, 'Not enough observations to estimate a finite factor '//&
         'covariance.', stat)
      return
   end if
   if (.not. any(is_finite(iv(nt, :)))) then
      call raise_error(skf_value_error, 'Not enough observations to estimate finite '// &
         'idiosyncratic covariance for the current investment universe.', stat)
      return
   end if
   fmu_red = fd%mu(1:nkr)*self%spanned_alpha_shrinkage + fmu_red*(1 - &
      self%spanned_alpha_shrinkage)
   fmu_all = fd%mu
   fmu_all(1:nkr) = fmu_red
   orth = orth*self%orthogonal_alpha_confidence
   mu = matmul(red(nt, :, :), fmu_red) + orth
   if (has_ccy) mu = mu + matmul(ccy(nt, :, :), fmu_all(nkr + 1:))
   asset_cov = matmul(lm_all, matmul(fd%covariance, transpose(lm_all)))
   if (allocated(idio_cov_d)) then
      do i = 1, na
         asset_cov(i, i) = asset_cov(i, i) + idio_cov_d(i)
      end do
   else
      asset_cov = asset_cov + idio_cov_f
   end if
   if (has_ccy) then
      names_all = [self%factor_names, self%currency_names]
      allocate (fams_all(nk + nc))
      fams_all(1:nk) = self%factor_families
      fams_all(nk + 1:) = currency_family
   else
      names_all = self%factor_names
      fams_all = self%factor_families
   end if
   if (has_basis) then
      fr_full = lag_basis_c%expand_factor_returns(fr_all)
      fmu_full = basis_c%expand_factor_mu(fmu_all)
      fcov_full = basis_c%expand_factor_covariance(fd%covariance)
   else
      fr_full = fr_all
      fmu_full = fmu_all
      fcov_full = fd%covariance
   end if
   ! standardized idiosyncratic returns, missing active entries set to the row mean
   z = safe_divide(idio, sqrt(iv), nan())
   where (is_nan(iv) .or. is_nan(idio)) z = nan()
   where (.not. act) z = nan()
   do t = 1, nt
      associate (cnt => count(is_finite(z(t, :))))
         where (act(t, :) .and. .not. is_finite(z(t, :))) z(t, :) = &
            safe_divide(sum(z(t, :), mask=is_finite(z(t, :))), real(cnt, dp), 0.0_dp)
      end associate
   end do
   ! history
   h0 = 1
   if (self%max_history > 0) h0 = max(1, nt - self%max_history + 1)
   nh = nt - h0 + 1
   ! scenarios
   ns = min(size(fd%returns, 1), nh)
   scen = matmul(fd%returns(size(fd%returns, 1) - ns + 1:, :), transpose(lm_all))
   do i = 1, na
      scen(:, i) = scen(:, i) + z(nt - ns + 1:, i)*sqrt(iv(nt, i))
      if (.not. act(nt, i)) scen(:, i) = nan()
   end do
   if (allocated(fd%sample_weight)) then
      sw = fd%sample_weight(size(fd%sample_weight) - ns + 1:)
      if (.not. sum(sw) > 0.0_dp) then
         call raise_error(skf_value_error, 'Retained scenarios must have positive total '// &
            'sample weight.', stat)
         return
      end if
      sw = sw/sum(sw)
   end if
   ! factor model
   fm%observations = obs(h0:)
   if (allocated(self%asset_names)) then
      fm%asset_names = self%asset_names
   else
      allocate (fm%asset_names(na))
      do i = 1, na
         write (fm%asset_names(i), '(a,i0)') 'x', i - 1
      end do
   end if
   fm%factor_names = names_all
   fm%factor_families = fams_all
   if (has_ccy) then
      allocate (fm%exposures(nh, na, nk + nc))
      fm%exposures(:, :, 1:nk) = e(h0:, :, :)
      fm%exposures(:, :, nk + 1:) = ccy(h0:, :, :)
   else
      fm%exposures = e(h0:, :, :)
   end if
   fm%loading_matrix = fm%exposures(nh, :, :)
   fm%factor_returns = fr_full(h0:, :)
   fm%factor_mu = fmu_full
   fm%factor_covariance = fcov_full
   fm%idio_returns = idio(h0:, :)
   fm%idio_variances = iv(h0:, :)
   fm%idio_mu = orth
   if (allocated(idio_cov_d)) then
      fm%idio_covariance_diag = idio_cov_d
   else
      fm%idio_covariance_full = idio_cov_f
   end if
   fm%exposure_lag = lag
   fm%regression_weights = w_reg(h0:, :)
   fm%benchmark_weights = bw(h0:, :)
   if (has_basis) then
      ratios_hist = basis%constraint_ratios(h0:, :)
      allocate (fm%family_constraint_basis)
      fm%family_constraint_basis = basis%with_constraint_ratios(ratios_hist)
      if (has_ccy) fm%family_constraint_basis = &
         fm%family_constraint_basis%append_passthrough_factors(nc)
   end if
   if (allocated(sw)) then
      self%return_distribution = make_return_distribution(mu, asset_cov, scen, sw)
   else
      self%return_distribution = make_return_distribution(mu, asset_cov, scen)
   end if
end associate
self%factor_model = fm
allocate (self%return_distribution%factor_model, source=fm)
end subroutine cfm_fit

!> neutralize_against: each key (factor or family) is regressed on its targets with benchmark
!> weights and the residuals standardized (CSStandardScaler), in order
subroutine neutralize(self, e, bw, ierr)
class(characteristics_factor_model), intent(in) :: self
real(kind=dp), intent(inout) :: e(:, :, :)
real(kind=dp), intent(in) :: bw(:, :)
integer, intent(out) :: ierr
integer, allocatable :: keys(:), targets(:), r(:)
real(kind=dp), allocatable :: res(:, :), wout(:, :), xt(:, :, :)
type(cs_standard_scaler) :: sc
integer :: q, j, m
ierr = 0
do q = 1, size(self%neutralize_keys)
   keys = resolve(self%neutralize_keys(q))
   if (size(keys) == 0) then
      ierr = skf_value_error
      return
   end if
   allocate (targets(0))
   do j = 1, size(self%neutralize_targets, 2)
      if (len_trim(self%neutralize_targets(q, j)) == 0) cycle
      r = resolve(self%neutralize_targets(q, j))
      if (size(r) == 0) then
         ierr = skf_value_error
         return
      end if
      do m = 1, size(r)
         if (.not. any(targets == r(m))) targets = [targets, r(m)]
      end do
   end do
   do m = 1, size(keys)
      if (any(targets == keys(m))) then
         ierr = skf_value_error
         return
      end if
   end do
   xt = e(:, :, targets)
   do m = 1, size(keys)
      call cs_neutralize(e(:, :, keys(m)), xt, bw, res, wout)
      e(:, :, keys(m)) = sc%transform(res, wout)
   end do
   deallocate (targets)
end do
contains
!> factor indices (sorted) of a factor or family name
function resolve(name) result(idx)
character(len=*), intent(in) :: name
integer, allocatable :: idx(:)
integer :: k
k = findloc(self%factor_names, name, dim=1)
if (k > 0) then
   idx = [k]
   return
end if
idx = pack([(k, k=1, size(self%factor_names))], self%factor_families == name)
end function resolve
end subroutine neutralize

!> weighted cross-sectional regressions of the returns on the lagged exposures (with an
!> optional second pass blending inverse idiosyncratic variance weights)
subroutine cross_sectional_regression(self, lag_x, ret, lag_mcap, eligible, est, act, idio, &
   coef, weights)
class(characteristics_factor_model), intent(inout) :: self
real(kind=dp), intent(in) :: lag_x(:, :, :), ret(:, :)
real(kind=dp), allocatable, intent(in) :: lag_mcap(:, :)
logical, intent(in) :: eligible(:, :), est(:, :), act(:, :)
real(kind=dp), allocatable, intent(out) :: idio(:, :), coef(:, :), weights(:, :)
real(kind=dp), allocatable :: wm(:, :), ivw(:, :), cap(:)
class(base_variance_estimator), allocatable :: vest
type(cs_winsorizer) :: win
logical, allocatable :: any_finite(:)
real(kind=dp) :: lam
integer :: nt, na, t
nt = size(ret, 1)
na = size(ret, 2)
if (allocated(lag_mcap)) then
   wm = cap_weights_from_mask(self%regression_mcap_power, lag_mcap, eligible)
else
   wm = cap_weights_from_mask(self%regression_mcap_power, weight_mask=eligible)
end if
call reset_cs(self%cs_regressor)
call self%cs_regressor%fit(lag_x, ret, wm)
idio = ret - self%cs_regressor%predict(lag_x)
coef = self%cs_regressor%coef
weights = wm
lam = self%inv_idio_variance_weight_shrinkage
if (lam == 0.0_dp) return
! second pass: inverse idiosyncratic variance weights estimated up to t-1
allocate (vest, source=self%idio_variance_estimator)
allocate (ivw(nt, na))
do t = 1, nt
   if (allocated(vest%variance)) then
      ivw(t, :) = 1.0_dp/vest%variance
   else
      ivw(t, :) = nan()
   end if
   select type (v => vest)
   type is (regime_adjusted_ew_variance)
      call v%partial_fit(idio(t:t, :), active_mask=act(t:t, :), estimation_mask=est(t:t, :))
   type is (ew_variance)
      call v%partial_fit(idio(t:t, :), active_mask=act(t:t, :))
   end select
end do
where (.not. eligible) ivw = nan()
ivw = win_transform(win, ivw, wm)
allocate (any_finite(nt), cap(nt))
do t = 1, nt
   any_finite(t) = any(is_finite(ivw(t, :)))
   cap(t) = nan()
   if (any_finite(t)) cap(t) = nanmedian(ivw(t, :))*self%inv_idio_variance_max_weight_ratio
   where (is_finite(ivw(t, :))) ivw(t, :) = min(ivw(t, :), cap(t))
   ivw(t, :) = ivw(t, :)/sum(ivw(t, :), mask=is_finite(ivw(t, :)))
   wm(t, :) = wm(t, :)/sum(wm(t, :), mask=is_finite(wm(t, :)))
   where (.not. is_finite(ivw(t, :))) ivw(t, :) = 0.0_dp
   if (.not. any_finite(t)) ivw(t, :) = wm(t, :)
end do
weights = lam*ivw + (1.0_dp - lam)*wm
where (.not. eligible) weights = 0.0_dp
call reset_cs(self%cs_regressor)
call self%cs_regressor%fit(lag_x, ret, weights)
idio = ret - self%cs_regressor%predict(lag_x)
coef = self%cs_regressor%coef
contains
function win_transform(wz, v, cw) result(o)
type(cs_winsorizer), intent(inout) :: wz
real(kind=dp), intent(in) :: v(:, :), cw(:, :)
real(kind=dp), allocatable :: o(:, :)
wz%low = 0.025_dp
wz%high = 0.975_dp
o = wz%transform(v, cw)
end function win_transform
end subroutine cross_sectional_regression

!> idiosyncratic covariance by correlation thresholding of the standardized idio returns
subroutine idio_covariance(self, idio, iv, act, cov)
class(characteristics_factor_model), intent(inout) :: self
real(kind=dp), intent(in) :: idio(:, :), iv(:, :)
logical, intent(in) :: act(:, :)
real(kind=dp), allocatable, intent(out) :: cov(:, :)
real(kind=dp), allocatable :: z(:, :), corr(:, :), std(:), latest(:)
integer, allocatable :: fi(:)
integer :: n, i, j
z = safe_divide(idio, sqrt(iv), nan())
where (is_nan(iv) .or. is_nan(idio)) z = nan()
call self%idio_corr_estimator%fit(z, active_mask=act)
n = size(iv, 2)
allocate (corr(n, n), std(n))
call cov_to_corr(self%idio_corr_estimator%covariance, corr, std)
do j = 1, n
   do i = 1, n
      if (i /= j .and. .not. abs(corr(i, j)) > self%idio_corr_threshold) corr(i, j) = 0.0_dp
   end do
end do
latest = iv(size(iv, 1), :)
cov = corr_to_cov(corr, sqrt(latest))
if (all(is_finite(latest))) then
   cov = cov_nearest(cov, warn=.false.)
else
   fi = pack([(i, i=1, n)], is_finite(latest))
   if (size(fi) > 0) cov(fi, fi) = cov_nearest(cov(fi, fi), warn=.false.)
end if
end subroutine idio_covariance

!> alpha = B g + alpha_perp by a weighted cross-sectional regression on the latest exposures
subroutine decompose_alpha(self, alpha, b, w, g, orth)
class(characteristics_factor_model), intent(in) :: self
real(kind=dp), intent(in) :: alpha(:), b(:, :), w(:)
real(kind=dp), allocatable, intent(out) :: g(:), orth(:)
class(base_cs_linear_model), allocatable :: reg
real(kind=dp), allocatable :: x3(:, :, :), y2(:, :), w2(:, :), pred(:, :)
integer :: i
allocate (g(size(b, 2)), orth(size(alpha)))
g = 0.0_dp
orth = 0.0_dp
if (all(abs(alpha) <= 1.0e-8_dp)) return
allocate (w2(1, size(w)))
w2(1, :) = w
do i = 1, size(alpha)
   if (.not. (is_finite(alpha(i)) .and. all(is_finite(b(i, :))))) w2(1, i) = 0.0_dp
end do
if (.not. any(w2 > 0.0_dp)) return
x3 = reshape(b, [1, size(b, 1), size(b, 2)])
y2 = reshape(alpha, [1, size(alpha)])
allocate (reg, source=self%cs_regressor)
call reset_cs(reg)
call reg%fit(x3, y2, w2)
g = reg%coef(1, :)
pred = reg%predict(x3)
orth = alpha - pred(1, :)
end subroutine decompose_alpha

!> drop the fitted attributes of a cross-sectional regressor before refitting it
subroutine reset_cs(reg)
class(base_cs_linear_model), intent(inout) :: reg
if (allocated(reg%coef)) deallocate (reg%coef)
if (allocated(reg%intercept)) deallocate (reg%intercept)
if (allocated(reg%n_valid_assets)) deallocate (reg%n_valid_assets)
end subroutine reset_cs

end module skf_characteristics_factor_model
