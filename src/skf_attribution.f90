!> Translation of skfolio/attribution (_model/_component.py, _model/_breakdown.py,
!> _model/_asset_by_factor_contribution.py, _model/_attribution.py, _predicted.py,
!> _realized.py, _utils.py): factor-based volatility and return attribution.
!>
!> Result types: attribution_component (systematic, idiosyncratic, unattributed, total),
!> factor_breakdown, family_breakdown, asset_breakdown, asset_by_factor_contribution and
!> attribution, which holds them. A rolling attribution is a rolling_attribution holding one
!> attribution per window and the window-end observation labels (skfolio stacks the window
!> results into arrays with a leading window axis instead; windows(i) is skfolio's
!> attribution[i], and e.g. [(r%windows(i)%total%vol, i = 1, size(r%windows))] is
!> skfolio's attribution.total.vol).
!>
!> Optional breakdowns that skfolio sets to None are unallocated components here (families,
!> assets, asset_by_factor_contrib, factors%family, exposure_std, mu_contrib_uncertainty,
!> weight_std); the scalar optional values (unattributed, component mu_uncertainty) carry a
!> logical flag. The plotting methods and the pandas formatting are not translated; the
!> *_frame functions return the numeric tables as skf_io frames.
!>
!> Arrays use skfolio's axis order: factor_returns(n_observations, n_factors),
!> exposures(n_assets, n_factors) (static) or exposures_3d(n_observations, n_assets,
!> n_factors) (time-varying), weights(n_assets) (static) or weights_2d(n_observations,
!> n_assets).
!>
!> The FamilyConstraintBasis of skfolio (prior/_model/_family_constraint_basis.py), used only
!> by the attribution uncertainty, is represented by family_constraint_basis, which stores the
!> dense change-of-basis matrices R_t (B_reduced = B_full R_t); make_family_constraint_basis
!> builds it from skfolio's compact representation (constrained families and constraint
!> ratios).
module skf_attribution
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, skf_warn
use skf_io, only: frame, label_len
use skf_linalg, only: lu_solve, pinv
implicit none
private
public :: attribution_component, factor_breakdown, family_breakdown, asset_breakdown, &
   asset_by_factor_contribution, attribution, rolling_attribution, family_constraint_basis, &
   make_family_constraint_basis, predicted_factor_attribution, realized_factor_attribution, &
   rolling_realized_factor_attribution, summary_frame, factors_frame, families_frame, &
   assets_frame, asset_factor_frame, currency_family

character(len=*), parameter :: currency_family = 'currency' !< skfolio._constants._CURRENCY

!> One component of the attribution (skfolio Component): systematic, idiosyncratic,
!> unattributed or total. mu (the standalone return) equals mu_contrib.
type :: attribution_component
   real(kind=dp) :: vol_contrib = 0.0_dp         !< volatility contribution
   real(kind=dp) :: pct_total_variance = 0.0_dp  !< share of total variance
   real(kind=dp) :: mu_contrib = 0.0_dp          !< return contribution
   real(kind=dp) :: vol = 0.0_dp                 !< standalone volatility
   real(kind=dp) :: corr_with_ptf = 0.0_dp       !< correlation with the portfolio
   logical :: has_uncertainty = .false.          !< whether mu_uncertainty was computed
   real(kind=dp) :: mu_uncertainty = 0.0_dp      !< standard error of mu_contrib
end type attribution_component

!> per-factor attribution (skfolio FactorBreakdown)
type :: factor_breakdown
   character(len=label_len), allocatable :: names(:)
   character(len=label_len), allocatable :: family(:)  !< unallocated without families
   real(kind=dp), allocatable :: exposure(:)            !< exposure (mean for realized)
   real(kind=dp), allocatable :: exposure_std(:)        !< realized only
   real(kind=dp), allocatable :: vol(:), mu(:), corr_with_ptf(:)
   real(kind=dp), allocatable :: vol_contrib(:), pct_total_variance(:), mu_contrib(:)
   real(kind=dp), allocatable :: mu_contrib_uncertainty(:)  !< with uncertainty only
end type factor_breakdown

!> family-aggregated attribution (skfolio FamilyBreakdown), sorted by decreasing
!> |pct_total_variance|
type :: family_breakdown
   character(len=label_len), allocatable :: names(:)
   real(kind=dp), allocatable :: exposure(:)
   real(kind=dp), allocatable :: exposure_std(:)  !< realized only
   real(kind=dp), allocatable :: vol_contrib(:), pct_total_variance(:), mu_contrib(:)
   real(kind=dp), allocatable :: mu_contrib_uncertainty(:)  !< with uncertainty only
end type family_breakdown

!> per-asset attribution (skfolio AssetBreakdown)
type :: asset_breakdown
   character(len=label_len), allocatable :: names(:)
   real(kind=dp), allocatable :: weight(:)
   real(kind=dp), allocatable :: weight_std(:)  !< realized only
   real(kind=dp), allocatable :: vol(:), mu(:), corr_with_ptf(:)
   real(kind=dp), allocatable :: systematic_vol_contrib(:), idio_vol_contrib(:), vol_contrib(:)
   real(kind=dp), allocatable :: pct_total_variance(:)
   real(kind=dp), allocatable :: systematic_mu_contrib(:), idio_mu_contrib(:), mu_contrib(:)
end type asset_breakdown

!> asset-by-factor contributions (skfolio AssetByFactorContribution), (n_assets, n_factors)
type :: asset_by_factor_contribution
   character(len=label_len), allocatable :: asset_names(:), factor_names(:)
   real(kind=dp), allocatable :: vol_contrib(:, :), mu_contrib(:, :)
end type asset_by_factor_contribution

!> factor attribution result (skfolio Attribution, single point)
type :: attribution
   type(attribution_component) :: systematic, idio, total
   logical :: has_unattributed = .false.        !< realized attribution only
   type(attribution_component) :: unattributed
   type(factor_breakdown) :: factors
   type(family_breakdown), allocatable :: families
   type(asset_breakdown), allocatable :: assets
   type(asset_by_factor_contribution), allocatable :: asset_by_factor_contrib
   logical :: is_realized = .false.
end type attribution

!> rolling realized attribution: one attribution per window, labelled by its last observation
type :: rolling_attribution
   character(len=label_len), allocatable :: observations(:)
   type(attribution), allocatable :: windows(:)
end type rolling_attribution

!> family zero-sum constraint basis: B_reduced(t) = B_full(t) r(t, :, :) and
!> f_full(t) = r(t, :, :) g(t). retained(k) is the full index of reduced factor k.
type :: family_constraint_basis
   integer :: n_full_factors = 0
   integer, allocatable :: retained(:)          !< (n_reduced_factors)
   real(kind=dp), allocatable :: r(:, :, :)     !< (n_observations, n_full, n_reduced)
end type family_constraint_basis

!> validated, lag-aligned and NaN-zeroed inputs of the realized attribution
type :: prepared_inputs
   real(kind=dp), allocatable :: fr(:, :), pr(:), idio(:, :)  !< (T, K), (T), (T, N)
   real(kind=dp), allocatable :: e(:, :, :)                    !< exposures (N, K, T)
   real(kind=dp), allocatable :: w(:, :)                       !< weights (T, N)
   logical :: exposure_static = .true., weights_static = .true.
   logical :: has_unc = .false.
   real(kind=dp), allocatable :: q(:, :), s2(:, :)             !< (T, N)
   logical :: has_basis = .false.
   real(kind=dp), allocatable :: r(:, :, :)                    !< (T, K, K_red)
   integer, allocatable :: retained(:)
   integer :: lag_applied = 0
end type prepared_inputs

contains

! ------------------------------------------------------------------------------------------
! family constraint basis
! ------------------------------------------------------------------------------------------

!> Build the dense basis from skfolio's compact FamilyConstraintBasis: family_of(k) is the
!> constrained family (1..n_families) of full factor k, or 0 for unconstrained factors;
!> dropped(f) is the full index of the dropped factor of family f; constraint_ratios(t, :)
!> holds c_t(j)/c_t(dropped) for the retained factors of each family, families in order and
!> factors in increasing full index within a family (the column order of skfolio when the
!> family factor indices are increasing).
function make_family_constraint_basis(family_of, dropped, constraint_ratios) result(b)
integer, intent(in) :: family_of(:), dropped(:)
real(kind=dp), intent(in) :: constraint_ratios(:, :)
type(family_constraint_basis) :: b
integer :: nk, nr, nt, k, f, j, col
integer, allocatable :: red_of(:)
logical, allocatable :: keep(:)
nk = size(family_of)
nt = size(constraint_ratios, 1)
allocate (keep(nk), red_of(nk))
keep = .true.
keep(dropped) = .false.
nr = count(keep)
b%n_full_factors = nk
b%retained = pack([(k, k=1, nk)], keep)
red_of = 0
do j = 1, nr
   red_of(b%retained(j)) = j
end do
allocate (b%r(nt, nk, nr))
b%r = 0.0_dp
do j = 1, nr
   b%r(:, b%retained(j), j) = 1.0_dp
end do
col = 0
do f = 1, size(dropped)
   do k = 1, nk
      if (family_of(k) /= f .or. k == dropped(f)) cycle
      col = col + 1
      b%r(:, dropped(f), red_of(k)) = -constraint_ratios(:, col)
   end do
end do
end function make_family_constraint_basis

! ------------------------------------------------------------------------------------------
! predicted attribution
! ------------------------------------------------------------------------------------------

!> Predicted (ex-ante) factor volatility and return attribution (skfolio
!> predicted_factor_attribution). Sigma = B F B' + D, mu = B mu_f + mu_perp. Give the
!> idiosyncratic covariance either as variances idio_variances(n_assets) or as a matrix
!> idio_covariance(n_assets, n_assets). All inputs are per period; outputs are annualized
!> with annualization_factor (default 252). NaN loadings, idiosyncratic variances and
!> idio_mu mark non-investable assets and are replaced by 0 (with a warning when such an
!> asset has a non-zero weight).
subroutine predicted_factor_attribution(attr, weights, loading_matrix, factor_covariance, &
   asset_names, factor_names, idio_variances, idio_covariance, factor_families, factor_mu, &
   idio_mu, annualization_factor, compute_asset_breakdowns, stat)
type(attribution), intent(out) :: attr
real(kind=dp), intent(in) :: weights(:), loading_matrix(:, :), factor_covariance(:, :)
character(len=*), intent(in) :: asset_names(:), factor_names(:)
real(kind=dp), intent(in), optional :: idio_variances(:), idio_covariance(:, :)
character(len=*), intent(in), optional :: factor_families(:)
real(kind=dp), intent(in), optional :: factor_mu(:), idio_mu(:)
real(kind=dp), intent(in), optional :: annualization_factor
logical, intent(in), optional :: compute_asset_breakdowns
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: b(:, :), fcov(:, :), icov(:, :), fmu(:), imu(:), x(:), fx(:)
real(kind=dp), allocatable :: fvol(:)
logical, allocatable :: non_inv(:)
real(kind=dp) :: ann, sys_var, idio_var, total_var, total_vol, sys_vol, idio_vol
integer :: na, nf, i, j
logical :: do_assets
character(len=:), allocatable :: msg
if (present(stat)) stat = 0
ann = 252.0_dp
if (present(annualization_factor)) ann = annualization_factor
do_assets = .true.
if (present(compute_asset_breakdowns)) do_assets = compute_asset_breakdowns
na = size(weights)
nf = size(loading_matrix, 2)
if (size(loading_matrix, 1) /= na) then
   call raise_error(skf_value_error, '`loading_matrix` must have n_assets rows.', stat)
   return
end if
if (size(factor_covariance, 1) /= nf .or. size(factor_covariance, 2) /= nf) then
   call raise_error(skf_value_error, '`factor_covariance` shape does not match n_factors.', &
      stat)
   return
end if
if (present(idio_variances)) then
   if (size(idio_variances) /= na) then
      call raise_error(skf_value_error, '`idio_covariance` length does not match n_assets.', &
         stat)
      return
   end if
   allocate (icov(na, na))
   icov = 0.0_dp
   do i = 1, na
      icov(i, i) = idio_variances(i)
   end do
else if (present(idio_covariance)) then
   if (size(idio_covariance, 1) /= na .or. size(idio_covariance, 2) /= na) then
      call raise_error(skf_value_error, '`idio_covariance` shape does not match n_assets.', &
         stat)
      return
   end if
   icov = idio_covariance
else
   call raise_error(skf_value_error, '`idio_covariance` is required.', stat)
   return
end if
if (size(factor_names) /= nf) then
   call raise_error(skf_value_error, '`factor_names` length does not match n_factors.', stat)
   return
end if
if (size(asset_names) /= na) then
   call raise_error(skf_value_error, '`asset_names` length does not match n_assets.', stat)
   return
end if
if (present(factor_families)) then
   if (size(factor_families) /= nf) then
      call raise_error(skf_value_error, &
         '`factor_families` length does not match n_factors.', stat)
      return
   end if
end if
fmu = spread(0.0_dp, 1, nf)
if (present(factor_mu)) then
   if (size(factor_mu) /= nf) then
      call raise_error(skf_value_error, '`factor_mu` length does not match n_factors.', stat)
      return
   end if
   fmu = factor_mu
end if
imu = spread(0.0_dp, 1, na)
if (present(idio_mu)) then
   if (size(idio_mu) /= na) then
      call raise_error(skf_value_error, '`idio_mu` length does not match n_assets.', stat)
      return
   end if
   imu = idio_mu
end if
if (any(is_nan(weights))) then
   call raise_error(skf_value_error, nan_message(weights, 'weights'), stat)
   return
end if
if (any(is_nan(factor_covariance))) then
   call raise_error(skf_value_error, nan_message(reshape(factor_covariance, [nf*nf]), &
      'factor_covariance'), stat)
   return
end if
if (any(is_nan(fmu))) then
   call raise_error(skf_value_error, nan_message(fmu, 'factor_mu'), stat)
   return
end if
b = loading_matrix
allocate (non_inv(na))
do i = 1, na
   non_inv(i) = any(is_nan(b(i, :))) .or. is_nan(icov(i, i)) .or. is_nan(imu(i))
end do
if (any(non_inv)) then
   if (any(non_inv .and. abs(weights) > 0.0_dp)) then
      msg = ''
      do i = 1, na
         if (non_inv(i) .and. abs(weights(i)) > 0.0_dp) msg = msg//' '//trim(asset_names(i))
      end do
      call skf_warn(int_str(count(non_inv .and. abs(weights) > 0.0_dp))// &
         ' asset(s) have non-zero weight but NaN model estimates (delisted or '// &
         'non-investable):'//msg//'. Their contributions are zeroed out in the decomposition.')
   end if
   where (is_nan(b)) b = 0.0_dp
   where (is_nan(icov)) icov = 0.0_dp
   where (is_nan(imu)) imu = 0.0_dp
end if
fcov = factor_covariance*ann
icov = icov*ann
fmu = fmu*ann
imu = imu*ann

x = matmul(weights, b)
fx = matmul(fcov, x)
sys_var = dot_product(x, fx)
idio_var = dot_product(weights, matmul(icov, weights))
total_var = sys_var + idio_var
if (total_var <= 0.0_dp) then
   call raise_error(skf_value_error, 'Non-positive total variance. Check inputs for '// &
      'alignment and unit consistency.', stat)
   return
end if
total_vol = sqrt(total_var)
sys_vol = sqrt(sys_var)
idio_vol = sqrt(idio_var)

attr%is_realized = .false.
attr%systematic = attribution_component(vol_contrib=sys_var/total_vol, &
   pct_total_variance=sys_var/total_var, mu_contrib=sum(x*fmu), vol=sys_vol, &
   corr_with_ptf=sys_vol/total_vol)
attr%idio = attribution_component(vol_contrib=idio_var/total_vol, &
   pct_total_variance=idio_var/total_var, mu_contrib=dot_product(weights, imu), &
   vol=idio_vol, corr_with_ptf=idio_vol/total_vol)
attr%total = attribution_component(vol_contrib=total_vol, pct_total_variance=1.0_dp, &
   mu_contrib=attr%systematic%mu_contrib + attr%idio%mu_contrib, vol=total_vol, &
   corr_with_ptf=1.0_dp)

allocate (fvol(nf))
do j = 1, nf
   fvol(j) = sqrt(max(fcov(j, j), 0.0_dp))
end do
associate (f => attr%factors)
   f%names = factor_names
   if (present(factor_families)) f%family = factor_families
   f%exposure = x
   f%vol = fvol
   allocate (f%corr_with_ptf(nf))
   where (fvol > 0.0_dp)
      f%corr_with_ptf = fx/(fvol*total_vol)
   elsewhere
      f%corr_with_ptf = nan()
   end where
   f%vol_contrib = x*fx/total_vol
   f%pct_total_variance = f%vol_contrib/total_vol
   f%mu = fmu
   f%mu_contrib = x*fmu
end associate

if (present(factor_families)) then
   allocate (attr%families)
   call family_breakdown_from_factors(attr%factors, factor_families, attr%families)
end if

if (do_assets) then
   allocate (attr%assets, attr%asset_by_factor_contrib)
   call predicted_assets(weights, b, fcov, icov, fmu, imu, fx, total_vol, asset_names, &
      factor_names, attr%assets, attr%asset_by_factor_contrib)
end if
end subroutine predicted_factor_attribution

subroutine predicted_assets(w, b, fcov, icov, fmu, imu, fx, total_vol, asset_names, &
   factor_names, assets, abf)
real(kind=dp), intent(in) :: w(:), b(:, :), fcov(:, :), icov(:, :), fmu(:), imu(:), fx(:)
real(kind=dp), intent(in) :: total_vol
character(len=*), intent(in) :: asset_names(:), factor_names(:)
type(asset_breakdown), intent(out) :: assets
type(asset_by_factor_contribution), intent(out) :: abf
real(kind=dp), allocatable :: sys_cov(:, :), full_cov(:, :), cov_w(:), bmu(:)
integer :: na, i
na = size(w)
sys_cov = matmul(matmul(b, fcov), transpose(b))
full_cov = sys_cov + icov
assets%names = asset_names
assets%weight = w
allocate (assets%vol(na), assets%corr_with_ptf(na))
do i = 1, na
   assets%vol(i) = sqrt(max(full_cov(i, i), 0.0_dp))
end do
bmu = matmul(b, fmu)
assets%mu = bmu + imu
cov_w = matmul(full_cov, w)
where (assets%vol > 0.0_dp)
   assets%corr_with_ptf = cov_w/(assets%vol*total_vol)
elsewhere
   assets%corr_with_ptf = nan()
end where
assets%vol_contrib = w*cov_w/total_vol
assets%systematic_vol_contrib = w*matmul(sys_cov, w)/total_vol
assets%idio_vol_contrib = w*matmul(icov, w)/total_vol
assets%pct_total_variance = assets%vol_contrib/total_vol
assets%systematic_mu_contrib = w*bmu
assets%idio_mu_contrib = w*imu
assets%mu_contrib = assets%systematic_mu_contrib + assets%idio_mu_contrib
abf%asset_names = asset_names
abf%factor_names = factor_names
abf%vol_contrib = spread(w, 2, size(fx))*spread(fx, 1, na)*b/total_vol
abf%mu_contrib = spread(w, 2, size(fmu))*spread(fmu, 1, na)*b
end subroutine predicted_assets

!> family breakdown of predicted attribution (sums of the factor values per family)
subroutine family_breakdown_from_factors(f, families, fam)
type(factor_breakdown), intent(in) :: f
character(len=*), intent(in) :: families(:)
type(family_breakdown), intent(out) :: fam
character(len=label_len), allocatable :: u(:)
integer, allocatable :: order(:)
real(kind=dp), allocatable :: e(:), v(:), p(:), m(:)
integer :: nu, i
logical, allocatable :: sel(:)
u = unique_sorted(families)
nu = size(u)
allocate (e(nu), v(nu), p(nu), m(nu))
do i = 1, nu
   sel = families == u(i)
   e(i) = sum(f%exposure, mask=sel)
   v(i) = sum(f%vol_contrib, mask=sel)
   p(i) = sum(f%pct_total_variance, mask=sel)
   m(i) = sum(f%mu_contrib, mask=sel)
end do
order = argsort_desc_abs(p)
fam%names = u(order)
fam%exposure = e(order)
fam%vol_contrib = v(order)
fam%pct_total_variance = p(order)
fam%mu_contrib = m(order)
end subroutine family_breakdown_from_factors

! ------------------------------------------------------------------------------------------
! realized attribution
! ------------------------------------------------------------------------------------------

!> Realized (ex-post) factor volatility and return attribution (skfolio
!> realized_factor_attribution): R_P,t = sum_k x_k,t f_k,t + eps_P,t + eta_P,t with
!> x_t = B_{t-lag}' w_t. Give exposures(n_assets, n_factors) (static) or
!> exposures_3d(n_observations, n_assets, n_factors) (time-varying, as-of convention:
!> exposure_lag, default 1, aligns exposures at t-lag with returns at t), and
!> weights(n_assets) or weights_2d(n_observations, n_assets). NaN exposures or idiosyncratic
!> returns mark inactive entries and are zeroed. With compute_uncertainty (default false),
!> regression_weights and idio_variances (n_observations, n_assets) are required and the
!> standard errors of the mean return contributions are computed (in the reduced basis of
!> family_basis when given; its observations match the inputs before lag alignment).
subroutine realized_factor_attribution(attr, asset_names, factor_names, factor_returns, &
   portfolio_returns, idio_returns, exposures, exposures_3d, weights, weights_2d, &
   factor_families, exposure_lag, idio_variances, regression_weights, family_basis, &
   annualization_factor, compute_asset_breakdowns, compute_uncertainty, stat)
type(attribution), intent(out) :: attr
character(len=*), intent(in) :: asset_names(:), factor_names(:)
real(kind=dp), intent(in) :: factor_returns(:, :), portfolio_returns(:), idio_returns(:, :)
real(kind=dp), intent(in), optional :: exposures(:, :), exposures_3d(:, :, :)
real(kind=dp), intent(in), optional :: weights(:), weights_2d(:, :)
character(len=*), intent(in), optional :: factor_families(:)
integer, intent(in), optional :: exposure_lag
real(kind=dp), intent(in), optional :: idio_variances(:, :), regression_weights(:, :)
type(family_constraint_basis), intent(in), optional :: family_basis
real(kind=dp), intent(in), optional :: annualization_factor
logical, intent(in), optional :: compute_asset_breakdowns, compute_uncertainty
integer, intent(out), optional :: stat
type(prepared_inputs) :: d
integer :: ierr
if (present(stat)) stat = 0
call prepare_inputs(d, factor_returns, portfolio_returns, idio_returns, exposures, &
   exposures_3d, weights, weights_2d, exposure_lag, idio_variances, regression_weights, &
   family_basis, compute_uncertainty, asset_names, factor_names, factor_families, &
   ierr, stat)
if (ierr /= 0) return
call realized_core(attr, d, 1, size(d%fr, 1), asset_names, factor_names, factor_families, &
   annualization_factor, compute_asset_breakdowns, .true., ierr, stat)
end subroutine realized_factor_attribution

!> Rolling realized attribution (skfolio rolling_realized_factor_attribution): the realized
!> attribution over windows of window_size (default 60) observations advancing by step
!> (default 21), after the exposure lag is applied to the whole sample. observations are the
!> labels of the input rows; each window is labelled by its last observation. Asset-by-factor
!> contributions are kept only with compute_asset_factor_contribs (default false).
subroutine rolling_realized_factor_attribution(res, observations, asset_names, factor_names, &
   factor_returns, portfolio_returns, idio_returns, exposures, exposures_3d, weights, &
   weights_2d, window_size, step, factor_families, exposure_lag, idio_variances, &
   regression_weights, family_basis, annualization_factor, compute_asset_breakdowns, &
   compute_asset_factor_contribs, compute_uncertainty, stat)
type(rolling_attribution), intent(out) :: res
character(len=*), intent(in) :: observations(:), asset_names(:), factor_names(:)
real(kind=dp), intent(in) :: factor_returns(:, :), portfolio_returns(:), idio_returns(:, :)
real(kind=dp), intent(in), optional :: exposures(:, :), exposures_3d(:, :, :)
real(kind=dp), intent(in), optional :: weights(:), weights_2d(:, :)
integer, intent(in), optional :: window_size, step
character(len=*), intent(in), optional :: factor_families(:)
integer, intent(in), optional :: exposure_lag
real(kind=dp), intent(in), optional :: idio_variances(:, :), regression_weights(:, :)
type(family_constraint_basis), intent(in), optional :: family_basis
real(kind=dp), intent(in), optional :: annualization_factor
logical, intent(in), optional :: compute_asset_breakdowns, compute_asset_factor_contribs
logical, intent(in), optional :: compute_uncertainty
integer, intent(out), optional :: stat
type(prepared_inputs) :: d
integer :: ierr, ws, st, nt, nw, i, start, lag
logical :: keep_abf
if (present(stat)) stat = 0
ws = 60
if (present(window_size)) ws = window_size
st = 21
if (present(step)) st = step
keep_abf = .false.
if (present(compute_asset_factor_contribs)) keep_abf = compute_asset_factor_contribs
call prepare_inputs(d, factor_returns, portfolio_returns, idio_returns, exposures, &
   exposures_3d, weights, weights_2d, exposure_lag, idio_variances, regression_weights, &
   family_basis, compute_uncertainty, asset_names, factor_names, factor_families, &
   ierr, stat)
if (ierr /= 0) return
nt = size(d%fr, 1)
lag = d%lag_applied
if (size(observations) - lag /= nt) then
   call raise_error(skf_value_error, '`observations` length does not match n_observations.', &
      stat)
   return
end if
if (ws > nt) then
   call raise_error(skf_value_error, '`window_size` exceeds n_observations.', stat)
   return
end if
if (ws < 2) then
   call raise_error(skf_value_error, '`window_size` must be >= 2.', stat)
   return
end if
if (st < 1) then
   call raise_error(skf_value_error, '`step` must be >= 1.', stat)
   return
end if
nw = (nt - ws)/st + 1
allocate (res%observations(nw), res%windows(nw))
do i = 1, nw
   start = 1 + (i - 1)*st
   res%observations(i) = observations(lag + start + ws - 1)
   call realized_core(res%windows(i), d, start, start + ws - 1, asset_names, factor_names, &
      factor_families, annualization_factor, compute_asset_breakdowns, keep_abf, ierr, stat)
   if (ierr /= 0) return
end do
end subroutine rolling_realized_factor_attribution

!> validate the realized attribution inputs, apply the exposure lag, zero inactive entries
subroutine prepare_inputs(d, factor_returns, portfolio_returns, idio_returns, exposures, &
   exposures_3d, weights, weights_2d, exposure_lag, idio_variances, regression_weights, &
   family_basis, compute_uncertainty, asset_names, factor_names, factor_families, ierr, stat)
type(prepared_inputs), intent(out) :: d
real(kind=dp), intent(in) :: factor_returns(:, :), portfolio_returns(:), idio_returns(:, :)
real(kind=dp), intent(in), optional :: exposures(:, :), exposures_3d(:, :, :)
real(kind=dp), intent(in), optional :: weights(:), weights_2d(:, :)
integer, intent(in), optional :: exposure_lag
real(kind=dp), intent(in), optional :: idio_variances(:, :), regression_weights(:, :)
type(family_constraint_basis), intent(in), optional :: family_basis
logical, intent(in), optional :: compute_uncertainty
character(len=*), intent(in) :: asset_names(:), factor_names(:)
character(len=*), intent(in), optional :: factor_families(:)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
logical :: unc
logical, allocatable :: inactive(:, :)
integer :: nt, nk, na, lag, t, n
ierr = 1
unc = .false.
if (present(compute_uncertainty)) unc = compute_uncertainty
lag = 1
if (present(exposure_lag)) lag = exposure_lag
nt = size(factor_returns, 1)
nk = size(factor_returns, 2)
if (unc) then
   if (.not. (present(regression_weights) .and. present(idio_variances))) then
      call raise_error(skf_value_error, '`compute_uncertainty=True` requires both '// &
         '`regression_weights` and `idio_variances` to be provided.', stat)
      return
   end if
   if (any(is_nan(regression_weights))) then
      call raise_error(skf_value_error, nan_message(reshape(regression_weights, &
         [size(regression_weights)]), 'regression_weights'), stat)
      return
   end if
end if
if (any(is_nan(factor_returns))) then
   call raise_error(skf_value_error, nan_message(reshape(factor_returns, &
      [size(factor_returns)]), 'factor_returns'), stat)
   return
end if
if (any(is_nan(portfolio_returns))) then
   call raise_error(skf_value_error, nan_message(portfolio_returns, 'portfolio_returns'), stat)
   return
end if
if (present(weights)) then
   if (any(is_nan(weights))) then
      call raise_error(skf_value_error, nan_message(weights, 'weights'), stat)
      return
   end if
else if (present(weights_2d)) then
   if (any(is_nan(weights_2d))) then
      call raise_error(skf_value_error, nan_message(reshape(weights_2d, [size(weights_2d)]), &
         'weights'), stat)
      return
   end if
else
   call raise_error(skf_value_error, '`weights` is required.', stat)
   return
end if
! shapes
if (size(portfolio_returns) /= nt) then
   call raise_error(skf_value_error, '`portfolio_returns` length does not match '// &
      'n_observations from factor_returns.', stat)
   return
end if
if (present(exposures)) then
   na = size(exposures, 1)
   if (size(exposures, 2) /= nk) then
      call raise_error(skf_value_error, '`exposures` has the wrong number of factors.', stat)
      return
   end if
else if (present(exposures_3d)) then
   na = size(exposures_3d, 2)
   if (size(exposures_3d, 1) /= nt) then
      call raise_error(skf_value_error, '`exposures` has the wrong number of observations.', &
         stat)
      return
   end if
   if (size(exposures_3d, 3) /= nk) then
      call raise_error(skf_value_error, '`exposures` has the wrong number of factors.', stat)
      return
   end if
else
   call raise_error(skf_value_error, '`exposures` is required.', stat)
   return
end if
if (present(weights)) then
   if (size(weights) /= na) then
      call raise_error(skf_value_error, '`weights` length does not match n_assets.', stat)
      return
   end if
else
   if (size(weights_2d, 1) /= nt .or. size(weights_2d, 2) /= na) then
      call raise_error(skf_value_error, '`weights` must have shape (n_observations, '// &
         'n_assets).', stat)
      return
   end if
end if
if (size(idio_returns, 1) /= nt .or. size(idio_returns, 2) /= na) then
   call raise_error(skf_value_error, '`idio_returns` must have shape (n_observations, '// &
      'n_assets).', stat)
   return
end if
if (size(factor_names) /= nk) then
   call raise_error(skf_value_error, '`factor_names` length does not match n_factors.', stat)
   return
end if
if (size(asset_names) /= na) then
   call raise_error(skf_value_error, '`asset_names` length does not match n_assets.', stat)
   return
end if
if (present(factor_families)) then
   if (size(factor_families) /= nk) then
      call raise_error(skf_value_error, '`factor_families` length does not match n_factors.', &
         stat)
      return
   end if
end if
if (unc) then
   if (any(shape(regression_weights) /= [nt, na]) .or. &
      any(shape(idio_variances) /= [nt, na])) then
      call raise_error(skf_value_error, '`idio_variances` must have the same shape as '// &
         '`regression_weights` (n_observations, n_assets).', stat)
      return
   end if
end if

! lag alignment (time-varying exposures only)
d%exposure_static = present(exposures)
d%weights_static = present(weights)
if (d%exposure_static .or. lag <= 0) lag = 0
d%lag_applied = lag
d%fr = factor_returns(lag + 1:, :)
d%pr = portfolio_returns(lag + 1:)
d%idio = idio_returns(lag + 1:, :)
nt = nt - lag
allocate (d%e(na, nk, nt), d%w(nt, na))
if (d%exposure_static) then
   do t = 1, nt
      d%e(:, :, t) = exposures
   end do
else
   do t = 1, nt
      d%e(:, :, t) = exposures_3d(t, :, :)
   end do
end if
if (d%weights_static) then
   d%w = spread(weights, 1, nt)
else
   d%w = weights_2d(lag + 1:, :)
end if
d%has_unc = unc
if (unc) then
   d%q = regression_weights(lag + 1:, :)
   d%s2 = idio_variances(lag + 1:, :)
end if
d%has_basis = unc .and. present(family_basis)
if (d%has_basis) then
   if (size(family_basis%r, 1) /= nt + lag .or. size(family_basis%r, 2) /= nk) then
      call raise_error(skf_value_error, '`family_constraint_basis` does not match the '// &
         'observations and factors.', stat)
      return
   end if
   d%r = family_basis%r(1:nt, :, :)
   d%retained = family_basis%retained
end if

! inactive entries: NaN idiosyncratic return or NaN exposure
allocate (inactive(nt, na))
do t = 1, nt
   do n = 1, na
      inactive(t, n) = is_nan(d%idio(t, n)) .or. any(is_nan(d%e(n, :, t)))
   end do
end do
if (d%exposure_static .and. any(is_nan(d%idio))) d%exposure_static = .false.
do t = 1, nt
   do n = 1, na
      if (inactive(t, n)) then
         d%idio(t, n) = 0.0_dp
         d%e(n, :, t) = 0.0_dp
      end if
   end do
end do
if (unc) then
   where (inactive .or. is_nan(d%s2))
      d%q = 0.0_dp
      d%s2 = 0.0_dp
   end where
end if
ierr = 0
end subroutine prepare_inputs

!> realized attribution over the observations t1..t2 of the prepared inputs
subroutine realized_core(attr, d, t1, t2, asset_names, factor_names, families, &
   annualization_factor, compute_asset_breakdowns, keep_abf, ierr, stat)
type(attribution), intent(out) :: attr
type(prepared_inputs), intent(in) :: d
integer, intent(in) :: t1, t2
character(len=*), intent(in) :: asset_names(:), factor_names(:)
character(len=*), intent(in), optional :: families(:)
real(kind=dp), intent(in), optional :: annualization_factor
logical, intent(in), optional :: compute_asset_breakdowns
logical, intent(in) :: keep_abf
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: pr(:), fr(:, :), c(:), ptf(:, :), pnl(:, :), sys_pnl(:), &
   idio_pnl(:), un_pnl(:), fmu(:), fvol(:), fcov(:), fvar(:), per_factor(:), per_family(:)
real(kind=dp) :: ann, sa, total_mu, total_vol, sys_unc, sys_vol, sys_cov, idio_vol, &
   idio_cov, un_vol, un_cov
integer :: nt, nk, t, k
logical :: do_assets, is_static
ierr = 1
ann = 252.0_dp
if (present(annualization_factor)) ann = annualization_factor
sa = sqrt(ann)
do_assets = .true.
if (present(compute_asset_breakdowns)) do_assets = compute_asset_breakdowns
nt = t2 - t1 + 1
nk = size(d%fr, 2)
pr = d%pr(t1:t2)
fr = d%fr(t1:t2, :)
total_mu = sum(pr)/nt
total_vol = std(pr, 1)
if (.not. (total_vol > 0.0_dp)) then
   call raise_error(skf_value_error, 'Non-positive total volatility. Check Portfolio Returns.', &
      stat)
   return
end if
c = pr - total_mu
allocate (fmu(nk), fvol(nk), fcov(nk), ptf(nt, nk), fvar(nk))
do k = 1, nk
   fmu(k) = sum(fr(:, k))/nt
   fvol(k) = std(fr(:, k), 1)
   fcov(k) = cov_centered(fr(:, k), c)
end do
do t = 1, nt
   ptf(t, :) = matmul(d%w(t1 + t - 1, :), d%e(:, :, t1 + t - 1))
end do
is_static = d%exposure_static .and. d%weights_static
pnl = ptf*fr
do k = 1, nk
   fvar(k) = cov_centered(pnl(:, k), c)
end do

associate (f => attr%factors)
   f%names = factor_names
   if (present(families)) f%family = families
   allocate (f%exposure(nk), f%exposure_std(nk), f%corr_with_ptf(nk))
   do k = 1, nk
      if (is_static) then
         f%exposure(k) = ptf(1, k)
         f%exposure_std(k) = 0.0_dp
      else
         f%exposure(k) = sum(ptf(:, k))/nt
         f%exposure_std(k) = std(ptf(:, k), 1)
      end if
   end do
   where (fvol > 0.0_dp)
      f%corr_with_ptf = fcov/(fvol*total_vol)
   elsewhere
      f%corr_with_ptf = nan()
   end where
   f%vol = fvol*sa
   f%vol_contrib = fvar/total_vol*sa
   f%pct_total_variance = fvar/total_vol/total_vol
   f%mu = fmu*ann
   f%mu_contrib = sum(pnl, dim=1)/nt*ann
end associate

if (d%has_unc) then
   call attribution_uncertainty(d, t1, t2, ptf, families, ann, sys_unc, per_factor, &
      per_family)
   attr%factors%mu_contrib_uncertainty = per_factor
end if

sys_pnl = sum(pnl, dim=2)
sys_vol = std(sys_pnl, 1)
sys_cov = cov_centered(sys_pnl, c)
idio_pnl = sum(d%w(t1:t2, :)*d%idio(t1:t2, :), dim=2)
idio_vol = std(idio_pnl, 1)
idio_cov = cov_centered(idio_pnl, c)
un_pnl = pr - sys_pnl - idio_pnl
un_vol = std(un_pnl, 1)
un_cov = cov_centered(un_pnl, c)

attr%is_realized = .true.
attr%systematic = attribution_component(vol_contrib=sum(fvar)/total_vol*sa, &
   pct_total_variance=sum(fvar)/total_vol/total_vol, &
   mu_contrib=sum(sum(pnl, dim=1)/nt)*ann, vol=sys_vol*sa, &
   corr_with_ptf=safe_divide(sys_cov, sys_vol*total_vol, nan(), 1.0e-12_dp))
attr%idio = attribution_component(vol_contrib=idio_cov/total_vol*sa, &
   pct_total_variance=idio_cov/total_vol/total_vol, mu_contrib=sum(idio_pnl)/nt*ann, &
   vol=idio_vol*sa, corr_with_ptf=safe_divide(idio_cov, idio_vol*total_vol, nan(), &
   1.0e-12_dp))
attr%has_unattributed = .true.
attr%unattributed = attribution_component(vol_contrib=un_cov/total_vol*sa, &
   pct_total_variance=un_cov/total_vol/total_vol, mu_contrib=sum(un_pnl)/nt*ann, &
   vol=un_vol*sa, corr_with_ptf=safe_divide(un_cov, un_vol*total_vol, nan(), 1.0e-12_dp))
attr%total = attribution_component(vol_contrib=total_vol*sa, pct_total_variance=1.0_dp, &
   mu_contrib=total_mu*ann, vol=total_vol*sa, corr_with_ptf=1.0_dp)
if (d%has_unc) then
   attr%systematic%has_uncertainty = .true.
   attr%systematic%mu_uncertainty = sys_unc
   attr%idio%has_uncertainty = .true.
   attr%idio%mu_uncertainty = sys_unc
end if

if (present(families)) then
   allocate (attr%families)
   call realized_family_breakdown(attr%factors, families, ptf, is_static, per_family, &
      d%has_unc, attr%families)
end if

if (do_assets) then
   allocate (attr%assets)
   if (keep_abf) allocate (attr%asset_by_factor_contrib)
   call realized_assets(d, t1, t2, fr, c, total_vol, ann, asset_names, factor_names, &
      attr%assets, keep_abf, attr%asset_by_factor_contrib)
end if
ierr = 0
end subroutine realized_core

subroutine realized_family_breakdown(f, families, ptf, is_static, per_family, has_unc, fam)
type(factor_breakdown), intent(in) :: f
character(len=*), intent(in) :: families(:)
real(kind=dp), intent(in) :: ptf(:, :)
logical, intent(in) :: is_static, has_unc
real(kind=dp), intent(in), allocatable :: per_family(:)
type(family_breakdown), intent(out) :: fam
character(len=label_len), allocatable :: u(:)
integer, allocatable :: order(:)
real(kind=dp), allocatable :: e(:), es(:), v(:), p(:), m(:)
logical, allocatable :: sel(:)
integer :: nu, i, t
u = unique_sorted(families)
nu = size(u)
allocate (e(nu), es(nu), v(nu), p(nu), m(nu))
do i = 1, nu
   sel = families == u(i)
   e(i) = sum(f%exposure, mask=sel)
   if (is_static) then
      es(i) = 0.0_dp
   else
      es(i) = std([(sum(ptf(t, :), mask=sel), t=1, size(ptf, 1))], 1)
   end if
   v(i) = sum(f%vol_contrib, mask=sel)
   p(i) = sum(f%pct_total_variance, mask=sel)
   m(i) = sum(f%mu_contrib, mask=sel)
end do
order = argsort_desc_abs(p)
fam%names = u(order)
fam%exposure = e(order)
fam%exposure_std = es(order)
fam%vol_contrib = v(order)
fam%pct_total_variance = p(order)
fam%mu_contrib = m(order)
if (has_unc) fam%mu_contrib_uncertainty = per_family(order)
end subroutine realized_family_breakdown

subroutine realized_assets(d, t1, t2, fr, c, total_vol, ann, asset_names, factor_names, &
   assets, keep_abf, abf)
type(prepared_inputs), intent(in) :: d
integer, intent(in) :: t1, t2
real(kind=dp), intent(in) :: fr(:, :), c(:), total_vol, ann
character(len=*), intent(in) :: asset_names(:), factor_names(:)
type(asset_breakdown), intent(out) :: assets
logical, intent(in) :: keep_abf
type(asset_by_factor_contribution), intent(inout), allocatable :: abf
real(kind=dp), allocatable :: sys_ret(:, :), w(:, :), idio(:, :), sys_cov(:), idio_cov(:), &
   cov_w(:), pnl(:), sys_vc(:), idio_vc(:), sys_mc(:), idio_mc(:), wcol(:)
real(kind=dp) :: sa, pm
integer :: nt, na, nk, t, n, k
nt = t2 - t1 + 1
na = size(d%w, 2)
nk = size(fr, 2)
sa = sqrt(ann)
w = d%w(t1:t2, :)
idio = d%idio(t1:t2, :)
allocate (sys_ret(nt, na))
do t = 1, nt
   sys_ret(t, :) = matmul(d%e(:, :, t1 + t - 1), fr(t, :))
end do
allocate (assets%vol(na), assets%mu(na), sys_cov(na), idio_cov(na), sys_vc(na), &
   idio_vc(na), sys_mc(na), idio_mc(na), assets%weight(na), assets%weight_std(na), &
   assets%corr_with_ptf(na))
do n = 1, na
   assets%vol(n) = std(sys_ret(:, n) + idio(:, n), 1)
   assets%mu(n) = sum(sys_ret(:, n) + idio(:, n))/nt
   sys_cov(n) = cov_centered(sys_ret(:, n), c)
   idio_cov(n) = cov_centered(idio(:, n), c)
   if (d%weights_static) then
      assets%weight(n) = w(1, n)
      assets%weight_std(n) = 0.0_dp
      sys_vc(n) = w(1, n)*sys_cov(n)/total_vol
      idio_vc(n) = w(1, n)*idio_cov(n)/total_vol
      sys_mc(n) = w(1, n)*(sum(sys_ret(:, n))/nt)
      idio_mc(n) = w(1, n)*(sum(idio(:, n))/nt)
   else
      wcol = w(:, n)
      assets%weight(n) = sum(wcol)/nt
      assets%weight_std(n) = std(wcol, 0)
      sys_vc(n) = cov_centered(wcol*sys_ret(:, n), c)/total_vol
      idio_vc(n) = cov_centered(wcol*idio(:, n), c)/total_vol
      sys_mc(n) = sum(wcol*sys_ret(:, n))/nt
      idio_mc(n) = sum(wcol*idio(:, n))/nt
   end if
end do
cov_w = sys_cov + idio_cov
where (assets%vol > 0.0_dp)
   assets%corr_with_ptf = cov_w/(assets%vol*total_vol)
elsewhere
   assets%corr_with_ptf = nan()
end where
assets%names = asset_names
assets%vol = assets%vol*sa
assets%mu = assets%mu*ann
assets%systematic_vol_contrib = sys_vc*sa
assets%idio_vol_contrib = idio_vc*sa
assets%vol_contrib = (sys_vc + idio_vc)*sa
assets%pct_total_variance = (sys_vc + idio_vc)/total_vol
assets%systematic_mu_contrib = sys_mc*ann
assets%idio_mu_contrib = idio_mc*ann
assets%mu_contrib = (sys_mc + idio_mc)*ann
if (.not. keep_abf) return
abf%asset_names = asset_names
abf%factor_names = factor_names
allocate (abf%vol_contrib(na, nk), abf%mu_contrib(na, nk), pnl(nt))
do k = 1, nk
   do n = 1, na
      do t = 1, nt
         pnl(t) = w(t, n)*d%e(n, k, t1 + t - 1)*fr(t, k)
      end do
      pm = sum(pnl)/nt
      abf%mu_contrib(n, k) = pm*ann
      abf%vol_contrib(n, k) = sum((pnl - pm)*c)/((nt - 1)*total_vol)*sa
   end do
end do
end subroutine realized_assets

!> standard errors of the realized mean return attribution (skfolio
!> _compute_attribution_uncertainty): sandwich covariance of the cross-sectional factor
!> return estimates, Var(f_t) = (B'WB)^-1 B'W Omega W B (B'WB)^-1, propagated with the
!> portfolio factor exposures g_t; currency factors (family 'currency') are excluded from
!> the regression and get NaN standard errors
subroutine attribution_uncertainty(d, t1, t2, ptf, families, ann, sys_unc, per_factor, &
   per_family)
type(prepared_inputs), intent(in) :: d
integer, intent(in) :: t1, t2
real(kind=dp), intent(in) :: ptf(:, :), ann
character(len=*), intent(in), optional :: families(:)
real(kind=dp), intent(out) :: sys_unc
real(kind=dp), allocatable, intent(out) :: per_factor(:), per_family(:)
logical, allocatable :: is_cur(:), reg_mask(:)
integer, allocatable :: idx(:), fam_of(:)
character(len=label_len), allocatable :: u(:)
real(kind=dp), allocatable :: x(:, :), g(:), gram(:, :, :), mid(:, :, :), v(:, :, :), &
   a(:, :), at(:, :), vt(:, :), vred(:, :), vfull(:, :), rt(:, :), gf(:), fvar(:), famvar(:), &
   gi(:, :)
real(kind=dp) :: scale, total, qn, sn
integer :: nt, nk, na, nr, m, t, n, i, j, k
logical :: ok, all_ok
nt = t2 - t1 + 1
nk = size(d%fr, 2)
na = size(d%w, 2)
allocate (is_cur(nk))
is_cur = .false.
if (present(families)) is_cur = families == currency_family
if (d%has_basis) then
   nr = size(d%retained)
   reg_mask = .not. is_cur(d%retained)
else
   nr = nk
   reg_mask = .not. is_cur
end if
idx = pack([(i, i=1, nr)], reg_mask)
m = size(idx)
allocate (gram(m, m, nt), mid(m, m, nt), v(m, m, nt), g(m))
gram = 0.0_dp
mid = 0.0_dp
do t = 1, nt
   if (d%has_basis) then
      rt = d%r(t1 + t - 1, :, :)
      x = matmul(d%e(:, :, t1 + t - 1), rt(:, idx))
   else
      x = d%e(:, idx, t1 + t - 1)
   end if
   do n = 1, na
      qn = d%q(t1 + t - 1, n)
      sn = qn*qn*d%s2(t1 + t - 1, n)
      do j = 1, m
         do i = 1, m
            gram(i, j, t) = gram(i, j, t) + qn*x(n, i)*x(n, j)
            mid(i, j, t) = mid(i, j, t) + sn*x(n, i)*x(n, j)
         end do
      end do
   end do
end do
! numpy.linalg.solve on the stack, with a pseudo-inverse fallback for all observations
all_ok = .true.
allocate (a(m, m), at(m, m))
do t = 1, nt
   call lu_solve(gram(:, :, t), mid(:, :, t), a, ok)
   if (ok) call lu_solve(gram(:, :, t), transpose(a), at, ok)
   if (.not. ok) then
      all_ok = .false.
      exit
   end if
   v(:, :, t) = transpose(at)
end do
if (.not. all_ok) then
   do t = 1, nt
      gi = pinv(gram(:, :, t))
      v(:, :, t) = matmul(matmul(gi, mid(:, :, t)), gi)
   end do
end if
scale = ann/nt

if (present(families)) then
   u = unique_sorted(families)
   allocate (fam_of(nk))
   do k = 1, nk
      fam_of(k) = findloc(u, families(k), dim=1)
   end do
   allocate (famvar(size(u)))
   famvar = 0.0_dp
end if
allocate (fvar(nk), vred(nr, nr))
fvar = 0.0_dp
total = 0.0_dp
do t = 1, nt
   gf = ptf(t, :)
   if (d%has_basis) then
      rt = d%r(t1 + t - 1, :, :)
      g = matmul(gf, rt(:, idx))
   else
      g = gf(idx)
   end if
   vt = v(:, :, t)
   total = total + dot_product(g, matmul(vt, g))
   vred = 0.0_dp
   vred(idx, idx) = vt
   if (d%has_basis) then
      vfull = matmul(matmul(rt, vred), transpose(rt))
   else
      vfull = vred
   end if
   do k = 1, nk
      fvar(k) = fvar(k) + gf(k)**2*vfull(k, k)
   end do
   if (present(families)) then
      do k = 1, nk
         do j = 1, nk
            if (fam_of(j) /= fam_of(k)) cycle
            famvar(fam_of(k)) = famvar(fam_of(k)) + gf(k)*vfull(k, j)*gf(j)
         end do
      end do
   end if
end do
sys_unc = scale*sqrt(max(0.0_dp, total))
per_factor = scale*sqrt(max(0.0_dp, fvar))
where (is_cur) per_factor = nan()
if (present(families)) then
   per_family = scale*sqrt(max(0.0_dp, famvar))
   where (u == currency_family) per_family = nan()
end if
end subroutine attribution_uncertainty

! ------------------------------------------------------------------------------------------
! tables
! ------------------------------------------------------------------------------------------

!> component-level table (skfolio summary_df with formatted=False): rows Systematic,
!> Idiosyncratic, (Unattributed,) Total; columns vol_contrib, pct_total_variance, mu_contrib
!> and, when computed, mu_uncertainty (NaN for the components without it)
function summary_frame(attr) result(f)
type(attribution), intent(in) :: attr
type(frame) :: f
type(attribution_component), allocatable :: comp(:)
logical :: unc
integer :: i, nc
if (attr%has_unattributed) then
   comp = [attr%systematic, attr%idio, attr%unattributed, attr%total]
   f%index = [character(len=label_len) :: 'Systematic', 'Idiosyncratic', 'Unattributed', &
      'Total']
else
   comp = [attr%systematic, attr%idio, attr%total]
   f%index = [character(len=label_len) :: 'Systematic', 'Idiosyncratic', 'Total']
end if
unc = any(comp%has_uncertainty)
nc = 3
if (unc) nc = 4
f%columns = [character(len=label_len) :: 'vol_contrib', 'pct_total_variance', 'mu_contrib', &
   'mu_uncertainty']
f%columns = f%columns(1:nc)
allocate (f%values(size(comp), nc))
do i = 1, size(comp)
   f%values(i, 1:3) = [comp(i)%vol_contrib, comp(i)%pct_total_variance, comp(i)%mu_contrib]
   if (unc) then
      f%values(i, 4) = nan()
      if (comp(i)%has_uncertainty) f%values(i, 4) = comp(i)%mu_uncertainty
   end if
end do
end function summary_frame

!> per-factor table (skfolio factors_df with formatted=False), rows sorted by decreasing
!> |pct_total_variance|; columns exposure, (exposure_std,) vol_contrib, pct_total_variance,
!> mu_contrib, (mu_contrib_uncertainty,) vol, mu, corr_with_ptf
function factors_frame(attr) result(f)
type(attribution), intent(in) :: attr
type(frame) :: f
integer, allocatable :: o(:)
associate (b => attr%factors)
   o = argsort_desc_abs(b%pct_total_variance)
   f%index = b%names(o)
   call add_col(f, 'exposure', b%exposure(o))
   if (allocated(b%exposure_std)) call add_col(f, 'exposure_std', b%exposure_std(o))
   call add_col(f, 'vol_contrib', b%vol_contrib(o))
   call add_col(f, 'pct_total_variance', b%pct_total_variance(o))
   call add_col(f, 'mu_contrib', b%mu_contrib(o))
   if (allocated(b%mu_contrib_uncertainty)) &
      call add_col(f, 'mu_contrib_uncertainty', b%mu_contrib_uncertainty(o))
   call add_col(f, 'vol', b%vol(o))
   call add_col(f, 'mu', b%mu(o))
   call add_col(f, 'corr_with_ptf', b%corr_with_ptf(o))
end associate
end function factors_frame

!> per-family table (skfolio families_df with formatted=False); stops if families were not
!> given
function families_frame(attr) result(f)
type(attribution), intent(in) :: attr
type(frame) :: f
integer, allocatable :: o(:)
if (.not. allocated(attr%families)) then
   call raise_error(skf_value_error, '`families_frame` requires `factor_families` to have '// &
      'been provided during attribution.')
   return
end if
associate (b => attr%families)
   o = argsort_desc_abs(b%pct_total_variance)
   f%index = b%names(o)
   call add_col(f, 'exposure', b%exposure(o))
   if (allocated(b%exposure_std)) call add_col(f, 'exposure_std', b%exposure_std(o))
   call add_col(f, 'vol_contrib', b%vol_contrib(o))
   call add_col(f, 'pct_total_variance', b%pct_total_variance(o))
   call add_col(f, 'mu_contrib', b%mu_contrib(o))
   if (allocated(b%mu_contrib_uncertainty)) &
      call add_col(f, 'mu_contrib_uncertainty', b%mu_contrib_uncertainty(o))
end associate
end function families_frame

!> per-asset table (skfolio assets_df with formatted=False), rows sorted by decreasing
!> |pct_total_variance|
function assets_frame(attr) result(f)
type(attribution), intent(in) :: attr
type(frame) :: f
integer, allocatable :: o(:)
if (.not. allocated(attr%assets)) then
   call raise_error(skf_value_error, '`assets_frame` requires asset attribution to be '// &
      'computed.')
   return
end if
associate (b => attr%assets)
   o = argsort_desc_abs(b%pct_total_variance)
   f%index = b%names(o)
   call add_col(f, 'weight', b%weight(o))
   call add_col(f, 'vol_contrib', b%vol_contrib(o))
   call add_col(f, 'systematic_vol_contrib', b%systematic_vol_contrib(o))
   call add_col(f, 'idio_vol_contrib', b%idio_vol_contrib(o))
   call add_col(f, 'pct_total_variance', b%pct_total_variance(o))
   call add_col(f, 'mu_contrib', b%mu_contrib(o))
   call add_col(f, 'systematic_mu_contrib', b%systematic_mu_contrib(o))
   call add_col(f, 'idio_mu_contrib', b%idio_mu_contrib(o))
   call add_col(f, 'vol', b%vol(o))
   call add_col(f, 'mu', b%mu(o))
   call add_col(f, 'corr_with_ptf', b%corr_with_ptf(o))
end associate
end function assets_frame

!> asset-by-factor table (skfolio asset_factor_df): metric = 'vol_contrib' (default) or
!> 'mu_contrib'; assets as rows, factors as columns
function asset_factor_frame(attr, metric) result(f)
type(attribution), intent(in) :: attr
character(len=*), intent(in), optional :: metric
type(frame) :: f
character(len=:), allocatable :: met
met = 'vol_contrib'
if (present(metric)) met = metric
if (.not. allocated(attr%asset_by_factor_contrib)) then
   call raise_error(skf_value_error, '`asset_factor_frame` requires asset-by-factor '// &
      'contribution to be computed.')
   return
end if
f%index = attr%asset_by_factor_contrib%asset_names
f%columns = attr%asset_by_factor_contrib%factor_names
select case (met)
case ('vol_contrib')
   f%values = attr%asset_by_factor_contrib%vol_contrib
case ('mu_contrib')
   f%values = attr%asset_by_factor_contrib%mu_contrib
case default
   call raise_error(skf_value_error, "`metric` must be 'vol_contrib' or 'mu_contrib'.")
end select
end function asset_factor_frame

subroutine add_col(f, name, v)
type(frame), intent(inout) :: f
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: v(:)
character(len=label_len) :: lab
real(kind=dp), allocatable :: tmp(:, :)
lab = name
if (.not. allocated(f%columns)) then
   f%columns = [lab]
   f%values = reshape(v, [size(v), 1])
   return
end if
f%columns = [f%columns, lab]
allocate (tmp(size(v), size(f%columns)))
tmp(:, 1:size(f%columns) - 1) = f%values
tmp(:, size(f%columns)) = v
call move_alloc(tmp, f%values)
end subroutine add_col

! ------------------------------------------------------------------------------------------
! private helpers (duplicating numpy and skfolio/utils/stats.py functions)
! ------------------------------------------------------------------------------------------

!> standard deviation with ddof degrees of freedom removed
pure real(kind=dp) function std(x, ddof)
real(kind=dp), intent(in) :: x(:)
integer, intent(in) :: ddof
real(kind=dp) :: m
m = sum(x)/size(x)
std = sqrt(sum((x - m)**2)/(size(x) - ddof))
end function std

!> covariance of x with the pre-centered y (skfolio attribution._utils._cov_with_centered)
pure real(kind=dp) function cov_centered(x, yc)
real(kind=dp), intent(in) :: x(:), yc(:)
cov_centered = dot_product(yc, x - sum(x)/size(x))/(size(yc) - 1)
end function cov_centered

!> skfolio.utils.stats.safe_divide for scalars
elemental real(kind=dp) function safe_divide(num, den, fill, atol)
real(kind=dp), intent(in) :: num, den, fill, atol
safe_divide = fill
if (abs(den) > atol) then
   safe_divide = num/den
   if (.not. is_finite(safe_divide)) safe_divide = fill
end if
end function safe_divide

!> sorted unique labels (numpy.unique)
function unique_sorted(a) result(u)
character(len=*), intent(in) :: a(:)
character(len=label_len), allocatable :: u(:)
character(len=label_len) :: tmp
integer :: i, j, n
allocate (u(0))
do i = 1, size(a)
   if (.not. any(u == a(i))) u = [u, [character(len=label_len) :: a(i)]]
end do
n = size(u)
do i = 2, n
   tmp = u(i)
   j = i - 1
   do while (j >= 1)
      if (u(j) <= tmp) exit
      u(j + 1) = u(j)
      j = j - 1
   end do
   u(j + 1) = tmp
end do
end function unique_sorted

!> stable ordering by decreasing absolute value (numpy.argsort(-abs(x)))
function argsort_desc_abs(x) result(idx)
real(kind=dp), intent(in) :: x(:)
integer, allocatable :: idx(:)
integer :: i, j, tmp
idx = [(i, i=1, size(x))]
do i = 2, size(x)
   tmp = idx(i)
   j = i - 1
   do while (j >= 1)
      if (abs(x(idx(j))) >= abs(x(tmp))) exit
      idx(j + 1) = idx(j)
      j = j - 1
   end do
   idx(j + 1) = tmp
end do
end function argsort_desc_abs

function nan_message(x, name) result(msg)
real(kind=dp), intent(in) :: x(:)
character(len=*), intent(in) :: name
character(len=:), allocatable :: msg
msg = '`'//name//'` contains '//int_str(count(is_nan(x)))//' NaN value(s).'
end function nan_message

function int_str(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=20) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function int_str

end module skf_attribution
