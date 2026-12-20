!> Translation of skfolio/prior/_time_series_factor_model.py: TimeSeriesFactorModel (factor
!> model prior: a factor prior estimator on the factor returns, a loading matrix estimated by
!> regressing each asset on the factors, mu = B mu_f + a, Sigma = B Sigma_f B' + diag(idio
!> variances), return scenarios B f + a) with BaseLoadingMatrix and LoadingMatrixRegression
!> (one linear regression per asset: LassoCV(fit_intercept=False) by default, as skfolio, or
!> ordinary least squares).
module skf_time_series_factor_model
use skf_kinds, only: dp, raise_error, skf_value_error
use skf_prior_base, only: base_prior, make_return_distribution
use skf_empirical_prior, only: empirical_prior
use skf_factor_model, only: factor_model, name_len
use skf_lasso, only: lasso_cv, linear_regression
use skf_stats, only: cov_nearest
implicit none
private
public :: time_series_factor_model, base_loading_matrix, loading_matrix_regression, &
   regressor_lasso_cv, regressor_linear

integer, parameter :: regressor_lasso_cv = 1, regressor_linear = 2

!> estimator of the loading matrix (n_assets, n_factors) and intercepts (n_assets)
type, abstract :: base_loading_matrix
   real(kind=dp), allocatable :: loading_matrix(:, :)
   real(kind=dp), allocatable :: intercepts(:)
contains
   procedure(lm_fit_iface), deferred :: fit
end type base_loading_matrix

abstract interface
   !> fit on asset returns x(n_observations, n_assets) and factor returns y(n_obs, n_factors)
   subroutine lm_fit_iface(self, x, y)
      import :: base_loading_matrix, dp
      class(base_loading_matrix), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :), y(:, :)
   end subroutine lm_fit_iface
end interface

!> one regression of each asset on the factors (MultiOutputRegressor)
type, extends(base_loading_matrix) :: loading_matrix_regression
   integer :: regressor = regressor_lasso_cv
   type(lasso_cv) :: lasso                 !< LassoCV parameters (fit_intercept = .false.)
   logical :: fit_intercept = .true.       !< LinearRegression intercept
   real(kind=dp), allocatable :: alphas(:) !< selected LassoCV alpha per asset
contains
   procedure :: fit => lmr_fit
end type loading_matrix_regression

type, extends(base_prior) :: time_series_factor_model
   class(base_loading_matrix), allocatable :: loading_matrix_estimator
   class(base_prior), allocatable :: factor_prior_estimator   !< default EmpiricalPrior()
   character(len=name_len), allocatable :: factor_families(:)
   character(len=name_len), allocatable :: factor_names(:)    !< default x0, x1, ...
   character(len=name_len), allocatable :: asset_names(:)     !< default x0, x1, ...
   logical :: higham = .false.
   integer :: max_iteration = 100
contains
   procedure :: fit => tsfm_fit
end type time_series_factor_model

contains

subroutine lmr_fit(self, x, y)
class(loading_matrix_regression), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :), y(:, :)
type(lasso_cv) :: l
type(linear_regression) :: lr
integer :: i
allocate (self%loading_matrix(size(x, 2), size(y, 2)), self%intercepts(size(x, 2)))
if (allocated(self%alphas)) deallocate (self%alphas)
allocate (self%alphas(size(x, 2)))
self%alphas = 0.0_dp
do i = 1, size(x, 2)
   if (self%regressor == regressor_lasso_cv) then
      l = self%lasso
      call l%fit(y, x(:, i))
      self%loading_matrix(i, :) = l%coef
      self%intercepts(i) = l%intercept
      self%alphas(i) = l%alpha
   else
      lr%fit_intercept = self%fit_intercept
      call lr%fit(y, x(:, i))
      self%loading_matrix(i, :) = lr%coef
      self%intercepts(i) = lr%intercept
   end if
end do
end subroutine lmr_fit

!> fit on asset returns x(n_observations, n_assets) and factor returns y(n_obs, n_factors)
subroutine tsfm_fit(self, x, y, stat)
class(time_series_factor_model), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: y(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: b(:, :), a(:), mu(:), cov(:, :), rets(:, :), idio(:, :), iv(:)
type(factor_model) :: fm
integer :: n, na, nf, i, ierr
if (present(stat)) stat = 0
if (.not. present(y)) then
   call raise_error(skf_value_error, 'TimeSeriesFactorModel.fit requires the factor returns y',&
      stat)
   return
end if
n = size(x, 1)
na = size(x, 2)
nf = size(y, 2)
if (size(y, 1) /= n) then
   call raise_error(skf_value_error, 'X and factors must have the same number of observations',&
      stat)
   return
end if
if (.not. allocated(self%factor_prior_estimator)) &
   allocate (empirical_prior :: self%factor_prior_estimator)
if (.not. allocated(self%loading_matrix_estimator)) &
   allocate (loading_matrix_regression :: self%loading_matrix_estimator)
call self%factor_prior_estimator%fit(y, stat=ierr)
if (ierr /= 0) then
   call raise_error(ierr, 'TimeSeriesFactorModel: factor prior estimator fit failed', stat)
   return
end if
call self%loading_matrix_estimator%fit(x, y)
b = self%loading_matrix_estimator%loading_matrix
a = self%loading_matrix_estimator%intercepts
if (size(b, 1) /= na .or. size(b, 2) /= nf) then
   call raise_error(skf_value_error, '`loading_matrix_estimator.loading_matrix_` must be a '// &
      '2D array of shape (n_assets, n_factors)', stat)
   return
end if
if (size(a) /= na) then
   call raise_error(skf_value_error, '`loading_matrix_estimator.intercepts_` must be a 1D '// &
      'array of shape (n_assets,)', stat)
   return
end if
if (allocated(self%factor_families)) then
   if (size(self%factor_families) /= nf) then
      call raise_error(skf_value_error, '`factor_families` must have length n_factors', stat)
      return
   end if
end if
associate (fd => self%factor_prior_estimator%return_distribution)
   mu = matmul(b, fd%mu) + a
   cov = matmul(b, matmul(fd%covariance, transpose(b)))
   rets = matmul(fd%returns, transpose(b))
   do i = 1, na
      rets(:, i) = rets(:, i) + a(i)
   end do
   idio = x - matmul(y, transpose(b))
   do i = 1, na
      idio(:, i) = idio(:, i) - a(i)
   end do
   allocate (iv(na))
   do i = 1, na
      iv(i) = sum((idio(:, i) - sum(idio(:, i))/n)**2)/(n - 1)
      cov(i, i) = cov(i, i) + iv(i)
   end do
   cov = cov_nearest(cov, higham=self%higham, higham_max_iteration=self%max_iteration, &
      warn=.false.)
   fm%observations = labels(n, '')
   if (allocated(self%asset_names)) then
      fm%asset_names = self%asset_names
   else
      fm%asset_names = labels(na, 'x')
   end if
   if (allocated(self%factor_names)) then
      fm%factor_names = self%factor_names
   else
      fm%factor_names = labels(nf, 'x')
   end if
   if (allocated(self%factor_families)) fm%factor_families = self%factor_families
   fm%loading_matrix = b
   fm%factor_covariance = fd%covariance
   fm%factor_mu = fd%mu
   fm%factor_returns = y
   fm%idio_covariance_diag = iv
   fm%idio_returns = idio
   if (allocated(fd%sample_weight)) then
      self%return_distribution = make_return_distribution(mu, cov, rets, fd%sample_weight)
   else
      self%return_distribution = make_return_distribution(mu, cov, rets)
   end if
end associate
allocate (self%return_distribution%factor_model, source=fm)
call self%return_distribution%validate()
contains
function labels(m, prefix) result(lab)
integer, intent(in) :: m
character(len=*), intent(in) :: prefix
character(len=name_len), allocatable :: lab(:)
integer :: k
allocate (lab(m))
do k = 1, m
   write (lab(k), '(a,i0)') prefix, k - 1
end do
end function labels
end subroutine tsfm_fit

end module skf_time_series_factor_model
