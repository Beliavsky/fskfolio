!> Translation of skfolio/linear_model/_cross_sectional: cross-sectional linear regressions
!> fitted separately at each observation, x(n_observations, n_assets, n_features) on
!> y(n_observations, n_assets), with cross-sectional weights cs_weights (default ones).
!> CSLinearRegression is weighted least squares; CSLinearRegressorWrapper fits any weighted
!> linear regressor (an extension of base_weighted_regressor; ridge_regressor is provided, as
!> scikit-learn's Ridge) at each observation. cs_neutralize removes the part of y explained
!> by x.
module skf_cs_linear_model
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_value_error
use skf_linalg, only: solve
implicit none
private
public :: base_cs_linear_model, cs_linear_regression, cs_linear_regressor_wrapper, &
   base_weighted_regressor, ridge_regressor, cs_neutralize

type, abstract :: base_cs_linear_model
   logical :: fit_intercept = .false.
   real(kind=dp), allocatable :: coef(:, :)       !< (n_observations, n_features)
   real(kind=dp), allocatable :: intercept(:)     !< (n_observations)
   integer, allocatable :: n_valid_assets(:)
   integer :: n_features_in = 0
contains
   procedure(cs_fit_iface), deferred :: fit
   procedure :: predict => cs_predict
   procedure :: score => cs_score
end type base_cs_linear_model

abstract interface
   subroutine cs_fit_iface(self, x, y, cs_weights)
      import :: base_cs_linear_model, dp
      class(base_cs_linear_model), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :, :), y(:, :)
      real(kind=dp), intent(in), optional :: cs_weights(:, :)
   end subroutine cs_fit_iface
end interface

type, extends(base_cs_linear_model) :: cs_linear_regression
contains
   procedure :: fit => lr_fit
end type cs_linear_regression

!> a linear regressor with sample weights (scikit-learn style)
type, abstract :: base_weighted_regressor
   logical :: fit_intercept = .true.
   real(kind=dp), allocatable :: coef(:)
   real(kind=dp) :: intercept = 0.0_dp
contains
   procedure(wr_fit_iface), deferred :: fit
end type base_weighted_regressor

abstract interface
   subroutine wr_fit_iface(self, x, y, sample_weight)
      import :: base_weighted_regressor, dp
      class(base_weighted_regressor), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :), y(:), sample_weight(:)
   end subroutine wr_fit_iface
end interface

!> ridge regression: minimize sum w (y - x b - c)^2 + alpha |b|^2 (scikit-learn's Ridge)
type, extends(base_weighted_regressor) :: ridge_regressor
   real(kind=dp) :: alpha = 1.0_dp
contains
   procedure :: fit => ridge_fit
end type ridge_regressor

type, extends(base_cs_linear_model) :: cs_linear_regressor_wrapper
   class(base_weighted_regressor), allocatable :: regressor
contains
   procedure :: fit => wrap_fit
end type cs_linear_regressor_wrapper

contains

!> validate the inputs and return the weights (ones by default) and the valid pairs
subroutine validate(x, y, cs_weights, w, valid)
real(kind=dp), intent(in) :: x(:, :, :), y(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
real(kind=dp), allocatable, intent(out) :: w(:, :)
logical, allocatable, intent(out) :: valid(:, :)
integer :: t, i
if (size(y, 1) /= size(x, 1) .or. size(y, 2) /= size(x, 2)) call raise_error(skf_value_error, &
   '`y` must have shape (n_observations, n_assets)')
if (present(cs_weights)) then
   if (size(cs_weights, 1) /= size(x, 1) .or. size(cs_weights, 2) /= size(x, 2)) &
      call raise_error(skf_value_error, '`cs_weights` must have shape (n_observations, n_assets)')
   if (any(cs_weights < 0.0_dp) .or. any(.not. is_finite(cs_weights))) &
      call raise_error(skf_value_error, '`cs_weights` must be finite and non-negative')
   w = cs_weights
else
   allocate (w(size(y, 1), size(y, 2)))
   w = 1.0_dp
end if
allocate (valid(size(y, 1), size(y, 2)))
do t = 1, size(x, 1)
   do i = 1, size(x, 2)
      valid(t, i) = w(t, i) > 0.0_dp
      if (valid(t, i) .and. (.not. all(is_finite(x(t, i, :))) .or. .not. is_finite(y(t, i)))) &
         call raise_error(skf_value_error, 'Each `(observation, asset)` pair with positive '// &
         '`cs_weights` must have all features in `X` finite and `y` finite.')
   end do
end do
end subroutine validate

subroutine lr_fit(self, x, y, cs_weights)
class(cs_linear_regression), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :, :), y(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
real(kind=dp), allocatable :: w(:, :), xt(:, :), yt(:), wt(:), xm(:), xtx(:, :), xty(:)
logical, allocatable :: valid(:, :)
real(kind=dp) :: ym, ws
integer :: n_obs, n_assets, n_feat, t, i
call validate(x, y, cs_weights, w, valid)
n_obs = size(x, 1)
n_assets = size(x, 2)
n_feat = size(x, 3)
self%n_features_in = n_feat
allocate (self%coef(n_obs, n_feat), self%intercept(n_obs), self%n_valid_assets(n_obs))
allocate (xt(n_assets, n_feat), yt(n_assets), wt(n_assets), xm(n_feat))
do t = 1, n_obs
   do i = 1, n_assets
      if (valid(t, i)) then
         xt(i, :) = x(t, i, :)
         yt(i) = y(t, i)
         wt(i) = w(t, i)
      else
         xt(i, :) = 0.0_dp
         yt(i) = 0.0_dp
         wt(i) = 0.0_dp
      end if
   end do
   self%n_valid_assets(t) = count(valid(t, :))
   ym = 0.0_dp
   xm = 0.0_dp
   if (self%fit_intercept) then
      ws = sum(wt)
      if (ws > 0.0_dp) then
         ym = sum(yt*wt)/ws
         xm = matmul(wt, xt)/ws
      end if
      yt = yt - ym
      do i = 1, n_assets
         xt(i, :) = xt(i, :) - xm
      end do
   end if
   wt = sqrt(wt)
   do i = 1, n_assets
      xt(i, :) = xt(i, :)*wt(i)
   end do
   yt = yt*wt
   xtx = matmul(transpose(xt), xt)
   xty = matmul(transpose(xt), yt)
   self%coef(t, :) = solve(xtx, xty)
   if (self%fit_intercept) then
      self%intercept(t) = ym - dot_product(self%coef(t, :), xm)
   else
      self%intercept(t) = 0.0_dp
   end if
end do
end subroutine lr_fit

!> predictions (n_observations, n_assets)
function cs_predict(self, x) result(yp)
class(base_cs_linear_model), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :, :)
real(kind=dp), allocatable :: yp(:, :)
integer :: t, i
if (size(x, 1) /= size(self%coef, 1)) call raise_error(skf_value_error, &
   'X has a different number of observations than the fitted model')
allocate (yp(size(x, 1), size(x, 2)))
do t = 1, size(x, 1)
   do i = 1, size(x, 2)
      yp(t, i) = dot_product(x(t, i, :), self%coef(t, :)) + self%intercept(t)
   end do
end do
end function cs_predict

!> mean over observations of the weighted R^2
real(kind=dp) function cs_score(self, x, y, cs_weights) result(s)
class(base_cs_linear_model), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :, :), y(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
real(kind=dp), allocatable :: w(:, :), yp(:, :), r2(:)
logical, allocatable :: valid(:, :), ok(:)
real(kind=dp) :: rss, sst, ym, ws
integer :: t
call validate(x, y, cs_weights, w, valid)
yp = self%predict(x)
allocate (r2(size(y, 1)), ok(size(y, 2)))
do t = 1, size(y, 1)
   ok = valid(t, :) .and. is_finite(yp(t, :))
   ws = sum(w(t, :), mask=ok)
   rss = sum(w(t, :)*(y(t, :) - yp(t, :))**2, mask=ok)
   if (ws > 0.0_dp) then
      ym = sum(w(t, :)*y(t, :), mask=ok)/ws
      sst = sum(w(t, :)*(y(t, :) - ym)**2, mask=ok)
   else
      sst = 0.0_dp
   end if
   if (sst > 0.0_dp) then
      r2(t) = 1.0_dp - rss/sst
   else
      r2(t) = nan()
   end if
end do
s = sum(r2, mask=r2 == r2)/max(1, count(r2 == r2))
if (count(r2 == r2) == 0) s = nan()
end function cs_score

subroutine ridge_fit(self, x, y, sample_weight)
class(ridge_regressor), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :), y(:), sample_weight(:)
real(kind=dp), allocatable :: xc(:, :), yc(:), xm(:), a(:, :), sw(:)
real(kind=dp) :: ym
integer :: i, p
p = size(x, 2)
sw = sample_weight
xc = x
yc = y
allocate (xm(p))
xm = 0.0_dp
ym = 0.0_dp
if (self%fit_intercept) then
   xm = matmul(sw, x)/sum(sw)
   ym = sum(sw*y)/sum(sw)
   do i = 1, size(x, 1)
      xc(i, :) = x(i, :) - xm
   end do
   yc = y - ym
end if
do i = 1, size(x, 1)
   xc(i, :) = xc(i, :)*sqrt(sw(i))
end do
yc = yc*sqrt(sw)
a = matmul(transpose(xc), xc)
do i = 1, p
   a(i, i) = a(i, i) + self%alpha
end do
self%coef = solve(a, matmul(transpose(xc), yc))
if (self%fit_intercept) then
   self%intercept = ym - dot_product(xm, self%coef)
else
   self%intercept = 0.0_dp
end if
end subroutine ridge_fit

subroutine wrap_fit(self, x, y, cs_weights)
class(cs_linear_regressor_wrapper), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :, :), y(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
real(kind=dp), allocatable :: w(:, :)
logical, allocatable :: valid(:, :)
integer, allocatable :: keep(:)
integer :: t, i, n_obs, n_feat
if (.not. allocated(self%regressor)) call raise_error(skf_value_error, 'regressor is required')
call validate(x, y, cs_weights, w, valid)
n_obs = size(x, 1)
n_feat = size(x, 3)
self%fit_intercept = self%regressor%fit_intercept
self%n_features_in = n_feat
allocate (self%coef(n_obs, n_feat), self%intercept(n_obs), self%n_valid_assets(n_obs))
do t = 1, n_obs
   self%n_valid_assets(t) = count(valid(t, :))
   if (self%n_valid_assets(t) == 0) call raise_error(skf_value_error, 'Each observation '// &
      'must contain at least one asset with positive weight and finite `X` and `y` values.')
   keep = pack([(i, i=1, size(x, 2))], valid(t, :))
   call self%regressor%fit(x(t, keep, :), y(t, keep), w(t, keep))
   self%coef(t, :) = self%regressor%coef
   self%intercept(t) = self%regressor%intercept
end do
end subroutine wrap_fit

!> residuals of y after a weighted cross-sectional regression on x (no intercept unless the
!> given regressor has one); weights of invalid pairs are set to zero
subroutine cs_neutralize(y, x, cs_weights, neutralized, weights_out, cs_regressor)
real(kind=dp), intent(in) :: y(:, :), x(:, :, :), cs_weights(:, :)
real(kind=dp), allocatable, intent(out) :: neutralized(:, :), weights_out(:, :)
class(base_cs_linear_model), intent(inout), optional :: cs_regressor
type(cs_linear_regression) :: lr
integer :: t, i
weights_out = cs_weights
do t = 1, size(y, 1)
   do i = 1, size(y, 2)
      if (.not. (is_finite(y(t, i)) .and. all(is_finite(x(t, i, :))))) weights_out(t, i) = 0.0_dp
   end do
end do
if (present(cs_regressor)) then
   call cs_regressor%fit(x, y, weights_out)
   neutralized = y - cs_regressor%predict(x)
else
   call lr%fit(x, y, weights_out)
   neutralized = y - lr%predict(x)
end if
end subroutine cs_neutralize

end module skf_cs_linear_model
