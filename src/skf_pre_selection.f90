!> Translation of skfolio/pre_selection: asset pre-selection transformers (DropCorrelated,
!> DropZeroVariance, SelectComplete, SelectKExtremes, SelectNonDominated, SelectNonExpiring).
!> Each has fit(x) setting to_keep(:), and transform(x) returning the kept columns.
module skf_pre_selection
use skf_kinds, only: dp, is_nan, raise_error, skf_value_error
use skf_measures, only: ratio_sharpe_ratio, correlation
use skf_portfolio, only: portfolio, make_portfolio
use skf_population, only: population, front_list
implicit none
private
public :: base_selector, drop_correlated, drop_zero_variance, select_complete, &
   select_k_extremes, select_non_dominated, select_non_expiring, days_from_iso_date

type, abstract :: base_selector
   logical, allocatable :: to_keep(:)
contains
   procedure(selector_fit), deferred :: fit
   procedure :: transform => sel_transform
   procedure :: support => sel_support
end type base_selector

abstract interface
   subroutine selector_fit(self, x)
      import :: base_selector, dp
      class(base_selector), intent(inout) :: self
      real(kind=dp), intent(in) :: x(:, :)
   end subroutine selector_fit
end interface

!> drop one asset of each pair whose correlation exceeds threshold (the one with the higher
!> mean correlation)
type, extends(base_selector) :: drop_correlated
   real(kind=dp) :: threshold = 0.95_dp
   logical :: absolute = .false.
contains
   procedure :: fit => dc_fit
end type drop_correlated

!> drop assets whose variance is below threshold
type, extends(base_selector) :: drop_zero_variance
   real(kind=dp) :: threshold = 1.0e-8_dp
contains
   procedure :: fit => dzv_fit
end type drop_zero_variance

!> keep assets with no missing value at the first and last observations (or none at all)
type, extends(base_selector) :: select_complete
   logical :: drop_assets_with_internal_nan = .false.
contains
   procedure :: fit => sc_fit
end type select_complete

!> keep the k assets with the highest (or lowest) value of a measure
type, extends(base_selector) :: select_k_extremes
   integer :: k = 10
   integer :: measure = ratio_sharpe_ratio
   logical :: highest = .true.
contains
   procedure :: fit => ske_fit
end type select_k_extremes

!> keep the assets on the non-dominated fronts of single-asset and negatively correlated
!> pair portfolios
type, extends(base_selector) :: select_non_dominated
   integer :: min_n_assets = 0          !< 0: None (first front only)
   real(kind=dp) :: threshold = -0.5_dp
   integer, allocatable :: fitness_measures(:)
contains
   procedure :: fit => snd_fit
end type select_non_dominated

!> drop assets expiring within the lookahead after the last observation date
type, extends(base_selector) :: select_non_expiring
   character(len=32), allocatable :: expiration_assets(:)   !< assets with an expiration date
   character(len=32), allocatable :: expiration_dates(:)    !< their dates, 'YYYY-MM-DD'
   integer :: expiration_lookahead_days = -1                !< required
   character(len=32), allocatable :: assets(:)              !< column names of x
   character(len=32) :: end_date = ''                       !< last observation date of x
contains
   procedure :: fit => sne_fit
end type select_non_expiring

contains

function sel_transform(self, x) result(y)
class(base_selector), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: y(:, :)
y = x(:, self%support())
end function sel_transform

!> indices of the kept assets
function sel_support(self) result(idx)
class(base_selector), intent(in) :: self
integer, allocatable :: idx(:)
integer :: i
if (.not. allocated(self%to_keep)) call raise_error(skf_value_error, 'selector is not fitted')
idx = pack([(i, i=1, size(self%to_keep))], self%to_keep)
end function sel_support

subroutine dc_fit(self, x)
class(drop_correlated), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), allocatable :: corr(:, :), mean_corr(:), vals(:)
integer, allocatable :: pi(:), pj(:), order(:)
logical, allocatable :: removed(:)
integer :: n, i, j, k, np_, a, b, t
real(kind=dp) :: tv
if (self%threshold < -1.0_dp .or. self%threshold > 1.0_dp) &
   call raise_error(skf_value_error, '`threshold` must be between -1 and 1')
n = size(x, 2)
if (n == 1) then
   self%to_keep = [.true.]
   return
end if
corr = correlation(x)
if (self%absolute) corr = abs(corr)
mean_corr = sum(corr, dim=1)/n
allocate (pi(0), pj(0), vals(0))
do i = 1, n - 1
   do j = i + 1, n
      if (corr(i, j) > self%threshold) then
         pi = [pi, i]
         pj = [pj, j]
         vals = [vals, corr(i, j)]
      end if
   end do
end do
np_ = size(vals)
order = [(k, k=1, np_)]
! stable sort by decreasing correlation
do a = 2, np_
   t = order(a)
   tv = vals(t)
   b = a - 1
   do while (b >= 1)
      if (.not. (vals(order(b)) < tv)) exit
      order(b + 1) = order(b)
      b = b - 1
   end do
   order(b + 1) = t
end do
allocate (removed(n))
removed = .false.
do k = 1, np_
   i = pi(order(k))
   j = pj(order(k))
   if (.not. removed(i) .and. .not. removed(j)) then
      if (mean_corr(i) > mean_corr(j)) then
         removed(i) = .true.
      else
         removed(j) = .true.
      end if
   end if
end do
self%to_keep = .not. removed
end subroutine dc_fit

subroutine dzv_fit(self, x)
class(drop_zero_variance), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer :: j, n
real(kind=dp) :: m
if (self%threshold < 0.0_dp) call raise_error(skf_value_error, '`threshold` must be higher than 0')
n = size(x, 1)
allocate (self%to_keep(size(x, 2)))
do j = 1, size(x, 2)
   m = sum(x(:, j))/n
   self%to_keep(j) = sum((x(:, j) - m)**2)/n > self%threshold
end do
end subroutine dzv_fit

subroutine sc_fit(self, x)
class(select_complete), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer :: j, n
n = size(x, 1)
allocate (self%to_keep(size(x, 2)))
do j = 1, size(x, 2)
   if (self%drop_assets_with_internal_nan) then
      self%to_keep(j) = .not. any(is_nan(x(:, j)))
   else
      self%to_keep(j) = .not. is_nan(x(1, j)) .and. .not. is_nan(x(n, j))
   end if
end do
end subroutine sc_fit

subroutine ske_fit(self, x)
class(select_k_extremes), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
type(population) :: pop, sorted
real(kind=dp), allocatable :: w(:)
integer :: n, i, j
if (self%k <= 0) call raise_error(skf_value_error, '`k` must be strictly positive')
n = size(x, 2)
allocate (w(n))
do i = 1, n
   w = 0.0_dp
   w(i) = 1.0_dp
   call pop%append(make_portfolio(x, w))
end do
sorted = pop%sort_measure(self%measure, reverse=self%highest)
allocate (self%to_keep(n))
self%to_keep = .false.
do i = 1, min(self%k, sorted%size())
   select type (p => sorted%items(i)%p)
   type is (portfolio)
      j = maxloc(abs(p%weights), dim=1)
      self%to_keep(j) = .true.
   end select
end do
end subroutine ske_fit

subroutine snd_fit(self, x)
class(select_non_dominated), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
type(population) :: pop
type(front_list), allocatable :: fronts(:)
real(kind=dp), allocatable :: w(:), corr(:, :), cov(:, :), mu(:)
logical, allocatable :: selected(:)
integer :: n, nobs, i, j, k
real(kind=dp) :: c, v1, v2
if (self%min_n_assets < 0) call raise_error(skf_value_error, '`min_n_assets` must be positive')
if (self%threshold < -1.0_dp .or. self%threshold > 1.0_dp) &
   call raise_error(skf_value_error, '`threshold` must be between -1 and 1')
n = size(x, 2)
nobs = size(x, 1)
if (self%min_n_assets > 0 .and. self%min_n_assets >= n) then
   allocate (self%to_keep(n))
   self%to_keep = .true.
   return
end if
allocate (w(n))
do i = 1, n
   w = 0.0_dp
   w(i) = 1.0_dp
   call add(w)
end do
corr = correlation(x)
mu = sum(x, dim=1)/nobs
allocate (cov(n, n))
do i = 1, n
   do j = 1, n
      cov(i, j) = sum((x(:, i) - mu(i))*(x(:, j) - mu(j)))/(nobs - 1)
   end do
end do
do i = 1, n - 1
   do j = i + 1, n
      if (corr(i, j) < self%threshold) then
         c = cov(i, j)
         v1 = cov(i, i)
         v2 = cov(j, j)
         w = 0.0_dp
         w(i) = (v2 - c)/(v1 + v2 - 2.0_dp*c)
         w(j) = 1.0_dp - w(i)
         call add(w)
      end if
   end do
end do
fronts = pop%non_dominated_sort(first_front_only=self%min_n_assets == 0)
allocate (selected(n))
selected = .false.
do i = 1, size(fronts)
   if (self%min_n_assets > 0 .and. count(selected) >= self%min_n_assets) exit
   do k = 1, size(fronts(i)%idx)
      select type (p => pop%items(fronts(i)%idx(k))%p)
      type is (portfolio)
         selected(p%nonzero_assets_index()) = .true.
      end select
   end do
end do
self%to_keep = selected
contains
subroutine add(wt)
real(kind=dp), intent(in) :: wt(:)
if (allocated(self%fitness_measures)) then
   call pop%append(make_portfolio(x, wt, fitness_measures=self%fitness_measures))
else
   call pop%append(make_portfolio(x, wt))
end if
end subroutine add
end subroutine snd_fit

!> day number of an ISO date 'YYYY-MM-DD' (days since 1970-01-01)
integer function days_from_iso_date(s) result(days)
character(len=*), intent(in) :: s
integer :: y, m, d, era, yoe, doy, doe
read (s(1:4), *) y
read (s(6:7), *) m
read (s(9:10), *) d
if (m <= 2) y = y - 1
era = merge(y, y - 399, y >= 0)/400
yoe = y - era*400
doy = (153*(m + merge(-3, 9, m > 2)) + 2)/5 + d - 1
doe = yoe*365 + yoe/4 - yoe/100 + doy
days = era*146097 + doe - 719468
end function days_from_iso_date

subroutine sne_fit(self, x)
class(select_non_expiring), intent(inout) :: self
real(kind=dp), intent(in) :: x(:, :)
integer :: j, k, cutoff
if (.not. allocated(self%expiration_dates)) call raise_error(skf_value_error, &
   '`expiration_dates` must be provided')
if (self%expiration_lookahead_days < 0) call raise_error(skf_value_error, &
   '`expiration_lookahead` must be provided')
if (.not. allocated(self%assets) .or. len_trim(self%end_date) == 0) call raise_error( &
   skf_value_error, 'X must have asset names and dates (set assets and end_date)')
cutoff = days_from_iso_date(self%end_date) + self%expiration_lookahead_days
allocate (self%to_keep(size(x, 2)))
do j = 1, size(x, 2)
   self%to_keep(j) = .true.
   do k = 1, size(self%expiration_assets)
      if (self%expiration_assets(k) == self%assets(j)) then
         self%to_keep(j) = days_from_iso_date(self%expiration_dates(k)) > cutoff
      end if
   end do
end do
end subroutine sne_fit

end module skf_pre_selection
