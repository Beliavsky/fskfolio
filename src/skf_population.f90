!> Translation of skfolio/population/_population.py and skfolio/utils/sorting.py:
!> a collection of portfolios (Portfolio or MultiPeriodPortfolio) with measures across the
!> collection, filtering, sorting, quantiles and non-dominated sorting (plots left out).
module skf_population
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_value_error
use skf_portfolio, only: base_portfolio, portfolio, multi_period_portfolio, dominate
use skf_measures, only: measure_label, is_ratio
implicit none
private
public :: population, portfolio_item, non_dominated_sort, front_list

!> one element of a population
type :: portfolio_item
   class(base_portfolio), allocatable :: p
end type portfolio_item

!> indices of the portfolios in one front
type :: front_list
   integer, allocatable :: idx(:)
end type front_list

type :: population
   type(portfolio_item), allocatable :: items(:)
contains
   procedure :: size => pop_size
   procedure :: append => pop_append
   procedure :: measures => pop_measures
   procedure :: measures_mean => pop_measures_mean
   procedure :: measures_std => pop_measures_std
   procedure :: filter => pop_filter
   procedure :: sort_measure => pop_sort_measure
   procedure :: quantile => pop_quantile
   procedure :: min_measure => pop_min_measure
   procedure :: max_measure => pop_max_measure
   procedure :: non_dominated_sort => pop_non_dominated_sort
   procedure :: returns_matrix => pop_returns_matrix
   procedure :: cumulative_returns_matrix => pop_cumulative_returns_matrix
   procedure :: drawdowns_matrix => pop_drawdowns_matrix
   procedure :: summary => pop_summary
end type population

contains

integer function pop_size(self)
class(population), intent(in) :: self
pop_size = 0
if (allocated(self%items)) pop_size = size(self%items)
end function pop_size

!> append a portfolio (any extension of base_portfolio)
subroutine pop_append(self, p)
class(population), intent(inout) :: self
class(base_portfolio), intent(in) :: p
type(portfolio_item), allocatable :: tmp(:)
integer :: n
n = self%size()
allocate (tmp(n + 1))
if (n > 0) tmp(1:n) = self%items
allocate (tmp(n + 1)%p, source=p)
call move_alloc(tmp, self%items)
end subroutine pop_append

!> the measure of every portfolio
function pop_measures(self, m) result(v)
class(population), intent(in) :: self
integer, intent(in) :: m
real(kind=dp), allocatable :: v(:)
integer :: k
allocate (v(self%size()))
do k = 1, self%size()
   v(k) = self%items(k)%p%measure(m)
end do
end function pop_measures

real(kind=dp) function pop_measures_mean(self, m) result(r)
class(population), intent(in) :: self
integer, intent(in) :: m
real(kind=dp), allocatable :: v(:)
v = self%measures(m)
v = pack(v, .not. is_nan(v))
r = nan()
if (size(v) > 0) r = sum(v)/size(v)
end function pop_measures_mean

real(kind=dp) function pop_measures_std(self, m) result(r)
class(population), intent(in) :: self
integer, intent(in) :: m
real(kind=dp), allocatable :: v(:)
v = self%measures(m)
v = pack(v, .not. is_nan(v))
r = nan()
if (size(v) > 0) r = sqrt(sum((v - sum(v)/size(v))**2)/size(v))
end function pop_measures_std

!> the portfolios with one of the names and one of the tags (either may be omitted)
function pop_filter(self, names, tags) result(q)
class(population), intent(in) :: self
character(len=*), intent(in), optional :: names(:), tags(:)
type(population) :: q
logical :: ok
integer :: k
allocate (q%items(0))
do k = 1, self%size()
   ok = .true.
   if (present(names)) then
      ok = ok .and. allocated(self%items(k)%p%name)
      if (ok) ok = any(names == self%items(k)%p%name)
   end if
   if (present(tags)) then
      ok = ok .and. allocated(self%items(k)%p%tag)
      if (ok) ok = any(tags == self%items(k)%p%tag)
   end if
   if (ok) call q%append(self%items(k)%p)
end do
end function pop_filter

logical function is_failed(p)
class(base_portfolio), intent(in) :: p
is_failed = .false.
select type (p)
type is (portfolio)
   is_failed = p%failed
end select
end function is_failed

!> the non-failed portfolios sorted by a measure (stable; descending if reverse)
function pop_sort_measure(self, m, reverse) result(q)
class(population), intent(in) :: self
integer, intent(in) :: m
logical, intent(in), optional :: reverse
type(population) :: q
real(kind=dp), allocatable :: v(:)
integer, allocatable :: idx(:)
integer :: k
logical :: rev
rev = .false.
if (present(reverse)) rev = reverse
idx = [integer ::]
do k = 1, self%size()
   if (.not. is_failed(self%items(k)%p)) idx = [idx, k]
end do
v = [(self%items(idx(k))%p%measure(m), k=1, size(idx))]
if (rev) v = -v
call stable_sort(v, idx)
allocate (q%items(0))
do k = 1, size(idx)
   call q%append(self%items(idx(k))%p)
end do
contains
subroutine stable_sort(key, ix)
real(kind=dp), intent(inout) :: key(:)
integer, intent(inout) :: ix(:)
integer :: a, b, ti
real(kind=dp) :: tk
do a = 2, size(key)
   tk = key(a)
   ti = ix(a)
   b = a - 1
   do while (b >= 1)
      if (.not. (key(b) > tk)) exit
      key(b + 1) = key(b)
      ix(b + 1) = ix(b)
      b = b - 1
   end do
   key(b + 1) = tk
   ix(b + 1) = ti
end do
end subroutine stable_sort
end function pop_sort_measure

!> position (in the population) of the portfolio at quantile q of a measure
integer function pop_quantile(self, m, q) result(pos)
class(population), intent(in) :: self
integer, intent(in) :: m
real(kind=dp), intent(in) :: q
real(kind=dp), allocatable :: v(:)
integer, allocatable :: idx(:)
integer :: k, n, a, b, ti
real(kind=dp) :: tk
if (q < 0.0_dp .or. q > 1.0_dp) call raise_error(skf_value_error, &
   'The quantile`q` must be between 0 and 1')
idx = [integer ::]
do k = 1, self%size()
   if (.not. is_failed(self%items(k)%p)) idx = [idx, k]
end do
v = [(self%items(idx(k))%p%measure(m), k=1, size(idx))]
do a = 2, size(v)
   tk = v(a)
   ti = idx(a)
   b = a - 1
   do while (b >= 1)
      if (.not. (v(b) > tk)) exit
      v(b + 1) = v(b)
      idx(b + 1) = idx(b)
      b = b - 1
   end do
   v(b + 1) = tk
   idx(b + 1) = ti
end do
n = size(idx)
k = min(n - 1, max(0, int(floor(n*q + 0.5_dp)) - 1))
pos = idx(k + 1)
end function pop_quantile

integer function pop_min_measure(self, m)
class(population), intent(in) :: self
integer, intent(in) :: m
pop_min_measure = self%quantile(m, 0.0_dp)
end function pop_min_measure

integer function pop_max_measure(self, m)
class(population), intent(in) :: self
integer, intent(in) :: m
pop_max_measure = self%quantile(m, 1.0_dp)
end function pop_max_measure

!> non-dominated fronts of the fitnesses (one row per portfolio), indices from 1
function non_dominated_sort(fitnesses, first_front_only) result(fronts)
real(kind=dp), intent(in) :: fitnesses(:, :)
logical, intent(in), optional :: first_front_only
type(front_list), allocatable :: fronts(:)
type(front_list), allocatable :: dominating(:)
integer, allocatable :: n_dominated(:), current(:), next(:)
integer :: n, i, j, n_ranked, k
logical :: first
first = .false.
if (present(first_front_only)) first = first_front_only
n = size(fitnesses, 1)
allocate (fronts(0))
if (n == 0) return
allocate (dominating(n), n_dominated(n))
n_dominated = 0
do i = 1, n
   allocate (dominating(i)%idx(0))
end do
current = [integer ::]
n_ranked = 0
do i = 1, n
   do j = i + 1, n
      if (dominate(fitnesses(i, :), fitnesses(j, :))) then
         dominating(i)%idx = [dominating(i)%idx, j]
         n_dominated(j) = n_dominated(j) + 1
      else if (dominate(fitnesses(j, :), fitnesses(i, :))) then
         dominating(j)%idx = [dominating(j)%idx, i]
         n_dominated(i) = n_dominated(i) + 1
      end if
   end do
   if (n_dominated(i) == 0) then
      current = [current, i]
      n_ranked = n_ranked + 1
   end if
end do
fronts = [fronts, front_list(current)]
if (first) return
do while (n_ranked < n)
   next = [integer ::]
   do k = 1, size(current)
      i = current(k)
      do j = 1, size(dominating(i)%idx)
         n_dominated(dominating(i)%idx(j)) = n_dominated(dominating(i)%idx(j)) - 1
         if (n_dominated(dominating(i)%idx(j)) == 0) then
            next = [next, dominating(i)%idx(j)]
            n_ranked = n_ranked + 1
         end if
      end do
   end do
   fronts = [fronts, front_list(next)]
   current = next
end do
end function non_dominated_sort

!> non-dominated fronts of the portfolios' fitnesses
function pop_non_dominated_sort(self, first_front_only) result(fronts)
class(population), intent(in) :: self
logical, intent(in), optional :: first_front_only
type(front_list), allocatable :: fronts(:)
real(kind=dp), allocatable :: f(:, :), fk(:)
integer :: k
if (self%size() == 0) then
   allocate (fronts(0))
   return
end if
fk = self%items(1)%p%fitness()
allocate (f(self%size(), size(fk)))
do k = 1, self%size()
   fk = self%items(k)%p%fitness()
   if (size(fk) /= size(f, 2)) call raise_error(skf_value_error, &
      'Cannot compute non-dominated sorting with Portfolios containing mixed `fitness_measures`')
   f(k, :) = fk
end do
fronts = non_dominated_sort(f, first_front_only)
end function pop_non_dominated_sort

!> the returns of the portfolios side by side (portfolios of equal length)
function pop_returns_matrix(self) result(r)
class(population), intent(in) :: self
real(kind=dp), allocatable :: r(:, :)
integer :: k, n
n = 0
do k = 1, self%size()
   n = max(n, self%items(k)%p%n_observations())
end do
allocate (r(n, self%size()))
r = nan()
do k = 1, self%size()
   r(1:self%items(k)%p%n_observations(), k) = self%items(k)%p%returns
end do
end function pop_returns_matrix

function pop_cumulative_returns_matrix(self) result(r)
class(population), intent(in) :: self
real(kind=dp), allocatable :: r(:, :)
integer :: k, n
n = 0
do k = 1, self%size()
   n = max(n, self%items(k)%p%n_observations())
end do
allocate (r(n, self%size()))
r = nan()
do k = 1, self%size()
   r(1:self%items(k)%p%n_observations(), k) = self%items(k)%p%cumulative_returns()
end do
end function pop_cumulative_returns_matrix

function pop_drawdowns_matrix(self) result(r)
class(population), intent(in) :: self
real(kind=dp), allocatable :: r(:, :)
integer :: k, n
n = 0
do k = 1, self%size()
   n = max(n, self%items(k)%p%n_observations())
end do
allocate (r(n, self%size()))
r = nan()
do k = 1, self%size()
   r(1:self%items(k)%p%n_observations(), k) = self%items(k)%p%drawdowns()
end do
end function pop_drawdowns_matrix

!> summary values: one column per portfolio, rows in the order of summary_labels()
subroutine pop_summary(self, labels, values)
class(population), intent(in) :: self
character(len=64), allocatable, intent(out) :: labels(:)
real(kind=dp), allocatable, intent(out) :: values(:, :)
real(kind=dp), allocatable :: v(:)
integer :: k
if (self%size() == 0) then
   allocate (labels(0), values(0, 0))
   return
end if
labels = self%items(1)%p%summary_labels()
allocate (values(size(labels), self%size()))
do k = 1, self%size()
   v = self%items(k)%p%summary_values()
   values(:, k) = v
end do
end subroutine pop_summary

end module skf_population
