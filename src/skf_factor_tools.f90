!> Translation of skfolio/utils/_factor_tools.py (factor and family name resolution) and
!> skfolio/utils/_array_buffer.py (lag buffers and a growable row buffer), plus cs_transformer,
!> a selector over the cross-sectional transformers of skf_cs_transformers used by the factor
!> exposure and alpha estimators (skfolio's `CSTransformer` parameter: an estimator, None for
!> the estimator's default, or "passthrough").
!>
!> Differences from skfolio: factor indices are 1-based; the name maps are not built
!> explicitly (the resolution procedures search the name and family arrays directly).
module skf_factor_tools
use skf_kinds, only: dp, raise_error, skf_value_error
use skf_io, only: label_len
use skf_cs_transformers, only: cs_winsorizer, cs_percentile_rank_scaler, &
   cs_gaussian_rank_scaler, cs_standard_scaler, cs_tanh_shrinker
implicit none
private
public :: resolve_factor_name, expand_factor_names, resolve_factor_subset, update_buffer, &
   array_buffer, cs_transformer, cs_transformer_of, cs_passthrough, cs_default, &
   cs_kind_default, cs_kind_passthrough, cs_kind_winsorizer, cs_kind_percentile_rank, &
   cs_kind_gaussian_rank, cs_kind_standard_scaler, cs_kind_tanh_shrinker

! kinds of cs_transformer
integer, parameter :: cs_kind_default = -1         !< None: the estimator's default
integer, parameter :: cs_kind_passthrough = 0      !< "passthrough": no transformation
integer, parameter :: cs_kind_winsorizer = 1
integer, parameter :: cs_kind_percentile_rank = 2
integer, parameter :: cs_kind_gaussian_rank = 3
integer, parameter :: cs_kind_standard_scaler = 4
integer, parameter :: cs_kind_tanh_shrinker = 5

!> a cross-sectional transformer parameter: one of the CS transformers, "passthrough" or the
!> estimator's default (None in skfolio)
type :: cs_transformer
   integer :: kind = cs_kind_default
   type(cs_winsorizer) :: winsorizer
   type(cs_percentile_rank_scaler) :: percentile_rank
   type(cs_gaussian_rank_scaler) :: gaussian_rank
   type(cs_standard_scaler) :: standard_scaler
   type(cs_tanh_shrinker) :: tanh_shrinker
contains
   procedure :: resolve => cst_resolve
   procedure :: is_passthrough => cst_is_passthrough
   procedure :: fit_transform => cst_fit_transform
end type cs_transformer

!> cs_transformer holding the given CS transformer
interface cs_transformer_of
   module procedure cst_of_winsorizer, cst_of_percentile_rank, cst_of_gaussian_rank, &
      cst_of_standard_scaler, cst_of_tanh_shrinker
end interface cs_transformer_of

!> keep the last lag rows of the observations seen so far (skfolio _update_buffer)
interface update_buffer
   module procedure update_buffer_r, update_buffer_l, update_buffer_i
end interface update_buffer

!> growable buffer of the rows of a real matrix (skfolio _ArrayBuffer), with amortized O(1)
!> appends along the first axis
type :: array_buffer
   real(kind=dp), allocatable :: buffer(:, :)
   integer :: n_rows = 0
contains
   procedure :: append => ab_append
   procedure :: values => ab_values
   procedure :: truncate_to_last => ab_truncate_to_last
   procedure :: clear => ab_clear
   procedure :: is_empty => ab_is_empty
end type array_buffer

contains

! ------------------------------------------------------------------------------------------
! factor names
! ------------------------------------------------------------------------------------------

!> indices (ascending) of the factor called name, or of the factors of the family called name
!> (factor names take precedence over family names); error if it is neither
function resolve_factor_name(name, factor_names, factor_families, stat) result(idx)
character(len=*), intent(in) :: name
character(len=*), intent(in) :: factor_names(:)
character(len=*), intent(in), optional :: factor_families(:)
integer, intent(out), optional :: stat
integer, allocatable :: idx(:)
integer :: i
if (present(stat)) stat = 0
do i = 1, size(factor_names)
   if (factor_names(i) == name) then
      idx = [i]
      return
   end if
end do
if (present(factor_families)) then
   idx = pack([(i, i=1, size(factor_families))], factor_families == name)
   if (size(idx) > 0) return
end if
allocate (idx(0))
call raise_error(skf_value_error, ''''//trim(name)//''' is neither a factor name nor a '// &
   'family name.', stat)
end function resolve_factor_name

!> expand factor and family names to ordered unique factor indices (skfolio
!> _expand_factor_names): repeated factors are kept at their first occurrence
function expand_factor_names(names, factor_names, factor_families, stat) result(idx)
character(len=*), intent(in) :: names(:)
character(len=*), intent(in) :: factor_names(:)
character(len=*), intent(in), optional :: factor_families(:)
integer, intent(out), optional :: stat
integer, allocatable :: idx(:), r(:)
logical, allocatable :: seen(:)
integer :: k, j, ierr
if (present(stat)) stat = 0
allocate (idx(0), seen(size(factor_names)))
seen = .false.
do k = 1, size(names)
   r = resolve_factor_name(names(k), factor_names, factor_families, ierr)
   if (ierr /= 0) then
      call raise_error(ierr, ''''//trim(names(k))//''' is neither a factor name nor a '// &
         'family name.', stat)
      return
   end if
   do j = 1, size(r)
      if (.not. seen(r(j))) then
         seen(r(j)) = .true.
         idx = [idx, r(j)]
      end if
   end do
end do
end function expand_factor_names

!> factor subset from explicit factor names (taking precedence) or family names (skfolio
!> _resolve_factor_subset); with neither, all factors are kept
subroutine resolve_factor_subset(factor_names, indices, names, factor_families, &
   factor_names_to_keep, family_names_to_keep, stat)
character(len=*), intent(in) :: factor_names(:)
integer, allocatable, intent(out) :: indices(:)
character(len=label_len), allocatable, intent(out) :: names(:)
character(len=*), intent(in), optional :: factor_families(:)
character(len=*), intent(in), optional :: factor_names_to_keep(:)
character(len=*), intent(in), optional :: family_names_to_keep(:)
integer, intent(out), optional :: stat
integer :: k, i
if (present(stat)) stat = 0
if (present(factor_names_to_keep)) then
   allocate (indices(size(factor_names_to_keep)), names(size(factor_names_to_keep)))
   do k = 1, size(factor_names_to_keep)
      indices(k) = 0
      do i = 1, size(factor_names)
         if (factor_names(i) == factor_names_to_keep(k)) then
            indices(k) = i
            exit
         end if
      end do
      if (indices(k) == 0) then
         call raise_error(skf_value_error, 'Unknown factor(s): '// &
            trim(factor_names_to_keep(k)), stat)
         return
      end if
      names(k) = factor_names_to_keep(k)
   end do
   return
end if
if (.not. present(family_names_to_keep)) then
   indices = [(i, i=1, size(factor_names))]
   allocate (names(size(factor_names)))
   names = factor_names
   return
end if
if (.not. present(factor_families)) then
   allocate (indices(0), names(0))
   call raise_error(skf_value_error, &
      '`family_names_to_keep` was specified but `factor_families` is None.', stat)
   return
end if
if (size(factor_families) /= size(factor_names)) then
   allocate (indices(0), names(0))
   call raise_error(skf_value_error, &
      '`factor_families` must have the same shape as `factor_names`.', stat)
   return
end if
do k = 1, size(family_names_to_keep)
   if (.not. any(factor_families == family_names_to_keep(k))) then
      allocate (indices(0), names(0))
      call raise_error(skf_value_error, 'Unknown family/families: '// &
         trim(family_names_to_keep(k)), stat)
      return
   end if
end do
allocate (indices(0))
do i = 1, size(factor_names)
   if (any(family_names_to_keep == factor_families(i))) indices = [indices, i]
end do
allocate (names(size(indices)))
do k = 1, size(indices)
   names(k) = factor_names(indices(k))
end do
end subroutine resolve_factor_subset

! ------------------------------------------------------------------------------------------
! buffers
! ------------------------------------------------------------------------------------------

subroutine update_buffer_r(buffer, values, lag)
real(kind=dp), intent(inout) :: buffer(:, :)
real(kind=dp), intent(in) :: values(:, :)
integer, intent(in) :: lag
integer :: n
n = size(values, 1)
if (n == 0 .or. lag == 0) return
if (n >= lag) then
   buffer = values(n - lag + 1:n, :)
else
   buffer(1:lag - n, :) = buffer(n + 1:lag, :)
   buffer(lag - n + 1:lag, :) = values
end if
end subroutine update_buffer_r

subroutine update_buffer_l(buffer, values, lag)
logical, intent(inout) :: buffer(:, :)
logical, intent(in) :: values(:, :)
integer, intent(in) :: lag
integer :: n
n = size(values, 1)
if (n == 0 .or. lag == 0) return
if (n >= lag) then
   buffer = values(n - lag + 1:n, :)
else
   buffer(1:lag - n, :) = buffer(n + 1:lag, :)
   buffer(lag - n + 1:lag, :) = values
end if
end subroutine update_buffer_l

subroutine update_buffer_i(buffer, values, lag)
integer, intent(inout) :: buffer(:, :)
integer, intent(in) :: values(:, :)
integer, intent(in) :: lag
integer :: n
n = size(values, 1)
if (n == 0 .or. lag == 0) return
if (n >= lag) then
   buffer = values(n - lag + 1:n, :)
else
   buffer(1:lag - n, :) = buffer(n + 1:lag, :)
   buffer(lag - n + 1:lag, :) = values
end if
end subroutine update_buffer_i

!> append rows (the number of columns must match the earlier rows)
subroutine ab_append(self, values, stat)
class(array_buffer), intent(inout) :: self
real(kind=dp), intent(in) :: values(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: tmp(:, :)
integer :: n_new, capacity
if (present(stat)) stat = 0
n_new = size(values, 1)
if (n_new == 0) return
if (.not. allocated(self%buffer)) then
   self%buffer = values
   self%n_rows = n_new
   return
end if
if (size(values, 2) /= size(self%buffer, 2)) then
   call raise_error(skf_value_error, 'Shape mismatch along trailing dimensions', stat)
   return
end if
if (self%n_rows + n_new > size(self%buffer, 1)) then
   capacity = max(self%n_rows + n_new, 2*size(self%buffer, 1))
   allocate (tmp(capacity, size(self%buffer, 2)))
   tmp(1:self%n_rows, :) = self%buffer(1:self%n_rows, :)
   call move_alloc(tmp, self%buffer)
end if
self%buffer(self%n_rows + 1:self%n_rows + n_new, :) = values
self%n_rows = self%n_rows + n_new
end subroutine ab_append

!> the rows appended so far (an empty matrix before the first append)
function ab_values(self) result(v)
class(array_buffer), intent(in) :: self
real(kind=dp), allocatable :: v(:, :)
if (.not. allocated(self%buffer)) then
   allocate (v(0, 0))
else
   v = self%buffer(1:self%n_rows, :)
end if
end function ab_values

!> keep only the last n_rows rows
subroutine ab_truncate_to_last(self, n_rows, stat)
class(array_buffer), intent(inout) :: self
integer, intent(in) :: n_rows
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: tmp(:, :)
if (present(stat)) stat = 0
if (n_rows <= 0) then
   call raise_error(skf_value_error, '`n_rows` must be positive', stat)
   return
end if
if (self%n_rows > n_rows) then
   allocate (tmp(size(self%buffer, 1), size(self%buffer, 2)))
   tmp(1:n_rows, :) = self%buffer(self%n_rows - n_rows + 1:self%n_rows, :)
   call move_alloc(tmp, self%buffer)
   self%n_rows = n_rows
end if
end subroutine ab_truncate_to_last

subroutine ab_clear(self)
class(array_buffer), intent(inout) :: self
if (allocated(self%buffer)) deallocate (self%buffer)
self%n_rows = 0
end subroutine ab_clear

logical function ab_is_empty(self)
class(array_buffer), intent(in) :: self
ab_is_empty = self%n_rows == 0
end function ab_is_empty

! ------------------------------------------------------------------------------------------
! cross-sectional transformer selector
! ------------------------------------------------------------------------------------------

!> the "passthrough" transformer
function cs_passthrough() result(t)
type(cs_transformer) :: t
t%kind = cs_kind_passthrough
end function cs_passthrough

!> the estimator's default transformer (None in skfolio)
function cs_default() result(t)
type(cs_transformer) :: t
t%kind = cs_kind_default
end function cs_default

function cst_of_winsorizer(tr) result(t)
type(cs_winsorizer), intent(in) :: tr
type(cs_transformer) :: t
t%kind = cs_kind_winsorizer
t%winsorizer = tr
end function cst_of_winsorizer

function cst_of_percentile_rank(tr) result(t)
type(cs_percentile_rank_scaler), intent(in) :: tr
type(cs_transformer) :: t
t%kind = cs_kind_percentile_rank
t%percentile_rank = tr
end function cst_of_percentile_rank

function cst_of_gaussian_rank(tr) result(t)
type(cs_gaussian_rank_scaler), intent(in) :: tr
type(cs_transformer) :: t
t%kind = cs_kind_gaussian_rank
t%gaussian_rank = tr
end function cst_of_gaussian_rank

function cst_of_standard_scaler(tr) result(t)
type(cs_standard_scaler), intent(in) :: tr
type(cs_transformer) :: t
t%kind = cs_kind_standard_scaler
t%standard_scaler = tr
end function cst_of_standard_scaler

function cst_of_tanh_shrinker(tr) result(t)
type(cs_tanh_shrinker), intent(in) :: tr
type(cs_transformer) :: t
t%kind = cs_kind_tanh_shrinker
t%tanh_shrinker = tr
end function cst_of_tanh_shrinker

!> the transformer with the default replaced by default_kind (skfolio check_estimator)
function cst_resolve(self, default_kind) result(t)
class(cs_transformer), intent(in) :: self
integer, intent(in) :: default_kind
type(cs_transformer) :: t
t = self
if (t%kind == cs_kind_default) t%kind = default_kind
end function cst_resolve

logical function cst_is_passthrough(self)
class(cs_transformer), intent(in) :: self
cst_is_passthrough = self%kind == cs_kind_passthrough
end function cst_is_passthrough

!> apply the transformer to x(n_observations, n_assets) with optional cross-sectional weights
!> and group codes (ignored by the winsorizer and the tanh shrinker, as in skfolio)
function cst_fit_transform(self, x, cs_weights, cs_groups) result(y)
class(cs_transformer), intent(in) :: self
real(kind=dp), intent(in) :: x(:, :)
real(kind=dp), intent(in), optional :: cs_weights(:, :)
integer, intent(in), optional :: cs_groups(:, :)
real(kind=dp), allocatable :: y(:, :)
select case (self%kind)
case (cs_kind_winsorizer)
   y = self%winsorizer%transform(x, cs_weights)
case (cs_kind_percentile_rank)
   y = self%percentile_rank%transform(x, cs_weights, cs_groups)
case (cs_kind_gaussian_rank)
   y = self%gaussian_rank%transform(x, cs_weights, cs_groups)
case (cs_kind_standard_scaler)
   y = self%standard_scaler%transform(x, cs_weights, cs_groups)
case (cs_kind_tanh_shrinker)
   y = self%tanh_shrinker%transform(x, cs_weights)
case default
   y = x
end select
end function cst_fit_transform

end module skf_factor_tools
