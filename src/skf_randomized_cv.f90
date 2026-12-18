!> Translation of skfolio/model_selection/_multiple_randomized_cv.py (MultipleRandomizedCV)
!> and of the subset samplers it uses from skfolio/utils/stats.py (sample_unique_subsets,
!> combination_by_index).
!>
!> Random numbers: as in skfolio, the asset subsets come from Python's random.Random(seed)
!> (ranks drawn by sample(range(C(n, k)), n_subsamples) and unranked), or, when
!> C(n_assets, asset_subset_size) >= 1e9, from numpy's RandomState(seed).choice; the window
!> starts from RandomState(seed).randint. The private generator skf_mt19937 reproduces both
!> streams, so the splits equal skfolio's for the same random_state. The subsets and window
!> starts can also be passed to split explicitly (asset_subsets, window_starts).
!>
!> All indices are 1-based (observations, assets, path ids).
module skf_randomized_cv
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, raise_error, skf_value_error
use skf_mt19937, only: mt19937, mt_seed, mt_seed_python, mt_seed_clock, mt_randint, &
   mt_permutation, py_sample_range
use skf_walk_forward, only: walk_forward, cv_split
use skf_combinatorial, only: comb_int64, comb_real
implicit none
private
public :: multiple_randomized_cv, randomized_split, sample_unique_subsets, &
   combination_by_index

!> a split: train and test observation indices and the asset indices of the subsample
type :: randomized_split
   integer, allocatable :: train(:)
   integer, allocatable :: test(:)
   integer, allocatable :: assets(:)
end type randomized_split

!> Multiple Randomized Cross-Validation (skfolio's MultipleRandomizedCV).
type :: multiple_randomized_cv
   type(walk_forward) :: walk_forward     !< inner walk-forward applied to each subsample
   integer :: n_subsamples = 0            !< number of subsamples (>= 2)
   integer :: asset_subset_size = 0       !< assets per subsample
   integer :: window_size = 0             !< observations per time window; 0 for None
   logical :: has_random_state = .false.  !< random_state given (otherwise seeded by clock)
   integer :: random_state = 0
   integer, allocatable :: path_ids(:)    !< subsample (1-based) of each split, set by split
contains
   procedure :: split => mr_split
   procedure :: get_n_splits => mr_get_n_splits
   procedure :: get_path_ids => mr_get_path_ids
end type multiple_randomized_cv

contains

!> The k-combination of {0, ..., n-1} at lexicographic rank idx (0-based values, sorted)
!> without enumerating the combinations (combinatorial number system).
function combination_by_index(idx, n, k, stat, errmsg) result(combination)
integer(kind=int64), intent(in) :: idx
integer, intent(in) :: n, k
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer :: combination(k)
integer(kind=int64) :: total, remaining_rank, block_size
integer :: pos, x, next_element, remaining_slots
if (present(stat)) stat = 0
combination = 0
total = comb_int64(n, k)
if (idx < 0 .or. idx >= total) then
   call raise_error(skf_value_error, 'Index '//itoa64(idx)//' out of range for C('// &
      itoa64(int(n, int64))//','//itoa64(int(k, int64))//')='//itoa64(total)// &
      ' combinations.', stat, errmsg)
   return
end if
remaining_rank = idx
next_element = 0
do pos = 1, k
   remaining_slots = k - pos + 1
   x = next_element
   block_size = comb_int64(n - x - 1, remaining_slots - 1)
   do while (block_size <= remaining_rank)
      remaining_rank = remaining_rank - block_size
      x = x + 1
      block_size = comb_int64(n - x - 1, remaining_slots - 1)
   end do
   combination(pos) = x
   next_element = x + 1
end do
end function combination_by_index

!> n_subsets distinct sorted k-subsets of {0, ..., n-1} (0-based values), as rows of
!> subsets(n_subsets, k), ranks drawn without replacement by Python's random.Random(seed).
!> Without seed, the generator is seeded from the clock.
function sample_unique_subsets(n, k, n_subsets, seed, stat, errmsg) result(subsets)
integer, intent(in) :: n, k, n_subsets
integer, intent(in), optional :: seed
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: subsets(:, :)
type(mt19937) :: rng
integer(kind=int64) :: total
integer(kind=int64), allocatable :: ranks(:)
integer :: i
if (present(stat)) stat = 0
allocate (subsets(0, max(k, 0)))
if (n < 0) then
   call raise_error(skf_value_error, 'n must be non-negative, got '//itoa64(int(n, int64))// &
      '.', stat, errmsg)
   return
end if
if (k < 0 .or. k > n) then
   call raise_error(skf_value_error, 'k='//itoa64(int(k, int64))//' must satisfy 0 <= k <= n='// &
      itoa64(int(n, int64))//'.', stat, errmsg)
   return
end if
total = comb_int64(n, k)
if (n_subsets < 0 .or. (total >= 0 .and. n_subsets > total)) then
   call raise_error(skf_value_error, 'n_subsets='//itoa64(int(n_subsets, int64))// &
      ' must satisfy 0 <= n_subsets <= C('//itoa64(int(n, int64))//','// &
      itoa64(int(k, int64))//')='//itoa64(total)//'.', stat, errmsg)
   return
end if
if (present(seed)) then
   call mt_seed_python(rng, int(seed, int64))
else
   call mt_seed_clock(rng)
end if
ranks = py_sample_range(rng, total, n_subsets)
deallocate (subsets)
allocate (subsets(n_subsets, k))
do i = 1, n_subsets
   subsets(i, :) = combination_by_index(ranks(i), n, k)
end do
end function sample_unique_subsets

!> Generate the splits for data of n_observations x n_assets. index: the dates of the
!> observations when the inner walk-forward uses a calendar frequency. asset_subsets
!> (asset_subset_size, n_subsamples) (1-based asset indices) and window_starts(n_subsamples)
!> (1-based first observation of each window) replace the random draws when given.
subroutine mr_split(self, n_observations, n_assets, splits, index, asset_subsets, &
   window_starts, stat, errmsg)
class(multiple_randomized_cv), intent(inout) :: self
integer, intent(in) :: n_observations, n_assets
type(randomized_split), allocatable, intent(out) :: splits(:)
character(len=*), intent(in), optional :: index(:)
integer, intent(in), optional :: asset_subsets(:, :)
integer, intent(in), optional :: window_starts(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(mt19937) :: rng
type(cv_split), allocatable :: inner(:)
type(randomized_split), allocatable :: tmp(:)
integer, allocatable :: assets(:, :), p(:)
character(len=:), allocatable :: msg
real(kind=dp) :: n_comb
integer :: i, j, k, start_obs, ierr, w, ns
if (present(stat)) stat = 0
allocate (splits(0))
if (allocated(self%path_ids)) deallocate (self%path_ids)
k = self%asset_subset_size
if (self%window_size /= 0) then
   if (self%window_size < 2 .or. self%window_size > n_observations) then
      call raise_error(skf_value_error, 'When not None, window_size='// &
         itoa64(int(self%window_size, int64))//' must satisfy 2 <= window_size <= '// &
         'n_observations='//itoa64(int(n_observations, int64))//'.', stat, errmsg)
      return
   end if
end if
if (k < 1 .or. k > n_assets) then
   call raise_error(skf_value_error, 'asset_subset_size='//itoa64(int(k, int64))// &
      ' must satisfy 1 <= asset_subset_size <= n_assets='//itoa64(int(n_assets, int64))//'.', &
      stat, errmsg)
   return
end if
n_comb = comb_real(n_assets, k)
if (self%n_subsamples < 2 .or. self%n_subsamples > n_comb) then
   call raise_error(skf_value_error, 'n_subsample='//itoa64(int(self%n_subsamples, int64))// &
      ' must satisfy 2 <= n_subsample <= C('//itoa64(int(n_assets, int64))//','// &
      itoa64(int(k, int64))//')='//comb_text(n_assets, k)//'.', stat, errmsg)
   return
end if
if (self%has_random_state) then
   call mt_seed(rng, int(self%random_state, int64))
else
   call mt_seed_clock(rng)
end if
allocate (assets(k, self%n_subsamples))
if (present(asset_subsets)) then
   assets = asset_subsets
else if (n_comb < 1.0e9_dp) then
   if (self%has_random_state) then
      assets = transpose(sample_unique_subsets(n_assets, k, self%n_subsamples, &
         self%random_state)) + 1
   else
      assets = transpose(sample_unique_subsets(n_assets, k, self%n_subsamples)) + 1
   end if
else
   ! huge number of subsets: numpy choice without replacement, then sorted
   do i = 1, self%n_subsamples
      p = mt_permutation(rng, n_assets)
      assets(:, i) = sorted(p(1:k)) + 1
   end do
end if
ns = 0
allocate (self%path_ids(0))
do i = 1, self%n_subsamples
   if (self%window_size == 0) then
      start_obs = 0
      w = n_observations
   else
      w = self%window_size
      if (present(window_starts)) then
         start_obs = window_starts(i) - 1
      else
         start_obs = mt_randint(rng, 0, n_observations - w + 1)
      end if
   end if
   if (present(index)) then
      call self%walk_forward%split(w, inner, index(start_obs + 1:start_obs + w), ierr, msg)
   else
      call self%walk_forward%split(w, inner, stat=ierr, errmsg=msg)
   end if
   if (ierr /= 0) then
      call raise_error(ierr, msg, stat, errmsg)
      return
   end if
   allocate (tmp(ns + size(inner)))
   tmp(1:ns) = splits
   do j = 1, size(inner)
      tmp(ns + j)%train = inner(j)%train + start_obs
      tmp(ns + j)%test = inner(j)%test + start_obs
      tmp(ns + j)%assets = assets(:, i)
   end do
   call move_alloc(tmp, splits)
   ns = ns + size(inner)
   self%path_ids = [self%path_ids, (i, j=1, size(inner))]
end do
end subroutine mr_split

!> Number of splits: the number generated by the last split, otherwise computed from the
!> parameters (not possible for a calendar walk-forward with a window_size).
integer function mr_get_n_splits(self, n_observations, index, stat, errmsg) result(n)
class(multiple_randomized_cv), intent(in) :: self
integer, intent(in), optional :: n_observations
character(len=*), intent(in), optional :: index(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer :: w, ierr
character(len=:), allocatable :: msg
logical :: has_freq
if (present(stat)) stat = 0
n = 0
if (allocated(self%path_ids)) then
   n = size(self%path_ids)
   return
end if
has_freq = .false.
if (allocated(self%walk_forward%freq)) has_freq = len_trim(self%walk_forward%freq) > 0
if (self%window_size /= 0 .and. has_freq) then
   call raise_error(skf_value_error, 'When combining a frequency-based walk-forward with '// &
      '`window_size`, the exact number of splits depends on the random time slices. Call '// &
      '`split(X)` first.', stat, errmsg)
   return
end if
if (.not. present(n_observations)) then
   call raise_error(skf_value_error, "The 'X' parameter should not be None.", stat, errmsg)
   return
end if
w = n_observations
if (self%window_size /= 0) w = self%window_size
if (present(index)) then
   n = self%walk_forward%get_n_splits(w, index(1:w), ierr, msg)
else
   n = self%walk_forward%get_n_splits(w, stat=ierr, errmsg=msg)
end if
if (ierr /= 0) then
   n = 0
   call raise_error(ierr, msg, stat, errmsg)
   return
end if
n = n*self%n_subsamples
end function mr_get_n_splits

!> path id (1-based subsample) of each split; split must be called first
function mr_get_path_ids(self, stat, errmsg) result(ids)
class(multiple_randomized_cv), intent(in) :: self
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: ids(:)
if (present(stat)) stat = 0
if (.not. allocated(self%path_ids)) then
   allocate (ids(0))
   call raise_error(skf_value_error, 'Before calling `get_path_ids()` you must call '// &
      '`split(X)`', stat, errmsg)
   return
end if
ids = self%path_ids
end function mr_get_path_ids

function sorted(a) result(b)
integer, intent(in) :: a(:)
integer :: b(size(a)), i, j, t
b = a
do i = 2, size(b)
   t = b(i)
   j = i - 1
   do while (j >= 1)
      if (b(j) <= t) exit
      b(j + 1) = b(j)
      j = j - 1
   end do
   b(j + 1) = t
end do
end function sorted

function itoa64(i) result(s)
integer(kind=int64), intent(in) :: i
character(len=:), allocatable :: s
character(len=24) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa64

!> C(n, k) as text (exact while it fits in 64-bit integers)
function comb_text(n, k) result(s)
integer, intent(in) :: n, k
character(len=:), allocatable :: s
integer(kind=int64) :: c
character(len=32) :: buf
c = comb_int64(n, k)
if (c >= 0) then
   s = itoa64(c)
else
   write (buf, '(es22.15)') comb_real(n, k)
   s = trim(adjustl(buf))
end if
end function comb_text

end module skf_randomized_cv
