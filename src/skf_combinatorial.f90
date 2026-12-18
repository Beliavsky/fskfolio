!> Translation of skfolio/model_selection/_combinatorial.py: Combinatorial Purged
!> Cross-Validation (CombinatorialPurgedCV) and optimal_folds_number.
!>
!> All indices are 1-based: observations, folds (1..n_folds), splits (1..n_splits) and test
!> paths (1..n_test_paths); skfolio's values are these minus one. The plotly figures
!> (plot_train_test_folds, plot_train_test_index) are not translated; index_train_test holds
!> their data.
module skf_combinatorial
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp, raise_error, skf_value_error
implicit none
private
public :: combinatorial_purged_cv, combinatorial_split, index_array, optimal_folds_number, &
   comb_int64, comb_real, combinatorial_summary_labels

integer, parameter :: max_combinations = 100000

!> an array of indices
type :: index_array
   integer, allocatable :: idx(:)
end type index_array

!> a split: train indices and the indices of each test fold (in fold order)
type :: combinatorial_split
   integer, allocatable :: train(:)
   type(index_array), allocatable :: tests(:)
end type combinatorial_split

!> labels of the values returned by combinatorial_purged_cv%summary
character(len=31), parameter :: combinatorial_summary_labels(8) = [character(len=31) :: &
   'Number of Observations', 'Total Number of Folds', 'Number of Test Folds', 'Purge Size', &
   'Embargo Size', 'Average Training Size', 'Number of Test Paths', &
   'Number of Training Combinations']

!> Combinatorial Purged Cross-Validation (skfolio's CombinatorialPurgedCV).
type :: combinatorial_purged_cv
   integer :: n_folds = 10      !< number of folds (>= 3)
   integer :: n_test_folds = 8  !< number of test folds (>= 2, < n_folds)
   integer :: purged_size = 0   !< observations purged around each test set
   integer :: embargo_size = 0  !< observations embargoed after each test set
   !> (n_observations, n_splits): 1 test, 0 train, -1 purged or embargoed (set by split)
   integer, allocatable :: index_train_test(:, :)
contains
   procedure :: validate => cv_validate
   procedure :: n_splits => cv_n_splits
   procedure :: n_test_paths => cv_n_test_paths
   procedure :: get_n_splits => cv_n_splits
   procedure :: test_set_index => cv_test_set_index
   procedure :: binary_train_test_sets => cv_binary_train_test_sets
   procedure :: recombined_paths => cv_recombined_paths
   procedure :: get_path_ids => cv_get_path_ids
   procedure :: split => cv_split_data
   procedure :: summary => cv_summary
end type combinatorial_purged_cv

contains

!> binomial coefficient C(n, k) in 64-bit integers (-1 on overflow)
function comb_int64(n, k) result(c)
integer, intent(in) :: n, k
integer(kind=int64) :: c
integer :: i, kk
c = 0
if (k < 0 .or. k > n) return
kk = min(k, n - k)
c = 1
do i = 1, kk
   ! c*(n - kk + i)/i is exact; guard the product against overflow
   if (c > huge(c)/(n - kk + i)) then
      c = -1
      return
   end if
   c = c*(n - kk + i)/i
end do
end function comb_int64

!> binomial coefficient C(n, k) as a real (exact while it fits in 64-bit integers)
function comb_real(n, k) result(c)
integer, intent(in) :: n, k
real(kind=dp) :: c
integer(kind=int64) :: ci
integer :: i, kk
ci = comb_int64(n, k)
if (ci >= 0) then
   c = real(ci, dp)
   return
end if
kk = min(k, n - k)
c = 1.0_dp
do i = 1, kk
   c = c*real(n - kk + i, dp)/i
end do
end function comb_real

!> check the parameters as skfolio's constructor
subroutine cv_validate(self, stat, errmsg)
class(combinatorial_purged_cv), intent(in) :: self
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
character(len=:), allocatable :: msg
real(kind=dp) :: nc
if (present(stat)) stat = 0
if (self%n_folds <= 2) then
   msg = '`n_folds` must be at least 3`, got `n_folds='//itoa(self%n_folds)//'`.'
else if (self%n_test_folds <= 1) then
   msg = '`n_test_folds` must at least 2, got `n_test_folds='//itoa(self%n_test_folds)//'`.'
else if (self%n_test_folds >= self%n_folds) then
   msg = 'Combinatorial purged cross-validation requires `n_folds` to be greater than '// &
      '`n_test_folds`.'
else if (self%purged_size < 0) then
   msg = '`purged_size` cannot be negative'
else if (self%embargo_size < 0) then
   msg = '`embargo_size` cannot be negative'
else
   nc = comb_real(self%n_folds, self%n_test_folds)
   if (nc <= max_combinations) return
   msg = 'The combination of `n_folds='//itoa(self%n_folds)//'` and `n_test_folds='// &
      itoa(self%n_test_folds)//'` produces '//thousands(nc)//' splits, which exceeds the '// &
      'maximum allowed (100,000). Combinatorial Purged Cross-Validation is designed to '// &
      'generate a moderate number of backtest paths from train/test combinations '// &
      '(typically tens to a few thousands). A number this large likely indicates a '// &
      'misconfiguration rather than an intended use case, as each split requires a full '// &
      'model fit. Reduce `n_folds` or adjust `n_test_folds` further from `n_folds / 2` to '// &
      'decrease the number of combinations.'
end if
call raise_error(skf_value_error, msg, stat, errmsg)
end subroutine cv_validate

!> number of splits C(n_folds, n_test_folds)
integer function cv_n_splits(self)
class(combinatorial_purged_cv), intent(in) :: self
cv_n_splits = int(comb_int64(self%n_folds, self%n_test_folds))
end function cv_n_splits

!> number of test paths that can be reconstructed from the train/test combinations
integer function cv_n_test_paths(self)
class(combinatorial_purged_cv), intent(in) :: self
cv_n_test_paths = int(comb_int64(self%n_folds, self%n_test_folds)*self%n_test_folds/ &
   self%n_folds)
end function cv_n_test_paths

!> test folds of each split, (n_splits, n_test_folds), combinations in lexicographic order
function cv_test_set_index(self) result(t)
class(combinatorial_purged_cv), intent(in) :: self
integer, allocatable :: t(:, :)
integer :: c(self%n_test_folds), i, j, k, ns, m
k = self%n_test_folds
ns = self%n_splits()
allocate (t(ns, k))
c = [(j, j=1, k)]
do i = 1, ns
   t(i, :) = c
   ! next combination
   j = k
   do while (j >= 1)
      if (c(j) < self%n_folds - k + j) exit
      j = j - 1
   end do
   if (j < 1) exit
   c(j) = c(j) + 1
   c(j + 1:k) = [(c(j) + m - j, m=j + 1, k)]
end do
end function cv_test_set_index

!> (n_folds, n_splits): 1 for the test folds of each split, 0 for the training folds
function cv_binary_train_test_sets(self) result(b)
class(combinatorial_purged_cv), intent(in) :: self
integer, allocatable :: b(:, :)
integer, allocatable :: t(:, :)
integer :: i
t = self%test_set_index()
allocate (b(self%n_folds, size(t, 1)))
b = 0
do i = 1, size(t, 1)
   b(t(i, :), i) = 1
end do
end function cv_binary_train_test_sets

!> (n_folds, n_test_paths): the split holding the test set of each fold in each path
function cv_recombined_paths(self) result(r)
class(combinatorial_purged_cv), intent(in) :: self
integer, allocatable :: r(:, :)
integer, allocatable :: b(:, :)
integer :: f, s, p
b = self%binary_train_test_sets()
allocate (r(self%n_folds, self%n_test_paths()))
do f = 1, self%n_folds
   p = 0
   do s = 1, size(b, 2)
      if (b(f, s) == 1) then
         p = p + 1
         r(f, p) = s
      end if
   end do
end do
end function cv_recombined_paths

!> (n_splits, n_test_folds): the path id of each test set in each split
function cv_get_path_ids(self) result(path_ids)
class(combinatorial_purged_cv), intent(in) :: self
integer, allocatable :: path_ids(:, :)
integer, allocatable :: r(:, :)
integer :: i, j, f, p
r = self%recombined_paths()
allocate (path_ids(self%n_splits(), self%n_test_folds))
do i = 1, size(path_ids, 1)
   j = 0
   do f = 1, size(r, 1)
      do p = 1, size(r, 2)
         if (r(f, p) == i) then
            j = j + 1
            path_ids(i, j) = p
         end if
      end do
   end do
end do
end function cv_get_path_ids

!> Generate the splits of n_samples observations: the training indices and the test indices
!> of each test fold. Sets index_train_test.
subroutine cv_split_data(self, n_samples, splits, stat, errmsg)
class(combinatorial_purged_cv), intent(inout) :: self
integer, intent(in) :: n_samples
type(combinatorial_split), allocatable, intent(out) :: splits(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: t(:, :), fold(:), itt(:, :), diff(:, :)
integer :: ns, min_fold_size, i, j, s, k, ierr
character(len=:), allocatable :: msg
if (present(stat)) stat = 0
allocate (splits(0))
call self%validate(ierr, msg)
if (ierr /= 0) then
   call raise_error(ierr, msg, stat, errmsg)
   return
end if
ns = self%n_splits()
t = self%test_set_index()
min_fold_size = n_samples/self%n_folds
if (self%purged_size + self%embargo_size >= min_fold_size - 1) then
   call raise_error(skf_value_error, 'The sum of `purged_size` and `embargo_size` must be '// &
      'smaller than the size of a train fold which is '//itoa(min_fold_size), stat, errmsg)
   return
end if
fold = [(min(i/min_fold_size, self%n_folds - 1) + 1, i=0, n_samples - 1)]
allocate (itt(n_samples, ns))
itt = 0
do s = 1, ns
   do j = 1, self%n_test_folds
      where (fold == t(s, j)) itt(:, s) = 1
   end do
end do
diff = itt(2:, :) - itt(:n_samples - 1, :)
! purge before
do s = 1, ns
   do i = 1, n_samples - 1
      if (diff(i, s) == 1) then
         do k = 0, self%purged_size - 1
            itt(max(1, i - k), s) = -1
         end do
      end if
   end do
end do
! purge after and embargo
do s = 1, ns
   do i = 1, n_samples - 1
      if (diff(i, s) == -1) then
         do k = 0, self%purged_size + self%embargo_size - 1
            itt(min(n_samples, i + k + 1), s) = -1
         end do
      end if
   end do
end do
self%index_train_test = itt
deallocate (splits)
allocate (splits(ns))
do s = 1, ns
   splits(s)%train = pack([(i, i=1, n_samples)], itt(:, s) == 0)
   allocate (splits(s)%tests(self%n_test_folds))
   do j = 1, self%n_test_folds
      splits(s)%tests(j)%idx = pack([(i, i=1, n_samples)], fold == t(s, j))
   end do
end do
end subroutine cv_split_data

!> summary of the configuration for n_observations (values labelled by
!> combinatorial_summary_labels)
function cv_summary(self, n_observations) result(v)
class(combinatorial_purged_cv), intent(in) :: self
integer, intent(in) :: n_observations
integer :: v(8)
v = [n_observations, self%n_folds, self%n_test_folds, self%purged_size, self%embargo_size, &
   int(avg_train_size(n_observations, self%n_folds, self%n_test_folds)), &
   self%n_test_paths(), self%n_splits()]
end function cv_summary

pure real(kind=dp) function avg_train_size(n_observations, n_folds, n_test_folds)
integer, intent(in) :: n_observations, n_folds, n_test_folds
avg_train_size = real(n_observations, dp)/n_folds*(n_folds - n_test_folds)
end function avg_train_size

!> Optimal number of folds (total folds and test folds) for a target training size and a
!> target number of test paths, minimizing the weighted relative distance to both targets.
subroutine optimal_folds_number(n_observations, target_train_size, target_n_test_paths, &
   n_folds, n_test_folds, weight_train_size, weight_n_test_paths)
integer, intent(in) :: n_observations, target_train_size, target_n_test_paths
integer, intent(out) :: n_folds, n_test_folds
real(kind=dp), intent(in), optional :: weight_train_size, weight_n_test_paths
real(kind=dp) :: wt, wp, cost, best
integer :: x, y, i
wt = 1.0_dp
wp = 1.0_dp
if (present(weight_train_size)) wt = weight_train_size
if (present(weight_n_test_paths)) wp = weight_n_test_paths
best = huge(1.0_dp)
n_folds = 0
n_test_folds = 0
do x = 3, n_observations
   i = -1
   do y = 2, x - 1
      if (i < 0 .or. x - y <= i) then
         cost = path_cost(x, y)
         if (cost < best) then
            best = cost
            n_folds = x
            n_test_folds = y
         end if
         if (i < 0 .and. cost > 1.0e5_dp) i = y
      end if
   end do
end do
contains
real(kind=dp) function path_cost(x, y)
integer, intent(in) :: x, y
integer(kind=int64) :: paths
real(kind=dp) :: dpaths
! n_test_paths = C(x, y)*y//x = C(x - 1, y - 1)
paths = comb_int64(x - 1, y - 1)
if (paths >= 0) then
   dpaths = real(abs(paths - target_n_test_paths), dp)
else
   dpaths = abs(comb_real(x - 1, y - 1) - target_n_test_paths)
end if
path_cost = wp*dpaths/target_n_test_paths + &
   wt*abs(avg_train_size(n_observations, x, y) - target_train_size)/target_train_size
end function path_cost
end subroutine optimal_folds_number

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=24) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

!> integer-valued x with thousands separators, as Python's f"{n:,}"
function thousands(x) result(s)
real(kind=dp), intent(in) :: x
character(len=:), allocatable :: s
character(len=40) :: buf
character(len=:), allocatable :: d
integer :: i, n
write (buf, '(f0.0)') x
d = trim(buf)
if (d(len(d):len(d)) == '.') d = d(1:len(d) - 1)
s = ''
n = len(d)
do i = 1, n
   s = s//d(i:i)
   if (i < n .and. mod(n - i, 3) == 0) s = s//','
end do
end function thousands

end module skf_combinatorial
