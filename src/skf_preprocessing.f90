!> Translation of skfolio/preprocessing/_returns.py: prices to linear or log returns.
module skf_preprocessing
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_value_error
use skf_io, only: frame, join_frames, label_len, index_of
implicit none
private
public :: prices_to_returns

contains

!> Transform a frame of prices to linear (or logarithmic) returns.
!> If y is present it is joined with x (how = join, default 'outer') so that both have the
!> same observations, and its returns are put in y_returns.
!> nan_threshold (default 1): drop rows whose share of missing asset prices exceeds it.
!> drop_inceptions_nan (default true): drop leading rows until the first complete row.
!> fill_nan (default true): forward fill missing prices.
subroutine prices_to_returns(x, returns, y, y_returns, log_returns, nan_threshold, join, &
   drop_inceptions_nan, fill_nan, stat)
type(frame), intent(in) :: x
type(frame), intent(out) :: returns
type(frame), intent(in), optional :: y
type(frame), intent(out), optional :: y_returns
logical, intent(in), optional :: log_returns, drop_inceptions_nan, fill_nan
real(kind=dp), intent(in), optional :: nan_threshold
character(len=*), intent(in), optional :: join
integer, intent(out), optional :: stat
type(frame) :: df
logical :: logr, drop_inc, fill
real(kind=dp) :: thr
logical, allocatable :: keep_col(:), keep_row(:), complete(:)
integer, allocatable :: cols(:), rows(:)
integer :: n_assets, i, j, nr, nc, cnt
real(kind=dp), allocatable :: r(:, :)
character(len=label_len), allocatable :: xcols(:)
logr = .false.
if (present(log_returns)) logr = log_returns
drop_inc = .true.
if (present(drop_inceptions_nan)) drop_inc = drop_inceptions_nan
fill = .true.
if (present(fill_nan)) fill = fill_nan
thr = 1.0_dp
if (present(nan_threshold)) thr = nan_threshold
if (present(stat)) stat = 0
if (.not. (thr > 0.0_dp .and. thr <= 1.0_dp)) then
   call raise_error(skf_value_error, '`nan_threshold` must be between 0 and 1', stat)
   return
end if
if (present(y)) then
   if (present(join)) then
      df = join_frames(x, y, join)
   else
      df = join_frames(x, y, 'outer')
   end if
else
   df = x
end if
xcols = x%columns
! drop all-missing columns
call drop_empty_columns(df)
n_assets = 0
do j = 1, size(df%columns)
   if (index_of(xcols, df%columns(j)) > 0) n_assets = n_assets + 1
end do
! drop rows whose missing asset prices exceed the threshold
nr = size(df%values, 1)
allocate (keep_row(nr))
do i = 1, nr
   cnt = count(is_nan(df%values(i, 1:n_assets)))
   keep_row(i) = .not. (cnt > n_assets*thr)
end do
if (.not. all(keep_row)) then
   rows = pack([(i, i=1, nr)], keep_row)
   df%index = df%index(rows)
   df%values = df%values(rows, :)
   call drop_empty_columns(df)
end if
nr = size(df%values, 1)
nc = size(df%values, 2)
if (fill) then
   do j = 1, nc
      do i = 2, nr
         if (is_nan(df%values(i, j))) df%values(i, j) = df%values(i - 1, j)
      end do
   end do
end if
if (drop_inc) then
   allocate (complete(nr))
   do i = 1, nr
      complete(i) = .not. any(is_nan(df%values(i, :)))
   end do
   do i = 2, nr
      complete(i) = complete(i) .or. complete(i - 1)
   end do
   rows = pack([(i, i=1, nr)], complete)
   df%index = df%index(rows)
   df%values = df%values(rows, :)
end if
! drop rows where all prices are missing
nr = size(df%values, 1)
deallocate (keep_row)
allocate (keep_row(nr))
do i = 1, nr
   keep_row(i) = .not. all(is_nan(df%values(i, :)))
end do
rows = pack([(i, i=1, nr)], keep_row)
df%index = df%index(rows)
df%values = df%values(rows, :)
nr = size(df%values, 1)
allocate (r(max(nr - 1, 0), nc))
do i = 2, nr
   r(i - 1, :) = df%values(i, :)/df%values(i - 1, :) - 1.0_dp
end do
if (logr) r = log(1.0_dp + r)
! columns of x, then of y
allocate (keep_col(nc))
do j = 1, nc
   keep_col(j) = index_of(xcols, df%columns(j)) > 0
end do
cols = pack([(j, j=1, nc)], keep_col)
returns%index = df%index(2:)
returns%columns = df%columns(cols)
returns%values = r(:, cols)
if (present(y) .and. present(y_returns)) then
   cols = pack([(j, j=1, nc)], .not. keep_col)
   y_returns%index = df%index(2:)
   y_returns%columns = df%columns(cols)
   y_returns%values = r(:, cols)
end if
contains
subroutine drop_empty_columns(f)
type(frame), intent(inout) :: f
logical, allocatable :: k(:)
integer :: jj
allocate (k(size(f%columns)))
do jj = 1, size(f%columns)
   k(jj) = .not. all(is_nan(f%values(:, jj)))
end do
if (all(k)) return
f%columns = pack(f%columns, k)
f%values = f%values(:, pack([(jj, jj=1, size(k))], k))
end subroutine drop_empty_columns
end subroutine prices_to_returns

end module skf_preprocessing
