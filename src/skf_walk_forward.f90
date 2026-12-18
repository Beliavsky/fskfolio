!> Translation of skfolio/model_selection/_walk_forward.py: the WalkForward cross-validator,
!> with splits counted in observations (freq unset) or in calendar periods of the dates of
!> the observations (ISO strings 'YYYY-MM-DD', as in the index of skf_io frames).
!>
!> A split is a cv_split with allocatable 1-based train and test index arrays.
!>
!> Calendar frequencies (pandas aliases, with an optional integer multiple such as '3MS' or
!> '6ME'): 'D' (calendar days), 'B' (business days), 'W' / 'W-MON' ... 'W-SUN' (weekly,
!> default Sunday), 'MS', 'ME', 'BMS', 'BME' (month start / end, business month start / end),
!> 'QS[-MON]', 'QE[-MON]', 'BQS[-MON]', 'BQE[-MON]' (quarters, default starting January /
!> ending December), 'YS[-MON]', 'YE[-MON]', 'BYS[-MON]', 'BYE[-MON]' (years), 'WOM-<k><DAY>'
!> (k-th weekday of the month, e.g. 'WOM-3FRI') and 'LWOM-<DAY>' (last weekday of the month).
!> train_size and freq_offset as offsets are relative offsets of years, months and days
!> (pandas DateOffset(years=, months=, days=), datetime.timedelta(days=), pd.offsets.Week(n)
!> = 7n days); see date_offset. Time of day, time zones, business hours and anchored offsets
!> as freq_offset are not supported.
module skf_walk_forward
use skf_kinds, only: raise_error, skf_value_error, skf_not_implemented
implicit none
private
public :: walk_forward, cv_split, date_offset, days_offset, weeks_offset, months_offset, &
   years_offset, add_offset, days_from_iso, iso_from_days, weekday_of, calendar_schedule

!> a train/test split (1-based observation indices)
type :: cv_split
   integer, allocatable :: train(:)
   integer, allocatable :: test(:)
end type cv_split

!> relative date offset: add years*12 + months (clipping the day to the month's end), then days
type :: date_offset
   integer :: years = 0
   integer :: months = 0
   integer :: days = 0
end type date_offset

!> Walk Forward cross-validator (skfolio's WalkForward).
type :: walk_forward
   integer :: test_size = 1          !< length of each test set (observations or periods)
   integer :: train_size = 1         !< length of each train set (observations or periods)
   logical :: train_is_offset = .false. !< use train_offset instead of train_size (freq set)
   type(date_offset) :: train_offset !< train length subtracted from each test start date
   character(len=:), allocatable :: freq !< calendar frequency; unallocated or '' for None
   logical :: has_freq_offset = .false.  !< shift the rebalancing dates by freq_offset
   type(date_offset) :: freq_offset
   logical :: previous = .false.     !< use the previous observation for a missing date
   logical :: expand_train = .false. !< training sets use all past observations
   logical :: reduce_test = .false.  !< keep a final shorter test set
   integer :: purged_size = 0        !< observations removed between train and test
contains
   procedure :: split => wf_split
   procedure :: get_n_splits => wf_get_n_splits
end type walk_forward

! parsed frequency
integer, parameter :: f_day = 1, f_bday = 2, f_week = 3, f_ms = 4, f_me = 5, f_bms = 6, &
   f_bme = 7, f_qs = 8, f_qe = 9, f_bqs = 10, f_bqe = 11, f_ys = 12, f_ye = 13, &
   f_bys = 14, f_bye = 15, f_wom = 16, f_lwom = 17

type :: freq_spec
   integer :: n = 1, kind = 0, month = 1, weekday = 6, week = 1
end type freq_spec

character(len=3), parameter :: day_names(0:6) = ['MON', 'TUE', 'WED', 'THU', 'FRI', 'SAT', &
   'SUN']
character(len=3), parameter :: month_names(12) = ['JAN', 'FEB', 'MAR', 'APR', 'MAY', 'JUN', &
   'JUL', 'AUG', 'SEP', 'OCT', 'NOV', 'DEC']

contains

!> datetime.timedelta(days=n)
pure function days_offset(n) result(o)
integer, intent(in) :: n
type(date_offset) :: o
o = date_offset(0, 0, n)
end function days_offset

!> pd.offsets.Week(n) without weekday (7n days)
pure function weeks_offset(n) result(o)
integer, intent(in) :: n
type(date_offset) :: o
o = date_offset(0, 0, 7*n)
end function weeks_offset

!> pd.DateOffset(months=n)
pure function months_offset(n) result(o)
integer, intent(in) :: n
type(date_offset) :: o
o = date_offset(0, n, 0)
end function months_offset

!> pd.DateOffset(years=n)
pure function years_offset(n) result(o)
integer, intent(in) :: n
type(date_offset) :: o
o = date_offset(n, 0, 0)
end function years_offset

! ---------------------------------------------------------------------------------------
! dates as day numbers (days since 1970-01-01)

!> days since 1970-01-01 of a proleptic Gregorian date
pure integer function days_from_civil(y0, m, d) result(z)
integer, intent(in) :: y0, m, d
integer :: y, era, yoe, doy, doe
y = y0
if (m <= 2) y = y - 1
era = merge(y, y - 399, y >= 0)/400
yoe = y - era*400
doy = (153*(m + merge(-3, 9, m > 2)) + 2)/5 + d - 1
doe = yoe*365 + yoe/4 - yoe/100 + doy
z = era*146097 + doe - 719468
end function days_from_civil

pure subroutine civil_from_days(z0, y, m, d)
integer, intent(in) :: z0
integer, intent(out) :: y, m, d
integer :: z, era, doe, yoe, doy, mp
z = z0 + 719468
era = merge(z, z - 146096, z >= 0)/146097
doe = z - era*146097
yoe = (doe - doe/1460 + doe/36524 - doe/146096)/365
y = yoe + era*400
doy = doe - (365*yoe + yoe/4 - yoe/100)
mp = (5*doy + 2)/153
d = doy - (153*mp + 2)/5 + 1
m = mp + merge(3, -9, mp < 10)
if (m <= 2) y = y + 1
end subroutine civil_from_days

!> day number of an ISO date 'YYYY-MM-DD' (characters after the date are ignored)
integer function days_from_iso(s) result(z)
character(len=*), intent(in) :: s
integer :: y, m, d
read (s(1:4), '(i4)') y
read (s(6:7), '(i2)') m
read (s(9:10), '(i2)') d
z = days_from_civil(y, m, d)
end function days_from_iso

!> ISO date 'YYYY-MM-DD' of a day number
function iso_from_days(z) result(s)
integer, intent(in) :: z
character(len=10) :: s
integer :: y, m, d
call civil_from_days(z, y, m, d)
write (s, '(i4.4,"-",i2.2,"-",i2.2)') y, m, d
end function iso_from_days

!> day of the week, Monday = 0 ... Sunday = 6 (pandas convention)
pure integer function weekday_of(z)
integer, intent(in) :: z
weekday_of = modulo(z + 3, 7)
end function weekday_of

pure integer function days_in_month(y, m)
integer, intent(in) :: y, m
integer, parameter :: dim(12) = [31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
days_in_month = dim(m)
if (m == 2 .and. (mod(y, 4) == 0 .and. (mod(y, 100) /= 0 .or. mod(y, 400) == 0))) &
   days_in_month = 29
end function days_in_month

!> date z plus the offset o (sign = -1 subtracts it)
integer function add_offset(z, o, sign) result(w)
integer, intent(in) :: z
type(date_offset), intent(in) :: o
integer, intent(in), optional :: sign
integer :: s, y, m, d, mm
s = 1
if (present(sign)) s = sign
call civil_from_days(z, y, m, d)
mm = (y*12 + m - 1) + s*(12*o%years + o%months)
y = (mm - modulo(mm, 12))/12
m = modulo(mm, 12) + 1
d = min(d, days_in_month(y, m))
w = days_from_civil(y, m, d) + s*o%days
end function add_offset

! ---------------------------------------------------------------------------------------
! frequencies

subroutine parse_freq(freq, f, ok)
character(len=*), intent(in) :: freq
type(freq_spec), intent(out) :: f
logical, intent(out) :: ok
character(len=:), allocatable :: s, base, suffix
integer :: i, p
ok = .false.
s = trim(adjustl(freq))
i = 1
do while (i <= len(s))
   if (s(i:i) < '0' .or. s(i:i) > '9') exit
   i = i + 1
end do
if (i > 1) read (s(1:i - 1), *) f%n
if (f%n < 1) return
s = upper(s(i:))
p = index(s, '-')
if (p > 0) then
   base = s(1:p - 1)
   suffix = s(p + 1:)
else
   base = s
   suffix = ''
end if
select case (base)
case ('D')
   f%kind = f_day
case ('B')
   f%kind = f_bday
case ('W')
   f%kind = f_week
   f%weekday = 6
   if (len(suffix) > 0) f%weekday = find_name(day_names, suffix)
   if (f%weekday < 0) return
case ('MS', 'ME', 'BMS', 'BME')
   if (len(suffix) > 0) return
   select case (base)
   case ('MS')
      f%kind = f_ms
   case ('ME')
      f%kind = f_me
   case ('BMS')
      f%kind = f_bms
   case default
      f%kind = f_bme
   end select
case ('QS', 'QE', 'BQS', 'BQE', 'YS', 'YE', 'BYS', 'BYE')
   select case (base)
   case ('QS')
      f%kind = f_qs
   case ('QE')
      f%kind = f_qe
   case ('BQS')
      f%kind = f_bqs
   case ('BQE')
      f%kind = f_bqe
   case ('YS')
      f%kind = f_ys
   case ('YE')
      f%kind = f_ye
   case ('BYS')
      f%kind = f_bys
   case default
      f%kind = f_bye
   end select
   ! start-anchored default January, end-anchored default December
   if (base(len(base):len(base)) == 'S') then
      f%month = 1
   else
      f%month = 12
   end if
   if (len(suffix) > 0) f%month = find_name(month_names, suffix) + 1
   if (f%month < 1) return
case ('WOM')
   f%kind = f_wom
   if (len(suffix) /= 4) return
   if (suffix(1:1) < '1' .or. suffix(1:1) > '4') return
   f%week = iachar(suffix(1:1)) - iachar('0')
   f%weekday = find_name(day_names, suffix(2:4))
   if (f%weekday < 0) return
case ('LWOM')
   f%kind = f_lwom
   f%weekday = find_name(day_names, suffix)
   if (f%weekday < 0) return
case default
   return
end select
ok = .true.
end subroutine parse_freq

integer function find_name(names, s) result(k)
character(len=3), intent(in) :: names(:)
character(len=*), intent(in) :: s
integer :: i
k = -1
if (len(s) /= 3) return
do i = 1, size(names)
   if (names(i) == s) then
      k = i - 1
      return
   end if
end do
end function find_name

function upper(s) result(t)
character(len=*), intent(in) :: s
character(len=len(s)) :: t
integer :: i
t = s
do i = 1, len(s)
   if (s(i:i) >= 'a' .and. s(i:i) <= 'z') t(i:i) = achar(iachar(s(i:i)) - 32)
end do
end function upper

!> first business day (Monday-Friday) of a month, or the last one
integer function business_day_of_month(y, m, first) result(z)
integer, intent(in) :: y, m
logical, intent(in) :: first
if (first) then
   z = days_from_civil(y, m, 1)
   do while (weekday_of(z) > 4)
      z = z + 1
   end do
else
   z = days_from_civil(y, m, days_in_month(y, m))
   do while (weekday_of(z) > 4)
      z = z - 1
   end do
end if
end function business_day_of_month

!> True when the date z is on the (single-step) offset of f
logical function on_offset(f, z)
type(freq_spec), intent(in) :: f
integer, intent(in) :: z
integer :: y, m, d, wd
call civil_from_days(z, y, m, d)
wd = weekday_of(z)
select case (f%kind)
case (f_day)
   on_offset = .true.
case (f_bday)
   on_offset = wd <= 4
case (f_week)
   on_offset = wd == f%weekday
case (f_ms)
   on_offset = d == 1
case (f_me)
   on_offset = d == days_in_month(y, m)
case (f_bms)
   on_offset = z == business_day_of_month(y, m, .true.)
case (f_bme)
   on_offset = z == business_day_of_month(y, m, .false.)
case (f_qs)
   on_offset = d == 1 .and. modulo(m - f%month, 3) == 0
case (f_qe)
   on_offset = d == days_in_month(y, m) .and. modulo(m - f%month, 3) == 0
case (f_bqs)
   on_offset = z == business_day_of_month(y, m, .true.) .and. modulo(m - f%month, 3) == 0
case (f_bqe)
   on_offset = z == business_day_of_month(y, m, .false.) .and. modulo(m - f%month, 3) == 0
case (f_ys)
   on_offset = d == 1 .and. m == f%month
case (f_ye)
   on_offset = d == days_in_month(y, m) .and. m == f%month
case (f_bys)
   on_offset = z == business_day_of_month(y, m, .true.) .and. m == f%month
case (f_bye)
   on_offset = z == business_day_of_month(y, m, .false.) .and. m == f%month
case (f_wom)
   on_offset = wd == f%weekday .and. (d - 1)/7 == f%week - 1
case (f_lwom)
   on_offset = wd == f%weekday .and. d + 7 > days_in_month(y, m)
case default
   on_offset = .false.
end select
end function on_offset

!> Rebalancing dates (day numbers) of the frequency freq anchored at the first on-offset date
!> at or after start, stepping by the frequency's multiple, within [lower, upper]
!> (pandas date_range, extended backwards before start as skfolio's _extended_date_range).
subroutine calendar_schedule(freq, start, lower, upper, dates, ok)
character(len=*), intent(in) :: freq
integer, intent(in) :: start, lower, upper
integer, allocatable, intent(out) :: dates(:)
logical, intent(out) :: ok
type(freq_spec) :: f
integer, allocatable :: anchors(:)
integer :: z, hi, i0, i, na
call parse_freq(freq, f, ok)
allocate (dates(0))
if (.not. ok) return
hi = max(upper, start + 400)
allocate (anchors(hi - lower + 1))
na = 0
do z = lower, hi
   if (on_offset(f, z)) then
      na = na + 1
      anchors(na) = z
   end if
end do
i0 = 0
do i = 1, na
   if (anchors(i) >= start) then
      i0 = i
      exit
   end if
end do
if (i0 == 0) return
i = i0 - f%n
do while (i >= 1)
   if (anchors(i) < lower) exit
   dates = [anchors(i), dates]
   i = i - f%n
end do
i = i0
do while (i <= na)
   if (anchors(i) > upper) exit
   if (anchors(i) >= lower) dates = [dates, anchors(i)]
   i = i + f%n
end do
end subroutine calendar_schedule

! ---------------------------------------------------------------------------------------
! WalkForward

!> Generate the train/test splits of n_samples observations. With freq set, index holds the
!> dates of the observations ('YYYY-MM-DD', increasing).
subroutine wf_split(self, n_samples, splits, index, stat, errmsg)
class(walk_forward), intent(in) :: self
integer, intent(in) :: n_samples
type(cv_split), allocatable, intent(out) :: splits(:)
character(len=*), intent(in), optional :: index(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: train_starts(:), test_starts(:), test_stops(:)
character(len=:), allocatable :: msg
integer :: ierr, k, n, ts, tr, i
if (present(stat)) stat = 0
allocate (splits(0))
call validate(self, n_samples, ierr, msg, index)
if (ierr /= 0) go to 900
if (.not. has_freq(self)) then
   ! _split_by_observation_count
   n = n_samples - self%train_size - self%purged_size
   k = n/self%test_size
   if (self%reduce_test .and. mod(n, self%test_size) /= 0) k = k + 1
   deallocate (splits)
   allocate (splits(k))
   do i = 1, k
      ts = self%train_size + self%purged_size + (i - 1)*self%test_size
      tr = ts - self%purged_size
      if (self%expand_train) then
         splits(i)%train = irange(1, tr)
      else
         splits(i)%train = irange(tr - self%train_size + 1, tr)
      end if
      splits(i)%test = irange(ts + 1, min(ts + self%test_size, n_samples))
   end do
   return
end if
call calendar_window_bounds(self, index(1:n_samples), train_starts, test_starts, test_stops, &
   ierr, msg)
if (ierr /= 0) go to 900
deallocate (splits)
allocate (splits(size(test_starts)))
do i = 1, size(test_starts)
   tr = train_starts(i)
   if (self%expand_train) tr = 0
   splits(i)%train = irange(tr + 1, test_starts(i) - self%purged_size)
   splits(i)%test = irange(test_starts(i) + 1, test_stops(i))
end do
return
900 call raise_error(ierr, msg, stat, errmsg)
end subroutine wf_split

!> Number of train/test splits without generating their indices.
integer function wf_get_n_splits(self, n_samples, index, stat, errmsg) result(n_splits)
class(walk_forward), intent(in) :: self
integer, intent(in) :: n_samples
character(len=*), intent(in), optional :: index(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
integer, allocatable :: train_starts(:), test_starts(:), test_stops(:)
character(len=:), allocatable :: msg
integer :: ierr, n
if (present(stat)) stat = 0
n_splits = 0
call validate(self, n_samples, ierr, msg, index)
if (ierr == 0) then
   if (.not. has_freq(self)) then
      n = n_samples - self%train_size - self%purged_size
      n_splits = n/self%test_size
      if (self%reduce_test .and. mod(n, self%test_size) /= 0) n_splits = n_splits + 1
      return
   end if
   call calendar_window_bounds(self, index(1:n_samples), train_starts, test_starts, &
      test_stops, ierr, msg)
   n_splits = size(test_starts)
end if
if (ierr /= 0) then
   n_splits = 0
   call raise_error(ierr, msg, stat, errmsg)
end if
end function wf_get_n_splits

logical function has_freq(self)
class(walk_forward), intent(in) :: self
has_freq = .false.
if (allocated(self%freq)) has_freq = len_trim(self%freq) > 0
end function has_freq

!> _validate_window_sizes and _validate_observation_count
subroutine validate(self, n_samples, ierr, msg, index)
class(walk_forward), intent(in) :: self
integer, intent(in) :: n_samples
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
character(len=*), intent(in), optional :: index(:)
integer :: total
ierr = skf_value_error
if (self%test_size < 1) then
   msg = 'test_size must be a positive integer (>= 1), got '//itoa(self%test_size)
   return
end if
if (.not. self%train_is_offset) then
   if (self%train_size < 1) then
      msg = 'train_size must be a positive integer (>= 1), got '//itoa(self%train_size)
      return
   end if
else if (.not. has_freq(self)) then
   msg = 'train_size must be an integer when freq is None, got '// &
      offset_repr(self%train_offset)
   return
end if
if (self%purged_size < 0) then
   msg = 'purged_size must be a non-negative integer (>= 0), got '//itoa(self%purged_size)
   return
end if
if (.not. has_freq(self)) then
   total = self%train_size + self%purged_size
   if (total >= n_samples) then
      msg = 'The sum of `train_size='//itoa(self%train_size)//'` and `purged_size='// &
         itoa(self%purged_size)//'` (total='//itoa(total)//') must be less than the '// &
         'number of observations='//itoa(n_samples)//'.'
      return
   end if
else
   if (.not. present(index)) then
      msg = 'X must be a DataFrame with an index of type DatetimeIndex'
      return
   end if
   if (size(index) < n_samples .or. n_samples < 1) then
      msg = 'X must be a DataFrame with an index of type DatetimeIndex'
      return
   end if
end if
ierr = 0
end subroutine validate

!> first position (0-based) with dates >= z (bfill) or last with dates <= z (ffill); -1 if none
integer function get_indexer(days, z, ffill) result(p)
integer, intent(in) :: days(:), z
logical, intent(in) :: ffill
integer :: lo, hi, mid, n
n = size(days)
! number of dates <= z (ffill) or < z (bfill) by bisection
lo = 0
hi = n
do while (lo < hi)
   mid = (lo + hi)/2
   if (days(mid + 1) < z .or. (ffill .and. days(mid + 1) == z)) then
      lo = mid + 1
   else
      hi = mid
   end if
end do
if (ffill) then
   p = lo - 1
else
   p = merge(lo, -1, lo < n)
end if
end function get_indexer

!> _calendar_window_bounds: 0-based train starts, test starts and (exclusive) test stops
subroutine calendar_window_bounds(self, index, train_starts, test_starts, test_stops, ierr, &
   msg)
class(walk_forward), intent(in) :: self
character(len=*), intent(in) :: index(:)
integer, allocatable, intent(out) :: train_starts(:), test_starts(:), test_stops(:)
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
integer, allocatable :: days(:), dates(:), period_idx(:), lookback_idx(:)
logical, allocatable :: nonempty(:), empty_train(:)
integer :: n, start, last_day, lower, anchor_end, i, n_periods, first_period, end_period, ts, k
logical :: ok
ierr = 0
allocate (train_starts(0), test_starts(0), test_stops(0))
n = size(index)
allocate (days(n))
do i = 1, n
   days(i) = days_from_iso(index(i))
end do
start = days(1)
last_day = days(n)
lower = start
anchor_end = last_day
if (self%has_freq_offset) then
   lower = min(start, add_offset(start, self%freq_offset, -1))
   anchor_end = max(last_day, add_offset(last_day, self%freq_offset, -1))
end if
call calendar_schedule(self%freq, start, lower, anchor_end, dates, ok)
if (.not. ok) then
   ierr = skf_not_implemented
   msg = "Unsupported frequency '"//trim(self%freq)//"'"
   return
end if
if (self%has_freq_offset) then
   do i = 1, size(dates)
      dates(i) = add_offset(dates(i), self%freq_offset)
   end do
   do i = 2, size(dates)
      if (dates(i) < dates(i - 1)) then
         ierr = skf_value_error
         msg = 'freq_offset must preserve the chronological order of dates generated by freq.'
         return
      end if
   end do
   dates = pack(dates, dates <= last_day)
end if
n_periods = size(dates)
allocate (period_idx(n_periods))
do i = 1, n_periods
   period_idx(i) = get_indexer(days, dates(i), self%previous)
end do
if (self%previous .and. self%has_freq_offset) where (period_idx == -1) period_idx = 0
ts = self%test_size
if (.not. self%train_is_offset) then
   first_period = self%train_size
else
   allocate (lookback_idx(n_periods))
   do i = 1, n_periods
      lookback_idx(i) = get_indexer(days, add_offset(dates(i), self%train_offset, -1), .true.)
   end do
   if (all(lookback_idx == -1)) return
   first_period = findloc(lookback_idx > -1, .true., dim=1) - 1
end if
end_period = merge(n_periods, n_periods - ts, self%reduce_test)
if (first_period >= end_period) return
! python slices [a:b:step] with 0-based period_idx(i + 1)
test_starts = [(period_idx(k + 1), k=first_period, end_period - 1, ts)]
test_stops = [(period_idx(k + 1), k=first_period + ts, n_periods - 1, ts)]
if (self%reduce_test) test_stops = [test_stops, n]
if (.not. self%train_is_offset) then
   train_starts = [(period_idx(k + 1), k=0, end_period - self%train_size - 1, ts)]
else
   train_starts = [(lookback_idx(k + 1), k=first_period, end_period - 1, ts)]
end if
nonempty = test_stops > test_starts
if (self%expand_train) then
   empty_train = test_starts <= self%purged_size
else
   empty_train = test_starts - train_starts <= self%purged_size
end if
empty_train = empty_train .and. nonempty
if (any(empty_train)) then
   k = findloc(empty_train, .true., dim=1)
   ierr = skf_value_error
   msg = 'The training window for the test starting '//iso_from_days(days(test_starts(k) + 1)) &
      //' 00:00:00 contains no observations (train_size='//train_repr(self)//", freq='"// &
      trim(self%freq)//"', expand_train="//py_bool(self%expand_train)//', purged_size='// &
      itoa(self%purged_size)//'). Increase train_size'
   if (self%purged_size > 0) msg = msg//', reduce purged_size'
   msg = msg//', or use freq=None if window sizes should count observations.'
   return
end if
if (.not. all(nonempty)) then
   train_starts = pack(train_starts, nonempty)
   test_starts = pack(test_starts, nonempty)
   test_stops = pack(test_stops, nonempty)
end if
end subroutine calendar_window_bounds

! ---------------------------------------------------------------------------------------
! helpers

pure function irange(a, b) result(r)
integer, intent(in) :: a, b
integer, allocatable :: r(:)
integer :: i
r = [(i, i=a, b)]
end function irange

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=24) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

function py_bool(b) result(s)
logical, intent(in) :: b
character(len=:), allocatable :: s
s = merge('True ', 'False', b)
s = trim(s)
end function py_bool

!> pandas repr of a DateOffset, e.g. <DateOffset: months=2>
function offset_repr(o) result(s)
type(date_offset), intent(in) :: o
character(len=:), allocatable :: s
character(len=:), allocatable :: parts
parts = ''
if (o%days /= 0) parts = parts//', days='//itoa(o%days)
if (o%months /= 0) parts = parts//', months='//itoa(o%months)
if (o%years /= 0) parts = parts//', years='//itoa(o%years)
if (len(parts) > 0) parts = parts(3:)
s = '<DateOffset: '//parts//'>'
end function offset_repr

function train_repr(self) result(s)
class(walk_forward), intent(in) :: self
character(len=:), allocatable :: s
if (self%train_is_offset) then
   s = offset_repr(self%train_offset)
else
   s = itoa(self%train_size)
end if
end function train_repr

end module skf_walk_forward
