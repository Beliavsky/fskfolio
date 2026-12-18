!> A small table type standing in for the pandas DataFrames of skfolio, and CSV input/output.
!>
!> A frame has row labels (dates such as 1990-01-02, which sort as strings), column labels
!> (asset names) and a matrix of values with one row per observation. Missing values are NaN.
!> Files whose names end in .gz are decompressed on reading.
module skf_io
use skf_kinds, only: dp, nan, is_nan, raise_error, skf_io_error, skf_value_error
use skf_gzip, only: gunzip_file
implicit none
private
public :: frame, label_len, read_csv, write_csv, parse_csv_text, frame_columns, frame_rows, &
   join_frames, write_matrix_csv, index_of

integer, parameter :: label_len = 32 !< length of row and column labels

!> a table: values(n_rows, n_cols) with row and column labels
type :: frame
   character(len=label_len), allocatable :: index(:)    !< row labels (dates)
   character(len=label_len), allocatable :: columns(:)  !< column labels (assets)
   real(kind=dp), allocatable :: values(:, :)
contains
   procedure :: n_rows => frame_n_rows
   procedure :: n_cols => frame_n_cols
end type frame

contains

integer function frame_n_rows(self)
class(frame), intent(in) :: self
frame_n_rows = 0
if (allocated(self%values)) frame_n_rows = size(self%values, 1)
end function frame_n_rows

integer function frame_n_cols(self)
class(frame), intent(in) :: self
frame_n_cols = 0
if (allocated(self%values)) frame_n_cols = size(self%values, 2)
end function frame_n_cols

!> position of name in labels, 0 if absent
pure integer function index_of(labels, name)
character(len=*), intent(in) :: labels(:), name
integer :: i
index_of = 0
do i = 1, size(labels)
   if (labels(i) == name) then
      index_of = i
      return
   end if
end do
end function index_of

!> the columns of f with the given positions
function frame_columns(f, cols) result(g)
type(frame), intent(in) :: f
integer, intent(in) :: cols(:)
type(frame) :: g
g%index = f%index
g%columns = f%columns(cols)
g%values = f%values(:, cols)
end function frame_columns

!> the rows of f with the given positions
function frame_rows(f, rows) result(g)
type(frame), intent(in) :: f
integer, intent(in) :: rows(:)
type(frame) :: g
g%index = f%index(rows)
g%columns = f%columns
g%values = f%values(rows, :)
end function frame_rows

!> fields of a line split at commas (double quotes around a field are removed)
subroutine split_line(line, fields, n)
character(len=*), intent(in) :: line
character(len=label_len), allocatable, intent(inout) :: fields(:)
integer, intent(out) :: n
integer :: i, start, l
l = len(line)
n = 1
do i = 1, l
   if (line(i:i) == ',') n = n + 1
end do
if (.not. allocated(fields)) allocate (fields(n))
if (size(fields) < n) then
   deallocate (fields)
   allocate (fields(n))
end if
start = 1
n = 0
do i = 1, l + 1
   if (i == l + 1) then
      n = n + 1
      fields(n) = unquote(line(start:l))
   else if (line(i:i) == ',') then
      n = n + 1
      fields(n) = unquote(line(start:i - 1))
      start = i + 1
   end if
end do
end subroutine split_line

function unquote(s) result(t)
character(len=*), intent(in) :: s
character(len=:), allocatable :: t
t = trim(adjustl(s))
if (len(t) >= 2) then
   if (t(1:1) == '"' .and. t(len(t):len(t)) == '"') t = t(2:len(t) - 1)
end if
end function unquote

!> parse CSV text (header line, then label,value,... lines) into a frame
subroutine parse_csv_text(text, f)
character(len=*), intent(in) :: text
type(frame), intent(out) :: f
integer, allocatable :: starts(:), ends(:)
character(len=label_len), allocatable :: fields(:)
integer :: nl, i, p, q, ncol, nf, j, r, ios
! locate the lines
nl = 0
p = 1
do while (p <= len(text))
   q = index(text(p:), achar(10))
   if (q == 0) then
      q = len(text) + 1
   else
      q = p + q - 1
   end if
   if (len_trim(text(p:q - 1)) > 0 .and. text(p:q - 1) /= achar(13)) nl = nl + 1
   p = q + 1
end do
allocate (starts(nl), ends(nl))
nl = 0
p = 1
do while (p <= len(text))
   q = index(text(p:), achar(10))
   if (q == 0) then
      q = len(text) + 1
   else
      q = p + q - 1
   end if
   if (len_trim(text(p:q - 1)) > 0 .and. text(p:q - 1) /= achar(13)) then
      nl = nl + 1
      starts(nl) = p
      ends(nl) = q - 1
      if (text(q - 1:q - 1) == achar(13)) ends(nl) = q - 2
   end if
   p = q + 1
end do
if (nl == 0) then
   allocate (f%index(0), f%columns(0), f%values(0, 0))
   return
end if
call split_line(text(starts(1):ends(1)), fields, nf)
ncol = nf - 1
f%columns = fields(2:nf)
allocate (f%index(nl - 1), f%values(nl - 1, ncol))
do r = 2, nl
   i = r - 1
   call split_line(text(starts(r):ends(r)), fields, nf)
   f%index(i) = fields(1)
   do j = 1, ncol
      f%values(i, j) = nan()
      if (j + 1 <= nf) then
         if (len_trim(fields(j + 1)) > 0) then
            read (fields(j + 1), *, iostat=ios) f%values(i, j)
            if (ios /= 0) f%values(i, j) = nan()
         end if
      end if
   end do
end do
end subroutine parse_csv_text

!> read a CSV file (gzip-compressed if its name ends in .gz) into a frame
subroutine read_csv(filename, f, stat)
character(len=*), intent(in) :: filename
type(frame), intent(out) :: f
integer, intent(out), optional :: stat
character(len=:), allocatable :: text
logical :: ok
integer :: unit, ios, sz, n
n = len_trim(filename)
if (n > 3) then
   if (filename(n - 2:n) == '.gz') then
      call gunzip_file(trim(filename), text, ok)
      if (.not. ok) then
         call raise_error(skf_io_error, 'cannot read '//trim(filename), stat)
         return
      end if
      call parse_csv_text(text, f)
      if (present(stat)) stat = 0
      return
   end if
end if
open (newunit=unit, file=trim(filename), access='stream', form='unformatted', status='old', &
   action='read', iostat=ios)
if (ios /= 0) then
   call raise_error(skf_io_error, 'cannot open '//trim(filename), stat)
   return
end if
inquire (unit=unit, size=sz)
allocate (character(len=max(sz, 0)) :: text)
if (sz > 0) read (unit, iostat=ios) text
close (unit)
call parse_csv_text(text, f)
if (present(stat)) stat = 0
end subroutine read_csv

!> write a frame as CSV, with index_name as the first header field
subroutine write_csv(filename, f, index_name)
character(len=*), intent(in) :: filename
type(frame), intent(in) :: f
character(len=*), intent(in), optional :: index_name
integer :: unit, i, j
character(len=:), allocatable :: iname
iname = ''
if (present(index_name)) iname = index_name
open (newunit=unit, file=filename, status='replace', action='write')
write (unit, '(a)', advance='no') iname
do j = 1, size(f%columns)
   write (unit, '(a)', advance='no') ','//trim(f%columns(j))
end do
write (unit, *)
do i = 1, size(f%index)
   write (unit, '(a)', advance='no') trim(f%index(i))
   do j = 1, size(f%columns)
      if (is_nan(f%values(i, j))) then
         write (unit, '(a)', advance='no') ','
      else
         write (unit, '(a,es24.16e3)', advance='no') ',', f%values(i, j)
      end if
   end do
   write (unit, *)
end do
close (unit)
end subroutine write_csv

!> write a matrix as CSV with optional column names
subroutine write_matrix_csv(filename, a, names)
character(len=*), intent(in) :: filename
real(kind=dp), intent(in) :: a(:, :)
character(len=*), intent(in), optional :: names(:)
integer :: unit, i, j
open (newunit=unit, file=filename, status='replace', action='write')
if (present(names)) then
   do j = 1, size(names)
      if (j > 1) write (unit, '(a)', advance='no') ','
      write (unit, '(a)', advance='no') trim(names(j))
   end do
   write (unit, *)
end if
do i = 1, size(a, 1)
   do j = 1, size(a, 2)
      if (j > 1) write (unit, '(a)', advance='no') ','
      write (unit, '(es24.16e3)', advance='no') a(i, j)
   end do
   write (unit, *)
end do
close (unit)
end subroutine write_matrix_csv

!> join two frames on their (sorted) row labels: how = 'outer', 'inner', 'left' or 'right'.
!> The columns of a come first. Missing entries are NaN.
function join_frames(a, b, how) result(c)
type(frame), intent(in) :: a, b
character(len=*), intent(in) :: how
type(frame) :: c
character(len=label_len), allocatable :: idx(:)
integer, allocatable :: ia(:), ib(:)
integer :: i, j, k, na, nb, n
na = size(a%index)
nb = size(b%index)
allocate (idx(na + nb), ia(na + nb), ib(na + nb))
n = 0
i = 1
j = 1
do while (i <= na .or. j <= nb)
   if (j > nb) then
      call take_a()
   else if (i > na) then
      call take_b()
   else if (a%index(i) == b%index(j)) then
      n = n + 1
      idx(n) = a%index(i)
      ia(n) = i
      ib(n) = j
      i = i + 1
      j = j + 1
   else if (a%index(i) < b%index(j)) then
      call take_a()
   else
      call take_b()
   end if
end do
c%index = idx(1:n)
c%columns = [a%columns, b%columns]
allocate (c%values(n, size(a%columns) + size(b%columns)))
c%values = nan()
do k = 1, n
   i = ia(k)
   j = ib(k)
   if (i > 0) c%values(k, 1:size(a%columns)) = a%values(i, :)
   if (j > 0) c%values(k, size(a%columns) + 1:) = b%values(j, :)
end do
contains
subroutine take_a()
if (how == 'outer' .or. how == 'left') then
   n = n + 1
   idx(n) = a%index(i)
   ia(n) = i
   ib(n) = 0
end if
i = i + 1
end subroutine take_a
subroutine take_b()
if (how == 'outer' .or. how == 'right') then
   n = n + 1
   idx(n) = b%index(j)
   ia(n) = 0
   ib(n) = j
end if
j = j + 1
end subroutine take_b
end function join_frames

end module skf_io
