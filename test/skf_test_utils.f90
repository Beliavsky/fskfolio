!> Helpers for the tests: reference values written by tools/make_reference.py (skfolio's
!> results, one "name n v1 ... vn" line per entry, matrices row by row) and comparisons.
module skf_test_utils
use skf_kinds, only: dp, is_nan
implicit none
private
public :: load_reference, ref, ref_matrix, has_ref, check, check_true, finish_tests, nfail

type :: ref_entry
   character(len=:), allocatable :: name
   real(kind=dp), allocatable :: values(:)
end type ref_entry

type(ref_entry), allocatable, save :: entries(:)
integer, save :: nfail = 0, npass = 0

contains

!> load test/reference.txt (or the given file); entries accumulate over calls
subroutine load_reference(filename)
character(len=*), intent(in), optional :: filename
character(len=:), allocatable :: fname, line
type(ref_entry), allocatable :: new(:)
integer :: unit, ios, n, nl, k, p
fname = 'test/reference.txt'
if (present(filename)) fname = filename
open (newunit=unit, file=fname, status='old', action='read')
nl = 0
do
   call get_line(unit, line, ios)
   if (ios /= 0) exit
   if (len_trim(line) > 0) nl = nl + 1
end do
rewind (unit)
allocate (new(nl))
k = 0
do
   call get_line(unit, line, ios)
   if (ios /= 0) exit
   if (len_trim(line) == 0) cycle
   k = k + 1
   line = adjustl(line)
   p = index(line, ' ')
   new(k)%name = line(1:p - 1)
   read (line(p:), *) n
   allocate (new(k)%values(n))
   if (n > 0) read (line(p:), *) n, new(k)%values
end do
close (unit)
if (allocated(entries)) then
   entries = [entries, new]
else
   call move_alloc(new, entries)
end if
end subroutine load_reference

subroutine get_line(unit, line, iostat)
use, intrinsic :: iso_fortran_env, only: iostat_eor
integer, intent(in) :: unit
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: iostat
character(len=8192) :: buf
integer :: nread
line = ''
do
   read (unit, '(a)', advance='no', iostat=iostat, size=nread) buf
   line = line//buf(1:nread)
   if (iostat /= 0) exit
end do
if (iostat == iostat_eor) iostat = 0
end subroutine get_line

logical function has_ref(name)
character(len=*), intent(in) :: name
integer :: k
has_ref = .false.
if (.not. allocated(entries)) return
do k = 1, size(entries)
   if (entries(k)%name == name) then
      has_ref = .true.
      return
   end if
end do
end function has_ref

!> reference values with the given name
function ref(name) result(v)
character(len=*), intent(in) :: name
real(kind=dp), allocatable :: v(:)
integer :: k
do k = 1, size(entries)
   if (entries(k)%name == name) then
      v = entries(k)%values
      return
   end if
end do
write (*, '(a)') 'reference value not found: '//name
error stop 2
end function ref

!> a reference matrix with ncol columns written row by row (numpy order)
function ref_matrix(name, ncol) result(a)
character(len=*), intent(in) :: name
integer, intent(in) :: ncol
real(kind=dp), allocatable :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = ref(name)
a = transpose(reshape(v, [ncol, size(v)/ncol]))
end function ref_matrix

!> compare actual with expected (default: the reference values of name):
!> |a - r| <= atol + rtol*|r|, NaN matching NaN
subroutine check(name, actual, atol, rtol, expected)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: actual(:)
real(kind=dp), intent(in), optional :: atol, rtol
real(kind=dp), intent(in), optional :: expected(:)
real(kind=dp), allocatable :: r(:)
real(kind=dp) :: at, rt, err, worst
integer :: i, iw
at = 1.0e-10_dp
rt = 1.0e-8_dp
if (present(atol)) at = atol
if (present(rtol)) rt = rtol
if (present(expected)) then
   r = expected
else
   r = ref(name)
end if
if (size(r) /= size(actual)) then
   write (*, '(a,i0,a,i0)') 'FAIL '//name//': size ', size(actual), ' expected ', size(r)
   nfail = nfail + 1
   return
end if
worst = 0.0_dp
iw = 0
do i = 1, size(r)
   if (is_nan(r(i)) .and. is_nan(actual(i))) cycle
   if (is_nan(r(i)) .or. is_nan(actual(i))) then
      err = huge(1.0_dp)
   else
      err = abs(actual(i) - r(i))/(at + rt*abs(r(i)))
   end if
   if (err > worst) then
      worst = err
      iw = i
   end if
end do
if (worst > 1.0_dp) then
   write (*, '(a,i0,2(a,es14.6))') 'FAIL '//name//' at ', iw, ': ', actual(iw), ' expected ', r(iw)
   nfail = nfail + 1
else
   npass = npass + 1
end if
end subroutine check

subroutine check_true(name, cond)
character(len=*), intent(in) :: name
logical, intent(in) :: cond
if (cond) then
   npass = npass + 1
else
   write (*, '(a)') 'FAIL '//name
   nfail = nfail + 1
end if
end subroutine check_true

!> print a summary and stop with a nonzero code on failure
subroutine finish_tests(label)
character(len=*), intent(in) :: label
write (*, '(a,": ",i0," passed, ",i0," failed")') label, npass, nfail
if (nfail > 0) error stop 1
end subroutine finish_tests

end module skf_test_utils
