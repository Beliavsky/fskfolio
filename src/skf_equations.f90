!> Translation of skfolio/utils/equations.py: conversion of linear constraint strings such as
!> "AAPL >= 0.1*MSFT + 2*JPM", "Equity <= 0.5" or "3*SPX + 5*SX5E == 2*TLT + 3" into the
!> matrices of the equality A x == b and inequality A x <= b, with asset groups and, optionally,
!> factor exposure constraints (loading matrix and factor groups).
!>
!> Groups are a character matrix groups(n_groups, n_assets) as in skfolio: every label of every
!> row names the set of assets (columns) where it appears. To use asset names in equations, put
!> them in a row of groups (as skfolio's optimizers do by stacking the asset names on top of the
!> user groups). Labels and equations are compared after removing trailing blanks.
!>
!> skfolio's exceptions are reported through stat codes: ValueError (skf_value_error),
!> EquationToMatrixError, GroupNotFoundError, FactorNotFoundError and DuplicateGroupsError
!> (the eq_*_error codes of this module). A missing group gives a warning (skf_warn) unless
!> raise_if_group_missing is true, as in skfolio.
module skf_equations
use skf_kinds, only: dp, raise_error, skf_warn, skf_value_error, pos_inf, nan
implicit none
private
public :: equations_to_matrix, group_cardinalities_to_matrix, string_to_equation, &
   split_equation_string, matching_array, matching_array_with_factors, &
   eq_equation_to_matrix_error, eq_group_not_found_error, eq_factor_not_found_error, &
   eq_duplicate_groups_error, eq_token

integer, parameter :: eq_equation_to_matrix_error = 21 !< EquationToMatrixError
integer, parameter :: eq_group_not_found_error = 22    !< GroupNotFoundError
integer, parameter :: eq_factor_not_found_error = 23   !< FactorNotFoundError
integer, parameter :: eq_duplicate_groups_error = 24   !< DuplicateGroupsError

!> a token of an equation string (name, number or operator)
type :: eq_token
   character(len=:), allocatable :: s
end type eq_token

!> a label and the (1-based, sorted, unique) columns where it appears
type :: label_entry
   character(len=:), allocatable :: name
   integer, allocatable :: cols(:)
end type label_entry

!> precomputed equation parsing data (_EquationContext)
type :: eq_context
   integer :: n_assets = 0
   type(label_entry), allocatable :: group_indices(:)
   type(label_entry), allocatable :: factor_indices(:)
   type(eq_token), allocatable :: names(:)
   logical :: has_loading = .false.
   real(kind=dp), allocatable :: loading_matrix(:, :)
end type eq_context

character(len=*), parameter :: comparison_list = "['>=', '<=', '==', '=']"
character(len=*), parameter :: operator_chars = '+-*<=>'

contains

!> Convert a list of linear equations into the left and right matrices of the inequality
!> A <= B and equality A == B (skfolio's equations_to_matrix).
!>
!> groups(n_groups, n_assets): asset groups; equations(n_equations): the equations, e.g.
!> "Equity <= 3 * Bond", "US >= 1.5", "3*SPX + 5*SX5E == 2*TLT + 3".
!> sum_to_one: all elements in a group sum to one (Black-Litterman views).
!> names: group and equation names used in error messages (default 'groups', 'equations').
!> loading_matrix(n_assets, n_factors) and factor_groups(n_factor_groups, n_factors): factor
!> names and families usable in equations for factor exposure constraints.
!> Outputs: left_equality(n_eq, n_assets), right_equality(n_eq),
!> left_inequality(n_ineq, n_assets), right_inequality(n_ineq).
subroutine equations_to_matrix(groups, equations, left_equality, right_equality, &
   left_inequality, right_inequality, sum_to_one, raise_if_group_missing, names, &
   loading_matrix, factor_groups, stat, errmsg)
character(len=*), intent(in) :: groups(:, :)
character(len=*), intent(in) :: equations(:)
real(kind=dp), allocatable, intent(out) :: left_equality(:, :), right_equality(:)
real(kind=dp), allocatable, intent(out) :: left_inequality(:, :), right_inequality(:)
logical, intent(in), optional :: sum_to_one, raise_if_group_missing
character(len=*), intent(in), optional :: names(2)
real(kind=dp), intent(in), optional :: loading_matrix(:, :)
character(len=*), intent(in), optional :: factor_groups(:, :)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
logical :: s1, raise_missing, is_ineq
character(len=:), allocatable :: gname, msg
type(eq_context) :: ctx
real(kind=dp), allocatable :: left(:), a_eq(:, :), a_ineq(:, :), b_eq(:), b_ineq(:)
real(kind=dp) :: right
integer :: ierr, n_assets, k, neq, nineq
if (present(stat)) stat = 0
s1 = .false.
if (present(sum_to_one)) s1 = sum_to_one
raise_missing = .false.
if (present(raise_if_group_missing)) raise_missing = raise_if_group_missing
gname = 'groups'
if (present(names)) gname = trim(names(1))
n_assets = size(groups, 2)
allocate (left_equality(0, n_assets), right_equality(0), left_inequality(0, n_assets), &
   right_inequality(0))
call validate_groups(groups, gname, ierr, msg)
if (ierr /= 0) go to 900
if (present(loading_matrix)) then
   if (size(loading_matrix, 1) /= n_assets) then
      ierr = skf_value_error
      msg = '`loading_matrix` must have '//itoa(n_assets)//' rows (n_assets), got ' &
         //itoa(size(loading_matrix, 1))
      go to 900
   end if
end if
if (present(factor_groups)) then
   call validate_factor_groups(factor_groups, 'factor_groups', ierr, msg)
   if (ierr /= 0) go to 900
   if (.not. present(loading_matrix)) then
      ierr = skf_value_error
      msg = '`loading_matrix` must be provided when `factor_groups` is provided'
      go to 900
   end if
   if (size(factor_groups, 2) /= size(loading_matrix, 2)) then
      ierr = skf_value_error
      msg = '`factor_groups` columns ('//itoa(size(factor_groups, 2))// &
         ') must match `loading_matrix` columns ('//itoa(size(loading_matrix, 2))//')'
      go to 900
   end if
end if
call build_equation_context(groups, ctx, ierr, msg, loading_matrix, factor_groups)
if (ierr /= 0) go to 900
allocate (a_eq(n_assets, size(equations)), a_ineq(n_assets, size(equations)), &
   b_eq(size(equations)), b_ineq(size(equations)))
neq = 0
nineq = 0
do k = 1, size(equations)
   call parse_equation(ctx, trim(equations(k)), s1, left, right, is_ineq, ierr, msg)
   if (ierr == eq_group_not_found_error .and. .not. raise_missing) then
      call skf_warn(msg)
      cycle
   end if
   if (ierr /= 0) go to 900
   if (is_ineq) then
      nineq = nineq + 1
      a_ineq(:, nineq) = left
      b_ineq(nineq) = right
   else
      neq = neq + 1
      a_eq(:, neq) = left
      b_eq(neq) = right
   end if
end do
left_equality = transpose(a_eq(:, 1:neq))
right_equality = b_eq(1:neq)
left_inequality = transpose(a_ineq(:, 1:nineq))
right_inequality = b_ineq(1:nineq)
return
900 call raise_error(ierr, msg, stat, errmsg)
end subroutine equations_to_matrix

!> Convert group cardinality constraints into an inequality matrix
!> (skfolio's group_cardinalities_to_matrix). The dict {group: cardinality} is given as the
!> arrays group_names(:) and cardinalities(:).
subroutine group_cardinalities_to_matrix(groups, group_names, cardinalities, &
   left_inequality, right_inequality, raise_if_group_missing, stat, errmsg)
character(len=*), intent(in) :: groups(:, :)
character(len=*), intent(in) :: group_names(:)
integer, intent(in) :: cardinalities(:)
real(kind=dp), allocatable, intent(out) :: left_inequality(:, :), right_inequality(:)
logical, intent(in), optional :: raise_if_group_missing
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(label_entry), allocatable :: indices(:)
real(kind=dp), allocatable :: a(:, :), b(:), arr(:)
character(len=:), allocatable :: msg
logical :: raise_missing
integer :: ierr, n_assets, k, n
if (present(stat)) stat = 0
raise_missing = .false.
if (present(raise_if_group_missing)) raise_missing = raise_if_group_missing
n_assets = size(groups, 2)
allocate (left_inequality(0, n_assets), right_inequality(0))
if (size(cardinalities) /= size(group_names)) then
   call raise_error(skf_value_error, &
      '`group_names` and `cardinalities` must have the same size', stat, errmsg)
   return
end if
call validate_groups(groups, 'group', ierr, msg)
if (ierr /= 0) then
   call raise_error(ierr, msg, stat, errmsg)
   return
end if
call build_column_indices(groups, indices)
allocate (a(n_assets, size(group_names)), b(size(group_names)))
n = 0
do k = 1, size(group_names)
   call matching_array_from_indices(indices, trim(group_names(k)), n_assets, .false., arr, &
      ierr, msg)
   if (ierr /= 0) then
      if (raise_missing) then
         call raise_error(ierr, msg, stat, errmsg)
         return
      end if
      call skf_warn(msg)
      cycle
   end if
   n = n + 1
   a(:, n) = arr
   b(n) = cardinalities(k)
end do
left_inequality = transpose(a(:, 1:n))
right_inequality = b(1:n)
end subroutine group_cardinalities_to_matrix

!> Convert one equation string into the left vector, the right scalar and the constraint
!> type (inequality or equality) (skfolio's _string_to_equation).
subroutine string_to_equation(groups, string, sum_to_one, left, right, is_inequality, &
   loading_matrix, factor_groups, stat, errmsg)
character(len=*), intent(in) :: groups(:, :)
character(len=*), intent(in) :: string
logical, intent(in) :: sum_to_one
real(kind=dp), allocatable, intent(out) :: left(:)
real(kind=dp), intent(out) :: right
logical, intent(out) :: is_inequality
real(kind=dp), intent(in), optional :: loading_matrix(:, :)
character(len=*), intent(in), optional :: factor_groups(:, :)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(eq_context) :: ctx
character(len=:), allocatable :: msg
integer :: ierr
if (present(stat)) stat = 0
right = 0.0_dp
is_inequality = .false.
call build_equation_context(groups, ctx, ierr, msg, loading_matrix, factor_groups)
if (ierr == 0) call parse_equation(ctx, trim(string), sum_to_one, left, right, &
   is_inequality, ierr, msg)
if (ierr /= 0) call raise_error(ierr, msg, stat, errmsg)
end subroutine string_to_equation

!> Split an equation string into names, numbers and operators, matching the given names
!> (labels) exactly (skfolio's _split_equation_string). Exactly one comparison operator is
!> required.
subroutine split_equation_string(string, tokens, names, stat, errmsg)
character(len=*), intent(in) :: string
type(eq_token), allocatable, intent(out) :: tokens(:)
character(len=*), intent(in), optional :: names(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(eq_token), allocatable :: nm(:)
character(len=:), allocatable :: msg
integer :: ierr, k
if (present(stat)) stat = 0
allocate (nm(0))
if (present(names)) then
   do k = 1, size(names)
      if (len_trim(names(k)) > 0) nm = [nm, eq_token(trim(names(k)))]
   end do
end if
call split_tokens(trim(string), nm, tokens, ierr, msg)
if (ierr /= 0) call raise_error(ierr, msg, stat, errmsg)
end subroutine split_equation_string

!> Selector array of the columns of values(n_rows, n_assets) matching a label: one (or
!> 1/count when sum_to_one) for the matching columns, zero elsewhere (skfolio's
!> _matching_array).
subroutine matching_array(values, key, sum_to_one, arr, stat, errmsg)
character(len=*), intent(in) :: values(:, :)
character(len=*), intent(in) :: key
logical, intent(in) :: sum_to_one
real(kind=dp), allocatable, intent(out) :: arr(:)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(label_entry), allocatable :: indices(:)
character(len=:), allocatable :: msg
integer :: ierr
if (present(stat)) stat = 0
call build_column_indices(values, indices)
call matching_array_from_indices(indices, trim(key), size(values, 2), sum_to_one, arr, &
   ierr, msg)
if (ierr /= 0) call raise_error(ierr, msg, stat, errmsg)
end subroutine matching_array

!> Asset selector array of a group, or the factor loading vector (sum of the loading columns)
!> of a factor name or family (skfolio's _matching_array_with_factors).
subroutine matching_array_with_factors(groups, key, sum_to_one, arr, loading_matrix, &
   factor_groups, stat, errmsg)
character(len=*), intent(in) :: groups(:, :)
character(len=*), intent(in) :: key
logical, intent(in) :: sum_to_one
real(kind=dp), allocatable, intent(out) :: arr(:)
real(kind=dp), intent(in), optional :: loading_matrix(:, :)
character(len=*), intent(in), optional :: factor_groups(:, :)
integer, intent(out), optional :: stat
character(len=:), allocatable, intent(out), optional :: errmsg
type(eq_context) :: ctx
character(len=:), allocatable :: msg
integer :: ierr
if (present(stat)) stat = 0
call build_equation_context(groups, ctx, ierr, msg, loading_matrix, factor_groups)
if (ierr == 0) call matching_array_from_context(ctx, trim(key), sum_to_one, arr, ierr, msg)
if (ierr /= 0) call raise_error(ierr, msg, stat, errmsg)
end subroutine matching_array_with_factors

! ---------------------------------------------------------------------------------------
! validation

!> labels must not appear in two levels (rows) of groups (_validate_groups)
subroutine validate_groups(groups, name, ierr, msg)
character(len=*), intent(in) :: groups(:, :)
character(len=*), intent(in) :: name
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
integer :: i, j, c
ierr = 0
do i = 1, size(groups, 1) - 1
   do c = 1, size(groups, 2)
      if (any(groups(i, 1:c - 1) == groups(i, c))) cycle
      do j = i + 1, size(groups, 1)
         if (any(groups(j, :) == groups(i, c))) then
            ierr = eq_duplicate_groups_error
            msg = "'"//trim(groups(i, c))//"' appear in two levels: "// &
               py_list(groups(i, :))//' and '//py_list(groups(j, :))//'. '//name// &
               ' must be in only one level.'
            return
         end if
      end do
   end do
end do
end subroutine validate_groups

!> factor names (first row) must be unique and families (second row) consistent; with more
!> than two rows, validated as groups (_validate_factor_groups)
subroutine validate_factor_groups(factor_groups, name, ierr, msg)
character(len=*), intent(in) :: factor_groups(:, :)
character(len=*), intent(in) :: name
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
ierr = 0
if (size(factor_groups, 1) > 2) then
   call validate_groups(factor_groups, name, ierr, msg)
else if (size(factor_groups, 1) == 2) then
   call validate_factor_names_and_families(factor_groups(1, :), name, ierr, msg, &
      factor_groups(2, :))
else if (size(factor_groups, 1) == 1) then
   call validate_factor_names_and_families(factor_groups(1, :), name, ierr, msg)
end if
end subroutine validate_factor_groups

!> _validate_factor_names_and_families
subroutine validate_factor_names_and_families(factor_names, name, ierr, msg, factor_families)
character(len=*), intent(in) :: factor_names(:)
character(len=*), intent(in) :: name
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
character(len=*), intent(in), optional :: factor_families(:)
character(len=max(1, len(factor_names))), allocatable :: labels(:)
integer :: i, k
integer, allocatable :: family_idx(:)
ierr = 0
do i = 2, size(factor_names)
   if (any(factor_names(1:i - 1) == factor_names(i))) then
      ierr = eq_duplicate_groups_error
      msg = 'Factor names in `'//name//'` must be unique.'
      return
   end if
end do
if (.not. present(factor_families)) return
if (size(factor_families) /= size(factor_names)) then
   ierr = skf_value_error
   msg = '`factor_families` shape ('//itoa(size(factor_families))//',) must match '// &
      '`factor_names` shape ('//itoa(size(factor_names))//',).'
   return
end if
! labels in both names and families, sorted as np.intersect1d
allocate (labels(0))
do i = 1, size(factor_names)
   if (any(factor_families == factor_names(i))) labels = [labels, factor_names(i)]
end do
call sort_strings(labels)
do k = 1, size(labels)
   family_idx = pack([(i, i=1, size(factor_families))], factor_families == labels(k))
   if (size(family_idx) == 1) then
      if (factor_names(family_idx(1)) == labels(k)) cycle
   end if
   ierr = eq_duplicate_groups_error
   msg = "Factor name '"//trim(labels(k))//"' in `"//name// &
      "` is also used as a family name, but the family contains "// &
      py_list(factor_names(family_idx))//'. A factor name can match its family name '// &
      'only when the family contains that factor alone.'
   return
end do
end subroutine validate_factor_names_and_families

! ---------------------------------------------------------------------------------------
! context

!> map each label to the columns where it appears, in order of first appearance
!> (_build_column_indices)
subroutine build_column_indices(values, indices)
character(len=*), intent(in) :: values(:, :)
type(label_entry), allocatable, intent(out) :: indices(:)
type(label_entry), allocatable :: tmp(:)
logical, allocatable :: mask(:)
integer :: i, c, n, k
allocate (tmp(size(values)))
n = 0
do i = 1, size(values, 1)
   do c = 1, size(values, 2)
      if (find_label(tmp(1:n), trim(values(i, c))) > 0) cycle
      n = n + 1
      tmp(n)%name = trim(values(i, c))
      mask = any(values == values(i, c), dim=1)
      tmp(n)%cols = pack([(k, k=1, size(values, 2))], mask)
   end do
end do
indices = tmp(1:n)
end subroutine build_column_indices

!> position of key in the entries, 0 if absent
integer function find_label(entries, key) result(pos)
type(label_entry), intent(in) :: entries(:)
character(len=*), intent(in) :: key
integer :: k
pos = 0
do k = 1, size(entries)
   if (entries(k)%name == key .and. len(entries(k)%name) == len(key)) then
      pos = k
      return
   end if
end do
end function find_label

!> _build_equation_context
subroutine build_equation_context(groups, ctx, ierr, msg, loading_matrix, factor_groups)
character(len=*), intent(in) :: groups(:, :)
type(eq_context), intent(out) :: ctx
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
real(kind=dp), intent(in), optional :: loading_matrix(:, :)
character(len=*), intent(in), optional :: factor_groups(:, :)
type(eq_token), allocatable :: collisions(:)
integer :: k
ierr = 0
ctx%n_assets = size(groups, 2)
call build_column_indices(groups, ctx%group_indices)
if (present(factor_groups)) then
   call build_column_indices(factor_groups, ctx%factor_indices)
else
   allocate (ctx%factor_indices(0))
end if
allocate (collisions(0))
do k = 1, size(ctx%group_indices)
   if (find_label(ctx%factor_indices, ctx%group_indices(k)%name) > 0) &
      collisions = [collisions, eq_token(ctx%group_indices(k)%name)]
end do
if (size(collisions) > 0) then
   call sort_tokens(collisions)
   ierr = eq_duplicate_groups_error
   msg = "'"//collisions(1)%s//"' exists in both groups and factor_groups. Names must be "// &
      'unique across groups and factor_groups.'
   return
end if
allocate (ctx%names(0))
do k = 1, size(ctx%group_indices)
   if (len(ctx%group_indices(k)%name) > 0) ctx%names = [ctx%names, &
      eq_token(ctx%group_indices(k)%name)]
end do
do k = 1, size(ctx%factor_indices)
   if (len(ctx%factor_indices(k)%name) > 0) ctx%names = [ctx%names, &
      eq_token(ctx%factor_indices(k)%name)]
end do
ctx%has_loading = present(loading_matrix)
if (ctx%has_loading) ctx%loading_matrix = loading_matrix
end subroutine build_equation_context

!> selector array from precomputed column indices (_matching_array_from_indices)
subroutine matching_array_from_indices(indices, key, n_assets, sum_to_one, arr, ierr, msg)
type(label_entry), intent(in) :: indices(:)
character(len=*), intent(in) :: key
integer, intent(in) :: n_assets
logical, intent(in) :: sum_to_one
real(kind=dp), allocatable, intent(out) :: arr(:)
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
integer :: pos
ierr = 0
allocate (arr(n_assets))
arr = 0.0_dp
pos = find_label(indices, key)
if (pos == 0) then
   ierr = eq_group_not_found_error
   msg = "Unable to find '"//key//"' in groups"
   return
end if
if (sum_to_one) then
   arr(indices(pos)%cols) = 1.0_dp/size(indices(pos)%cols)
else
   arr(indices(pos)%cols) = 1.0_dp
end if
end subroutine matching_array_from_indices

!> match key in groups or factor groups (_matching_array_from_context)
subroutine matching_array_from_context(ctx, key, sum_to_one, arr, ierr, msg)
type(eq_context), intent(in) :: ctx
character(len=*), intent(in) :: key
logical, intent(in) :: sum_to_one
real(kind=dp), allocatable, intent(out) :: arr(:)
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
integer :: pos
ierr = 0
if (find_label(ctx%group_indices, key) > 0) then
   call matching_array_from_indices(ctx%group_indices, key, ctx%n_assets, sum_to_one, arr, &
      ierr, msg)
   return
end if
pos = find_label(ctx%factor_indices, key)
if (pos > 0) then
   if (.not. ctx%has_loading) then
      ierr = eq_factor_not_found_error
      msg = "Factor '"//key//"' found in factor_groups but loading_matrix is None."
      return
   end if
   arr = sum(ctx%loading_matrix(:, ctx%factor_indices(pos)%cols), dim=2)
   return
end if
ierr = eq_group_not_found_error
msg = "Unable to find '"//key//"' in groups or factor_groups"
end subroutine matching_array_from_context

logical function is_known(ctx, key)
type(eq_context), intent(in) :: ctx
character(len=*), intent(in) :: key
is_known = find_label(ctx%group_indices, key) > 0 .or. find_label(ctx%factor_indices, key) > 0
end function is_known

! ---------------------------------------------------------------------------------------
! tokenizer

logical function is_space(c)
character, intent(in) :: c
is_space = c == ' ' .or. c == achar(9) .or. c == achar(10) .or. c == achar(11) .or. &
   c == achar(12) .or. c == achar(13)
end function is_space

logical function is_digit(c)
character, intent(in) :: c
is_digit = c >= '0' .and. c <= '9'
end function is_digit

!> True when a name or number can end before position p (1-based) (_is_token_boundary)
logical function is_token_boundary(string, p)
character(len=*), intent(in) :: string
integer, intent(in) :: p
if (p > len(string)) then
   is_token_boundary = .true.
else
   is_token_boundary = is_space(string(p:p)) .or. index(operator_chars, string(p:p)) > 0
end if
end function is_token_boundary

!> longest known name starting at p; 0 if none or not followed by a token boundary
!> (_match_name, the trie lookup)
integer function match_name(string, p, names) result(last)
character(len=*), intent(in) :: string
integer, intent(in) :: p
type(eq_token), intent(in) :: names(:)
integer :: k, l, best
best = 0
do k = 1, size(names)
   l = len(names(k)%s)
   if (l <= best .or. p + l - 1 > len(string)) cycle
   if (string(p:p + l - 1) == names(k)%s) best = l
end do
last = 0
if (best > 0) then
   if (is_token_boundary(string, p + best)) last = p + best - 1
end if
end function match_name

!> end of the number (_NUMBER_PATTERN) starting at p, 0 if no match
integer function match_number(string, p) result(last)
character(len=*), intent(in) :: string
integer, intent(in) :: p
integer :: i, n, j
n = len(string)
i = p
last = 0
if (is_digit(string(i:i))) then
   do while (i <= n)
      if (.not. is_digit(string(i:i))) exit
      i = i + 1
   end do
   if (i <= n) then
      if (string(i:i) == '.') then
         i = i + 1
         do while (i <= n)
            if (.not. is_digit(string(i:i))) exit
            i = i + 1
         end do
      end if
   end if
else if (string(i:i) == '.' .and. i < n) then
   if (.not. is_digit(string(i + 1:i + 1))) return
   i = i + 1
   do while (i <= n)
      if (.not. is_digit(string(i:i))) exit
      i = i + 1
   end do
else
   return
end if
last = i - 1
! optional exponent
if (i <= n) then
   if (string(i:i) == 'e' .or. string(i:i) == 'E') then
      j = i + 1
      if (j <= n) then
         if (string(j:j) == '+' .or. string(j:j) == '-') j = j + 1
      end if
      if (j <= n) then
         if (is_digit(string(j:j))) then
            do while (j <= n)
               if (.not. is_digit(string(j:j))) exit
               j = j + 1
            end do
            last = j - 1
         end if
      end if
   end if
end if
end function match_number

!> _tokenize_equation_string
subroutine tokenize(string, names, tokens, ierr, msg)
character(len=*), intent(in) :: string
type(eq_token), intent(in) :: names(:)
type(eq_token), allocatable, intent(out) :: tokens(:)
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
integer :: i, n, last
character :: c
ierr = 0
allocate (tokens(0))
n = len(string)
i = 1
do while (i <= n)
   c = string(i:i)
   if (is_space(c)) then
      i = i + 1
      cycle
   end if
   last = match_name(string, i, names)
   if (last > 0) then
      tokens = [tokens, eq_token(string(i:last))]
      i = last + 1
      cycle
   end if
   if (c == '<' .or. c == '>') then
      if (i < n) then
         if (string(i + 1:i + 1) == '=') then
            tokens = [tokens, eq_token(c//'=')]
            i = i + 2
            cycle
         end if
      end if
      ierr = eq_equation_to_matrix_error
      msg = c//' is an invalid comparison operator. Valid comparison operators are: '// &
         comparison_list
      return
   end if
   if (c == '=') then
      if (i < n) then
         if (string(i + 1:i + 1) == '=') then
            tokens = [tokens, eq_token('==')]
            i = i + 2
            cycle
         end if
      end if
      tokens = [tokens, eq_token('=')]
      i = i + 1
      cycle
   end if
   if (c == '+' .or. c == '-' .or. c == '*') then
      tokens = [tokens, eq_token(c)]
      i = i + 1
      cycle
   end if
   last = match_number(string, i)
   if (last > 0) then
      if (is_token_boundary(string, last + 1)) then
         tokens = [tokens, eq_token(string(i:last))]
         i = last + 1
         cycle
      end if
   end if
   ! unknown token until the next whitespace or operator
   last = i
   do while (last <= n)
      if (is_token_boundary(string, last)) exit
      last = last + 1
   end do
   tokens = [tokens, eq_token(string(i:last - 1))]
   i = last
end do
end subroutine tokenize

logical function is_comparison(s)
character(len=*), intent(in) :: s
is_comparison = s == '==' .or. s == '=' .or. s == '>=' .or. s == '<='
end function is_comparison

logical function is_operator(s)
character(len=*), intent(in) :: s
is_operator = is_comparison(s) .or. s == '+' .or. s == '-' .or. s == '*'
end function is_operator

!> _split_equation_string
subroutine split_tokens(string, names, tokens, ierr, msg)
character(len=*), intent(in) :: string
type(eq_token), intent(in) :: names(:)
type(eq_token), allocatable, intent(out) :: tokens(:)
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
integer :: k, nc
call tokenize(string, names, tokens, ierr, msg)
if (ierr /= 0) return
nc = 0
do k = 1, size(tokens)
   if (is_comparison(tokens(k)%s)) nc = nc + 1
end do
if (nc == 0) then
   ierr = eq_equation_to_matrix_error
   msg = 'The string must contain a comparison operator: '//comparison_list
else if (nc > 1) then
   ierr = eq_equation_to_matrix_error
   msg = 'The string must contain only one comparison operator, found '//itoa(nc)//'.'
end if
end subroutine split_tokens

!> float(string) with Python's syntax (digits with underscores, decimal point, exponent,
!> inf, infinity, nan), otherwise GroupNotFoundError (_string_to_number)
subroutine string_to_number(string, err_msg, x, ierr, msg)
character(len=*), intent(in) :: string, err_msg
real(kind=dp), intent(out) :: x
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
character(len=:), allocatable :: s, low
integer :: ios
logical :: neg
ierr = 0
x = 0.0_dp
s = trim(adjustl(string))
neg = .false.
if (len(s) > 0) then
   if (s(1:1) == '+' .or. s(1:1) == '-') then
      neg = s(1:1) == '-'
      s = s(2:)
   end if
end if
low = lower(s)
if (low == 'inf' .or. low == 'infinity') then
   x = pos_inf()
else if (low == 'nan') then
   x = nan()
else if (py_decimal(s)) then
   s = remove_underscores(s)
   read (s, *, iostat=ios) x
   if (ios /= 0) ierr = 1
else
   ierr = 1
end if
if (ierr /= 0) then
   ierr = eq_group_not_found_error
   msg = err_msg//": the group or factor '"//string//"' is missing"
   return
end if
if (neg) x = -x
end subroutine string_to_number

!> digitpart ["." [digitpart]] | "." digitpart, then optional exponent; digitpart allows
!> single underscores between digits
logical function py_decimal(s)
character(len=*), intent(in) :: s
integer :: i, n
logical :: int_part, frac_part
n = len(s)
i = 1
py_decimal = .false.
call digitpart(i, int_part)
if (i == 0) return
frac_part = .false.
if (i <= n) then
   if (s(i:i) == '.') then
      i = i + 1
      call digitpart(i, frac_part)
      if (i == 0) return
   end if
end if
if (.not. (int_part .or. frac_part)) return
if (i <= n) then
   if (s(i:i) /= 'e' .and. s(i:i) /= 'E') return
   i = i + 1
   if (i <= n) then
      if (s(i:i) == '+' .or. s(i:i) == '-') i = i + 1
   end if
   call digitpart(i, int_part)
   if (i == 0 .or. .not. int_part) return
end if
py_decimal = i > n
contains
!> consume digits (with single underscores between them); i = 0 on a misplaced underscore
subroutine digitpart(i, found)
integer, intent(inout) :: i
logical, intent(out) :: found
found = .false.
do while (i <= n)
   if (is_digit(s(i:i))) then
      found = .true.
      i = i + 1
   else if (s(i:i) == '_') then
      if (.not. found .or. i == n) then
         i = 0
         return
      end if
      if (.not. is_digit(s(i + 1:i + 1))) then
         i = 0
         return
      end if
      i = i + 1
   else
      exit
   end if
end do
end subroutine digitpart
end function py_decimal

function remove_underscores(s) result(t)
character(len=*), intent(in) :: s
character(len=:), allocatable :: t
integer :: i
t = ''
do i = 1, len(s)
   if (s(i:i) /= '_') t = t//s(i:i)
end do
end function remove_underscores

function lower(s) result(t)
character(len=*), intent(in) :: s
character(len=len(s)) :: t
integer :: i
t = s
do i = 1, len(s)
   if (s(i:i) >= 'A' .and. s(i:i) <= 'Z') t(i:i) = achar(iachar(s(i:i)) + 32)
end do
end function lower

!> parse one side of a linear equation (_parse_expression)
subroutine parse_expression(tokens, ctx, err_msg, sum_to_one, vector, constant, ierr, msg)
type(eq_token), intent(in) :: tokens(:)
type(eq_context), intent(in) :: ctx
character(len=*), intent(in) :: err_msg
logical, intent(in) :: sum_to_one
real(kind=dp), allocatable, intent(out) :: vector(:)
real(kind=dp), intent(out) :: constant
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
real(kind=dp), allocatable :: arr(:)
real(kind=dp) :: sgn, number
logical :: expect_term, has_arr
integer :: p, n
character(len=:), allocatable :: token
ierr = 0
allocate (vector(ctx%n_assets))
vector = 0.0_dp
constant = 0.0_dp
sgn = 1.0_dp
expect_term = .true.
n = size(tokens)
p = 1
do while (p <= n)
   token = tokens(p)%s
   if (token == '+' .or. token == '-') then
      if (token == '-') sgn = -sgn
      p = p + 1
      expect_term = .true.
      cycle
   end if
   if (.not. expect_term .or. is_operator(token)) then
      call wrong_position(token)
      return
   end if
   p = p + 1
   has_arr = is_known(ctx, token)
   if (has_arr) then
      call matching_array_from_context(ctx, token, sum_to_one, arr, ierr, msg)
      if (ierr /= 0) return
      number = 1.0_dp
   else
      call string_to_number(token, err_msg, number, ierr, msg)
      if (ierr /= 0) return
   end if
   if (p <= n) then
      if (tokens(p)%s == '*') then
         p = p + 1
         if (p > n) then
            call wrong_position('None')
            return
         end if
         token = tokens(p)%s
         if (.not. has_arr) then
            if (.not. is_known(ctx, token)) then
               call wrong_position(token)
               return
            end if
            call matching_array_from_context(ctx, token, sum_to_one, arr, ierr, msg)
            if (ierr /= 0) return
            has_arr = .true.
         else
            call string_to_number(token, err_msg, number, ierr, msg)
            if (ierr /= 0) return
         end if
         p = p + 1
      end if
   end if
   if (has_arr) then
      vector = vector + sgn*number*arr
   else
      constant = constant + sgn*number
   end if
   sgn = 1.0_dp
   expect_term = .false.
end do
if (expect_term) call wrong_position('None')
contains
subroutine wrong_position(tok)
character(len=*), intent(in) :: tok
ierr = eq_equation_to_matrix_error
msg = err_msg//": the character '"//tok//"' is wrongly positioned"
end subroutine wrong_position
end subroutine parse_expression

!> _string_to_equation with a precomputed context
subroutine parse_equation(ctx, string, sum_to_one, left, right, is_inequality, ierr, msg)
type(eq_context), intent(in) :: ctx
character(len=*), intent(in) :: string
logical, intent(in) :: sum_to_one
real(kind=dp), allocatable, intent(out) :: left(:)
real(kind=dp), intent(out) :: right
logical, intent(out) :: is_inequality
integer, intent(out) :: ierr
character(len=:), allocatable, intent(inout) :: msg
character(len=:), allocatable :: err_msg, op
type(eq_token), allocatable :: tokens(:)
real(kind=dp), allocatable :: lv(:), rv(:)
real(kind=dp) :: lc, rc
integer :: k, ic
right = 0.0_dp
is_inequality = .false.
err_msg = "Wrong pattern encountered while converting the string '"//string//"'"
call split_tokens(string, ctx%names, tokens, ierr, msg)
if (ierr /= 0) return
ic = 0
do k = 1, size(tokens)
   if (is_comparison(tokens(k)%s)) then
      ic = k
      exit
   end if
end do
op = tokens(ic)%s
call parse_expression(tokens(1:ic - 1), ctx, err_msg, sum_to_one, lv, lc, ierr, msg)
if (ierr /= 0) return
call parse_expression(tokens(ic + 1:), ctx, err_msg, sum_to_one, rv, rc, ierr, msg)
if (ierr /= 0) return
is_inequality = op == '>=' .or. op == '<='
if (op == '>=') then
   left = rv - lv
   right = lc - rc
else
   left = lv - rv
   right = rc - lc
end if
end subroutine parse_equation

! ---------------------------------------------------------------------------------------
! small helpers

function itoa(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=24) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function itoa

!> Python repr of a list of strings: ['a', 'b']
function py_list(values) result(s)
character(len=*), intent(in) :: values(:)
character(len=:), allocatable :: s
integer :: k
s = '['
do k = 1, size(values)
   if (k > 1) s = s//', '
   s = s//"'"//trim(values(k))//"'"
end do
s = s//']'
end function py_list

subroutine sort_strings(a)
character(len=*), intent(inout) :: a(:)
character(len=len(a)) :: t
integer :: i, j
do i = 2, size(a)
   t = a(i)
   j = i - 1
   do while (j >= 1)
      if (.not. llt(t, a(j))) exit
      a(j + 1) = a(j)
      j = j - 1
   end do
   a(j + 1) = t
end do
end subroutine sort_strings

subroutine sort_tokens(a)
type(eq_token), intent(inout) :: a(:)
type(eq_token) :: t
integer :: i, j
do i = 2, size(a)
   t = a(i)
   j = i - 1
   do while (j >= 1)
      if (.not. llt(t%s, a(j)%s)) exit
      a(j + 1) = a(j)
      j = j - 1
   end do
   a(j + 1) = t
end do
end subroutine sort_tokens

end module skf_equations
