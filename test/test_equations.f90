!> Tests of skf_equations against skfolio (tools/ref_equations.py).
program test_equations
use skf_kinds, only: dp, set_warnings
use skf_equations
use skf_test_utils, only: load_reference, ref, check, check_true, finish_tests
implicit none
character(len=16) :: groups(3, 4), groups2(2, 7), fgroups(2, 3)
character(len=40), allocatable :: equations(:), equations2(:), equations3(:)
real(kind=dp) :: loading(4, 3)
real(kind=dp), allocatable :: le(:, :), re(:), li(:, :), ri(:), arr(:)
type(eq_token), allocatable :: toks(:)
character(len=:), allocatable :: msg
character(len=*), parameter :: wp = "Wrong pattern encountered while converting the string '"
integer :: stat
logical :: ok
call load_reference('test/reference_equations.txt')
call set_warnings(.false.)

groups(1, :) = [character(len=16) :: 'SPX', 'SX5E', 'NKY', 'TLT']
groups(2, :) = [character(len=16) :: 'Equity', 'Equity', 'Equity', 'Bond']
groups(3, :) = [character(len=16) :: 'US', 'Europe', 'Japan', 'US']
equations = [character(len=40) :: 'Equity <= 3 * Bond', 'US >= 1.5', &
   'Europe >= 0.5 * Japan', 'Japan == 1', '3*SPX + 5*SX5E == 2*TLT + 3']
call equations_to_matrix(groups, equations, le, re, li, ri)
call check_case('doc')
call equations_to_matrix(groups, equations, le, re, li, ri, sum_to_one=.true.)
call check_case('doc1')

groups2(1, :) = [character(len=16) :: 'AAPL', 'MSFT', 'JPM', 'ref1', 'ref2', 'US_Large', &
   'Emerging Markets']
groups2(2, :) = [character(len=16) :: 'Tech', 'Tech', 'Fin', 'Ref', 'Ref', 'Other', 'Other']
equations2 = [character(len=40) :: 'AAPL >= 0.1*MSFT + 2*JPM', 'ref1 >= 2.9 * ref2', &
   'US_Large <= 0.2', 'Emerging Markets <= 0.15', 'Emerging Markets+US_Large= 2.5e-1', &
   '-AAPL - - MSFT + 1_000 >= .5 - 2.*JPM', 'Tech - 1e-2 <= Fin*2 + 3 - Ref*1.5E+1', &
   '  2 * Tech   ==   Fin  ', 'Missing <= 0.3', 'AAPL <= Missing2', 'Tech>=-0.1', &
   '0.5 <= Other']
call equations_to_matrix(groups2, equations2, le, re, li, ri)
call check_case('ex2')
call equations_to_matrix(groups2, equations2, le, re, li, ri, sum_to_one=.true.)
call check_case('ex2s')

loading = transpose(reshape([1.0_dp, 0.2_dp, -0.5_dp, 0.3_dp, 1.1_dp, 0.0_dp, &
   -0.4_dp, 0.6_dp, 0.9_dp, 0.0_dp, -0.2_dp, 0.4_dp], [3, 4]))
fgroups(1, :) = [character(len=16) :: 'Momentum', 'Value', 'Size']
fgroups(2, :) = [character(len=16) :: 'style', 'style', 'Size']
equations3 = [character(len=40) :: 'Momentum <= 0.3', 'style <= 0.5', &
   'Equity + 2*Momentum >= 0.1', 'Size == 0', 'Value - Bond >= -1']
call equations_to_matrix(groups, equations3, le, re, li, ri, loading_matrix=loading, &
   factor_groups=fgroups)
call check_case('fac')
call matching_array_with_factors(groups, 'style', .false., arr, loading, fgroups)
call check('fac_matching_style', arr)
call matching_array(groups, 'US', .true., arr)
call check('matching_us', arr)

call group_cardinalities_to_matrix(groups, [character(len=8) :: 'Equity', 'US', 'Nope', &
   'TLT'], [1, 3, 2, 1], li, ri)
call check('card_li', [transpose(li)])
call check('card_ri', ri)
call group_cardinalities_to_matrix(groups, [character(len=8) :: 'Nope'], [2], li, ri, &
   raise_if_group_missing=.true., stat=stat, errmsg=msg)
call check_true('card_missing', stat == eq_group_not_found_error .and. &
   msg == "Unable to find 'Nope' in groups")

! tokenizer
call split_equation_string('Emerging Markets+US_Large 2.5e-1*AAPL-1e5x <= 1.e3_/b', toks, &
   [character(len=16) :: 'Emerging Markets', 'US_Large', 'AAPL'])
ok = size(toks) == 10
if (ok) ok = toks(1)%s == 'Emerging Markets' .and. toks(2)%s == '+' .and. &
   toks(3)%s == 'US_Large' .and. toks(4)%s == '2.5e-1' .and. toks(5)%s == '*' .and. &
   toks(6)%s == 'AAPL' .and. toks(7)%s == '-' .and. toks(8)%s == '1e5x' .and. &
   toks(9)%s == '<=' .and. toks(10)%s == '1.e3_/b'
call check_true('tokens', ok)

! errors
call err('lt', groups, 'SPX < 1', '< is an invalid comparison operator. '// &
   "Valid comparison operators are: ['>=', '<=', '==', '=']")
call err('nocmp', groups, 'SPX + 1', &
   "The string must contain a comparison operator: ['>=', '<=', '==', '=']")
call err('twocmp', groups, 'SPX <= 1 <= 2', &
   'The string must contain only one comparison operator, found 2.')
call err('none', groups, 'SPX <= ', &
   wp//"SPX <=': the character 'None' is wrongly positioned")
call err('numnum', groups, '2*3 <= SPX', &
   wp//"2*3 <= SPX': the character '3' is wrongly positioned")
call err('twoterms', groups, 'SPX SX5E <= 1', &
   wp//"SPX SX5E <= 1': the character 'SX5E' is wrongly positioned")
call err('missing', groups, 'Equity <= Missing', &
   wp//"Equity <= Missing': the group or factor 'Missing' is missing", .true.)
call err('grpgrp', groups, 'SPX*TLT <= 1', &
   wp//"SPX*TLT <= 1': the group or factor 'TLT' is missing", .true.)
call err('trailmul', groups, 'SPX* <= 1', &
   wp//"SPX* <= 1': the character 'None' is wrongly positioned")
call err('dup', reshape([character(len=1) :: 'A', 'C', 'B', 'A'], [2, 2]), 'A <= 1', &
   "'A' appear in two levels: ['A', 'B'] and ['C', 'A']. groups must be in only one level.")
call err('facdup', groups, 'SPX <= 1', 'Factor names in `factor_groups` must be unique.', &
   loading=loading, fg=reshape([character(len=1) :: 'M', 'M', 'S'], [1, 3]))
call err('facfam', groups, 'SPX <= 1', "Factor name 'M' in `factor_groups` is also used as "// &
   "a family name, but the family contains ['M', 'V']. A factor name can match its family "// &
   'name only when the family contains that factor alone.', loading=loading, &
   fg=reshape([character(len=1) :: 'M', 'M', 'V', 'M', 'S', 'S'], [2, 3]))
call err('faccol', groups, 'SPX <= 1', "'US' exists in both groups and factor_groups. "// &
   'Names must be unique across groups and factor_groups.', loading=loading, &
   fg=reshape([character(len=2) :: 'US', 'V', 'S'], [1, 3]))
call err('facnoload', groups, 'SPX <= 1', &
   '`loading_matrix` must be provided when `factor_groups` is provided', &
   fg=reshape([character(len=1) :: 'M', 'V', 'S'], [1, 3]))
call err('facncol', groups, 'SPX <= 1', &
   '`factor_groups` columns (3) must match `loading_matrix` columns (2)', &
   loading=loading(:, 1:2), fg=reshape([character(len=1) :: 'M', 'V', 'S'], [1, 3]))
call err('loadrows', groups, 'SPX <= 1', &
   '`loading_matrix` must have 4 rows (n_assets), got 3', loading=loading(1:3, :))

! a missing group without raise_if_group_missing is skipped
call equations_to_matrix(groups, [character(len=20) :: 'Nope <= 1', 'SPX >= 0.1'], le, re, &
   li, ri, stat=stat)
call check_true('missing_skipped', stat == 0 .and. size(le, 1) == 0 .and. size(li, 1) == 1)
call finish_tests('test_equations')

contains

subroutine check_case(name)
character(len=*), intent(in) :: name
call check(name//'_shape', [real(size(le, 1), dp), real(size(li, 1), dp)])
call check(name//'_le', [transpose(le)])
call check(name//'_re', re)
call check(name//'_li', [transpose(li)])
call check(name//'_ri', ri)
end subroutine check_case

subroutine err(name, g, eq, expected, raise_missing, loading, fg)
character(len=*), intent(in) :: name, g(:, :), eq, expected
logical, intent(in), optional :: raise_missing
real(kind=dp), intent(in), optional :: loading(:, :)
character(len=*), intent(in), optional :: fg(:, :)
real(kind=dp), allocatable :: a(:, :), b(:), c(:, :), d(:)
integer :: st
real(kind=dp), allocatable :: code(:)
character(len=:), allocatable :: m
code = ref('err_'//name)
call equations_to_matrix(g, [eq], a, b, c, d, raise_if_group_missing=raise_missing, &
   loading_matrix=loading, factor_groups=fg, stat=st, errmsg=m)
if (nint(code(1)) == 1) then
   call check_true('err_'//name//'_code', st == 1)
else
   call check_true('err_'//name//'_code', st == nint(code(1)))
end if
if (st /= 0) then
   if (m /= expected) write (*, '(a)') 'got message: '//m
   call check_true('err_'//name//'_msg', m == expected)
end if
end subroutine err

end program test_equations
