!> Tests of the Clarabel translation against Python clarabel (tools/ref_clarabel.py):
!> solutions, objective values, statuses and iteration counts on LP, QP, SOCP, exponential,
!> power, generalized power and PSD cone problems, infeasible problems and portfolio problems.
program test_clarabel
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp
use skf_sparse, only: csc_matrix, csc_from_triplets, csc_matvec, csc_to_dense, csc_identity, &
   csc_transpose, csc_vstack, csc_hstack, csc_quad_form_upper, csc_symv_upper, csc_to_triu, &
   csc_from_dense
use skf_clarabel
use skf_test_utils, only: load_reference, ref, check, check_true, finish_tests
implicit none
character(len=8), parameter :: names(13) = [character(len=8) :: 'lp', 'qp', 'socp', 'expc', &
   'powc', 'genpow', 'psd', 'maxeig', 'pinf', 'dinf', 'cvar', 'mvsocp', 'mvqp']
integer :: k
call load_reference('test/reference_clarabel.txt')
call test_sparse()
write (*, '(a)') 'problem    status              iter (python)  time (s)  python time (s)'
do k = 1, size(names)
   call run_problem(trim(names(k)))
end do
call test_dense_wrapper()
call finish_tests('test_clarabel')

contains

subroutine run_problem(name)
character(len=*), intent(in) :: name
type(csc_matrix) :: p, a
real(kind=dp), allocatable :: q(:), b(:), dims(:), cf(:)
real(kind=dp) :: xtol
type(cone_spec), allocatable :: cones(:)
type(clarabel_solution) :: sol
type(clarabel_settings) :: settings
integer :: n, m, i, status_ref, iter_ref
logical :: solved
dims = ref(name//'_dims')
n = nint(dims(1))
m = nint(dims(2))
p = sparse_ref(name//'_P', n, n)
a = sparse_ref(name//'_A', m, n)
q = ref(name//'_q')
b = ref(name//'_b')
cf = ref(name//'_cones')
allocate (cones(size(cf)/3))
do i = 1, size(cones)
   cones(i)%kind = nint(cf(3*i - 2))
   cones(i)%dim = nint(cf(3*i - 1))
   cones(i)%alpha = cf(3*i)
   if (cones(i)%kind == cone_genpow) cones(i)%alphas = ref(name//'_alphas')
end do
settings%verbose = .false.
call clarabel_solve(p, q, a, b, cones, sol, settings)
status_ref = nint(sum(ref(name//'_status')))
iter_ref = nint(sum(ref(name//'_iter')))
write (*, '(a10,1x,a20,i4,i8,f12.5,f14.5)') name, status_name(sol%status), sol%iterations, &
   iter_ref, sol%solve_time, sum(ref(name//'_time'))
call check_true(name//' status', sol%status == status_ref)
call check_true(name//' iterations', abs(sol%iterations - iter_ref) <= 1)
solved = status_ref == status_solved
if (solved) then
   ! the nonsymmetric-cone problems follow Clarabel to roundoff for 8-11 iterations, after
   ! which a backtracking decision at the cone boundary may differ; their solutions are
   ! accurate to about 1e-5 only (in both implementations)
   xtol = 1.0e-6_dp
   if (any(cones%kind == cone_exp) .or. any(cones%kind == cone_pow) .or. &
       any(cones%kind == cone_genpow)) xtol = 5.0e-5_dp
   call check(name//'_x', sol%x, atol=xtol, rtol=1.0e-6_dp)
   call check(name//'_obj', [sol%obj_val, sol%obj_val_dual], atol=1.0e-6_dp, rtol=1.0e-6_dp)
   call check(name//'_s', sol%s, atol=xtol, rtol=1.0e-6_dp)
   call check(name//'_z', sol%z, atol=xtol, rtol=1.0e-6_dp)
else
   ! infeasibility certificates
   call check_true(name//' obj nan', sol%obj_val /= sol%obj_val)
   if (status_ref == status_primal_infeasible) then
      call check_true(name//' certificate', dot_product(b, sol%z) < 0.0_dp .and. &
         maxval(abs(matmul(transpose(csc_to_dense(a)), sol%z))) < 1.0e-6_dp)
   else
      call check_true(name//' certificate', dot_product(q, sol%x) < 0.0_dp)
   end if
end if
end subroutine run_problem

function sparse_ref(name, m, n) result(s)
character(len=*), intent(in) :: name
integer, intent(in) :: m, n
type(csc_matrix) :: s
s = csc_from_triplets(m, n, nint(ref(name//'_rows')), nint(ref(name//'_cols')), &
   ref(name//'_vals'))
end function sparse_ref

subroutine test_sparse()
type(csc_matrix) :: a, t, u
real(kind=dp) :: d(3, 4), x(4), y(3), s(3, 3)
real(kind=dp), allocatable :: dd(:, :)
d = reshape([1.0_dp, 0.0_dp, 4.0_dp, 0.0_dp, 2.0_dp, 0.0_dp, 3.0_dp, 0.0_dp, 5.0_dp, &
   0.0_dp, 6.0_dp, 0.0_dp], [3, 4])
! triplets with a duplicate (summed) and unsorted rows
a = csc_from_triplets(3, 4, [3, 1, 2, 3, 1, 2, 1], [1, 1, 2, 3, 3, 4, 3], &
   [4.0_dp, 1.0_dp, 2.0_dp, 5.0_dp, 1.0_dp, 6.0_dp, 2.0_dp])
call check_true('triplets dense', all(csc_to_dense(a) == d))
call check_true('triplets sorted', all(a%rowval == [1, 3, 2, 1, 3, 2]))
call check_true('from_dense', all(csc_to_dense(csc_from_dense(d)) == d))
x = [1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp]
call check('matvec', csc_matvec(a, x), expected=matmul(d, x))
t = csc_transpose(a)
y = [1.0_dp, -1.0_dp, 2.0_dp]
call check('matvec_t', csc_matvec(t, y), expected=matmul(transpose(d), y))
u = csc_vstack(a, csc_identity(4))
dd = csc_to_dense(u)
call check_true('vstack', u%m == 7 .and. all(dd(1:3, :) == d) .and. dd(4, 1) == 1.0_dp &
   .and. dd(7, 4) == 1.0_dp .and. count(dd(4:7, :) /= 0.0_dp) == 4)
u = csc_hstack(a, a)
dd = csc_to_dense(u)
call check_true('hstack', all(dd(:, 5:8) == d) .and. all(dd(:, 1:4) == d))
s = reshape([2.0_dp, 1.0_dp, 0.0_dp, 1.0_dp, 3.0_dp, -1.0_dp, 0.0_dp, -1.0_dp, 4.0_dp], [3, 3])
u = csc_to_triu(csc_from_dense(s))
y = 0.0_dp
call csc_symv_upper(u, x(1:3), y, 1.0_dp, 0.0_dp)
call check('symv', y, expected=matmul(s, x(1:3)))
call check('quad_form', [csc_quad_form_upper(u, y, x(1:3))], &
   expected=[dot_product(y, matmul(s, x(1:3)))])
end subroutine test_sparse

!> dense wrapper, full symmetric P and the iteration limit on the QP problem
subroutine test_dense_wrapper()
type(clarabel_solution) :: sol
type(clarabel_settings) :: settings
real(kind=dp), allocatable :: dims(:), cf(:)
type(cone_spec), allocatable :: cones(:)
real(kind=dp), allocatable :: pu(:, :), pfull(:, :)
integer :: n, m, i
dims = ref('qp_dims')
n = nint(dims(1))
m = nint(dims(2))
cf = ref('qp_cones')
cones = [zero_cone(nint(cf(2))), nonneg_cone(nint(cf(5)))]
settings%verbose = .false.
call clarabel_solve_dense(csc_to_dense(sparse_ref('qp_P', n, n)), ref('qp_q'), &
   csc_to_dense(sparse_ref('qp_A', m, n)), ref('qp_b'), cones, sol, settings)
call check_true('dense status', sol%status == status_solved)
call check('qp_x', sol%x, atol=1.0e-6_dp, rtol=1.0e-6_dp)
! full symmetric P (only its upper triangle is used)
pu = csc_to_dense(sparse_ref('qp_P', n, n))
pfull = pu + transpose(pu)
do i = 1, n
   pfull(i, i) = pu(i, i)
end do
call clarabel_solve(csc_from_dense(pfull), ref('qp_q'), sparse_ref('qp_A', m, n), ref('qp_b'), &
   cones, sol, settings)
call check('qp_x', sol%x, atol=1.0e-6_dp, rtol=1.0e-6_dp)
call check_true('full P iterations', sol%iterations == nint(sum(ref('qp_iter'))))
! iteration limit
settings%max_iter = 3
call clarabel_solve(csc_from_dense(pfull), ref('qp_q'), sparse_ref('qp_A', m, n), ref('qp_b'), &
   cones, sol, settings)
call check_true('max_iter status', sol%iterations == 3 .and. &
   (sol%status == status_max_iterations .or. sol%status == status_almost_solved))
end subroutine test_dense_wrapper

end program test_clarabel
