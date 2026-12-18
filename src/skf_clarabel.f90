!> Clarabel interior-point conic solver (translation of Clarabel.rs 0.11.1, Apache-2.0,
!> src/solver/core/solver.rs and src/solver/implementations/default).
!>
!> Solves   minimize    0.5 x'Px + q'x
!>          subject to  Ax + s = b,  s in K
!> where K is a product of zero, nonnegative, second-order, exponential, power, generalized
!> power and PSD (scaled triangle) cones, with the homogeneous self-dual embedding, a
!> predictor-corrector scheme, Nesterov-Todd scaling for symmetric cones, primal-dual or dual
!> scaling with third-order correction for nonsymmetric cones, Ruiz equilibration, static and
!> dynamic regularization, iterative refinement, and presolve of rows with infinite b.
!> Chordal decomposition of PSD constraints is not implemented.
module skf_clarabel
use, intrinsic :: iso_fortran_env, only: int64, output_unit
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
use skf_kinds, only: dp, nan, neg_inf, raise_error, skf_value_error, fixed
use skf_sparse, only: csc_matrix, csc_nnz, csc_is_triu, csc_to_triu, csc_select_rows, &
   csc_symv_upper, csc_gemv, csc_gemv_t, csc_lrscale, csc_lscale, csc_col_norms, &
   csc_col_norms_sym, csc_row_norms, csc_from_dense, csc_dropzeros
use skf_clarabel_types
use skf_clarabel_cones, only: composite_cone, composite_new, cones_collapse, &
   scaling_primal_dual, scaling_dual, primal_cone, dual_cone, &
   cc_allows_primal_dual_scaling, cc_rectify_equilibration, cc_margins, cc_scaled_unit_shift, &
   cc_unit_initialization, cc_set_identity_scaling, cc_update_scaling, cc_affine_ds, &
   cc_combined_ds_shift, cc_step_length, cc_compute_barrier
use skf_clarabel_kkt, only: clarabel_variables, variables_new, kkt_system, kkt_system_new, &
   kkt_system_update, kkt_system_solve, kkt_system_solve_initial_point
implicit none
private
! re-exported public API
public :: cone_zero, cone_nonneg, cone_soc, cone_exp, cone_pow, cone_genpow, cone_psd_triangle, &
   cone_spec, clarabel_settings, clarabel_solution, status_name, cone_nvars, &
   zero_cone, nonneg_cone, soc_cone, exp_cone, pow_cone, genpow_cone, psd_triangle_cone, &
   status_unsolved, status_solved, status_primal_infeasible, status_dual_infeasible, &
   status_almost_solved, status_almost_primal_infeasible, status_almost_dual_infeasible, &
   status_max_iterations, status_max_time, status_numerical_error, &
   status_insufficient_progress, clarabel_infinity
public :: clarabel_solve, clarabel_solve_dense

!> internal (presolved, equilibrated) problem data
type :: problem_data
   type(csc_matrix) :: p, a
   real(kind=dp), allocatable :: q(:), b(:)
   type(cone_spec), allocatable :: cones(:)
   integer :: n = 0, m = 0
   real(kind=dp), allocatable :: d(:), dinv(:), e(:), einv(:)
   real(kind=dp) :: c = 1.0_dp
   real(kind=dp) :: normq = 0.0_dp, normb = 0.0_dp
   logical :: presolved = .false.
   logical, allocatable :: keep(:)
   integer :: mfull = 0
end type problem_data

type :: residuals_t
   real(kind=dp), allocatable :: rx(:), rz(:), rx_inf(:), rz_inf(:), px(:)
   real(kind=dp) :: rtau = 1.0_dp
   real(kind=dp) :: dot_qx = 0, dot_bz = 0, dot_sz = 0, dot_xpx = 0
end type residuals_t

type :: info_t
   real(kind=dp) :: mu = 0, sigma = 0, step_length = 0
   integer :: iterations = 0
   real(kind=dp) :: cost_primal = 0, cost_dual = 0, res_primal = 0, res_dual = 0
   real(kind=dp) :: res_primal_inf = 0, res_dual_inf = 0, gap_abs = 0, gap_rel = 0, ktratio = 0
   real(kind=dp) :: prev_cost_primal = 0, prev_cost_dual = 0, prev_res_primal = 0
   real(kind=dp) :: prev_res_dual = 0, prev_gap_abs = 0, prev_gap_rel = 0
   real(kind=dp) :: solve_time = 0
   integer :: status = status_unsolved
end type info_t

contains

!> solve the conic program; p is used through its upper triangle (a full symmetric matrix or
!> its upper triangle may be given), settings default to Clarabel's defaults
subroutine clarabel_solve(p, q, a, b, cones, solution, settings)
type(csc_matrix), intent(in) :: p, a
real(kind=dp), intent(in) :: q(:), b(:)
type(cone_spec), intent(in) :: cones(:)
type(clarabel_solution), intent(out) :: solution
type(clarabel_settings), intent(in), optional :: settings
type(clarabel_settings) :: set
type(problem_data) :: data
type(composite_cone) :: cc
type(kkt_system) :: kkt
type(clarabel_variables) :: vars, step_lhs, step_rhs, prev_vars
type(residuals_t) :: res
type(info_t) :: info
integer(int64) :: t0, rate
integer :: iter, scaling
real(kind=dp) :: sigma, alpha, mu, mfac
logical :: is_done, ok
call system_clock(t0, rate)
if (present(settings)) set = settings
call check_dimensions(p, q, a, b, cones)
! setup
call problem_data_new(data, p, q, a, b, cones, set)
call composite_new(cc, data%cones)
if (cc%numel /= data%m) error stop 'clarabel: cone dimensions inconsistent with A'
call variables_new(vars, data%n, data%m)
call residuals_new(res, data%n, data%m)
call equilibrate(data, cc, set)
call kkt_system_new(kkt, data%p, data%a, cc, set)
call variables_new(step_rhs, data%n, data%m)
call variables_new(step_lhs, data%n, data%m)
call variables_new(prev_vars, data%n, data%m)
allocate (solution%x(size(q)), solution%z(size(b)), solution%s(size(b)))
solution%x = 0.0_dp
solution%z = 0.0_dp
solution%s = 0.0_dp
solution%obj_val = nan()
solution%obj_val_dual = nan()
solution%r_prim = nan()
solution%r_dual = nan()

if (set%verbose) call print_configuration(data, cc, set, size(b))

iter = 0
sigma = 1.0_dp
alpha = 0.0_dp
mu = 0.0_dp
info%status = status_unsolved
info%iterations = 0

! default start
if (cc%is_symmetric) then
   call cc_set_identity_scaling(cc)
   ok = kkt_system_update(kkt, cc, data%q, data%b, set)
   ok = kkt_system_solve_initial_point(kkt, vars, data%p, data%q, data%b, set)
   call shift_to_cone_interior(vars%s, cc, primal_cone)
   call shift_to_cone_interior(vars%z, cc, dual_cone)
   vars%tau = 1.0_dp
   vars%kappa = 1.0_dp
else
   call cc_unit_initialization(cc, vars%z, vars%s)
   vars%x = 0.0_dp
   vars%tau = 1.0_dp
   vars%kappa = 1.0_dp
end if

if (cc_allows_primal_dual_scaling(cc)) then
   scaling = scaling_primal_dual
else
   scaling = scaling_dual
end if

main: do
   call residuals_update(res, vars, data)
   mu = (res%dot_sz + vars%tau*vars%kappa)/real(cc%degree + 1, dp)
   call save_scalars(info, mu, alpha, sigma, iter)
   call info_update(info, data, vars, res, elapsed())
   if (set%verbose) call print_status(info)

   is_done = check_termination(info, res, set, iter)
   if (is_done) then
      ! strategy checkpoint: insufficient progress
      if (info%status /= status_insufficient_progress) exit main
      call reset_to_prev_iterate(info, vars, prev_vars)
      if (.not. cc%is_symmetric .and. scaling == scaling_primal_dual) then
         info%status = status_unsolved
         scaling = scaling_dual
         cycle main
      end if
      exit main
   end if

   ! update the scalings
   ok = cc_update_scaling(cc, vars%s, vars%z, mu, scaling)
   if (.not. ok) then
      info%status = status_numerical_error
      exit main
   end if

   iter = iter + 1

   ! update the KKT system and the constant parts of its solution
   ok = kkt_system_update(kkt, cc, data%q, data%b, set)

   ! affine step
   step_rhs%x = res%rx
   step_rhs%z = res%rz
   call cc_affine_ds(cc, step_rhs%s, vars%s)
   step_rhs%tau = res%rtau
   step_rhs%kappa = vars%tau*vars%kappa
   ok = ok .and. kkt_system_solve(kkt, step_lhs, step_rhs, data%p, data%q, data%b, vars, cc, &
                                  .true., set)

   if (ok) then
      alpha = get_step_length(.false.)
      sigma = (1.0_dp - alpha)**3
      if (iter > 1) then
         mfac = 1.0_dp
      else
         mfac = alpha
      end if
      call combined_step_rhs(sigma, mu, mfac)
      ok = kkt_system_solve(kkt, step_lhs, step_rhs, data%p, data%q, data%b, vars, cc, &
                            .false., set)
   end if

   ! strategy checkpoint: numerical error
   if (.not. ok) then
      alpha = 0.0_dp
      if (.not. cc%is_symmetric .and. scaling == scaling_primal_dual) then
         scaling = scaling_dual
         cycle main
      end if
      info%status = status_numerical_error
      exit main
   end if

   alpha = get_step_length(.true.)

   ! strategy checkpoint: small step
   if (.not. cc%is_symmetric .and. scaling == scaling_primal_dual .and. &
       alpha < set%min_switch_step_length) then
      alpha = 0.0_dp
      scaling = scaling_dual
      cycle main
   else if (alpha <= max(0.0_dp, set%min_terminate_step_length)) then
      info%status = status_insufficient_progress
      alpha = 0.0_dp
      exit main
   end if

   ! save the previous iterate and take the step
   call save_prev_iterate(info, vars, prev_vars)
   vars%x = vars%x + alpha*step_lhs%x
   vars%s = vars%s + alpha*step_lhs%s
   vars%z = vars%z + alpha*step_lhs%z
   vars%tau = vars%tau + alpha*step_lhs%tau
   vars%kappa = vars%kappa + alpha*step_lhs%kappa
end do main

if (alpha == 0.0_dp) then
   call save_scalars(info, mu, alpha, sigma, iter)
   if (set%verbose) call print_status(info)
end if

! post-process
if (any(info%status == [status_numerical_error, status_insufficient_progress, &
                        status_max_iterations, status_max_time])) then
   call check_convergence(info, res, set%reduced_tol_gap_abs, set%reduced_tol_gap_rel, &
      set%reduced_tol_feas, set%reduced_tol_infeas_abs, set%reduced_tol_infeas_rel, &
      set%reduced_tol_ktratio, status_almost_solved, status_almost_primal_infeasible, &
      status_almost_dual_infeasible)
end if
call solution_post_process()
info%solve_time = elapsed()
solution%solve_time = info%solve_time
if (set%verbose) then
   write (output_unit, '(a)') repeat('-', 93)
   write (output_unit, '(a)') 'Terminated with status = '//status_name(info%status)
   write (output_unit, '(a)') 'solve time = '//fixed(info%solve_time, 6)//'s'
end if

contains

real(kind=dp) function elapsed()
integer(int64) :: t1
call system_clock(t1)
elapsed = real(t1 - t0, dp)/real(rate, dp)
end function elapsed

real(kind=dp) function get_step_length(combined) result(a)
logical, intent(in) :: combined
real(kind=dp) :: atau, akappa, az, as
integer :: k
if (step_lhs%tau < 0.0_dp) then
   atau = -vars%tau/step_lhs%tau
else
   atau = huge(1.0_dp)
end if
if (step_lhs%kappa < 0.0_dp) then
   akappa = -vars%kappa/step_lhs%kappa
else
   akappa = huge(1.0_dp)
end if
a = min(atau, akappa, 1.0_dp)
call cc_step_length(cc, step_lhs%z, step_lhs%s, vars%z, vars%s, a, &
   set%linesearch_backtrack_step, set%min_terminate_step_length, az, as)
a = min(az, as)
if (combined) a = a*set%max_step_fraction
! barrier-based backtracking for nonsymmetric cones with dual scaling
if (.not. cc%is_symmetric .and. combined .and. scaling == scaling_dual) then
   do k = 1, 50
      if (barrier_value(a) < 1.0_dp) return
      a = set%linesearch_backtrack_step*a
   end do
end if
end function get_step_length

real(kind=dp) function barrier_value(a) result(barrier)
real(kind=dp), intent(in) :: a
real(kind=dp) :: central_coef, cur_tau, cur_kappa, sz, mu_cur
integer :: k
central_coef = real(cc%degree + 1, dp)
cur_tau = vars%tau + a*step_lhs%tau
cur_kappa = vars%kappa + a*step_lhs%kappa
sz = 0.0_dp
do k = 1, data%m
   sz = sz + (vars%s(k) + a*step_lhs%s(k))*(vars%z(k) + a*step_lhs%z(k))
end do
mu_cur = (sz + cur_tau*cur_kappa)/central_coef
barrier = central_coef*logsafe(mu_cur) - logsafe(cur_tau) - logsafe(cur_kappa)
barrier = barrier + cc_compute_barrier(cc, vars%z, vars%s, step_lhs%z, step_lhs%s, a)
end function barrier_value

subroutine combined_step_rhs(sig, mu_, m_)
real(kind=dp), intent(in) :: sig, mu_, m_
real(kind=dp) :: dotsigmu
dotsigmu = sig*mu_
step_rhs%x = (1.0_dp - sig)*res%rx
step_rhs%tau = (1.0_dp - sig)*res%rtau
step_rhs%kappa = -dotsigmu + m_*step_lhs%tau*step_lhs%kappa + vars%tau*vars%kappa
if (m_ /= 1.0_dp) step_lhs%z = step_lhs%z*m_
call cc_combined_ds_shift(cc, step_rhs%z, step_lhs%z, step_lhs%s, dotsigmu)
step_rhs%s = step_rhs%s + step_rhs%z
step_rhs%z = (1.0_dp - sig)*res%rz
end subroutine combined_step_rhs

subroutine solution_post_process()
logical :: infeasible
real(kind=dp) :: scaleinv, cinv
integer :: ctr, idx
solution%status = info%status
infeasible = any(info%status == [status_primal_infeasible, status_dual_infeasible, &
                                 status_almost_primal_infeasible, status_almost_dual_infeasible])
if (infeasible) then
   solution%obj_val = nan()
   solution%obj_val_dual = nan()
else
   solution%obj_val = info%cost_primal
   solution%obj_val_dual = info%cost_dual
end if
solution%iterations = info%iterations
solution%r_prim = info%res_primal
solution%r_dual = info%res_dual
if (infeasible) then
   scaleinv = 1.0_dp/vars%kappa
else
   scaleinv = 1.0_dp/vars%tau
end if
cinv = 1.0_dp/data%c
vars%x = vars%x*data%d*scaleinv
vars%z = vars%z*data%e*(scaleinv*cinv)
vars%s = vars%s*data%einv*scaleinv
vars%tau = vars%tau*scaleinv
vars%kappa = vars%kappa*scaleinv
solution%x = vars%x
if (data%presolved) then
   ctr = 0
   do idx = 1, data%mfull
      if (data%keep(idx)) then
         ctr = ctr + 1
         solution%s(idx) = vars%s(ctr)
         solution%z(idx) = vars%z(ctr)
      else
         solution%s(idx) = clarabel_infinity
         solution%z(idx) = 0.0_dp
      end if
   end do
else
   solution%s = vars%s
   solution%z = vars%z
end if
end subroutine solution_post_process

end subroutine clarabel_solve

!> clarabel_solve with dense p (n x n, symmetric or upper triangular) and a (m x n)
subroutine clarabel_solve_dense(p, q, a, b, cones, solution, settings)
real(kind=dp), intent(in) :: p(:, :), q(:), a(:, :), b(:)
type(cone_spec), intent(in) :: cones(:)
type(clarabel_solution), intent(out) :: solution
type(clarabel_settings), intent(in), optional :: settings
type(csc_matrix) :: ps, as
ps = csc_to_triu(csc_from_dense(p))
as = csc_from_dense(a)
call clarabel_solve(ps, q, as, b, cones, solution, settings)
end subroutine clarabel_solve_dense

! ---------------------------------------------------------------------------------------------
! setup
! ---------------------------------------------------------------------------------------------

subroutine check_dimensions(p, q, a, b, cones)
type(csc_matrix), intent(in) :: p, a
real(kind=dp), intent(in) :: q(:), b(:)
type(cone_spec), intent(in) :: cones(:)
integer :: i, nv
nv = 0
do i = 1, size(cones)
   nv = nv + cone_nvars(cones(i))
end do
if (size(b) /= a%m) call raise_error(skf_value_error, 'clarabel: A and b incompatible dimensions')
if (nv /= size(b)) call raise_error(skf_value_error, &
   'clarabel: constraint dimensions inconsistent with size of cones')
if (size(q) /= a%n) call raise_error(skf_value_error, 'clarabel: A and q incompatible dimensions')
if (size(q) /= p%n) call raise_error(skf_value_error, 'clarabel: P and q incompatible dimensions')
if (p%m /= p%n) call raise_error(skf_value_error, 'clarabel: P not square')
end subroutine check_dimensions

subroutine problem_data_new(data, p, q, a, b, cones, set)
type(problem_data), intent(out) :: data
type(csc_matrix), intent(in) :: p, a
real(kind=dp), intent(in) :: q(:), b(:)
type(cone_spec), intent(in) :: cones(:)
type(clarabel_settings), intent(in) :: set
type(cone_spec), allocatable :: cc(:), newc(:)
real(kind=dp) :: infbound
integer :: i, idx, k, nkeep, nout, nd
cc = cones_collapse(cones)
if (csc_is_triu(p)) then
   data%p = p
else
   data%p = csc_to_triu(p)
end if
data%q = q
data%mfull = size(b)
! presolve: drop rows of nonnegative cones with infinite b
if (set%presolve_enable) then
   infbound = (1.0_dp - epsilon(1.0_dp)*10.0_dp)*clarabel_infinity
   allocate (data%keep(size(b)))
   data%keep = .true.
   idx = 0
   do i = 1, size(cc)
      k = cone_nvars(cc(i))
      if (cc(i)%kind == cone_nonneg) then
         where (b(idx + 1:idx + k) > infbound) data%keep(idx + 1:idx + k) = .false.
      end if
      idx = idx + k
   end do
   data%presolved = .not. all(data%keep)
end if
if (data%presolved) then
   data%a = csc_select_rows(a, data%keep)
   data%b = pack(b, data%keep)
   allocate (newc(size(cc)))
   nout = 0
   idx = 0
   do i = 1, size(cc)
      k = cone_nvars(cc(i))
      if (cc(i)%kind == cone_nonneg) then
         nkeep = count(data%keep(idx + 1:idx + k))
         if (nkeep > 0) then
            nout = nout + 1
            newc(nout) = nonneg_cone(nkeep)
         end if
      else
         nout = nout + 1
         newc(nout) = cc(i)
      end if
      idx = idx + k
   end do
   data%cones = newc(1:nout)
else
   data%a = a
   data%b = b
   data%cones = cc
end if
data%b = min(data%b, clarabel_infinity)
data%m = data%a%m
data%n = data%a%n
if (set%input_sparse_dropzeros) then
   call csc_dropzeros(data%p, nd)
   call csc_dropzeros(data%a, nd)
end if
allocate (data%d(data%n), data%dinv(data%n), data%e(data%m), data%einv(data%m))
data%d = 1.0_dp
data%dinv = 1.0_dp
data%e = 1.0_dp
data%einv = 1.0_dp
data%c = 1.0_dp
data%normq = norm_inf(data%q)
data%normb = norm_inf(data%b)
end subroutine problem_data_new

!> Ruiz equilibration of the problem data
subroutine equilibrate(data, cc, set)
type(problem_data), intent(inout) :: data
type(composite_cone), intent(in) :: cc
type(clarabel_settings), intent(in) :: set
real(kind=dp), allocatable :: dwork(:), ework(:)
real(kind=dp) :: smin, smax, mean_col_norm_p, inf_norm_q, scale_cost, ctmp
integer :: it, i
if (.not. set%equilibrate_enable) return
allocate (dwork(data%n), ework(data%m))
smin = set%equilibrate_min_scaling
smax = set%equilibrate_max_scaling
do it = 1, set%equilibrate_max_iter
   ! kkt column norms
   call csc_col_norms_sym(data%p, dwork)
   call csc_col_norms(data%a, dwork, reset=.false.)
   call csc_row_norms(data%a, ework)
   where (dwork == 0.0_dp) dwork = 1.0_dp
   where (ework == 0.0_dp) ework = 1.0_dp
   dwork = 1.0_dp/sqrt(dwork)
   ework = 1.0_dp/sqrt(ework)
   do i = 1, data%n
      dwork(i) = clip(dwork(i), smin/data%d(i), smax/data%d(i))
   end do
   do i = 1, data%m
      ework(i) = clip(ework(i), smin/data%e(i), smax/data%e(i))
   end do
   ! scale the data
   call csc_lrscale(data%p, dwork, dwork)
   call csc_lrscale(data%a, ework, dwork)
   data%q = data%q*dwork
   data%b = data%b*ework
   data%d = data%d*dwork
   data%e = data%e*ework
   ! cost scaling
   call csc_col_norms(data%p, dwork)
   if (data%n > 0) then
      mean_col_norm_p = sum(dwork)/data%n
   else
      mean_col_norm_p = 0.0_dp
   end if
   inf_norm_q = norm_inf(data%q)
   if (mean_col_norm_p /= 0.0_dp .and. inf_norm_q /= 0.0_dp) then
      scale_cost = max(inf_norm_q, mean_col_norm_p)
      ctmp = 1.0_dp/scale_cost
      ctmp = clip(ctmp, smin/data%c, smax/data%c)
      data%p%nzval = data%p%nzval*ctmp
      data%q = data%q*ctmp
      data%c = data%c*ctmp
   end if
end do
if (cc_rectify_equilibration(cc, ework, data%e)) then
   call csc_lscale(data%a, ework)
   data%b = data%b*ework
   data%e = data%e*ework
end if
data%dinv = 1.0_dp/data%d
data%einv = 1.0_dp/data%e
end subroutine equilibrate

pure real(kind=dp) function clip(x, lo, hi)
real(kind=dp), intent(in) :: x, lo, hi
if (x < lo) then
   clip = lo
else if (x > hi) then
   clip = hi
else
   clip = x
end if
end function clip

real(kind=dp) function norm_inf(v)
real(kind=dp), intent(in) :: v(:)
integer :: i
norm_inf = 0.0_dp
do i = 1, size(v)
   if (ieee_is_nan(v(i))) then
      norm_inf = v(i)
      return
   end if
   norm_inf = max(norm_inf, abs(v(i)))
end do
end function norm_inf

!> overflow-safe 2-norm of x .* v
pure real(kind=dp) function norm_scaled(x, v) result(nrm)
real(kind=dp), intent(in) :: x(:), v(:)
real(kind=dp) :: scale, sumsq, a, r
integer :: i
scale = 0.0_dp
sumsq = 1.0_dp
do i = 1, size(x)
   a = abs(x(i)*v(i))
   if (a == 0.0_dp) cycle
   if (scale < a) then
      r = scale/a
      sumsq = 1.0_dp + sumsq*r*r
      scale = a
   else
      r = a/scale
      sumsq = sumsq + r*r
   end if
end do
nrm = scale*sqrt(sumsq)
end function norm_scaled

pure real(kind=dp) function logsafe(x)
real(kind=dp), intent(in) :: x
if (x <= 0.0_dp) then
   logsafe = neg_inf()
else
   logsafe = log(x)
end if
end function logsafe

!> shift a vector into the interior of the cone (_shift_to_cone_interior)
subroutine shift_to_cone_interior(z, cc, pd)
real(kind=dp), intent(inout) :: z(:)
type(composite_cone), intent(inout) :: cc
integer, intent(in) :: pd
real(kind=dp) :: min_margin, pos_margin, target
call cc_margins(cc, z, min_margin, pos_margin)
if (cc%degree > 0) then
   target = max(1.0_dp, (pos_margin*0.1_dp)/real(cc%degree, dp))
else
   target = 1.0_dp
end if
if (min_margin <= 0.0_dp) then
   call cc_scaled_unit_shift(cc, z, -min_margin, pd)
   call cc_scaled_unit_shift(cc, z, target, pd)
else if (min_margin < target) then
   call cc_scaled_unit_shift(cc, z, target - min_margin, pd)
else
   call cc_scaled_unit_shift(cc, z, 0.0_dp, pd)
end if
end subroutine shift_to_cone_interior

! ---------------------------------------------------------------------------------------------
! residuals and info
! ---------------------------------------------------------------------------------------------

subroutine residuals_new(r, n, m)
type(residuals_t), intent(out) :: r
integer, intent(in) :: n, m
allocate (r%rx(n), r%rz(m), r%rx_inf(n), r%rz_inf(m), r%px(n))
r%rx = 0.0_dp
r%rz = 0.0_dp
r%rx_inf = 0.0_dp
r%rz_inf = 0.0_dp
r%px = 0.0_dp
end subroutine residuals_new

subroutine residuals_update(r, v, data)
type(residuals_t), intent(inout) :: r
type(clarabel_variables), intent(in) :: v
type(problem_data), intent(in) :: data
real(kind=dp) :: qx, bz, sz, xpx
qx = dot_product(data%q, v%x)
bz = dot_product(data%b, v%z)
sz = dot_product(v%s, v%z)
r%px = 0.0_dp
call csc_symv_upper(data%p, v%x, r%px, 1.0_dp, 0.0_dp)
xpx = dot_product(v%x, r%px)
call csc_gemv_t(data%a, v%z, r%rx_inf, -1.0_dp, 0.0_dp)
r%rz_inf = v%s
call csc_gemv(data%a, v%x, r%rz_inf, 1.0_dp, 1.0_dp)
r%rx = -r%px - v%tau*data%q
r%rx = r%rx + r%rx_inf
r%rz = r%rz_inf - v%tau*data%b
r%rtau = qx + bz + v%kappa + xpx/v%tau
r%dot_qx = qx
r%dot_bz = bz
r%dot_sz = sz
r%dot_xpx = xpx
end subroutine residuals_update

subroutine save_scalars(info, mu, alpha, sigma, iter)
type(info_t), intent(inout) :: info
real(kind=dp), intent(in) :: mu, alpha, sigma
integer, intent(in) :: iter
info%mu = mu
info%step_length = alpha
info%sigma = sigma
info%iterations = iter
end subroutine save_scalars

subroutine info_update(info, data, v, r, t)
type(info_t), intent(inout) :: info
type(problem_data), intent(in) :: data
type(clarabel_variables), intent(in) :: v
type(residuals_t), intent(in) :: r
real(kind=dp), intent(in) :: t
real(kind=dp) :: tauinv, cinv, xpx_over2, normx, normz, norms
tauinv = 1.0_dp/v%tau
cinv = 1.0_dp/data%c
xpx_over2 = r%dot_xpx*tauinv*tauinv/2.0_dp
info%cost_primal = (r%dot_qx*tauinv + xpx_over2)*cinv
info%cost_dual = (-r%dot_bz*tauinv - xpx_over2)*cinv
normx = norm_scaled(v%x, data%d)
normz = norm_scaled(v%z, data%e)*cinv
norms = norm_scaled(v%s, data%einv)
info%res_primal_inf = (norm_scaled(r%rx_inf, data%dinv)*cinv)/max(1.0_dp, normz)
info%res_dual_inf = max(norm_scaled(r%px, data%dinv)/max(1.0_dp, normx), &
                        norm_scaled(r%rz_inf, data%einv)/max(1.0_dp, normx + norms))
normx = normx*tauinv
normz = normz*tauinv
norms = norms*tauinv
info%res_primal = norm_scaled(r%rz, data%einv)*tauinv/max(1.0_dp, data%normb + normx + norms)
info%res_dual = norm_scaled(r%rx, data%dinv)*tauinv*cinv/max(1.0_dp, data%normq + normx + normz)
info%gap_abs = abs(info%cost_primal - info%cost_dual)
info%gap_rel = info%gap_abs/max(1.0_dp, min(abs(info%cost_primal), abs(info%cost_dual)))
info%ktratio = v%kappa*tauinv
info%solve_time = t
end subroutine info_update

logical function check_termination(info, r, set, iter) result(done)
type(info_t), intent(inout) :: info
type(residuals_t), intent(in) :: r
type(clarabel_settings), intent(in) :: set
integer, intent(in) :: iter
call check_convergence(info, r, set%tol_gap_abs, set%tol_gap_rel, set%tol_feas, &
   set%tol_infeas_abs, set%tol_infeas_rel, set%tol_ktratio, status_solved, &
   status_primal_infeasible, status_dual_infeasible)
if (info%status == status_unsolved .and. iter > 1 .and. &
    (info%res_dual > info%prev_res_dual .or. info%res_primal > info%prev_res_primal)) then
   if (info%ktratio < epsilon(1.0_dp)*100.0_dp .and. &
       (info%prev_gap_abs < set%tol_gap_abs .or. info%prev_gap_rel < set%tol_gap_rel)) then
      info%status = status_insufficient_progress
   end if
   if (info%ktratio < 1.0_dp) then
      if ((info%res_dual > set%tol_feas*100.0_dp .and. &
           info%res_dual > info%prev_res_dual*100.0_dp) .or. &
          (info%res_primal > set%tol_feas*100.0_dp .and. &
           info%res_primal > info%prev_res_primal*100.0_dp)) then
         info%status = status_insufficient_progress
      end if
   end if
end if
if (info%status == status_unsolved) then
   if (set%max_iter == info%iterations) then
      info%status = status_max_iterations
   else if (info%solve_time > set%time_limit) then
      info%status = status_max_time
   end if
end if
done = info%status /= status_unsolved
end function check_termination

subroutine check_convergence(info, r, tol_gap_abs, tol_gap_rel, tol_feas, tol_infeas_abs, &
   tol_infeas_rel, tol_ktratio, solved_status, pinf_status, dinf_status)
type(info_t), intent(inout) :: info
type(residuals_t), intent(in) :: r
real(kind=dp), intent(in) :: tol_gap_abs, tol_gap_rel, tol_feas, tol_infeas_abs, &
   tol_infeas_rel, tol_ktratio
integer, intent(in) :: solved_status, pinf_status, dinf_status
logical :: solved
solved = (info%gap_abs < tol_gap_abs .or. info%gap_rel < tol_gap_rel) .and. &
         info%res_primal < tol_feas .and. info%res_dual < tol_feas
if (info%ktratio <= 1.0_dp .and. solved) then
   info%status = solved_status
else if (info%ktratio > (1.0_dp/tol_ktratio)*1000.0_dp) then
   if (r%dot_bz < -tol_infeas_abs .and. info%res_primal_inf < -tol_infeas_rel*r%dot_bz) then
      info%status = pinf_status
   else if (r%dot_qx < -tol_infeas_abs .and. &
            info%res_dual_inf < -tol_infeas_rel*r%dot_qx) then
      info%status = dinf_status
   end if
end if
end subroutine check_convergence

subroutine save_prev_iterate(info, v, prev)
type(info_t), intent(inout) :: info
type(clarabel_variables), intent(in) :: v
type(clarabel_variables), intent(inout) :: prev
info%prev_cost_primal = info%cost_primal
info%prev_cost_dual = info%cost_dual
info%prev_res_primal = info%res_primal
info%prev_res_dual = info%res_dual
info%prev_gap_abs = info%gap_abs
info%prev_gap_rel = info%gap_rel
prev%x = v%x
prev%s = v%s
prev%z = v%z
prev%tau = v%tau
prev%kappa = v%kappa
end subroutine save_prev_iterate

subroutine reset_to_prev_iterate(info, v, prev)
type(info_t), intent(inout) :: info
type(clarabel_variables), intent(inout) :: v
type(clarabel_variables), intent(in) :: prev
info%cost_primal = info%prev_cost_primal
info%cost_dual = info%prev_cost_dual
info%res_primal = info%prev_res_primal
info%res_dual = info%prev_res_dual
info%gap_abs = info%prev_gap_abs
info%gap_rel = info%prev_gap_rel
v%x = prev%x
v%s = prev%s
v%z = prev%z
v%tau = prev%tau
v%kappa = prev%kappa
end subroutine reset_to_prev_iterate

! ---------------------------------------------------------------------------------------------
! printing
! ---------------------------------------------------------------------------------------------

subroutine print_configuration(data, cc, set, mfull)
type(problem_data), intent(in) :: data
type(composite_cone), intent(in) :: cc
type(clarabel_settings), intent(in) :: set
integer, intent(in) :: mfull
character(len=*), parameter :: names(7) = [character(len=11) :: 'Zero', 'Nonnegative', &
   'SecondOrder', 'Exponential', 'Power', 'GenPower', 'PSDTriangle']
integer :: k, cnt, numel, i
write (output_unit, '(a)') repeat('-', 61)
write (output_unit, '(a)') '           Clarabel (Fortran translation of Clarabel.rs v0.11.1)'
write (output_unit, '(a)') repeat('-', 61)
if (data%presolved) write (output_unit, '(/,a,i0,a)') 'presolve: removed ', &
   mfull - data%m, ' constraints'
write (output_unit, '(/,a)') 'problem:'
write (output_unit, '(a,i0)') '  variables     = ', data%n
write (output_unit, '(a,i0)') '  constraints   = ', data%m
write (output_unit, '(a,i0)') '  nnz(P)        = ', csc_nnz(data%p)
write (output_unit, '(a,i0)') '  nnz(A)        = ', csc_nnz(data%a)
write (output_unit, '(a,i0)') '  cones (total) = ', size(cc%cones)
do k = 1, 7
   cnt = 0
   numel = 0
   do i = 1, size(cc%cones)
      if (cc%cones(i)%kind == k) then
         cnt = cnt + 1
         numel = numel + cc%cones(i)%numel
      end if
   end do
   if (cnt > 0) write (output_unit, '(a,a,a,i0,a,i0)') '    : ', trim(names(k)), ' = ', cnt, &
      ',  numel = ', numel
end do
write (output_unit, '(/,a)') 'settings:'
write (output_unit, '(a)') '  linear algebra: direct / qdldl, precision: 64 bit'
write (output_unit, '(a,i0,a,a)') '  max iter = ', set%max_iter, ',  max step = ', &
   fixed(set%max_step_fraction, 3)
write (output_unit, '(3(a,es8.1))') '  tol_feas = ', set%tol_feas, ', tol_gap_abs = ', &
   set%tol_gap_abs, ', tol_gap_rel = ', set%tol_gap_rel
write (output_unit, '(/,a)') 'iter    pcost        dcost       gap       pres      dres      ' &
   //'k/t        mu       step'
write (output_unit, '(a)') repeat('-', 93)
end subroutine print_configuration

subroutine print_status(info)
type(info_t), intent(in) :: info
character(len=12) :: st
if (info%iterations > 0) then
   write (st, '(es9.2e2)') info%step_length
else
   st = ' ------'
end if
write (output_unit, '(i3,2x,2(sp,es11.4e2,2x),5(ss,es9.2e2,1x),a)') info%iterations, &
   info%cost_primal, info%cost_dual, min(info%gap_abs, info%gap_rel), info%res_primal, &
   info%res_dual, info%ktratio, info%mu, st
end subroutine print_status

end module skf_clarabel
