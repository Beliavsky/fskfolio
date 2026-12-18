!> Public types of the Clarabel solver: cone specifications, settings (Clarabel's
!> DefaultSettings with its defaults), solution and status codes (translation of
!> Clarabel.rs src/solver/implementations/default/{settings,solution}.rs and
!> src/solver/core/{solver.rs,cones/supportedcone.rs}, Apache-2.0).
module skf_clarabel_types
use, intrinsic :: iso_fortran_env, only: int64
use skf_kinds, only: dp
implicit none
private
public :: cone_zero, cone_nonneg, cone_soc, cone_exp, cone_pow, cone_genpow, cone_psd_triangle, &
   cone_spec, clarabel_settings, clarabel_solution, status_name, cone_nvars, &
   zero_cone, nonneg_cone, soc_cone, exp_cone, pow_cone, genpow_cone, psd_triangle_cone, &
   status_unsolved, status_solved, status_primal_infeasible, status_dual_infeasible, &
   status_almost_solved, status_almost_primal_infeasible, status_almost_dual_infeasible, &
   status_max_iterations, status_max_time, status_numerical_error, &
   status_insufficient_progress, clarabel_infinity

! cone kinds (SupportedConeT)
integer, parameter :: cone_zero = 1          !< {0}^dim (equality constraints)
integer, parameter :: cone_nonneg = 2        !< nonnegative orthant of dimension dim
integer, parameter :: cone_soc = 3           !< second-order cone {(t,x): ||x|| <= t}, dim rows
integer, parameter :: cone_exp = 4           !< exponential cone {(x,y,z): y*exp(x/y) <= z}, 3 rows
integer, parameter :: cone_pow = 5           !< power cone {(x,y,z): x^a*y^(1-a) >= |z|}, 3 rows
integer, parameter :: cone_genpow = 6        !< generalized power cone (alphas, dim2)
integer, parameter :: cone_psd_triangle = 7  !< PSD cone of order dim, n(n+1)/2 rows (scaled triu)

! solver status codes (SolverStatus, same numbering as Clarabel)
integer, parameter :: status_unsolved = 0
integer, parameter :: status_solved = 1
integer, parameter :: status_primal_infeasible = 2
integer, parameter :: status_dual_infeasible = 3
integer, parameter :: status_almost_solved = 4
integer, parameter :: status_almost_primal_infeasible = 5
integer, parameter :: status_almost_dual_infeasible = 6
integer, parameter :: status_max_iterations = 7
integer, parameter :: status_max_time = 8
integer, parameter :: status_numerical_error = 9
integer, parameter :: status_insufficient_progress = 10

!> Clarabel's default "infinity" bound: rows of nonnegative cones with b >= this are dropped
real(kind=dp), parameter :: clarabel_infinity = 1.0e20_dp

real(kind=dp), parameter :: inf = transfer(int(z'7FF0000000000000', int64), 1.0_dp)

!> one cone of the product cone K
type :: cone_spec
   integer :: kind = cone_nonneg
   !> number of rows for zero / nonneg / soc, matrix order for psd_triangle, dim2 for genpow
   integer :: dim = 0
   real(kind=dp) :: alpha = 0.5_dp            !< power cone exponent
   real(kind=dp), allocatable :: alphas(:)    !< generalized power cone exponents (sum to 1)
end type cone_spec

!> solver settings with Clarabel's default values
type :: clarabel_settings
   integer :: max_iter = 200
   real(kind=dp) :: time_limit = inf
   logical :: verbose = .true.
   real(kind=dp) :: max_step_fraction = 0.99_dp
   real(kind=dp) :: tol_gap_abs = 1.0e-8_dp
   real(kind=dp) :: tol_gap_rel = 1.0e-8_dp
   real(kind=dp) :: tol_feas = 1.0e-8_dp
   real(kind=dp) :: tol_infeas_abs = 1.0e-8_dp
   real(kind=dp) :: tol_infeas_rel = 1.0e-8_dp
   real(kind=dp) :: tol_ktratio = 1.0e-6_dp
   real(kind=dp) :: reduced_tol_gap_abs = 5.0e-5_dp
   real(kind=dp) :: reduced_tol_gap_rel = 5.0e-5_dp
   real(kind=dp) :: reduced_tol_feas = 1.0e-4_dp
   real(kind=dp) :: reduced_tol_infeas_abs = 5.0e-12_dp
   real(kind=dp) :: reduced_tol_infeas_rel = 5.0e-5_dp
   real(kind=dp) :: reduced_tol_ktratio = 1.0e-4_dp
   logical :: equilibrate_enable = .true.
   integer :: equilibrate_max_iter = 10
   real(kind=dp) :: equilibrate_min_scaling = 1.0e-4_dp
   real(kind=dp) :: equilibrate_max_scaling = 1.0e4_dp
   real(kind=dp) :: linesearch_backtrack_step = 0.8_dp
   real(kind=dp) :: min_switch_step_length = 1.0e-1_dp
   real(kind=dp) :: min_terminate_step_length = 1.0e-4_dp
   integer :: max_threads = 0                       !< accepted, ignored (single threaded)
   logical :: direct_kkt_solver = .true.
   character(len=16) :: direct_solve_method = 'auto' !< accepted; QDLDL is always used
   logical :: static_regularization_enable = .true.
   real(kind=dp) :: static_regularization_constant = 1.0e-8_dp
   real(kind=dp) :: static_regularization_proportional = epsilon(1.0_dp)**2
   logical :: dynamic_regularization_enable = .true.
   real(kind=dp) :: dynamic_regularization_eps = 1.0e-13_dp
   real(kind=dp) :: dynamic_regularization_delta = 2.0e-7_dp
   logical :: iterative_refinement_enable = .true.
   real(kind=dp) :: iterative_refinement_reltol = 1.0e-13_dp
   real(kind=dp) :: iterative_refinement_abstol = 1.0e-12_dp
   integer :: iterative_refinement_max_iter = 10
   real(kind=dp) :: iterative_refinement_stop_ratio = 5.0_dp
   logical :: presolve_enable = .true.
   logical :: input_sparse_dropzeros = .false.
   !> accepted for compatibility; chordal decomposition is not implemented
   logical :: chordal_decomposition_enable = .true.
end type clarabel_settings

!> solution returned by clarabel_solve
type :: clarabel_solution
   real(kind=dp), allocatable :: x(:)   !< primal solution
   real(kind=dp), allocatable :: z(:)   !< dual solution (in the dual cone)
   real(kind=dp), allocatable :: s(:)   !< slacks (in the primal cone)
   integer :: status = status_unsolved
   real(kind=dp) :: obj_val = 0.0_dp
   real(kind=dp) :: obj_val_dual = 0.0_dp
   integer :: iterations = 0
   real(kind=dp) :: solve_time = 0.0_dp !< seconds, including setup
   real(kind=dp) :: r_prim = 0.0_dp
   real(kind=dp) :: r_dual = 0.0_dp
end type clarabel_solution

contains

!> Clarabel's name of a status code
function status_name(status) result(name)
integer, intent(in) :: status
character(len=:), allocatable :: name
select case (status)
case (status_unsolved)
   name = 'Unsolved'
case (status_solved)
   name = 'Solved'
case (status_primal_infeasible)
   name = 'PrimalInfeasible'
case (status_dual_infeasible)
   name = 'DualInfeasible'
case (status_almost_solved)
   name = 'AlmostSolved'
case (status_almost_primal_infeasible)
   name = 'AlmostPrimalInfeasible'
case (status_almost_dual_infeasible)
   name = 'AlmostDualInfeasible'
case (status_max_iterations)
   name = 'MaxIterations'
case (status_max_time)
   name = 'MaxTime'
case (status_numerical_error)
   name = 'NumericalError'
case (status_insufficient_progress)
   name = 'InsufficientProgress'
case default
   name = 'Unknown'
end select
end function status_name

!> number of rows of the constraint occupied by a cone
pure integer function cone_nvars(c)
type(cone_spec), intent(in) :: c
select case (c%kind)
case (cone_exp, cone_pow)
   cone_nvars = 3
case (cone_psd_triangle)
   cone_nvars = c%dim*(c%dim + 1)/2
case (cone_genpow)
   cone_nvars = c%dim
   if (allocated(c%alphas)) cone_nvars = size(c%alphas) + c%dim
case default
   cone_nvars = c%dim
end select
end function cone_nvars

type(cone_spec) function zero_cone(n) result(c)
integer, intent(in) :: n
c%kind = cone_zero
c%dim = n
end function zero_cone

type(cone_spec) function nonneg_cone(n) result(c)
integer, intent(in) :: n
c%kind = cone_nonneg
c%dim = n
end function nonneg_cone

type(cone_spec) function soc_cone(n) result(c)
integer, intent(in) :: n
c%kind = cone_soc
c%dim = n
end function soc_cone

type(cone_spec) function exp_cone() result(c)
c%kind = cone_exp
c%dim = 3
end function exp_cone

type(cone_spec) function pow_cone(alpha) result(c)
real(kind=dp), intent(in) :: alpha
c%kind = cone_pow
c%dim = 3
c%alpha = alpha
end function pow_cone

!> generalized power cone {(u,w): prod(u_i^alpha_i) >= ||w||}, u of size(alphas), w of dim2
type(cone_spec) function genpow_cone(alphas, dim2) result(c)
real(kind=dp), intent(in) :: alphas(:)
integer, intent(in) :: dim2
c%kind = cone_genpow
c%dim = dim2
c%alphas = alphas
end function genpow_cone

!> PSD cone of order n in Clarabel's scaled upper-triangular (column-major) vectorization
type(cone_spec) function psd_triangle_cone(n) result(c)
integer, intent(in) :: n
c%kind = cone_psd_triangle
c%dim = n
end function psd_triangle_cone

end module skf_clarabel_types
