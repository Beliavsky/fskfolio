!> Cones of the Clarabel interior-point solver: zero, nonnegative, second-order, exponential,
!> power, generalized power and PSD (scaled triangle) cones and their composite (product).
!> Nesterov-Todd scaling for the symmetric cones; primal-dual (BFGS-type) or dual scaling,
!> third-order correction and barrier-based line search support for the nonsymmetric cones.
!> Translation of Clarabel.rs src/solver/core/cones (Apache-2.0).
module skf_clarabel_cones
use skf_kinds, only: dp, pos_inf, neg_inf
use skf_clarabel_types, only: cone_spec, cone_zero, cone_nonneg, cone_soc, cone_exp, cone_pow, &
   cone_genpow, cone_psd_triangle
use skf_clarabel_dense, only: dense_cholesky, dense_eigvals_sym, dense_svd, svec_to_mat, &
   mat_to_svec
implicit none
private
public :: cone_t, composite_cone, composite_new, cones_collapse, scaling_primal_dual, &
   scaling_dual, primal_cone, dual_cone, &
   cc_allows_primal_dual_scaling, cc_rectify_equilibration, cc_margins, cc_scaled_unit_shift, &
   cc_unit_initialization, cc_set_identity_scaling, cc_update_scaling, cc_get_hs, cc_mul_hs, &
   cc_affine_ds, cc_combined_ds_shift, cc_delta_s_from_delta_z_offset, cc_step_length, &
   cc_compute_barrier, cone_hs_is_diagonal, cone_is_sparse_expandable, cone_numel

integer, parameter :: scaling_primal_dual = 1, scaling_dual = 2
integer, parameter :: primal_cone = 1, dual_cone = 2
integer, parameter :: soc_no_expansion_max_size = 4
real(kind=dp), parameter :: sqrt2 = 1.4142135623730950488_dp
real(kind=dp), parameter :: frac_1_sqrt_2 = 0.7071067811865475244_dp
real(kind=dp), parameter :: pi = 3.1415926535897932385_dp
real(kind=dp), parameter :: eps = epsilon(1.0_dp)

!> state of one cone
type :: cone_t
   integer :: kind = cone_nonneg
   integer :: numel = 0          !< number of rows
   integer :: n = 0              !< PSD matrix order
   ! nonnegative and second-order cones
   real(kind=dp), allocatable :: w(:), lam(:)
   real(kind=dp) :: eta = 0.0_dp
   logical :: sparse = .false.   !< SOC with sparse expansion of W'W
   real(kind=dp), allocatable :: su(:), sv(:)
   real(kind=dp) :: sd = 1.0_dp
   ! PSD cone
   real(kind=dp), allocatable :: r(:, :), rinv(:, :), hs(:, :), lisqrt(:)
   ! exponential and power cones (packed upper triangles)
   real(kind=dp) :: alpha = 0.5_dp
   real(kind=dp) :: h_dual(6) = 0.0_dp, hs3(6) = 0.0_dp, grad3(3) = 0.0_dp, z3(3) = 0.0_dp
   ! generalized power cone
   integer :: dim1 = 0, dim2 = 0
   real(kind=dp), allocatable :: alphas(:), ggrad(:), gz(:), gp(:), gq(:), gr(:), gd1(:)
   real(kind=dp) :: gmu = 1.0_dp, gd2 = 0.0_dp, gpsi = 1.0_dp
end type cone_t

!> product of cones
type :: composite_cone
   type(cone_t), allocatable :: cones(:)
   integer :: numel = 0, degree = 0
   integer, allocatable :: rng_start(:), rng_end(:)  !< rows of each cone
   integer, allocatable :: blk_start(:), blk_end(:)  !< entries of each cone in the Hs blocks
   logical :: is_symmetric = .true.
end type composite_cone

contains

! ---------------------------------------------------------------------------------------------
! construction
! ---------------------------------------------------------------------------------------------

!> merge consecutive nonnegative cones (and SOC / PSD cones of dimension 1) and drop empty
!> cones (SupportedConeT::new_collapsed)
function cones_collapse(specs) result(out)
type(cone_spec), intent(in) :: specs(:)
type(cone_spec), allocatable :: out(:)
integer :: i, nout
logical :: in_nn
allocate (out(size(specs)))
nout = 0
in_nn = .false.
do i = 1, size(specs)
   if (spec_nvars(specs(i)) == 0) cycle
   if (is_nn_like(specs(i))) then
      if (in_nn) then
         out(nout)%dim = out(nout)%dim + spec_nvars(specs(i))
      else
         nout = nout + 1
         out(nout)%kind = cone_nonneg
         out(nout)%dim = spec_nvars(specs(i))
         in_nn = .true.
      end if
   else
      nout = nout + 1
      out(nout) = specs(i)
      in_nn = .false.
   end if
end do
out = out(1:nout)
end function cones_collapse

logical function is_nn_like(c)
type(cone_spec), intent(in) :: c
is_nn_like = c%kind == cone_nonneg .or. (c%kind == cone_soc .and. c%dim == 1) .or. &
             (c%kind == cone_psd_triangle .and. c%dim == 1)
end function is_nn_like

pure integer function spec_nvars(c)
type(cone_spec), intent(in) :: c
select case (c%kind)
case (cone_exp, cone_pow)
   spec_nvars = 3
case (cone_psd_triangle)
   spec_nvars = c%dim*(c%dim + 1)/2
case (cone_genpow)
   spec_nvars = c%dim
   if (allocated(c%alphas)) spec_nvars = c%dim + size(c%alphas)
case default
   spec_nvars = c%dim
end select
end function spec_nvars

!> composite cone from (collapsed) specifications
subroutine composite_new(cc, specs)
type(composite_cone), intent(out) :: cc
type(cone_spec), intent(in) :: specs(:)
integer :: i, nc, start, bstart, nb
nc = size(specs)
allocate (cc%cones(nc), cc%rng_start(nc), cc%rng_end(nc), cc%blk_start(nc), cc%blk_end(nc))
start = 1
bstart = 1
cc%is_symmetric = .true.
cc%degree = 0
do i = 1, nc
   call cone_new(cc%cones(i), specs(i))
   cc%is_symmetric = cc%is_symmetric .and. cone_is_symmetric(cc%cones(i))
   cc%degree = cc%degree + cone_degree(cc%cones(i))
   cc%rng_start(i) = start
   cc%rng_end(i) = start + cc%cones(i)%numel - 1
   start = start + cc%cones(i)%numel
   if (cone_hs_is_diagonal(cc%cones(i))) then
      nb = cc%cones(i)%numel
   else
      nb = cc%cones(i)%numel*(cc%cones(i)%numel + 1)/2
   end if
   cc%blk_start(i) = bstart
   cc%blk_end(i) = bstart + nb - 1
   bstart = bstart + nb
end do
cc%numel = start - 1
end subroutine composite_new

subroutine cone_new(c, spec)
type(cone_t), intent(out) :: c
type(cone_spec), intent(in) :: spec
integer :: d, bm
c%kind = spec%kind
c%numel = spec_nvars(spec)
d = c%numel
select case (c%kind)
case (cone_nonneg)
   allocate (c%w(d), c%lam(d))
   c%w = 0.0_dp
   c%lam = 0.0_dp
case (cone_soc)
   if (d < 2) error stop 'clarabel: second-order cone of dimension < 2'
   allocate (c%w(d), c%lam(d))
   c%w = 0.0_dp
   c%lam = 0.0_dp
   c%eta = 0.0_dp
   if (d > soc_no_expansion_max_size) then
      c%sparse = .true.
      allocate (c%su(d), c%sv(d))
      c%su = 0.0_dp
      c%sv = 0.0_dp
      c%sd = 1.0_dp
   end if
case (cone_psd_triangle)
   c%n = spec%dim
   bm = d
   allocate (c%r(c%n, c%n), c%rinv(c%n, c%n), c%hs(bm, bm), c%lam(c%n), c%lisqrt(c%n))
   c%r = 0.0_dp
   c%rinv = 0.0_dp
   c%hs = 0.0_dp
   c%lam = 0.0_dp
   c%lisqrt = 0.0_dp
case (cone_exp)
case (cone_pow)
   c%alpha = spec%alpha
   if (.not. (c%alpha > 0.0_dp .and. c%alpha < 1.0_dp)) &
      error stop 'clarabel: power cone exponent must be in (0,1)'
case (cone_genpow)
   if (.not. allocated(spec%alphas)) error stop 'clarabel: generalized power cone needs alphas'
   c%alphas = spec%alphas
   c%dim1 = size(spec%alphas)
   c%dim2 = spec%dim
   if (any(c%alphas <= 0.0_dp)) error stop 'clarabel: generalized power cone alphas must be > 0'
   if (abs(1.0_dp - sum(c%alphas)) >= eps*c%dim1*0.5_dp) &
      error stop 'clarabel: generalized power cone alphas must sum to 1'
   allocate (c%ggrad(d), c%gz(d), c%gp(d), c%gq(c%dim1), c%gr(c%dim2), c%gd1(c%dim1))
   c%ggrad = 0.0_dp
   c%gz = 0.0_dp
   c%gp = 0.0_dp
   c%gq = 0.0_dp
   c%gr = 0.0_dp
   c%gd1 = 0.0_dp
   c%gmu = 1.0_dp
   c%gd2 = 0.0_dp
   c%gpsi = 1.0_dp/sum(c%alphas**2)
end select
end subroutine cone_new

! ---------------------------------------------------------------------------------------------
! simple properties
! ---------------------------------------------------------------------------------------------

pure integer function cone_numel(c)
type(cone_t), intent(in) :: c
cone_numel = c%numel
end function cone_numel

pure integer function cone_degree(c)
type(cone_t), intent(in) :: c
select case (c%kind)
case (cone_zero)
   cone_degree = 0
case (cone_nonneg)
   cone_degree = c%numel
case (cone_soc)
   cone_degree = 1
case (cone_exp, cone_pow)
   cone_degree = 3
case (cone_genpow)
   cone_degree = c%dim1 + 1
case (cone_psd_triangle)
   cone_degree = c%n
case default
   cone_degree = 0
end select
end function cone_degree

pure logical function cone_is_symmetric(c)
type(cone_t), intent(in) :: c
cone_is_symmetric = any(c%kind == [cone_zero, cone_nonneg, cone_soc, cone_psd_triangle])
end function cone_is_symmetric

pure logical function cone_is_sparse_expandable(c)
type(cone_t), intent(in) :: c
cone_is_sparse_expandable = (c%kind == cone_soc .and. c%sparse) .or. c%kind == cone_genpow
end function cone_is_sparse_expandable

pure logical function cone_hs_is_diagonal(c)
type(cone_t), intent(in) :: c
select case (c%kind)
case (cone_zero, cone_nonneg, cone_genpow)
   cone_hs_is_diagonal = .true.
case (cone_soc)
   cone_hs_is_diagonal = c%sparse
case default
   cone_hs_is_diagonal = .false.
end select
end function cone_hs_is_diagonal

logical function cc_allows_primal_dual_scaling(cc)
type(composite_cone), intent(in) :: cc
integer :: i
cc_allows_primal_dual_scaling = .true.
do i = 1, size(cc%cones)
   if (cc%cones(i)%kind == cone_genpow) cc_allows_primal_dual_scaling = .false.
end do
end function cc_allows_primal_dual_scaling

! ---------------------------------------------------------------------------------------------
! composite operations (loops over the cones)
! ---------------------------------------------------------------------------------------------

!> delta(i) such that e .* delta is constant on cones that need scalar equilibration
logical function cc_rectify_equilibration(cc, delta, e) result(any_changed)
type(composite_cone), intent(in) :: cc
real(kind=dp), intent(inout) :: delta(:)
real(kind=dp), intent(in) :: e(:)
integer :: i, a, b
any_changed = .false.
delta = 1.0_dp
do i = 1, size(cc%cones)
   a = cc%rng_start(i)
   b = cc%rng_end(i)
   select case (cc%cones(i)%kind)
   case (cone_zero, cone_nonneg)
   case default
      if (b >= a) then
         delta(a:b) = (sum(e(a:b))/(b - a + 1))/e(a:b)
      end if
      any_changed = .true.
   end select
end do
end function cc_rectify_equilibration

subroutine cc_margins(cc, z, alpha, beta)
type(composite_cone), intent(inout) :: cc
real(kind=dp), intent(inout) :: z(:)
real(kind=dp), intent(out) :: alpha, beta
real(kind=dp) :: ai, bi
integer :: i
alpha = huge(1.0_dp)
beta = 0.0_dp
do i = 1, size(cc%cones)
   call cone_margins(cc%cones(i), z(cc%rng_start(i):cc%rng_end(i)), ai, bi)
   alpha = min(alpha, ai)
   beta = beta + bi
end do
end subroutine cc_margins

subroutine cc_scaled_unit_shift(cc, z, alpha, pd)
type(composite_cone), intent(in) :: cc
real(kind=dp), intent(inout) :: z(:)
real(kind=dp), intent(in) :: alpha
integer, intent(in) :: pd
integer :: i
do i = 1, size(cc%cones)
   call cone_scaled_unit_shift(cc%cones(i), z(cc%rng_start(i):cc%rng_end(i)), alpha, pd)
end do
end subroutine cc_scaled_unit_shift

subroutine cc_unit_initialization(cc, z, s)
type(composite_cone), intent(in) :: cc
real(kind=dp), intent(inout) :: z(:), s(:)
integer :: i, a, b
do i = 1, size(cc%cones)
   a = cc%rng_start(i)
   b = cc%rng_end(i)
   call cone_unit_initialization(cc%cones(i), z(a:b), s(a:b))
end do
end subroutine cc_unit_initialization

subroutine cc_set_identity_scaling(cc)
type(composite_cone), intent(inout) :: cc
integer :: i
do i = 1, size(cc%cones)
   call cone_set_identity_scaling(cc%cones(i))
end do
end subroutine cc_set_identity_scaling

logical function cc_update_scaling(cc, s, z, mu, strategy) result(ok)
type(composite_cone), intent(inout) :: cc
real(kind=dp), intent(in) :: s(:), z(:), mu
integer, intent(in) :: strategy
integer :: i, a, b
ok = .true.
do i = 1, size(cc%cones)
   a = cc%rng_start(i)
   b = cc%rng_end(i)
   ok = cone_update_scaling(cc%cones(i), s(a:b), z(a:b), mu, strategy)
   if (.not. ok) return
end do
end function cc_update_scaling

subroutine cc_get_hs(cc, hsblock)
type(composite_cone), intent(in) :: cc
real(kind=dp), intent(inout) :: hsblock(:)
integer :: i
do i = 1, size(cc%cones)
   call cone_get_hs(cc%cones(i), hsblock(cc%blk_start(i):cc%blk_end(i)))
end do
end subroutine cc_get_hs

subroutine cc_mul_hs(cc, y, x, work)
type(composite_cone), intent(inout) :: cc
real(kind=dp), intent(inout) :: y(:), work(:)
real(kind=dp), intent(in) :: x(:)
integer :: i, a, b
do i = 1, size(cc%cones)
   a = cc%rng_start(i)
   b = cc%rng_end(i)
   call cone_mul_hs(cc%cones(i), y(a:b), x(a:b), work(a:b))
end do
end subroutine cc_mul_hs

subroutine cc_affine_ds(cc, ds, s)
type(composite_cone), intent(in) :: cc
real(kind=dp), intent(inout) :: ds(:)
real(kind=dp), intent(in) :: s(:)
integer :: i, a, b
do i = 1, size(cc%cones)
   a = cc%rng_start(i)
   b = cc%rng_end(i)
   call cone_affine_ds(cc%cones(i), ds(a:b), s(a:b))
end do
end subroutine cc_affine_ds

subroutine cc_combined_ds_shift(cc, shift, step_z, step_s, sigma_mu)
type(composite_cone), intent(inout) :: cc
real(kind=dp), intent(inout) :: shift(:), step_z(:), step_s(:)
real(kind=dp), intent(in) :: sigma_mu
integer :: i, a, b
do i = 1, size(cc%cones)
   a = cc%rng_start(i)
   b = cc%rng_end(i)
   call cone_combined_ds_shift(cc%cones(i), shift(a:b), step_z(a:b), step_s(a:b), sigma_mu)
end do
end subroutine cc_combined_ds_shift

subroutine cc_delta_s_from_delta_z_offset(cc, out, ds, work, z)
type(composite_cone), intent(inout) :: cc
real(kind=dp), intent(inout) :: out(:), work(:)
real(kind=dp), intent(in) :: ds(:), z(:)
integer :: i, a, b
do i = 1, size(cc%cones)
   a = cc%rng_start(i)
   b = cc%rng_end(i)
   call cone_ds_from_dz_offset(cc%cones(i), out(a:b), ds(a:b), work(a:b), z(a:b))
end do
end subroutine cc_delta_s_from_delta_z_offset

!> maximum step length (symmetric cones first, then nonsymmetric ones)
subroutine cc_step_length(cc, dz, ds, z, s, alpha_max, backtrack_step, alpha_min, az, as)
type(composite_cone), intent(inout) :: cc
real(kind=dp), intent(in) :: dz(:), ds(:), z(:), s(:), alpha_max, backtrack_step, alpha_min
real(kind=dp), intent(out) :: az, as
real(kind=dp) :: alpha
alpha = alpha_max
alpha = inner(alpha, .true.)
if (.not. cc%is_symmetric) alpha = min(alpha, 1.0_dp - sqrt(eps))
alpha = inner(alpha, .false.)
az = alpha
as = alpha
contains
real(kind=dp) function inner(a0, symcond) result(a)
real(kind=dp), intent(in) :: a0
logical, intent(in) :: symcond
real(kind=dp) :: nz, ns
integer :: i, lo, hi
a = a0
do i = 1, size(cc%cones)
   if (cone_is_symmetric(cc%cones(i)) .neqv. symcond) cycle
   lo = cc%rng_start(i)
   hi = cc%rng_end(i)
   call cone_step_length(cc%cones(i), dz(lo:hi), ds(lo:hi), z(lo:hi), s(lo:hi), a, &
      backtrack_step, alpha_min, nz, ns)
   a = min(a, min(nz, ns))
end do
end function inner
end subroutine cc_step_length

real(kind=dp) function cc_compute_barrier(cc, z, s, dz, ds, alpha) result(barrier)
type(composite_cone), intent(inout) :: cc
real(kind=dp), intent(in) :: z(:), s(:), dz(:), ds(:), alpha
integer :: i, a, b
barrier = 0.0_dp
do i = 1, size(cc%cones)
   a = cc%rng_start(i)
   b = cc%rng_end(i)
   barrier = barrier + cone_compute_barrier(cc%cones(i), z(a:b), s(a:b), dz(a:b), ds(a:b), alpha)
end do
end function cc_compute_barrier

! ---------------------------------------------------------------------------------------------
! per-cone dispatch
! ---------------------------------------------------------------------------------------------

subroutine cone_margins(c, z, alpha, beta)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(inout) :: z(:)
real(kind=dp), intent(out) :: alpha, beta
real(kind=dp), allocatable :: zm(:, :), e(:)
select case (c%kind)
case (cone_zero)
   alpha = huge(1.0_dp)
   beta = 0.0_dp
case (cone_nonneg)
   alpha = minval(z)
   beta = sum(max(z, 0.0_dp))
case (cone_soc)
   alpha = z(1) - stable_norm(z(2:))
   beta = max(0.0_dp, alpha)
case (cone_psd_triangle)
   if (size(z) == 0) then
      alpha = huge(1.0_dp)
      beta = 0.0_dp
   else
      allocate (zm(c%n, c%n), e(c%n))
      call svec_to_mat(zm, z)
      call dense_eigvals_sym(zm, e)
      alpha = minval(e)
      beta = sum(max(e, 0.0_dp))
   end if
case default
   error stop 'clarabel: margins called for a nonsymmetric cone'
end select
end subroutine cone_margins

subroutine cone_scaled_unit_shift(c, z, alpha, pd)
type(cone_t), intent(in) :: c
real(kind=dp), intent(inout) :: z(:)
real(kind=dp), intent(in) :: alpha
integer, intent(in) :: pd
integer :: k
select case (c%kind)
case (cone_zero)
   if (pd == primal_cone) z = 0.0_dp
case (cone_nonneg)
   z = z + alpha
case (cone_soc)
   z(1) = z(1) + alpha
case (cone_psd_triangle)
   do k = 1, c%n
      z(k*(k + 1)/2) = z(k*(k + 1)/2) + alpha
   end do
case default
   error stop 'clarabel: scaled_unit_shift called for a nonsymmetric cone'
end select
end subroutine cone_scaled_unit_shift

subroutine cone_unit_initialization(c, z, s)
type(cone_t), intent(in) :: c
real(kind=dp), intent(inout) :: z(:), s(:)
select case (c%kind)
case (cone_zero)
   s = 0.0_dp
   z = 0.0_dp
case (cone_nonneg)
   s = 1.0_dp
   z = 1.0_dp
case (cone_soc, cone_psd_triangle)
   s = 0.0_dp
   z = 0.0_dp
   call cone_scaled_unit_shift(c, s, 1.0_dp, primal_cone)
   call cone_scaled_unit_shift(c, z, 1.0_dp, dual_cone)
case (cone_exp)
   s(1) = -1.051383945322714_dp
   s(2) = 0.556409619469370_dp
   s(3) = 1.258967884768947_dp
   z = s
case (cone_pow)
   s(1) = sqrt(1.0_dp + c%alpha)
   s(2) = sqrt(1.0_dp + (1.0_dp - c%alpha))
   s(3) = 0.0_dp
   z = s
case (cone_genpow)
   s(1:c%dim1) = sqrt(1.0_dp + c%alphas)
   s(c%dim1 + 1:) = 0.0_dp
   z = s
end select
end subroutine cone_unit_initialization

subroutine cone_set_identity_scaling(c)
type(cone_t), intent(inout) :: c
integer :: i
select case (c%kind)
case (cone_nonneg)
   c%w = 1.0_dp
case (cone_soc)
   c%w = 0.0_dp
   c%w(1) = 1.0_dp
   c%eta = 1.0_dp
   if (c%sparse) then
      c%sd = 0.5_dp
      c%su = 0.0_dp
      c%su(1) = frac_1_sqrt_2
      c%sv = 0.0_dp
   end if
case (cone_psd_triangle)
   c%r = 0.0_dp
   c%rinv = 0.0_dp
   c%hs = 0.0_dp
   do i = 1, c%n
      c%r(i, i) = 1.0_dp
      c%rinv(i, i) = 1.0_dp
   end do
   do i = 1, size(c%hs, 1)
      c%hs(i, i) = 1.0_dp
   end do
case (cone_zero)
case default
   error stop 'clarabel: identity scaling for a nonsymmetric cone'
end select
end subroutine cone_set_identity_scaling

logical function cone_update_scaling(c, s, z, mu, strategy) result(ok)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(in) :: s(:), z(:), mu
integer, intent(in) :: strategy
ok = .true.
select case (c%kind)
case (cone_zero)
case (cone_nonneg)
   c%lam = sqrt(s*z)
   c%w = sqrt(s/z)
case (cone_soc)
   ok = soc_update_scaling(c, s, z)
case (cone_psd_triangle)
   ok = psd_update_scaling(c, s, z)
case (cone_exp, cone_pow)
   call update_dual_grad_h3(c, z)
   call update_hs3(c, s, z, mu, strategy)
   c%z3 = z
case (cone_genpow)
   call genpow_update_dual_grad_h(c, z)
   c%gmu = mu
   c%gz = z
end select
end function cone_update_scaling

subroutine cone_get_hs(c, hsblock)
type(cone_t), intent(in) :: c
real(kind=dp), intent(inout) :: hsblock(:)
integer :: col, row, hidx
select case (c%kind)
case (cone_zero)
   hsblock = 0.0_dp
case (cone_nonneg)
   hsblock = c%w*c%w
case (cone_soc)
   if (c%sparse) then
      hsblock = c%eta*c%eta
      hsblock(1) = hsblock(1)*c%sd
   else
      hsblock(1) = (sqrt2*c%w(1) - 1.0_dp)*(sqrt2*c%w(1) + 1.0_dp)
      hidx = 2
      do col = 2, c%numel
         do row = 1, col
            hsblock(hidx) = 2.0_dp*c%w(row)*c%w(col)
            hidx = hidx + 1
         end do
         hsblock(hidx - 1) = hsblock(hidx - 1) + 1.0_dp
      end do
      hsblock = hsblock*(c%eta*c%eta)
   end if
case (cone_psd_triangle)
   hidx = 0
   do col = 1, size(c%hs, 2)
      do row = 1, col
         hidx = hidx + 1
         hsblock(hidx) = c%hs(row, col)
      end do
   end do
case (cone_exp, cone_pow)
   hsblock = c%hs3
case (cone_genpow)
   hsblock(1:c%dim1) = c%gmu*c%gd1
   hsblock(c%dim1 + 1:) = c%gmu*c%gd2
end select
end subroutine cone_get_hs

subroutine cone_mul_hs(c, y, x, work)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(inout) :: y(:), work(:)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: cc, coef_p, coef_q, coef_r
integer :: d1
select case (c%kind)
case (cone_zero)
   y = 0.0_dp
case (cone_nonneg)
   y = c%w*(c%w*x)
case (cone_soc)
   cc = dot_product(c%w, x)*2.0_dp
   y = x
   y(1) = -x(1)
   y = cc*c%w + y
   y = y*(c%eta*c%eta)
case (cone_psd_triangle)
   call psd_mul_wx(c%n, .false., work, x, 1.0_dp, 0.0_dp, c%r)
   call psd_mul_wx(c%n, .true., y, work, 1.0_dp, 0.0_dp, c%r)
case (cone_exp, cone_pow)
   call sym3_mul(c%hs3, y, x)
case (cone_genpow)
   d1 = c%dim1
   coef_p = dot_product(c%gp, x)
   coef_q = dot_product(c%gq, x(1:d1))
   coef_r = dot_product(c%gr, x(d1 + 1:))
   y(1:d1) = c%gd1*x(1:d1) - coef_q*c%gq
   y(d1 + 1:) = c%gd2*x(d1 + 1:) - coef_r*c%gr
   y = coef_p*c%gp + y
   y = y*c%gmu
end select
end subroutine cone_mul_hs

subroutine cone_affine_ds(c, ds, s)
type(cone_t), intent(in) :: c
real(kind=dp), intent(inout) :: ds(:)
real(kind=dp), intent(in) :: s(:)
integer :: k
select case (c%kind)
case (cone_zero)
   ds = 0.0_dp
case (cone_nonneg)
   ds = c%lam*c%lam
case (cone_soc)
   call soc_circ_op(ds, c%lam, c%lam)
case (cone_psd_triangle)
   ds = 0.0_dp
   do k = 1, c%n
      ds(k*(k + 1)/2) = c%lam(k)*c%lam(k)
   end do
case default
   ds = s
end select
end subroutine cone_affine_ds

subroutine cone_combined_ds_shift(c, shift, step_z, step_s, sigma_mu)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(inout) :: shift(:), step_z(:), step_s(:)
real(kind=dp), intent(in) :: sigma_mu
real(kind=dp) :: eta(3)
select case (c%kind)
case (cone_zero)
   shift = 0.0_dp
case (cone_nonneg, cone_soc, cone_psd_triangle)
   ! shift = W^{-T}ds o W dz - sigma*mu*e
   shift = step_z
   call sym_mul_w(c, .false., step_z, shift)
   shift = step_s
   call sym_mul_winv(c, .true., step_s, shift)
   call sym_circ_op(c, shift, step_s, step_z)
   call cone_scaled_unit_shift(c, shift, -sigma_mu, primal_cone)
case (cone_exp, cone_pow)
   call higher_correction3(c, eta, step_s, step_z)
   shift = c%grad3*sigma_mu - eta
case (cone_genpow)
   shift = c%ggrad*sigma_mu
end select
end subroutine cone_combined_ds_shift

subroutine cone_ds_from_dz_offset(c, out, ds, work, z)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(inout) :: out(:), work(:)
real(kind=dp), intent(in) :: ds(:), z(:)
real(kind=dp) :: resz, l1ds1, w1ds1, cc
integer :: i
select case (c%kind)
case (cone_zero)
   out = 0.0_dp
case (cone_nonneg)
   out = ds/z
case (cone_soc)
   resz = soc_residual(z)
   l1ds1 = dot_product(c%lam(2:), ds(2:))
   w1ds1 = dot_product(c%w(2:), ds(2:))
   out = -z
   out(1) = z(1)
   cc = c%lam(1)*ds(1) - l1ds1
   out = out*(cc/resz)
   out(1) = out(1) + c%eta*w1ds1
   do i = 2, size(out)
      out(i) = out(i) + c%eta*(ds(i) + w1ds1/(1.0_dp + c%w(1))*c%w(i))
   end do
   out = out*(1.0_dp/c%lam(1))
case (cone_psd_triangle)
   call psd_lambda_inv_circ_op(c, work, ds)
   call psd_mul_wx(c%n, .true., out, work, 1.0_dp, 0.0_dp, c%r)
case default
   out = ds
end select
end subroutine cone_ds_from_dz_offset

subroutine cone_step_length(c, dz, ds, z, s, alpha_max, backtrack_step, alpha_min, az, as)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(in) :: dz(:), ds(:), z(:), s(:), alpha_max, backtrack_step, alpha_min
real(kind=dp), intent(out) :: az, as
real(kind=dp), allocatable :: d(:)
integer :: i
select case (c%kind)
case (cone_zero)
   az = alpha_max
   as = alpha_max
case (cone_nonneg)
   az = alpha_max
   as = alpha_max
   do i = 1, size(z)
      if (dz(i) < 0.0_dp) az = min(az, -z(i)/dz(i))
      if (ds(i) < 0.0_dp) as = min(as, -s(i)/ds(i))
   end do
case (cone_soc)
   az = soc_step_length_component(z, dz, alpha_max)
   as = soc_step_length_component(s, ds, alpha_max)
case (cone_psd_triangle)
   allocate (d(size(dz)))
   call psd_mul_wx(c%n, .false., d, dz, 1.0_dp, 0.0_dp, c%r)
   az = psd_step_length_component(c, d, alpha_max)
   call psd_mul_wx(c%n, .true., d, ds, 1.0_dp, 0.0_dp, c%rinv)
   as = psd_step_length_component(c, d, alpha_max)
case default
   az = backtrack_search(c, dz, z, alpha_max, alpha_min, backtrack_step, .false.)
   as = backtrack_search(c, ds, s, alpha_max, alpha_min, backtrack_step, .true.)
end select
end subroutine cone_step_length

real(kind=dp) function cone_compute_barrier(c, z, s, dz, ds, alpha) result(barrier)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(in) :: z(:), s(:), dz(:), ds(:), alpha
real(kind=dp) :: res_s, res_z
integer :: i
barrier = 0.0_dp
select case (c%kind)
case (cone_zero)
case (cone_nonneg)
   do i = 1, size(z)
      barrier = barrier - logsafe((s(i) + alpha*ds(i))*(z(i) + alpha*dz(i)))
   end do
case (cone_soc)
   res_s = soc_residual(s + alpha*ds)
   res_z = soc_residual(z + alpha*dz)
   if (res_s > 0.0_dp .and. res_z > 0.0_dp) then
      barrier = -logsafe(res_s*res_z)*0.5_dp
   else
      barrier = pos_inf()
   end if
case (cone_psd_triangle)
   barrier = barrier - psd_logdet_barrier(c, z, dz, alpha)
   barrier = barrier - psd_logdet_barrier(c, s, ds, alpha)
case default
   barrier = barrier_dual(c, z + alpha*dz) + barrier_primal(c, s + alpha*ds)
end select
end function cone_compute_barrier

! ---------------------------------------------------------------------------------------------
! symmetric cone helpers
! ---------------------------------------------------------------------------------------------

!> y = W*x (transpose ignored except for the PSD cone)
subroutine sym_mul_w(c, transp, y, x)
type(cone_t), intent(in) :: c
logical, intent(in) :: transp
real(kind=dp), intent(inout) :: y(:)
real(kind=dp), intent(in) :: x(:)
select case (c%kind)
case (cone_nonneg)
   y = x*c%w
case (cone_soc)
   call soc_mul_w_inner(y, x, c%w, c%eta)
case (cone_psd_triangle)
   call psd_mul_wx(c%n, transp, y, x, 1.0_dp, 0.0_dp, c%r)
end select
end subroutine sym_mul_w

!> y = W^{-1}*x
subroutine sym_mul_winv(c, transp, y, x)
type(cone_t), intent(in) :: c
logical, intent(in) :: transp
real(kind=dp), intent(inout) :: y(:)
real(kind=dp), intent(in) :: x(:)
select case (c%kind)
case (cone_nonneg)
   y = x/c%w
case (cone_soc)
   call soc_mul_winv_inner(y, x, c%w, c%eta)
case (cone_psd_triangle)
   call psd_mul_wx(c%n, transp, y, x, 1.0_dp, 0.0_dp, c%rinv)
end select
end subroutine sym_mul_winv

!> Jordan product x = y o z
subroutine sym_circ_op(c, x, y, z)
type(cone_t), intent(in) :: c
real(kind=dp), intent(inout) :: x(:)
real(kind=dp), intent(in) :: y(:), z(:)
real(kind=dp), allocatable :: ym(:, :), zm(:, :), xm(:, :)
select case (c%kind)
case (cone_nonneg)
   x = y*z
case (cone_soc)
   call soc_circ_op(x, y, z)
case (cone_psd_triangle)
   allocate (ym(c%n, c%n), zm(c%n, c%n))
   call svec_to_mat(ym, y)
   call svec_to_mat(zm, z)
   xm = 0.5_dp*(matmul(ym, zm) + matmul(zm, ym))
   call mat_to_svec(x, xm)
end select
end subroutine sym_circ_op

! ---------------------------------------------------------------------------------------------
! second-order cone
! ---------------------------------------------------------------------------------------------

!> 2-norm robust to overflow (stable_norm)
pure real(kind=dp) function stable_norm(x) result(nrm)
real(kind=dp), intent(in) :: x(:)
real(kind=dp) :: scale, sumsq, a, r
integer :: i
scale = 0.0_dp
sumsq = 1.0_dp
do i = 1, size(x)
   if (x(i) == 0.0_dp) cycle
   a = abs(x(i))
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
end function stable_norm

pure real(kind=dp) function soc_residual(z) result(res)
real(kind=dp), intent(in) :: z(:)
real(kind=dp) :: z1norm
z1norm = stable_norm(z(2:))
res = (z(1) - z1norm)*(z(1) + z1norm)
end function soc_residual

pure real(kind=dp) function sqrt_soc_residual(z) result(res)
real(kind=dp), intent(in) :: z(:)
res = soc_residual(z)
if (res > 0.0_dp) then
   res = sqrt(res)
else
   res = 0.0_dp
end if
end function sqrt_soc_residual

logical function soc_update_scaling(c, s, z) result(ok)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(in) :: s(:), z(:)
real(kind=dp) :: zscale, sscale, wscale, w1sq, gamma, alpha, wsq, wsqinv, u0, u1, v1
ok = .false.
zscale = sqrt_soc_residual(z)
sscale = sqrt_soc_residual(s)
if (zscale == 0.0_dp .or. sscale == 0.0_dp) return
c%eta = sqrt(sscale/zscale)
c%w = s*(1.0_dp/sscale)
c%w(1) = c%w(1) + z(1)/zscale
c%w(2:) = -(1.0_dp/zscale)*z(2:) + c%w(2:)
wscale = sqrt_soc_residual(c%w)
if (wscale == 0.0_dp) return
c%w = c%w*(1.0_dp/wscale)
w1sq = sum(c%w(2:)**2)
c%w(1) = sqrt(1.0_dp + w1sq)
gamma = 0.5_dp*wscale
c%lam(1) = gamma
c%lam(2:) = ((gamma + z(1)/zscale)/sscale)*s(2:) + ((gamma + s(1)/sscale)/zscale)*z(2:)
c%lam(2:) = c%lam(2:)*(1.0_dp/(s(1)/sscale + z(1)/zscale + 2.0_dp*gamma))
c%lam = c%lam*sqrt(sscale*zscale)
if (c%sparse) then
   alpha = 2.0_dp*c%w(1)
   wsq = c%w(1)*c%w(1) + w1sq
   wsqinv = 1.0_dp/wsq
   c%sd = 0.5_dp*wsqinv
   u0 = sqrt(wsq - c%sd)
   u1 = alpha/u0
   v1 = sqrt(2.0_dp*(2.0_dp + wsqinv)/(2.0_dp*wsq - wsqinv))
   c%su(1) = u0
   c%su(2:) = u1*c%w(2:)
   c%sv(1) = 0.0_dp
   c%sv(2:) = v1*c%w(2:)
end if
ok = .true.
end function soc_update_scaling

subroutine soc_circ_op(x, y, z)
real(kind=dp), intent(inout) :: x(:)
real(kind=dp), intent(in) :: y(:), z(:)
real(kind=dp) :: y0, z0
y0 = y(1)
z0 = z(1)
x(1) = dot_product(y, z)
x(2:) = y0*z(2:) + z0*y(2:)
end subroutine soc_circ_op

subroutine soc_mul_w_inner(y, x, w, eta)
real(kind=dp), intent(inout) :: y(:)
real(kind=dp), intent(in) :: x(:), w(:), eta
real(kind=dp) :: zeta, c
zeta = dot_product(w(2:), x(2:))
c = x(1) + zeta/(1.0_dp + w(1))
y(1) = eta*(w(1)*x(1) + zeta)
y(2:) = (eta*c)*w(2:)
y(2:) = eta*x(2:) + y(2:)
end subroutine soc_mul_w_inner

subroutine soc_mul_winv_inner(y, x, w, eta)
real(kind=dp), intent(inout) :: y(:)
real(kind=dp), intent(in) :: x(:), w(:), eta
real(kind=dp) :: zeta, c
zeta = dot_product(w(2:), x(2:))
c = -x(1) + zeta/(1.0_dp + w(1))
y(1) = (1.0_dp/eta)*(w(1)*x(1) - zeta)
y(2:) = (1.0_dp/eta*c)*w(2:)
y(2:) = (1.0_dp/eta)*x(2:) + y(2:)
end subroutine soc_mul_winv_inner

!> largest alpha <= alpha_max with x + alpha*y in the SOC
real(kind=dp) function soc_step_length_component(x, y, alpha_max) result(am)
real(kind=dp), intent(in) :: x(:), y(:), alpha_max
real(kind=dp) :: a, b, c, d, t, r1, r2
am = alpha_max
if (x(1) >= 0.0_dp .and. y(1) < 0.0_dp) am = min(am, -x(1)/y(1))
a = soc_residual(y)
b = 2.0_dp*(x(1)*y(1) - dot_product(x(2:), y(2:)))
c = max(0.0_dp, soc_residual(x))
d = b*b - 4.0_dp*a*c
if ((a > 0.0_dp .and. b > 0.0_dp) .or. d < 0.0_dp) return
if (a == 0.0_dp) return
if (c == 0.0_dp) then
   if (.not. (a >= 0.0_dp)) am = 0.0_dp
   return
end if
if (b >= 0.0_dp) then
   t = -b - sqrt(d)
else
   t = -b + sqrt(d)
end if
r1 = (2.0_dp*c)/t
r2 = t/(2.0_dp*a)
if (r1 < 0.0_dp) r1 = huge(1.0_dp)
if (r2 < 0.0_dp) r2 = huge(1.0_dp)
am = min(am, min(r1, r2))
end function soc_step_length_component

! ---------------------------------------------------------------------------------------------
! PSD cone
! ---------------------------------------------------------------------------------------------

!> y = alpha*(R'XR) + beta*y (not transposed) or alpha*(RXR') + beta*y (transposed), in svec form
subroutine psd_mul_wx(n, transp, y, x, alpha, beta, rx)
integer, intent(in) :: n
logical, intent(in) :: transp
real(kind=dp), intent(inout) :: y(:)
real(kind=dp), intent(in) :: x(:), alpha, beta, rx(:, :)
real(kind=dp) :: xm(n, n), ym(n, n)
call svec_to_mat(xm, x)
if (transp) then
   ym = alpha*matmul(rx, matmul(xm, transpose(rx)))
else
   ym = alpha*matmul(matmul(transpose(rx), xm), rx)
end if
if (beta /= 0.0_dp) then
   block
      real(kind=dp) :: yold(n, n)
      call svec_to_mat(yold, y)
      ym = ym + beta*yold
   end block
end if
call mat_to_svec(y, ym)
end subroutine psd_mul_wx

logical function psd_update_scaling(c, s, z) result(ok)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(in) :: s(:), z(:)
real(kind=dp), allocatable :: sm(:, :), zm(:, :), l1(:, :), l2(:, :), u(:, :), v(:, :), rrt(:, :)
real(kind=dp), allocatable :: sv(:)
logical :: ok1, ok2
integer :: n, i
ok = .true.
n = c%n
if (size(s) == 0) return
allocate (sm(n, n), zm(n, n), l1(n, n), l2(n, n), u(n, n), v(n, n), sv(n))
call svec_to_mat(sm, s)
call svec_to_mat(zm, z)
call dense_cholesky(sm, l1, ok1)
call dense_cholesky(zm, l2, ok2)
if (.not. (ok1 .and. ok2)) then
   ok = .false.
   return
end if
call dense_svd(matmul(transpose(l2), l1), u, sv, v)
c%lam = sv
c%lisqrt = 1.0_dp/sqrt(c%lam)
c%r = matmul(l1, v)
do i = 1, n
   c%r(:, i) = c%r(:, i)*c%lisqrt(i)
end do
c%rinv = matmul(transpose(u), transpose(l2))
do i = 1, n
   c%rinv(i, :) = c%rinv(i, :)*c%lisqrt(i)
end do
rrt = matmul(c%r, transpose(c%r))
rrt = 0.5_dp*(rrt + transpose(rrt))
call skron(c%hs, rrt)
end function psd_update_scaling

!> upper triangle of the symmetric Kronecker product A (x)_s A, mirrored to the full matrix
subroutine skron(out, a)
real(kind=dp), intent(inout) :: out(:, :)
real(kind=dp), intent(in) :: a(:, :)
integer :: n, l, k, j, i, row, col
logical :: kl_eq, ij_eq
real(kind=dp) :: ajl, ajk
n = size(a, 1)
col = 0
do l = 1, n
   do k = 1, l
      col = col + 1
      row = 0
      kl_eq = k == l
      jloop: do j = 1, n
         ajl = a(j, l)
         ajk = a(j, k)
         do i = 1, j
            row = row + 1
            if (row > col) exit jloop
            ij_eq = i == j
            if (.not. ij_eq .and. .not. kl_eq) then
               out(row, col) = a(i, k)*ajl + a(i, l)*ajk
            else if (ij_eq .and. .not. kl_eq) then
               out(row, col) = sqrt2*ajl*ajk
            else if (.not. ij_eq .and. kl_eq) then
               out(row, col) = sqrt2*a(i, l)*ajk
            else
               out(row, col) = ajl*ajl
            end if
            out(col, row) = out(row, col)
         end do
      end do jloop
   end do
end do
end subroutine skron

subroutine psd_lambda_inv_circ_op(c, x, z)
type(cone_t), intent(in) :: c
real(kind=dp), intent(inout) :: x(:)
real(kind=dp), intent(in) :: z(:)
real(kind=dp) :: xm(c%n, c%n), zm(c%n, c%n)
integer :: i, j
call svec_to_mat(zm, z)
do j = 1, c%n
   do i = 1, c%n
      xm(i, j) = (2.0_dp*zm(i, j))/(c%lam(i) + c%lam(j))
   end do
end do
call mat_to_svec(x, xm)
end subroutine psd_lambda_inv_circ_op

real(kind=dp) function psd_step_length_component(c, d, alpha_max) result(a)
type(cone_t), intent(in) :: c
real(kind=dp), intent(in) :: d(:), alpha_max
real(kind=dp) :: dm(c%n, c%n), e(c%n), gamma
integer :: i, j
if (size(d) == 0) then
   gamma = huge(1.0_dp)
else
   call svec_to_mat(dm, d)
   do j = 1, c%n
      do i = 1, c%n
         dm(i, j) = dm(i, j)*(c%lisqrt(i)*c%lisqrt(j))
      end do
   end do
   call dense_eigvals_sym(dm, e)
   gamma = minval(e)
end if
if (gamma < 0.0_dp) then
   a = min(-1.0_dp/gamma, alpha_max)
else
   a = alpha_max
end if
end function psd_step_length_component

real(kind=dp) function psd_logdet_barrier(c, x, dx, alpha) result(ld)
type(cone_t), intent(in) :: c
real(kind=dp), intent(in) :: x(:), dx(:), alpha
real(kind=dp) :: qm(c%n, c%n), l(c%n, c%n)
logical :: ok
integer :: i
call svec_to_mat(qm, x + alpha*dx)
call dense_cholesky(qm, l, ok)
if (ok) then
   ld = 0.0_dp
   do i = 1, c%n
      ld = ld + log(l(i, i))
   end do
   ld = ld + ld
else
   ld = pos_inf()
end if
end function psd_logdet_barrier

! ---------------------------------------------------------------------------------------------
! nonsymmetric cones
! ---------------------------------------------------------------------------------------------

pure real(kind=dp) function logsafe(x)
real(kind=dp), intent(in) :: x
if (x <= 0.0_dp) then
   logsafe = neg_inf()
else
   logsafe = log(x)
end if
end function logsafe

!> index of (i,j) (1-based) in a packed upper triangular 3x3 matrix
pure integer function p3(i, j)
integer, intent(in) :: i, j
integer :: r, cl
r = min(i, j)
cl = max(i, j)
p3 = cl*(cl - 1)/2 + r
end function p3

pure subroutine sym3_mul(h, y, x)
real(kind=dp), intent(in) :: h(6), x(:)
real(kind=dp), intent(inout) :: y(:)
y(1) = (h(1)*x(1)) + (h(2)*x(2)) + (h(4)*x(3))
y(2) = (h(2)*x(1)) + (h(3)*x(2)) + (h(5)*x(3))
y(3) = (h(4)*x(1)) + (h(5)*x(2)) + (h(6)*x(3))
end subroutine sym3_mul

pure real(kind=dp) function sym3_quad_form(h, y, x) result(out)
real(kind=dp), intent(in) :: h(6), y(3), x(3)
out = 0.0_dp
out = out + y(1)*(h(1)*x(1) + h(2)*x(2) + h(4)*x(3))
out = out + y(2)*(h(2)*x(1) + h(3)*x(2) + h(5)*x(3))
out = out + y(3)*(h(4)*x(1) + h(5)*x(2) + h(6)*x(3))
end function sym3_quad_form

!> unrolled 3x3 Cholesky (lower factor stored in the packed symmetric layout)
pure subroutine chol3_factor(a, l, ok)
real(kind=dp), intent(in) :: a(6)
real(kind=dp), intent(out) :: l(6)
logical, intent(out) :: ok
real(kind=dp) :: t
l = 0.0_dp
ok = .false.
t = a(p3(1, 1))
if (t <= 0.0_dp) return
l(p3(1, 1)) = sqrt(t)
l(p3(2, 1)) = a(p3(2, 1))/l(p3(1, 1))
t = a(p3(2, 2)) - l(p3(2, 1))*l(p3(2, 1))
if (t <= 0.0_dp) return
l(p3(2, 2)) = sqrt(t)
l(p3(3, 1)) = a(p3(3, 1))/l(p3(1, 1))
l(p3(3, 2)) = (a(p3(3, 2)) - l(p3(2, 1))*l(p3(3, 1)))/l(p3(2, 2))
t = a(p3(3, 3)) - l(p3(3, 1))*l(p3(3, 1)) - l(p3(3, 2))*l(p3(3, 2))
if (t <= 0.0_dp) return
l(p3(3, 3)) = sqrt(t)
ok = .true.
end subroutine chol3_factor

pure subroutine chol3_solve(l, x, b)
real(kind=dp), intent(in) :: l(6), b(3)
real(kind=dp), intent(out) :: x(3)
real(kind=dp) :: c0, c1, c2
c0 = b(1)/l(p3(1, 1))
c1 = (b(2) - l(p3(2, 1))*c0)/l(p3(2, 2))
c2 = (b(3) - l(p3(3, 1))*c0 - l(p3(3, 2))*c1)/l(p3(3, 3))
x(3) = c2/l(p3(3, 3))
x(2) = (c1 - l(p3(3, 2))*x(3))/l(p3(2, 2))
x(1) = (c0 - l(p3(2, 1))*x(2) - l(p3(3, 1))*x(3))/l(p3(1, 1))
end subroutine chol3_solve

logical function is_primal_feasible(c, s) result(feas)
type(cone_t), intent(in) :: c
real(kind=dp), intent(in) :: s(:)
real(kind=dp) :: res, a
integer :: i
feas = .false.
select case (c%kind)
case (cone_exp)
   if (s(3) > 0.0_dp .and. s(2) > 0.0_dp) then
      res = s(2)*logsafe(s(3)/s(2)) - s(1)
      feas = res > 0.0_dp
   end if
case (cone_pow)
   a = c%alpha
   if (s(1) > 0.0_dp .and. s(2) > 0.0_dp) then
      res = exp(2.0_dp*a*logsafe(s(1)) + 2.0_dp*(1.0_dp - a)*logsafe(s(2))) - s(3)*s(3)
      feas = res > 0.0_dp
   end if
case (cone_genpow)
   if (all(s(1:c%dim1) > 0.0_dp)) then
      res = 0.0_dp
      do i = 1, c%dim1
         res = res + 2.0_dp*c%alphas(i)*logsafe(s(i))
      end do
      res = exp(res) - sum(s(c%dim1 + 1:)**2)
      feas = res > 0.0_dp
   end if
end select
end function is_primal_feasible

logical function is_dual_feasible(c, z) result(feas)
type(cone_t), intent(in) :: c
real(kind=dp), intent(in) :: z(:)
real(kind=dp) :: res, a
integer :: i
feas = .false.
select case (c%kind)
case (cone_exp)
   if (z(3) > 0.0_dp .and. z(1) < 0.0_dp) then
      res = z(2) - z(1) - z(1)*logsafe(-z(3)/z(1))
      feas = res > 0.0_dp
   end if
case (cone_pow)
   a = c%alpha
   if (z(1) > 0.0_dp .and. z(2) > 0.0_dp) then
      res = exp((a*2.0_dp)*logsafe(z(1)/a) + (1.0_dp - a)*logsafe(z(2)/(1.0_dp - a))*2.0_dp) &
            - z(3)*z(3)
      feas = res > 0.0_dp
   end if
case (cone_genpow)
   if (all(z(1:c%dim1) > 0.0_dp)) then
      res = 0.0_dp
      do i = 1, c%dim1
         res = res + 2.0_dp*c%alphas(i)*logsafe(z(i)/c%alphas(i))
      end do
      res = exp(res) - sum(z(c%dim1 + 1:)**2)
      feas = res > 0.0_dp
   end if
end select
end function is_dual_feasible

!> largest alpha = alpha_init*step^k with q + alpha*dq in the (primal or dual) cone
real(kind=dp) function backtrack_search(c, dq, q, alpha_init, alpha_min, step, primal) result(a)
type(cone_t), intent(in) :: c
real(kind=dp), intent(in) :: dq(:), q(:), alpha_init, alpha_min, step
logical, intent(in) :: primal
logical :: inside
a = alpha_init
do
   if (primal) then
      inside = is_primal_feasible(c, q + a*dq)
   else
      inside = is_dual_feasible(c, q + a*dq)
   end if
   if (inside) exit
   a = a*step
   if (a < alpha_min) then
      a = 0.0_dp
      exit
   end if
end do
end function backtrack_search

real(kind=dp) function barrier_primal(c, s) result(out)
type(cone_t), intent(in) :: c
real(kind=dp), intent(in) :: s(:)
real(kind=dp) :: omega, a, g(3)
real(kind=dp), allocatable :: gg(:)
select case (c%kind)
case (cone_exp)
   omega = wright_omega(1.0_dp - s(1)/s(2) - logsafe(s(2)/s(3)))
   omega = (omega - 1.0_dp)*(omega - 1.0_dp)/omega
   out = -logsafe(omega) - logsafe(s(2))*2.0_dp - logsafe(s(3)) - 3.0_dp
case (cone_pow)
   a = c%alpha
   g = gradient_primal3(c, s)
   out = 0.0_dp
   out = out + logsafe((-g(1)/a)**(2.0_dp*a)*(-g(2)/(1.0_dp - a))**(2.0_dp - a*2.0_dp) &
                       - g(3)*g(3))
   out = out + (1.0_dp - a)*logsafe(-g(1))
   out = out + a*logsafe(-g(2)) - 3.0_dp
case (cone_genpow)
   allocate (gg(size(s)))
   call genpow_gradient_primal(c, gg, s)
   out = -barrier_dual(c, -gg) - real(c%dim1 + 1, dp)
case default
   out = 0.0_dp
end select
end function barrier_primal

real(kind=dp) function barrier_dual(c, z) result(out)
type(cone_t), intent(in) :: c
real(kind=dp), intent(in) :: z(:)
real(kind=dp) :: l, a, arg1, res
integer :: i
select case (c%kind)
case (cone_exp)
   l = logsafe(-z(3)/z(1))
   out = -logsafe(-z(3)*z(1)) - logsafe(z(2) - z(1) - z(1)*l)
case (cone_pow)
   a = c%alpha
   arg1 = (z(1)/a)**(2.0_dp*a)*(z(2)/(1.0_dp - a))**(2.0_dp - 2.0_dp*a) - z(3)*z(3)
   out = -logsafe(arg1) - (1.0_dp - a)*logsafe(z(1)) - a*logsafe(z(2))
case (cone_genpow)
   res = 0.0_dp
   do i = 1, c%dim1
      res = res + 2.0_dp*c%alphas(i)*logsafe(z(i)/c%alphas(i))
   end do
   res = exp(res) - sum(z(c%dim1 + 1:)**2)
   out = -logsafe(res)
   do i = 1, c%dim1
      out = out - logsafe(z(i))*(1.0_dp - c%alphas(i))
   end do
case default
   out = 0.0_dp
end select
end function barrier_dual

!> gradient and Hessian of the dual barrier at z (exponential and power cones)
subroutine update_dual_grad_h3(c, z)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(in) :: z(:)
real(kind=dp) :: l, r, c2, a, phi, psi, gpsi(3)
if (c%kind == cone_exp) then
   l = logsafe(-z(3)/z(1))
   r = -z(1)*l - z(1) + z(2)
   c2 = 1.0_dp/r
   c%grad3(1) = c2*l - 1.0_dp/z(1)
   c%grad3(2) = -c2
   c%grad3(3) = (c2*z(1) - 1.0_dp)/z(3)
   c%h_dual(p3(1, 1)) = (r*r - z(1)*r + l*l*z(1)*z(1))/(r*z(1)*z(1)*r)
   c%h_dual(p3(1, 2)) = -l/(r*r)
   c%h_dual(p3(2, 2)) = 1.0_dp/(r*r)
   c%h_dual(p3(1, 3)) = (z(2) - z(1))/(r*r*z(3))
   c%h_dual(p3(2, 3)) = -z(1)/(r*r*z(3))
   c%h_dual(p3(3, 3)) = (r*r - z(1)*r + z(1)*z(1))/(r*r*z(3)*z(3))
else
   a = c%alpha
   phi = (z(1)/a)**(2.0_dp*a)*(z(2)/(1.0_dp - a))**(2.0_dp - 2.0_dp*a)
   psi = phi - z(3)*z(3)
   gpsi(1) = 2.0_dp*a*phi/(z(1)*psi)
   gpsi(2) = 2.0_dp*(1.0_dp - a)*phi/(z(2)*psi)
   gpsi(3) = -2.0_dp*z(3)/psi
   c%h_dual(p3(1, 1)) = gpsi(1)*gpsi(1) - 2.0_dp*a*(2.0_dp*a - 1.0_dp)*phi/(z(1)*z(1)*psi) &
                        + (1.0_dp - a)/(z(1)*z(1))
   c%h_dual(p3(1, 2)) = gpsi(1)*gpsi(2) - 4.0_dp*a*(1.0_dp - a)*phi/(z(1)*z(2)*psi)
   c%h_dual(p3(2, 2)) = gpsi(2)*gpsi(2) &
                        - 2.0_dp*(1.0_dp - a)*(1.0_dp - 2.0_dp*a)*phi/(z(2)*z(2)*psi) &
                        + a/(z(2)*z(2))
   c%h_dual(p3(1, 3)) = gpsi(1)*gpsi(3)
   c%h_dual(p3(2, 3)) = gpsi(2)*gpsi(3)
   c%h_dual(p3(3, 3)) = gpsi(3)*gpsi(3) + 2.0_dp/psi
   c%grad3(1) = -2.0_dp*a*phi/(z(1)*psi) - (1.0_dp - a)/z(1)
   c%grad3(2) = -2.0_dp*(1.0_dp - a)*phi/(z(2)*psi) - a/z(2)
   c%grad3(3) = 2.0_dp*z(3)/psi
end if
end subroutine update_dual_grad_h3

!> scaling matrix Hs: mu*H (dual scaling) or the primal-dual scaling of Dahl and Andersen
subroutine update_hs3(c, s, z, mu, strategy)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(in) :: s(:), z(:), mu
integer, intent(in) :: strategy
real(kind=dp) :: zt(3), st(3), ds(3), dzz(3), tmp(3), axis_z(3), dot_sz, mul, mut, dot_dsz
real(kind=dp) :: de1, de2, t, nrm
integer :: i, j
if (strategy == scaling_dual) then
   c%hs3 = mu*c%h_dual
   return
end if
zt = gradient_primal3(c, s)
st = c%grad3
dot_sz = dot_product(s, z)
mul = dot_sz/3.0_dp
mut = dot_product(st, zt)/3.0_dp
do i = 1, 3
   ds(i) = s(i) + mul*st(i)
   dzz(i) = z(i) + mul*zt(i)
end do
dot_dsz = dot_product(ds, dzz)
de1 = mul*mut - 1.0_dp
de2 = sym3_quad_form(c%h_dual, zt, zt) - 3.0_dp*mut*mut
if (abs(de1) > sqrt(eps) .and. abs(de2) > eps .and. dot_sz > 0.0_dp .and. dot_dsz > 0.0_dp) then
   call sym3_mul(c%h_dual, tmp, zt)
   tmp = mut*st - tmp
   c%hs3 = c%h_dual
   do i = 1, 3
      do j = i, 3
         c%hs3(p3(i, j)) = c%hs3(p3(i, j)) - st(i)*st(j)/3.0_dp - tmp(i)*tmp(j)/de2
      end do
   end do
   t = mul*sym3_norm_fro(c%hs3)
   axis_z(1) = z(2)*zt(3) - z(3)*zt(2)
   axis_z(2) = z(3)*zt(1) - z(1)*zt(3)
   axis_z(3) = z(1)*zt(2) - z(2)*zt(1)
   nrm = stable_norm(axis_z)
   if (nrm /= 0.0_dp) axis_z = axis_z/nrm
   do i = 1, 3
      do j = i, 3
         c%hs3(p3(i, j)) = s(i)*s(j)/dot_sz + ds(i)*ds(j)/dot_dsz + t*axis_z(i)*axis_z(j)
      end do
   end do
else
   c%hs3 = mul*c%h_dual
end if
end subroutine update_hs3

pure real(kind=dp) function sym3_norm_fro(d) result(f)
real(kind=dp), intent(in) :: d(6)
f = sqrt(d(1)*d(1) + d(3)*d(3) + d(6)*d(6) + (d(2)*d(2) + d(4)*d(4) + d(5)*d(5))*2.0_dp)
end function sym3_norm_fro

!> gradient of the primal barrier at s (exponential and power cones)
function gradient_primal3(c, s) result(g)
type(cone_t), intent(in) :: c
real(kind=dp), intent(in) :: s(:)
real(kind=dp) :: g(3), omega, a, phi, abs_s
if (c%kind == cone_exp) then
   omega = wright_omega(1.0_dp - s(1)/s(2) - logsafe(s(2)/s(3)))
   g(1) = 1.0_dp/((omega - 1.0_dp)*s(2))
   g(2) = g(1) + g(1)*logsafe(omega*s(2)/s(3)) - 1.0_dp/s(2)
   g(3) = omega/((1.0_dp - omega)*s(3))
else
   a = c%alpha
   phi = s(1)**(2.0_dp*a)*s(2)**(2.0_dp - a*2.0_dp)
   abs_s = abs(s(3))
   if (abs_s > eps) then
      g(3) = newton_raphson_powcone(abs_s, phi, a)
      if (s(3) < 0.0_dp) g(3) = -g(3)
      g(1) = -(a*g(3)*s(3) + 1.0_dp + a)/s(1)
      g(2) = -((1.0_dp - a)*g(3)*s(3) + 2.0_dp - a)/s(2)
   else
      g(3) = 0.0_dp
      g(1) = -(1.0_dp + a)/s(1)
      g(2) = -(2.0_dp - a)/s(2)
   end if
end if
end function gradient_primal3

!> third-order correction eta for the exponential and power cones
subroutine higher_correction3(c, eta, ds, v)
type(cone_t), intent(in) :: c
real(kind=dp), intent(out) :: eta(3)
real(kind=dp), intent(in) :: ds(:), v(:)
real(kind=dp) :: lchol(6), u(3), z(3), psi, dotpsiu, dotpsiv, coef, inv_psi2, a, phi, coef2
real(kind=dp) :: hpsi(6), hpsiv(3), hpsiu(3), vv(3)
logical :: ok
call chol3_factor(c%h_dual, lchol, ok)
if (.not. ok) then
   eta = 0.0_dp
   return
end if
call chol3_solve(lchol, u, ds(1:3))
z = c%z3
vv = v(1:3)
if (c%kind == cone_exp) then
   eta(2) = 1.0_dp
   eta(3) = -z(1)/z(3)
   eta(1) = logsafe(eta(3))
   psi = z(1)*eta(1) - z(1) + z(2)
   dotpsiu = dot_product(u, eta)
   dotpsiv = dot_product(vv, eta)
   coef = ((u(1)*(vv(1)/z(1) - vv(3)/z(3)) + u(3)*(z(1)*vv(3)/z(3) - vv(1))/z(3))*psi &
           - 2.0_dp*dotpsiu*dotpsiv)/(psi*psi*psi)
   eta = eta*coef
   inv_psi2 = 1.0_dp/(psi*psi)
   eta(1) = eta(1) + (1.0_dp/psi - 2.0_dp/z(1))*u(1)*vv(1)/(z(1)*z(1)) &
            - u(3)*vv(3)/(z(3)*z(3))/psi &
            + dotpsiu*inv_psi2*(vv(1)/z(1) - vv(3)/z(3)) &
            + dotpsiv*inv_psi2*(u(1)/z(1) - u(3)/z(3))
   eta(3) = eta(3) + 2.0_dp*(z(1)/psi - 1.0_dp)*u(3)*vv(3)/(z(3)*z(3)*z(3)) &
            - (u(3)*vv(1) + u(1)*vv(3))/(z(3)*z(3))/psi &
            + dotpsiu*inv_psi2*(z(1)*vv(3)/(z(3)*z(3)) - vv(1)/z(3)) &
            + dotpsiv*inv_psi2*(z(1)*u(3)/(z(3)*z(3)) - u(1)/z(3))
   eta = eta*0.5_dp
else
   a = c%alpha
   phi = (z(1)/a)**(2.0_dp*a)*(z(2)/(1.0_dp - a))**(2.0_dp - 2.0_dp*a)
   psi = phi - z(3)*z(3)
   eta(1) = 2.0_dp*a*phi/z(1)
   eta(2) = 2.0_dp*(1.0_dp - a)*phi/z(2)
   eta(3) = -2.0_dp*z(3)
   hpsi(p3(1, 2)) = 4.0_dp*a*(1.0_dp - a)*phi/(z(1)*z(2))
   hpsi(p3(1, 1)) = 2.0_dp*a*(2.0_dp*a - 1.0_dp)*phi/(z(1)*z(1))
   hpsi(p3(1, 3)) = 0.0_dp
   hpsi(p3(2, 2)) = 2.0_dp*(1.0_dp - a)*(1.0_dp - 2.0_dp*a)*phi/(z(2)*z(2))
   hpsi(p3(2, 3)) = 0.0_dp
   hpsi(p3(3, 3)) = -2.0_dp
   dotpsiu = dot_product(u, eta)
   dotpsiv = dot_product(vv, eta)
   call sym3_mul(hpsi, hpsiv, vv)
   coef = (dot_product(u, hpsiv)*psi - 2.0_dp*dotpsiu*dotpsiv)/(psi*psi*psi)
   coef2 = 4.0_dp*a*(2.0_dp*a - 1.0_dp)*(1.0_dp - a)*phi*(u(1)/z(1) - u(2)/z(2)) &
           *(vv(1)/z(1) - vv(2)/z(2))/psi
   inv_psi2 = 1.0_dp/(psi*psi)
   eta(1) = coef*eta(1) - 2.0_dp*(1.0_dp - a)*u(1)*vv(1)/(z(1)*z(1)*z(1)) + coef2/z(1) &
            + hpsiv(1)*dotpsiu*inv_psi2
   eta(2) = coef*eta(2) - 2.0_dp*a*u(2)*vv(2)/(z(2)*z(2)*z(2)) - coef2/z(2) &
            + hpsiv(2)*dotpsiu*inv_psi2
   eta(3) = coef*eta(3) + hpsiv(3)*dotpsiu*inv_psi2
   call sym3_mul(hpsi, hpsiu, u)
   eta = (dotpsiv*inv_psi2)*hpsiu + eta
   eta = eta*0.5_dp
end if
end subroutine higher_correction3

!> Wright omega function: the solution y of y + log(y) = z for z >= 0
real(kind=dp) function wright_omega(z) result(w)
real(kind=dp), intent(in) :: z
real(kind=dp) :: p, zm1, logz, zinv, q, r, wp1, t, r_4th, wp1_6th
integer :: it
if (z < 0.0_dp) error stop 'clarabel: wright_omega argument not in supported range'
if (z < 1.0_dp + pi) then
   zm1 = z - 1.0_dp
   p = zm1
   w = 1.0_dp + p*0.5_dp
   p = p*zm1
   w = w + p*(1.0_dp/16.0_dp)
   p = p*zm1
   w = w - p*(1.0_dp/192.0_dp)
   p = p*zm1
   w = w - p*(1.0_dp/3072.0_dp)
   p = p*zm1
   w = w + p*(13.0_dp/61440.0_dp)
else
   logz = logsafe(z)
   zinv = 1.0_dp/z
   w = z - logz
   q = logz*zinv
   w = w + q
   q = q*zinv
   w = w + q*(logz/2.0_dp - 1.0_dp)
   q = q*zinv
   w = w + q*(logz*logz/3.0_dp - logz*1.5_dp + 1.0_dp)
end if
r = z - w - logsafe(w)
do it = 1, 2
   wp1 = w + 1.0_dp
   t = wp1*(wp1 + (r*2.0_dp)/3.0_dp)
   w = w*(1.0_dp + (r/wp1)*(t - r*0.5_dp)/(t - r))
   r_4th = r*r*r*r
   wp1_6th = wp1*wp1*wp1*wp1*wp1*wp1
   r = (w*w*2.0_dp - w*8.0_dp - 1.0_dp)/(wp1_6th*72.0_dp)*r_4th
end do
end function wright_omega

real(kind=dp) function newton_raphson_powcone(s3, phi, a) result(x)
real(kind=dp), intent(in) :: s3, phi, a
real(kind=dp) :: x0, t0, dfdx, dx
integer :: it
x0 = -1.0_dp/s3 + (s3*2.0_dp + sqrt((phi*phi)/(s3*s3) + phi*3.0_dp))/(phi - s3*s3)
t0 = -2.0_dp*a*logsafe(a) - 2.0_dp*(1.0_dp - a)*logsafe(1.0_dp - a)
x = x0
do it = 1, 100
   dfdx = f1(x)
   dx = -f0(x)/dfdx
   if (dx < eps .or. abs(dx/x) < sqrt(eps) .or. abs(dfdx) < eps) exit
   x = x + dx
end do
contains
real(kind=dp) function f0(xx)
real(kind=dp), intent(in) :: xx
real(kind=dp) :: t1, t2
t1 = xx*xx
t2 = (xx*2.0_dp)/s3
f0 = 2.0_dp*a*logsafe(2.0_dp*a*t1 + (1.0_dp + a)*t2) &
     + 2.0_dp*(1.0_dp - a)*logsafe(2.0_dp*(1.0_dp - a)*t1 + (2.0_dp - a)*t2) &
     - logsafe(phi) - logsafe(t1 + t2) - 2.0_dp*logsafe(t2) + t0
end function f0
real(kind=dp) function f1(xx)
real(kind=dp), intent(in) :: xx
real(kind=dp) :: t1, t2
t1 = xx*xx
t2 = (2.0_dp*xx)/s3
f1 = (a*a*2.0_dp)/(a*xx + (1.0_dp + a)/s3) &
     + ((1.0_dp - a)*2.0_dp)*(1.0_dp - a)/((1.0_dp - a)*xx + (2.0_dp - a)/s3) &
     - ((xx + 1.0_dp/s3)*2.0_dp)/(t1 + t2)
end function f1
end function newton_raphson_powcone

! generalized power cone ----------------------------------------------------------------------

subroutine genpow_update_dual_grad_h(c, z)
type(cone_t), intent(inout) :: c
real(kind=dp), intent(in) :: z(:)
real(kind=dp) :: phi, norm2w, zeta, p0, p1, q0, r1
integer :: i, d1
d1 = c%dim1
phi = 1.0_dp
do i = 1, d1
   phi = phi*(z(i)/c%alphas(i))**(2.0_dp*c%alphas(i))
end do
norm2w = sum(z(d1 + 1:)**2)
zeta = phi - norm2w
if (.not. (zeta > 0.0_dp)) error stop 'clarabel: generalized power cone point not interior'
do i = 1, d1
   c%gq(i) = 2.0_dp*c%alphas(i)/z(i)
   c%ggrad(i) = -c%gq(i)*phi/zeta - (1.0_dp - c%alphas(i))/z(i)
end do
c%ggrad(d1 + 1:) = (2.0_dp/zeta)*z(d1 + 1:)
p0 = sqrt(phi*(phi + norm2w)/2.0_dp)
p1 = -2.0_dp*phi/p0
q0 = sqrt(zeta*phi/2.0_dp)
r1 = 2.0_dp*sqrt(zeta/(phi + norm2w))
do i = 1, d1
   c%gd1(i) = c%gq(i)*phi/(zeta*z(i)) + (1.0_dp - c%alphas(i))/(z(i)*z(i))
end do
c%gd2 = 2.0_dp/zeta
c%gp(1:d1) = (p0/zeta)*c%gq
c%gp(d1 + 1:) = (p1/zeta)*z(d1 + 1:)
c%gq = c%gq*(q0/zeta)
c%gr = (r1/zeta)*z(d1 + 1:)
end subroutine genpow_update_dual_grad_h

subroutine genpow_gradient_primal(c, g, s)
type(cone_t), intent(in) :: c
real(kind=dp), intent(out) :: g(:)
real(kind=dp), intent(in) :: s(:)
real(kind=dp) :: phi, norm_r, g1
integer :: i, d1
d1 = c%dim1
phi = 1.0_dp
do i = 1, d1
   phi = phi*s(i)**(2.0_dp*c%alphas(i))
end do
norm_r = stable_norm(s(d1 + 1:))
if (norm_r > eps) then
   g1 = newton_raphson_genpow(norm_r, s(1:d1), phi, c%alphas, c%gpsi)
   g(d1 + 1:) = (g1/norm_r)*s(d1 + 1:)
   do i = 1, d1
      g(i) = -(1.0_dp + c%alphas(i) + c%alphas(i)*g1*norm_r)/s(i)
   end do
else
   g(d1 + 1:) = 0.0_dp
   do i = 1, d1
      g(i) = -(1.0_dp + c%alphas(i))/s(i)
   end do
end if
end subroutine genpow_gradient_primal

real(kind=dp) function newton_raphson_genpow(norm_r, p, phi, alphas, psi) result(x)
real(kind=dp), intent(in) :: norm_r, p(:), phi, alphas(:), psi
real(kind=dp) :: x0, dfdx, dx
integer :: it
x0 = -1.0_dp/norm_r + (psi*norm_r + sqrt((phi/norm_r/norm_r + psi*psi - 1.0_dp)*phi)) &
     /(phi - norm_r*norm_r)
x = x0
do it = 1, 100
   dfdx = f1(x)
   dx = -f0(x)/dfdx
   if (dx < eps .or. abs(dx/x) < sqrt(eps) .or. abs(dfdx) < eps) exit
   x = x + dx
end do
contains
real(kind=dp) function f0(xx)
real(kind=dp), intent(in) :: xx
integer :: i
f0 = -logsafe(2.0_dp*xx/norm_r + xx*xx)
do i = 1, size(alphas)
   f0 = f0 + 2.0_dp*alphas(i)*(logsafe(xx*norm_r + (1.0_dp + alphas(i))/alphas(i)) &
                               - logsafe(p(i)))
end do
end function f0
real(kind=dp) function f1(xx)
real(kind=dp), intent(in) :: xx
integer :: i
f1 = -(2.0_dp*xx + 2.0_dp/norm_r)/(xx*xx + 2.0_dp*xx/norm_r)
do i = 1, size(alphas)
   f1 = f1 + 2.0_dp*alphas(i)*norm_r/(norm_r*xx + (1.0_dp + alphas(i))/alphas(i))
end do
end function f1
end function newton_raphson_genpow

end module skf_clarabel_cones
