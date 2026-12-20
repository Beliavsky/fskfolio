!> Assembly of conic programs for the convex portfolio optimizations (the role played by
!> CVXPY in skfolio/optimization/convex): affine vector expressions in the decision variables,
!> epigraph helpers (abs, pos, max, 2-norm), linear, second-order, exponential and PSD cone
!> constraints, a linear plus diagonal quadratic objective, and the call to the Clarabel solver.
!>
!> An affine expression of m rows is  E x + c  stored as triplets (row, col, val) of E (with
!> duplicates allowed, summed on use) and the constant vector c.
module skf_conic_builder
use skf_kinds, only: dp
use skf_sparse, only: csc_matrix, csc_from_triplets
use skf_clarabel, only: clarabel_solve, clarabel_settings, clarabel_solution, cone_spec, &
   zero_cone, nonneg_cone, soc_cone, exp_cone, psd_triangle_cone
implicit none
private
public :: affine, aff_zero, aff_const, aff_var, aff_dense, aff_add, aff_sub, aff_scale, &
   aff_scale_rows, aff_sum, aff_dot, aff_matmul, aff_broadcast, aff_select, aff_vstack, &
   aff_eval, aff_is_constant, aff_row
public :: conic_builder

integer, parameter :: blk_zero = 1, blk_nonneg = 2, blk_soc = 3, blk_exp = 4, blk_psd = 5

!> affine vector expression E x + c with m rows
type :: affine
   integer :: m = 0
   integer :: nnz = 0
   integer, allocatable :: row(:), col(:)
   real(kind=dp), allocatable :: val(:)
   real(kind=dp), allocatable :: cst(:)
end type affine

!> one constraint block: the expression e must lie in the cone
type :: cblock
   integer :: kind = blk_nonneg
   integer :: dim = 0          !< psd: matrix order
   type(affine) :: e
end type cblock

!> a conic program under construction: minimize 0.5 x'Px + q'x  s.t. constraint blocks
type :: conic_builder
   integer :: n = 0                       !< number of variables
   integer :: nblocks = 0
   type(cblock), allocatable :: blocks(:)
   type(affine) :: lin_obj                !< linear objective accumulated as a 1-row affine
   integer :: nq = 0
   integer, allocatable :: q_idx(:)       !< diagonal quadratic terms: sum coef*x(idx)^2
   real(kind=dp), allocatable :: q_coef(:)
contains
   procedure :: new_var => cb_new_var
   procedure :: new_nonneg_var => cb_new_nonneg_var
   procedure :: add_eq => cb_add_eq
   procedure :: add_ge => cb_add_ge
   procedure :: add_le => cb_add_le
   procedure :: add_soc => cb_add_soc
   procedure :: add_exp => cb_add_exp
   procedure :: add_psd => cb_add_psd
   procedure :: abs_epi => cb_abs_epi
   procedure :: pos_epi => cb_pos_epi
   procedure :: max_epi => cb_max_epi
   procedure :: norm2_epi => cb_norm2_epi
   procedure :: add_objective => cb_add_objective
   procedure :: add_quadratic => cb_add_quadratic
   procedure :: add_sum_squares => cb_add_sum_squares
   procedure :: solve => cb_solve
end type conic_builder

contains

! ---------------------------------------------------------------- affine expressions

subroutine aff_alloc(a, m, nnz)
type(affine), intent(out) :: a
integer, intent(in) :: m, nnz
a%m = m
a%nnz = nnz
allocate (a%row(nnz), a%col(nnz), a%val(nnz), a%cst(m))
a%cst = 0.0_dp
end subroutine aff_alloc

!> zero expression with m rows
function aff_zero(m) result(a)
integer, intent(in) :: m
type(affine) :: a
call aff_alloc(a, m, 0)
end function aff_zero

!> constant expression
function aff_const(c) result(a)
real(kind=dp), intent(in) :: c(:)
type(affine) :: a
call aff_alloc(a, size(c), 0)
a%cst = c
end function aff_const

!> the variables x(first), ..., x(first+m-1)
function aff_var(first, m) result(a)
integer, intent(in) :: first, m
type(affine) :: a
integer :: i
call aff_alloc(a, m, m)
a%row = [(i, i=1, m)]
a%col = [(first + i - 1, i=1, m)]
a%val = 1.0_dp
end function aff_var

!> mat @ x(first:first+k-1) for a dense mat(m, k) (zeros skipped)
function aff_dense(mat, first) result(a)
real(kind=dp), intent(in) :: mat(:, :)
integer, intent(in) :: first
type(affine) :: a
integer :: i, j, k
call aff_alloc(a, size(mat, 1), count(mat /= 0.0_dp))
k = 0
do j = 1, size(mat, 2)
   do i = 1, size(mat, 1)
      if (mat(i, j) /= 0.0_dp) then
         k = k + 1
         a%row(k) = i
         a%col(k) = first + j - 1
         a%val(k) = mat(i, j)
      end if
   end do
end do
end function aff_dense

!> a + b (b may have one row, broadcast)
recursive function aff_add(a, b) result(c)
type(affine), intent(in) :: a, b
type(affine) :: c
type(affine) :: bb
if (b%m == 1 .and. a%m > 1) then
   bb = aff_broadcast(b, a%m)
   c = aff_add(a, bb)
   return
end if
if (a%m == 1 .and. b%m > 1) then
   c = aff_add(aff_broadcast(a, b%m), b)
   return
end if
if (a%m /= b%m) error stop 'aff_add: row mismatch'
call aff_alloc(c, a%m, a%nnz + b%nnz)
c%row = [a%row, b%row]
c%col = [a%col, b%col]
c%val = [a%val, b%val]
c%cst = a%cst + b%cst
end function aff_add

!> a - b
function aff_sub(a, b) result(c)
type(affine), intent(in) :: a, b
type(affine) :: c
c = aff_add(a, aff_scale(b, -1.0_dp))
end function aff_sub

!> s * a
function aff_scale(a, s) result(c)
type(affine), intent(in) :: a
real(kind=dp), intent(in) :: s
type(affine) :: c
c = a
c%val = s*a%val
c%cst = s*a%cst
end function aff_scale

!> diag(s) a (row i multiplied by s(i))
function aff_scale_rows(a, s) result(c)
type(affine), intent(in) :: a
real(kind=dp), intent(in) :: s(:)
type(affine) :: c
integer :: k
c = a
do k = 1, a%nnz
   c%val(k) = s(a%row(k))*a%val(k)
end do
c%cst = s*a%cst
end function aff_scale_rows

!> sum of the rows (one row)
function aff_sum(a) result(c)
type(affine), intent(in) :: a
type(affine) :: c
call aff_alloc(c, 1, a%nnz)
c%row = 1
c%col = a%col
c%val = a%val
c%cst = sum(a%cst)
end function aff_sum

!> sum_i w(i) a(i) (one row)
function aff_dot(w, a) result(c)
real(kind=dp), intent(in) :: w(:)
type(affine), intent(in) :: a
type(affine) :: c
c = aff_sum(aff_scale_rows(a, w))
end function aff_dot

!> mat @ a for a dense mat(k, a%m)
function aff_matmul(mat, a) result(c)
real(kind=dp), intent(in) :: mat(:, :)
type(affine), intent(in) :: a
type(affine) :: c
integer :: k, i, p, nr
if (size(mat, 2) /= a%m) error stop 'aff_matmul: shape mismatch'
nr = size(mat, 1)
call aff_alloc(c, nr, nr*a%nnz)
p = 0
do k = 1, a%nnz
   do i = 1, nr
      p = p + 1
      c%row(p) = i
      c%col(p) = a%col(k)
      c%val(p) = mat(i, a%row(k))*a%val(k)
   end do
end do
c%cst = matmul(mat, a%cst)
end function aff_matmul

!> a one-row expression repeated m times
function aff_broadcast(a, m) result(c)
type(affine), intent(in) :: a
integer, intent(in) :: m
type(affine) :: c
integer :: i, k, p
if (a%m /= 1) error stop 'aff_broadcast: expression must have one row'
call aff_alloc(c, m, m*a%nnz)
p = 0
do i = 1, m
   do k = 1, a%nnz
      p = p + 1
      c%row(p) = i
      c%col(p) = a%col(k)
      c%val(p) = a%val(k)
   end do
end do
c%cst = a%cst(1)
end function aff_broadcast

!> the rows idx of a
function aff_select(a, idx) result(c)
type(affine), intent(in) :: a
integer, intent(in) :: idx(:)
type(affine) :: c
integer, allocatable :: newpos(:)
integer :: k, p, i
allocate (newpos(a%m))
newpos = 0
do i = 1, size(idx)
   newpos(idx(i)) = i
end do
if (size(idx) /= count(newpos > 0)) error stop 'aff_select: repeated rows'
call aff_alloc(c, size(idx), count(newpos(a%row(1:a%nnz)) > 0))
p = 0
do k = 1, a%nnz
   if (newpos(a%row(k)) > 0) then
      p = p + 1
      c%row(p) = newpos(a%row(k))
      c%col(p) = a%col(k)
      c%val(p) = a%val(k)
   end if
end do
c%cst = a%cst(idx)
end function aff_select

!> row i of a
function aff_row(a, i) result(c)
type(affine), intent(in) :: a
integer, intent(in) :: i
type(affine) :: c
c = aff_select(a, [i])
end function aff_row

!> [a; b]
function aff_vstack(a, b) result(c)
type(affine), intent(in) :: a, b
type(affine) :: c
call aff_alloc(c, a%m + b%m, a%nnz + b%nnz)
c%row = [a%row, b%row + a%m]
c%col = [a%col, b%col]
c%val = [a%val, b%val]
c%cst = [a%cst, b%cst]
end function aff_vstack

!> value at x
function aff_eval(a, x) result(v)
type(affine), intent(in) :: a
real(kind=dp), intent(in) :: x(:)
real(kind=dp), allocatable :: v(:)
integer :: k
v = a%cst
do k = 1, a%nnz
   v(a%row(k)) = v(a%row(k)) + a%val(k)*x(a%col(k))
end do
end function aff_eval

logical function aff_is_constant(a)
type(affine), intent(in) :: a
aff_is_constant = a%nnz == 0
if (.not. aff_is_constant) aff_is_constant = all(a%val == 0.0_dp)
end function aff_is_constant

! ---------------------------------------------------------------- builder

!> k new free variables; returns their expression (first index in first)
function cb_new_var(self, k, first) result(a)
class(conic_builder), intent(inout) :: self
integer, intent(in) :: k
integer, intent(out), optional :: first
type(affine) :: a
if (present(first)) first = self%n + 1
a = aff_var(self%n + 1, k)
self%n = self%n + k
end function cb_new_var

!> k new nonnegative variables
function cb_new_nonneg_var(self, k) result(a)
class(conic_builder), intent(inout) :: self
integer, intent(in) :: k
type(affine) :: a
a = self%new_var(k)
call self%add_ge(a)
end function cb_new_nonneg_var

subroutine add_block(self, kind, e, dim)
class(conic_builder), intent(inout) :: self
integer, intent(in) :: kind
type(affine), intent(in) :: e
integer, intent(in), optional :: dim
type(cblock), allocatable :: tmp(:)
if (.not. allocated(self%blocks)) allocate (self%blocks(16))
if (self%nblocks == size(self%blocks)) then
   allocate (tmp(2*size(self%blocks)))
   tmp(1:self%nblocks) = self%blocks(1:self%nblocks)
   call move_alloc(tmp, self%blocks)
end if
self%nblocks = self%nblocks + 1
self%blocks(self%nblocks)%kind = kind
self%blocks(self%nblocks)%e = e
self%blocks(self%nblocks)%dim = 0
if (present(dim)) self%blocks(self%nblocks)%dim = dim
end subroutine add_block

!> e == 0
subroutine cb_add_eq(self, e)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
if (e%m > 0) call add_block(self, blk_zero, e)
end subroutine cb_add_eq

!> e >= 0
subroutine cb_add_ge(self, e)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
if (e%m > 0) call add_block(self, blk_nonneg, e)
end subroutine cb_add_ge

!> e <= 0
subroutine cb_add_le(self, e)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
if (e%m > 0) call add_block(self, blk_nonneg, aff_scale(e, -1.0_dp))
end subroutine cb_add_le

!> ||e(2:)||_2 <= e(1)
subroutine cb_add_soc(self, e)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
call add_block(self, blk_soc, e)
end subroutine cb_add_soc

!> (x(i), y(i), z(i)) in the exponential cone {y exp(x/y) <= z} for each i (rows of x, y, z)
subroutine cb_add_exp(self, x, y, z)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: x, y, z
type(affine) :: e
integer :: k
! interleave: rows 3i-2, 3i-1, 3i
e = aff_vstack(aff_vstack(x, y), z)
do k = 1, e%nnz
   e%row(k) = interleave(e%row(k), x%m)
end do
e%cst = [(e%cst(deinterleave(k, x%m)), k=1, 3*x%m)]
call add_block(self, blk_exp, e)
contains
   pure integer function interleave(r, m)
   integer, intent(in) :: r, m
   interleave = 3*(mod(r - 1, m)) + (r - 1)/m + 1
   end function interleave
   pure integer function deinterleave(r, m)
   integer, intent(in) :: r, m
   deinterleave = mod(r - 1, 3)*m + (r - 1)/3 + 1
   end function deinterleave
end subroutine cb_add_exp

!> the symmetric matrix whose upper triangle (column-major: (1,1),(1,2),(2,2),(1,3),...) is
!> given by the rows of e is positive semidefinite
subroutine cb_add_psd(self, e, n)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
integer, intent(in) :: n
real(kind=dp), allocatable :: s(:)
integer :: i, j, k
allocate (s(n*(n + 1)/2))
k = 0
do j = 1, n
   do i = 1, j
      k = k + 1
      s(k) = merge(1.0_dp, sqrt(2.0_dp), i == j)
   end do
end do
call add_block(self, blk_psd, aff_scale_rows(e, s), n)
end subroutine cb_add_psd

!> t with t >= |e| elementwise
function cb_abs_epi(self, e) result(t)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
type(affine) :: t
t = self%new_var(e%m)
call self%add_ge(aff_sub(t, e))
call self%add_ge(aff_add(t, e))
end function cb_abs_epi

!> t with t >= max(e, 0) elementwise
function cb_pos_epi(self, e) result(t)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
type(affine) :: t
t = self%new_nonneg_var(e%m)
call self%add_ge(aff_sub(t, e))
end function cb_pos_epi

!> scalar t with t >= max_i e(i)
function cb_max_epi(self, e) result(t)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
type(affine) :: t
t = self%new_var(1)
call self%add_ge(aff_sub(aff_broadcast(t, e%m), e))
end function cb_max_epi

!> scalar t with t >= ||e||_2
function cb_norm2_epi(self, e) result(t)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
type(affine) :: t
t = self%new_var(1)
call self%add_soc(aff_vstack(t, e))
end function cb_norm2_epi

!> add the one-row expression e to the (minimized) objective
subroutine cb_add_objective(self, e)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
if (e%m /= 1) error stop 'add_objective: expression must have one row'
if (self%lin_obj%m == 0) then
   self%lin_obj = e
else
   self%lin_obj = aff_add(self%lin_obj, e)
end if
end subroutine cb_add_objective

!> add sum_i coef(i) x(idx(i))^2 to the objective
subroutine cb_add_quadratic(self, idx, coef)
class(conic_builder), intent(inout) :: self
integer, intent(in) :: idx(:)
real(kind=dp), intent(in) :: coef(:)
if (.not. allocated(self%q_idx)) allocate (self%q_idx(0), self%q_coef(0))
self%q_idx = [self%q_idx, idx]
self%q_coef = [self%q_coef, coef]
self%nq = size(self%q_idx)
end subroutine cb_add_quadratic

!> add coef * ||e||^2 to the objective (through auxiliary variables u = e); returns the
!> indices of u
function cb_add_sum_squares(self, e, coef) result(idx)
class(conic_builder), intent(inout) :: self
type(affine), intent(in) :: e
real(kind=dp), intent(in) :: coef
integer, allocatable :: idx(:)
type(affine) :: u
integer :: first, i
u = self%new_var(e%m, first)
call self%add_eq(aff_sub(u, e))
idx = [(first + i - 1, i=1, e%m)]
call self%add_quadratic(idx, [(coef, i=1, e%m)])
end function cb_add_sum_squares

!> assemble the problem and solve it with Clarabel; x is the primal solution
subroutine cb_solve(self, settings, x, status, obj_val)
class(conic_builder), intent(inout) :: self
type(clarabel_settings), intent(in) :: settings
real(kind=dp), allocatable, intent(out) :: x(:)
integer, intent(out) :: status
real(kind=dp), intent(out), optional :: obj_val
type(csc_matrix) :: p, a
type(cone_spec), allocatable :: cones(:)
type(clarabel_solution) :: sol
real(kind=dp), allocatable :: q(:), b(:), avals(:)
integer, allocatable :: arows(:), acols(:), order(:)
integer :: nnz, m, k, ib, pass, nzero, nnonneg, nc, i
integer :: kinds(2)
real(kind=dp) :: c0
! objective
allocate (q(self%n))
q = 0.0_dp
c0 = 0.0_dp
if (self%lin_obj%m == 1) then
   do k = 1, self%lin_obj%nnz
      q(self%lin_obj%col(k)) = q(self%lin_obj%col(k)) + self%lin_obj%val(k)
   end do
   c0 = self%lin_obj%cst(1)
end if
if (self%nq > 0) then
   p = csc_from_triplets(self%n, self%n, self%q_idx, self%q_idx, 2.0_dp*self%q_coef)
else
   p = csc_from_triplets(self%n, self%n, [integer ::], [integer ::], [real(kind=dp) ::])
end if
! order of the blocks: equalities, inequalities, then the other cones in order
allocate (order(self%nblocks))
nc = 0
kinds = [blk_zero, blk_nonneg]
do pass = 1, 2
   do ib = 1, self%nblocks
      if (self%blocks(ib)%kind == kinds(pass)) then
         nc = nc + 1
         order(nc) = ib
      end if
   end do
end do
nzero = 0
nnonneg = 0
do ib = 1, self%nblocks
   if (self%blocks(ib)%kind == blk_zero) nzero = nzero + self%blocks(ib)%e%m
   if (self%blocks(ib)%kind == blk_nonneg) nnonneg = nnonneg + self%blocks(ib)%e%m
   if (self%blocks(ib)%kind > blk_nonneg) then
      nc = nc + 1
      order(nc) = ib
   end if
end do
nnz = 0
m = 0
do ib = 1, self%nblocks
   nnz = nnz + self%blocks(ib)%e%nnz
   m = m + self%blocks(ib)%e%m
end do
allocate (arows(nnz), acols(nnz), avals(nnz), b(m), cones(0))
if (nzero > 0) cones = [cones, zero_cone(nzero)]
if (nnonneg > 0) cones = [cones, nonneg_cone(nnonneg)]
nnz = 0
m = 0
do i = 1, nc
   ib = order(i)
   associate (e => self%blocks(ib)%e)
      arows(nnz + 1:nnz + e%nnz) = e%row(1:e%nnz) + m
      acols(nnz + 1:nnz + e%nnz) = e%col(1:e%nnz)
      avals(nnz + 1:nnz + e%nnz) = -e%val(1:e%nnz)
      b(m + 1:m + e%m) = e%cst
      nnz = nnz + e%nnz
      m = m + e%m
      select case (self%blocks(ib)%kind)
      case (blk_soc)
         cones = [cones, soc_cone(e%m)]
      case (blk_exp)
         do k = 1, e%m/3
            cones = [cones, exp_cone()]
         end do
      case (blk_psd)
         cones = [cones, psd_triangle_cone(self%blocks(ib)%dim)]
      end select
   end associate
end do
a = csc_from_triplets(m, self%n, arows, acols, avals)
call clarabel_solve(p, q, a, b, cones, sol, settings)
status = sol%status
x = sol%x
if (present(obj_val)) obj_val = sol%obj_val + c0
end subroutine cb_solve

end module skf_conic_builder
