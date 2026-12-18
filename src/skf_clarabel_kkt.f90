!> KKT system of the Clarabel solver: assembly of the quasidefinite KKT matrix (upper
!> triangle, with sparse expansions of large second-order and generalized power cones),
!> static and dynamic regularization, LDL^T factorization by QDLDL with AMD ordering,
!> iterative refinement, and the homogeneous embedding step solves.
!> Translation of Clarabel.rs src/solver/core/kktsolvers/direct/quasidef and
!> src/solver/implementations/default/kktsystem.rs (Apache-2.0).
module skf_clarabel_kkt
use skf_kinds, only: dp
use skf_sparse, only: csc_matrix, csc_nnz, csc_symv_upper, csc_quad_form_upper
use skf_qdldl, only: qdldl_factorisation, qdldl_new, qdldl_refactor, qdldl_solve, &
   qdldl_update_values, qdldl_scale_values
use skf_clarabel_types, only: clarabel_settings, cone_soc, cone_genpow
use skf_clarabel_cones, only: composite_cone, cone_hs_is_diagonal, cone_is_sparse_expandable, &
   cc_get_hs, cc_mul_hs, cc_delta_s_from_delta_z_offset
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_is_nan
implicit none
private
public :: clarabel_variables, variables_new, kkt_system, kkt_system_new, kkt_system_update, &
   kkt_system_solve, kkt_system_solve_initial_point

!> iterate of the homogeneous embedding
type :: clarabel_variables
   real(kind=dp), allocatable :: x(:), s(:), z(:)
   real(kind=dp) :: tau = 1.0_dp, kappa = 1.0_dp
end type clarabel_variables

!> KKT index map of one sparse-expanded cone
type :: sparse_map
   integer :: kind = 0
   integer, allocatable :: u(:), v(:)            !< SOC: off-diagonal columns
   integer, allocatable :: p(:), q(:), r(:)      !< generalized power cone columns
   integer, allocatable :: d(:)                  !< diagonal entries of the extra columns
   integer, allocatable :: dsigns(:)
end type sparse_map

!> direct LDL KKT solver (DirectLDLKKTSolver) and the constant parts of the step solves
type :: kkt_system
   integer :: m = 0, n = 0, p = 0
   real(kind=dp), allocatable :: x(:), b(:), work1(:), work2(:)
   integer, allocatable :: map_p(:), map_a(:), map_hs(:), diag_full(:)
   type(sparse_map), allocatable :: smaps(:)
   integer, allocatable :: smap_cone(:)          !< cone index of each sparse map
   integer, allocatable :: dsigns(:)
   real(kind=dp), allocatable :: hsblocks(:)
   type(csc_matrix) :: kkt
   type(qdldl_factorisation) :: ldl
   real(kind=dp) :: diagonal_regularizer = 0.0_dp
   ! DefaultKKTSystem work
   real(kind=dp), allocatable :: x1(:), z1(:), x2(:), z2(:), workx(:), workz(:), work_conic(:)
end type kkt_system

contains

subroutine variables_new(v, n, m)
type(clarabel_variables), intent(out) :: v
integer, intent(in) :: n, m
allocate (v%x(n), v%s(m), v%z(m))
v%x = 0.0_dp
v%s = 0.0_dp
v%z = 0.0_dp
v%tau = 1.0_dp
v%kappa = 1.0_dp
end subroutine variables_new

!> assemble the KKT matrix [P A'; A -Hs] (upper triangle) and its symbolic factorization
subroutine kkt_system_new(ks, p, a, cones, settings)
type(kkt_system), intent(out) :: ks
type(csc_matrix), intent(in) :: p, a
type(composite_cone), intent(in) :: cones
type(clarabel_settings), intent(in) :: settings
integer :: m, n, nsparse, i, ntot
m = a%m
n = a%n
ks%m = m
ks%n = n
! sparse expansion maps
nsparse = 0
do i = 1, size(cones%cones)
   if (cone_is_sparse_expandable(cones%cones(i))) nsparse = nsparse + 1
end do
allocate (ks%smaps(nsparse), ks%smap_cone(nsparse))
nsparse = 0
ks%p = 0
do i = 1, size(cones%cones)
   if (.not. cone_is_sparse_expandable(cones%cones(i))) cycle
   nsparse = nsparse + 1
   ks%smap_cone(nsparse) = i
   associate (sm => ks%smaps(nsparse), c => cones%cones(i))
      sm%kind = c%kind
      if (c%kind == cone_soc) then
         allocate (sm%u(c%numel), sm%v(c%numel), sm%d(2))
         sm%dsigns = [-1, 1]
      else
         allocate (sm%p(c%numel), sm%q(c%dim1), sm%r(c%dim2), sm%d(3))
         sm%dsigns = [-1, -1, 1]
      end if
      ks%p = ks%p + size(sm%d)
   end associate
end do
ntot = n + m + ks%p
call assemble_kkt(ks, p, a, cones)
allocate (ks%x(ntot), ks%b(ntot), ks%work1(ntot), ks%work2(ntot), ks%dsigns(ntot))
ks%x = 0.0_dp
ks%b = 0.0_dp
ks%work1 = 0.0_dp
ks%work2 = 0.0_dp
ks%dsigns = 1
ks%dsigns(n + 1:n + m) = -1
ntot = n + m
do i = 1, nsparse
   ks%dsigns(ntot + 1:ntot + size(ks%smaps(i)%d)) = ks%smaps(i)%dsigns
   ntot = ntot + size(ks%smaps(i)%d)
end do
allocate (ks%hsblocks(size(ks%map_hs)))
ks%hsblocks = 0.0_dp
call qdldl_new(ks%ldl, ks%kkt, dsigns=ks%dsigns, &
   regularize_enable=settings%dynamic_regularization_enable, &
   regularize_eps=settings%dynamic_regularization_eps, &
   regularize_delta=settings%dynamic_regularization_delta, amd_dense_scale=1.5_dp, &
   logical=.true.)
allocate (ks%x1(n), ks%z1(m), ks%x2(n), ks%z2(m), ks%workx(n), ks%workz(m), ks%work_conic(m))
ks%x1 = 0.0_dp
ks%z1 = 0.0_dp
ks%x2 = 0.0_dp
ks%z2 = 0.0_dp
ks%workx = 0.0_dp
ks%workz = 0.0_dp
ks%work_conic = 0.0_dp
end subroutine kkt_system_new

!> build the upper triangular KKT matrix and the index maps (assemble_kkt_matrix, Triu)
subroutine assemble_kkt(ks, p, a, cones)
type(kkt_system), intent(inout) :: ks
type(csc_matrix), intent(in) :: p, a
type(composite_cone), intent(in) :: cones
integer, allocatable :: cnt(:), nxt(:)
integer :: m, n, ntot, j, k, i, row, dim, pcol, ism, col, r, kidx, nnz
logical :: missing
m = ks%m
n = ks%n
ntot = n + m + ks%p
allocate (cnt(ntot))
cnt = 0
! column counts
do j = 1, n
   cnt(j) = cnt(j) + p%colptr(j + 1) - p%colptr(j)
   missing = p%colptr(j) == p%colptr(j + 1)
   if (.not. missing) missing = p%rowval(p%colptr(j + 1) - 1) /= j
   if (missing) cnt(j) = cnt(j) + 1
end do
do k = 1, csc_nnz(a)
   cnt(n + a%rowval(k)) = cnt(n + a%rowval(k)) + 1
end do
pcol = n + m + 1
ism = 0
do i = 1, size(cones%cones)
   row = cones%rng_start(i) + n
   dim = cones%cones(i)%numel
   if (cone_hs_is_diagonal(cones%cones(i))) then
      cnt(row:row + dim - 1) = cnt(row:row + dim - 1) + 1
   else
      do k = 1, dim
         cnt(row + k - 1) = cnt(row + k - 1) + k
      end do
   end if
   if (cone_is_sparse_expandable(cones%cones(i))) then
      ism = ism + 1
      if (cones%cones(i)%kind == cone_soc) then
         cnt(pcol) = cnt(pcol) + dim
         cnt(pcol + 1) = cnt(pcol + 1) + dim
         cnt(pcol:pcol + 1) = cnt(pcol:pcol + 1) + 1
         pcol = pcol + 2
      else
         cnt(pcol) = cnt(pcol) + cones%cones(i)%dim1
         cnt(pcol + 1) = cnt(pcol + 1) + cones%cones(i)%dim2
         cnt(pcol + 2) = cnt(pcol + 2) + dim
         cnt(pcol:pcol + 2) = cnt(pcol:pcol + 2) + 1
         pcol = pcol + 3
      end if
   end if
end do
nnz = sum(cnt)
ks%kkt%m = ntot
ks%kkt%n = ntot
allocate (ks%kkt%colptr(ntot + 1), ks%kkt%rowval(nnz), ks%kkt%nzval(nnz))
ks%kkt%colptr(1) = 1
do j = 1, ntot
   ks%kkt%colptr(j + 1) = ks%kkt%colptr(j) + cnt(j)
end do
nxt = ks%kkt%colptr(1:ntot)
k = 0
if (size(cones%cones) > 0) k = cones%blk_end(size(cones%cones))
allocate (ks%map_p(csc_nnz(p)), ks%map_a(csc_nnz(a)), ks%map_hs(k), ks%diag_full(ntot))
! P (upper triangle)
do j = 1, n
   do k = p%colptr(j), p%colptr(j + 1) - 1
      call put(j, p%rowval(k), p%nzval(k), ks%map_p(k))
   end do
end do
! missing diagonal of P
do j = 1, n
   missing = p%colptr(j) == p%colptr(j + 1)
   if (.not. missing) missing = p%rowval(p%colptr(j + 1) - 1) /= j
   if (missing) call put(j, j, 0.0_dp)
end do
! A' in the upper right block
do i = 1, n
   do k = a%colptr(i), a%colptr(i + 1) - 1
      call put(a%rowval(k) + n, i, a%nzval(k), ks%map_a(k))
   end do
end do
! Hs blocks and sparse expansions
pcol = n + m + 1
ism = 0
do i = 1, size(cones%cones)
   row = cones%rng_start(i) + n
   dim = cones%cones(i)%numel
   kidx = cones%blk_start(i)
   if (cone_hs_is_diagonal(cones%cones(i))) then
      do col = row, row + dim - 1
         call put(col, col, 0.0_dp, ks%map_hs(kidx))
         kidx = kidx + 1
      end do
   else
      do col = row, row + dim - 1
         do r = row, col
            call put(col, r, 0.0_dp, ks%map_hs(kidx))
            kidx = kidx + 1
         end do
      end do
   end if
   if (cone_is_sparse_expandable(cones%cones(i))) then
      ism = ism + 1
      associate (sm => ks%smaps(ism))
         if (sm%kind == cone_soc) then
            do k = 1, dim
               call put(pcol, row + k - 1, 0.0_dp, sm%v(k))
            end do
            do k = 1, dim
               call put(pcol + 1, row + k - 1, 0.0_dp, sm%u(k))
            end do
            do k = 1, 2
               call put(pcol + k - 1, pcol + k - 1, 0.0_dp, sm%d(k))
            end do
            pcol = pcol + 2
         else
            do k = 1, size(sm%q)
               call put(pcol, row + k - 1, 0.0_dp, sm%q(k))
            end do
            do k = 1, size(sm%r)
               call put(pcol + 1, row + size(sm%q) + k - 1, 0.0_dp, sm%r(k))
            end do
            do k = 1, dim
               call put(pcol + 2, row + k - 1, 0.0_dp, sm%p(k))
            end do
            do k = 1, 3
               call put(pcol + k - 1, pcol + k - 1, 0.0_dp, sm%d(k))
            end do
            pcol = pcol + 3
         end if
      end associate
   end if
end do
! the diagonal is the last entry of each column
do j = 1, ntot
   ks%diag_full(j) = ks%kkt%colptr(j + 1) - 1
end do
contains
subroutine put(col, row, val, idx)
integer, intent(in) :: col, row
real(kind=dp), intent(in) :: val
integer, intent(out), optional :: idx
integer :: dest
dest = nxt(col)
ks%kkt%rowval(dest) = row
ks%kkt%nzval(dest) = val
if (present(idx)) idx = dest
nxt(col) = nxt(col) + 1
end subroutine put
end subroutine assemble_kkt

!> set KKT entries (in the unpermuted copy and in the factorization's permuted copy)
subroutine update_values(kkt, ldl, idx, values)
type(csc_matrix), intent(inout) :: kkt
type(qdldl_factorisation), intent(inout) :: ldl
integer, intent(in) :: idx(:)
real(kind=dp), intent(in) :: values(:)
kkt%nzval(idx) = values
call qdldl_update_values(ldl, idx, values)
end subroutine update_values

subroutine scale_values(kkt, ldl, idx, scale)
type(csc_matrix), intent(inout) :: kkt
type(qdldl_factorisation), intent(inout) :: ldl
integer, intent(in) :: idx(:)
real(kind=dp), intent(in) :: scale
kkt%nzval(idx) = kkt%nzval(idx)*scale
call qdldl_scale_values(ldl, idx, scale)
end subroutine scale_values

!> new cone scalings: refactor the KKT matrix and solve for the constant right-hand side
logical function kkt_system_update(ks, cones, q, b, settings) result(ok)
type(kkt_system), intent(inout) :: ks
type(composite_cone), intent(in) :: cones
real(kind=dp), intent(in) :: q(:), b(:)
type(clarabel_settings), intent(in) :: settings
integer :: i, ic
real(kind=dp) :: eta2, sqrtmu
call cc_get_hs(cones, ks%hsblocks)
ks%hsblocks = -ks%hsblocks
call update_values(ks%kkt, ks%ldl, ks%map_hs, ks%hsblocks)
do i = 1, size(ks%smaps)
   ic = ks%smap_cone(i)
   associate (sm => ks%smaps(i), c => cones%cones(ic))
      if (sm%kind == cone_soc) then
         eta2 = c%eta*c%eta
         call update_values(ks%kkt, ks%ldl, sm%u, c%su)
         call update_values(ks%kkt, ks%ldl, sm%v, c%sv)
         call scale_values(ks%kkt, ks%ldl, sm%u, -eta2)
         call scale_values(ks%kkt, ks%ldl, sm%v, -eta2)
         call update_values(ks%kkt, ks%ldl, sm%d, [-eta2, eta2])
      else if (sm%kind == cone_genpow) then
         sqrtmu = sqrt(c%gmu)
         call update_values(ks%kkt, ks%ldl, sm%q, c%gq)
         call update_values(ks%kkt, ks%ldl, sm%r, c%gr)
         call update_values(ks%kkt, ks%ldl, sm%p, c%gp)
         call scale_values(ks%kkt, ks%ldl, sm%q, -sqrtmu)
         call scale_values(ks%kkt, ks%ldl, sm%r, -sqrtmu)
         call scale_values(ks%kkt, ks%ldl, sm%p, -sqrtmu)
         call update_values(ks%kkt, ks%ldl, sm%d, [-1.0_dp, -1.0_dp, 1.0_dp])
      end if
   end associate
end do
ok = regularize_and_refactor(ks, settings)
if (.not. ok) return
! constant part of the step solves: [P A'; A -Hs] [x2; z2] = [-q; b]
ks%workx = -q
call setrhs(ks, ks%workx, b)
ok = ldl_solve(ks, settings)
if (ok) then
   ks%x2 = ks%x(1:ks%n)
   ks%z2 = ks%x(ks%n + 1:ks%n + ks%m)
end if
end function kkt_system_update

logical function regularize_and_refactor(ks, settings) result(ok)
type(kkt_system), intent(inout) :: ks
type(clarabel_settings), intent(in) :: settings
real(kind=dp) :: epsr
integer :: ntot
ntot = size(ks%diag_full)
if (settings%static_regularization_enable) then
   ks%work1(1:ntot) = ks%kkt%nzval(ks%diag_full)
   epsr = settings%static_regularization_constant + &
          settings%static_regularization_proportional*norm_inf(ks%work1(1:ntot))
   where (ks%dsigns == 1)
      ks%work2 = ks%work1 + epsr
   elsewhere
      ks%work2 = ks%work1 - epsr
   end where
   call update_values(ks%kkt, ks%ldl, ks%diag_full, ks%work2(1:ntot))
   ks%diagonal_regularizer = epsr
end if
call qdldl_refactor(ks%ldl, ok)
if (settings%static_regularization_enable) then
   ks%kkt%nzval(ks%diag_full) = ks%work1(1:ntot)
end if
end function regularize_and_refactor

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

subroutine setrhs(ks, rhsx, rhsz)
type(kkt_system), intent(inout) :: ks
real(kind=dp), intent(in) :: rhsx(:), rhsz(:)
ks%b(1:ks%n) = rhsx
ks%b(ks%n + 1:ks%n + ks%m) = rhsz
ks%b(ks%n + ks%m + 1:) = 0.0_dp
end subroutine setrhs

!> solve with the current right-hand side, with iterative refinement
logical function ldl_solve(ks, settings) result(ok)
type(kkt_system), intent(inout) :: ks
type(clarabel_settings), intent(in) :: settings
ks%x = ks%b
call qdldl_solve(ks%ldl, ks%x)
if (settings%iterative_refinement_enable) then
   ok = iterative_refinement(ks, settings)
else
   ok = all(ieee_is_finite(ks%x))
end if
end function ldl_solve

logical function iterative_refinement(ks, settings) result(ok)
type(kkt_system), intent(inout) :: ks
type(clarabel_settings), intent(in) :: settings
real(kind=dp) :: normb, norme, lastnorme, improved_ratio
integer :: it
normb = norm_inf(ks%b)
norme = refine_error(ks%x)
ok = .false.
if (.not. ieee_is_finite(norme)) return
do it = 1, settings%iterative_refinement_max_iter
   if (norme <= settings%iterative_refinement_abstol + &
       settings%iterative_refinement_reltol*normb) exit
   lastnorme = norme
   ks%work2 = ks%work1
   call qdldl_solve(ks%ldl, ks%work2)
   ks%work2 = ks%work2 + ks%x
   norme = refine_error(ks%work2)
   if (.not. ieee_is_finite(norme)) return
   improved_ratio = lastnorme/norme
   if (improved_ratio < settings%iterative_refinement_stop_ratio) then
      if (improved_ratio > 1.0_dp) ks%x = ks%work2
      exit
   end if
   ks%x = ks%work2
end do
ok = .true.
contains
!> work1 = b - K*xi, returning its infinity norm
real(kind=dp) function refine_error(xi) result(nrm)
real(kind=dp), intent(in) :: xi(:)
ks%work1 = ks%b
call csc_symv_upper(ks%kkt, xi, ks%work1, -1.0_dp, 1.0_dp)
nrm = norm_inf(ks%work1)
end function refine_error
end function iterative_refinement

!> solve the Newton system for the step (lhs) given the right-hand side rhs
logical function kkt_system_solve(ks, lhs, rhs, p, q, b, vars, cones, affine, settings) result(ok)
type(kkt_system), intent(inout) :: ks
type(clarabel_variables), intent(inout) :: lhs
type(clarabel_variables), intent(in) :: rhs, vars
type(csc_matrix), intent(in) :: p
real(kind=dp), intent(in) :: q(:), b(:)
type(composite_cone), intent(inout) :: cones
logical, intent(in) :: affine
type(clarabel_settings), intent(in) :: settings
real(kind=dp) :: tau_num, tau_den
ks%workx = rhs%x
if (affine) then
   ks%work_conic = vars%s
else
   call cc_delta_s_from_delta_z_offset(cones, ks%work_conic, rhs%s, lhs%z, vars%z)
end if
ks%workz = ks%work_conic - rhs%z
call setrhs(ks, ks%workx, ks%workz)
ok = ldl_solve(ks, settings)
if (.not. ok) return
ks%x1 = ks%x(1:ks%n)
ks%z1 = ks%x(ks%n + 1:ks%n + ks%m)
! xi = x/tau
ks%workx = (1.0_dp/vars%tau)*vars%x
tau_num = rhs%tau - rhs%kappa/vars%tau + dot_product(q, ks%x1) + dot_product(b, ks%z1) + &
          2.0_dp*csc_quad_form_upper(p, ks%workx, ks%x1)
ks%workx = ks%workx - ks%x2
tau_den = vars%kappa/vars%tau - dot_product(q, ks%x2) - dot_product(b, ks%z2)
tau_den = tau_den + csc_quad_form_upper(p, ks%workx, ks%workx) - &
          csc_quad_form_upper(p, ks%x2, ks%x2)
lhs%tau = tau_num/tau_den
lhs%x = ks%x1 + lhs%tau*ks%x2
lhs%z = ks%z1 + lhs%tau*ks%z2
call cc_mul_hs(cones, lhs%s, lhs%z, ks%workz)
lhs%s = -lhs%s - ks%work_conic
lhs%kappa = -(rhs%kappa + vars%kappa*lhs%tau)/vars%tau
end function kkt_system_solve

!> initial point for symmetric cones (solve_initial_point)
logical function kkt_system_solve_initial_point(ks, vars, p, q, b, settings) result(ok)
type(kkt_system), intent(inout) :: ks
type(clarabel_variables), intent(inout) :: vars
type(csc_matrix), intent(in) :: p
real(kind=dp), intent(in) :: q(:), b(:)
type(clarabel_settings), intent(in) :: settings
if (csc_nnz(p) == 0) then
   ks%workx = 0.0_dp
   ks%workz = b
   call setrhs(ks, ks%workx, ks%workz)
   ok = ldl_solve(ks, settings)
   if (.not. ok) return
   vars%x = ks%x(1:ks%n)
   vars%s = -ks%x(ks%n + 1:ks%n + ks%m)
   ks%workx = -q
   ks%workz = 0.0_dp
   call setrhs(ks, ks%workx, ks%workz)
   ok = ldl_solve(ks, settings)
   if (ok) vars%z = ks%x(ks%n + 1:ks%n + ks%m)
else
   ks%workx = -q
   ks%workz = b
   call setrhs(ks, ks%workx, ks%workz)
   ok = ldl_solve(ks, settings)
   if (.not. ok) return
   vars%x = ks%x(1:ks%n)
   vars%z = ks%x(ks%n + 1:ks%n + ks%m)
   vars%s = -vars%z
end if
end function kkt_system_solve_initial_point

end module skf_clarabel_kkt
