!> Translation of skfolio/prior/_model/_family_constraint_basis.py: FamilyConstraint,
!> FamilyConstraintBasis and compute_family_constraint_basis, the compact representation of
!> benchmark-weighted zero-sum constraints within factor families (e.g. industries), giving the
!> change of basis between the full factor space R^K and a reduced full-rank space R^K_red.
!>
!> For each constrained family one factor k is dropped; retained factors j are reparameterized
!> with the time-varying ratios r_t(j) = c_t(j) / c_t(k), c_t(j) = sum_i w_bench(t,i) B(t,i,j).
!> Indices are 1-based. Observation indices default to the last observation (Python's -1).
module skf_family_constraint_basis
use skf_kinds, only: dp, is_finite, is_nan, raise_error, skf_value_error
implicit none
private
public :: family_constraint, family_constraint_basis, compute_family_constraint_basis, &
   make_family_constraint_basis

!> one benchmark-weighted zero-sum constrained family
type :: family_constraint
   character(len=:), allocatable :: family_name
   integer, allocatable :: full_factor_indices(:)   !< (m) full-basis indices (1-based)
   integer :: dropped_index_in_family = 1             !< local position of the dropped factor
contains
   procedure :: family_size => fc_family_size
   procedure :: retained_local_indices => fc_retained_local_indices
   procedure :: dropped_full_index => fc_dropped_full_index
   procedure :: retained_full_indices => fc_retained_full_indices
end type family_constraint

!> time-varying change of basis between the full and reduced factor spaces
type :: family_constraint_basis
   integer :: n_full_factors = 0
   type(family_constraint), allocatable :: family_constraints(:)
   real(kind=dp), allocatable :: constraint_ratios(:, :)  !< (n_observations, n_retained)
contains
   procedure :: validate => fcb_validate
   procedure :: n_observations => fcb_n_observations
   procedure :: n_constraints => fcb_n_constraints
   procedure :: n_reduced_factors => fcb_n_reduced_factors
   procedure :: dropped_full_indices => fcb_dropped_full_indices
   procedure :: retained_full_indices => fcb_retained_full_indices
   procedure :: full_to_reduced_index => fcb_full_to_reduced_index
   procedure :: select_observations => fcb_select_observations
   procedure :: slice_observations => fcb_slice_observations
   procedure :: with_constraint_ratios => fcb_with_constraint_ratios
   procedure :: append_passthrough_factors => fcb_append_passthrough_factors
   procedure :: reduced_factor_names => fcb_reduced_factor_names
   procedure :: reduce_exposures => fcb_reduce_exposures
   procedure :: reduce_loading_matrix => fcb_reduce_loading_matrix
   procedure, private :: fcb_reduce_factor_returns_2d, fcb_reduce_factor_returns_1d
   generic :: reduce_factor_returns => fcb_reduce_factor_returns_2d, &
      fcb_reduce_factor_returns_1d
   procedure :: reduce_factor_mu => fcb_reduce_factor_mu
   procedure, private :: fcb_reduce_factor_covariance_2d, fcb_reduce_factor_covariance_3d
   generic :: reduce_factor_covariance => fcb_reduce_factor_covariance_2d, &
      fcb_reduce_factor_covariance_3d
   procedure, private :: fcb_expand_factor_returns_2d, fcb_expand_factor_returns_1d
   generic :: expand_factor_returns => fcb_expand_factor_returns_2d, &
      fcb_expand_factor_returns_1d
   procedure :: expand_factor_mu => fcb_expand_factor_mu
   procedure, private :: fcb_expand_factor_covariance_2d, fcb_expand_factor_covariance_3d
   generic :: expand_factor_covariance => fcb_expand_factor_covariance_2d, &
      fcb_expand_factor_covariance_3d
   procedure, private :: fcb_project_coordinates_2d, fcb_project_coordinates_1d
   generic :: project_factor_coordinates => fcb_project_coordinates_2d, &
      fcb_project_coordinates_1d
   procedure :: dropped_factor_reduced_weights => fcb_dropped_weights
   procedure, private :: ratio_offset => fcb_ratio_offset
   procedure, private :: family_reduced_indices => fcb_family_reduced_indices
end type family_constraint_basis

contains

! ------------------------------------------------------------------ FamilyConstraint

integer function fc_family_size(self)
class(family_constraint), intent(in) :: self
fc_family_size = size(self%full_factor_indices)
end function fc_family_size

function fc_retained_local_indices(self) result(idx)
class(family_constraint), intent(in) :: self
integer, allocatable :: idx(:)
integer :: i
idx = pack([(i, i=1, size(self%full_factor_indices))], &
   [(i, i=1, size(self%full_factor_indices))] /= self%dropped_index_in_family)
end function fc_retained_local_indices

integer function fc_dropped_full_index(self)
class(family_constraint), intent(in) :: self
fc_dropped_full_index = self%full_factor_indices(self%dropped_index_in_family)
end function fc_dropped_full_index

function fc_retained_full_indices(self) result(idx)
class(family_constraint), intent(in) :: self
integer, allocatable :: idx(:)
idx = self%full_factor_indices(self%retained_local_indices())
end function fc_retained_full_indices

! ------------------------------------------------------------- FamilyConstraintBasis

!> build and validate a basis
function make_family_constraint_basis(n_full_factors, family_constraints, constraint_ratios, &
   stat) result(b)
integer, intent(in) :: n_full_factors
type(family_constraint), intent(in) :: family_constraints(:)
real(kind=dp), intent(in) :: constraint_ratios(:, :)
integer, intent(out), optional :: stat
type(family_constraint_basis) :: b
b%n_full_factors = n_full_factors
b%family_constraints = family_constraints
b%constraint_ratios = constraint_ratios
call b%validate(stat)
end function make_family_constraint_basis

subroutine fcb_validate(self, stat)
class(family_constraint_basis), intent(in) :: self
integer, intent(out), optional :: stat
integer, allocatable :: all_idx(:)
integer :: i, j, width
if (present(stat)) stat = 0
if (self%n_full_factors < 1) then
   call raise_error(skf_value_error, 'n_full_factors must be a positive integer.', stat)
   return
end if
if (size(self%family_constraints) == 0) then
   call raise_error(skf_value_error, 'family_constraints must contain at least one family.', &
      stat)
   return
end if
allocate (all_idx(0))
width = 0
do i = 1, size(self%family_constraints)
   associate (f => self%family_constraints(i))
      if (f%family_size() < 2) then
         call raise_error(skf_value_error, &
            'A constrained family must contain at least two factors.', stat)
         return
      end if
      if (f%dropped_index_in_family < 1 .or. f%dropped_index_in_family > f%family_size()) then
         call raise_error(skf_value_error, 'dropped_index_in_family is out of bounds.', stat)
         return
      end if
      all_idx = [all_idx, f%full_factor_indices]
      width = width + f%family_size() - 1
   end associate
end do
if (any(all_idx < 1 .or. all_idx > self%n_full_factors)) then
   call raise_error(skf_value_error, 'Family factor indices must lie in [0, n_full_factors).', &
      stat)
   return
end if
do i = 1, size(all_idx)
   do j = i + 1, size(all_idx)
      if (all_idx(i) == all_idx(j)) then
         call raise_error(skf_value_error, 'Family constraints must be disjoint.', stat)
         return
      end if
   end do
end do
if (size(self%constraint_ratios, 2) /= width) then
   call raise_error(skf_value_error, 'constraint_ratios must have shape (n_observations, '// &
      'n_retained_constrained).', stat)
   return
end if
if (.not. all(is_finite(self%constraint_ratios))) call raise_error(skf_value_error, &
   'constraint_ratios must contain only finite values.', stat)
end subroutine fcb_validate

integer function fcb_n_observations(self)
class(family_constraint_basis), intent(in) :: self
fcb_n_observations = size(self%constraint_ratios, 1)
end function fcb_n_observations

integer function fcb_n_constraints(self)
class(family_constraint_basis), intent(in) :: self
fcb_n_constraints = size(self%family_constraints)
end function fcb_n_constraints

integer function fcb_n_reduced_factors(self)
class(family_constraint_basis), intent(in) :: self
fcb_n_reduced_factors = self%n_full_factors - self%n_constraints()
end function fcb_n_reduced_factors

function fcb_dropped_full_indices(self) result(idx)
class(family_constraint_basis), intent(in) :: self
integer, allocatable :: idx(:)
integer :: i
allocate (idx(self%n_constraints()))
do i = 1, size(idx)
   idx(i) = self%family_constraints(i)%dropped_full_index()
end do
end function fcb_dropped_full_indices

function fcb_retained_full_indices(self) result(idx)
class(family_constraint_basis), intent(in) :: self
integer, allocatable :: idx(:)
logical, allocatable :: keep(:)
integer :: i
allocate (keep(self%n_full_factors))
keep = .true.
keep(self%dropped_full_indices()) = .false.
idx = pack([(i, i=1, self%n_full_factors)], keep)
end function fcb_retained_full_indices

!> reduced-basis index of each full-basis index, 0 if dropped
function fcb_full_to_reduced_index(self) result(out)
class(family_constraint_basis), intent(in) :: self
integer, allocatable :: out(:), ret(:)
integer :: i
allocate (out(self%n_full_factors))
out = 0
ret = self%retained_full_indices()
do i = 1, size(ret)
   out(ret(i)) = i
end do
end function fcb_full_to_reduced_index

function fcb_family_reduced_indices(self, f) result(idx)
class(family_constraint_basis), intent(in) :: self
integer, intent(in) :: f
integer, allocatable :: idx(:), map(:)
map = self%full_to_reduced_index()
idx = map(self%family_constraints(f)%retained_full_indices())
end function fcb_family_reduced_indices

!> first ratio column (minus one) of family f
integer function fcb_ratio_offset(self, f) result(off)
class(family_constraint_basis), intent(in) :: self
integer, intent(in) :: f
integer :: i
off = 0
do i = 1, f - 1
   off = off + self%family_constraints(i)%family_size() - 1
end do
end function fcb_ratio_offset

!> basis restricted to the given observations (Python's __getitem__ with an index array)
function fcb_select_observations(self, idx) result(b)
class(family_constraint_basis), intent(in) :: self
integer, intent(in) :: idx(:)
type(family_constraint_basis) :: b
b%n_full_factors = self%n_full_factors
b%family_constraints = self%family_constraints
b%constraint_ratios = self%constraint_ratios(idx, :)
end function fcb_select_observations

!> basis restricted to observations i1..i2 (Python's __getitem__ with a slice)
function fcb_slice_observations(self, i1, i2) result(b)
class(family_constraint_basis), intent(in) :: self
integer, intent(in) :: i1, i2
type(family_constraint_basis) :: b
b%n_full_factors = self%n_full_factors
b%family_constraints = self%family_constraints
b%constraint_ratios = self%constraint_ratios(i1:i2, :)
end function fcb_slice_observations

function fcb_with_constraint_ratios(self, constraint_ratios) result(b)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: constraint_ratios(:, :)
type(family_constraint_basis) :: b
b = make_family_constraint_basis(self%n_full_factors, self%family_constraints, &
   constraint_ratios)
end function fcb_with_constraint_ratios

!> embed the basis in a larger full factor space with n_new unconstrained factors appended
function fcb_append_passthrough_factors(self, n_new_factors) result(b)
class(family_constraint_basis), intent(in) :: self
integer, intent(in) :: n_new_factors
type(family_constraint_basis) :: b
if (n_new_factors < 0) call raise_error(skf_value_error, &
   'n_new_factors must be a non-negative integer.')
b = self
b%n_full_factors = self%n_full_factors + n_new_factors
end function fcb_append_passthrough_factors

subroutine check_dim(actual, expected, name)
integer, intent(in) :: actual, expected
character(len=*), intent(in) :: name
if (actual /= expected) call raise_error(skf_value_error, '`'//name// &
   '` has a factor dimension that does not match the basis.')
end subroutine check_dim

subroutine check_obs(self, n, name)
class(family_constraint_basis), intent(in) :: self
integer, intent(in) :: n
character(len=*), intent(in) :: name
if (n /= self%n_observations()) call raise_error(skf_value_error, '`'//name// &
   '` has a number of observations different from the basis. Slice the '// &
   'FamilyConstraintBasis first to align both time axes.')
end subroutine check_obs

integer function obs_index(self, observation_index)
class(family_constraint_basis), intent(in) :: self
integer, intent(in), optional :: observation_index
obs_index = self%n_observations()
if (present(observation_index)) obs_index = observation_index
end function obs_index

!> factor names ordered in the reduced basis (full order, dropped factors removed)
function fcb_reduced_factor_names(self, full_factor_names) result(names)
class(family_constraint_basis), intent(in) :: self
character(len=*), intent(in) :: full_factor_names(:)
character(len=len(full_factor_names)), allocatable :: names(:)
call check_dim(size(full_factor_names), self%n_full_factors, 'full_factor_names')
names = full_factor_names(self%retained_full_indices())
end function fcb_reduced_factor_names

!> full-basis exposures (n_obs, n_assets, K) to the reduced basis: for retained j of a family
!> with dropped k, X_red(:, j) = X(:, j) - r_t(j) X(:, k)
function fcb_reduce_exposures(self, exposures) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: exposures(:, :, :)
real(kind=dp), allocatable :: red(:, :, :)
integer, allocatable :: ri(:), rf(:)
integer :: f, j, t, off, kd
call check_obs(self, size(exposures, 1), 'exposures')
call check_dim(size(exposures, 3), self%n_full_factors, 'exposures')
red = exposures(:, :, self%retained_full_indices())
do f = 1, self%n_constraints()
   ri = self%family_reduced_indices(f)
   rf = self%family_constraints(f)%retained_full_indices()
   kd = self%family_constraints(f)%dropped_full_index()
   off = self%ratio_offset(f)
   do j = 1, size(ri)
      do t = 1, size(exposures, 1)
         red(t, :, ri(j)) = exposures(t, :, rf(j)) - exposures(t, :, kd)* &
            self%constraint_ratios(t, off + j)
      end do
   end do
end do
end function fcb_reduce_exposures

!> point-in-time loading matrix (n_assets, K) to the reduced basis with the ratios of
!> observation_index (default: last)
function fcb_reduce_loading_matrix(self, loading_matrix, observation_index) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: loading_matrix(:, :)
integer, intent(in), optional :: observation_index
real(kind=dp), allocatable :: red(:, :)
integer, allocatable :: ri(:), rf(:)
integer :: f, j, off, kd, t
call check_dim(size(loading_matrix, 2), self%n_full_factors, 'loading_matrix')
t = obs_index(self, observation_index)
red = loading_matrix(:, self%retained_full_indices())
do f = 1, self%n_constraints()
   ri = self%family_reduced_indices(f)
   rf = self%family_constraints(f)%retained_full_indices()
   kd = self%family_constraints(f)%dropped_full_index()
   off = self%ratio_offset(f)
   do j = 1, size(ri)
      red(:, ri(j)) = loading_matrix(:, rf(j)) - loading_matrix(:, kd)* &
         self%constraint_ratios(t, off + j)
   end do
end do
end function fcb_reduce_loading_matrix

!> retained factor-return columns in reduced order (no ratios applied)
function fcb_reduce_factor_returns_2d(self, factor_returns) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: factor_returns(:, :)
real(kind=dp), allocatable :: red(:, :)
call check_dim(size(factor_returns, 2), self%n_full_factors, 'factor_returns')
red = factor_returns(:, self%retained_full_indices())
end function fcb_reduce_factor_returns_2d

function fcb_reduce_factor_returns_1d(self, factor_returns) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: factor_returns(:)
real(kind=dp), allocatable :: red(:)
call check_dim(size(factor_returns), self%n_full_factors, 'factor_returns')
red = factor_returns(self%retained_full_indices())
end function fcb_reduce_factor_returns_1d

function fcb_reduce_factor_mu(self, factor_mu) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: factor_mu(:)
real(kind=dp), allocatable :: red(:)
call check_dim(size(factor_mu), self%n_full_factors, 'factor_mu')
red = factor_mu(self%retained_full_indices())
end function fcb_reduce_factor_mu

!> retained full-rank block of a full-basis factor covariance
function fcb_reduce_factor_covariance_2d(self, factor_covariance) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: factor_covariance(:, :)
real(kind=dp), allocatable :: red(:, :)
integer, allocatable :: r(:)
call check_dim(size(factor_covariance, 1), self%n_full_factors, 'factor_covariance')
call check_dim(size(factor_covariance, 2), self%n_full_factors, 'factor_covariance')
r = self%retained_full_indices()
red = factor_covariance(r, r)
end function fcb_reduce_factor_covariance_2d

function fcb_reduce_factor_covariance_3d(self, factor_covariance) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: factor_covariance(:, :, :)
real(kind=dp), allocatable :: red(:, :, :)
integer, allocatable :: r(:)
call check_dim(size(factor_covariance, 2), self%n_full_factors, 'factor_covariance')
call check_dim(size(factor_covariance, 3), self%n_full_factors, 'factor_covariance')
r = self%retained_full_indices()
red = factor_covariance(:, r, r)
end function fcb_reduce_factor_covariance_3d

!> full-basis factor returns from reduced ones; the dropped factor return is recovered from
!> the zero-sum relation f_k(t) = -sum_j r_t(j) g_j(t)
function fcb_expand_factor_returns_2d(self, reduced_factor_returns) result(full)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: reduced_factor_returns(:, :)
real(kind=dp), allocatable :: full(:, :)
integer, allocatable :: ri(:)
integer :: f, t, off, kd, nr
call check_dim(size(reduced_factor_returns, 2), self%n_reduced_factors(), &
   'reduced_factor_returns')
call check_obs(self, size(reduced_factor_returns, 1), 'reduced_factor_returns')
allocate (full(size(reduced_factor_returns, 1), self%n_full_factors))
full(:, self%retained_full_indices()) = reduced_factor_returns
do f = 1, self%n_constraints()
   ri = self%family_reduced_indices(f)
   kd = self%family_constraints(f)%dropped_full_index()
   off = self%ratio_offset(f)
   nr = size(ri)
   do t = 1, size(full, 1)
      full(t, kd) = -sum(self%constraint_ratios(t, off + 1:off + nr)* &
         reduced_factor_returns(t, ri))
   end do
end do
end function fcb_expand_factor_returns_2d

!> 1D version (uses the ratios of the last observation)
function fcb_expand_factor_returns_1d(self, reduced_factor_returns) result(full)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: reduced_factor_returns(:)
real(kind=dp), allocatable :: full(:)
full = self%expand_factor_mu(reduced_factor_returns)
end function fcb_expand_factor_returns_1d

!> full-basis expected factor returns from reduced ones (ratios of observation_index)
function fcb_expand_factor_mu(self, reduced_factor_mu, observation_index) result(full)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: reduced_factor_mu(:)
integer, intent(in), optional :: observation_index
real(kind=dp), allocatable :: full(:)
integer, allocatable :: ri(:)
integer :: f, off, kd, nr, t
call check_dim(size(reduced_factor_mu), self%n_reduced_factors(), 'reduced_factor_mu')
t = obs_index(self, observation_index)
allocate (full(self%n_full_factors))
full(self%retained_full_indices()) = reduced_factor_mu
do f = 1, self%n_constraints()
   ri = self%family_reduced_indices(f)
   kd = self%family_constraints(f)%dropped_full_index()
   off = self%ratio_offset(f)
   nr = size(ri)
   full(kd) = -sum(self%constraint_ratios(t, off + 1:off + nr)*reduced_factor_mu(ri))
end do
end function fcb_expand_factor_mu

!> weights (n_constraints, n_reduced) reconstructing the dropped factors at observation t
function fcb_dropped_weights(self, observation_index) result(w)
class(family_constraint_basis), intent(in) :: self
integer, intent(in), optional :: observation_index
real(kind=dp), allocatable :: w(:, :)
integer, allocatable :: ri(:)
integer :: f, off, t
t = obs_index(self, observation_index)
allocate (w(self%n_constraints(), self%n_reduced_factors()))
w = 0.0_dp
do f = 1, self%n_constraints()
   ri = self%family_reduced_indices(f)
   off = self%ratio_offset(f)
   w(f, ri) = -self%constraint_ratios(t, off + 1:off + size(ri))
end do
end function fcb_dropped_weights

!> full-basis factor covariance R_t Sigma_red R_t' (ratios of observation_index)
function fcb_expand_factor_covariance_2d(self, reduced_factor_covariance, observation_index) &
   result(full)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: reduced_factor_covariance(:, :)
integer, intent(in), optional :: observation_index
real(kind=dp), allocatable :: full(:, :)
real(kind=dp), allocatable :: w(:, :), dr(:, :)
integer, allocatable :: r(:), d(:)
call check_dim(size(reduced_factor_covariance, 1), self%n_reduced_factors(), &
   'reduced_factor_covariance')
w = self%dropped_factor_reduced_weights(observation_index)
r = self%retained_full_indices()
d = self%dropped_full_indices()
allocate (full(self%n_full_factors, self%n_full_factors))
dr = matmul(w, reduced_factor_covariance)
full(r, r) = reduced_factor_covariance
full(d, r) = dr
full(r, d) = matmul(reduced_factor_covariance, transpose(w))
full(d, d) = matmul(dr, transpose(w))
end function fcb_expand_factor_covariance_2d

!> 3D version: each slice t uses the ratios of observation t
function fcb_expand_factor_covariance_3d(self, reduced_factor_covariance) result(full)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: reduced_factor_covariance(:, :, :)
real(kind=dp), allocatable :: full(:, :, :)
integer :: t
call check_obs(self, size(reduced_factor_covariance, 1), 'reduced_factor_covariance')
allocate (full(size(reduced_factor_covariance, 1), self%n_full_factors, self%n_full_factors))
do t = 1, size(full, 1)
   full(t, :, :) = self%expand_factor_covariance(reduced_factor_covariance(t, :, :), t)
end do
end function fcb_expand_factor_covariance_3d

!> apply R_t' to full factor-space coordinates (e.g. portfolio factor exposures)
function fcb_project_coordinates_2d(self, factor_coordinates) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: factor_coordinates(:, :)
real(kind=dp), allocatable :: red(:, :)
integer, allocatable :: ri(:), rf(:)
integer :: f, j, off, kd
call check_dim(size(factor_coordinates, 2), self%n_full_factors, 'factor_coordinates')
call check_obs(self, size(factor_coordinates, 1), 'factor_coordinates')
red = factor_coordinates(:, self%retained_full_indices())
do f = 1, self%n_constraints()
   ri = self%family_reduced_indices(f)
   rf = self%family_constraints(f)%retained_full_indices()
   kd = self%family_constraints(f)%dropped_full_index()
   off = self%ratio_offset(f)
   do j = 1, size(ri)
      red(:, ri(j)) = factor_coordinates(:, rf(j)) - self%constraint_ratios(:, off + j)* &
         factor_coordinates(:, kd)
   end do
end do
end function fcb_project_coordinates_2d

function fcb_project_coordinates_1d(self, factor_coordinates) result(red)
class(family_constraint_basis), intent(in) :: self
real(kind=dp), intent(in) :: factor_coordinates(:)
real(kind=dp), allocatable :: red(:)
integer, allocatable :: ri(:), rf(:)
integer :: f, j, off, kd, t
call check_dim(size(factor_coordinates), self%n_full_factors, 'factor_coordinates')
t = self%n_observations()
red = factor_coordinates(self%retained_full_indices())
do f = 1, self%n_constraints()
   ri = self%family_reduced_indices(f)
   rf = self%family_constraints(f)%retained_full_indices()
   kd = self%family_constraints(f)%dropped_full_index()
   off = self%ratio_offset(f)
   do j = 1, size(ri)
      red(ri(j)) = factor_coordinates(rf(j)) - self%constraint_ratios(t, off + j)* &
         factor_coordinates(kd)
   end do
end do
end function fcb_project_coordinates_1d

!> Build the compact basis for the requested constrained families.
!> families(n_c): family names; factors_to_drop(n_c): factor to drop in each family, blank for
!> automatic selection (largest time-average absolute benchmark-weighted exposure).
!> factor_exposures(n_obs, n_assets, K), benchmark_weights(n_obs, n_assets) (normalized
!> internally, missing exposures zero-filled). resolved_drop(n_c) returns the dropped names.
subroutine compute_family_constraint_basis(families, factors_to_drop, factor_exposures, &
   benchmark_weights, factor_names, factor_families, basis, resolved_drop, tol, stat)
character(len=*), intent(in) :: families(:), factors_to_drop(:)
real(kind=dp), intent(in) :: factor_exposures(:, :, :), benchmark_weights(:, :)
character(len=*), intent(in) :: factor_names(:), factor_families(:)
type(family_constraint_basis), intent(out) :: basis
character(len=len(factor_names)), allocatable, intent(out), optional :: resolved_drop(:)
real(kind=dp), intent(in), optional :: tol
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: w(:, :), wfe(:, :), ratios(:, :), mae(:), dropped(:), fam_exp(:, :)
real(kind=dp) :: tl, s
integer, allocatable :: fidx(:), drop_full(:), rl(:)
integer :: nt, na, nf, c, i, j, t, dl, k, nc, off, width
if (present(stat)) stat = 0
tl = 1.0e-10_dp
if (present(tol)) tl = tol
nt = size(factor_exposures, 1)
na = size(factor_exposures, 2)
nf = size(factor_exposures, 3)
nc = size(families)
if (size(benchmark_weights, 1) /= nt .or. size(benchmark_weights, 2) /= na) then
   call raise_error(skf_value_error, 'benchmark_weights shape does not match '// &
      '(n_observations, n_assets).', stat)
   return
end if
if (size(factor_names) /= nf .or. size(factor_families) /= nf) then
   call raise_error(skf_value_error, 'factor_names and factor_families must have one entry '// &
      'per factor.', stat)
   return
end if
do i = 1, nf
   do j = i + 1, nf
      if (factor_names(i) == factor_names(j)) then
         call raise_error(skf_value_error, 'factor_names must be unique.', stat)
         return
      end if
   end do
end do
if (any(is_finite(benchmark_weights) .and. benchmark_weights < 0.0_dp)) then
   call raise_error(skf_value_error, 'benchmark_weights must be non-negative.', stat)
   return
end if
if (nc == 0) then
   call raise_error(skf_value_error, 'constrained_families must contain at least one family.', &
      stat)
   return
end if
allocate (drop_full(nc), basis%family_constraints(nc))
do c = 1, nc
   do j = 1, c - 1
      if (families(j) == families(c)) then
         call raise_error(skf_value_error, "Family '"//trim(families(c))// &
            "' appears more than once in constrained_families.", stat)
         return
      end if
   end do
   fidx = pack([(i, i=1, nf)], factor_families == families(c))
   if (size(fidx) == 0) then
      call raise_error(skf_value_error, "Factor family '"//trim(families(c))//"' not found.", &
         stat)
      return
   end if
   if (size(fidx) < 2) then
      call raise_error(skf_value_error, "Factor family '"//trim(families(c))// &
         "' must contain at least two factors.", stat)
      return
   end if
   drop_full(c) = 0
   if (len_trim(factors_to_drop(c)) > 0) then
      k = findloc(factor_names, factors_to_drop(c), dim=1)
      if (k == 0) then
         call raise_error(skf_value_error, "Factor to drop '"//trim(factors_to_drop(c))// &
            "' not found.", stat)
         return
      end if
      if (.not. any(fidx == k)) then
         call raise_error(skf_value_error, "Factor to drop '"//trim(factors_to_drop(c))// &
            "' does not belong to family '"//trim(families(c))//"'.", stat)
         return
      end if
      drop_full(c) = k
   end if
   basis%family_constraints(c)%family_name = trim(families(c))
   basis%family_constraints(c)%full_factor_indices = fidx
end do
w = merge(benchmark_weights, 0.0_dp, is_finite(benchmark_weights))
do t = 1, nt
   s = sum(w(t, :))
   if (s <= 0.0_dp) then
      call raise_error(skf_value_error, 'benchmark_weights must have a strictly positive sum '// &
         'at each observation after removing invalid entries.', stat)
      return
   end if
   w(t, :) = w(t, :)/s
end do
allocate (wfe(nt, nf))
do k = 1, nf
   do t = 1, nt
      wfe(t, k) = sum(w(t, :)*merge(0.0_dp, factor_exposures(t, :, k), &
         is_nan(factor_exposures(t, :, k))))
   end do
end do
width = 0
do c = 1, nc
   width = width + size(basis%family_constraints(c)%full_factor_indices) - 1
end do
allocate (ratios(nt, width))
if (present(resolved_drop)) allocate (resolved_drop(nc))
off = 0
do c = 1, nc
   fidx = basis%family_constraints(c)%full_factor_indices
   fam_exp = wfe(:, fidx)
   if (drop_full(c) > 0) then
      dl = findloc(fidx, drop_full(c), dim=1)
   else
      mae = sum(abs(fam_exp), dim=1)/nt
      dl = maxloc(mae, dim=1)
   end if
   basis%family_constraints(c)%dropped_index_in_family = dl
   dropped = fam_exp(:, dl)
   if (any(abs(dropped) < tl)) then
      call raise_error(skf_value_error, "Family '"//trim(families(c))//"': dropped factor '"// &
         trim(factor_names(fidx(dl)))//"' has near-zero benchmark-weighted exposure on some "// &
         'observations.', stat)
      return
   end if
   rl = basis%family_constraints(c)%retained_local_indices()
   do j = 1, size(rl)
      ratios(:, off + j) = fam_exp(:, rl(j))/dropped
   end do
   off = off + size(rl)
   if (present(resolved_drop)) resolved_drop(c) = factor_names(fidx(dl))
end do
basis%n_full_factors = nf
basis%constraint_ratios = ratios
call basis%validate(stat)
end subroutine compute_family_constraint_basis

end module skf_family_constraint_basis
