!> Translation of skfolio/factor_exposure (_base.py BaseFactorExposure, _derived_factor.py
!> DerivedFactor, _fixed_weighted_factor.py FixedWeightedFactor, _global_factor.py
!> GlobalFactor, _one_hot_categorical_factors.py OneHotCategoricalFactors): estimators that turn
!> an asset_panel into factor exposures.
!>
!> Single-factor estimators return (n_observations, n_assets) from fit_transform;
!> OneHotCategoricalFactors returns (n_observations, n_assets, n_categories). All estimators
!> also have fit_transform_3d / partial_fit_transform_3d returning (n_observations, n_assets,
!> n_factors), the common interface of base_factor_exposure.
!>
!> Differences from skfolio: DerivedFactor's func is a procedure pointer and its
!> source_exposure (a fit parameter in skfolio) is a component set before the call (or passed
!> to fit_transform_source); transform_by_group = '' stands for None; the descriptors run
!> sequentially (n_jobs is not translated).
module skf_factor_exposure
use skf_kinds, only: dp, nan, is_finite, raise_error, skf_value_error
use skf_io, only: label_len
use skf_stats, only: safe_divide
use skf_asset_panel, only: asset_panel, field_kind_categorical, missing_category_code
use skf_descriptor_base, only: base_asset_panel_transformer, named_descriptor, &
   validate_asset_panel, validate_descriptor_names, name_len, check_unit_interval
use skf_factor_tools, only: cs_transformer, cs_default, cs_passthrough, cs_kind_winsorizer, &
   cs_kind_standard_scaler
implicit none
private
public :: base_factor_exposure, derived_factor, fixed_weighted_factor, global_factor, &
   one_hot_categorical_factors, derived_function, benchmark_weights_field

character(len=*), parameter :: benchmark_weights_field = 'benchmark_weights'

!> base type of the factor exposure estimators (skfolio BaseFactorExposure)
type, abstract, extends(base_asset_panel_transformer) :: base_factor_exposure
   character(len=name_len) :: family = ''
   logical :: fitted = .false.
contains
   procedure(exposure_iface), deferred :: transform_3d
   procedure :: fit_transform_3d => fe_fit_transform_3d
   procedure :: partial_fit_transform_3d => fe_partial_fit_transform_3d
   procedure :: reset => fe_reset
end type base_factor_exposure

abstract interface
   !> exposures (n_observations, n_assets, n_factors), continuing from the current state if
   !> partial, else from a clean state
   function exposure_iface(self, x, partial, stat) result(e)
      import :: base_factor_exposure, asset_panel, dp
      class(base_factor_exposure), intent(inout) :: self
      type(asset_panel), intent(in) :: x
      logical, intent(in) :: partial
      integer, intent(out), optional :: stat
      real(kind=dp), allocatable :: e(:, :, :)
   end function exposure_iface

   !> elementwise map of a source exposure (DerivedFactor func)
   function derived_function(a) result(b)
      import :: dp
      real(kind=dp), intent(in) :: a(:, :)
      real(kind=dp), allocatable :: b(:, :)
   end function derived_function
end interface

!> exposure derived from another factor's exposure by func, then outlier-treated and scored
!> with the benchmark weights (skfolio DerivedFactor, stateless)
type, extends(base_factor_exposure) :: derived_factor
   character(len=name_len) :: source = ''
   procedure(derived_function), pointer, nopass :: func => null()
   type(cs_transformer) :: outlier_transformer = cs_transformer(kind=0)  !< passthrough
   type(cs_transformer) :: scoring_transformer          !< default: CSStandardScaler
   character(len=name_len) :: transform_by_group = ''
   real(kind=dp), allocatable :: source_exposure(:, :)  !< input of the next call
   type(cs_transformer) :: fitted_outlier_transformer, fitted_scoring_transformer
contains
   procedure :: transform_3d => derived_transform_3d
   procedure :: fit_transform => derived_fit_transform
   procedure :: fit_transform_source => derived_fit_transform_source
end type derived_factor

!> weighted composite of descriptor scores (each outlier-treated and scored cross-sectionally
!> with the benchmark weights), rescored when there are several (skfolio FixedWeightedFactor)
type, extends(base_factor_exposure) :: fixed_weighted_factor
   type(named_descriptor), allocatable :: descriptors(:)
   real(kind=dp), allocatable :: weights(:)          !< default: equal weights
   real(kind=dp) :: min_coverage = 0.0_dp
   type(cs_transformer) :: outlier_transformer       !< default: CSWinsorizer
   type(cs_transformer) :: scoring_transformer       !< default: CSStandardScaler
   character(len=name_len) :: transform_by_group = ''
   ! fitted
   type(named_descriptor), allocatable :: fitted_descriptors(:)  !< skfolio descriptors_
   real(kind=dp), allocatable :: descriptor_weights(:)          !< skfolio descriptor_weights_
   type(cs_transformer) :: fitted_outlier_transformer, fitted_scoring_transformer
contains
   procedure :: transform_3d => fwf_transform_3d
   procedure :: fit_transform => fwf_fit_transform
   procedure :: partial_fit_transform => fwf_partial_fit_transform
end type fixed_weighted_factor

!> exposure of one for every asset (skfolio GlobalFactor)
type, extends(base_factor_exposure) :: global_factor
contains
   procedure :: transform_3d => global_transform_3d
   procedure :: fit_transform => global_fit_transform
end type global_factor

!> one factor per level of a categorical field: 1 for the asset's level, 0 for the others,
!> NaN for missing codes (skfolio OneHotCategoricalFactors)
type, extends(base_factor_exposure) :: one_hot_categorical_factors
   character(len=name_len) :: category = ''
   character(len=label_len), allocatable :: factor_names(:)  !< skfolio factor_names_
contains
   procedure :: transform_3d => one_hot_transform_3d
   procedure :: fit_transform => one_hot_fit_transform
end type one_hot_categorical_factors

contains

function fe_fit_transform_3d(self, x, stat) result(e)
class(base_factor_exposure), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: e(:, :, :)
call self%reset()
e = self%transform_3d(x, .false., stat)
end function fe_fit_transform_3d

function fe_partial_fit_transform_3d(self, x, stat) result(e)
class(base_factor_exposure), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: e(:, :, :)
e = self%transform_3d(x, .true., stat)
end function fe_partial_fit_transform_3d

subroutine fe_reset(self)
class(base_factor_exposure), intent(inout) :: self
self%fitted = .false.
end subroutine fe_reset

!> codes of the group field, or not allocated when group is ''
subroutine group_codes(x, group, codes)
type(asset_panel), intent(in) :: x
character(len=*), intent(in) :: group
integer, allocatable, intent(out) :: codes(:, :)
if (len_trim(group) > 0) codes = x%get_codes(trim(group))
end subroutine group_codes

!> apply a resolved transformer (passthrough leaves x unchanged)
function apply_cs(t, x, cs_weights, cs_groups) result(y)
type(cs_transformer), intent(in) :: t
real(kind=dp), intent(in) :: x(:, :), cs_weights(:, :)
integer, allocatable, intent(in) :: cs_groups(:, :)
real(kind=dp), allocatable :: y(:, :)
if (allocated(cs_groups)) then
   y = t%fit_transform(x, cs_weights, cs_groups)
else
   y = t%fit_transform(x, cs_weights)
end if
end function apply_cs

!> the 2D exposure as (n_observations, n_assets, 1)
function as_3d(e2) result(e)
real(kind=dp), intent(in) :: e2(:, :)
real(kind=dp), allocatable :: e(:, :, :)
e = reshape(e2, [size(e2, 1), size(e2, 2), 1])
end function as_3d

! ------------------------------------------------------------------------------------------
! DerivedFactor
! ------------------------------------------------------------------------------------------

function derived_fit_transform_source(self, x, source_exposure, stat) result(y)
class(derived_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
real(kind=dp), intent(in) :: source_exposure(:, :)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
self%source_exposure = source_exposure
y = self%fit_transform(x, stat)
end function derived_fit_transform_source

function derived_fit_transform(self, x, stat) result(y)
class(derived_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), w(:, :)
integer, allocatable :: groups(:, :)
integer :: ierr
if (len_trim(self%transform_by_group) > 0) then
   call validate_asset_panel(self, x, ierr, stat, required=[character(len=name_len) :: &
      benchmark_weights_field, self%transform_by_group])
else
   call validate_asset_panel(self, x, ierr, stat, &
      required=[character(len=name_len) :: benchmark_weights_field])
end if
if (ierr /= 0) return
if (.not. allocated(self%source_exposure)) then
   call raise_error(skf_value_error, 'DerivedFactor '''//trim(self%source)// &
      ''' requires ''source_exposure'' to be passed.', stat)
   return
end if
if (size(self%source_exposure, 1) /= x%n_observations() .or. &
   size(self%source_exposure, 2) /= x%n_assets()) then
   call raise_error(skf_value_error, '`source_exposure` must be a 2D array with shape '// &
      '(n_observations, n_assets)', stat)
   return
end if
if (.not. associated(self%func)) then
   call raise_error(skf_value_error, 'DerivedFactor requires func', stat)
   return
end if
self%fitted_outlier_transformer = self%outlier_transformer%resolve(cs_kind_winsorizer)
self%fitted_scoring_transformer = self%scoring_transformer%resolve(cs_kind_standard_scaler)
y = self%func(self%source_exposure)
if (size(y, 1) /= size(self%source_exposure, 1) .or. &
   size(y, 2) /= size(self%source_exposure, 2)) then
   call raise_error(skf_value_error, '`func` must return an array with the same shape as '// &
      '`source_exposure`', stat)
   return
end if
w = x%get_values(benchmark_weights_field)
call group_codes(x, self%transform_by_group, groups)
y = apply_cs(self%fitted_outlier_transformer, y, w, groups)
y = apply_cs(self%fitted_scoring_transformer, y, w, groups)
self%fitted = .true.
end function derived_fit_transform

function derived_transform_3d(self, x, partial, stat) result(e)
class(derived_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: e(:, :, :)
e = as_3d(self%fit_transform(x, stat))
end function derived_transform_3d

! ------------------------------------------------------------------------------------------
! FixedWeightedFactor
! ------------------------------------------------------------------------------------------

function fwf_fit_transform(self, x, stat) result(y)
class(fixed_weighted_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
self%fitted = .false.
y = fwf_compute(self, x, .false., stat)
end function fwf_fit_transform

function fwf_partial_fit_transform(self, x, stat) result(y)
class(fixed_weighted_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
y = fwf_compute(self, x, .true., stat)
end function fwf_partial_fit_transform

function fwf_transform_3d(self, x, partial, stat) result(e)
class(fixed_weighted_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: e(:, :, :)
if (partial) then
   e = as_3d(self%partial_fit_transform(x, stat))
else
   e = as_3d(self%fit_transform(x, stat))
end if
end function fwf_transform_3d

function fwf_compute(self, x, partial, stat) result(y)
class(fixed_weighted_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :), w(:, :), score(:, :), wsum(:, :), wscore(:, :)
integer, allocatable :: groups(:, :)
integer :: ierr, k, nd
logical :: first_call
first_call = .not. self%fitted
if (len_trim(self%transform_by_group) > 0) then
   call validate_asset_panel(self, x, ierr, stat, required=[character(len=name_len) :: &
      benchmark_weights_field, self%transform_by_group], reset=first_call)
else
   call validate_asset_panel(self, x, ierr, stat, &
      required=[character(len=name_len) :: benchmark_weights_field], reset=first_call)
end if
if (ierr /= 0) return
if (first_call) then
   call check_unit_interval(self%min_coverage, 'min_coverage', ierr, stat)
   if (ierr /= 0) return
   if (.not. allocated(self%descriptors)) then
      call raise_error(skf_value_error, 'descriptors must be set', stat)
      return
   end if
   call validate_descriptor_names(self%descriptors, ierr)
   if (ierr /= 0) then
      call raise_error(ierr, 'Invalid descriptors: nonempty unique (name, descriptor) '// &
         'pairs are required', stat)
      return
   end if
   self%fitted_descriptors = self%descriptors
   nd = size(self%descriptors)
   self%fitted_outlier_transformer = self%outlier_transformer%resolve(cs_kind_winsorizer)
   self%fitted_scoring_transformer = self%scoring_transformer%resolve(cs_kind_standard_scaler)
   if (.not. allocated(self%weights)) then
      allocate (self%descriptor_weights(nd))
      self%descriptor_weights = 1.0_dp/nd
   else
      if (size(self%weights) /= nd) then
         call raise_error(skf_value_error, &
            'Descriptor weights should have the same length of descriptors', stat)
         return
      end if
      if (any(self%weights < 0.0_dp)) then
         call raise_error(skf_value_error, 'Descriptor weights should be non-negative', stat)
         return
      end if
      if (abs(sum(self%weights) - 1.0_dp) > 1.0e-8_dp + 1.0e-5_dp) then
         call raise_error(skf_value_error, 'Descriptor weights should sum to 1', stat)
         return
      end if
      self%descriptor_weights = self%weights
   end if
end if
nd = size(self%fitted_descriptors)
w = x%get_values(benchmark_weights_field)
call group_codes(x, self%transform_by_group, groups)
allocate (wsum(x%n_observations(), x%n_assets()), wscore(x%n_observations(), x%n_assets()))
wsum = 0.0_dp
wscore = 0.0_dp
do k = 1, nd
   associate (d => self%fitted_descriptors(k)%descriptor)
      if (partial .and. .not. first_call) then
         score = d%partial_fit_transform(x, ierr)
      else
         score = d%fit_transform(x, ierr)
      end if
   end associate
   if (ierr /= 0) then
      call raise_error(ierr, 'Descriptor '''//self%fitted_descriptors(k)%name// &
         ''' failed', stat)
      return
   end if
   score = apply_cs(self%fitted_outlier_transformer, score, w, groups)
   score = apply_cs(self%fitted_scoring_transformer, score, w, groups)
   where (is_finite(score))
      wsum = wsum + self%descriptor_weights(k)
      wscore = wscore + score*self%descriptor_weights(k)
   end where
end do
y = safe_divide(wscore, wsum, fill_value=nan())
where (wsum < self%min_coverage) y = nan()
if (nd > 1) y = apply_cs(self%fitted_scoring_transformer, y, w, groups)
self%fitted = .true.
end function fwf_compute

! ------------------------------------------------------------------------------------------
! GlobalFactor
! ------------------------------------------------------------------------------------------

function global_fit_transform(self, x, stat) result(y)
class(global_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: y(:, :)
integer :: ierr
call validate_asset_panel(self, x, ierr, stat)
if (ierr /= 0) return
allocate (y(x%n_observations(), x%n_assets()))
y = 1.0_dp
self%fitted = .true.
end function global_fit_transform

function global_transform_3d(self, x, partial, stat) result(e)
class(global_factor), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: e(:, :, :)
e = as_3d(self%fit_transform(x, stat))
end function global_transform_3d

! ------------------------------------------------------------------------------------------
! OneHotCategoricalFactors
! ------------------------------------------------------------------------------------------

function one_hot_fit_transform(self, x, stat) result(e)
class(one_hot_categorical_factors), intent(inout) :: self
type(asset_panel), intent(in) :: x
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: e(:, :, :)
integer :: ierr, k, t, i
call validate_asset_panel(self, x, ierr, stat, &
   required=[character(len=name_len) :: self%category])
if (ierr /= 0) return
k = x%field_index(trim(self%category))
if (x%fields(k)%kind /= field_kind_categorical) then
   call raise_error(skf_value_error, 'Field '''//trim(self%category)// &
      ''' must be a CategoricalField.', stat)
   return
end if
associate (codes => x%fields(k)%codes, levels => x%fields(k)%levels)
   allocate (e(size(codes, 1), size(codes, 2), size(levels)))
   e = nan()
   do i = 1, size(codes, 2)
      do t = 1, size(codes, 1)
         if (codes(t, i) /= missing_category_code) then
            e(t, i, :) = 0.0_dp
            e(t, i, codes(t, i) + 1) = 1.0_dp
         end if
      end do
   end do
   if (allocated(self%factor_names)) deallocate (self%factor_names)
   allocate (self%factor_names(size(levels)))
   self%factor_names = levels
end associate
self%fitted = .true.
end function one_hot_fit_transform

function one_hot_transform_3d(self, x, partial, stat) result(e)
class(one_hot_categorical_factors), intent(inout) :: self
type(asset_panel), intent(in) :: x
logical, intent(in) :: partial
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: e(:, :, :)
e = self%fit_transform(x, stat)
end function one_hot_transform_3d

end module skf_factor_exposure
