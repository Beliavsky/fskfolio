!> Translation of skfolio/containers/_asset_panel (_panel.py, _fields.py, _view.py, _utils.py,
!> _base.py, _concat.py), the AssetPanel parts of skfolio/containers/_concat.py, _utils.py and
!> _io.py: a container of aligned cross-sectional asset data.
!>
!> An asset_panel holds fields over the axes (observations, assets): numeric 2D fields
!> values(n_observations, n_assets), integer-coded categorical fields codes(n_observations,
!> n_assets) with level labels (code -1 = missing) and numeric 3D fields values_3d(
!> n_observations, n_assets, n_third) with labelled (and optionally grouped) third-axis
!> entries, plus observation labels (ISO date strings), asset names and two masks:
!> active_mask (the investable universe) and estimation_mask (the subset used for estimation).
!> Each field has an inactive policy saying which values it must hold outside the active
!> universe (missing, zero or ignore).
!>
!> Differences from skfolio: selections (isel, sel, drop) return new panels (skfolio returns a
!> zero-copy AssetPanelView when only observations are selected, so AssetPanelView is not a
!> separate type); positions are 1-based; observation labels are strings; masks are edited
!> with set_masks instead of the edit_masks context manager; to_dataframe is replaced by
!> to_frame (one 2D field as a frame) and to_long (the long format as arrays); panels are
!> saved to and loaded from one documented text file (see save_asset_panel) instead of a
!> directory of .npy files.
module skf_asset_panel
use skf_kinds, only: dp, nan, is_nan, is_finite, raise_error, skf_value_error, skf_type_error, &
   skf_io_error, skf_warn
use skf_io, only: frame, label_len
implicit none
private
public :: asset_panel, panel_field, field_2d, field_categorical, field_3d, make_asset_panel, &
   concat, concat_panels, save_asset_panel, load_asset_panel, missing_category_code, &
   inactive_missing, inactive_zero, inactive_ignore, field_kind_2d, field_kind_categorical, &
   field_kind_3d

integer, parameter :: missing_category_code = -1  !< MISSING_CATEGORY_CODE
! InactivePolicy
integer, parameter :: inactive_missing = 1  !< NaN (or code -1) outside the active universe
integer, parameter :: inactive_zero = 2     !< zero outside the active universe
integer, parameter :: inactive_ignore = 3   !< no constraint
! field types
integer, parameter :: field_kind_2d = 1           !< Field2D
integer, parameter :: field_kind_categorical = 2  !< FieldCategorical
integer, parameter :: field_kind_3d = 3           !< Field3D

!> a field of the panel (skfolio Field2D, FieldCategorical or Field3D)
type :: panel_field
   character(len=:), allocatable :: name
   integer :: kind = field_kind_2d
   integer :: inactive_policy = inactive_missing
   real(kind=dp), allocatable :: values(:, :)            !< Field2D values
   integer, allocatable :: codes(:, :)                   !< FieldCategorical codes
   character(len=label_len), allocatable :: levels(:)    !< FieldCategorical levels
   real(kind=dp), allocatable :: values_3d(:, :, :)      !< Field3D values
   character(len=:), allocatable :: third_axis_name      !< Field3D third axis name
   character(len=label_len), allocatable :: third_axis_labels(:)
   character(len=label_len), allocatable :: third_axis_groups(:)  !< optional
contains
   procedure :: n_observations => field_n_observations
   procedure :: n_assets => field_n_assets
   procedure :: missing_mask => field_missing_mask
   procedure :: decode => field_decode
end type panel_field

!> container for aligned cross-sectional asset data (skfolio AssetPanel)
type :: asset_panel
   type(panel_field), allocatable :: fields(:)
   character(len=label_len), allocatable :: observations(:)
   character(len=label_len), allocatable :: asset_names(:)
   logical, allocatable :: active_mask(:, :)
   logical, allocatable :: estimation_mask(:, :)
contains
   procedure :: n_observations => panel_n_observations
   procedure :: n_assets => panel_n_assets
   procedure :: n_fields => panel_n_fields
   procedure :: keys => panel_keys
   procedure :: has_field => panel_has_field
   procedure :: field_index => panel_field_index
   procedure :: get_field => panel_get_field
   procedure :: get_values => panel_get_values
   procedure :: get_codes => panel_get_codes
   procedure :: get_values_3d => panel_get_values_3d
   procedure :: set_field => panel_set_field
   procedure :: set_values => panel_set_values
   procedure :: add_2d_field => panel_add_2d_field
   procedure :: add_3d_field => panel_add_3d_field
   procedure :: add_categorical_field => panel_add_categorical_field
   procedure :: delete_field => panel_delete_field
   procedure :: rename => panel_rename
   procedure :: isel => panel_isel
   procedure :: sel => panel_sel
   procedure :: drop => panel_drop
   procedure :: sel_3d => panel_sel_3d
   procedure :: decode_categorical_field => panel_decode_categorical_field
   procedure :: ffill => panel_ffill
   procedure :: bfill => panel_bfill
   procedure :: align_active_mask_to => panel_align_active_mask_to
   procedure :: set_masks => panel_set_masks
   procedure :: describe => panel_describe
   procedure :: describe_by => panel_describe_by
   procedure :: info => panel_info
   procedure :: to_frame => panel_to_frame
   procedure :: to_long => panel_to_long
end type asset_panel

!> concatenate containers along the observation axis (skfolio containers.concat)
interface concat
   module procedure concat_panels
end interface concat

contains

! ------------------------------------------------------------------------------------------
! fields
! ------------------------------------------------------------------------------------------

!> numeric 2D field (skfolio Field2D)
function field_2d(name, values, inactive_policy) result(f)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: values(:, :)
integer, intent(in), optional :: inactive_policy
type(panel_field) :: f
f%name = name
f%kind = field_kind_2d
f%values = values
if (present(inactive_policy)) f%inactive_policy = inactive_policy
end function field_2d

!> integer-coded categorical field (skfolio FieldCategorical); codes are positions in levels
!> starting at 0, with missing_category_code (-1) for missing entries
function field_categorical(name, codes, levels, inactive_policy) result(f)
character(len=*), intent(in) :: name
integer, intent(in) :: codes(:, :)
character(len=*), intent(in) :: levels(:)
integer, intent(in), optional :: inactive_policy
type(panel_field) :: f
f%name = name
f%kind = field_kind_categorical
f%codes = codes
allocate (f%levels(size(levels)))
f%levels = levels
if (present(inactive_policy)) f%inactive_policy = inactive_policy
end function field_categorical

!> numeric 3D field (skfolio Field3D) with axes (observations, assets, third axis)
function field_3d(name, values, third_axis_name, third_axis_labels, third_axis_groups, &
   inactive_policy) result(f)
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: values(:, :, :)
character(len=*), intent(in) :: third_axis_name
character(len=*), intent(in) :: third_axis_labels(:)
character(len=*), intent(in), optional :: third_axis_groups(:)
integer, intent(in), optional :: inactive_policy
type(panel_field) :: f
f%name = name
f%kind = field_kind_3d
f%values_3d = values
f%third_axis_name = third_axis_name
allocate (f%third_axis_labels(size(third_axis_labels)))
f%third_axis_labels = third_axis_labels
if (present(third_axis_groups)) then
   allocate (f%third_axis_groups(size(third_axis_groups)))
   f%third_axis_groups = third_axis_groups
end if
if (present(inactive_policy)) f%inactive_policy = inactive_policy
end function field_3d

pure integer function field_n_observations(self)
class(panel_field), intent(in) :: self
select case (self%kind)
case (field_kind_categorical)
   field_n_observations = size(self%codes, 1)
case (field_kind_3d)
   field_n_observations = size(self%values_3d, 1)
case default
   field_n_observations = size(self%values, 1)
end select
end function field_n_observations

pure integer function field_n_assets(self)
class(panel_field), intent(in) :: self
select case (self%kind)
case (field_kind_categorical)
   field_n_assets = size(self%codes, 2)
case (field_kind_3d)
   field_n_assets = size(self%values_3d, 2)
case default
   field_n_assets = size(self%values, 2)
end select
end function field_n_assets

!> missing entries over (observations, assets): NaN values or missing categorical codes; for
!> 3D fields, entries with a NaN anywhere on the third axis
pure function field_missing_mask(self) result(m)
class(panel_field), intent(in) :: self
logical, allocatable :: m(:, :)
select case (self%kind)
case (field_kind_categorical)
   m = self%codes == missing_category_code
case (field_kind_3d)
   m = any(is_nan(self%values_3d), dim=3)
case default
   m = is_nan(self%values)
end select
end function field_missing_mask

!> decode categorical codes to level labels, missing_label (default 'MISSING') for missing
function field_decode(self, missing_label) result(labels)
class(panel_field), intent(in) :: self
character(len=*), intent(in), optional :: missing_label
character(len=label_len), allocatable :: labels(:, :)
integer :: i, j, c
allocate (labels(size(self%codes, 1), size(self%codes, 2)))
do j = 1, size(self%codes, 2)
   do i = 1, size(self%codes, 1)
      c = self%codes(i, j)
      if (c >= 0 .and. c < size(self%levels)) then
         labels(i, j) = self%levels(c + 1)
      else if (present(missing_label)) then
         labels(i, j) = missing_label
      else
         labels(i, j) = 'MISSING'
      end if
   end do
end do
end function field_decode

!> validate a field on its own (skfolio field __post_init__)
subroutine validate_field_object(f, ierr, stat)
type(panel_field), intent(in) :: f
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
ierr = 1
call validate_field_name(f%name, ierr, stat)
if (ierr /= 0) return
ierr = 1
if (f%inactive_policy < inactive_missing .or. f%inactive_policy > inactive_ignore) then
   call raise_error(skf_type_error, '`inactive_policy` must be an InactivePolicy.', stat)
   return
end if
select case (f%kind)
case (field_kind_2d)
   if (.not. allocated(f%values)) then
      call raise_error(skf_value_error, 'Field2D values must be 2D.', stat)
      return
   end if
case (field_kind_categorical)
   if (f%inactive_policy == inactive_zero) then
      call raise_error(skf_value_error, '`inactive_policy=InactivePolicy.ZERO` is not '// &
         'supported for FieldCategorical because 0 is a valid category code.', stat)
      return
   end if
   if (.not. (allocated(f%codes) .and. allocated(f%levels))) then
      call raise_error(skf_value_error, 'FieldCategorical requires codes and levels.', stat)
      return
   end if
   if (.not. unique_labels(f%levels)) then
      call raise_error(skf_value_error, 'FieldCategorical levels must be unique.', stat)
      return
   end if
   if (size(f%codes) > 0) then
      if (minval(f%codes) < missing_category_code) then
         call raise_error(skf_value_error, 'Categorical codes must be >= -1.', stat)
         return
      end if
      if (maxval(f%codes) >= size(f%levels)) then
         call raise_error(skf_value_error, 'Categorical code '//int_str(maxval(f%codes))// &
            ' is out of bounds for '//int_str(size(f%levels))//' levels.', stat)
         return
      end if
   end if
case (field_kind_3d)
   if (.not. (allocated(f%values_3d) .and. allocated(f%third_axis_labels))) then
      call raise_error(skf_value_error, 'Field3D requires values and third_axis_labels.', stat)
      return
   end if
   if (.not. allocated(f%third_axis_name)) then
      call raise_error(skf_value_error, 'third_axis_name must be a non-empty string.', stat)
      return
   end if
   if (len_trim(f%third_axis_name) == 0) then
      call raise_error(skf_value_error, 'third_axis_name must be a non-empty string.', stat)
      return
   end if
   if (.not. unique_labels(f%third_axis_labels)) then
      call raise_error(skf_value_error, 'third_axis_labels must be unique.', stat)
      return
   end if
   if (size(f%third_axis_labels) /= size(f%values_3d, 3)) then
      call raise_error(skf_value_error, 'Field3D has '//int_str(size(f%values_3d, 3))// &
         ' entries on the third axis but third_axis_labels has length '// &
         int_str(size(f%third_axis_labels))//'.', stat)
      return
   end if
   if (allocated(f%third_axis_groups)) then
      if (size(f%third_axis_groups) /= size(f%values_3d, 3)) then
         call raise_error(skf_value_error, 'third_axis_groups length must match '// &
            'third_axis_labels length.', stat)
         return
      end if
   end if
case default
   call raise_error(skf_type_error, 'Unsupported field type.', stat)
   return
end select
ierr = 0
end subroutine validate_field_object

!> skfolio _validate_field_name: [a-zA-Z_][a-zA-Z0-9_.-]*, at most 200 characters and no
!> Windows reserved stem
subroutine validate_field_name(name, ierr, stat)
character(len=*), intent(in) :: name
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
character(len=*), parameter :: first = &
   'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ_'
character(len=*), parameter :: rest = first//'0123456789.-'
character(len=:), allocatable :: stem
integer :: i, p
ierr = 1
if (len(name) == 0) then
   call raise_error(skf_value_error, 'Field name must be a non-empty string.', stat)
   return
end if
if (len(name) > 200) then
   call raise_error(skf_value_error, 'Field name too long (max 200): '''//name//'''', stat)
   return
end if
if (index(first, name(1:1)) == 0 .or. verify(name, rest) /= 0) then
   call raise_error(skf_value_error, 'Field name '''//name//''' contains invalid '// &
      'characters. Must match pattern [a-zA-Z_][a-zA-Z0-9_.-]*.', stat)
   return
end if
p = index(name, '.')
if (p > 0) then
   stem = upper(name(1:p - 1))
else
   stem = upper(name)
end if
if (stem == 'CON' .or. stem == 'PRN' .or. stem == 'AUX' .or. stem == 'NUL') then
   call reserved()
   return
end if
if (len(stem) == 4) then
   if ((stem(1:3) == 'COM' .or. stem(1:3) == 'LPT') .and. index('123456789', stem(4:4)) > 0) &
      then
      call reserved()
      return
   end if
end if
ierr = 0
contains
subroutine reserved()
call raise_error(skf_value_error, 'Field name '''//name//''' conflicts with Windows '// &
   'reserved name '''//stem//'''.', stat)
end subroutine reserved
end subroutine validate_field_name

! ------------------------------------------------------------------------------------------
! construction and validation
! ------------------------------------------------------------------------------------------

!> Build a panel from fields (at least one), observation labels, asset names and optional
!> masks (default all true). estimation_mask is intersected with active_mask; each
!> observation must have an active and an estimable asset; fields must respect their
!> inactive policy outside active_mask.
function make_asset_panel(fields, observations, asset_names, active_mask, estimation_mask, &
   stat) result(p)
type(panel_field), intent(in) :: fields(:)
character(len=*), intent(in) :: observations(:), asset_names(:)
logical, intent(in), optional :: active_mask(:, :), estimation_mask(:, :)
integer, intent(out), optional :: stat
type(asset_panel) :: p
integer :: ierr, k, no, na
if (present(stat)) stat = 0
if (size(fields) == 0) then
   call raise_error(skf_value_error, '`fields` must contain at least one entry.', stat)
   return
end if
do k = 1, size(fields)
   call validate_field_object(fields(k), ierr, stat)
   if (ierr /= 0) return
   if (count(names_of(fields) == fields(k)%name) > 1) then
      call raise_error(skf_value_error, 'Duplicate field names: '//fields(k)%name, stat)
      return
   end if
end do
no = fields(1)%n_observations()
na = fields(1)%n_assets()
if (size(observations) /= no) then
   call raise_error(skf_value_error, 'observations must have shape ('//int_str(no)//',).', stat)
   return
end if
if (size(asset_names) /= na) then
   call raise_error(skf_value_error, 'assets must have shape ('//int_str(na)//',).', stat)
   return
end if
if (.not. unique_labels(asset_names)) then
   call raise_error(skf_value_error, 'assets must be unique.', stat)
   return
end if
if (.not. unique_labels(observations)) then
   call raise_error(skf_value_error, 'observations must be unique.', stat)
   return
end if
allocate (p%observations(no), p%asset_names(na), p%active_mask(no, na), &
   p%estimation_mask(no, na))
p%observations = observations
p%asset_names = asset_names
p%active_mask = .true.
p%estimation_mask = .true.
if (present(active_mask)) then
   if (any(shape(active_mask) /= [no, na])) then
      call raise_error(skf_value_error, 'active_mask must have shape (n_observations, '// &
         'n_assets).', stat)
      return
   end if
   p%active_mask = active_mask
end if
if (present(estimation_mask)) then
   if (any(shape(estimation_mask) /= [no, na])) then
      call raise_error(skf_value_error, 'estimation_mask must have shape (n_observations, '// &
         'n_assets).', stat)
      return
   end if
   p%estimation_mask = estimation_mask
end if
p%estimation_mask = p%estimation_mask .and. p%active_mask
call validate_masks(p%active_mask, p%estimation_mask, ierr, stat)
if (ierr /= 0) return
p%fields = fields
do k = 1, size(fields)
   call validate_field_against_axes(p%fields(k), [no, na], p%active_mask, ierr, stat)
   if (ierr /= 0) return
end do
end function make_asset_panel

!> panel from parts already known to be consistent (skfolio _validate_on_init=False): only
!> the masks and the field shapes are validated
subroutine build_unchecked(p, fields, observations, asset_names, active_mask, &
   estimation_mask, ierr, stat)
type(asset_panel), intent(out) :: p
type(panel_field), intent(in) :: fields(:)
character(len=*), intent(in) :: observations(:), asset_names(:)
logical, intent(in) :: active_mask(:, :), estimation_mask(:, :)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer :: k
if (.not. unique_labels(observations)) then
   ierr = 1
   call raise_error(skf_value_error, 'observations must be unique.', stat)
   return
end if
allocate (p%observations(size(observations)), p%asset_names(size(asset_names)))
p%observations = observations
p%asset_names = asset_names
p%active_mask = active_mask
p%estimation_mask = estimation_mask .and. active_mask
p%fields = fields
call validate_masks(p%active_mask, p%estimation_mask, ierr, stat)
if (ierr /= 0) return
do k = 1, size(fields)
   if (fields(k)%n_observations() /= size(observations) .or. &
      fields(k)%n_assets() /= size(asset_names)) then
      ierr = 1
      call raise_error(skf_value_error, 'Field '''//fields(k)%name//''' does not match '// &
         'the observations and assets.', stat)
      return
   end if
end do
end subroutine build_unchecked

subroutine validate_masks(active, estimation, ierr, stat)
logical, intent(in) :: active(:, :), estimation(:, :)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer :: i, n
ierr = 1
if (any(estimation .and. .not. active)) then
   call raise_error(skf_value_error, 'estimation_mask must be a subset of active_mask.', stat)
   return
end if
call validate_active_observations(active, ierr, stat)
if (ierr /= 0) return
ierr = 1
n = 0
do i = size(estimation, 1), 1, -1
   if (.not. any(estimation(i, :))) n = n + 1
end do
if (n > 0) then
   do i = 1, size(estimation, 1)
      if (.not. any(estimation(i, :))) exit
   end do
   call raise_error(skf_value_error, '`estimation_mask` must contain at least one estimable '// &
      'asset for every observation after intersection with `active_mask`. Found '// &
      int_str(n)//' observation(s) with none; first failing position is '//int_str(i - 1)// &
      '.', stat)
   return
end if
ierr = 0
end subroutine validate_masks

subroutine validate_active_observations(active, ierr, stat)
logical, intent(in) :: active(:, :)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer :: i, n
ierr = 1
n = 0
do i = 1, size(active, 1)
   if (.not. any(active(i, :))) n = n + 1
end do
if (n > 0) then
   do i = 1, size(active, 1)
      if (.not. any(active(i, :))) exit
   end do
   call raise_error(skf_value_error, '`active_mask` must contain at least one active asset '// &
      'for every observation. Found '//int_str(n)//' observation(s) with none; first '// &
      'failing position is '//int_str(i - 1)//'.', stat)
   return
end if
ierr = 0
end subroutine validate_active_observations

!> skfolio _validate_field_against_axes: shape and inactive policy outside active_mask
subroutine validate_field_against_axes(f, expected, active, ierr, stat)
type(panel_field), intent(in) :: f
integer, intent(in) :: expected(2)
logical, intent(in) :: active(:, :)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer :: n_bad, k
ierr = 1
if (f%n_observations() /= expected(1) .or. f%n_assets() /= expected(2)) then
   call raise_error(skf_value_error, 'Field '''//f%name//''' has the wrong shape; expected '// &
      'observations and assets ('//int_str(expected(1))//', '//int_str(expected(2))// &
      ', ...).', stat)
   return
end if
ierr = 0
if (f%inactive_policy == inactive_ignore) return
n_bad = 0
select case (f%kind)
case (field_kind_2d)
   if (f%inactive_policy == inactive_zero) then
      n_bad = count(.not. active .and. f%values /= 0.0_dp)
   else
      n_bad = count(.not. active .and. is_finite(f%values))
   end if
case (field_kind_categorical)
   n_bad = count(.not. active .and. f%codes /= missing_category_code)
case (field_kind_3d)
   do k = 1, size(f%values_3d, 3)
      if (f%inactive_policy == inactive_zero) then
         n_bad = n_bad + count(.not. active .and. f%values_3d(:, :, k) /= 0.0_dp)
      else
         n_bad = n_bad + count(.not. active .and. is_finite(f%values_3d(:, :, k)))
      end if
   end do
end select
if (n_bad == 0) return
ierr = 1
if (f%inactive_policy == inactive_zero) then
   call raise_error(skf_value_error, 'Field '''//f%name//''' has '//int_str(n_bad)// &
      ' non-zero value(s) where active_mask is False. Fields with '// &
      'inactive_policy=InactivePolicy.ZERO must be zero outside the active universe.', stat)
else if (f%kind == field_kind_categorical) then
   call raise_error(skf_value_error, 'Field '''//f%name//''' has '//int_str(n_bad)// &
      ' non-missing code(s) where active_mask is False. Categorical fields with '// &
      'inactive_policy=InactivePolicy.MISSING must use MISSING_CATEGORY_CODE outside the '// &
      'active universe.', stat)
else
   call raise_error(skf_value_error, 'Field '''//f%name//''' has '//int_str(n_bad)// &
      ' finite value(s) where active_mask is False. Fields with '// &
      'inactive_policy=InactivePolicy.MISSING must be missing outside the active universe.', &
      stat)
end if
end subroutine validate_field_against_axes

! ------------------------------------------------------------------------------------------
! accessors
! ------------------------------------------------------------------------------------------

pure integer function panel_n_observations(self)
class(asset_panel), intent(in) :: self
panel_n_observations = 0
if (allocated(self%observations)) panel_n_observations = size(self%observations)
end function panel_n_observations

pure integer function panel_n_assets(self)
class(asset_panel), intent(in) :: self
panel_n_assets = 0
if (allocated(self%asset_names)) panel_n_assets = size(self%asset_names)
end function panel_n_assets

pure integer function panel_n_fields(self)
class(asset_panel), intent(in) :: self
panel_n_fields = 0
if (allocated(self%fields)) panel_n_fields = size(self%fields)
end function panel_n_fields

!> field names in order
function panel_keys(self) result(names)
class(asset_panel), intent(in) :: self
character(len=:), allocatable :: names(:)
names = names_of(self%fields)
end function panel_keys

!> whether a field exists (skfolio `name in panel`)
logical function panel_has_field(self, name)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
panel_has_field = self%field_index(name) > 0
end function panel_has_field

!> position of a field, 0 if absent
integer function panel_field_index(self, name)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
integer :: k
panel_field_index = 0
if (.not. allocated(self%fields)) return
do k = 1, size(self%fields)
   if (self%fields(k)%name == name) then
      panel_field_index = k
      return
   end if
end do
end function panel_field_index

!> field object (stops if absent)
function panel_get_field(self, name) result(f)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
type(panel_field) :: f
integer :: k
k = self%field_index(name)
if (k == 0) then
   call raise_error(skf_value_error, 'Field '''//name//''' not found.')
   return
end if
f = self%fields(k)
end function panel_get_field

!> values of a numeric 2D field (skfolio panel[name]); categorical codes are returned as reals
function panel_get_values(self, name) result(v)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
real(kind=dp), allocatable :: v(:, :)
integer :: k
k = self%field_index(name)
if (k == 0) then
   call raise_error(skf_value_error, 'Field '''//name//''' not found.')
   return
end if
select case (self%fields(k)%kind)
case (field_kind_2d)
   v = self%fields(k)%values
case (field_kind_categorical)
   v = real(self%fields(k)%codes, dp)
case default
   call raise_error(skf_type_error, 'Field '''//name//''' is a Field3D; use get_values_3d.')
end select
end function panel_get_values

!> codes of a categorical field
function panel_get_codes(self, name) result(v)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
integer, allocatable :: v(:, :)
integer :: k
k = self%field_index(name)
if (k == 0) then
   call raise_error(skf_value_error, 'Field '''//name//''' not found.')
   return
end if
if (self%fields(k)%kind /= field_kind_categorical) then
   call raise_error(skf_type_error, 'Field '''//name//''' is not categorical.')
   return
end if
v = self%fields(k)%codes
end function panel_get_codes

!> values of a 3D field
function panel_get_values_3d(self, name) result(v)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
real(kind=dp), allocatable :: v(:, :, :)
integer :: k
k = self%field_index(name)
if (k == 0) then
   call raise_error(skf_value_error, 'Field '''//name//''' not found.')
   return
end if
if (self%fields(k)%kind /= field_kind_3d) then
   call raise_error(skf_type_error, 'Field '''//name//''' is not a Field3D.')
   return
end if
v = self%fields(k)%values_3d
end function panel_get_values_3d

!> add or replace a field object (skfolio panel[name] = field)
subroutine panel_set_field(self, f, stat)
class(asset_panel), intent(inout) :: self
type(panel_field), intent(in) :: f
integer, intent(out), optional :: stat
integer :: ierr, k
if (present(stat)) stat = 0
call validate_field_object(f, ierr, stat)
if (ierr /= 0) return
call validate_field_against_axes(f, [self%n_observations(), self%n_assets()], &
   self%active_mask, ierr, stat)
if (ierr /= 0) return
k = self%field_index(f%name)
if (k > 0) then
   self%fields(k) = f
else
   self%fields = [self%fields, f]
end if
end subroutine panel_set_field

!> add or replace a 2D field from raw values (skfolio panel[name] = array); replacing a
!> categorical or 3D field with raw values is an error
subroutine panel_set_values(self, name, values, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: values(:, :)
integer, intent(out), optional :: stat
integer :: k
if (present(stat)) stat = 0
k = self%field_index(name)
if (k > 0) then
   if (self%fields(k)%kind /= field_kind_2d) then
      call raise_error(skf_type_error, 'Field '''//name//''' is a typed field. Replace it '// &
         'with an explicit field object to preserve metadata.', stat)
      return
   end if
end if
call self%set_field(field_2d(name, values), stat)
end subroutine panel_set_values

!> add or replace a numeric 2D field
subroutine panel_add_2d_field(self, name, values, inactive_policy, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: name
real(kind=dp), intent(in) :: values(:, :)
integer, intent(in), optional :: inactive_policy
integer, intent(out), optional :: stat
call self%set_field(field_2d(name, values, inactive_policy), stat)
end subroutine panel_add_2d_field

!> add or replace a numeric 3D field
subroutine panel_add_3d_field(self, name, values, third_axis_name, third_axis_labels, &
   third_axis_groups, inactive_policy, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: name, third_axis_name
real(kind=dp), intent(in) :: values(:, :, :)
character(len=*), intent(in) :: third_axis_labels(:)
character(len=*), intent(in), optional :: third_axis_groups(:)
integer, intent(in), optional :: inactive_policy
integer, intent(out), optional :: stat
call self%set_field(field_3d(name, values, third_axis_name, third_axis_labels, &
   third_axis_groups, inactive_policy), stat)
end subroutine panel_add_3d_field

!> add or replace a categorical field
subroutine panel_add_categorical_field(self, name, codes, levels, inactive_policy, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: name
integer, intent(in) :: codes(:, :)
character(len=*), intent(in) :: levels(:)
integer, intent(in), optional :: inactive_policy
integer, intent(out), optional :: stat
call self%set_field(field_categorical(name, codes, levels, inactive_policy), stat)
end subroutine panel_add_categorical_field

!> delete a field (skfolio del panel[name]); the last field cannot be deleted
subroutine panel_delete_field(self, name, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: name
integer, intent(out), optional :: stat
integer :: k, i
if (present(stat)) stat = 0
k = self%field_index(name)
if (k == 0) then
   call raise_error(skf_value_error, 'Field '''//name//''' not found.', stat)
   return
end if
if (size(self%fields) == 1) then
   call raise_error(skf_value_error, 'Cannot delete the last field from an AssetPanel.', stat)
   return
end if
self%fields = [(self%fields(i), i=1, k - 1), (self%fields(i), i=k + 1, size(self%fields))]
end subroutine panel_delete_field

!> rename fields old_names(i) -> new_names(i) in place; with overwrite (default false),
!> fields already named as a target are replaced
subroutine panel_rename(self, old_names, new_names, overwrite, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: old_names(:), new_names(:)
logical, intent(in), optional :: overwrite
integer, intent(out), optional :: stat
type(panel_field), allocatable :: renamed(:)
logical :: ow
integer :: i, j, ierr
if (present(stat)) stat = 0
ow = .false.
if (present(overwrite)) ow = overwrite
do i = 1, size(old_names)
   if (self%field_index(old_names(i)) == 0) then
      call raise_error(skf_value_error, 'Fields not found: '//trim(old_names(i)), stat)
      return
   end if
end do
do i = 1, size(new_names)
   call validate_field_name(trim(new_names(i)), ierr, stat)
   if (ierr /= 0) return
   if (count(new_names == new_names(i)) > 1) then
      call raise_error(skf_value_error, 'Duplicate target field names: '// &
         trim(new_names(i)), stat)
      return
   end if
   if (self%field_index(trim(new_names(i))) > 0 .and. new_names(i) /= old_names(i) .and. &
      .not. ow) then
      call raise_error(skf_value_error, 'Target field names already exist: '// &
         trim(new_names(i))//'. Use overwrite=True to replace them.', stat)
      return
   end if
end do
allocate (renamed(0))
do j = 1, size(self%fields)
   i = findloc(old_names, self%fields(j)%name, dim=1)
   if (i > 0) then
      renamed = [renamed, self%fields(j)]
      renamed(size(renamed))%name = trim(new_names(i))
   else if (ow .and. any(new_names == self%fields(j)%name)) then
      cycle
   else
      renamed = [renamed, self%fields(j)]
   end if
end do
call move_alloc(renamed, self%fields)
end subroutine panel_rename

! ------------------------------------------------------------------------------------------
! selection
! ------------------------------------------------------------------------------------------

!> panel restricted to observation and asset positions (1-based) and fields
subroutine subset(self, obs, assets, field_names, p, stat)
class(asset_panel), intent(in) :: self
integer, intent(in) :: obs(:), assets(:)
character(len=*), intent(in), optional :: field_names(:)
type(asset_panel), intent(out) :: p
integer, intent(out), optional :: stat
type(panel_field), allocatable :: fs(:)
integer :: k, n, ierr
if (size(obs) == 0) then
   call raise_error(skf_value_error, 'Cannot remove all observations; at least one must '// &
      'remain.', stat)
   return
end if
if (size(assets) == 0) then
   call raise_error(skf_value_error, 'Cannot remove all assets; at least one must remain.', &
      stat)
   return
end if
if (present(field_names)) then
   if (size(field_names) == 0) then
      call raise_error(skf_value_error, 'Cannot select zero fields; at least one field must '// &
         'remain.', stat)
      return
   end if
   do k = 1, size(field_names)
      if (self%field_index(trim(field_names(k))) == 0) then
         call raise_error(skf_value_error, 'Fields not found: '//trim(field_names(k)), stat)
         return
      end if
      if (count(field_names == field_names(k)) > 1) then
         call raise_error(skf_value_error, 'Duplicate field names: '//trim(field_names(k)), &
            stat)
         return
      end if
   end do
   n = size(field_names)
   allocate (fs(n))
   do k = 1, n
      fs(k) = slice_field(self%fields(self%field_index(trim(field_names(k)))), obs, assets)
   end do
else
   n = size(self%fields)
   allocate (fs(n))
   do k = 1, n
      fs(k) = slice_field(self%fields(k), obs, assets)
   end do
end if
call build_unchecked(p, fs, self%observations(obs), self%asset_names(assets), &
   self%active_mask(obs, assets), self%estimation_mask(obs, assets), ierr, stat)
end subroutine subset

function slice_field(f, obs, assets) result(g)
type(panel_field), intent(in) :: f
integer, intent(in) :: obs(:), assets(:)
type(panel_field) :: g
g%name = f%name
g%kind = f%kind
g%inactive_policy = f%inactive_policy
select case (f%kind)
case (field_kind_2d)
   g%values = f%values(obs, assets)
case (field_kind_categorical)
   g%codes = f%codes(obs, assets)
   g%levels = f%levels
case (field_kind_3d)
   g%values_3d = f%values_3d(obs, assets, :)
   g%third_axis_name = f%third_axis_name
   g%third_axis_labels = f%third_axis_labels
   if (allocated(f%third_axis_groups)) g%third_axis_groups = f%third_axis_groups
end select
end function slice_field

!> select by position (skfolio isel): observations / assets are 1-based positions (negative
!> positions count from the end, -1 being the last) or logical masks; all when absent
function panel_isel(self, observations, assets, observation_mask, asset_mask, stat) result(p)
class(asset_panel), intent(in) :: self
integer, intent(in), optional :: observations(:), assets(:)
logical, intent(in), optional :: observation_mask(:), asset_mask(:)
integer, intent(out), optional :: stat
type(asset_panel) :: p
integer, allocatable :: o(:), a(:)
integer :: ierr
if (present(stat)) stat = 0
call positions(self%n_observations(), observations, observation_mask, o, ierr, stat)
if (ierr /= 0) return
call positions(self%n_assets(), assets, asset_mask, a, ierr, stat)
if (ierr /= 0) return
call subset(self, o, a, p=p, stat=stat)
end function panel_isel

!> select by label (skfolio sel): observation labels or an inclusive label range
!> observation_start..observation_stop (as a pandas label slice), asset names and field names
function panel_sel(self, observations, observation_start, observation_stop, assets, fields, &
   stat) result(p)
class(asset_panel), intent(in) :: self
character(len=*), intent(in), optional :: observations(:), observation_start, &
   observation_stop, assets(:), fields(:)
integer, intent(out), optional :: stat
type(asset_panel) :: p
integer, allocatable :: o(:), a(:)
integer :: ierr, i
if (present(stat)) stat = 0
if (present(observations)) then
   call label_positions(self%observations, observations, o, ierr, stat)
   if (ierr /= 0) return
else
   call label_range(self%observations, observation_start, observation_stop, o, ierr, stat)
   if (ierr /= 0) return
end if
if (present(assets)) then
   call label_positions(self%asset_names, assets, a, ierr, stat)
   if (ierr /= 0) return
else
   a = [(i, i=1, self%n_assets())]
end if
call subset(self, o, a, fields, p, stat)
end function panel_sel

!> panel with the given observation labels and asset names removed (skfolio drop)
function panel_drop(self, observations, assets, stat) result(p)
class(asset_panel), intent(in) :: self
character(len=*), intent(in), optional :: observations(:), assets(:)
integer, intent(out), optional :: stat
type(asset_panel) :: p
integer, allocatable :: pos(:)
logical, allocatable :: keep_o(:), keep_a(:)
integer :: ierr, i
if (present(stat)) stat = 0
allocate (keep_o(self%n_observations()), keep_a(self%n_assets()))
keep_o = .true.
keep_a = .true.
if (present(observations)) then
   call label_positions(self%observations, observations, pos, ierr, stat)
   if (ierr /= 0) return
   keep_o(pos) = .false.
end if
if (present(assets)) then
   call label_positions(self%asset_names, assets, pos, ierr, stat)
   if (ierr /= 0) return
   keep_a(pos) = .false.
end if
call subset(self, pack([(i, i=1, size(keep_o))], keep_o), &
   pack([(i, i=1, size(keep_a))], keep_a), p=p, stat=stat)
end function panel_drop

!> entries of a 3D field selected by third-axis labels or by third-axis groups (exactly one
!> of them; skfolio sel_3d)
function panel_sel_3d(self, name, labels, groups, stat) result(v)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
character(len=*), intent(in), optional :: labels(:), groups(:)
integer, intent(out), optional :: stat
real(kind=dp), allocatable :: v(:, :, :)
integer, allocatable :: pos(:)
integer :: k, ierr, i, j
if (present(stat)) stat = 0
if (present(labels) .eqv. present(groups)) then
   call raise_error(skf_value_error, 'Exactly one of labels or groups must be provided.', stat)
   return
end if
k = self%field_index(name)
if (k == 0) then
   call raise_error(skf_value_error, 'Field '''//name//''' not found.', stat)
   return
end if
if (self%fields(k)%kind /= field_kind_3d) then
   call raise_error(skf_type_error, 'Field '''//name//''' is not a Field3D.', stat)
   return
end if
associate (f => self%fields(k))
   if (present(labels)) then
      call label_positions(f%third_axis_labels, labels, pos, ierr, stat)
      if (ierr /= 0) return
   else
      if (.not. allocated(f%third_axis_groups)) then
         call raise_error(skf_value_error, 'Field '''//name//''' does not define third-axis '// &
            'groups.', stat)
         return
      end if
      allocate (pos(0))
      do i = 1, size(groups)
         if (.not. any(f%third_axis_groups == groups(i))) then
            call raise_error(skf_value_error, 'Labels not found: '//trim(groups(i)), stat)
            return
         end if
         do j = 1, size(f%third_axis_groups)
            if (f%third_axis_groups(j) == groups(i)) pos = [pos, j]
         end do
      end do
   end if
   v = f%values_3d(:, :, pos)
end associate
end function panel_sel_3d

!> decode a categorical field to labels (skfolio decode_categorical_field)
function panel_decode_categorical_field(self, name, missing_label) result(labels)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
character(len=*), intent(in), optional :: missing_label
character(len=label_len), allocatable :: labels(:, :)
integer :: k
k = self%field_index(name)
if (k == 0) then
   call raise_error(skf_value_error, 'Field '''//name//''' not found.')
   return
end if
if (self%fields(k)%kind /= field_kind_categorical) then
   call raise_error(skf_type_error, 'Field '''//name//''' is not categorical.')
   return
end if
labels = self%fields(k)%decode(missing_label)
end function panel_decode_categorical_field

! ------------------------------------------------------------------------------------------
! filling and masks
! ------------------------------------------------------------------------------------------

!> forward fill NaN values of numeric 2D fields along observations within active_mask, at
!> most limit consecutive values (skfolio ffill, in place)
subroutine panel_ffill(self, fields, limit, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: fields(:)
integer, intent(in), optional :: limit
integer, intent(out), optional :: stat
call fill(self, fields, .true., limit, stat)
end subroutine panel_ffill

!> backward fill NaN values of numeric 2D fields (skfolio bfill, in place)
subroutine panel_bfill(self, fields, limit, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: fields(:)
integer, intent(in), optional :: limit
integer, intent(out), optional :: stat
call fill(self, fields, .false., limit, stat)
end subroutine panel_bfill

subroutine fill(self, fields, forward, limit, stat)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: fields(:)
logical, intent(in) :: forward
integer, intent(in), optional :: limit
integer, intent(out), optional :: stat
integer :: k, i
if (present(stat)) stat = 0
do i = 1, size(fields)
   k = self%field_index(trim(fields(i)))
   if (k == 0) then
      call raise_error(skf_value_error, 'Field '''//trim(fields(i))//''' not found.', stat)
      return
   end if
   if (self%fields(k)%kind /= field_kind_2d) then
      call raise_error(skf_type_error, 'fill only supports numeric Field2D entries.', stat)
      return
   end if
end do
do i = 1, size(fields)
   k = self%field_index(trim(fields(i)))
   call fill_2d(self%fields(k)%values, self%active_mask, forward, limit)
end do
end subroutine fill

!> pandas ffill / bfill of each column of values restricted to mask: entries outside the mask
!> block the propagation and are left unchanged
subroutine fill_2d(values, mask, forward, limit)
real(kind=dp), intent(inout) :: values(:, :)
logical, intent(in) :: mask(:, :)
logical, intent(in) :: forward
integer, intent(in), optional :: limit
integer :: i, j, run, i0, i1, di, lim
real(kind=dp) :: last, x
logical :: have
lim = huge(1)
if (present(limit)) lim = limit
if (forward) then
   i0 = 1
   i1 = size(values, 1)
   di = 1
else
   i0 = size(values, 1)
   i1 = 1
   di = -1
end if
do j = 1, size(values, 2)
   have = .false.
   last = 0.0_dp
   run = 0
   do i = i0, i1, di
      if (.not. mask(i, j)) then
         ! masked entries act as +inf in skfolio: a value that is never patched
         have = .false.
         run = 0
         cycle
      end if
      x = values(i, j)
      if (.not. is_nan(x)) then
         last = x
         have = is_finite(x)
         run = 0
      else
         run = run + 1
         if (have .and. run <= lim) values(i, j) = last
      end if
   end do
end do
end subroutine fill_2d

!> Remove from active_mask, for each asset, the active observations before the first valid
!> (finite, non-missing) value of the given fields, or all of them when the asset has no
!> valid value (skfolio align_active_mask_to). Returns the number of removed entries.
integer function panel_align_active_mask_to(self, fields, stat) result(n_removed)
class(asset_panel), intent(inout) :: self
character(len=*), intent(in) :: fields(:)
integer, intent(out), optional :: stat
logical, allocatable :: new_active(:, :), valid(:, :), est(:, :)
integer :: i, k, j, fa, fv, ierr
if (present(stat)) stat = 0
n_removed = 0
do i = 1, size(fields)
   if (self%field_index(trim(fields(i))) == 0) then
      call raise_error(skf_value_error, 'Field '''//trim(fields(i))//''' not found.', stat)
      return
   end if
end do
new_active = self%active_mask
do i = 1, size(fields)
   k = self%field_index(trim(fields(i)))
   associate (f => self%fields(k))
      select case (f%kind)
      case (field_kind_2d)
         valid = is_finite(f%values)
      case (field_kind_categorical)
         valid = f%codes /= missing_category_code
      case (field_kind_3d)
         valid = all(is_finite(f%values_3d), dim=3)
      end select
   end associate
   do j = 1, size(new_active, 2)
      if (.not. any(new_active(:, j))) cycle
      fa = findloc(new_active(:, j), .true., dim=1)
      fv = findloc(valid(:, j) .and. new_active(:, j), .true., dim=1)
      if (fv == 0) then
         n_removed = n_removed + count(new_active(fa:, j))
         new_active(fa:, j) = .false.
      else if (fv > fa) then
         n_removed = n_removed + count(new_active(fa:fv - 1, j))
         new_active(fa:fv - 1, j) = .false.
      end if
   end do
end do
call validate_active_observations(new_active, ierr, stat)
if (ierr /= 0) return
est = self%estimation_mask
call self%set_masks(new_active, est, stat)
end function panel_align_active_mask_to

!> Replace the masks (skfolio edit_masks): estimation_mask (default: unchanged) is
!> intersected with active_mask, the inactive policies of the fields are applied outside
!> active_mask (NaN, missing code or zero) and the masks are validated
subroutine panel_set_masks(self, active_mask, estimation_mask, stat)
class(asset_panel), intent(inout) :: self
logical, intent(in) :: active_mask(:, :)
logical, intent(in), optional :: estimation_mask(:, :)
integer, intent(out), optional :: stat
integer :: ierr, k, i
logical, allocatable :: out(:, :)
if (present(stat)) stat = 0
if (any(shape(active_mask) /= [self%n_observations(), self%n_assets()])) then
   call raise_error(skf_value_error, 'active_mask must have shape (n_observations, '// &
      'n_assets).', stat)
   return
end if
self%active_mask = active_mask
if (present(estimation_mask)) then
   if (any(shape(estimation_mask) /= shape(active_mask))) then
      call raise_error(skf_value_error, 'estimation_mask must have shape (n_observations, '// &
         'n_assets).', stat)
      return
   end if
   self%estimation_mask = estimation_mask
end if
self%estimation_mask = self%estimation_mask .and. self%active_mask
out = .not. self%active_mask
if (any(out)) then
   do k = 1, size(self%fields)
      associate (f => self%fields(k))
         if (f%inactive_policy == inactive_ignore) cycle
         select case (f%kind)
         case (field_kind_2d)
            if (f%inactive_policy == inactive_zero) then
               where (out) f%values = 0.0_dp
            else
               where (out) f%values = nan()
            end if
         case (field_kind_categorical)
            where (out) f%codes = missing_category_code
         case (field_kind_3d)
            do i = 1, size(f%values_3d, 3)
               if (f%inactive_policy == inactive_zero) then
                  where (out) f%values_3d(:, :, i) = 0.0_dp
               else
                  where (out) f%values_3d(:, :, i) = nan()
               end if
            end do
         end select
      end associate
   end do
end if
call validate_masks(self%active_mask, self%estimation_mask, ierr, stat)
end subroutine panel_set_masks

! ------------------------------------------------------------------------------------------
! summaries
! ------------------------------------------------------------------------------------------

!> Missingness summary (skfolio describe()): one row per field, columns missing_pct (over
!> all entries) and missing_pct_active (within active_mask); field_types(k) is '2D',
!> 'categorical' or '3D'
function panel_describe(self, field_types) result(f)
class(asset_panel), intent(in) :: self
character(len=16), allocatable, intent(out), optional :: field_types(:)
type(frame) :: f
integer :: k, n3, active2d
real(kind=dp) :: total, active_entries, miss, miss_active
logical, allocatable :: m(:, :)
integer :: i
allocate (f%index(size(self%fields)), f%values(size(self%fields), 2))
if (present(field_types)) allocate (field_types(size(self%fields)))
f%columns = [character(len=label_len) :: 'missing_pct', 'missing_pct_active']
active2d = count(self%active_mask)
do k = 1, size(self%fields)
   associate (fl => self%fields(k))
      f%index(k) = fl%name
      n3 = 1
      if (fl%kind == field_kind_3d) then
         n3 = size(fl%values_3d, 3)
         miss = 0.0_dp
         miss_active = 0.0_dp
         do i = 1, n3
            m = is_nan(fl%values_3d(:, :, i))
            miss = miss + count(m)
            miss_active = miss_active + count(m .and. self%active_mask)
         end do
      else
         m = fl%missing_mask()
         miss = count(m)
         miss_active = count(m .and. self%active_mask)
      end if
      total = real(self%n_observations(), dp)*self%n_assets()*n3
      active_entries = real(active2d, dp)*n3
      f%values(k, 1) = miss/total*100.0_dp
      f%values(k, 2) = 0.0_dp
      if (active_entries > 0.0_dp) f%values(k, 2) = miss_active/active_entries*100.0_dp
      if (present(field_types)) field_types(k) = type_name(fl%kind)
   end associate
end do
end function panel_describe

!> Missingness by category (skfolio describe(by=...)): for each level of the categorical
!> field by and each other field, the number of active entries of that level and the
!> percentage missing among them
subroutine panel_describe_by(self, by, field_names, levels, n_entries, missing_pct, stat)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: by
character(len=label_len), allocatable, intent(out) :: field_names(:), levels(:)
integer, allocatable, intent(out) :: n_entries(:)
real(kind=dp), allocatable, intent(out) :: missing_pct(:)
integer, intent(out), optional :: stat
integer :: kb, c, k, r, nr, n3, i, nmiss
logical, allocatable :: cat(:, :)
if (present(stat)) stat = 0
kb = self%field_index(by)
if (kb == 0) then
   call raise_error(skf_value_error, 'Field '''//by//''' not found.', stat)
   return
end if
if (self%fields(kb)%kind /= field_kind_categorical) then
   call raise_error(skf_type_error, 'Field '''//by//''' is not categorical.', stat)
   return
end if
nr = size(self%fields(kb)%levels)*(size(self%fields) - 1)
allocate (field_names(nr), levels(nr), n_entries(nr), missing_pct(nr))
r = 0
do c = 1, size(self%fields(kb)%levels)
   cat = self%fields(kb)%codes == c - 1 .and. self%active_mask
   do k = 1, size(self%fields)
      if (k == kb) cycle
      r = r + 1
      associate (fl => self%fields(k))
         field_names(r) = fl%name
         levels(r) = self%fields(kb)%levels(c)
         if (fl%kind == field_kind_3d) then
            n3 = size(fl%values_3d, 3)
            n_entries(r) = count(cat)*n3
            nmiss = 0
            do i = 1, n3
               nmiss = nmiss + count(is_nan(fl%values_3d(:, :, i)) .and. cat)
            end do
         else
            n_entries(r) = count(cat)
            nmiss = count(fl%missing_mask() .and. cat)
         end if
         missing_pct(r) = 0.0_dp
         if (n_entries(r) > 0) missing_pct(r) = real(nmiss, dp)/n_entries(r)*100.0_dp
      end associate
   end do
end do
end subroutine panel_describe_by

!> Multi-line report with panel dimensions, mask coverage, field missingness and
!> categorical levels (skfolio info()). Field dtypes are reported as float64 (numeric) and
!> int64 (categorical).
function panel_info(self) result(s)
class(asset_panel), intent(in) :: self
character(len=:), allocatable :: s
character(len=1), parameter :: nl = new_line('a')
integer :: n_entries, active_entries, total_e, total_ae, miss, miss_a, k
s = 'AssetPanel Info'//nl//repeat('=', 60)//nl
s = s//'Observations  : '//commas(self%n_observations())//obs_range(self%observations)//nl
s = s//'Assets        : '//commas(self%n_assets())//nl
s = s//'Fields        : '//int_str(self%n_fields())//nl
n_entries = self%n_observations()*self%n_assets()
s = s//'Panel entries : '//commas(n_entries)//'  (observations x assets)'
active_entries = count(self%active_mask)
total_e = 0
total_ae = 0
miss = 0
miss_a = 0
do k = 1, size(self%fields)
   if (self%fields(k)%kind == field_kind_3d) cycle
   total_e = total_e + n_entries
   total_ae = total_ae + active_entries
   miss = miss + count(self%fields(k)%missing_mask())
   miss_a = miss_a + count(self%fields(k)%missing_mask() .and. self%active_mask)
end do
if (total_e > 0) then
   s = s//nl//'Missing       : '//fmt1(100.0_dp*miss/total_e)//'% total, '
   if (total_ae > 0) then
      s = s//fmt1(100.0_dp*miss_a/total_ae)
   else
      s = s//'0.0'
   end if
   s = s//'% in Active Mask'
end if
s = s//mask_lines('Active Mask', self%active_mask)
if (all(self%estimation_mask .eqv. self%active_mask)) then
   s = s//nl//nl//'Estimation Mask'//nl//repeat('-', 15)//nl//'Same as Active Mask.'
else
   s = s//mask_lines('Estimation Mask', self%estimation_mask)
end if
s = s//coverage_lines(self)
s = s//categorical_lines(self)
s = s//nl
end function panel_info

function mask_lines(title, mask) result(s)
character(len=*), intent(in) :: title
logical, intent(in) :: mask(:, :)
character(len=:), allocatable :: s
character(len=1), parameter :: nl = new_line('a')
integer, allocatable :: per_obs(:), per_asset(:), dur(:)
integer :: n_in, n_entries
s = nl//nl//title//nl//repeat('-', len(title))
if (all(mask)) then
   s = s//nl//'Not set.'
   return
end if
n_entries = size(mask)
n_in = count(mask)
s = s//nl//'In mask              : '//commas(n_in)//' / '//commas(n_entries)//' entries  ('// &
   fmt1(100.0_dp*n_in/n_entries)//'%)'
per_obs = count(mask, dim=2)
s = s//nl//'Assets per obs       : min='//commas(minval(per_obs))//', median='// &
   commas(int_median(per_obs))//', max='//commas(maxval(per_obs))
per_asset = count(mask, dim=1)
dur = pack(per_asset, per_asset > 0)
s = s//nl//'Assets in mask       : '//commas(size(dur))//' / '//commas(size(mask, 2))
if (size(dur) > 0) then
   s = s//nl//'  median duration    : '//commas(int_median(dur))//' observations'
   s = s//nl//'  shortest / longest : '//commas(minval(dur))//' / '//commas(maxval(dur))// &
      ' observations'
end if
end function mask_lines

function coverage_lines(p) result(s)
type(asset_panel), intent(in) :: p
character(len=:), allocatable :: s
character(len=1), parameter :: nl = new_line('a')
character(len=:), allocatable :: display
integer :: nw, k, n_entries, active_entries, miss, miss_a, fully
integer, allocatable :: active_per_asset(:), miss_per_asset(:)
logical, allocatable :: m(:, :)
real(kind=dp) :: pct, pct_a
nw = 8
do k = 1, size(p%fields)
   nw = max(nw, min(len(p%fields(k)%name), 28))
end do
s = nl//nl//'Field Coverage'//nl//repeat('-', 60)
s = s//nl//rjust('', nw)//' '//rjust('dtype', 8)//'   '//rjust('% missing', 9)//'   '// &
   rjust('% missing', 9)//'   '//rjust('fully missing', 14)
s = s//nl//rjust('', nw)//' '//rjust('', 8)//'   '//rjust('total', 9)//'   '// &
   rjust('in Active Mask', 11)//'   '//rjust('assets (active)', 14)
n_entries = p%n_observations()*p%n_assets()
active_entries = count(p%active_mask)
active_per_asset = count(p%active_mask, dim=1)
do k = 1, size(p%fields)
   associate (f => p%fields(k))
      if (len(f%name) <= 28) then
         display = f%name
      else
         display = f%name(1:25)//'...'
      end if
      if (f%kind == field_kind_3d) then
         s = s//nl//rjust(display, nw)//' '//rjust('3D', 8)//'   '//rjust('--', 9)//'   '// &
            rjust('--', 11)//'   '//rjust('--', 14)
         cycle
      end if
      m = f%missing_mask()
      miss = count(m)
      pct = 0.0_dp
      if (n_entries > 0) pct = 100.0_dp*miss/n_entries
      miss_a = count(m .and. p%active_mask)
      pct_a = 0.0_dp
      if (active_entries > 0) pct_a = 100.0_dp*miss_a/active_entries
      miss_per_asset = count(m .and. p%active_mask, dim=1)
      fully = count(miss_per_asset == active_per_asset .and. active_per_asset > 0)
      s = s//nl//rjust(display, nw)//' '//rjust(dtype_name(f%kind), 8)//'   '// &
         rjust(fmt1(pct), 8)//'%   '//rjust(fmt1(pct_a), 10)//'%   '// &
         rjust(int_str(fully), 14)
   end associate
end do
end function coverage_lines

function categorical_lines(p) result(s)
type(asset_panel), intent(in) :: p
character(len=:), allocatable :: s
character(len=1), parameter :: nl = new_line('a')
integer, parameter :: lo(4) = [0, 10, 20, 50], hi(4) = [10, 20, 50, -1]
integer, allocatable :: counts(:, :), min_assets(:)
logical, allocatable :: valid(:, :), in_bucket(:)
character(len=:), allocatable :: lab, names
integer :: k, c, b, nb, i, nlev
s = ''
if (.not. any(p%fields%kind == field_kind_categorical)) return
s = nl//nl//'Categorical Fields'//nl//repeat('-', 60)
do k = 1, size(p%fields)
   associate (f => p%fields(k))
      if (f%kind /= field_kind_categorical) cycle
      nlev = size(f%levels)
      s = s//nl//f%name//' : '//int_str(nlev)//' levels'
      valid = f%codes /= missing_category_code .and. p%active_mask
      allocate (counts(size(f%codes, 1), nlev))
      do c = 1, nlev
         counts(:, c) = count(f%codes == c - 1 .and. valid, dim=2)
      end do
      min_assets = minval(counts, dim=1)
      deallocate (counts)
      s = s//nl//'  Min number of assets per level (over time):'
      do b = 1, 4
         if (b == 1) then
            in_bucket = min_assets < hi(b)
            lab = '< '//int_str(hi(b))
         else if (hi(b) > 0) then
            in_bucket = min_assets >= lo(b) .and. min_assets < hi(b)
            lab = int_str(lo(b))//' - '//int_str(hi(b))
         else
            in_bucket = min_assets >= lo(b)
            lab = '>= '//int_str(lo(b))
         end if
         nb = count(in_bucket)
         if (nb == 0) then
            s = s//nl//'    '//rjust(lab, 7)//' :  '//int_str(nb)//' levels'
         else
            names = ''
            do i = 1, nlev
               if (.not. in_bucket(i)) cycle
               if (len(names) > 0 .and. count(in_bucket(1:i)) > 4 .and. nb > 6) exit
               if (len(names) > 0) names = names//', '
               names = names//trim(f%levels(i))
            end do
            if (nb <= 6) then
               s = s//nl//'    '//rjust(lab, 7)//' :  '//int_str(nb)//' levels  ('// &
                  names//')'
            else
               s = s//nl//'    '//rjust(lab, 7)//' :  '//int_str(nb)//' levels  ('// &
                  names//', ... +'//int_str(nb - 4)//' more)'
            end if
         end if
      end do
   end associate
end do
end function categorical_lines

! ------------------------------------------------------------------------------------------
! conversion
! ------------------------------------------------------------------------------------------

!> one 2D field as a frame (observations x selected assets); categorical codes as reals
function panel_to_frame(self, name, assets) result(f)
class(asset_panel), intent(in) :: self
character(len=*), intent(in) :: name
character(len=*), intent(in), optional :: assets(:)
type(frame) :: f
integer, allocatable :: a(:)
integer :: ierr, i
real(kind=dp), allocatable :: v(:, :)
if (present(assets)) then
   call label_positions(self%asset_names, assets, a, ierr)
else
   a = [(i, i=1, self%n_assets())]
end if
v = self%get_values(name)
f%index = self%observations
f%columns = self%asset_names(a)
f%values = v(:, a)
end function panel_to_frame

!> Long format of the 2D fields (skfolio to_dataframe(output_format='long')): one row per
!> active (observation, asset) entry in observation-major order, with the labels in
!> observations and assets, the field values in values(:, k) for field_names(k) (3D fields are
!> skipped with a warning, categorical codes are reals) and the estimation mask
subroutine panel_to_long(self, observations, assets, field_names, values, estimation, fields, &
   asset_selection)
class(asset_panel), intent(in) :: self
character(len=label_len), allocatable, intent(out) :: observations(:), assets(:)
character(len=:), allocatable, intent(out) :: field_names(:)
real(kind=dp), allocatable, intent(out) :: values(:, :)
logical, allocatable, intent(out) :: estimation(:)
character(len=*), intent(in), optional :: fields(:), asset_selection(:)
integer, allocatable :: a(:), ks(:)
integer :: ierr, i, j, k, r, n, nf, ml
if (present(asset_selection)) then
   call label_positions(self%asset_names, asset_selection, a, ierr)
else
   a = [(i, i=1, self%n_assets())]
end if
allocate (ks(0))
if (present(fields)) then
   do i = 1, size(fields)
      k = self%field_index(trim(fields(i)))
      if (k == 0) then
         call raise_error(skf_value_error, 'Fields not found: '//trim(fields(i)))
         return
      end if
      ks = [ks, k]
   end do
else
   ks = [(k, k=1, size(self%fields))]
end if
do i = 1, size(ks)
   if (self%fields(ks(i))%kind == field_kind_3d) &
      call skf_warn('Skipping Field3D '''//self%fields(ks(i))%name//''' in to_dataframe.')
end do
ks = pack(ks, self%fields(ks)%kind /= field_kind_3d)
nf = size(ks)
ml = 1
do i = 1, nf
   ml = max(ml, len(self%fields(ks(i))%name))
end do
allocate (character(len=ml) :: field_names(nf))
do i = 1, nf
   field_names(i) = self%fields(ks(i))%name
end do
n = count(self%active_mask(:, a))
allocate (observations(n), assets(n), values(n, nf), estimation(n))
r = 0
do i = 1, self%n_observations()
   do j = 1, size(a)
      if (.not. self%active_mask(i, a(j))) cycle
      r = r + 1
      observations(r) = self%observations(i)
      assets(r) = self%asset_names(a(j))
      estimation(r) = self%estimation_mask(i, a(j))
      do k = 1, nf
         associate (f => self%fields(ks(k)))
            if (f%kind == field_kind_categorical) then
               values(r, k) = f%codes(i, a(j))
            else
               values(r, k) = f%values(i, a(j))
            end if
         end associate
      end do
   end do
end do
end subroutine panel_to_long

! ------------------------------------------------------------------------------------------
! concatenation and input/output
! ------------------------------------------------------------------------------------------

!> Concatenate panels along the observation axis (skfolio containers.concat): the panels
!> must have the same assets and the same fields (names, types, policies, levels and third
!> axes) in the same order; with verify_observations (default false) the concatenated
!> labels must be unique (they always must be for the resulting panel)
function concat_panels(items, verify_observations, stat) result(p)
type(asset_panel), intent(in) :: items(:)
logical, intent(in), optional :: verify_observations
integer, intent(out), optional :: stat
type(asset_panel) :: p
type(panel_field), allocatable :: fs(:)
character(len=label_len), allocatable :: obs(:)
logical, allocatable :: act(:, :), est(:, :)
integer :: i, k, ierr
if (present(stat)) stat = 0
if (size(items) == 0) then
   call raise_error(skf_value_error, 'items must contain at least one container.', stat)
   return
end if
do i = 2, size(items)
   call validate_concat_schema(items(1), items(i), i - 1, ierr, stat)
   if (ierr /= 0) return
end do
obs = items(1)%observations
act = items(1)%active_mask
est = items(1)%estimation_mask
fs = items(1)%fields
do i = 2, size(items)
   obs = [obs, items(i)%observations]
   act = vstack_l(act, items(i)%active_mask)
   est = vstack_l(est, items(i)%estimation_mask)
   do k = 1, size(fs)
      select case (fs(k)%kind)
      case (field_kind_2d)
         fs(k)%values = vstack_r(fs(k)%values, items(i)%fields(k)%values)
      case (field_kind_categorical)
         fs(k)%codes = vstack_i(fs(k)%codes, items(i)%fields(k)%codes)
      case (field_kind_3d)
         fs(k)%values_3d = vstack_3(fs(k)%values_3d, items(i)%fields(k)%values_3d)
      end select
   end do
end do
if (present(verify_observations)) then
   if (verify_observations .and. .not. unique_labels(obs)) then
      call raise_error(skf_value_error, '`observations` must be unique when '// &
         'verify_observations=True.', stat)
      return
   end if
end if
call build_unchecked(p, fs, obs, items(1)%asset_names, act, est, ierr, stat)
end function concat_panels

subroutine validate_concat_schema(ref, p, position, ierr, stat)
type(asset_panel), intent(in) :: ref, p
integer, intent(in) :: position
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer :: k
character(len=:), allocatable :: where_
ierr = 1
where_ = ' in panel at position '//int_str(position)
if (size(p%asset_names) /= size(ref%asset_names)) then
   call raise_error(skf_value_error, 'All panels must have identical assets for '// &
      'observation-axis concat; panel at position '//int_str(position)//' differs.', stat)
   return
end if
if (any(p%asset_names /= ref%asset_names)) then
   call raise_error(skf_value_error, 'All panels must have identical assets for '// &
      'observation-axis concat; panel at position '//int_str(position)//' differs.', stat)
   return
end if
if (size(p%fields) /= size(ref%fields)) then
   call raise_error(skf_value_error, 'All panels must have the same fields in the same '// &
      'order for concat.', stat)
   return
end if
do k = 1, size(ref%fields)
   associate (a => ref%fields(k), b => p%fields(k))
      if (a%name /= b%name) then
         call raise_error(skf_value_error, 'All panels must have the same fields in the '// &
            'same order for concat.', stat)
         return
      end if
      if (a%kind /= b%kind) then
         call raise_error(skf_type_error, 'Field '''//a%name//''' has a different type'// &
            where_//'.', stat)
         return
      end if
      if (a%inactive_policy /= b%inactive_policy) then
         call raise_error(skf_value_error, 'Field '''//a%name//''' has a different '// &
            'inactive_policy'//where_//'.', stat)
         return
      end if
      if (a%kind == field_kind_categorical) then
         if (.not. same_labels(a%levels, b%levels)) then
            call raise_error(skf_value_error, 'Categorical field '''//a%name// &
               ''' has different levels'//where_//'.', stat)
            return
         end if
      else if (a%kind == field_kind_3d) then
         if (a%third_axis_name /= b%third_axis_name) then
            call raise_error(skf_value_error, 'Field3D '''//a%name//''' has a different '// &
               'third_axis_name'//where_//'.', stat)
            return
         end if
         if (.not. same_labels(a%third_axis_labels, b%third_axis_labels)) then
            call raise_error(skf_value_error, 'Field3D '''//a%name//''' has different '// &
               'third_axis_labels'//where_//'.', stat)
            return
         end if
         if (allocated(a%third_axis_groups) .neqv. allocated(b%third_axis_groups)) then
            call raise_error(skf_value_error, 'Field3D '''//a%name//''' has inconsistent '// &
               'third_axis_groups'//where_//'.', stat)
            return
         end if
         if (allocated(a%third_axis_groups)) then
            if (.not. same_labels(a%third_axis_groups, b%third_axis_groups)) then
               call raise_error(skf_value_error, 'Field3D '''//a%name//''' has different '// &
                  'third_axis_groups'//where_//'.', stat)
               return
            end if
         end if
      end if
   end associate
end do
ierr = 0
end subroutine validate_concat_schema

!> Save a panel to a text file:
!>   "AssetPanel 1"; a line "n_observations n_assets n_fields";
!>   n_observations lines with the observation labels; n_assets lines with the asset names;
!>   "active_mask" and "estimation_mask", each followed by n_observations lines of 0/1
!>   characters (one per asset);
!>   for each field: a line "field <name> <type> <inactive_policy>" with type 2D,
!>   categorical or 3D and policy missing, zero or ignore; for categorical fields a line with
!>   n_levels and the level labels one per line, then n_observations lines of codes; for 3D
!>   fields the third axis name, a line "n_third has_groups", the labels (and groups) one per
!>   line and, for each third-axis entry, n_observations lines of values; for 2D fields
!>   n_observations lines of values. Values are written as es24.16 with NaN as "nan".
subroutine save_asset_panel(filename, p, stat)
character(len=*), intent(in) :: filename
type(asset_panel), intent(in) :: p
integer, intent(out), optional :: stat
integer :: unit, ios, i, k, c, j
if (present(stat)) stat = 0
do k = 1, size(p%fields)
   do j = 1, k - 1
      if (lower(p%fields(j)%name) == lower(p%fields(k)%name)) then
         call raise_error(skf_value_error, 'Field names must be unique ignoring case when '// &
            'saving: '''//p%fields(j)%name//''' and '''//p%fields(k)%name//'''.', stat)
         return
      end if
   end do
end do
open (newunit=unit, file=filename, status='replace', action='write', iostat=ios)
if (ios /= 0) then
   call raise_error(skf_io_error, 'cannot open '//filename, stat)
   return
end if
write (unit, '(a)') 'AssetPanel 1'
write (unit, '(i0,1x,i0,1x,i0)') p%n_observations(), p%n_assets(), p%n_fields()
do i = 1, p%n_observations()
   write (unit, '(a)') trim(p%observations(i))
end do
do i = 1, p%n_assets()
   write (unit, '(a)') trim(p%asset_names(i))
end do
write (unit, '(a)') 'active_mask'
call write_mask(p%active_mask)
write (unit, '(a)') 'estimation_mask'
call write_mask(p%estimation_mask)
do k = 1, size(p%fields)
   associate (f => p%fields(k))
      write (unit, '(a)') 'field '//f%name//' '//trim(type_name(f%kind))//' '// &
         trim(policy_name(f%inactive_policy))
      select case (f%kind)
      case (field_kind_2d)
         call write_values(f%values)
      case (field_kind_categorical)
         write (unit, '(i0)') size(f%levels)
         do i = 1, size(f%levels)
            write (unit, '(a)') trim(f%levels(i))
         end do
         do i = 1, size(f%codes, 1)
            write (unit, '(*(i0,:,1x))') f%codes(i, :)
         end do
      case (field_kind_3d)
         write (unit, '(a)') f%third_axis_name
         write (unit, '(i0,1x,i0)') size(f%third_axis_labels), &
            merge(1, 0, allocated(f%third_axis_groups))
         do i = 1, size(f%third_axis_labels)
            write (unit, '(a)') trim(f%third_axis_labels(i))
         end do
         if (allocated(f%third_axis_groups)) then
            do i = 1, size(f%third_axis_groups)
               write (unit, '(a)') trim(f%third_axis_groups(i))
            end do
         end if
         do c = 1, size(f%values_3d, 3)
            call write_values(f%values_3d(:, :, c))
         end do
      end select
   end associate
end do
close (unit)
contains
subroutine write_mask(m)
logical, intent(in) :: m(:, :)
integer :: r, jj
character(len=size(m, 2)) :: line
do r = 1, size(m, 1)
   do jj = 1, size(m, 2)
      line(jj:jj) = merge('1', '0', m(r, jj))
   end do
   write (unit, '(a)') line
end do
end subroutine write_mask
subroutine write_values(v)
real(kind=dp), intent(in) :: v(:, :)
integer :: r, jj
do r = 1, size(v, 1)
   do jj = 1, size(v, 2)
      if (jj > 1) write (unit, '(a)', advance='no') ' '
      if (is_nan(v(r, jj))) then
         write (unit, '(a)', advance='no') 'nan'
      else
         write (unit, '(es24.16e3)', advance='no') v(r, jj)
      end if
   end do
   write (unit, '(a)') ''
end do
end subroutine write_values
end subroutine save_asset_panel

!> Load a panel written by save_asset_panel; with fields, only the listed fields are loaded
subroutine load_asset_panel(filename, p, fields, stat)
character(len=*), intent(in) :: filename
type(asset_panel), intent(out) :: p
character(len=*), intent(in), optional :: fields(:)
integer, intent(out), optional :: stat
type(panel_field), allocatable :: fs(:)
type(panel_field) :: f
character(len=:), allocatable :: line, name, typ, pol
character(len=label_len), allocatable :: obs(:), assets(:)
logical, allocatable :: act(:, :), est(:, :)
integer :: unit, ios, no, na, nf, i, k, c, n3, hasg, nlev, ierr, p1, p2
if (present(stat)) stat = 0
open (newunit=unit, file=filename, status='old', action='read', iostat=ios)
if (ios /= 0) then
   call raise_error(skf_io_error, 'cannot open '//filename, stat)
   return
end if
call get_line(unit, line, ios)
if (ios /= 0 .or. line /= 'AssetPanel 1') then
   close (unit)
   call raise_error(skf_io_error, 'not a saved AssetPanel: '//filename, stat)
   return
end if
read (unit, *) no, na, nf
allocate (obs(no), assets(na), act(no, na), est(no, na), fs(0))
do i = 1, no
   read (unit, '(a)') obs(i)
end do
do i = 1, na
   read (unit, '(a)') assets(i)
end do
call get_line(unit, line, ios)
call read_mask(act)
call get_line(unit, line, ios)
call read_mask(est)
do k = 1, nf
   call get_line(unit, line, ios)
   ! "field <name> <type> <policy>"
   p1 = index(line, ' ')
   line = line(p1 + 1:)
   p1 = index(line, ' ')
   name = line(1:p1 - 1)
   line = line(p1 + 1:)
   p2 = index(line, ' ')
   typ = line(1:p2 - 1)
   pol = trim(line(p2 + 1:))
   f = panel_field()
   f%name = name
   f%inactive_policy = policy_code(pol)
   select case (typ)
   case ('2D')
      f%kind = field_kind_2d
      allocate (f%values(no, na))
      do i = 1, no
         read (unit, *) f%values(i, :)
      end do
   case ('categorical')
      f%kind = field_kind_categorical
      read (unit, *) nlev
      allocate (f%levels(nlev), f%codes(no, na))
      do i = 1, nlev
         read (unit, '(a)') f%levels(i)
      end do
      do i = 1, no
         read (unit, *) f%codes(i, :)
      end do
   case ('3D')
      f%kind = field_kind_3d
      call get_line(unit, line, ios)
      f%third_axis_name = line
      read (unit, *) n3, hasg
      allocate (f%third_axis_labels(n3), f%values_3d(no, na, n3))
      do i = 1, n3
         read (unit, '(a)') f%third_axis_labels(i)
      end do
      if (hasg == 1) then
         allocate (f%third_axis_groups(n3))
         do i = 1, n3
            read (unit, '(a)') f%third_axis_groups(i)
         end do
      end if
      do c = 1, n3
         do i = 1, no
            read (unit, *) f%values_3d(i, :, c)
         end do
      end do
   case default
      close (unit)
      call raise_error(skf_value_error, 'Unsupported field type '''//typ//'''.', stat)
      return
   end select
   if (present(fields)) then
      if (.not. any(fields == name)) cycle
   end if
   fs = [fs, f]
end do
close (unit)
if (present(fields)) then
   do i = 1, size(fields)
      if (.not. any(names_of(fs) == trim(fields(i)))) then
         call raise_error(skf_value_error, 'Requested fields not found: '//trim(fields(i)), &
            stat)
         return
      end if
   end do
end if
call build_unchecked(p, fs, obs, assets, act, est, ierr, stat)
contains
subroutine read_mask(m)
logical, intent(out) :: m(:, :)
integer :: r, jj
character(len=:), allocatable :: l
integer :: io
do r = 1, size(m, 1)
   call get_line(unit, l, io)
   do jj = 1, size(m, 2)
      m(r, jj) = l(jj:jj) == '1'
   end do
end do
end subroutine read_mask
end subroutine load_asset_panel

! ------------------------------------------------------------------------------------------
! private helpers
! ------------------------------------------------------------------------------------------

!> 1-based positions from positions (negative counting from the end) or a logical mask
subroutine positions(n, pos, mask, out, ierr, stat)
integer, intent(in) :: n
integer, intent(in), optional :: pos(:)
logical, intent(in), optional :: mask(:)
integer, allocatable, intent(out) :: out(:)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer :: i
ierr = 1
if (present(pos)) then
   out = pos
   where (out < 0) out = out + n + 1
   if (any(out < 1 .or. out > n)) then
      call raise_error(skf_value_error, 'Positional selector contains index out of bounds '// &
         'for axis with length '//int_str(n)//'.', stat)
      return
   end if
else if (present(mask)) then
   if (size(mask) /= n) then
      call raise_error(skf_value_error, 'Boolean selector must have shape ('//int_str(n)// &
         ',).', stat)
      return
   end if
   out = pack([(i, i=1, n)], mask)
else
   out = [(i, i=1, n)]
end if
ierr = 0
end subroutine positions

!> positions of unique labels (KeyError for missing labels)
subroutine label_positions(labels, selected, out, ierr, stat)
character(len=*), intent(in) :: labels(:), selected(:)
integer, allocatable, intent(out) :: out(:)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer :: i
character(len=:), allocatable :: missing
allocate (out(size(selected)))
missing = ''
do i = 1, size(selected)
   out(i) = findloc(labels, selected(i), dim=1)
   if (out(i) == 0) missing = missing//' '//trim(selected(i))
end do
ierr = 0
if (len(missing) > 0) then
   ierr = 1
   call raise_error(skf_value_error, 'Labels not found:'//missing, stat)
end if
end subroutine label_positions

!> positions of an inclusive label slice start..stop (pandas slice_indexer): exact labels
!> or, for sorted labels, the bounds located by binary search
subroutine label_range(labels, start, stop_, out, ierr, stat)
character(len=*), intent(in) :: labels(:)
character(len=*), intent(in), optional :: start, stop_
integer, allocatable, intent(out) :: out(:)
integer, intent(out) :: ierr
integer, intent(out), optional :: stat
integer :: i0, i1, i, n
logical :: sorted
n = size(labels)
sorted = .true.
do i = 2, n
   if (labels(i) < labels(i - 1)) sorted = .false.
end do
ierr = 1
i0 = 1
i1 = n
if (present(start)) then
   i0 = findloc(labels, start, dim=1)
   if (i0 == 0) then
      if (.not. sorted) then
         call raise_error(skf_value_error, 'Label not found: '//start, stat)
         return
      end if
      i0 = n + 1
      do i = 1, n
         if (labels(i) >= start) then
            i0 = i
            exit
         end if
      end do
   end if
end if
if (present(stop_)) then
   i1 = findloc(labels, stop_, dim=1)
   if (i1 == 0) then
      if (.not. sorted) then
         call raise_error(skf_value_error, 'Label not found: '//stop_, stat)
         return
      end if
      i1 = 0
      do i = n, 1, -1
         if (labels(i) <= stop_) then
            i1 = i
            exit
         end if
      end do
   end if
end if
out = [(i, i=i0, i1)]
ierr = 0
end subroutine label_range

function names_of(fs) result(names)
type(panel_field), intent(in) :: fs(:)
character(len=:), allocatable :: names(:)
integer :: k, ml
ml = 1
do k = 1, size(fs)
   ml = max(ml, len(fs(k)%name))
end do
allocate (character(len=ml) :: names(size(fs)))
do k = 1, size(fs)
   names(k) = fs(k)%name
end do
end function names_of

pure logical function unique_labels(a)
character(len=*), intent(in) :: a(:)
integer :: i
unique_labels = .true.
do i = 2, size(a)
   if (any(a(1:i - 1) == a(i))) then
      unique_labels = .false.
      return
   end if
end do
end function unique_labels

pure logical function same_labels(a, b)
character(len=*), intent(in) :: a(:), b(:)
same_labels = size(a) == size(b)
if (same_labels) same_labels = all(a == b)
end function same_labels

function type_name(kind) result(s)
integer, intent(in) :: kind
character(len=16) :: s
select case (kind)
case (field_kind_categorical)
   s = 'categorical'
case (field_kind_3d)
   s = '3D'
case default
   s = '2D'
end select
end function type_name

function dtype_name(kind) result(s)
integer, intent(in) :: kind
character(len=:), allocatable :: s
if (kind == field_kind_categorical) then
   s = 'int64'
else
   s = 'float64'
end if
end function dtype_name

function policy_name(code) result(s)
integer, intent(in) :: code
character(len=8) :: s
select case (code)
case (inactive_zero)
   s = 'zero'
case (inactive_ignore)
   s = 'ignore'
case default
   s = 'missing'
end select
end function policy_name

integer function policy_code(name)
character(len=*), intent(in) :: name
select case (name)
case ('zero')
   policy_code = inactive_zero
case ('ignore')
   policy_code = inactive_ignore
case default
   policy_code = inactive_missing
end select
end function policy_code

function vstack_r(a, b) result(c)
real(kind=dp), intent(in) :: a(:, :), b(:, :)
real(kind=dp), allocatable :: c(:, :)
allocate (c(size(a, 1) + size(b, 1), size(a, 2)))
c(1:size(a, 1), :) = a
c(size(a, 1) + 1:, :) = b
end function vstack_r

function vstack_i(a, b) result(c)
integer, intent(in) :: a(:, :), b(:, :)
integer, allocatable :: c(:, :)
allocate (c(size(a, 1) + size(b, 1), size(a, 2)))
c(1:size(a, 1), :) = a
c(size(a, 1) + 1:, :) = b
end function vstack_i

function vstack_l(a, b) result(c)
logical, intent(in) :: a(:, :), b(:, :)
logical, allocatable :: c(:, :)
allocate (c(size(a, 1) + size(b, 1), size(a, 2)))
c(1:size(a, 1), :) = a
c(size(a, 1) + 1:, :) = b
end function vstack_l

function vstack_3(a, b) result(c)
real(kind=dp), intent(in) :: a(:, :, :), b(:, :, :)
real(kind=dp), allocatable :: c(:, :, :)
allocate (c(size(a, 1) + size(b, 1), size(a, 2), size(a, 3)))
c(1:size(a, 1), :, :) = a
c(size(a, 1) + 1:, :, :) = b
end function vstack_3

!> integer median truncated to an integer, as int(numpy.median(x))
integer function int_median(x)
integer, intent(in) :: x(:)
integer, allocatable :: s(:)
integer :: i, j, t, n
s = x
n = size(s)
do i = 2, n
   t = s(i)
   j = i - 1
   do while (j >= 1)
      if (s(j) <= t) exit
      s(j + 1) = s(j)
      j = j - 1
   end do
   s(j + 1) = t
end do
if (mod(n, 2) == 1) then
   int_median = s(n/2 + 1)
else
   int_median = int((real(s(n/2), dp) + real(s(n/2 + 1), dp))/2.0_dp)
end if
end function int_median

function obs_range(obs) result(s)
character(len=*), intent(in) :: obs(:)
character(len=:), allocatable :: s
if (size(obs) == 0) then
   s = ''
else if (size(obs) == 1) then
   s = '  ('//trim(obs(1))//')'
else
   s = '  ('//trim(obs(1))//' -> '//trim(obs(size(obs)))//')'
end if
end function obs_range

function int_str(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=20) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function int_str

!> integer with thousands separators (Python format ",")
function commas(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s, d
integer :: n, k
d = int_str(abs(i))
s = ''
n = len(d)
do k = 1, n
   s = s//d(k:k)
   if (mod(n - k, 3) == 0 .and. k < n) s = s//','
end do
if (i < 0) s = '-'//s
end function commas

!> real with one decimal (Python format ".1f")
function fmt1(x) result(s)
real(kind=dp), intent(in) :: x
character(len=:), allocatable :: s
character(len=32) :: buf
write (buf, '(rn,f0.1)') x
s = trim(adjustl(buf))
if (s(1:1) == '.') s = '0'//s
if (len(s) > 1) then
   if (s(1:2) == '-.') s = '-0'//s(2:)
end if
end function fmt1

function rjust(s, w) result(r)
character(len=*), intent(in) :: s
integer, intent(in) :: w
character(len=:), allocatable :: r
if (len(s) >= w) then
   r = s
else
   r = repeat(' ', w - len(s))//s
end if
end function rjust

pure function upper(s) result(u)
character(len=*), intent(in) :: s
character(len=len(s)) :: u
integer :: i
u = s
do i = 1, len(s)
   if (s(i:i) >= 'a' .and. s(i:i) <= 'z') u(i:i) = achar(iachar(s(i:i)) - 32)
end do
end function upper

pure function lower(s) result(u)
character(len=*), intent(in) :: s
character(len=len(s)) :: u
integer :: i
u = s
do i = 1, len(s)
   if (s(i:i) >= 'A' .and. s(i:i) <= 'Z') u(i:i) = achar(iachar(s(i:i)) + 32)
end do
end function lower

subroutine get_line(unit, line, iostat)
use, intrinsic :: iso_fortran_env, only: iostat_eor
integer, intent(in) :: unit
character(len=:), allocatable, intent(out) :: line
integer, intent(out) :: iostat
character(len=4096) :: buf
integer :: nread
line = ''
do
   read (unit, '(a)', advance='no', iostat=iostat, size=nread) buf
   line = line//buf(1:nread)
   if (iostat /= 0) exit
end do
if (iostat == iostat_eor) iostat = 0
end subroutine get_line

end module skf_asset_panel
