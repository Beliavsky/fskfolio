!> Tests of skf_attribution (predicted, realized and rolling realized factor attribution)
!> against skfolio (reference values from tools/ref_attribution.py).
program test_attribution
use skf_kinds, only: dp, nan, set_warnings
use skf_io, only: frame, label_len
use skf_attribution
use skf_test_utils, only: load_reference, ref, ref_matrix, has_ref, check, check_true, &
   finish_tests
implicit none
integer, parameter :: nt = 40, na = 6, nk = 5
character(len=label_len) :: assets(na), factors(nk), families(nk), families_nocur(nk)
character(len=label_len) :: obs(nt)
real(kind=dp), allocatable :: w(:), b(:, :), f(:, :), idio_var(:), fmu(:), imu(:), d2(:, :), &
   fr(:, :), b3(:, :, :), eps(:, :), w2(:, :), q(:, :), s2(:, :), noise(:), wn(:), bn(:, :), &
   iv(:), pr1(:), pr2(:), pr3(:), b3n(:, :, :), epsn(:, :), s2n(:, :), ratios(:, :)
type(attribution) :: a
type(rolling_attribution) :: ra
type(family_constraint_basis) :: basis
type(frame) :: tab
integer :: i, stat
real(kind=dp), allocatable :: pos(:)

call load_reference('test/reference_attribution.txt')
call set_warnings(.false.)
do i = 1, na
   write (assets(i), '(a,i0)') 'A', i - 1
end do
do i = 1, nk
   write (factors(i), '(a,i0)') 'F', i - 1
end do
families = [character(len=label_len) :: 'style', 'style', 'industry', 'industry', 'currency']
families_nocur = families
families_nocur(5) = 'market'
do i = 1, nt
   if (i <= 31) then
      write (obs(i), '(a,i2.2)') '2024-01-', i
   else
      write (obs(i), '(a,i2.2)') '2024-02-', i - 31
   end if
end do

w = ref('w')
b = ref_matrix('B', nk)
f = ref_matrix('F', nk)
idio_var = ref('idio_var')
fmu = ref('fmu')
imu = ref('imu')
d2 = ref_matrix('D2', na)
fr = ref_matrix('fr', nk)
b3 = ref_3d('B3', nt, na, nk)
eps = ref_matrix('eps', na)
w2 = ref_matrix('W2', na)
q = ref_matrix('q', na)
s2 = ref_matrix('s2', na)
noise = ref('noise')
pr1 = ref('pr1')
pr2 = ref('pr2')
pr3 = ref('pr3')

! predicted
call predicted_factor_attribution(a, w, b, f, assets, factors, idio_variances=idio_var, &
   factor_families=families, factor_mu=fmu, idio_mu=imu)
call check_attr('p1', a)
call check('p1_sum_vol', [sum(a%factors%vol_contrib)], expected=[a%systematic%vol_contrib])
tab = summary_frame(a)
call check_true('p1_summary_shape', all(shape(tab%values) == [3, 3]))
call check('p1_summary_vol', tab%values(:, 1), expected=[a%systematic%vol_contrib, &
   a%idio%vol_contrib, a%total%vol_contrib])
tab = factors_frame(a)
call check_true('p1_factors_frame', size(tab%columns) == 7 .and. &
   abs(tab%values(1, 3)) >= abs(tab%values(nk, 3)))
tab = asset_factor_frame(a, 'mu_contrib')
call check('p1_abf_frame', [sum(tab%values)], expected=[a%systematic%mu_contrib])
tab = assets_frame(a)
call check('p1_assets_frame', [sum(tab%values(:, 2))], expected=[a%total%vol])

call predicted_factor_attribution(a, w, b, f, assets, factors, idio_covariance=d2, &
   annualization_factor=12.0_dp)
call check_attr('p2', a)
call check_true('p2_no_families', .not. allocated(a%families))

wn = ref('wn')
bn = b
bn(3, 2) = nan()
iv = idio_var
iv(5) = nan()
call predicted_factor_attribution(a, wn, bn, f, assets, factors, idio_variances=iv, &
   factor_mu=fmu)
call check_attr('p3', a)

! realized
call realized_factor_attribution(a, assets, factors, fr, pr1, eps, exposures=b, weights=w, &
   factor_families=families_nocur)
call check_attr('r1', a, families_nocur)
call check('r1_identity', [a%systematic%vol_contrib + a%idio%vol_contrib + &
   a%unattributed%vol_contrib], expected=[a%total%vol])
tab = summary_frame(a)
call check_true('r1_summary_rows', size(tab%index) == 4 .and. size(tab%columns) == 3)

call realized_factor_attribution(a, assets, factors, fr, pr2, eps, exposures=b, &
   weights_2d=w2, factor_families=families, regression_weights=q, idio_variances=s2, &
   compute_uncertainty=.true., annualization_factor=12.0_dp)
call check_attr('r2', a, families)
tab = summary_frame(a)
call check_true('r2_summary_unc', size(tab%columns) == 4)

b3n = b3
b3n(6:9, 4, :) = nan()
epsn = eps
epsn(21:23, 2) = nan()
s2n = s2
s2n(1:4, 1) = nan()
call realized_factor_attribution(a, assets, factors, fr, pr3, epsn, exposures_3d=b3n, &
   weights_2d=w2, factor_families=families, regression_weights=q, idio_variances=s2n, &
   compute_uncertainty=.true.)
call check_attr('r3', a, families)

call realized_factor_attribution(a, assets, factors, fr, pr1, epsn, exposures=b, weights=w, &
   factor_families=families_nocur, regression_weights=q, idio_variances=s2, &
   compute_uncertainty=.true.)
call check_attr('r4', a, families_nocur)

ratios = ref_matrix('ratios', 1)
basis = make_family_constraint_basis([0, 0, 1, 1, 0], [3], ratios)
call realized_factor_attribution(a, assets, factors, fr, pr3, eps, exposures_3d=b3, &
   weights=w, factor_families=families, regression_weights=q, idio_variances=s2, &
   family_basis=basis, compute_uncertainty=.true.)
call check_attr('r5', a, families)

! errors
call realized_factor_attribution(a, assets, factors, fr, pr1, eps, exposures=b, weights=w, &
   compute_uncertainty=.true., stat=stat)
call check_true('err_uncertainty', stat /= 0)
call realized_factor_attribution(a, assets(1:3), factors, fr, pr1, eps, exposures=b, &
   weights=w, stat=stat)
call check_true('err_asset_names', stat /= 0)

! rolling
call rolling_realized_factor_attribution(ra, obs, assets, factors, fr, pr3, epsn, &
   exposures_3d=b3n, weights_2d=w2, window_size=15, step=6, factor_families=families, &
   regression_weights=q, idio_variances=s2n, compute_uncertainty=.true., &
   compute_asset_factor_contribs=.true.)
call check('roll_n', [real(size(ra%windows), dp)])
pos = ref('roll_obs_pos')
call check_true('roll_obs', all(ra%observations == obs(nint(pos))))
do i = 1, size(ra%windows)
   call check_attr('w'//achar(iachar('0') + i - 1), ra%windows(i), families)
end do
call rolling_realized_factor_attribution(ra, obs, assets, factors, fr, pr3, epsn, &
   exposures_3d=b3n, weights_2d=w2, window_size=50, stat=stat)
call check_true('err_window', stat /= 0)

call finish_tests('test_attribution')

contains

function ref_3d(name, n1, n2, n3) result(x)
character(len=*), intent(in) :: name
integer, intent(in) :: n1, n2, n3
real(kind=dp), allocatable :: x(:, :, :)
x = reshape(ref(name), [n1, n2, n3], order=[3, 2, 1])
end function ref_3d

subroutine check_component(tag, c)
character(len=*), intent(in) :: tag
type(attribution_component), intent(in) :: c
real(kind=dp) :: unc
unc = nan()
if (c%has_uncertainty) unc = c%mu_uncertainty
call check(tag, [c%vol_contrib, c%pct_total_variance, c%mu_contrib, c%vol, c%corr_with_ptf, &
   unc], atol=1.0e-12_dp)
end subroutine check_component

subroutine check_opt(name, v, present_)
character(len=*), intent(in) :: name
real(kind=dp), intent(in), allocatable :: v(:)
logical, intent(in) :: present_
if (present_) then
   call check_true(name//'_allocated', allocated(v))
   if (allocated(v)) call check(name, v, atol=1.0e-12_dp)
else
   call check_true(name//'_absent', .not. allocated(v))
end if
end subroutine check_opt

subroutine check_attr(tag, at, fams)
character(len=*), intent(in) :: tag
type(attribution), intent(in) :: at
character(len=*), intent(in), optional :: fams(:)
character(len=label_len), allocatable :: u(:)
real(kind=dp), allocatable :: order(:)
call check_component(tag//'_sys', at%systematic)
call check_component(tag//'_idio', at%idio)
call check_component(tag//'_total', at%total)
call check_true(tag//'_has_unattr', at%has_unattributed .eqv. has_ref(tag//'_unattr'))
if (at%has_unattributed) call check_component(tag//'_unattr', at%unattributed)
associate (fb => at%factors)
   call check(tag//'_f_exposure', fb%exposure, atol=1.0e-12_dp)
   call check_opt(tag//'_f_exposure_std', fb%exposure_std, has_ref(tag//'_f_exposure_std'))
   call check(tag//'_f_vol', fb%vol, atol=1.0e-12_dp)
   call check(tag//'_f_mu', fb%mu, atol=1.0e-12_dp)
   call check(tag//'_f_corr', fb%corr_with_ptf, atol=1.0e-12_dp)
   call check(tag//'_f_vol_contrib', fb%vol_contrib, atol=1.0e-12_dp)
   call check(tag//'_f_pct', fb%pct_total_variance, atol=1.0e-12_dp)
   call check(tag//'_f_mu_contrib', fb%mu_contrib, atol=1.0e-12_dp)
   call check_opt(tag//'_f_unc', fb%mu_contrib_uncertainty, has_ref(tag//'_f_unc'))
end associate
call check_true(tag//'_has_families', allocated(at%families) .eqv. has_ref(tag//'_fam_order'))
if (allocated(at%families) .and. present(fams)) then
   associate (fm => at%families)
      u = sorted_unique(fams)
      order = ref(tag//'_fam_order')
      ! skfolio's rolling attribution keeps the family names of the first window for all
      ! windows, although each window's values are sorted by its own variance shares
      if (tag(1:1) /= 'w' .or. tag == 'w0') &
         call check_true(tag//'_fam_names', all(fm%names == u(nint(order))))
      call check(tag//'_fam_exposure', fm%exposure, atol=1.0e-12_dp)
      call check_opt(tag//'_fam_exposure_std', fm%exposure_std, &
         has_ref(tag//'_fam_exposure_std'))
      call check(tag//'_fam_vol_contrib', fm%vol_contrib, atol=1.0e-12_dp)
      call check(tag//'_fam_pct', fm%pct_total_variance, atol=1.0e-12_dp)
      call check(tag//'_fam_mu_contrib', fm%mu_contrib, atol=1.0e-12_dp)
      call check_opt(tag//'_fam_unc', fm%mu_contrib_uncertainty, has_ref(tag//'_fam_unc'))
   end associate
end if
call check_true(tag//'_has_assets', allocated(at%assets) .eqv. has_ref(tag//'_a_weight'))
if (allocated(at%assets)) then
   associate (s => at%assets)
      call check(tag//'_a_weight', s%weight, atol=1.0e-12_dp)
      call check(tag//'_a_vol', s%vol, atol=1.0e-12_dp)
      call check(tag//'_a_mu', s%mu, atol=1.0e-12_dp)
      call check(tag//'_a_corr_with_ptf', s%corr_with_ptf, atol=1.0e-12_dp)
      call check(tag//'_a_systematic_vol_contrib', s%systematic_vol_contrib, atol=1.0e-12_dp)
      call check(tag//'_a_idio_vol_contrib', s%idio_vol_contrib, atol=1.0e-12_dp)
      call check(tag//'_a_vol_contrib', s%vol_contrib, atol=1.0e-12_dp)
      call check(tag//'_a_pct_total_variance', s%pct_total_variance, atol=1.0e-12_dp)
      call check(tag//'_a_systematic_mu_contrib', s%systematic_mu_contrib, atol=1.0e-12_dp)
      call check(tag//'_a_idio_mu_contrib', s%idio_mu_contrib, atol=1.0e-12_dp)
      call check(tag//'_a_mu_contrib', s%mu_contrib, atol=1.0e-12_dp)
      call check_opt(tag//'_a_weight_std', s%weight_std, has_ref(tag//'_a_weight_std'))
   end associate
end if
call check_true(tag//'_has_abf', allocated(at%asset_by_factor_contrib) .eqv. &
   has_ref(tag//'_abf_vol'))
if (allocated(at%asset_by_factor_contrib)) then
   call check(tag//'_abf_vol', reshape(transpose(at%asset_by_factor_contrib%vol_contrib), &
      [na*nk]), atol=1.0e-12_dp)
   call check(tag//'_abf_mu', reshape(transpose(at%asset_by_factor_contrib%mu_contrib), &
      [na*nk]), atol=1.0e-12_dp)
end if
end subroutine check_attr

function sorted_unique(x) result(u)
character(len=*), intent(in) :: x(:)
character(len=label_len), allocatable :: u(:)
character(len=label_len) :: t
integer :: i, j
allocate (u(0))
do i = 1, size(x)
   if (.not. any(u == x(i))) u = [u, [character(len=label_len) :: x(i)]]
end do
do i = 1, size(u)
   do j = i + 1, size(u)
      if (u(j) < u(i)) then
         t = u(i)
         u(i) = u(j)
         u(j) = t
      end if
   end do
end do
end function sorted_unique

end program test_attribution
