!> Tests of the prior estimators against skfolio (tools/ref_priors.py): BlackLitterman,
!> EntropyPooling, OpinionPooling, TimeSeriesFactorModel, FactorModel, CovarianceSqrt and
!> FamilyConstraintBasis.
program test_priors
use skf_kinds, only: dp, nan
use skf_io, only: frame
use skf_datasets, only: load_sp500_dataset, load_factors_dataset
use skf_preprocessing, only: prices_to_returns
use skf_black_litterman, only: black_litterman
use skf_entropy_pooling, only: entropy_pooling, ep_solver_clarabel
use skf_opinion_pooling, only: opinion_pooling
use skf_time_series_factor_model, only: time_series_factor_model, loading_matrix_regression, &
   regressor_linear
use skf_factor_model, only: factor_model
use skf_covariance_sqrt, only: covariance_sqrt
use skf_family_constraint_basis, only: family_constraint_basis, compute_family_constraint_basis
use skf_attribution, only: attribution
use skf_test_utils, only: load_reference, ref, check, check_true, finish_tests
implicit none
type(frame) :: prices, ret, fprices, fret
real(kind=dp), allocatable :: x(:, :), x2(:, :), f(:, :)
character(len=8), allocatable :: names(:)
integer :: i0, n
call load_reference('test/reference_priors.txt')
call load_sp500_dataset(prices)
i0 = findloc(prices%index >= '2018-01-01', .true., dim=1)
block
   type(frame) :: p2
   p2 = prices
   p2%index = prices%index(i0:)
   p2%values = prices%values(i0:, :)
   call prices_to_returns(p2, ret)
end block
x = ret%values
allocate (names(size(ret%columns)))
names = ret%columns
call load_factors_dataset(fprices)
call prices_to_returns(prices, ret, y=fprices, y_returns=fret)
n = size(ret%values, 1)
x2 = ret%values(n - 599:, :)
f = fret%values(n - 599:, :)
call test_black_litterman()
call test_entropy_pooling()
call test_opinion_pooling()
call test_tsfm()
call test_family_basis()
call finish_tests('test_priors')

contains

function flat(a) result(v)
real(kind=dp), intent(in) :: a(:, :)
real(kind=dp), allocatable :: v(:)
v = reshape(transpose(a), [size(a)])
end function flat

!> numpy C-order array (d1, d2, d3) from the reference values
function ref3(name, d1, d2, d3) result(a)
character(len=*), intent(in) :: name
integer, intent(in) :: d1, d2, d3
real(kind=dp), allocatable :: a(:, :, :)
a = reshape(ref(name), [d1, d2, d3], order=[3, 2, 1])
end function ref3

function ref2(name, d1, d2) result(a)
character(len=*), intent(in) :: name
integer, intent(in) :: d1, d2
real(kind=dp), allocatable :: a(:, :)
a = reshape(ref(name), [d1, d2], order=[2, 1])
end function ref2

function flat3(a) result(v)
real(kind=dp), intent(in) :: a(:, :, :)
real(kind=dp), allocatable :: v(:)
integer :: i, j, k, m
allocate (v(size(a)))
m = 0
do i = 1, size(a, 1)
   do j = 1, size(a, 2)
      do k = 1, size(a, 3)
         m = m + 1
         v(m) = a(i, j, k)
      end do
   end do
end do
end function flat3

subroutine test_black_litterman()
type(black_litterman) :: bl
character(len=8), allocatable :: g(:, :)
integer :: j
bl%views = [character(len=24) :: 'AAPL - BBY == 0.0003', 'CVX - KO == 0.0004', &
   'MSFT == 0.0004']
bl%asset_names = names
call bl%fit(x)
call check('bl_mu', bl%return_distribution%mu)
call check('bl_cov', flat(bl%return_distribution%covariance))
bl = black_litterman(tau=0.1_dp, risk_free_rate=0.0001_dp)
bl%views = [character(len=24) :: 'AAPL - BBY == 0.0003', 'CVX - KO == 0.0004', &
   'MSFT == 0.0004']
bl%asset_names = names
bl%view_confidences = [0.5_dp, 0.2_dp, 1.0_dp]
call bl%fit(x)
call check('bl2_mu', bl%return_distribution%mu)
call check('bl2_cov', flat(bl%return_distribution%covariance))
bl = black_litterman()
bl%views = [character(len=24) :: 'Tech - Other == 0.0002']
allocate (g(1, size(names)))
do j = 1, size(names)
   g(1, j) = 'Other'
   if (any(names(j) == ['AAPL', 'AMD ', 'MSFT'])) g(1, j) = 'Tech'
end do
bl%groups = g
call bl%fit(x)
call check('bl3_mu', bl%return_distribution%mu)
call check('bl3_p', flat(bl%picking_matrix))
end subroutine test_black_litterman

subroutine ep_check(name, ep, tol)
character(len=*), intent(in) :: name
type(entropy_pooling), intent(in) :: ep
real(kind=dp), intent(in) :: tol
call check(name//'_sw', ep%return_distribution%sample_weight, atol=tol*1.0e-3_dp, rtol=tol)
call check(name//'_mu', ep%return_distribution%mu, atol=tol*1.0e-3_dp, rtol=tol)
call check(name//'_cov', flat(ep%return_distribution%covariance), atol=tol*1.0e-4_dp, rtol=tol)
call check(name//'_re', [ep%relative_entropy], atol=tol*1.0e-3_dp, rtol=tol)
call check(name//'_ens', [ep%effective_number_of_scenarios], rtol=tol)
end subroutine ep_check

subroutine test_entropy_pooling()
type(entropy_pooling) :: ep
character(len=8), allocatable :: g(:, :)
integer :: j
ep = entropy_pooling()
ep%asset_names = names
ep%mean_views = [character(len=32) :: 'AAPL == 0.0015', 'JPM >= prior(JPM) * 1.2', &
   'BAC <= 0.0005']
call ep%fit(x)
call ep_check('ep1', ep, 1.0e-5_dp)
ep = entropy_pooling()
ep%asset_names = names
ep%mean_views = [character(len=32) :: 'AAPL == 0.0015']
ep%variance_views = [character(len=32) :: 'AAPL == prior(AAPL) * 1.5', 'KO <= 0.0002']
call ep%fit(x)
call ep_check('ep2', ep, 1.0e-5_dp)
ep = entropy_pooling()
ep%asset_names = names
ep%correlation_views = [character(len=40) :: '(AAPL, MSFT) == 0.5', &
   '(JPM, BAC) <= 0.8 * prior(JPM, BAC)']
ep%skew_views = [character(len=32) :: 'XOM == -0.5']
ep%kurtosis_views = [character(len=32) :: 'PG >= 12']
call ep%fit(x)
call ep_check('ep3', ep, 1.0e-5_dp)
ep = entropy_pooling()
ep%asset_names = names
ep%value_at_risk_views = [character(len=32) :: 'AMD == 0.04', 'BAC >= 0.035']
call ep%fit(x)
call ep_check('ep4', ep, 1.0e-5_dp)
ep = entropy_pooling()
ep%asset_names = names
ep%cvar_views = [character(len=32) :: 'GE == 0.06']
call ep%fit(x)
call ep_check('ep5', ep, 1.0e-4_dp)
ep = entropy_pooling()
ep%asset_names = names
ep%cvar_views = [character(len=32) :: 'GE == 0.06', 'AMD == 0.07']
call ep%fit(x)
call ep_check('ep6', ep, 1.0e-3_dp)
ep = entropy_pooling()
allocate (g(1, size(names)))
do j = 1, size(names)
   g(1, j) = 'Other'
   if (any(names(j) == ['AAPL', 'AMD ', 'MSFT'])) g(1, j) = 'Tech'
end do
ep%groups = g
ep%mean_views = [character(len=32) :: 'Tech == 0.003', 'Other >= 0.0005']
call ep%fit(x)
call ep_check('ep7', ep, 1.0e-5_dp)
ep = entropy_pooling(solver=ep_solver_clarabel)
ep%clarabel_params%tol_gap_abs = 1.0e-11_dp
ep%clarabel_params%tol_gap_rel = 1.0e-11_dp
ep%clarabel_params%tol_feas = 1.0e-11_dp
ep%clarabel_params%max_iter = 500
ep%asset_names = names
ep%mean_views = [character(len=32) :: 'AAPL == 0.0015']
ep%variance_views = [character(len=32) :: 'KO <= 0.0002']
call ep%fit(x)
call ep_check('ep8', ep, 1.0e-5_dp)
end subroutine test_entropy_pooling

subroutine test_opinion_pooling()
type(opinion_pooling) :: op
type(entropy_pooling) :: e1, e2
character(len=3) :: nm
integer :: k
e1%asset_names = names
e1%mean_views = [character(len=32) :: 'AAPL == 0.0015']
e2%asset_names = names
e2%mean_views = [character(len=32) :: 'JPM == 0.001']
e2%variance_views = [character(len=32) :: 'KO <= 0.0002']
do k = 1, 4
   op = opinion_pooling()
   allocate (op%estimators(2))
   op%estimators(1)%name = 'e1'
   allocate (op%estimators(1)%estimator, source=e1)
   op%estimators(2)%name = 'e2'
   allocate (op%estimators(2)%estimator, source=e2)
   select case (k)
   case (2)
      op%opinion_probabilities = [0.4_dp, 0.3_dp]
   case (3)
      op%is_linear_pooling = .false.
      op%opinion_probabilities = [0.6_dp, 0.4_dp]
   case (4)
      op%divergence_penalty = 2.0_dp
      op%opinion_probabilities = [0.5_dp, 0.3_dp]
   end select
   call op%fit(x)
   write (nm, '(a,i0)') 'op', k
   call check(nm//'_sw', op%return_distribution%sample_weight, atol=1.0e-8_dp, rtol=1.0e-5_dp)
   call check(nm//'_mu', op%return_distribution%mu, atol=1.0e-8_dp, rtol=1.0e-5_dp)
   call check(nm//'_cov', flat(op%return_distribution%covariance), atol=1.0e-9_dp, &
      rtol=1.0e-5_dp)
   call check(nm//'_probs', op%fitted_opinion_probabilities, atol=1.0e-8_dp, rtol=1.0e-5_dp)
end do
end subroutine test_opinion_pooling

subroutine test_tsfm()
type(time_series_factor_model) :: ts
type(loading_matrix_regression) :: lmr
type(covariance_sqrt) :: cs
type(attribution) :: att
real(kind=dp), allocatable :: s(:, :), w(:)
call ts%fit(x2, f)
associate (rd => ts%return_distribution)
   select type (fm => rd%factor_model)
   type is (factor_model)
      call check('ts_loading', flat(fm%loading_matrix), atol=1.0e-8_dp, rtol=1.0e-6_dp)
      call check('ts_mu', rd%mu, atol=1.0e-9_dp, rtol=1.0e-6_dp)
      call check('ts_cov', flat(rd%covariance), atol=1.0e-10_dp, rtol=1.0e-6_dp)
      call check('ts_ret', flat(rd%returns(1:5, :)), atol=1.0e-9_dp, rtol=1.0e-6_dp)
      call check('ts_idio', fm%idio_covariance_diag, atol=1.0e-10_dp, rtol=1.0e-6_dp)
      cs = fm%covariance_sqrt_struct()
      call check('ts_sqrt_sys', flat(cs%components(1)%a), atol=1.0e-9_dp, rtol=1.0e-6_dp)
      call check('ts_sqrt_diag', cs%diagonal, atol=1.0e-9_dp, rtol=1.0e-6_dp)
      call check_true('ts_sqrt_cov', maxval(abs(cs%covariance() - fm%covariance())) < 1.0e-12_dp)
      call check('ts_corr', flat(fm%factor_forecast_correlation()))
      call check('ts_corr_sub', flat(fm%factor_forecast_correlation( &
         factors=[character(len=2) :: 'x3', 'x1'])))
      call fm%summary(s)
      call check('ts_summary', flat(s(:, 1:4)))
   end select
end associate
select type (lm => ts%loading_matrix_estimator)
type is (loading_matrix_regression)
   call check('ts_alphas', lm%alphas, rtol=1.0e-10_dp)
end select
ts = time_series_factor_model()
lmr%regressor = regressor_linear
allocate (ts%loading_matrix_estimator, source=lmr)
call ts%fit(x2, f)
call check('tsl_mu', ts%return_distribution%mu)
call check('tsl_cov', flat(ts%return_distribution%covariance))
select type (fm => ts%return_distribution%factor_model)
type is (factor_model)
   call check('tsl_loading', flat(fm%loading_matrix))
   allocate (w(20))
   w = 1.0_dp/20
   call fm%predicted_attribution(att, w)
   call check('tsl_attr_total_vol', [att%total%vol])
   call check('tsl_attr_sys_vol', [att%systematic%vol])
   call check('tsl_attr_factor_vol_contrib', att%factors%vol_contrib)
end select
end subroutine test_tsfm

subroutine test_family_basis()
type(family_constraint_basis) :: b, b2
real(kind=dp), allocatable :: e(:, :, :), bw(:, :), g(:, :), c(:, :), xx(:, :), e0(:, :, :)
character(len=:), allocatable :: drop(:)
character(len=8) :: fnames(6), fams(6)
fnames = [character(len=8) :: 'mkt', 's1', 'i0', 'i1', 'i2', 's2']
fams = [character(len=8) :: 'market', 'style', 'industry', 'industry', 'industry', 'style']
e = ref3('fcb_exposures', 6, 9, 6)
bw = ref2('fcb_bw', 6, 9)
call compute_family_constraint_basis([character(len=8) :: 'industry'], [character(len=8) :: ''],&
   e, bw, fnames, fams, b)
call check('fcb_ratios', flat(b%constraint_ratios))
call check('fcb_dropped', [real(b%family_constraints(1)%dropped_full_index(), dp)])
e0 = e
where (e0 /= e0) e0 = 0.0_dp
call check('fcb_red_exp', flat3(b%reduce_exposures(e0)))
call check('fcb_red_lm', flat(b%reduce_loading_matrix(e0(6, :, :))))
g = ref2('fcb_g', 6, 5)
call check('fcb_expand_ret', flat(b%expand_factor_returns(g)))
c = ref2('fcb_c', 5, 5)
call check('fcb_expand_cov', flat(b%expand_factor_covariance(c)))
call check('fcb_expand_cov_t2', flat(b%expand_factor_covariance(c, 3)))
call check('fcb_expand_mu', b%expand_factor_mu(g(1, :)))
xx = ref2('fcb_x', 6, 6)
call check('fcb_project', flat(b%project_factor_coordinates(xx)))
call check('fcb_project1', b%project_factor_coordinates(xx(1, :)))
call compute_family_constraint_basis([character(len=8) :: 'industry'], &
   [character(len=8) :: 'i1'], e, bw, fnames, fams, b2)
call check('fcb2_ratios', flat(b2%constraint_ratios))
end subroutine test_family_basis

end program test_priors
