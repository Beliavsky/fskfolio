!> Example: minimum-risk MeanRisk portfolios of the S&P 500 dataset for several risk measures,
!> with their weights and solve times.
program xmean_risk
use fskfolio
implicit none
type(frame) :: prices, x
type(mean_risk) :: model
real(kind=dp), allocatable :: r(:, :)
integer, parameter :: measures(5) = [risk_variance, risk_cvar, risk_cdar, risk_evar, &
   risk_gini_mean_difference]
integer :: k, n, nobs, j
integer(kind=8) :: t0, t1, rate
character(len=16) :: arg
call load_sp500_dataset(prices)
call prices_to_returns(prices, x)
nobs = 750
if (command_argument_count() > 0) then
   call get_command_argument(1, arg)
   read (arg, *) nobs
end if
n = size(x%values, 1)
r = x%values(n - nobs + 1:, :)
write (*, '(a,i0,a)') 'minimum-risk portfolios on the last ', nobs, ' daily returns'
do k = 1, size(measures)
   model = mean_risk(risk_measure=measures(k))
   call system_clock(t0, rate)
   call model%fit(r)
   call system_clock(t1)
   write (*, '(/,a,a,f8.3,a)') measure_label(measures(k)), ': ', real(t1 - t0)/rate, ' s'
   write (*, '(5(a6,f8.4))') (trim(x%columns(j)), model%weights(j), j=1, size(model%weights))
end do
end program xmean_risk
