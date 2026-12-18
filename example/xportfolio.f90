!> Example: load the S&P 500 dataset, build an equal-weighted portfolio, print its summary and
!> the CVaR contribution of each asset.
program xportfolio
use fskfolio
implicit none
type(frame) :: prices, x
type(portfolio) :: p
real(kind=dp), allocatable :: w(:), c(:)
integer :: n, k
call load_sp500_dataset(prices)
call prices_to_returns(prices, x)
n = size(x%values, 2)
allocate (w(n))
w = 1.0_dp/n
p = make_portfolio(x%values, w, name='equal weighted', assets=x%columns, observations=x%index)
call p%summary()
c = p%contribution(risk_cvar)
write (*, '(/,a)') 'CVaR contribution by asset:'
do k = 1, n
   write (*, '(a8,f10.5)') trim(x%columns(k)), c(k)
end do
end program xportfolio
