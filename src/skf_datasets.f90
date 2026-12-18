!> The datasets bundled with skfolio (skfolio.datasets): daily prices of 20 S&P 500 stocks,
!> the S&P 500 index and 5 factor ETFs, stored gzip-compressed in the data folder.
!> The folder is data/ under the working directory unless the environment variable
!> FSKFOLIO_DATA names another one.
module skf_datasets
use skf_io, only: frame, read_csv
implicit none
private
public :: load_sp500_dataset, load_sp500_index, load_factors_dataset, data_home

contains

!> folder holding the data files, ending in a slash
function data_home() result(path)
character(len=:), allocatable :: path
character(len=1024) :: buf
integer :: n, st
call get_environment_variable('FSKFOLIO_DATA', buf, n, st)
if (st == 0 .and. n > 0) then
   path = buf(1:n)
else
   path = 'data'
end if
if (path(len(path):len(path)) /= '/' .and. path(len(path):len(path)) /= '\') path = path//'/'
end function data_home

!> prices of 20 assets of the S&P 500 index, 1990-01-02 to 2022-12-28 (8313 x 20)
subroutine load_sp500_dataset(f, stat)
type(frame), intent(out) :: f
integer, intent(out), optional :: stat
call read_csv(data_home()//'sp500_dataset.csv.gz', f, stat)
end subroutine load_sp500_dataset

!> prices of the S&P 500 index, 1990-01-02 to 2022-12-28 (8313 x 1)
subroutine load_sp500_index(f, stat)
type(frame), intent(out) :: f
integer, intent(out), optional :: stat
call read_csv(data_home()//'sp500_index.csv.gz', f, stat)
end subroutine load_sp500_index

!> prices of 5 factor ETFs (MTUM, QUAL, SIZE, USMV, VLUE), 2014-01-02 to 2022-12-28 (2264 x 5)
subroutine load_factors_dataset(f, stat)
type(frame), intent(out) :: f
integer, intent(out), optional :: stat
call read_csv(data_home()//'factors_dataset.csv.gz', f, stat)
end subroutine load_factors_dataset

end module skf_datasets
