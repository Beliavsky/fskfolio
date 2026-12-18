!> fskfolio: portfolio optimization and risk management in modern Fortran, a translation of
!> skfolio (https://github.com/skfolio/skfolio). Using this module gives access to the whole
!> public API; the individual skf_* modules can also be used directly.
module fskfolio
use skf_kinds
use skf_io
use skf_datasets
use skf_preprocessing
use skf_measures
use skf_portfolio
use skf_population
use skf_prior_base
use skf_optimization_base
use skf_pre_selection
use skf_cs_transformers
use skf_cs_linear_model
use skf_metrics
implicit none
public
end module fskfolio
