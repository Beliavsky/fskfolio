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
use skf_sparse
use skf_clarabel
use skf_stats
use skf_moments_base
use skf_expected_returns
use skf_covariance
use skf_covariance_ew
use skf_covariance_glasso
use skf_covariance_regime
use skf_variance
use skf_empirical_prior
use skf_equations
use skf_bootstrap
use skf_walk_forward
use skf_combinatorial
use skf_randomized_cv
use skf_random
use skf_distribution_base
use skf_univariate
use skf_copula
use skf_vine_copula, vine_mutual_information => mutual_information
use skf_attribution
use skf_graph
use skf_asset_panel
use skf_distance
use skf_cluster
use skf_seriation
use skf_naive
use skf_hierarchical_base
use skf_hrp
use skf_herc
use skf_schur
use skf_nco
use skf_stacking
use skf_cross_validation
use skf_conic_builder
use skf_convex_base
use skf_mean_risk
use skf_risk_budgeting
use skf_maximum_diversification
use skf_distributionally_robust
use skf_benchmark_tracker
use skf_uncertainty_set
implicit none
public
end module fskfolio
