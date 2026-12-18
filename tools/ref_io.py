"""Reference values for test/test_io.f90: datasets and prices_to_returns."""
import numpy as np

from ref_common import Ref
from skfolio.datasets import load_factors_dataset, load_sp500_dataset
from skfolio.preprocessing import prices_to_returns

r = Ref("reference_io.txt")
prices = load_sp500_dataset()
factors = load_factors_dataset()
X = prices_to_returns(prices)
r.put("returns_shape", X.shape)
r.put("returns_first", X.iloc[0].values)
r.put("returns_last", X.iloc[-1].values)
r.put("returns_colsum", X.sum().values)
X, y = prices_to_returns(prices, factors)
r.put("joined_shape", [X.shape[0], X.shape[1], y.shape[1]])
r.put("joined_y_first", y.iloc[0].values)
r.put("joined_x_last", X.iloc[-1].values)
X = prices_to_returns(prices, log_returns=True)
r.put("log_returns_colsum", X.sum().values)
r.save()
