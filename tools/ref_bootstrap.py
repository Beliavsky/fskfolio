"""Reference values for test/test_bootstrap.f90: skfolio.utils.bootstrap."""
import numpy as np

from ref_common import Ref, sp500_returns
from skfolio.utils.bootstrap import (
    _stationary_bootstrap_indices,
    optimal_block_size,
    stationary_bootstrap,
)

r = Ref("reference_bootstrap.txt")
X = sp500_returns().values
r.put("shape", X.shape)
r.put("optimal_block_size", [optimal_block_size(X[:, i]) for i in range(X.shape[1])])
Y = X[-300:, :5]
r.put("obs_small", [optimal_block_size(Y[:, i]) for i in range(Y.shape[1])])
r.put("median_small", np.median([optimal_block_size(Y[:, i]) for i in range(Y.shape[1])]))
Z = X[:60, :3]
idx = _stationary_bootstrap_indices(Z, 4, None, 42)
r.put("idx_default", idx)  # (4, 60), row by row
idx = _stationary_bootstrap_indices(Z, 3, 5.0, 7)
r.put("idx_bs5", idx)
s = stationary_bootstrap(Z, 2, block_size=3.0, seed=123)
r.put("samples_bs3", s)  # (2, 60, 3) in C order
# numpy legacy generator draws used by the splitters
rng = np.random.RandomState(2024)
r.put("rs_randint", rng.randint(0, 1000, size=20))
r.put("rs_rand", rng.rand(5))
r.put("rs_perm", rng.permutation(30))
r.put("rs_choice", np.random.RandomState(5).choice(40, size=7, replace=False))
import random

rnd = random.Random(11)
r.put("py_sample", rnd.sample(range(1000), 10))
rnd = random.Random(2**40 + 3)
r.put("py_sample_small", rnd.sample(range(15), 6))
r.save()
