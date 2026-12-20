"""Synthetic AssetPanel shared by ref_descriptors.py, ref_factor_exposure.py and ref_alpha.py.

The panel comes from skfolio.datasets.make_synthetic_characteristics with a fixed seed, with
assets made inactive over some periods (late listing, delisting, suspension) and a few missing
returns. put_panel writes it to a reference file ("panel_shape", "active", "estimation",
"f_<field>" for numeric fields, "c_<field>" for categorical codes, "x3_<field>" for 3D fields);
test/skf_test_panel.f90 rebuilds the same panel in Fortran.
"""
import numpy as np

from skfolio.containers import (
    MISSING_CATEGORY_CODE,
    AssetPanel,
    Field2D,
    Field3D,
    FieldCategorical,
    InactivePolicy,
)
from skfolio.datasets import make_synthetic_characteristics

FACTOR_NAMES = ["mkt", "mom", "val", "size"]
FACTOR_FAMILIES = ["market", "style", "style", "style"]


def synthetic_panel(n_assets=10, n_observations=150, seed=1, extra=False):
    """Synthetic characteristics panel; extra adds benchmark_weights, idio_returns,
    idio_variances and a 3D exposures field."""
    X = make_synthetic_characteristics(
        n_assets=n_assets, n_observations=n_observations, random_state=seed
    )
    active = X.active_mask.copy()
    active[:20, 2] = False
    active[100:, 5] = False
    active[60:70, 7] = False
    estimation = X.estimation_mask & active
    fields = {}
    for name in X.keys():
        f = X.get_field(name)
        if f.is_categorical:
            codes = f.values.copy()
            codes[~active] = MISSING_CATEGORY_CODE
            fields[name] = FieldCategorical(codes, levels=list(f.levels))
        else:
            v = np.asarray(X[name], dtype=float).copy()
            v[~active] = np.nan
            if name == "returns":
                v[30:32, 1] = np.nan
            fields[name] = Field2D(v)
    if extra:
        rng = np.random.default_rng(seed + 100)
        mc = fields["market_cap"].values
        bw = np.where(active, np.nan_to_num(mc), 0.0)
        bw = bw / bw.sum(axis=1, keepdims=True)
        fields["benchmark_weights"] = Field2D(bw, inactive_policy=InactivePolicy.ZERO)
        idio = rng.normal(0.0, 0.01, (n_observations, n_assets))
        idio[~active] = np.nan
        fields["idio_returns"] = Field2D(idio)
        iv = rng.uniform(1e-4, 4e-4, (n_observations, n_assets))
        iv[~active] = np.nan
        fields["idio_variances"] = Field2D(iv)
        expo = rng.normal(0.0, 1.0, (n_observations, n_assets, len(FACTOR_NAMES)))
        expo[:, :, 0] = 1.0
        expo[~active] = np.nan
        fields["exposures"] = Field3D(
            expo,
            third_axis_name="factor",
            third_axis_labels=FACTOR_NAMES,
            third_axis_groups=FACTOR_FAMILIES,
        )
    return AssetPanel(
        fields=fields,
        observations=X.observations,
        asset_names=X.asset_names,
        active_mask=active,
        estimation_mask=estimation,
    )


def put_panel(r, X):
    r.put("panel_shape", [X.n_observations, X.n_assets])
    r.put("active", X.active_mask.astype(float))
    r.put("estimation", X.estimation_mask.astype(float))
    for name in X.keys():
        f = X.get_field(name)
        if isinstance(f, Field3D):
            r.put("x3_" + name, f.values)
        elif f.is_categorical:
            r.put("c_" + name, f.values)
            r.put("nlevels_" + name, len(f.levels))
        else:
            r.put("f_" + name, f.values)
