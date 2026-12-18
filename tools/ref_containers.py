"""Reference values for test/test_containers.f90: AssetPanel, Graph, GraphSeries, concat and
dependency_exposure (skfolio.containers, skfolio.portfolio._utils).

Labels (observations 2024-01-01.., assets AAA..DDD, levels, nodes) are fixed in both files; the
numeric inputs are written to the reference file. AssetPanel.info() is written to
test/reference_containers_info.txt.
"""
import os

import numpy as np

from ref_common import ROOT, Ref
from skfolio.containers import (
    MISSING_CATEGORY_CODE,
    AssetPanel,
    Field2D,
    Field3D,
    FieldCategorical,
    Graph,
    GraphSeries,
    InactivePolicy,
    concat,
)
from skfolio.portfolio._utils import dependency_exposure

r = Ref("reference_containers.txt")
rng = np.random.default_rng(7)
T, N = 12, 4
obs = np.array([f"2024-01-{i + 1:02d}" for i in range(T)], dtype="datetime64[D]")
assets = ["AAA", "BBB", "CCC", "DDD"]

active = np.ones((T, N), dtype=bool)
active[:3, 3] = False
active[-2:, 2] = False
estimation = active.copy()
estimation[5, 0] = False
estimation[6, 1] = False

price = rng.normal(100, 5, (T, N))
price[~active] = np.nan
price[4:7, 1] = np.nan          # gap inside the active universe
price[0:2, 0] = np.nan          # leading NaN of AAA
price[3:5, 3] = np.nan          # leading NaN of DDD after it becomes active
volume = rng.uniform(1, 10, (T, N))
volume[~active] = 0.0
sector = rng.integers(0, 3, (T, N)).astype(np.int64)
sector[~active] = MISSING_CATEGORY_CODE
sector[8, 0] = MISSING_CATEGORY_CODE
expo = rng.normal(0, 1, (T, N, 3))
expo[~active] = np.nan
expo[7, 1, 2] = np.nan

r.put("active", active.astype(float))
r.put("estimation", estimation.astype(float))
r.put("price", price)
r.put("volume", volume)
r.put("sector", sector)
r.put("expo", expo)


def make_panel():
    return AssetPanel(
        fields={
            "price": Field2D(price.copy()),
            "volume": Field2D(volume.copy(), inactive_policy=InactivePolicy.ZERO),
            "sector": FieldCategorical(sector.copy(), levels=["Tech", "Energy", "Health"]),
            "expo": Field3D(expo.copy(), third_axis_name="factor",
                            third_axis_labels=["mom", "val", "size"],
                            third_axis_groups=["style", "style", "size"]),
        },
        observations=obs,
        asset_names=assets,
        active_mask=active.copy(),
        estimation_mask=estimation.copy(),
    )


panel = make_panel()
d = panel.describe()
r.put("describe", d[["missing_pct", "missing_pct_active"]].to_numpy())
db = panel.describe(by="sector")
r.put("describe_by", db[["n_entries", "missing_pct"]].to_numpy())
with open(os.path.join(ROOT, "test", "reference_containers_info.txt"), "w") as f:
    f.write(panel.info())

# fills
p = make_panel()
p.ffill("price")
r.put("ffill", p["price"])
p = make_panel()
p.bfill("price", limit=1)
r.put("bfill1", p["price"])
p = make_panel()
p.ffill(["price"], limit=1)
r.put("ffill1", p["price"])

# align active mask
p = make_panel()
n_removed = p.align_active_mask_to("price")
r.put("align_n", [n_removed])
r.put("align_active", p.active_mask.astype(float))
r.put("align_estimation", p.estimation_mask.astype(float))
r.put("align_volume", p["volume"])
r.put("align_sector", p["sector"])
r.put("align_expo", p["expo"])

# edit masks
p = make_panel()
with p.edit_masks():
    p.active_mask[10, 0] = False
    p.estimation_mask[11, 1] = False
r.put("edit_price", p["price"])
r.put("edit_volume", p["volume"])
r.put("edit_sector", p["sector"])
r.put("edit_estimation", p.estimation_mask.astype(float))

# selections
s = panel.sel(observations=slice("2024-01-03", "2024-01-07"), assets=["CCC", "AAA"])
r.put("sel_price", s["price"])
r.put("sel_active", s.active_mask.astype(float))
s = panel.isel(observations=[1, 4, -1], assets=[0, 2])
r.put("isel_volume", s["volume"])
s = panel.drop(observations=np.array(["2024-01-02"], dtype="datetime64[D]"), assets=["BBB"])
r.put("drop_price", s["price"])
r.put("sel3d_labels", panel.sel_3d("expo", labels=["size", "mom"]))
r.put("sel3d_groups", panel.sel_3d("expo", groups="style"))

# concat
parts = [panel[:5].to_panel(), panel[5:9], panel[9:]]
c = concat(parts)
r.put("concat_equal", [float(np.array_equal(c["price"], price, equal_nan=True))])

# long format
df = panel.to_dataframe(fields=["price", "volume", "sector"], output_format="long",
                        decode_categoricals=False)
r.put("long_values", df[["price", "volume", "sector"]].to_numpy())
r.put("long_estimation", df["estimation_mask"].to_numpy().astype(float))

# graphs
nodes = ["AAA", "BBB", "CCC", "DDD", "X", "Y"]
adj = np.zeros((6, 6))
adj[0, 4] = 0.5   # AAA -> X
adj[1, 4] = 1.0   # BBB -> X
adj[4, 5] = 2.0   # X -> Y
adj[2, 0] = 0.3   # CCC -> AAA
adj[5, 3] = 1.0   # Y -> DDD
r.put("adj", adj)
g = Graph(adj, nodes=nodes)
w = np.array([0.4, 0.3, 0.2, 0.1])
r.put("gw", w)
r.put("g_n_edges", [np.count_nonzero(adj)])
e = dependency_exposure(g, asset_names=assets, weights=w)
r.put("dep", e.to_numpy())
e = dependency_exposure(g, asset_names=assets, weights=w, max_hops=2, nodes=["Y", "X", "AAA"])
r.put("dep_hops", e.to_numpy())

g2 = Graph.from_edges([("AAA", "BBB", 1.0), ("BBB", "CCC", 1.0), ("DDD", "X", 1.0)],
                      nodes=["AAA", "BBB", "CCC", "DDD", "X"])
r.put("g2_adj", g2.adjacency.toarray())
W2 = np.tile(w, (5, 1)) + rng.uniform(-0.05, 0.05, (5, 4))
W2[3] = np.nan
r.put("W2", W2)
series = GraphSeries([g, None, g2, g, g2],
                     observations=np.array(["2024-01-01", "2024-01-02", "2024-01-03",
                                            "2024-01-04", "2024-01-05"]))
e = dependency_exposure(series, asset_names=assets, weights=W2)
r.put("dep_series", np.nan_to_num(e.to_numpy(), nan=-999.0))
r.put("dep_series_shape", [len(e)])
e = dependency_exposure(series[2:], asset_names=assets, weights=W2[2:], nodes=["X", "CCC"])
r.put("dep_series_nodes", np.nan_to_num(e.to_numpy(), nan=-999.0))
cs = concat([series[:2], series[3:]])
r.put("concat_series_missing", cs.missing_mask.astype(float))

r.save()
