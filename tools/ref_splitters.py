"""Reference values for test/test_splitters.f90: WalkForward, CombinatorialPurgedCV,
optimal_folds_number and MultipleRandomizedCV (skfolio.model_selection).

Splits are written flat (0-based as in skfolio): n_splits, then for each split
len(train), train..., len(test), test... (and len(assets), assets... for MultipleRandomizedCV;
for CombinatorialPurgedCV n_test_folds blocks of len(test), test...).
Errors are written as err_<name> 1 (and the message is printed).
"""
import datetime as dt

import numpy as np
import pandas as pd

from ref_common import Ref, sp500_returns
from skfolio.model_selection import (
    CombinatorialPurgedCV,
    MultipleRandomizedCV,
    WalkForward,
    optimal_folds_number,
)

r = Ref("reference_splitters.txt")


def flat(splits):
    out = []
    n = 0
    for sp in splits:
        n += 1
        for part in sp:
            if isinstance(part, list):
                for t in part:
                    out += [len(t)] + list(t)
            else:
                out += [len(part)] + list(part)
    return [n] + out


# --- WalkForward by observation count
X = np.zeros((23, 2))
obs_cases = {
    "wf1": dict(test_size=1, train_size=2),
    "wf2": dict(test_size=1, train_size=2, purged_size=1),
    "wf3": dict(test_size=4, train_size=5),
    "wf4": dict(test_size=4, train_size=5, reduce_test=True),
    "wf5": dict(test_size=4, train_size=5, expand_train=True, reduce_test=True),
    "wf6": dict(test_size=3, train_size=7, purged_size=2, expand_train=True),
    "wf7": dict(test_size=30, train_size=3, reduce_test=True),
}
for name, kw in obs_cases.items():
    cv = WalkForward(**kw)
    r.put(name, flat(cv.split(X)))
    r.put(name + "_n", cv.get_n_splits(X))

# --- WalkForward by calendar
R = sp500_returns()
X = R["2021":"2022"]
r.put("cal_n_obs", len(X))
Xl = R["2019":"2022"]
r.put("cal_long_n_obs", len(Xl))
cal_cases = {
    "c_wom": (X, dict(test_size=3, train_size=12, freq="WOM-3FRI")),
    "c_ms": (X, dict(test_size=1, train_size=6, freq="MS")),
    "c_qs_off": (X, dict(test_size=1, train_size=pd.DateOffset(months=2), freq="QS")),
    "c_wom_week": (X, dict(test_size=1, train_size=pd.offsets.Week(6), freq="WOM-3FRI")),
    "c_6me": (X, dict(test_size=1, train_size=2, freq="6ME")),
    "c_ms_shift": (X, dict(test_size=2, train_size=6, freq="MS",
                           freq_offset=dt.timedelta(days=1))),
    "c_w_prev": (X, dict(test_size=4, train_size=8, freq="W", previous=True)),
    "c_wwed": (X, dict(test_size=2, train_size=dt.timedelta(days=30), freq="W-WED",
                       purged_size=2)),
    "c_bme_red": (X, dict(test_size=5, train_size=3, freq="BME", reduce_test=True)),
    "c_lwom": (X, dict(test_size=1, train_size=4, freq="LWOM-FRI", expand_train=True)),
    "c_qe_nov": (Xl, dict(test_size=1, train_size=3, freq="QE-NOV", reduce_test=True)),
    "c_10d": (X, dict(test_size=2, train_size=5, freq="10D", purged_size=1)),
    "c_3b": (X, dict(test_size=4, train_size=20, freq="3B")),
    "c_ys": (Xl, dict(test_size=1, train_size=1, freq="YS", reduce_test=True)),
    "c_bms_prev_off": (X, dict(test_size=1, train_size=3, freq="BMS", previous=True,
                               freq_offset=pd.DateOffset(days=-3))),
    "c_ms_mshift": (X, dict(test_size=1, train_size=2, freq="MS", previous=True,
                            freq_offset=pd.DateOffset(months=1))),
    "c_me_off5": (X, dict(test_size=2, train_size=pd.DateOffset(years=1), freq="ME",
                          freq_offset=dt.timedelta(days=5), reduce_test=True)),
}
for name, (data, kw) in cal_cases.items():
    cv = WalkForward(**kw)
    r.put(name, flat(cv.split(data)))
    r.put(name + "_n", cv.get_n_splits(data))


def put_err(name, fn):
    try:
        fn()
        print(name, "no error")
        r.put("err_" + name, [0])
    except Exception as e:  # noqa: BLE001
        print(f"{name}: {type(e).__name__}: {e}")
        r.put("err_" + name, [1])


Xs = np.zeros((10, 2))
put_err("wf_total", lambda: list(WalkForward(test_size=1, train_size=8, purged_size=2).split(Xs)))
put_err("wf_test0", lambda: list(WalkForward(test_size=0, train_size=2).split(Xs)))
put_err("wf_purged", lambda: list(WalkForward(test_size=1, train_size=2, purged_size=-1).split(Xs)))
put_err("wf_off_nofreq", lambda: list(WalkForward(test_size=1,
                                                  train_size=pd.DateOffset(months=2)).split(Xs)))
put_err("wf_empty_train", lambda: list(WalkForward(test_size=1, train_size=1, freq="MS",
                                                   purged_size=30).split(X)))

# --- CombinatorialPurgedCV
X = np.zeros((47, 2))
comb_cases = {
    "cp1": dict(n_folds=3, n_test_folds=2),
    "cp2": dict(n_folds=5, n_test_folds=2, purged_size=1, embargo_size=2),
    "cp3": dict(n_folds=6, n_test_folds=3, purged_size=2),
    "cp4": dict(n_folds=4, n_test_folds=3, embargo_size=3),
}
for name, kw in comb_cases.items():
    cv = CombinatorialPurgedCV(**kw)
    r.put(name, flat(cv.split(X)))
    r.put(name + "_itt", cv.index_train_test_)
    r.put(name + "_tsi", cv.test_set_index)
    r.put(name + "_bin", cv.binary_train_test_sets)
    r.put(name + "_paths", cv.recombined_paths)
    r.put(name + "_pid", cv.get_path_ids())
    r.put(name + "_summary", cv.summary(X).values)
put_err("cp_folds", lambda: CombinatorialPurgedCV(n_folds=2, n_test_folds=1))
put_err("cp_many", lambda: CombinatorialPurgedCV(n_folds=30, n_test_folds=10))
put_err("cp_purge", lambda: list(CombinatorialPurgedCV(n_folds=10, n_test_folds=2,
                                                       purged_size=2).split(np.zeros((30, 1)))))
ofn = []
for args in [(100, 50, 5), (1000, 600, 20), (252, 200, 3), (500, 100, 100), (2000, 1500, 10)]:
    ofn += list(optimal_folds_number(*args))
ofn += list(optimal_folds_number(800, 300, 15, weight_train_size=2.0, weight_n_test_paths=0.5))
r.put("ofn", ofn)

# --- MultipleRandomizedCV
X = np.zeros((40, 7))
mr_cases = {
    "mr1": (X, dict(walk_forward=WalkForward(test_size=3, train_size=10), n_subsamples=5,
                    asset_subset_size=3, random_state=0)),
    "mr2": (X, dict(walk_forward=WalkForward(test_size=2, train_size=5, purged_size=1),
                    n_subsamples=4, asset_subset_size=4, window_size=15, random_state=42)),
    "mr3": (np.zeros((30, 40)), dict(walk_forward=WalkForward(test_size=5, train_size=10),
                                     n_subsamples=3, asset_subset_size=20, window_size=20,
                                     random_state=7)),
    "mr4": (R["2021":"2022"], dict(walk_forward=WalkForward(test_size=3, train_size=12,
                                                            freq="WOM-3FRI"),
                                   n_subsamples=2, asset_subset_size=3, random_state=0)),
    "mr5": (np.zeros((12, 30)), dict(walk_forward=WalkForward(test_size=1, train_size=2),
                                     n_subsamples=30, asset_subset_size=29, random_state=3)),
}
for name, (data, kw) in mr_cases.items():
    cv = MultipleRandomizedCV(**kw)
    nb = cv.get_n_splits(data)
    r.put(name, flat(cv.split(data)))
    r.put(name + "_n", nb)
    r.put(name + "_pid", cv.get_path_ids())
r.save()
