"""Reference values for test/test_pre_selection.f90."""
import datetime as dt

import numpy as np

from ref_common import Ref, sp500_returns
from skfolio.measures import RiskMeasure
from skfolio.pre_selection import (DropCorrelated, DropZeroVariance, SelectComplete, SelectKExtremes,
                                   SelectNonDominated, SelectNonExpiring)

r = Ref("reference_pre_selection.txt")
X = sp500_returns(start="2019-01-01")
Xv = X.values
r.put("dc_09", DropCorrelated(threshold=0.5).fit(Xv).to_keep_)
r.put("dc_abs", DropCorrelated(threshold=0.4, absolute=True).fit(Xv).to_keep_)
Xz = Xv.copy()
Xz[:, 3] = 0.001
r.put("dzv", DropZeroVariance().fit(Xz).to_keep_)
Xn = Xv.copy()
Xn[0, 2] = np.nan
Xn[10, 5] = np.nan
Xn[-1, 7] = np.nan
r.put("sc", SelectComplete().fit(Xn).to_keep_)
r.put("sc_internal", SelectComplete(drop_assets_with_internal_nan=True).fit(Xn).to_keep_)
r.put("ske", SelectKExtremes(k=5).fit(Xv).to_keep_)
r.put("ske_low_cvar", SelectKExtremes(k=7, measure=RiskMeasure.CVAR, highest=False).fit(Xv).to_keep_)
r.put("snd", SelectNonDominated().fit(Xv).to_keep_)
r.put("snd_min", SelectNonDominated(min_n_assets=10, threshold=0.0).fit(Xv).to_keep_)
exp = {"AAPL": dt.datetime(2023, 1, 10), "AMD": dt.datetime(2023, 3, 10), "BAC": dt.datetime(2022, 12, 1)}
r.put("sne", SelectNonExpiring(expiration_dates=exp, expiration_lookahead=dt.timedelta(days=30)).fit(X).to_keep_)
r.save()
