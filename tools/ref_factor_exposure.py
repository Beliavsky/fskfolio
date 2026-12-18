"""Reference values for test/test_factor_exposure.f90 (skfolio.factor_exposure) on the synthetic
panel of ref_panel.py (with benchmark weights)."""
import numpy as np

from ref_common import Ref
from ref_panel import put_panel, synthetic_panel
from skfolio.descriptor import BookToPrice, EWMomentum, LogMarketCap
from skfolio.factor_exposure import (
    DerivedFactor,
    FixedWeightedFactor,
    GlobalFactor,
    OneHotCategoricalFactors,
)
from skfolio.preprocessing import CSGaussianRankScaler, CSWinsorizer

r = Ref("reference_factor_exposure.txt")
X = synthetic_panel(extra=True)
put_panel(r, X)

r.put("global", GlobalFactor().fit_transform(X))
oh = OneHotCategoricalFactors("industry", family="industry")
r.put("one_hot", oh.fit_transform(X))

r.put("fwf_single", FixedWeightedFactor(descriptors=[("btp", BookToPrice())]).fit_transform(X))


def multi():
    return FixedWeightedFactor(
        descriptors=[
            ("mom", EWMomentum(half_life=10, skip=5)),
            ("btp", BookToPrice()),
            ("size", LogMarketCap()),
        ],
        weights=np.array([0.5, 0.3, 0.2]),
        min_coverage=0.6,
    )


r.put("fwf_multi", multi().fit_transform(X))
f = multi()
a = f.partial_fit_transform(X[:70])
b = f.partial_fit_transform(X[70:])
r.put("fwf_online", np.vstack([a, b]))

g = FixedWeightedFactor(
    descriptors=[("btp", BookToPrice()), ("size", LogMarketCap())],
    outlier_transformer="passthrough",
    scoring_transformer=CSGaussianRankScaler(min_group_size=2),
    transform_by_group="industry",
)
r.put("fwf_group", g.fit_transform(X))

size = FixedWeightedFactor(descriptors=[("size", LogMarketCap())]).fit_transform(X)
d = DerivedFactor(source="size", func=lambda a: a**2, family="style")
r.put("derived", d.fit_transform(X, source_exposure=size))
d = DerivedFactor(source="size", func=lambda a: a**2, outlier_transformer=CSWinsorizer(),
                  transform_by_group="industry")
r.put("derived_winsor", d.fit_transform(X, source_exposure=size))
r.save()
