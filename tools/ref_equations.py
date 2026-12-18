"""Reference values for test/test_equations.f90: skfolio.utils.equations.

For each case "name", writes name_le (left equality, row by row), name_re, name_li, name_ri
and name_shape (n_eq, n_ineq). Error cases write err_<name> with a code
(21 EquationToMatrixError, 22 GroupNotFoundError, 23 FactorNotFoundError,
24 DuplicateGroupsError, 1 ValueError) and print the message (to check the Fortran messages).
"""
import warnings

import numpy as np

from ref_common import Ref
from skfolio.exceptions import (
    DuplicateGroupsError,
    EquationToMatrixError,
    FactorNotFoundError,
    GroupNotFoundError,
)
from skfolio.utils.equations import (
    _matching_array,
    _matching_array_with_factors,
    _split_equation_string,
    _build_name_trie,
    equations_to_matrix,
    group_cardinalities_to_matrix,
)

warnings.filterwarnings("ignore")
r = Ref("reference_equations.txt")
CODES = {EquationToMatrixError: 21, GroupNotFoundError: 22, FactorNotFoundError: 23,
         DuplicateGroupsError: 24, ValueError: 1}

groups = np.array([
    ["SPX", "SX5E", "NKY", "TLT"],
    ["Equity", "Equity", "Equity", "Bond"],
    ["US", "Europe", "Japan", "US"],
])
equations = [
    "Equity <= 3 * Bond",
    "US >= 1.5",
    "Europe >= 0.5 * Japan",
    "Japan == 1",
    "3*SPX + 5*SX5E == 2*TLT + 3",
]


def put_case(name, res):
    le, re, li, ri = res
    r.put(name + "_shape", [le.shape[0], li.shape[0]])
    r.put(name + "_le", le)
    r.put(name + "_re", re)
    r.put(name + "_li", li)
    r.put(name + "_ri", ri)


put_case("doc", equations_to_matrix(groups, equations))
put_case("doc1", equations_to_matrix(groups, equations, sum_to_one=True))

groups2 = np.array([
    ["AAPL", "MSFT", "JPM", "ref1", "ref2", "US_Large", "Emerging Markets"],
    ["Tech", "Tech", "Fin", "Ref", "Ref", "Other", "Other"],
])
equations2 = [
    "AAPL >= 0.1*MSFT + 2*JPM",
    "ref1 >= 2.9 * ref2",
    "US_Large <= 0.2",
    "Emerging Markets <= 0.15",
    "Emerging Markets+US_Large= 2.5e-1",
    "-AAPL - - MSFT + 1_000 >= .5 - 2.*JPM",
    "Tech - 1e-2 <= Fin*2 + 3 - Ref*1.5E+1",
    "  2 * Tech   ==   Fin  ",
    "Missing <= 0.3",
    "AAPL <= Missing2",
    "Tech>=-0.1",
    "0.5 <= Other",
]
put_case("ex2", equations_to_matrix(groups2, equations2))
put_case("ex2s", equations_to_matrix(groups2, equations2, sum_to_one=True))

# factors
loading = np.array([
    [1.0, 0.2, -0.5],
    [0.3, 1.1, 0.0],
    [-0.4, 0.6, 0.9],
    [0.0, -0.2, 0.4],
])
factor_groups = np.array([["Momentum", "Value", "Size"], ["style", "style", "Size"]])
equations3 = ["Momentum <= 0.3", "style <= 0.5", "Equity + 2*Momentum >= 0.1", "Size == 0",
              "Value - Bond >= -1"]
put_case("fac", equations_to_matrix(groups, equations3, loading_matrix=loading,
                                    factor_groups=factor_groups))
r.put("fac_matching_style", _matching_array_with_factors(groups, "style", False, loading,
                                                          factor_groups))
r.put("matching_us", _matching_array(groups, "US", True))

# cardinalities
li, ri = group_cardinalities_to_matrix(groups, {"Equity": 1, "US": 3, "Nope": 2, "TLT": 1})
r.put("card_li", li)
r.put("card_ri", ri)

# tokens
toks = _split_equation_string("Emerging Markets+US_Large 2.5e-1*AAPL-1e5x <= 1.e3_/b",
                              _build_name_trie({"Emerging Markets", "US_Large", "AAPL"}))
print("tokens:", toks)

# errors
err_cases = {
    "lt": (groups, ["SPX < 1"], {}),
    "nocmp": (groups, ["SPX + 1"], {}),
    "twocmp": (groups, ["SPX <= 1 <= 2"], {}),
    "none": (groups, ["SPX <= "], {}),
    "numnum": (groups, ["2*3 <= SPX"], {}),
    "twoterms": (groups, ["SPX SX5E <= 1"], {}),
    "missing": (groups, ["Equity <= Missing"], {"raise_if_group_missing": True}),
    "grpgrp": (groups, ["SPX*TLT <= 1"], {"raise_if_group_missing": True}),
    "trailmul": (groups, ["SPX* <= 1"], {}),
    "dup": (np.array([["A", "B"], ["C", "A"]]), ["A <= 1"], {}),
    "facdup": (groups, ["SPX <= 1"], {"loading_matrix": loading,
                                      "factor_groups": [["M", "M", "S"]]}),
    "facfam": (groups, ["SPX <= 1"], {"loading_matrix": loading,
                                      "factor_groups": [["M", "V", "S"], ["M", "M", "S"]]}),
    "faccol": (groups, ["SPX <= 1"], {"loading_matrix": loading,
                                      "factor_groups": [["US", "V", "S"]]}),
    "facnoload": (groups, ["SPX <= 1"], {"factor_groups": [["M", "V", "S"]]}),
    "facncol": (groups, ["SPX <= 1"], {"loading_matrix": loading[:, :2],
                                       "factor_groups": [["M", "V", "S"]]}),
    "loadrows": (groups, ["SPX <= 1"], {"loading_matrix": loading[:3]}),
}
for name, (g, eqs, kw) in err_cases.items():
    try:
        equations_to_matrix(g, eqs, **kw)
        code = 0
        print(name, "no error")
    except Exception as e:  # noqa: BLE001
        code = CODES[type(e)]
        print(f"{name}: {type(e).__name__}: {e}")
    r.put("err_" + name, [code])
r.save()
