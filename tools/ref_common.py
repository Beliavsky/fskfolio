"""Helpers shared by the scripts that write the reference values used by the Fortran tests.

Each reference file has one line per entry: "name n v1 ... vn" (matrices row by row).
Run the scripts from the package root with a Python that has skfolio installed, e.g.
    .venv/Scripts/python tools/make_reference.py
"""
import os
import warnings

import numpy as np

warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


class Ref:
    def __init__(self, name):
        self.path = os.path.join(ROOT, "test", name)
        self.lines = []

    def put(self, name, x):
        a = np.atleast_1d(np.asarray(x, dtype=float)).ravel()
        self.lines.append(name + " " + str(a.size) + " " + " ".join(repr(float(v)) for v in a))

    def save(self):
        with open(self.path, "w") as f:
            f.write("\n".join(self.lines) + "\n")
        print(f"wrote {len(self.lines)} entries to {self.path}")


def sp500_returns(start=None, n_assets=None):
    """S&P 500 dataset returns, optionally from a start date and for the first assets."""
    from skfolio.datasets import load_sp500_dataset
    from skfolio.preprocessing import prices_to_returns

    prices = load_sp500_dataset()
    if start is not None:
        prices = prices.loc[start:]
    if n_assets is not None:
        prices = prices.iloc[:, :n_assets]
    return prices_to_returns(prices)
