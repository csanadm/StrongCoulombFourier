#!/usr/bin/env python3
"""Fit the synthetic p-Lambda data with the Python bindings and iminuit.

    pip install .            # builds the strongcoulomb module (needs pybind11)
    pip install iminuit
    python3 examples/fit_iminuit.py [data/example_pLambda_correlation.txt]

True values of the example data: R = 1.25 fm, alpha = 1.70, lambda = 0.60, norm = 1.
"""
import sys

import numpy as np
from iminuit import Minuit

import strongcoulomb as sc

path = sys.argv[1] if len(sys.argv) > 1 else "data/example_pLambda_correlation.txt"
k, c, err = np.loadtxt(path, unpack=True)

pair = sc.PairSpec.preset("pLambda")
calc = sc.FsiCalculator(pair)
calc.finite_range = False          # D(0) d0 term not valid for R ~ 1.2 fm
calc.set_kstar_bins(list(k))


def amps(f0s, d0s, f0t, d0t):
    return [sc.Amplitude.effective_range(f0s, d0s), sc.Amplitude.effective_range(f0t, d0t)]


def chi2(norm, lam, R, alpha, f0s, d0s, f0t, d0t):
    model = norm * calc.curve(sc.Source.levy(R, alpha), lam, amps(f0s, d0s, f0t, d0t))
    return float(np.sum(((c - model) / err) ** 2))


m = Minuit(chi2, norm=1.0, lam=0.7, R=1.5, alpha=1.5, f0s=2.88, d0s=2.92, f0t=1.66, d0t=3.78)
m.errordef = Minuit.LEAST_SQUARES
m.limits["lam"] = (0, 1)
m.limits["R"] = (0.3, 6)
m.limits["alpha"] = (0.5, 2)
for p in ("f0s", "d0s", "f0t", "d0t"):   # strong parameters fixed; free them to fit
    m.fixed[p] = True
m.migrad()
m.hesse()

ndf = len(k) - m.nfit
print(f"chi2/NDF = {m.fval:.2f}/{ndf}")
for p in ("norm", "lam", "R", "alpha"):
    print(f"  {p:6s} = {m.values[p]:.4f} +- {m.errors[p]:.4f}")
