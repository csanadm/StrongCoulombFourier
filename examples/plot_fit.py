#!/usr/bin/env python3
"""Plot the output of ./fit_txt: python3 examples/plot_fit.py fit_pLambda [label] [output.png|.svg]"""
import csv
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["svg.fonttype"] = "none"   # keep text as text in SVG output

prefix = sys.argv[1] if len(sys.argv) > 1 else "fit_pLambda"
label = sys.argv[2] if len(sys.argv) > 2 else prefix
pts = list(csv.DictReader(open(prefix + "_points.csv")))
crv = list(csv.DictReader(open(prefix + "_curve.csv")))
x = [float(r["kstar_MeV"]) for r in pts]
y = [float(r["C"]) for r in pts]
e = [float(r["err"]) for r in pts]
xc = [float(r["kstar_MeV"]) for r in crv]

fig, ax = plt.subplots(figsize=(5.2, 3.8))
ax.axhline(1.0, color="0.8", lw=0.8)
ax.errorbar(x, y, yerr=e, fmt="o", ms=3.5, color="k", lw=1, label="data")
ax.plot(xc, [float(r["model"]) for r in crv], color="C3", lw=1.8, label="fit")
ax.set_xlabel(r"$k^*$ [MeV/$c$]")
ax.set_ylabel(r"$C(k^*)$")
ax.set_xlim(0, max(x) * 1.02)
ax.set_title(label, fontsize=10)
ax.legend(frameon=False)
fig.tight_layout()
out = sys.argv[3] if len(sys.argv) > 3 else prefix + ".png"
fig.savefig(out, dpi=130)
print("Wrote", out)
