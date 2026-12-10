#!/usr/bin/env python3
"""Plot general_curves.csv written by ./general_pairs (one panel per pair class)."""
import csv
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["svg.fonttype"] = "none"   # keep text as text in SVG output

path = sys.argv[1] if len(sys.argv) > 1 else "general_curves.csv"
data = defaultdict(lambda: defaultdict(list))
for row in csv.DictReader(open(path)):
    for k in ("kstar_MeV", "C", "coulomb"):
        data[row["pair"]][k].append(float(row[k]))

pairs = list(data)
ncol = 4
nrow = (len(pairs) + ncol - 1) // ncol
fig, axes = plt.subplots(nrow, ncol, figsize=(3.4 * ncol, 2.9 * nrow), sharex=True)
for ax, name in zip(axes.flat, pairs):
    d = data[name]
    ax.axhline(1.0, color="0.75", lw=0.8)
    ax.plot(d["kstar_MeV"], d["coulomb"], color="0.45", lw=1.2, ls="--", label="Coulomb + QS")
    ax.plot(d["kstar_MeV"], d["C"], color="C3", lw=1.8, label="full")
    ax.set_title(name, fontsize=10)
    ax.set_xlim(0, 300)
for ax in axes.flat[len(pairs):]:
    ax.axis("off")
for ax in axes[-1]:
    ax.set_xlabel(r"$k^*$ [MeV/$c$]")
for ax in axes[:, 0]:
    ax.set_ylabel(r"$C(k^*)$")
axes.flat[0].legend(fontsize=8, frameon=False)
fig.suptitle(r"Example correlation functions, $\lambda=1$ (illustrative strong parameters)", fontsize=11)
fig.tight_layout()
out = sys.argv[2] if len(sys.argv) > 2 else "general_curves.png"
fig.savefig(out, dpi=130)
print("Wrote", out)
