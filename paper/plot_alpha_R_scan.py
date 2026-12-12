"""pp correlation function (k* mesh 0.5 MeV/c, common C range 0.5-1.5) vs Levy alpha (fixed R) and vs R (fixed alpha), Eq. (7) with the finite-range term.
Fig. 2 of the paper. Run alpha_R_scan_driver first (writes alpha_scan.csv), then
    python3 plot_alpha_R_scan.py       # needs numpy, matplotlib; writes pp_alpha_R_scan.pdf and .png
All (alpha, R) lie above the 5% finite-range limits of the paper's Table 4."""
import csv
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
data = defaultdict(list)
for r in csv.DictReader(open(here/"alpha_scan.csv")):
    data[(r["scan"], float(r["alpha"]), float(r["R"]))].append((float(r["kstar_MeV"]), float(r["total"])))

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "mathtext.fontset": "cm", "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight",
                     "legend.frameon": False})
cmap = plt.get_cmap("viridis")
# dark-to-mid viridis (no light yellow end) plus a distinct dash pattern per curve, for print and colour-vision safety
STYLES = ["-", (0, (5, 1.5)), (0, (5, 1.5, 1, 1.5)), (0, (1, 1.2)), (0, (8, 2, 1, 2, 1, 2)), (0, (2.5, 1.5))]
fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.6))
panels = [("alpha", r"$R = 4.5$ fm", lambda a, R: rf"$\alpha = {a:.1f}$", 1),
          ("R", r"$\alpha = 1.4$", lambda a, R: rf"$R = {R:g}$ fm", 2)]
for ax, (scan, title, lab, idx), letter in zip(axes, panels, "ab"):
    keys = sorted(k for k in data if k[0] == scan)
    for j, key in enumerate(keys):
        d = np.array(data[key])
        ax.plot(d[:, 0], d[:, 1], color=cmap(0.78 * j/(len(keys) - 1)), ls=STYLES[j], lw=1.0, label=lab(key[1], key[2]))
    ax.axhline(1.0, color="0.8", lw=0.6, zorder=0)
    ax.set_xlim(0, 122); ax.set_ylim(0.5, 1.5)
    ax.set_xlabel(r"$k^*$ [MeV/$c$]")
    ax.text(-0.14, 1.03, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    ax.text(0.97, 0.95, "$pp$:  $f_0 = 7.82$ fm, $d_0 = 2.77$ fm, " + title, transform=ax.transAxes, ha="right", va="top", fontsize=8, linespacing=1.4)
    ax.legend(loc="lower right", handlelength=2.6, labelspacing=0.3, ncol=2, columnspacing=1.2)
axes[0].set_ylabel(r"$C(k^*)$")
fig.tight_layout(pad=0.3, w_pad=1.2)
fig.savefig(here/"pp_alpha_R_scan.pdf")
fig.savefig(here/"pp_alpha_R_scan.png", dpi=300)   # for talks and the web
print("saved", fig.get_size_inches())
