"""Fig. 1 of the paper (general_curves.pdf). From the repository root:
    make general_pairs && ./general_pairs          # writes general_curves.csv
    python3 paper/plot_general_pairs.py general_curves.csv general_curves.pdf
writes general_curves.pdf and general_curves.png (300 dpi, for talks and the web); a third
argument gives a different PNG name. Needs matplotlib."""
import csv, sys
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "mathtext.fontset": "cm"})
data = defaultdict(lambda: defaultdict(list))
for row in csv.DictReader(open(sys.argv[1])):
    for k in ("kstar_MeV", "C", "coulomb"):
        data[row["pair"]][k].append(float(row[k]))
labels = {"pp": r"$pp$", "pi+pi+": r"$\pi^+\pi^+$", "LambdaLambda": r"$\Lambda\Lambda$",
          "K0sK0s": r"$K^0_SK^0_S$", "pLambda": r"$p\Lambda$", "pXi-": r"$p\Xi^-$",
          "pi+pi- (Coulomb only)": r"$\pi^+\pi^-$"}
notes = {"pi+pi- (Coulomb only)": "no strong interaction"}   # small second line under the label
# label corner per panel, chosen where no curve runs (lower right for LambdaLambda)
label_bottom = {"LambdaLambda"}
fig, axes = plt.subplots(2, 4, figsize=(7.0, 3.4), sharex=True)
for ax, name in zip(axes.flat, labels):
    d = data[name]
    ax.axhline(1.0, color="0.75", lw=0.6)
    ax.plot(d["kstar_MeV"], d["coulomb"], color="0.4", lw=1.0, ls="--", label="Coulomb and QS only")
    ax.plot(d["kstar_MeV"], d["C"], color="C3", lw=1.4, label="full")
    if name in label_bottom:
        ax.text(0.95, 0.08, labels[name], transform=ax.transAxes, ha="right", va="bottom")
    else:
        ax.text(0.95, 0.92, labels[name], transform=ax.transAxes, ha="right", va="top")
        if name in notes:
            ax.text(0.95, 0.78, notes[name], transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color="0.3")
    ax.set_xlim(0, 300)
    ax.tick_params(labelsize=7.5)
axes.flat[-1].axis("off")
h, l = axes.flat[0].get_legend_handles_labels()
axes.flat[-1].legend(h, l, loc="center", frameon=False, fontsize=8)
for ax in axes[-1, :3]:
    ax.set_xlabel(r"$k^*$ [MeV/$c$]")
axes[0, 3].set_xlabel(r"$k^*$ [MeV/$c$]"); axes[0, 3].xaxis.set_tick_params(labelbottom=True)
for ax in axes[:, 0]:
    ax.set_ylabel(r"$C(k^*)$")
fig.tight_layout(pad=0.3, w_pad=0.4, h_pad=0.4)
from pathlib import Path
out_pdf = Path(sys.argv[2]) if len(sys.argv) > 2 else Path("general_curves.pdf")
out_png = Path(sys.argv[3]) if len(sys.argv) > 3 else out_pdf.with_suffix(".png")
fig.savefig(out_pdf); fig.savefig(out_png, dpi=300)
