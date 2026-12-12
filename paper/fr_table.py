"""Table 4 of the paper: from fr_scan.csv, the relative error of the strong-interaction part of C at
its peak (fr_table.csv) and the smallest R with error below 5% and 10% for each alpha (fr_limits.csv)."""
import csv, numpy as np
from pathlib import Path
here = Path(__file__).resolve().parent
from collections import defaultdict
d = defaultdict(list)
for r in csv.DictReader(open(here/"fr_scan.csv")):
    d[(float(r["alpha"]), float(r["R"]))].append([float(r[c]) for c in ("kstar_MeV","C_master","C_coulomb","C_exact_i","C_exact_ii")])
out = open(here/"fr_table.csv", "w"); out.write("alpha,R,k_peak,S_exact,dev_peak,dev_max_over_k,pot_spread\n")
print("alpha  R   kpk  S_ex   dev@pk  maxdev  spread")
for (a, R), v in sorted(d.items()):
    v = np.array(v); k, Cm, Cc, Ci, Cii = v.T
    Sm, Se = Cm - Cc, 0.5*(Ci + Cii) - Cc
    j = np.argmax(Se)
    dev = (Sm[j] - Se[j])/Se[j]
    m = k >= 10
    maxdev = np.max(np.abs(Cm[m] - 0.5*(Ci[m]+Cii[m])))/Se[j]
    spread = (Ci[j] - Cii[j])/Se[j]
    out.write(f"{a},{R},{k[j]},{Se[j]:.4f},{dev:.4f},{maxdev:.4f},{spread:.4f}\n")
    print(f"{a:.1f} {R:4.1f} {k[j]:4.0f} {Se[j]:6.3f} {100*dev:7.1f}% {100*maxdev:6.1f}% {100*spread:5.1f}%")

out.close()

# smallest R for |error| <= 5% and 10%, interpolated linearly in log(error) vs log(R)
lim = ["alpha,Rmin_5pct,Rmin_10pct,spread_at_5pct"]
for a in sorted({k[0] for k in d}):
    rows = [list(map(float, l.split(","))) for l in open(here/"fr_table.csv").read().split("\n")[1:] if l and float(l.split(",")[0]) == a]
    R, e, s_ = np.array([r[1] for r in rows]), np.abs([r[4] for r in rows]), np.array([r[6] for r in rows])
    th = []
    for x in (0.05, 0.10):
        i = np.where(e <= x)[0][0]
        th.append(np.exp(np.interp(np.log(x), np.log(e[[i, i-1]]), np.log(R[[i, i-1]]))))
    lim.append(f"{a},{th[0]:.2f},{th[1]:.2f},{np.interp(np.log(th[0]), np.log(R), s_):.4f}")
open(here/"fr_limits.csv", "w").write("\n".join(lim) + "\n"); print("\n".join(lim))
