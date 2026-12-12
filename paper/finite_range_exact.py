"""Fig. 3 and Table 3 of the paper: pp correlation function, Eq. (7) with the finite-range term,
vs the exact wave function for nuclear potentials (i) and (ii).

Run finite_range_driver first (writes ll_curves.csv), then
    python3 finite_range_exact.py     # needs numpy, scipy, mpmath, matplotlib
which writes pp_exact_vs_LL.csv, pp_exact_vs_LL.pdf and pp_exact_vs_LL.png.
Exact curves = library asymptotic C + exact inner correction from the singlet Coulomb + nuclear
Schroedinger solution for r < 12 fm.
"""
import csv
from pathlib import Path
import numpy as np, mpmath as mp
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

here = Path(__file__).resolve().parent
HBARC, MP, AEM = 197.3269804, 938.27208816, 1/137.035999084
aB, C2M = 2*HBARC/(AEM*MP), MP/HBARC**2
F0, D0 = 7.82, 2.77
POT = {"i": lambda r: -28.42*np.exp(-r**2/1.870**2),
       "ii": lambda r: 200*np.exp(-1.487*r**2) - 89.10*np.exp(-r**2/1.484**2)}
SOURCES = {"gauss_R1.2": (1.2, 2), "gauss_R2": (2.0, 2), "cauchy_R2": (2.0, 1)}
Ac = lambda eta: 2*np.pi*eta/np.expm1(2*np.pi*eta)
h = lambda eta: float(mp.re(mp.digamma(1+1j*eta))) - np.log(eta)
coul = lambda eta, rho: (float(mp.coulombf(0, eta, rho)), float(mp.coulombg(0, eta, rho)))
xg, wg = leggauss(48)
segs = [(0, 1.5), (1.5, 4), (4, 8), (8, 12)]
rN = np.concatenate([(a+c)/2 + (c-a)/2*xg for a, c in segs]); wN = np.concatenate([(c-a)/2*wg for a, c in segs])

def D_r(r, R, alpha):   # source density for f_s(q) = exp(-(qR)^alpha), alpha = 2 or 1
    return (4*np.pi*R**2)**-1.5*np.exp(-r**2/(4*R**2)) if alpha == 2 else R/(np.pi**2*(r**2+R**2)**2)

def w_exact(V, k, r, rm=12.0, dr=0.5):   # regular solution, -> cos(D) F0 + sin(D) G0 outside the potential
    rhs = lambda x, y: [y[1], (C2M*V(x) + 2/(aB*x) - k**2)*y[0]]
    sol = solve_ivp(rhs, (1e-6, rm+dr), [1e-6, 1.0], method="DOP853", rtol=1e-11, atol=1e-14, dense_output=True)
    eta = 1/(k*aB); (Fa, Ga), (Fb, Gb) = coul(eta, k*rm), coul(eta, k*(rm+dr))
    c1, c2 = np.linalg.solve([[Fa, Ga], [Fb, Gb]], [sol.sol(rm)[0], sol.sol(rm+dr)[0]])
    return sol.sol(r)[0]/np.hypot(c1, c2)

def inner_correction(kMeV):   # {potential: {source: Delta C_in}}
    k = kMeV/HBARC; eta = 1/(k*aB)
    F, G = np.array([coul(eta, k*r) for r in rN]).T
    fc = 1/(1/F0 + D0*k**2/2 - 2*h(eta)/aB - 1j*k*Ac(eta))
    u2 = np.abs(F + k*Ac(eta)*fc*(G + 1j*F))**2
    return {p: {s: 2*np.pi/k**2*np.sum(wN*D_r(rN, *SOURCES[s])*(w_exact(V, k, rN)**2 - u2)) for s in SOURCES}
            for p, V in POT.items()}

ll = {}
for row in csv.DictReader(open(here/"ll_curves.csv")):
    ll.setdefault(row["source"], []).append([float(row[c]) for c in ("kstar_MeV","total","coulomb","interf","strong2")])
ll = {s: np.array(v) for s, v in ll.items()}
ks = [k for k in ll["gauss_R2"][:, 0] if k >= 4]
corr = {k: inner_correction(k) for k in ks}
with open(here/"pp_exact_vs_LL.csv", "w") as f:
    f.write("source,kstar_MeV,C_master,C_coulomb,C_exact_i,C_exact_ii\n")
    for s in SOURCES:
        for k, tot, cou, itf, st2 in ll[s][ll[s][:, 0] >= 4]:
            asym = cou + itf + st2
            f.write(f"{s},{k:.1f},{tot:.6f},{cou:.6f},{asym+corr[k]['i'][s]:.6f},{asym+corr[k]['ii'][s]:.6f}\n")

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "mathtext.fontset": "cm", "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False, "savefig.bbox": "tight"})
cols = {}
for row in csv.DictReader(open(here/"pp_exact_vs_LL.csv")):
    cols.setdefault(row["source"], []).append([float(row[c]) for c in ("kstar_MeV","C_master","C_coulomb","C_exact_i","C_exact_ii")])
BLUE, ORANGE, GREY = "#1f5fa8", "#c8701e", "0.45"
panels = [("gauss_R1.2", r"Gaussian, $R = 1.2$ fm"), ("gauss_R2", r"Gaussian, $R = 2$ fm"),
          ("cauchy_R2", r"Cauchy ($\alpha = 1$), $R = 2$ fm")]
fig, axes = plt.subplots(1, 3, figsize=(7.0, 2.6))
for ax, (s, title), letter in zip(axes, panels, "abc"):
    d = np.array(cols[s]); k = d[:, 0]
    ax.axhline(1.0, color="0.8", lw=0.6, zorder=0)
    ax.fill_between(k, d[:, 4], d[:, 3], color=BLUE, alpha=0.15, lw=0)
    ax.plot(k, d[:, 3], color=BLUE, lw=1.5, label="exact, potential (i)")
    ax.plot(k, d[:, 4], color=BLUE, lw=1.2, ls=(0, (4, 2)), label="exact, potential (ii)")
    ax.plot(k, d[:, 1], color=ORANGE, lw=1.5, label="with finite-range term")
    ax.plot(k, d[:, 2], color=GREY, lw=1.1, ls=(0, (1, 1.5)), label="Coulomb and QS only")
    ax.set_xlim(0, 122); ax.set_ylim(0, None); ax.margins(y=0.04)
    ax.set_title(title, loc="left", pad=4); ax.set_xlabel(r"$k^*$ [MeV/$c$]")
    ax.text(-0.2, 1.03, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
axes[0].set_ylabel(r"$C(k^*)$")
fig.tight_layout(pad=0.3, w_pad=0.8, rect=(0, 0, 1, 0.88))
fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=4, handlelength=2.2,
           columnspacing=1.4, frameon=False, bbox_to_anchor=(0.5, 1.0))
fig.savefig(here/"pp_exact_vs_LL.pdf")
fig.savefig(here/"pp_exact_vs_LL.png", dpi=300)   # for talks and the web
