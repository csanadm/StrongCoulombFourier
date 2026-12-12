"""Finite-range validity scan for pp (lambda = 1, f0 = 7.82 fm, d0 = 2.77 fm).
Exact = library asymptotic C + exact inner correction (singlet Coulomb + nuclear Schroedinger
solution, r < 12 fm), as in finite_range_exact.py, here for general Levy alpha.
Table 4 of the paper, exact step: run after fr_scan_driver (ll_scan.csv); writes fr_scan.csv.
Then run fr_table.py. Needs numpy, scipy, mpmath."""
import csv
from pathlib import Path
import numpy as np, mpmath as mp
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp, quad
here = Path(__file__).resolve().parent
HBARC, MP, AEM = 197.3269804, 938.27208816, 1/137.035999084
aB, C2M = 2*HBARC/(AEM*MP), MP/HBARC**2
F0, D0 = 7.82, 2.77
POT = {"i": lambda r: -28.42*np.exp(-r**2/1.870**2),
       "ii": lambda r: 200*np.exp(-1.487*r**2) - 89.10*np.exp(-r**2/1.484**2)}
Ac = lambda eta: 2*np.pi*eta/np.expm1(2*np.pi*eta)
h = lambda eta: float(mp.re(mp.digamma(1+1j*eta))) - np.log(eta)
coul = lambda eta, rho: (float(mp.coulombf(0, eta, rho)), float(mp.coulombg(0, eta, rho)))
xg, wg = leggauss(48)
segs = [(0, 1.5), (1.5, 4), (4, 8), (8, 12)]
rN = np.concatenate([(a+c)/2 + (c-a)/2*xg for a, c in segs]); wN = np.concatenate([(c-a)/2*wg for a, c in segs])

def D_levy(r, R, a):   # D(r) for f_s(q) = exp(-(qR)^a): (1/2 pi^2 r) int q sin(qr) f_s dq
    if a == 2.0: return (4*np.pi*R**2)**-1.5*np.exp(-r**2/(4*R**2))
    if a == 1.0: return R/(np.pi**2*(r**2+R**2)**2)
    # In t = qR the integrand t exp(-t^a) sin(x t), x = r/R, is negligible beyond t_max.
    # A plain adaptive rule is used while sin(x t) oscillates little on [0, t_max]; QUADPACK's
    # infinite-range sine rule (weight="sin" on [0, inf)) must not be used there, since its first
    # cycle, of length pi/x, then misses the support of the integrand and returns ~0 at small r.
    x = r/R; tmax = max(35.0, 40.0**(1.0/a))
    if x*tmax < 50.0:
        val = quad(lambda t: t*np.exp(-t**a)*np.sin(x*t), 0, tmax, epsabs=1e-14, epsrel=1e-10, limit=400)[0]
    else:
        val = quad(lambda t: t*np.exp(-t**a), 0, tmax, weight="sin", wvar=x, epsabs=1e-14, epsrel=1e-10, limit=400)[0]
    return val/(2*np.pi**2*r*R**2)

def w_exact(V, k, r, rm=12.0, dr=0.5):
    rhs = lambda x, y: [y[1], (C2M*V(x) + 2/(aB*x) - k**2)*y[0]]
    sol = solve_ivp(rhs, (1e-6, rm+dr), [1e-6, 1.0], method="DOP853", rtol=1e-11, atol=1e-14, dense_output=True)
    eta = 1/(k*aB); (Fa, Ga), (Fb, Gb) = coul(eta, k*rm), coul(eta, k*(rm+dr))
    c1, c2 = np.linalg.solve([[Fa, Ga], [Fb, Gb]], [sol.sol(rm)[0], sol.sol(rm+dr)[0]])
    return sol.sol(r)[0]/np.hypot(c1, c2)

def kernel(kMeV):   # {pot: 2pi/k^2 * w_N * (w^2 - u^2)} on the r nodes
    k = kMeV/HBARC; eta = 1/(k*aB)
    F, G = np.array([coul(eta, k*r) for r in rN]).T
    fc = 1/(1/F0 + D0*k**2/2 - 2*h(eta)/aB - 1j*k*Ac(eta))
    u2 = np.abs(F + k*Ac(eta)*fc*(G + 1j*F))**2
    return {p: 2*np.pi/k**2*wN*(w_exact(V, k, rN)**2 - u2) for p, V in POT.items()}

rows = [dict((c, float(v)) for c, v in r.items()) for r in csv.DictReader(open(here/"ll_scan.csv"))]
ks = sorted({r["kstar_MeV"] for r in rows})
K = {k: kernel(k) for k in ks}
Dcache = {}
with open(here/"fr_scan.csv", "w") as f:
    f.write("alpha,R,kstar_MeV,C_master,C_coulomb,C_exact_i,C_exact_ii\n")
    for r in rows:
        key = (r["alpha"], r["R"])
        if key not in Dcache:
            Dcache[key] = np.array([D_levy(x, r["R"], r["alpha"]) for x in rN])
        asym = r["coulomb"] + r["interf"] + r["strong2"]
        ex = {p: asym + np.sum(K[r["kstar_MeV"]][p]*Dcache[key]) for p in POT}
        f.write(f"{r['alpha']:.2f},{r['R']:.2f},{r['kstar_MeV']:.1f},{r['total']:.6f},{r['coulomb']:.6f},{ex['i']:.6f},{ex['ii']:.6f}\n")
# check: D(r) normalisation and the alpha = 1.4 quadrature
for R, a in [(2.0, 1.4), (3.0, 1.2)]:
    d = np.array([D_levy(x, R, a) for x in np.linspace(1e-3, 200, 20001)])
    print("norm", R, a, np.trapezoid(4*np.pi*np.linspace(1e-3,200,20001)**2*d, np.linspace(1e-3,200,20001)))
print("D(0.01) vs D0 formula (R=2, a=1.4):", D_levy(0.01, 2, 1.4), mp.gamma(3/1.4)/(2*np.pi**2*1.4*8))
