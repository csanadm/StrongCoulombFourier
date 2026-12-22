# Figures and tables of the paper

This folder reproduces the figures and tables of

M. Nagy, F. Fejes, D. Kincses, M. Csanád, *Coulomb and strong interactions in femtoscopy: a Fourier-space calculation for identical and non-identical pairs*, [arXiv:2612.35081](https://arxiv.org/abs/2612.35081).

The derivations of the paper's results are on Zenodo, [doi:10.5281/zenodo.25224710](https://doi.org/10.5281/zenodo.25224710).

All calculations use the library in `../include` and `../src`. The CSV files here are the outputs used in the paper, so each plot can be redrawn without rerunning the calculation. The C++ steps need a C++17 compiler. The Python steps need `numpy` and `matplotlib`; the exact-solution steps also need `scipy` and `mpmath`.

| Paper item | Steps (run in `paper/` unless noted) | Outputs |
|---|---|---|
| Fig. 1, one curve per pair class | from the repository root: `make general_pairs && ./general_pairs`, then `python3 paper/plot_general_pairs.py general_curves.csv general_curves.pdf` | `general_curves.csv`, `general_curves.pdf`, `.png` |
| Fig. 2, pp vs Lévy α and R | `alpha_R_scan_driver.cpp`, then `python3 plot_alpha_R_scan.py` | `alpha_scan.csv`, `pp_alpha_R_scan.pdf`, `.png` |
| Fig. 3, finite-range term vs exact solution | `finite_range_driver.cpp`, then `python3 finite_range_exact.py` | `pp_exact_vs_LL.csv`, `pp_exact_vs_LL.pdf`, `.png` |
| Table 3, same comparison at selected points | the Gaussian and $R=2$ fm Cauchy rows are in `pp_exact_vs_LL.csv`, the other two in `fr_scan.csv` (the finite-range term itself is the `effrange` column of the drivers' `ll_*.csv`) | |
| Table 4, validity limits of the finite-range term | `fr_scan_driver.cpp`, then `python3 fr_scan.py`, then `python3 fr_table.py` | `fr_scan.csv`, `fr_table.csv`, `fr_limits.csv` |
| Table 2, Fourier space vs coordinate space | from the repository root: `make check` (runs `tests/test_general.cpp`) | `validation_test_output.txt` |

Every figure is written as a PDF (used in the paper) and a 300-dpi PNG (for talks and the web); neither is kept in the repository. Each `.cpp` file gives its build command in its first lines. For example:

```
g++ -O2 -std=c++17 -I../include alpha_R_scan_driver.cpp ../src/fsi_calc.cpp -o alpha_R_scan_driver
./alpha_R_scan_driver
python3 plot_alpha_R_scan.py
```

**Exact solutions (Fig. 3, Tables 3 and 4).** `finite_range_exact.py` and `fr_scan.py` solve the singlet $s$-wave Schrödinger equation for pp with the Coulomb potential plus a nuclear potential, both tuned to $f_0 = 7.82$ fm and $d_0 = 2.77$ fm:

- (i) $V(r) = -V_0\,e^{-r^2/b^2}$ with $V_0 = 28.42$ MeV and $b = 1.870$ fm;
- (ii) $V(r) = V_c\,e^{-r^2/b_c^2} - V_0\,e^{-r^2/b^2}$ with $V_c = 200$ MeV, $b_c = 0.820$ fm, $V_0 = 89.10$ MeV and $b = 1.484$ fm.

The exact wave function replaces the asymptotic one for $r < 12$ fm. The library supplies the asymptotic part of $C$. `fr_scan.py` evaluates the Lévy source density $D(r)$ numerically for $1 < \alpha < 2$ and in closed form for $\alpha = 1$ and $2$.

**Table 4.** `fr_table.py` takes, for each $(\alpha, R)$, the relative error of the strong-interaction part of $C$ (that is, $C$ minus its Coulomb-plus-quantum-statistics value) at its peak, against the average of potentials (i) and (ii). For each $\alpha$ it then gives the smallest $R$ with an error below 5% and 10%, interpolated linearly in $\log(\text{error})$ against $\log R$ on the grid $R = 1, 1.5, \dots, 4, 5, 6, 8$ fm.

The intermediate files `ll_curves.csv` and `ll_scan.csv` are written by the drivers and read by the Python steps. They are not kept in the repository.
