# StrongCoulombFourier

Fast Fourier-space calculation of proton–proton correlation functions with **Coulomb and $s$-wave strong ($f_0, d_0$) final-state interactions** for **Lévy-stable** (or arbitrary spherical) sources, with a ROOT/Minuit2 fitting example.

The library (`ppfsi` namespace, `include/pp_fsi_calc.hpp`) precomputes source-independent kernels once on your $k^*$ bins. Each full correlation curve then costs about 0.1 ms, so it can sit inside a $\chi^2$ fit.

![Lévy and Gaussian fits to the example pp correlation function](img/fit_txt_pp.png)

*Output of `examples/fit_txt_pp.cpp` on the shipped synthetic data (true values $R = 2.6$ fm, $\alpha = 1.45$, $\lambda = 0.72$). The Lévy fit recovers them ($\chi^2/{\rm NDF} = 40/46$); a Gaussian source ($\alpha = 2$) fits clearly worse ($101/47$), most visibly at low $q_{\rm inv}$.*

## Physics content

For a pair with relative momentum $k^* = q_{\rm inv}/2$ in the pair rest frame, the correlation function is

$$C_2 = 1-\lambda+\lambda\,\Big\{A_c\big[I_1-\tfrac12 I_2\big] + 2k e^{\pi\eta/2}A_c\,{\rm Re}\big[iN^*f_c^*I_4\big] + 2k^2e^{\pi\eta}A_c^2|f_c|^2 I_3 + \Delta C_{\rm eff}\Big\},$$

with the Gamow factor $A_c(\eta)$, the Coulomb-modified scattering amplitude $f_c(k)$ built from $(f_0,d_0)$, and the four master integrals $I_1\ldots I_4$ evaluated in Fourier space:

- **Coulomb + quantum statistics:** $I_1$, $I_2$, for unpolarised spin-½ fermions (1/4 singlet, 3/4 triplet).
- **Strong interaction in the $^1S_0$ singlet:** the interference term $I_4$ and the strong-squared term $I_3$.
- **Finite-range correction:** the Lednický–Lyuboshitz term $\Delta C_{\rm eff} = -\pi D(\mathbf 0)\,A_c|f_c|^2 d_0$.
- **Sources:** spherical Lévy sources, $f(q)=\exp[-(qR)^\alpha]$, so $R$ is the usual Lévy scale of $C_2 = 1+\lambda e^{-(QR)^\alpha}$ with $Q=2k^*$. Optionally the source is spherical in LCMS and boosted to the pair frame with transverse velocity $\beta_T$; any other spherical (or direction-averaged 3D) source can be passed as $f_s(q)$.

The formalism combines and extends:

- D. Kincses, M. Nagy, M. Csanád, *Phys. Rev. C* **102**, 064912 (2020), arXiv:1912.01381
- M. Nagy, A. Purzsa, M. Csanád, D. Kincses, *Eur. Phys. J. C* **83**, 1015 (2023), arXiv:2308.10745
- M. Nagy, M. Csanád, D. Kincses, *Eur. Phys. J. C* **86**, 560 (2026), arXiv:2601.19626
- M. Nagy, F. Fejes, D. Kincses, M. Csanád, arXiv:XXXX.XXXXX (this code)

## Example correlation functions

![pp correlation functions for several Lévy exponents and scales](img/pp_curves.png)

*Output of `examples/plot_pp_root.cpp` ($\lambda = 1$, $f_0 = 7.82$ fm, $d_0 = 2.77$ fm). Left: varying the Lévy exponent $\alpha$ at $R = 3$ fm, with the Coulomb + Fermi–Dirac part alone (dashed) for comparison. Right: varying $R$ at $\alpha = 1.4$. The strong interaction creates the peak near $k^* \approx 20$ MeV/$c$; the Coulomb repulsion suppresses $C_2$ at the smallest $k^*$. At $\alpha = 1.0$ the peak no longer rises above the $\alpha = 1.2$ curve because the $D(\mathbf 0)$ finite-range term is outside its range of validity there (see below).*

## Validity and caveats

- **Precision.** For $k^* \ge 4$ MeV/$c$ the integrals agree with direct coordinate-space calculations to $\lesssim 3\times10^{-4}$ (Gaussian, Lévy and Cauchy sources). Below about 3 MeV/$c$ the default 40 quadrature nodes are not enough for $I_1$: exclude those bins or raise the node count.
- **Finite-range ($d_0$) term.** The default `include_eff_range = true` term uses the pair density at the origin, $D(\mathbf 0)$. Compared with exact Schrödinger solutions for potentials with the same $(f_0,d_0)$, it is accurate to a few per cent for $R \gtrsim 2$ fm and $\alpha \gtrsim 1.4$. For compact or $\alpha \approx 1$ sources it fails: for a Gaussian with $R=1.2$ fm the peak comes out about 0.8 too low, and for a Cauchy source with $R=1$ fm it gives $C_2<0$. Do not use it in that regime.
- **Partial waves and amplitude.** Only the $s$-wave strong interaction is included, with the effective-range form of $f_c$. Triplet $P$-waves are neglected; they are expected to matter at the few-per-cent level for small sources at $k^* \gtrsim 80$ MeV/$c$.
- **Pair types.** `PairType::ProtonProton` covers identical spin-½ particles with like charges; other such pairs (e.g. $\Xi^-\Xi^-$) can be computed by passing their mass to the constructor, but this is not yet validated. `IdenticalBoson` covers like-sign pions or kaons. `NonIdentical` covers only equal-mass, like-sign pairs: unequal masses, opposite charges and neutral pairs are not supported yet.
- **One dimension.** The model gives $C_2(k^*)$ averaged over pair directions. Direction-dependent 3D correlation functions are not implemented.

## Directory layout

| Path | Content |
| --- | --- |
| `include/pp_fsi_calc.hpp` | Public API: `PPFsiCalculator`, `LevySourceParams`, `StrongParams`, `PairType` |
| `src/pp_fsi_calc.cpp` | Self-contained C++17 implementation, no external libraries |
| `examples/test_pp.cpp` | Example curves and a speed benchmark (no ROOT) |
| `examples/dump_pp_curves.cpp` | Writes `pp_curves.csv` for several sources (no ROOT) |
| `examples/plot_pp.py` | Plots `pp_curves.csv` with matplotlib |
| `examples/make_example_data.cpp` | Writes the synthetic data file `data/example_pp_correlation.txt` (no ROOT) |
| `examples/fit_txt_pp.cpp` | **Fit example:** reads $C(q_{\rm inv})$ from a text file and fits it with ROOT + Minuit2 |
| `examples/fit_pp_root.cpp` | Fit example on a histogram generated in memory (ROOT + Minuit2) |
| `examples/plot_pp_root.cpp` | Plots families of curves with ROOT |
| `data/example_pp_correlation.txt` | Synthetic pp correlation function with known parameters |
| `img/` | Example plots shown in this README |

## Requirements

- A C++17 compiler (tested with g++ 13).
- For the ROOT examples: ROOT with Minuit2, `root-config` on `PATH` (tested with ROOT 6.40).
- Optional: Python 3 with matplotlib for `plot_pp.py`.

## Quick start

```bash
make                    # builds test_pp, dump_pp_curves, make_example_data
make test               # example curves + benchmark
make fit_txt_pp         # needs ROOT
./fit_txt_pp            # fits data/example_pp_correlation.txt, writes fit_txt_pp.pdf
```

`./fit_txt_pp [file] [q_min] [q_max]` fits any file in the same format, between `q_min` and `q_max` in GeV/$c$ (default 0.008–0.400). On the shipped example it recovers the input values: $R = 2.60 \pm 0.07$ fm (true 2.60), $\alpha = 1.46 \pm 0.05$ (true 1.45), $\lambda = 0.72 \pm 0.03$ (true 0.72). `make example_data` regenerates the file; `make root` builds all ROOT examples.

### Data format

One point per line, three columns separated by spaces; lines starting with `#` are comments:

```
# q_inv [GeV/c]   C(q_inv)   err
  0.0080    0.30925   0.05000
  0.0160    0.79033   0.02500
```

## Using the library in your own fit

```cpp
#include "pp_fsi_calc.hpp"
using namespace ppfsi;

// 1. Once: precompute the kernels on your k* bin centres [MeV/c] (k* = q_inv / 2)
PPFsiCalculator calc(M_PROTON, PairType::ProtonProton, 40);
calc.precompute_bins(k_bin_centers_MeV);

// 2. In the chi^2 function (about 2 microseconds per bin):
LevySourceParams src{R_fm, alpha, lambda, beta_T};          // beta_T = 0: source given in the pair frame
StrongParams     sp{f0_fm, d0_fm, /*include_eff_range=*/true};
for (std::size_t i = 0; i < calc.num_bins(); ++i) {
    const double model = norm * calc.evaluate_bin(i, src, sp);
    // accumulate chi^2 ...
}
```

- `f0` and `d0` enter only through $f_c(k)$, not the cached kernels, so they can be fit parameters at no extra cost (see the comment in `fit_txt_pp.cpp`).
- `evaluate_bin_breakdown()` returns the Coulomb, interference, strong-squared and $d_0$ parts separately.
- `evaluate_bin_general(i, f_s, D0, lambda, sp)` takes any spherical source as its Fourier transform $f_s(q)$ (with $f_s(0)=1$) and its density at the origin $D(\mathbf 0)$ in fm$^{-3}$.

### Units and conventions

- $k^*$ in MeV/$c$, $q$ in fm$^{-1}$, $R$, $f_0$, $d_0$ in fm.
- Lednický sign convention: $f_0 > 0$ for an attractive interaction. The defaults are $f_0 = 7.82$ fm and $d_0 = 2.77$ fm for the pp $^1S_0$ channel.
- With $\beta_T>0$, $R$ is the LCMS radius; the code stretches $R_{\rm out}$ by $\gamma_T$ and averages over pair directions exactly.

## Performance

On one CPU core: precomputing 50 bins with 40 nodes takes about 0.4 s, and a full 50-bin curve about 0.1 ms. Run `make test` for the numbers on your machine.

## Citation

If you use this code, please cite the papers listed under Physics content.
<img width="1632" height="1144" alt="fit_txt_pp" src="https://github.com/user-attachments/assets/ae4a9971-4bc2-4f22-8f28-4257e6577e7b" />
