# StrongCoulombFourier

Fast Fourier-space calculation of two-particle correlation functions with **Coulomb and $s$-wave strong final-state interactions** for **Lévy-stable** (or arbitrary spherical) sources, with fitting examples in C++ (Minuit2) and Python (iminuit).

The library precomputes source-independent kernels once on your $k^{\ast}$ bins. Each full correlation curve then costs about 0.1 ms, so it can sit inside a $\chi^2$ fit. Strong parameters ($f_0$, $d_0$) enter only at the last step, so fitting them costs nothing extra.

Supported pair classes:

| Class | Examples | Coulomb | Quantum statistics |
| --- | --- | --- | --- |
| Identical charged | pp, $\Xi^-\Xi^-$, $\pi^+\pi^+$, $K^+K^+$ | repulsive | yes |
| Identical neutral | $\Lambda\Lambda$, $K^0_SK^0_S$, $\pi^0\pi^0$ | none | yes |
| Non-identical, both charged | $p\Xi^-$, $\pi^+\pi^-$, $pK^-$ (attractive); $pK^+$ (repulsive) | either sign | no |
| Non-identical, one neutral | $p\Lambda$, $p\Sigma^0$ | none | no |

<img width="600" alt="Example fit of a synthetic p-Lambda correlation function" src="img/fit_pLambda.svg" />

*Output of `fit_txt examples/configs/pLambda.cfg` on the shipped synthetic $p\Lambda$ data (true values $R = 1.25$ fm, $\alpha = 1.70$, $\lambda = 0.60$). The same fitter with `examples/configs/pp.cfg` reproduces the pp fit below.*

If you use this code, please cite the paper listed under [Citation](#citation).

## Physics content

For a pair with momentum $k^{\ast}$ in the pair rest frame, the correlation function is a sum over spin channels $c$ with weights $\rho_c$:

```math
C = 1-\lambda+\lambda\Big\lbrace A_c\big[I_1+\varepsilon I_2\big] + \sum_c \rho_c g_c\Big[2k e^{\pi\eta/2}A_c\,{\rm Re}\big[iN^*f_c^{(c)*}I_4\big] + 2k^2e^{\pi\eta}A_c^2\big|f_c^{(c)}\big|^2 I_3 + \Delta C_{\rm eff}^{(c)}\Big]\Big\rbrace ,
```

with the Gamow factor $A_c(\eta)$, the Sommerfeld parameter $\eta = 1/(k^{\ast}a_B)$, the Coulomb-modified scattering amplitude $f_c^{(c)}(k)$ of each channel, and four master integrals $I_1\ldots I_4$ evaluated in Fourier space:

- **Coulomb + quantum statistics:** $I_1$, and $I_2$ for identical particles with $\varepsilon = \sum_c \rho_c s_c$, where $s_c = \pm1$ is the spatial symmetry of channel $c$ ($\varepsilon = -\tfrac12$ for unpolarised spin-½ fermions, $+1$ for spin-0 bosons).
- **Strong interaction:** the interference term $I_4$ and the strong-squared term $I_3$. The multiplier is $g_c = 4$ for spatially symmetric identical channels, $0$ for antisymmetric ones ($s$-waves only), and $2$ for non-identical pairs.
- **Coulomb sign:** the Bohr radius $a_B = \hbar c/(z_1z_2\alpha_{\rm em}\mu)$ carries the sign of $z_1z_2$, so $\eta<0$ for attractive pairs, and $\eta = 0$ for neutral pairs. For $\eta = 0$ the kernels of $I_3$ and $I_4$ have closed forms and $I_1 = 1$, $I_2 = f_s(2k)$.
- **Amplitude:** $f_c = 1/[K(k) - 2k\eta h(\eta) - ikA_c]$, where $K(k) = 1/f_{\rm strong} + ik$. Built in: the effective-range form $K = 1/f_0 + d_0k^2/2$ with complex $f_0, d_0$ allowed (inelastic channels), a Flatté form for $s$-wave resonances ($K^0_SK^0_S$), or any user function $f_{\rm strong}(k)$.
- **Finite-range correction:** the Lednický–Lyuboshitz term $\Delta C_{\rm eff} = -\pi D(\mathbf 0)A_c|f_c|^2\,{\rm Re}\,d_0$.
- **Charge exchange:** for pairs with a charge-exchange partner ($pK^-\leftrightarrow n\bar K^0$, $p\Xi^-\leftrightarrow n\Xi^0$, $\pi^+\pi^-\leftrightarrow\pi^0\pi^0$), pairs emitted in the partner charge state can end up in the measured one. If they are emitted from the same source with relative rate $w$, each spin channel gets the extra term $\rho_c g_c\,w\,2k^2e^{\pi\eta}A_c^2|f_{x,c}|^2I_3$ with the charge-exchange amplitude $f_{x,c}$. With $w=1$ and amplitudes from isospin amplitudes this is exactly the usual sum over isospin channels.
- **Sources:** spherical Lévy sources with $f_s(q)=\exp[-(qR)^\alpha]$, so $R$ is the usual Lévy scale of $C_2 = 1+\lambda e^{-(2k^\ast R)^\alpha}$. For non-identical particles with single-particle scales $R_1$, $R_2$ and a common $\alpha$, $R^\alpha = (R_1^\alpha + R_2^\alpha)/2$. Optionally the source is spherical in LCMS and boosted with $\beta_T$; any other spherical (or direction-averaged) source can be passed as $f_s(q)$.

The formulas are given in the paper listed under [Citation](#citation), and their step-by-step derivations are on Zenodo, [doi:10.5281/zenodo.25224710](https://doi.org/10.5281/zenodo.25224710).

## Example correlation functions

<img width="900" alt="Correlation functions for seven pair types" src="img/general_curves.svg" />

*Output of `./general_pairs` and `examples/plot_general.py` ($\lambda = 1$). The strong parameters are illustrative, not recommended values. Dashed: Coulomb and quantum statistics only.*

<img width="900" alt="pp correlation functions for several Lévy exponents and scales" src="img/pp_curves.png" />

*Output of `examples/plot_pp_root.cpp` ($\lambda = 1$, $f_0 = 7.82$ fm, $d_0 = 2.77$ fm). Left: varying the Lévy exponent $\alpha$ at $R = 3$ fm, with the Coulomb + Fermi–Dirac part alone (dashed) for comparison. Right: varying $R$ at $\alpha = 1.4$. At $\alpha = 1.0$ the peak no longer rises above the $\alpha = 1.2$ curve because the $D(\mathbf 0)$ finite-range term is outside its range of validity there (see below).*

## Validation

`make check` (or `ctest`) runs two suites:

- **ppfsi regression.** The original pp API reproduces the results of the original pp code to $2\times10^{-14}$ relative, over 1029 values: pp, $\pi\pi$, $KK$ and non-identical pairs, five sources, four $(f_0,d_0)$ sets, general and direct evaluation.
- **Independent coordinate-space reference** (`tests/rspace_reference.hpp`). This integrates $\int D(r)\,|\Psi|^2$ with $\Psi$ built from ${}_1F_1$ (Kummer's equation) and $H^+ = G_0 + iF_0$ (Coulomb equation), for both signs of $\eta$ and for $\eta=0$, including (anti)symmetrisation. It covers pp, $\pi^+\pi^+$, $\Lambda\Lambda$, $K^0_SK^0_S$ (Flatté), $p\Lambda$ (two channels), $p\Xi^-$ (four channels, complex $f_0$, attractive), $\pi^+\pi^-$ and $pK^+$ (unequal masses). Every pair is tested with a Gaussian source at $k^\ast = 5$, 10, 20, 40, 80 and 150 MeV/$c$; pp and $p\Xi^-$ are also tested with a Cauchy ($\alpha=1$) source at 40, 80 and 150 MeV/$c$. The test tolerance is $3\times10^{-4}$; the largest difference found is $1.7\times10^{-4}$ (pp, Gaussian). The $\eta=0$ results also agree with the analytic Lednický–Lyuboshitz formula to $10^{-4}$.

## Validity and caveats

- **Precision.** In all tested cases ($k^{\ast} \ge 5$ MeV/$c$) the correlation function agrees with the coordinate-space reference to within $2\times10^{-4}$. This uses the default of 48 quadrature nodes (`n_nodes`); with 40 nodes the largest difference is $5\times10^{-4}$. Below about 3 MeV/$c$ check convergence by raising `n_nodes`, or exclude those bins. The tests use $\alpha \ge 1$. For $\alpha < 1$ the source transform decays slowly and 48 nodes can be too few at small $k^{\ast}R$: for $\alpha = 0.5$, $R = 1.5$ fm and $k^{\ast} = 5$ MeV/$c$ the neutral $I_3$ term is 2.9% too low. With 128 nodes this term is within 0.3% for $\alpha \ge 0.5$ and $k^{\ast} \ge 2$ MeV/$c$; for $\alpha < 1$ check convergence by doubling `n_nodes`.
- **I3 kernel.** By default (`InnerRule::Single`) the kernel is the single integral $W_3(\eta,\xi)=\frac{2e^{-\pi\eta}}{\pi}\int_0^{\pi/2}Q_\eta(\xi\tan\theta)\,d\theta$, with $Q_\eta(p)=e^{2\eta\arctan p}\,{}_2F_1\big(-i\eta,i\eta;1;\frac{p^2}{1+p^2}\big)$ from the Laplace representation of $F_0^2+G_0^2$ of Brune, Hale and Paris, Phys. Rev. C 97, 024603 (2018). Three 32-node Gauss–Legendre pieces give a relative error below $2\times10^{-8}$ for $|\eta|\le14$. The previous nested form is still available: `InnerRule::Mapped` (48 nodes) is accurate to about $10^{-6}$ for $|\eta|\lesssim1$ but degrades at large $|\eta|$, i.e. at $k^\ast$ of a few MeV/$c$ and below (for $p\Xi^-$ it is off by $10^{-3}$ in $C$ at 1 MeV/$c$ and fails at 0.5 MeV/$c$); `InnerRule::Legacy` (32 nodes) has a relative error of a few $\times10^{-4}$ in the $|f_c|^2$ term for pp, and up to $10^{-3}$ for attractive Coulomb. The `ppfsi` compatibility API keeps the legacy rule, so its results stay identical to the original pp code.
- **I4 kernel.** By default (`InnerRule::Single`) $W_4$ is evaluated from the reflection identity $W_4(\eta,\xi)=-2\,\mathrm{Re}\,L_\eta(\xi)-A_c\,\xi^{-2}(1+1/\xi)^{2i\eta}\,{}_2F_1(1+i\eta,1+i\eta;2;\xi^{-2}-i0)$, where $\mathrm{Re}\,L_\eta(\xi)=\int_0^1 dv\,\cos[\eta\Lambda_\xi(v)]/[(1+(\xi-1)v)(1+\xi v)]$ is a real, non-oscillating integral ([detailed derivations](https://doi.org/10.5281/zenodo.25224710), Proposition "Reflection identity"). It agrees with high-precision values to about $10^{-12}$ for $|\eta|\le8$ and $10^{-9}$ at $|\eta|=13$, and makes the precomputation about 6 times faster. `InnerRule::Mapped` and `Legacy` keep the previous contour-rotated integral of $L_\eta(-\xi)-L_\eta(\xi)$, which is accurate to about $10^{-4}$ for $|\eta|\lesssim1$ and fails for $|\eta|\gtrsim4$, i.e. below about 1 MeV/$c$ for pp and $p\Xi^-$; near the kernel errors the outer quadrature weights are small, so $C$ itself changes by at most $10^{-6}$ in the tested cases. At very small $k^\ast$ (for $p\Xi^-$, $\eta=-13$ at 0.3 MeV/$c$) the accuracy of $C$ is set by the outer quadrature: 48 nodes give a relative error of $6\times10^{-4}$ there, 96 nodes $10^{-4}$.
- **Finite-range ($d_0$) term.** It uses the pair density at the origin, $D(\mathbf 0)$. Compared with exact Schrödinger solutions for pp, the error of the strong-interaction part of $C$ at its peak stays below 5% (10%) if the Lévy scale $R$ is at least

  | $\alpha$ | 1.0 | 1.2 | 1.4 | 1.6 | 1.8 | 2.0 |
  |---|---|---|---|---|---|---|
  | $R_{\min}$ for 5% (fm) | 4.3 | 3.1 | 2.5 | 2.1 | 1.9 | 1.7 |
  | $R_{\min}$ for 10% (fm) | 3.5 | 2.5 | 2.0 | 1.7 | 1.6 | 1.4 |

  Below these limits it underestimates the strong-interaction part, strongly for compact sources: for a Gaussian with $R=1.2$ fm the pp peak comes out about 0.8 too low, and for a Cauchy source with $R=1$ fm it gives $C_2<0$. **This matters for $p\Lambda$, $p\Xi^-$ and $\Lambda\Lambda$ in small systems ($R \approx 1$–1.5 fm):** treat it as a systematic uncertainty. Switching it off does not help: in the tested cases the error without it is comparable or larger (for a Gaussian with $R=1.2$ fm, +105% instead of −19% at $k^\ast = 20$ MeV/$c$). The limits above are for pp; for other pairs the error depends on the interaction. For Flatté and callback amplitudes the term uses an effective range that you supply (`d0_correction`, default 0, i.e. no finite-range term); it is not computed from $dK_c/d(k^2)$.
- **Partial waves and channels.** Only $s$-wave strong interactions are included. Spin channels add incoherently. The charge-exchange term uses the Coulomb interaction of the measured pair and neglects the mass difference to the partner state (e.g. $n\bar K^0$ lies 5.2 MeV above $pK^-$); it has no finite-range term. Coupled-channel threshold effects and the Lednický correction for inelastic channels are not included.
- **Presets carry no strong parameters** except pp ($f_0 = 7.82$ fm, $d_0 = 2.77$ fm). For all other pairs, set the amplitude of each channel yourself; a channel with no amplitude gets Coulomb and quantum statistics only.
- **One dimension.** The model gives $C(k^{\ast})$ averaged over pair directions. Only the direction-averaged source matters, so a shifted source for non-identical pairs can be passed through its angle-averaged $f_s(q)$. Direction-dependent 3D correlation functions are not implemented here; for pp pairs they are provided by [StrongCoulombFourier3D](https://github.com/csanadm/StrongCoulombFourier3D) ([arXiv:2612.36996](https://arxiv.org/abs/2612.36996)).

## Directory layout

| Path | Content |
| --- | --- |
| `include/fsi_calc.hpp` | General API (`fsi` namespace): `PairSpec`, `Channel`, `Amplitude`, `Source`, `FsiCalculator` |
| `src/fsi_calc.cpp` | Self-contained C++17 implementation, no external libraries |
| `include/pp_fsi_calc.hpp`, `src/pp_fsi_compat.cpp` | Original pp API (`ppfsi` namespace), now a thin layer over `fsi` |
| `examples/fit_txt.cpp` | **Generic fitter:** any pair, configured by a text file; needs Minuit2 (ROOT or standalone) |
| `examples/configs/*.cfg` | Fit configurations: `pp.cfg`, `pLambda.cfg`, `pXi.cfg` (template) |
| `examples/general_pairs.cpp` | Tour of the API: one curve per pair class, writes `general_curves.csv` |
| `examples/make_example_data_general.cpp` | Writes the synthetic $p\Lambda$ data `data/example_pLambda_correlation.txt` |
| `examples/fit_iminuit.py` | Python fit with the `strongcoulomb` module and iminuit |
| `examples/plot_general.py`, `examples/plot_fit.py` | Plots `general_curves.csv` and the `fit_txt` output |
| `examples/test_pp.cpp`, `dump_pp_curves.cpp`, `make_example_data.cpp` | Original pp examples (no ROOT) |
| `examples/fit_txt_pp.cpp`, `fit_pp_root.cpp`, `plot_pp_root.cpp` | Original pp ROOT examples |
| `python/bindings.cpp`, `setup.py`, `pyproject.toml` | Python module `strongcoulomb` (pybind11) |
| `tests/` | Validation suite, coordinate-space reference, ppfsi regression baseline |
| `data/` | Synthetic pp ($q_{\rm inv}$) and $p\Lambda$ ($k^\ast$) correlation functions with known parameters |
| `paper/` | Scripts and data that reproduce the figures and tables of the general-pairs paper (see `paper/README.md`) |

## Requirements

- A C++17 compiler (tested with g++ 13).
- For the fitter: Minuit2, either from ROOT (`root-config` on `PATH`) or a standalone build (`MINUIT2_DIR`). `fit_txt` was tested with the standalone Minuit2 sources bundled with iminuit 2.33; its ROOT build, which adds the PDF plot, is not yet tested. The original pp ROOT examples were tested with ROOT 6.40.
- Optional: Python 3 with pybind11 (bindings), iminuit and matplotlib.

## Quick start

```bash
make                    # library + examples without ROOT
make check              # regression + validation suite (about 3 s)
./general_pairs         # one curve per pair class -> general_curves.csv

make fit_txt            # with ROOT, or: make fit_txt MINUIT2_DIR=/path/to/minuit2
./fit_txt examples/configs/pp.cfg
./fit_txt examples/configs/pLambda.cfg
```

With CMake: `cmake -S . -B build [-DMINUIT2_DIR=...] && cmake --build build && (cd build && ctest)`.

On the shipped pp data, `fit_txt examples/configs/pp.cfg` gives $R = 2.60 \pm 0.07$ fm (true 2.60), $\alpha = 1.46 \pm 0.05$ (true 1.45), $\lambda = 0.72 \pm 0.03$ (true 0.72), with $\chi^2/{\rm NDF} = 40.5/46$. These are the same as the original `fit_txt_pp`. On the $p\Lambda$ data it gives $R = 1.22 \pm 0.06$ fm (true 1.25), $\alpha = 1.82 \pm 0.16$ (true 1.70), $\lambda = 0.59 \pm 0.04$ (true 0.60).

### Fit configuration

```
pair         = pLambda       # preset (see the list below)
data         = data/example_pLambda_correlation.txt
x_axis       = kstar         # kstar [MeV/c] or qinv = 2k* [GeV/c]
fit_min      = 6
fit_max      = 350
finite_range = 0
output       = fit_pLambda   # writes fit_pLambda_points.csv, fit_pLambda_curve.csv (+ .pdf with ROOT)

# name       start  step   min  max   [fixed]
norm       = 1.0    0.01
lambda     = 0.7    0.02   0.0  1.0
R          = 1.5    0.05   0.3  6.0
alpha      = 1.5    0.02   0.5  2.0
singlet.f0 = 2.88   fixed  # per channel: <channel>.f0, .f0_im, .d0, .d0_im
singlet.d0 = 2.92   fixed
triplet.f0 = 1.66   fixed
triplet.d0 = 3.78   fixed
```

The data file has three columns, `x  C(x)  err`; lines starting with `#` are comments. Setting `<channel>.f0 = 0` switches the strong interaction off in that channel.

### Pair presets

| Preset | Particles | Channels (weight) |
| --- | --- | --- |
| `pp`, `Xi-Xi-`, `LambdaLambda` | identical spin-½ | `singlet` (¼, strong), `triplet` (¾, QS only) |
| `pi+pi+`, `K+K+` | identical spin-0 | `s-wave` (1) |
| `K0sK0s` | identical spin-0 | `s-wave` (½, the K⁰K̄⁰ part, strong), `K0K0` (½, QS only) |
| `pi0pi0` | identical spin-0 | `s-wave` (1), `s-wave-exchange` (from π⁺π⁻) |
| `pLambda` | non-identical spin-½ + spin-½ | `singlet` (¼), `triplet` (¾) |
| `pXi-` | non-identical, attractive | `singlet` (¼), `triplet` (¾), `singlet-exchange`, `triplet-exchange` (from nΞ⁰) |
| `pi+pi-` | non-identical, attractive | `s-wave` (1), `s-wave-exchange` (from π⁰π⁰) |
| `pK-` / `pK+` | non-identical, attractive / repulsive | `s-wave` (1), `s-wave-exchange` (from nK̄⁰) / `s-wave` (1) |

Other pairs: `PairSpec::identical_pair(particle, amplitude)` fills in the spin channels for any spin. `PairSpec::nonidentical_pair(a, b, channels)` takes explicit channels.

The `-exchange` channels contribute only the $|f_x|^2$ term (no interference term, no finite-range term), with weight $w\rho_c$; the default is $w=1$, and `set_exchange_rate(w)` changes it ($w=0$ removes them). The elastic and charge-exchange amplitudes can be set directly with `set_amplitude`, or from isospin amplitudes with `set_isospin_amplitudes(spin_channel, {f_I0, f_I1})` (order of `isospin.labels`: I = 0, 1 for pK⁻ and pΞ⁻, I = 0, 2 for ππ), which sets both. Isospin-built amplitudes get no finite-range term unless you pass `d0_correction`.

Notes on the weights:

- `pi+pi-`: pions are treated as identical isovector bosons, so the s-wave of a π⁺π⁻ pair belongs to the symmetrised charge state, with I = 0 and I = 2 weights ⅔ and ⅓: the elastic amplitude is (2f₀ + f₂)/3 and the charge-exchange amplitude (from π⁰π⁰) is √2(f₂ − f₀)/3. The squared Clebsch–Gordan coefficients of the ordered state |+−⟩, ⅓, ½, ⅙, would halve the strong part. The same holds for any pair of particles from one isospin multiplet (π⁺π⁰, K⁺K⁰, pn, Ξ⁰Ξ⁻).
- `pK-`, `pXi-`: elastic amplitude (f₀ + f₁)/2, charge-exchange amplitude (f₁ − f₀)/2, per spin channel.
- `K0sK0s`: for symmetric K⁰/K̄⁰ production half of the K⁰_S K⁰_S pairs come from K⁰K̄⁰, which interact through f₀(980) and a₀(980); use the amplitude (f_f₀ + f_a₀)/2 in the `s-wave` channel. The other half (K⁰K⁰, K̄⁰K̄⁰) carries only Bose–Einstein correlations.

## Using the library in your own fit

```cpp
#include "fsi_calc.hpp"
using namespace fsi;

// 1. Pair: a preset plus your strong parameters (Lednicky sign: f0 > 0 attractive)
PairSpec pair = PairSpec::preset("pLambda");
pair.set_amplitude("singlet", Amplitude::effective_range({f0_re, f0_im}, d0));   // complex f0 allowed
pair.set_amplitude("triplet", Amplitude::effective_range(f0_b, d0_b));
// pairs with a charge-exchange partner, e.g. p Xi-: elastic + charge-exchange amplitudes from isospin amplitudes
//   PairSpec pxi = PairSpec::preset("pXi-");
//   pxi.set_isospin_amplitudes("singlet", {Amplitude::effective_range(f0_I0, d0_I0), Amplitude::effective_range(f0_I1, d0_I1)});

// 2. Once: kernels on your k* bin centres [MeV/c] (or set_qinv_bins with q_inv = 2k* in GeV/c)
FsiCalculator calc(pair);
calc.set_finite_range(false);              // see the finite-range caveat
calc.set_kstar_bins(kstar_MeV);

// 3. In the chi^2 function (about 2 microseconds per bin)
const Source src = Source::levy(R, alpha);          // or levy2(R1, R2, alpha), levy_product(R1, alpha1, R2, alpha2), or general(fs, D0)
for (std::size_t i = 0; i < calc.num_bins(); ++i) {
    const Components c = calc.evaluate(i, src, lambda);   // c.total, c.core (lambda = 1), c.coulomb, ...
    // chi2 += ...
}
// To fit f0, d0: pass one Amplitude per channel, in pair.channels order:
//   calc.evaluate(i, src, lambda, {Amplitude::effective_range(f0, d0), Amplitude::none(), ...});
```

- `Components::core` is the correlation at $\lambda = 1$, so you can apply your own $\lambda$ decomposition, feed-down and residual corrections.
- `Amplitude::flatte(mR, gamma1, gamma2, m2a, m2b)` gives $f = \hbar c\,\gamma_1/(m_R^2 - s - i\gamma_1 k - i\gamma_2 k_2)$ (MeV units). `Amplitude::callback(f)` takes any complex $f_{\rm strong}(k)$ [fm] with $k$ in fm$^{-1}$.
- `kstar_from_Q2(Q2, m1, m2)` converts $Q^2 = -(p_1-p_2)^2$ to $k^\ast$ for unequal masses, where $Q^2 \neq 4k^{\ast2}$.

The original pp interface (`ppfsi::PPFsiCalculator`, `LevySourceParams`, `StrongParams`) is unchanged, and its results are identical to those of the original pp code.

### Python

```python
import strongcoulomb as sc
pair = sc.PairSpec.preset("pLambda")
pair.set_amplitude("singlet", sc.Amplitude.effective_range(2.88, 2.92))
pair.set_amplitude("triplet", sc.Amplitude.effective_range(1.66, 3.78))
calc = sc.FsiCalculator(pair); calc.finite_range = False
calc.set_kstar_bins(list(kstar))
C = calc.curve(sc.Source.levy(1.25, 1.7), 0.6)          # numpy array over the bins
```

Install with `pip install .` (needs pybind11). See `examples/fit_iminuit.py` for a complete fit.

### Units and conventions

- $k^{\ast}$ in MeV/$c$, $q$ in fm$^{-1}$, $R$, $f_0$, $d_0$ in fm, masses in MeV/$c^2$.
- Lednický sign convention: $f_0 > 0$ for an attractive interaction.
- `set_qinv_bins` uses $q_{\rm inv} = 2k^\ast$, the invariant $\sqrt{-\tilde q^2}$ with $\tilde q = q - (q\cdot P/P^2)P$. For equal masses this equals $\sqrt{-(p_1-p_2)^2}$.
- With $\beta_T>0$, $R$ is the LCMS radius of a source with equal LCMS emission times; the code stretches $R_{\rm out}$ by $\gamma_T$ and averages over pair directions exactly. A spread of relative emission times is not included. As usual, the stationary wave function is used at the PCMS relative position, i.e. the equal-time approximation in the PCMS.

## Performance

On one CPU core of a laptop (Intel i7-1255U), with 50 bins and the default 48 nodes: precomputation takes about 0.06 s for charged pairs and under 1 ms for neutral pairs, and a full curve takes about 0.1 ms (pp 0.12 ms, $p\Xi^-$ with four channels 0.11 ms).

## Citation

If you use this code, please cite:

- M. Nagy, F. Fejes, D. Kincses, M. Csanád, *Coulomb and strong interactions in femtoscopy: a Fourier-space calculation for identical and non-identical pairs*, [arXiv:2612.35081](https://arxiv.org/abs/2612.35081)

The step-by-step derivations of the formulas can be cited separately:

- M. Nagy, F. Fejes, D. Kincses, M. Csanád, *Coulomb and strong final-state interactions in femtoscopy with Lévy sources: detailed derivations*, Zenodo (2026), [doi:10.5281/zenodo.25224710](https://doi.org/10.5281/zenodo.25224710)

The three-dimensional extension for pp pairs, with its own code, is:

- M. Nagy, M. Csanád, *Three-dimensional proton–proton femtoscopy: direction dependence of final-state-interaction effects*, [arXiv:2612.36996](https://arxiv.org/abs/2612.36996) (code: [StrongCoulombFourier3D](https://github.com/csanadm/StrongCoulombFourier3D))

## Previous papers

The method builds on these earlier papers and codes:

- D. Kincses, M. Nagy, M. Csanád, [*Phys. Rev. C* **102**, 064912 (2020)](https://doi.org/10.1103/PhysRevC.102.064912), [arXiv:1912.01381](https://arxiv.org/abs/1912.01381): Coulomb and strong interactions for Lévy sources, numerical ("brute-force") calculation (code: [StrongCoulombLevyBEC](https://github.com/csanadm/StrongCoulombLevyBEC))
- M. Nagy, A. Purzsa, M. Csanád, D. Kincses, [*Eur. Phys. J. C* **83**, 1015 (2023)](https://doi.org/10.1140/epjc/s10052-023-12161-y), [arXiv:2308.10745](https://arxiv.org/abs/2308.10745): the Fourier-space method, one-dimensional, Coulomb interaction only (code: [CoulCorrLevyIntegral](https://github.com/csanadm/CoulCorrLevyIntegral))
- M. Nagy, M. Csanád, D. Kincses, [*Eur. Phys. J. C* **86**, 560 (2026)](https://doi.org/10.1140/epjc/s10052-026-15776-z), [arXiv:2601.19626](https://arxiv.org/abs/2601.19626): the Fourier-space method for non-spherical sources in three dimensions, Coulomb interaction only (code: [FemtoLevy3D](https://github.com/csanadm/FemtoLevy3D))

## License

MIT, see [LICENSE](LICENSE).
