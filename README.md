# `pp_levy_fsi` — Minimal C++ / ROOT / Minuit2 Package for Proton–Proton Lévy Femtoscopy

Fourier-space calculation of two-particle correlation functions incorporating **Coulomb + $s$-wave strong ($f_0, d_0$) final-state interactions** and the **Lednický–Lyuboshitz finite-range ($d_0$) correction**, valid for **proton–proton ($pp$)**, identical-boson ($\pi^\pm\pi^\pm, K^\pm K^\pm$), and non-identical charged pairs with Lévy-stable (or arbitrary) source distributions.

Combines:
- Kincses, Nagy, Csanád, *Phys. Rev. C* **102**, 064912 (2020) [`arXiv:1912.01381`]
- Nagy, Purzsa, Csanád, Kincses, *Eur. Phys. J. C* **83**, 1015 (2023) [`arXiv:2308.10745`]
- Nagy, Csanád, Kincses, *Eur. Phys. J. C* **86**, 560 (2026) [`arXiv:2601.19626`]
- Nagy, Fejes, Kincses, Csanád, arXiv:XXXX.XXXXX

## Directory Layout

- `include/pp_fsi_calc.hpp` — Public API (`PPFsiCalculator`, `LevySourceParams`, `StrongParams`, `PairType`)
- `src/pp_fsi_calc.cpp` — Self-contained C++17 implementation (no Boost or external math libraries required)
- `examples/test_pp.cpp` — Standalone verification & speed benchmark (no ROOT needed)
- `examples/fit_pp_root.cpp` — Ready-to-use ROOT + Minuit2 fitting example (`TH1D` + `ROOT::Math::Minimizer`)
- `Makefile` — Builds `test_pp` and (when ROOT is available) `fit_pp_root`

## Quick Start

### 1. Build & Run Standalone C++17 Verification + Benchmark
```bash
make test
```
Typical performance (40 Gauss–Legendre nodes, 50 $k^*$ bins):
- One-time kernel precomputation: ~0.9 s
- Full 50-bin curve evaluation during fitting: **~210 µs** (~4,700 $\chi^2$ calls/sec)

### 2. Build & Run ROOT + Minuit2 Fit Example
With ROOT sourced in your environment (`root-config` on `PATH`):
```bash
make fit_pp_root
./fit_pp_root
```

## Minimal Usage Pattern in a Fitting Script

```cpp
#include "pp_fsi_calc.hpp"

using namespace ppfsi;

// 1. Create calculator and precompute universal kernels ONCE on your histogram k* bins [MeV/c]
PPFsiCalculator calc(M_PROTON, PairType::ProtonProton, 40);
calc.precompute_bins(k_bin_centers_MeV);

// 2. Inside your Minuit2 chi^2 function (microseconds per curve!):
LevySourceParams src{R_fm, alpha, lambda, beta_T};
StrongParams sp{f0_fm, d0_fm, /*include_eff_range=*/true};
for (size_t i = 0; i < calc.num_bins(); ++i) {
    double model = norm * calc.evaluate_bin(i, src, sp);
    // accumulate chi^2...
}
```
