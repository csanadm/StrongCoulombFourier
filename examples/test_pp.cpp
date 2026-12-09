#include "pp_fsi_calc.hpp"

#include <chrono>
#include <iomanip>
#include <iostream>
#include <vector>

int main() {
    using namespace ppfsi;

    PPFsiCalculator calc(M_PROTON, PairType::ProtonProton, 40);

    // Typical experimental pp k* = Q/2 grid (50 bins from 4 to 200 MeV/c)
    std::vector<double> k_bins;
    for (int i = 0; i < 50; ++i) {
        k_bins.push_back(4.0 + 4.0 * i);
    }

    auto t0 = std::chrono::steady_clock::now();
    calc.precompute_bins(k_bins);
    auto t1 = std::chrono::steady_clock::now();
    const double precomp_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::cout << "Precomputed " << k_bins.size() << " k* bins (40 GL nodes) in "
              << std::fixed << std::setprecision(2) << precomp_ms << " ms.\n\n";

    StrongParams sp; // f0 = 7.82 fm, d0 = 2.77 fm, include_eff_range = true

    auto print_curve = [&](const char* title, const LevySourceParams& src) {
        std::cout << "=== " << title << " ===\n";
        std::cout << std::setw(10) << "k* [MeV/c]"
                  << std::setw(10) << "Q [MeV/c]"
                  << std::setw(10) << "C2_tot"
                  << std::setw(10) << "C_coul"
                  << std::setw(10) << "C_int"
                  << std::setw(10) << "C_sq"
                  << std::setw(10) << "C_eff" << "\n";
        std::cout << std::fixed << std::setprecision(5);
        for (std::size_t idx : {0u, 1u, 2u, 3u, 4u, 5u, 7u, 9u, 14u, 19u, 29u, 49u}) {
            const auto br = calc.evaluate_bin_breakdown(idx, src, sp);
            const double k_MeV = calc.bin(idx).k_MeV;
            std::cout << std::setw(10) << std::setprecision(1) << k_MeV
                      << std::setw(10) << 2.0 * k_MeV
                      << std::setprecision(5)
                      << std::setw(10) << br.C_total
                      << std::setw(10) << br.C_coulomb
                      << std::setw(10) << br.C_interf
                      << std::setw(10) << br.C_strong2
                      << std::setw(10) << br.C_effrange << "\n";
        }
        std::cout << "\n";
    };

    print_curve("pp Gaussian (R = 2.0 fm, alpha = 2.0, lambda = 1.0)",
                LevySourceParams{2.0, 2.0, 1.0, 0.0});
    print_curve("pp Levy (R = 3.0 fm, alpha = 1.4, lambda = 1.0)",
                LevySourceParams{3.0, 1.4, 1.0, 0.0});
    print_curve("pp Levy boosted LCMS->PCMS (R_LCMS = 3.0 fm, alpha = 1.4, beta_T = 0.7)",
                LevySourceParams{3.0, 1.4, 1.0, 0.7});

    // Benchmark cached evaluation speed (simulating 1000 Minuit2 iterations over 50 bins)
    LevySourceParams src{2.5, 1.5, 0.85, 0.0};
    double sink = 0.0;
    const int n_iters = 1000;
    auto b0 = std::chrono::steady_clock::now();
    for (int it = 0; it < n_iters; ++it) {
        src.R = 2.0 + 1e-4 * it;
        for (std::size_t i = 0; i < calc.num_bins(); ++i) {
            sink += calc.evaluate_bin(i, src, sp);
        }
    }
    auto b1 = std::chrono::steady_clock::now();
    const double us_per_curve = std::chrono::duration<double, std::micro>(b1 - b0).count() / n_iters;
    std::cout << "Benchmark: " << std::fixed << std::setprecision(2) << us_per_curve
              << " us per full 50-bin curve evaluation (checksum=" << sink << ")\n";
    return 0;
}
