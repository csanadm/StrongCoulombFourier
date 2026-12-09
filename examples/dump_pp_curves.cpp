// Standalone C++17 CSV generator (no ROOT needed).
// Build & run:  make dump_pp_curves && ./dump_pp_curves
// Then plot with:  python3 examples/plot_pp.py

#include "pp_fsi_calc.hpp"

#include <fstream>
#include <iomanip>
#include <iostream>
#include <vector>

int main() {
    using namespace ppfsi;

    const int npts = 80;
    std::vector<double> k_grid(npts);
    for (int i = 0; i < npts; ++i) {
        k_grid[i] = 2.0 + 2.0 * i; // 2 .. 160 MeV/c
    }

    PPFsiCalculator calc(M_PROTON, PairType::ProtonProton, 40);
    calc.precompute_bins(k_grid);

    const StrongParams sp{F0_PP_DEFAULT, D0_PP_DEFAULT, true};

    std::ofstream out("pp_curves.csv");
    out << "k_MeV,"
        << "R3_a1.0,R3_a1.2,R3_a1.5,R3_a1.8,R3_a2.0,R3_a1.5_coul,"
        << "a1.4_R2.0,a1.4_R3.0,a1.4_R4.0,a1.4_R6.0\n";
    out << std::fixed << std::setprecision(6);

    for (int i = 0; i < npts; ++i) {
        out << k_grid[i]
            << "," << calc.evaluate_bin(i, {3.0, 1.0, 1.0, 0.0}, sp)
            << "," << calc.evaluate_bin(i, {3.0, 1.2, 1.0, 0.0}, sp)
            << "," << calc.evaluate_bin(i, {3.0, 1.5, 1.0, 0.0}, sp)
            << "," << calc.evaluate_bin(i, {3.0, 1.8, 1.0, 0.0}, sp)
            << "," << calc.evaluate_bin(i, {3.0, 2.0, 1.0, 0.0}, sp)
            << "," << calc.evaluate_bin_breakdown(i, {3.0, 1.5, 1.0, 0.0}, sp).C_coulomb
            << "," << calc.evaluate_bin(i, {2.0, 1.4, 1.0, 0.0}, sp)
            << "," << calc.evaluate_bin(i, {3.0, 1.4, 1.0, 0.0}, sp)
            << "," << calc.evaluate_bin(i, {4.0, 1.4, 1.0, 0.0}, sp)
            << "," << calc.evaluate_bin(i, {6.0, 1.4, 1.0, 0.0}, sp)
            << "\n";
    }
    std::cout << "Wrote pp_curves.csv (" << npts << " points).\n";
    return 0;
}
