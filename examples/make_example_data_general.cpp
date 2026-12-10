// Writes a synthetic p-Lambda correlation function with known parameters
// (x = k* in MeV/c), for the generic fitter example examples/configs/pLambda.cfg.
//
// True values: R = 1.25 fm, alpha = 1.70, lambda = 0.60, norm = 1.
// Strong parameters (illustrative, of the size of effective-range sets used in p-Lambda analyses):
//   singlet f0 = 2.88 fm, d0 = 2.92 fm;  triplet f0 = 1.66 fm, d0 = 3.78 fm.
// The finite-range (d0) correction is switched off: at R = 1.25 fm the D(0) approximation
// is outside its range of validity (see README).
#include "fsi_calc.hpp"

#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

int main(int argc, char** argv) {
    using namespace fsi;
    const char* path = (argc > 1) ? argv[1] : "data/example_pLambda_correlation.txt";
    PairSpec pair = PairSpec::preset("pLambda");
    pair.set_amplitude("singlet", Amplitude::effective_range(2.88, 2.92));
    pair.set_amplitude("triplet", Amplitude::effective_range(1.66, 3.78));
    FsiCalculator calc(pair);
    calc.set_finite_range(false);
    std::vector<double> ks;
    for (double k = 6.0; k <= 350.0; k += 8.0) ks.push_back(k);
    calc.set_kstar_bins(ks);
    const Source src = Source::levy(1.25, 1.70);

    std::mt19937 rng(20261210);
    std::normal_distribution<double> gauss(0.0, 1.0);
    FILE* f = std::fopen(path, "w");
    if (!f) return 1;
    std::fprintf(f, "# Synthetic p-Lambda correlation function (make_example_data_general.cpp)\n");
    std::fprintf(f, "# true: R = 1.25 fm, alpha = 1.70, lambda = 0.60, norm = 1, finite_range = 0\n");
    std::fprintf(f, "# singlet f0 = 2.88 d0 = 2.92 fm, triplet f0 = 1.66 d0 = 3.78 fm (illustrative)\n");
    std::fprintf(f, "# k* [MeV/c]   C(k*)   err\n");
    for (std::size_t i = 0; i < ks.size(); ++i) {
        const double err = 0.008 + 0.05 * std::exp(-ks[i] / 30.0);
        const double c = calc.C(i, src, 0.60) + err * gauss(rng);
        std::fprintf(f, "  %7.2f   %.5f   %.5f\n", ks[i], c, err);
    }
    std::fclose(f);
    std::printf("Wrote %s (%zu points)\n", path, ks.size());
    return 0;
}
