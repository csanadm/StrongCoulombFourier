// Fig. 3 of the paper (pp_exact_vs_LL.pdf), library step. Build and run in paper/:
//   g++ -O2 -std=c++17 -I../include finite_range_driver.cpp ../src/fsi_calc.cpp -o finite_range_driver && ./finite_range_driver
// pp, lambda = 1, f0 = 7.82 fm, d0 = 2.77 fm (library defaults), finite-range term on.
// Columns: source, k*, total (Eq. master incl. finite-range term), coulomb (Coulomb + FD only),
// interf, strong2, effrange.
#include "fsi_calc.hpp"
#include <cstdio>
#include <vector>
using namespace fsi;
int main() {
    struct S { const char* name; Source src; };
    std::vector<S> srcs = {{"gauss_R1.2", Source::levy(1.2, 2.0)},
                           {"gauss_R2",   Source::levy(2.0, 2.0)},
                           {"cauchy_R2",  Source::levy(2.0, 1.0)}};
    std::vector<double> ks;
    for (int i = 0; i < 60; ++i) ks.push_back(2.0 + 2.0 * i);   // 2 ... 120 MeV/c
    auto pair = PairSpec::preset("pp");
    FsiCalculator calc(pair);
    calc.set_finite_range(true);
    calc.set_kstar_bins(ks);
    std::printf("a_B = %.4f fm\n", calc.bohr_radius_fm());
    FILE* f = std::fopen("ll_curves.csv", "w");
    std::fprintf(f, "source,kstar_MeV,total,coulomb,interf,strong2,effrange\n");
    for (const auto& s : srcs)
        for (std::size_t i = 0; i < ks.size(); ++i) {
            const auto c = calc.evaluate(i, s.src, 1.0);
            std::fprintf(f, "%s,%.3f,%.8f,%.8f,%.8f,%.8f,%.8f\n", s.name, ks[i], c.total, c.coulomb, c.interf, c.strong2, c.effrange);
        }
    std::fclose(f);
    return 0;
}
