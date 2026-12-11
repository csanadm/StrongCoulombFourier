// Table 4 of the paper, library step. Build and run in paper/:
//   g++ -O2 -std=c++17 -I../include fr_scan_driver.cpp ../src/fsi_calc.cpp -o fr_scan_driver && ./fr_scan_driver
// Finite-range validity scan: pp, lambda = 1, f0 = 7.82 fm, d0 = 2.77 fm, finite-range term on.
// Levy sources on an (alpha, R) grid; writes ll_scan.csv for fr_scan.py.
#include "fsi_calc.hpp"
#include <cstdio>
#include <vector>
using namespace fsi;
int main() {
    std::vector<double> alphas = {1.0, 1.2, 1.4, 1.6, 1.8, 2.0};
    std::vector<double> Rs = {1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0, 8.0};
    std::vector<double> ks;
    for (int i = 0; i < 40; ++i) ks.push_back(4.0 + 2.0 * i);   // 4 ... 82 MeV/c
    FsiCalculator calc(PairSpec::preset("pp"));
    calc.set_finite_range(true);
    calc.set_kstar_bins(ks);
    FILE* f = std::fopen("ll_scan.csv", "w");
    std::fprintf(f, "alpha,R,kstar_MeV,total,coulomb,interf,strong2,effrange\n");
    for (double a : alphas) for (double R : Rs) {
        const Source s = Source::levy(R, a);
        for (std::size_t i = 0; i < ks.size(); ++i) {
            const auto c = calc.evaluate(i, s, 1.0);
            std::fprintf(f, "%.2f,%.2f,%.1f,%.8f,%.8f,%.8f,%.8f,%.8f\n", a, R, ks[i], c.total, c.coulomb, c.interf, c.strong2, c.effrange);
        }
    }
    std::fclose(f);
}
