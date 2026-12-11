// Fig. 2 of the paper (pp_alpha_R_scan.pdf), data step. Build and run in paper/:
//   g++ -O2 -std=c++17 -I../include alpha_R_scan_driver.cpp ../src/fsi_calc.cpp -o alpha_R_scan_driver && ./alpha_R_scan_driver
// pp correlation functions for the alpha / R scan figure: lambda = 1, f0 = 7.82 fm, d0 = 2.77 fm
// (library pp preset), finite-range term on. All (alpha, R) are above the 5% finite-range limits
// of the paper's Table 4. Writes alpha_scan.csv: scan, alpha, R, k*, total, coulomb.
#include "fsi_calc.hpp"
#include <cstdio>
#include <vector>
using namespace fsi;
int main() {
    std::vector<double> ks;
    for (int i = 0; i < 233; ++i) ks.push_back(4.0 + 0.5 * i);   // 4 ... 120 MeV/c, 0.5 MeV/c steps
    FsiCalculator calc(PairSpec::preset("pp"));
    calc.set_finite_range(true);
    calc.set_kstar_bins(ks);
    FILE* f = std::fopen("alpha_scan.csv", "w");
    std::fprintf(f, "scan,alpha,R,kstar_MeV,total,coulomb\n");
    auto run = [&](const char* scan, double a, double R) {
        const Source s = Source::levy(R, a);
        for (std::size_t i = 0; i < ks.size(); ++i) {
            const auto c = calc.evaluate(i, s, 1.0);
            std::fprintf(f, "%s,%.2f,%.2f,%.1f,%.8f,%.8f\n", scan, a, R, ks[i], c.total, c.coulomb);
        }
    };
    for (double a : {1.0, 1.2, 1.4, 1.6, 1.8, 2.0}) run("alpha", a, 4.5);
    for (double R : {3.5, 4.0, 4.5, 5.0, 5.5, 6.0}) run("R", 1.4, R);
    std::fclose(f);
}
