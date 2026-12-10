// Regression dump through the original ppfsi API (as in the original pp code).
// The same program is compiled against the current library by `make check`;
// its output must reproduce tests/regression/baseline_ppfsi.csv to 1e-10 (relative).
#include "pp_fsi_calc.hpp"

#include <cmath>
#include <cstdio>
#include <vector>

using namespace ppfsi;

int main() {
    std::vector<double> kbins;
    for (double k : {2.0, 6.0, 16.0, 36.0, 80.0, 200.0, 350.0}) kbins.push_back(k);

    struct PT { PairType t; double m; const char* name; };
    const PT types[] = {{PairType::ProtonProton, M_PROTON, "pp"},
                        {PairType::IdenticalBoson, M_PION, "pipi"},
                        {PairType::IdenticalBoson, M_KAON, "KK"},
                        {PairType::NonIdentical, M_PROTON, "nonid"}};
    const LevySourceParams srcs[] = {{1.0, 1.0, 1.0, 0.0}, {2.6, 1.45, 0.72, 0.0}, {2.0, 1.4, 0.9, 0.5}};
    const StrongParams sps[] = {{7.82, 2.77, true}, {7.82, 2.77, false}, {-1.3, 0.5, true}};

    std::printf("type,src,sp,k_MeV,C_total,C_coulomb,C_interf,C_strong2,C_effrange\n");
    for (const auto& pt : types) {
        PPFsiCalculator calc(pt.m, pt.t, 40);
        calc.precompute_bins(kbins);
        for (int is = 0; is < 3; ++is)
            for (int ip = 0; ip < 3; ++ip)
                for (std::size_t i = 0; i < calc.num_bins(); ++i) {
                    const auto b = calc.evaluate_bin_breakdown(i, srcs[is], sps[ip]);
                    std::printf("%s,%d,%d,%.6g,%.13g,%.13g,%.13g,%.13g,%.13g\n", pt.name, is, ip, kbins[i],
                                b.C_total, b.C_coulomb, b.C_interf, b.C_strong2, b.C_effrange);
                }
        // general source (Cauchy-like, alpha = 1) and direct evaluation
        auto fs = [](double q) { return std::exp(-q * 1.7); };
        for (std::size_t i = 0; i < calc.num_bins(); ++i) {
            const auto b = calc.evaluate_bin_general(i, fs, PPFsiCalculator::levy_D0(1.7, 1.0), 0.8, sps[0]);
            std::printf("%s,general,0,%.6g,%.13g,%.13g,%.13g,%.13g,%.13g\n", pt.name, kbins[i],
                        b.C_total, b.C_coulomb, b.C_interf, b.C_strong2, b.C_effrange);
        }
        for (double k : {3.0, 33.0, 133.0}) {
            const auto b = calc.evaluate_direct(k, srcs[1], sps[0]);
            std::printf("%s,direct,0,%.6g,%.13g,%.13g,%.13g,%.13g,%.13g\n", pt.name, k,
                        b.C_total, b.C_coulomb, b.C_interf, b.C_strong2, b.C_effrange);
        }
        std::printf("%s,bohr,0,0,%.13g,0,0,0,0\n", pt.name, calc.bohr_radius_fm());
    }
    for (double q : {0.01, 0.3, 1.0, 5.0})
        std::printf("levy_fs,0,0,%.6g,%.13g,%.13g,0,0,0\n", q, PPFsiCalculator::levy_fs(q, 2.0, 1.3, 0.0),
                    PPFsiCalculator::levy_fs(q, 2.0, 1.3, 0.6));
    std::printf("levy_D0,0,0,0,%.13g,%.13g,0,0,0\n", PPFsiCalculator::levy_D0(2.0, 1.3, 0.0),
                PPFsiCalculator::levy_D0(2.0, 1.3, 0.6));
    return 0;
}
