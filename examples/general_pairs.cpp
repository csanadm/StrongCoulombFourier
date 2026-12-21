// Tour of the general-pair API: one correlation function per pair class, written to
// general_curves.csv (plot with examples/plot_general.py).
//
// The strong parameters below are ILLUSTRATIVE (chosen to show each class clearly);
// they are not recommended physics values. Set your own with PairSpec::set_amplitude() or,
// for pairs with a charge-exchange partner, PairSpec::set_isospin_amplitudes().
#include "fsi_calc.hpp"

#include <cstdio>
#include <vector>

using namespace fsi;

int main() {
    struct Entry {
        const char* label;
        PairSpec pair;
        Source src;
        bool finite_range;
    };
    std::vector<Entry> entries;

    // identical charged fermions (default pp 1S0 parameters)
    entries.push_back({"pp", PairSpec::preset("pp"), Source::levy(1.3, 1.6), false});
    // identical charged bosons
    {
        auto p = PairSpec::preset("pi+pi+");
        p.set_amplitude("s-wave", Amplitude::effective_range(-0.06, 0.0));
        entries.push_back({"pi+pi+", p, Source::levy(4.0, 1.4), false});
    }
    // identical neutral fermions
    {
        auto p = PairSpec::preset("LambdaLambda");
        p.set_amplitude("singlet", Amplitude::effective_range(0.8, 3.0));
        entries.push_back({"LambdaLambda", p, Source::levy(1.3, 1.6), false});
    }
    // identical neutral bosons with a Flatte resonance amplitude (f0(980)-like, illustrative couplings);
    // the preset gives the strong s-wave to the K0 K0bar half of the pairs (weight 1/2)
    {
        auto p = PairSpec::preset("K0sK0s");
        p.set_amplitude("s-wave", Amplitude::flatte(980.0, 400.0, 200.0, M_PION, M_PION));
        entries.push_back({"K0sK0s", p, Source::levy(1.5, 1.6), false});
    }
    // non-identical, one neutral: two spin channels
    {
        auto p = PairSpec::preset("pLambda");
        p.set_amplitude("singlet", Amplitude::effective_range(2.88, 2.92));
        p.set_amplitude("triplet", Amplitude::effective_range(1.66, 3.78));
        entries.push_back({"pLambda", p, Source::levy(1.3, 1.6), false});
    }
    // non-identical, attractive Coulomb: elastic and charge-exchange (n Xi0 -> p Xi-) amplitudes of the
    // two spin channels, built from isospin amplitudes (I = 0, 1); complex f0 in one of them
    {
        auto p = PairSpec::preset("pXi-");
        p.set_isospin_amplitudes("singlet", {Amplitude::effective_range(cplx(-1.0, 0.6), 1.0),
                                             Amplitude::effective_range(-0.4, 3.0)});
        p.set_isospin_amplitudes("triplet", {Amplitude::effective_range(0.6, 2.0),
                                             Amplitude::effective_range(0.3, 1.5)});
        entries.push_back({"pXi-", p, Source::levy(1.3, 1.6), false});
    }
    // Coulomb only, attractive vs repulsive
    entries.push_back({"pi+pi- (Coulomb only)", PairSpec::preset("pi+pi-"), Source::levy(4.0, 1.4), false});

    std::vector<double> ks;
    for (int i = 0; i < 120; ++i) ks.push_back(2.0 + 2.5 * i);

    FILE* f = std::fopen("general_curves.csv", "w");
    std::fprintf(f, "pair,kstar_MeV,C,coulomb,interf,strong2\n");  // strong2: all |f|^2 terms, charge exchange included
    for (const auto& e : entries) {
        FsiCalculator calc(e.pair);
        calc.set_finite_range(e.finite_range);
        calc.set_kstar_bins(ks);
        std::printf("%-22s a_B = %8.2f fm, %zu channel(s), eps = %+.2f, C(k*=10) = %.4f\n", e.label,
                    calc.bohr_radius_fm(), e.pair.channels.size(), e.pair.exchange_weight(),
                    calc.evaluate_direct(10.0, e.src).total);
        for (std::size_t i = 0; i < ks.size(); ++i) {
            const auto c = calc.evaluate(i, e.src, 1.0);
            std::fprintf(f, "%s,%.3f,%.6f,%.6f,%.6f,%.6f\n", e.label, ks[i], c.total, c.coulomb, c.interf, c.strong2 + c.exchange);
        }
    }
    std::fclose(f);
    std::printf("Wrote general_curves.csv\n");
    return 0;
}
