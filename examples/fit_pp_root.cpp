// Ready-to-use ROOT + Minuit2 fitting example for measured proton-proton correlations.
// Build with: make fit_pp_root  (requires ROOT with Minuit2 enabled)
//
// Demonstrates:
//   1. Generating a realistic synthetic pp correlation histogram (TH1D) in k* = Q/2 [MeV/c]
//   2. Precomputing the universal Fourier-space FSI kernel table ONCE on the histogram bins
//   3. Fitting (Norm, lambda, R, alpha) — and optionally (f0, d0) — using ROOT::Math::Minimizer("Minuit2")

#include "pp_fsi_calc.hpp"

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TRandom3.h>

#include <cmath>
#include <iostream>
#include <memory>
#include <vector>

int main() {
    using namespace ppfsi;

    // 1. Setup histogram binning: k* in [4, 200] MeV/c (49 bins of 4 MeV/c)
    const int nbins = 49;
    const double k_min = 4.0;
    const double k_max = 200.0;
    TH1D h_pp("h_pp", "Proton-proton correlation function;k* [MeV/c];C_{2}(k*)", nbins, k_min, k_max);

    std::vector<double> k_centers(nbins);
    for (int i = 0; i < nbins; ++i) {
        k_centers[i] = h_pp.GetBinCenter(i + 1);
    }

    // 2. Precompute universal FSI kernels ONCE for all histogram bins
    PPFsiCalculator calc(M_PROTON, PairType::ProtonProton, 40);
    calc.precompute_bins(k_centers);

    // 3. Generate synthetic pp data (replace this block with loading your measured TH1D!)
    const double true_norm   = 1.00;
    const double true_lambda = 0.72;
    const double true_R      = 2.60;   // fm
    const double true_alpha  = 1.45;
    const double true_betaT  = 0.00;   // set > 0 if fitting LCMS radius in PCMS
    const StrongParams true_sp{F0_PP_DEFAULT, D0_PP_DEFAULT, true};

    TRandom3 rng(42);
    for (int i = 0; i < nbins; ++i) {
        const double k_MeV = k_centers[i];
        const double c_true = true_norm * calc.evaluate_bin(
            i, LevySourceParams{true_R, true_alpha, true_lambda, true_betaT}, true_sp);
        // Realistic statistical error (~1/k* scaling from phase-space volume)
        const double err = 0.004 * (50.0 / k_MeV);
        h_pp.SetBinContent(i + 1, rng.Gaus(c_true, err));
        h_pp.SetBinError(i + 1, err);
    }

    // 4. Define chi^2 objective function for Minuit2
    // Parameters: [0]=Norm, [1]=lambda, [2]=R [fm], [3]=alpha, [4]=f0 [fm], [5]=d0 [fm]
    const int fit_bin_min = 1;      // adjust to exclude lowest k* bins if needed
    const int fit_bin_max = nbins;

    auto chi2_fn = [&](const double* par) -> double {
        const double norm = par[0];
        const LevySourceParams src{par[2], par[3], par[1], true_betaT};
        const StrongParams sp{par[4], par[5], true};

        double chi2 = 0.0;
        for (int b = fit_bin_min; b <= fit_bin_max; ++b) {
            const double y = h_pp.GetBinContent(b);
            const double e = h_pp.GetBinError(b);
            if (e <= 0.0) continue;
            const double model = norm * calc.evaluate_bin(static_cast<std::size_t>(b - 1), src, sp);
            const double r = (y - model) / e;
            chi2 += r * r;
        }
        return chi2;
    };

    // 5. Run Minuit2 Migrad + Hesse
    std::unique_ptr<ROOT::Math::Minimizer> min(
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    min->SetMaxFunctionCalls(10000);
    min->SetTolerance(1e-4);
    min->SetPrintLevel(1);

    ROOT::Math::Functor f(chi2_fn, 6);
    min->SetFunction(f);

    min->SetLimitedVariable(0, "Norm",   1.00, 0.01, 0.5, 1.5);
    min->SetLimitedVariable(1, "lambda", 0.80, 0.02, 0.05, 1.5);
    min->SetLimitedVariable(2, "R",      2.00, 0.10, 0.5, 15.0);
    min->SetLimitedVariable(3, "alpha",  1.80, 0.05, 0.5, 2.0);
    // Fix f0, d0 to standard pp values (or call SetLimitedVariable to fit them too!)
    min->SetFixedVariable(4, "f0", F0_PP_DEFAULT);
    min->SetFixedVariable(5, "d0", D0_PP_DEFAULT);

    min->Minimize();
    min->Hesse();

    const double* xs = min->X();
    const double* es = min->Errors();
    const int ndf = (fit_bin_max - fit_bin_min + 1) - min->NFree();

    std::cout << "\n=== Minuit2 Fit Results ===\n";
    std::cout << "chi2 / NDF = " << min->MinValue() << " / " << ndf << "\n";
    std::cout << "Norm   = " << xs[0] << " +/- " << es[0] << " (true: " << true_norm   << ")\n";
    std::cout << "lambda = " << xs[1] << " +/- " << es[1] << " (true: " << true_lambda << ")\n";
    std::cout << "R [fm] = " << xs[2] << " +/- " << es[2] << " (true: " << true_R      << ")\n";
    std::cout << "alpha  = " << xs[3] << " +/- " << es[3] << " (true: " << true_alpha  << ")\n";

    // 6. Save diagnostic plot
    TCanvas c("c_pp", "pp Levy FSI fit", 800, 600);
    h_pp.SetMarkerStyle(20);
    h_pp.Draw("E1");

    TGraph g_fit(nbins);
    LevySourceParams fit_src{xs[2], xs[3], xs[1], true_betaT};
    StrongParams fit_sp{xs[4], xs[5], true};
    for (int i = 0; i < nbins; ++i) {
        g_fit.SetPoint(i, k_centers[i], xs[0] * calc.evaluate_bin(i, fit_src, fit_sp));
    }
    g_fit.SetLineColor(kRed + 1);
    g_fit.SetLineWidth(2);
    g_fit.Draw("L SAME");

    c.SaveAs("pp_fit_example.pdf");
    return 0;
}
