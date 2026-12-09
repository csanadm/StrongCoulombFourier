// ROOT + Minuit2 example: fit a pp correlation function read from a text file.
//
// Build:  make fit_txt_pp          (needs ROOT with Minuit2; root-config on PATH)
// Run:    ./fit_txt_pp [data_file] [q_min_GeV] [q_max_GeV]
//         default: data/example_pp_correlation.txt, 0.008 < q_inv < 0.400 GeV/c
//
// Input format: one point per line, "q_inv[GeV/c]  C  err"; lines starting with '#' are comments.
// Here q_inv = 2 k*, with k* the momentum of one proton in the pair rest frame.
//
// Output: Minuit2 results for a Gaussian (alpha = 2 fixed) and a Levy (alpha free) fit,
//         and the plot fit_txt_pp.pdf.
//
// The fit parameters are Norm, lambda, R [fm], alpha, f0 [fm], d0 [fm].
// f0 and d0 are fixed to the default pp values; to fit them, change SetFixedVariable to
// SetLimitedVariable below. Note that the default Lednicky-Lyuboshitz d0 term uses D(r=0)
// and is accurate only for R >~ 2 fm and alpha >~ 1.4 (see README).

#include "pp_fsi_calc.hpp"

#include <Math/Factory.h>
#include <Math/Functor.h>
#include <Math/Minimizer.h>
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TStyle.h>

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct DataPoint {
    double q_inv_GeV;  // q_inv = 2 k* [GeV/c]
    double cf;
    double err;
};

static std::vector<DataPoint> load_txt(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open data file: " + path);
    std::vector<DataPoint> pts;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        DataPoint p{};
        if (iss >> p.q_inv_GeV >> p.cf >> p.err) pts.push_back(p);
    }
    return pts;
}

struct FitResult {
    double par[6];
    double err[6];
    double chi2;
    int ndf;
};

// Fits Norm * C2(k*) to the points with q_min <= q_inv <= q_max.
// calc must have been precomputed on k* = 500 * q_inv [MeV/c] of all points, in file order.
static FitResult run_fit(const std::vector<DataPoint>& pts, const ppfsi::PPFsiCalculator& calc,
                         bool fix_gaussian, double q_min, double q_max, double beta_T) {
    using namespace ppfsi;

    int n_used = 0;
    for (const auto& p : pts)
        if (p.q_inv_GeV >= q_min && p.q_inv_GeV <= q_max && p.err > 0.0) ++n_used;

    auto chi2_fn = [&](const double* par) -> double {
        const LevySourceParams src{par[2], par[3], par[1], beta_T};
        const StrongParams sp{par[4], par[5], true};
        double chi2 = 0.0;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            if (pts[i].q_inv_GeV < q_min || pts[i].q_inv_GeV > q_max || pts[i].err <= 0.0) continue;
            const double r = (pts[i].cf - par[0] * calc.evaluate_bin(i, src, sp)) / pts[i].err;
            chi2 += r * r;
        }
        return chi2;
    };

    std::unique_ptr<ROOT::Math::Minimizer> min(ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    min->SetMaxFunctionCalls(10000);
    min->SetTolerance(1e-4);
    min->SetPrintLevel(0);
    ROOT::Math::Functor f(chi2_fn, 6);
    min->SetFunction(f);

    min->SetLimitedVariable(0, "Norm",   1.00, 0.005, 0.80, 1.20);
    min->SetLimitedVariable(1, "lambda", 0.80, 0.02,  0.05, 1.50);
    min->SetLimitedVariable(2, "R",      3.00, 0.05,  0.50, 15.0);
    if (fix_gaussian) min->SetFixedVariable(3, "alpha", 2.0);
    else              min->SetLimitedVariable(3, "alpha", 1.70, 0.05, 0.50, 2.00);
    // To fit the strong-interaction parameters, replace these two lines by e.g.
    //   min->SetLimitedVariable(4, "f0", F0_PP_DEFAULT, 0.1, 0.0, 20.0);
    //   min->SetLimitedVariable(5, "d0", D0_PP_DEFAULT, 0.1, 0.0, 10.0);
    min->SetFixedVariable(4, "f0", F0_PP_DEFAULT);
    min->SetFixedVariable(5, "d0", D0_PP_DEFAULT);

    min->Minimize();
    min->Hesse();

    FitResult res{};
    for (int i = 0; i < 6; ++i) {
        res.par[i] = min->X()[i];
        res.err[i] = min->Errors()[i];
    }
    res.chi2 = min->MinValue();
    res.ndf = n_used - static_cast<int>(min->NFree());
    return res;
}

static void print_result(const std::string& label, const FitResult& r) {
    const char* names[6] = {"Norm", "lambda", "R [fm]", "alpha", "f0 [fm]", "d0 [fm]"};
    std::cout << "=== " << label << " ===\n" << std::fixed << std::setprecision(4)
              << "  chi2/NDF = " << r.chi2 << " / " << r.ndf << "\n";
    for (int i = 0; i < 6; ++i)
        std::cout << "  " << std::left << std::setw(8) << names[i] << std::right << " = " << r.par[i]
                  << " +/- " << r.err[i] << "\n";
    std::cout << "\n";
}

int main(int argc, char** argv) {
    using namespace ppfsi;

    const std::string path = (argc > 1) ? argv[1] : "data/example_pp_correlation.txt";
    const double q_min = (argc > 2) ? std::atof(argv[2]) : 0.008;
    const double q_max = (argc > 3) ? std::atof(argv[3]) : 0.400;
    const double beta_T = 0.0;  // set > 0 for a source given in LCMS (see README)

    const auto pts = load_txt(path);
    std::cout << "Loaded " << pts.size() << " points from " << path << "; fitting "
              << q_min << " <= q_inv <= " << q_max << " GeV/c.\n\n";

    // Precompute the source-independent kernels once, on k* = q_inv / 2 of every point
    PPFsiCalculator calc(M_PROTON, PairType::ProtonProton, 40);
    std::vector<double> k_MeV;
    for (const auto& p : pts) k_MeV.push_back(500.0 * p.q_inv_GeV);
    calc.precompute_bins(k_MeV);

    const FitResult gfit = run_fit(pts, calc, true, q_min, q_max, beta_T);
    const FitResult lfit = run_fit(pts, calc, false, q_min, q_max, beta_T);
    print_result("Gaussian fit (alpha = 2)", gfit);
    print_result("Levy fit (alpha free)", lfit);

    // Smooth curves on a fine k* grid for the plot
    PPFsiCalculator fine(M_PROTON, PairType::ProtonProton, 40);
    std::vector<double> k_fine;
    for (double k = 4.0; k <= 500.0 * q_max + 1e-9; k += 1.0) k_fine.push_back(k);  // k* >= 4 MeV/c (see README)
    fine.precompute_bins(k_fine);
    auto curve = [&](const FitResult& r) {
        auto* g = new TGraph(static_cast<int>(k_fine.size()));
        const LevySourceParams src{r.par[2], r.par[3], r.par[1], beta_T};
        const StrongParams sp{r.par[4], r.par[5], true};
        for (std::size_t i = 0; i < k_fine.size(); ++i)
            g->SetPoint(static_cast<int>(i), 2.0 * k_fine[i] / 1000.0, r.par[0] * fine.evaluate_bin(i, src, sp));
        return g;
    };

    gStyle->SetOptStat(0);
    TCanvas c("c_fit_txt_pp", "pp correlation fit", 820, 600);
    gPad->SetLeftMargin(0.12);
    gPad->SetRightMargin(0.04);
    double ymax = 0.0;
    for (const auto& p : pts) ymax = std::max(ymax, p.cf + p.err);
    TH1F* frame = gPad->DrawFrame(0.0, 0.0, q_max, 1.15 * ymax, ";q_{inv} (GeV/c);C_{2}(q_{inv})");
    frame->GetYaxis()->SetTitleOffset(1.2);
    TLine one(0.0, 1.0, q_max, 1.0);
    one.SetLineStyle(2);
    one.SetLineColor(kGray + 1);
    one.Draw();

    TGraphErrors gdata(static_cast<int>(pts.size()));
    for (std::size_t i = 0; i < pts.size(); ++i) {
        gdata.SetPoint(static_cast<int>(i), pts[i].q_inv_GeV, pts[i].cf);
        gdata.SetPointError(static_cast<int>(i), 0.0, pts[i].err);
    }
    gdata.SetMarkerStyle(20);
    gdata.SetMarkerSize(0.8);
    gdata.Draw("P SAME");

    TGraph* gl = curve(lfit);
    gl->SetLineColor(kRed + 1);
    gl->SetLineWidth(2);
    gl->Draw("L SAME");
    TGraph* gg = curve(gfit);
    gg->SetLineColor(kBlue + 1);
    gg->SetLineStyle(2);
    gg->SetLineWidth(2);
    gg->Draw("L SAME");

    // Legend: fitted parameters and fit quality for both models
    TLegend leg(0.40, 0.60, 0.94, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.AddEntry(&gdata, "data", "p");
    leg.AddEntry(gl, Form("Levy: R = %.2f fm, #alpha = %.2f, #lambda = %.2f", lfit.par[2], lfit.par[3], lfit.par[1]), "l");
    leg.AddEntry(static_cast<TObject*>(nullptr), Form("#chi^{2}/NDF = %.1f/%d", lfit.chi2, lfit.ndf), "");
    leg.AddEntry(gg, Form("Gauss: R = %.2f fm, #lambda = %.2f", gfit.par[2], gfit.par[1]), "l");
    leg.AddEntry(static_cast<TObject*>(nullptr), Form("#chi^{2}/NDF = %.1f/%d", gfit.chi2, gfit.ndf), "");
    leg.Draw();

    c.SaveAs("fit_txt_pp.pdf");
    std::cout << "Saved fit_txt_pp.pdf\n";
    return 0;
}
