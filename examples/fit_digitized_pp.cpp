// Individual ROOT + Minuit2 fit macro for the two digitized pp correlation datasets:
//   - pp_reconstruction.txt  (red filled circles)
//   - pp_simulation.txt      (blue open circles)
//
// Drop this file into pp_levy_fsi/examples/fit_digitized_pp.cpp and build with:
//   g++ -O3 -std=c++17 -Iinclude examples/fit_digitized_pp.cpp src/pp_fsi_calc.o \
//       $(root-config --cflags --libs) -lMinuit2 -o fit_digitized_pp
//
// Run:
//   ./fit_digitized_pp pp_reconstruction.txt pp_simulation.txt
//
// Output:
//   - Prints Minuit2 fit results (both Gaussian alpha=2 and Levy alpha free) for both datasets
//   - Saves comparison plot to fit_digitized_pp.pdf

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
#include <TStyle.h>

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct DataPoint {
    double q_inv_GeV;  // q_inv = 2 * k* [GeV/c]
    double cf;
    double err;
};

static std::vector<DataPoint> load_txt(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("Cannot open data file: " + path);
    }
    std::vector<DataPoint> pts;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        DataPoint p{};
        if (iss >> p.q_inv_GeV >> p.cf >> p.err) {
            pts.push_back(p);
        }
    }
    return pts;
}

struct FitResult {
    double norm, norm_err;
    double lambda, lambda_err;
    double R, R_err;
    double alpha, alpha_err;
    double chi2;
    int ndf;
};

static FitResult run_minuit_fit(const std::string& label,
                                const std::vector<DataPoint>& pts,
                                ppfsi::PPFsiCalculator& calc,
                                bool fix_gaussian,
                                double q_min_GeV = 0.008,
                                double q_max_GeV = 0.200,
                                double beta_T = 0.0) {
    using namespace ppfsi;

    // Precompute universal kernels on k* = 500 * q_inv [MeV/c]
    std::vector<double> k_MeV;
    k_MeV.reserve(pts.size());
    for (const auto& p : pts) {
        k_MeV.push_back(500.0 * p.q_inv_GeV);
    }
    calc.precompute_bins(k_MeV);

    const StrongParams sp{F0_PP_DEFAULT, D0_PP_DEFAULT, true};

    int n_used = 0;
    for (const auto& p : pts) {
        if (p.q_inv_GeV >= q_min_GeV && p.q_inv_GeV <= q_max_GeV && p.err > 0.0) {
            ++n_used;
        }
    }

    auto chi2_fn = [&](const double* par) -> double {
        const double norm = par[0];
        const LevySourceParams src{par[2], par[3], par[1], beta_T};
        double chi2 = 0.0;
        for (std::size_t i = 0; i < pts.size(); ++i) {
            if (pts[i].q_inv_GeV < q_min_GeV || pts[i].q_inv_GeV > q_max_GeV) continue;
            if (pts[i].err <= 0.0) continue;
            const double model = norm * calc.evaluate_bin(i, src, sp);
            const double r = (pts[i].cf - model) / pts[i].err;
            chi2 += r * r;
        }
        return chi2;
    };

    std::unique_ptr<ROOT::Math::Minimizer> min(
        ROOT::Math::Factory::CreateMinimizer("Minuit2", "Migrad"));
    min->SetMaxFunctionCalls(10000);
    min->SetTolerance(1e-4);
    min->SetPrintLevel(0);

    ROOT::Math::Functor f(chi2_fn, 4);
    min->SetFunction(f);

    min->SetLimitedVariable(0, "Norm",   0.99, 0.005, 0.80, 1.20);
    min->SetLimitedVariable(1, "lambda", 0.90, 0.02,  0.10, 1.50);
    min->SetLimitedVariable(2, "R",      2.90, 0.05,  0.80, 10.0);
    if (fix_gaussian) {
        min->SetFixedVariable(3, "alpha", 2.0);
    } else {
        min->SetLimitedVariable(3, "alpha", 1.75, 0.05, 0.60, 2.00);
    }

    min->Minimize();
    min->Hesse();

    const double* x = min->X();
    const double* e = min->Errors();
    FitResult res{x[0], e[0], x[1], e[1], x[2], e[2], x[3], e[3],
                  min->MinValue(), n_used - static_cast<int>(min->NFree())};

    std::cout << "=== " << label << (fix_gaussian ? " [Gaussian, alpha=2]" : " [Levy, alpha free]") << " ===\n";
    std::cout << std::fixed << std::setprecision(4)
              << "  chi2/NDF = " << res.chi2 << " / " << res.ndf << "\n"
              << "  Norm     = " << res.norm   << " +/- " << res.norm_err   << "\n"
              << "  lambda   = " << res.lambda << " +/- " << res.lambda_err << "\n"
              << "  R [fm]   = " << res.R      << " +/- " << res.R_err      << "\n"
              << "  alpha    = " << res.alpha  << " +/- " << res.alpha_err  << "\n\n";
    return res;
}

int main(int argc, char** argv) {
    using namespace ppfsi;

    const std::string rec_path = (argc > 1) ? argv[1] : "data/pp_reconstruction.txt";
    const std::string sim_path = (argc > 2) ? argv[2] : "data/pp_simulation.txt";

    const auto pts_rec = load_txt(rec_path);
    const auto pts_sim = load_txt(sim_path);
    std::cout << "Loaded " << pts_rec.size() << " Reconstruction points and "
              << pts_sim.size() << " Simulation points.\n\n";

    PPFsiCalculator calc_rec(M_PROTON, PairType::ProtonProton, 40);
    PPFsiCalculator calc_sim(M_PROTON, PairType::ProtonProton, 40);

    // 1. Gaussian fits (alpha = 2 fixed)
    const auto fit_rec_g = run_minuit_fit("Reconstruction", pts_rec, calc_rec, /*fix_gaussian=*/true);
    const auto fit_sim_g = run_minuit_fit("Simulation",     pts_sim, calc_sim, /*fix_gaussian=*/true);

    // 2. Levy fits (alpha free)
    const auto fit_rec_l = run_minuit_fit("Reconstruction", pts_rec, calc_rec, /*fix_gaussian=*/false);
    const auto fit_sim_l = run_minuit_fit("Simulation",     pts_sim, calc_sim, /*fix_gaussian=*/false);

    // 3. Plot data + Levy fits (matching the style of the original plot)
    gStyle->SetOptStat(0);
    TCanvas c("c_fit_pp", "Digitized pp correlation fits", 820, 600);
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.04);
    TH1F* frame = gPad->DrawFrame(0.0, 0.0, 0.20, 2.0,
        ";q_{inv} (GeV/c);CF(q_{inv})");
    frame->GetYaxis()->SetTitleOffset(1.3);

    TLine l1(0.0, 1.0, 0.20, 1.0);
    l1.SetLineStyle(2);
    l1.SetLineColor(kGray + 1);
    l1.Draw();

    TGraphErrors g_rec(pts_rec.size());
    for (std::size_t i = 0; i < pts_rec.size(); ++i) {
        g_rec.SetPoint(i, pts_rec[i].q_inv_GeV, pts_rec[i].cf);
        g_rec.SetPointError(i, 0.0, pts_rec[i].err);
    }
    g_rec.SetMarkerStyle(20);
    g_rec.SetMarkerColor(kRed);
    g_rec.SetLineColor(kRed);
    g_rec.Draw("P SAME");

    TGraph g_sim(pts_sim.size());
    for (std::size_t i = 0; i < pts_sim.size(); ++i) {
        g_sim.SetPoint(i, pts_sim[i].q_inv_GeV, pts_sim[i].cf);
    }
    g_sim.SetMarkerStyle(24);
    g_sim.SetMarkerColor(kBlue);
    g_sim.SetLineColor(kBlue);
    g_sim.Draw("P SAME");

    // Smooth fit curves (Levy fits)
    const StrongParams sp{F0_PP_DEFAULT, D0_PP_DEFAULT, true};
    TGraph g_fit_rec(pts_rec.size());
    for (std::size_t i = 0; i < pts_rec.size(); ++i) {
        const double y = fit_rec_l.norm * calc_rec.evaluate_bin(
            i, {fit_rec_l.R, fit_rec_l.alpha, fit_rec_l.lambda, 0.0}, sp);
        g_fit_rec.SetPoint(i, pts_rec[i].q_inv_GeV, y);
    }
    g_fit_rec.SetLineColor(kRed);
    g_fit_rec.SetLineWidth(2);
    g_fit_rec.Draw("L SAME");

    TGraph g_fit_sim(pts_sim.size());
    for (std::size_t i = 0; i < pts_sim.size(); ++i) {
        const double y = fit_sim_l.norm * calc_sim.evaluate_bin(
            i, {fit_sim_l.R, fit_sim_l.alpha, fit_sim_l.lambda, 0.0}, sp);
        g_fit_sim.SetPoint(i, pts_sim[i].q_inv_GeV, y);
    }
    g_fit_sim.SetLineColor(kBlue);
    g_fit_sim.SetLineStyle(2);
    g_fit_sim.SetLineWidth(2);
    g_fit_sim.Draw("L SAME");

    TLegend leg(0.45, 0.62, 0.94, 0.88);
    leg.SetBorderSize(0);
    leg.SetFillStyle(0);
    leg.AddEntry(&g_rec, "Reconstruction", "p");
    leg.AddEntry(&g_fit_rec, Form("Levy Fit (Rec): R=%.2f fm, #alpha=%.2f", fit_rec_l.R, fit_rec_l.alpha), "l");
    leg.AddEntry(&g_sim, "Simulation", "p");
    leg.AddEntry(&g_fit_sim, Form("Levy Fit (Sim): R=%.2f fm, #alpha=%.2f", fit_sim_l.R, fit_sim_l.alpha), "l");
    leg.Draw();

    c.SaveAs("fit_digitized_pp.pdf");
    std::cout << "Saved fit_digitized_pp.pdf\n";
    return 0;
}
