// Multi-curve ROOT plotting example for proton-proton Levy correlation functions.
// Build & run:  make plot_pp_root && ./plot_pp_root
// Output:       pp_curves_root.pdf

#include "pp_fsi_calc.hpp"

#include <TCanvas.h>
#include <TGraph.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>

#include <iostream>
#include <vector>

int main() {
    using namespace ppfsi;

    gStyle->SetOptStat(0);

    // Fine k* grid from 2 to 160 MeV/c (80 points)
    const int npts = 80;
    std::vector<double> k_grid(npts);
    for (int i = 0; i < npts; ++i) {
        k_grid[i] = 2.0 + 2.0 * i;
    }

    PPFsiCalculator calc(M_PROTON, PairType::ProtonProton, 40);
    calc.precompute_bins(k_grid);

    const StrongParams sp{F0_PP_DEFAULT, D0_PP_DEFAULT, true};

    TCanvas c("c_pp_curves", "pp Levy FSI Correlation Functions", 1200, 520);
    c.Divide(2, 1);

    // --- Left panel: Varying alpha at fixed R = 3.0 fm ---
    c.cd(1);
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.04);
    TH1F* frame1 = gPad->DrawFrame(0.0, 0.0, 160.0, 2.4,
        "pp correlations (R = 3.0 fm, #lambda = 1);k* [MeV/c];C_{2}(k*)");
    frame1->GetYaxis()->SetTitleOffset(1.3);

    TLine l1(0.0, 1.0, 160.0, 1.0);
    l1.SetLineStyle(2);
    l1.SetLineColor(kGray + 2);
    l1.Draw();

    const std::vector<double> alphas = {1.0, 1.2, 1.5, 1.8, 2.0};
    const std::vector<int> colors1   = {kMagenta + 1, kBlue + 1, kCyan + 2, kGreen + 2, kRed + 1};

    TLegend leg1(0.52, 0.56, 0.93, 0.88);
    leg1.SetBorderSize(0);
    leg1.SetFillStyle(0);
    leg1.SetHeader("R = 3.0 fm, f_{0}=7.82, d_{0}=2.77 fm");

    std::vector<TGraph*> graphs1;
    for (std::size_t ia = 0; ia < alphas.size(); ++ia) {
        auto* g = new TGraph(npts);
        LevySourceParams src{3.0, alphas[ia], 1.0, 0.0};
        for (int i = 0; i < npts; ++i) {
            g->SetPoint(i, k_grid[i], calc.evaluate_bin(i, src, sp));
        }
        g->SetLineColor(colors1[ia]);
        g->SetLineWidth(2);
        g->Draw("L SAME");
        graphs1.push_back(g);
        leg1.AddEntry(g, Form("#alpha = %.1f", alphas[ia]), "l");
    }

    // Also overlay pure Coulomb (no strong interaction) for R = 3.0 fm, alpha = 1.5
    auto* g_coul = new TGraph(npts);
    LevySourceParams src_c{3.0, 1.5, 1.0, 0.0};
    for (int i = 0; i < npts; ++i) {
        g_coul->SetPoint(i, k_grid[i], calc.evaluate_bin_breakdown(i, src_c, sp).C_coulomb);
    }
    g_coul->SetLineColor(kBlack);
    g_coul->SetLineStyle(2);
    g_coul->SetLineWidth(2);
    g_coul->Draw("L SAME");
    leg1.AddEntry(g_coul, "Coulomb + FD only (#alpha=1.5)", "l");
    leg1.Draw();

    // --- Right panel: Varying R at fixed alpha = 1.4 ---
    c.cd(2);
    gPad->SetLeftMargin(0.13);
    gPad->SetRightMargin(0.04);
    TH1F* frame2 = gPad->DrawFrame(0.0, 0.0, 160.0, 2.8,
        "pp correlations (#alpha = 1.4, #lambda = 1);k* [MeV/c];C_{2}(k*)");
    frame2->GetYaxis()->SetTitleOffset(1.3);

    TLine l2(0.0, 1.0, 160.0, 1.0);
    l2.SetLineStyle(2);
    l2.SetLineColor(kGray + 2);
    l2.Draw();

    const std::vector<double> radii = {2.0, 3.0, 4.0, 6.0};
    const std::vector<int> colors2  = {kRed + 1, kBlue + 1, kGreen + 2, kOrange + 7};

    TLegend leg2(0.55, 0.60, 0.93, 0.88);
    leg2.SetBorderSize(0);
    leg2.SetFillStyle(0);
    leg2.SetHeader("#alpha = 1.4, f_{0}=7.82, d_{0}=2.77 fm");

    std::vector<TGraph*> graphs2;
    for (std::size_t ir = 0; ir < radii.size(); ++ir) {
        auto* g = new TGraph(npts);
        LevySourceParams src{radii[ir], 1.4, 1.0, 0.0};
        for (int i = 0; i < npts; ++i) {
            g->SetPoint(i, k_grid[i], calc.evaluate_bin(i, src, sp));
        }
        g->SetLineColor(colors2[ir]);
        g->SetLineWidth(2);
        g->Draw("L SAME");
        graphs2.push_back(g);
        leg2.AddEntry(g, Form("R = %.1f fm", radii[ir]), "l");
    }
    leg2.Draw();

    c.SaveAs("pp_curves_root.pdf");
    std::cout << "Saved pp_curves_root.pdf\n";
    return 0;
}
