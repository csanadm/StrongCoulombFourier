// Generic correlation-function fitter for any pair, driven by a small config file.
//
// Build:  make fit_txt            (with ROOT:  root-config on PATH -> also draws <output>.pdf)
//         make fit_txt MINUIT2_DIR=/path/to/standalone/minuit2   (no ROOT; writes CSV only)
// Run:    ./fit_txt examples/configs/pp.cfg
//         ./fit_txt examples/configs/pLambda.cfg
//
// Config (key = value; '#' starts a comment):
//   pair          preset name (pp, pLambda, pXi-, LambdaLambda, ...; see PairSpec::preset_names())
//   data          text file with three columns: x  C(x)  err
//   x_axis        kstar  (x = k* in MeV/c)   or   qinv  (x = q_inv = 2 k* in GeV/c)
//   fit_min, fit_max   fit range in x units
//   n_nodes       quadrature nodes (default 48)
//   finite_range  1/0: Lednicky-Lyuboshitz d0 term (valid only for R >~ 2 fm and alpha >~ 1.4)
//   output        prefix of the output files (default: fit_<pair>)
//   Parameters:   <name> = start [step] [min max] [fixed]
//     norm, lambda, R [fm], alpha, beta_T, and per channel <channel>.f0, <channel>.f0_im,
//     <channel>.d0, <channel>.d0_im [fm]. A channel without <channel>.f0 keeps the preset's
//     amplitude (None except for pp). Channel names are listed when the program starts.
//     For pairs with a charge-exchange partner (pK-, pXi-, pi+pi-, pi0pi0) the amplitudes can instead
//     be given per isospin, <spin channel>.<I>.f0 etc. with <I> = I0, I1 or I2 (e.g. singlet.I0.f0);
//     they then set the elastic and the charge-exchange channel of that spin channel.
//
// Output: fit results on stdout; <output>_points.csv (data and model at each point) and
// <output>_curve.csv (model and its components on a fine grid); with ROOT also <output>.pdf.

#include "fsi_calc.hpp"

#include <algorithm>
#include <set>

#include "Minuit2/FCNBase.h"
#include "Minuit2/FunctionMinimum.h"
#include "Minuit2/MnHesse.h"
#include "Minuit2/MnMigrad.h"
#include "Minuit2/MnStrategy.h"
#include "Minuit2/MnUserParameterState.h"
#include "Minuit2/MnUserParameters.h"

#ifdef FSI_WITH_ROOT
#include <TCanvas.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#endif

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace fsi;

namespace {

std::string trim(const std::string& s) {
    const auto a = s.find_first_not_of(" \t\r");
    if (a == std::string::npos) return "";
    const auto b = s.find_last_not_of(" \t\r");
    return s.substr(a, b - a + 1);
}

struct ParSpec {
    std::string name;
    double start = 0.0, step = 0.0, lo = 0.0, hi = 0.0;
    bool limited = false, fixed = false;
};

struct Config {
    std::map<std::string, std::string> keys;
    std::vector<ParSpec> pars;  // in file order
};

const char* GLOBAL_KEYS[] = {"pair", "data", "x_axis", "fit_min", "fit_max", "n_nodes", "finite_range", "output"};

bool is_global(const std::string& k) {
    for (const char* g : GLOBAL_KEYS)
        if (k == g) return true;
    return false;
}

Config read_config(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open config " + path);
    Config cfg;
    std::string line;
    int ln = 0;
    while (std::getline(in, line)) {
        ++ln;
        const auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        line = trim(line);
        if (line.empty()) continue;
        const auto eq = line.find('=');
        if (eq == std::string::npos) throw std::runtime_error(path + ":" + std::to_string(ln) + ": expected key = value");
        const std::string key = trim(line.substr(0, eq));
        const std::string val = trim(line.substr(eq + 1));
        if (is_global(key)) {
            cfg.keys[key] = val;
            continue;
        }
        ParSpec p;
        p.name = key;
        std::istringstream iss(val);
        std::vector<double> nums;
        std::string tok;
        while (iss >> tok) {
            if (tok == "fixed") {
                p.fixed = true;
            } else {
                try {
                    nums.push_back(std::stod(tok));
                } catch (...) {
                    throw std::runtime_error(path + ":" + std::to_string(ln) + ": cannot parse '" + tok + "'");
                }
            }
        }
        if (nums.empty()) throw std::runtime_error(path + ":" + std::to_string(ln) + ": parameter needs a start value");
        p.start = nums[0];
        p.step = (nums.size() >= 2) ? nums[1] : std::max(0.01, 0.1 * std::abs(p.start));
        if (nums.size() >= 4) {
            p.limited = true;
            p.lo = nums[2];
            p.hi = nums[3];
        }
        cfg.pars.push_back(p);
    }
    return cfg;
}

struct DataPoint {
    double x, kstar_MeV, c, err;
};

std::vector<DataPoint> load_data(const std::string& path, bool qinv) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open data file " + path);
    std::vector<DataPoint> pts;
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        DataPoint p{};
        if (iss >> p.x >> p.c >> p.err) {
            p.kstar_MeV = qinv ? 500.0 * p.x : p.x;
            pts.push_back(p);
        }
    }
    return pts;
}

// Maps the Minuit parameter vector onto source, lambda, norm and channel amplitudes.
class Model {
public:
    Model(const PairSpec& pair, const std::vector<ParSpec>& pars) : pair_(pair) {
        for (std::size_t i = 0; i < pars.size(); ++i) index_[pars[i].name] = int(i);
        for (const auto& p : pars) {
            const auto dot = p.name.find('.');
            if (dot == std::string::npos) {
                if (p.name != "norm" && p.name != "lambda" && p.name != "R" && p.name != "alpha" && p.name != "beta_T")
                    throw std::runtime_error("Unknown parameter '" + p.name + "'");
                continue;
            }
            const std::string ch = p.name.substr(0, dot);
            std::string what = p.name.substr(dot + 1);
            if (pair_.channel_index(ch) < 0) throw std::runtime_error("Unknown channel in parameter '" + p.name + "'");
            const auto dot2 = what.find('.');
            if (dot2 != std::string::npos) {  // <spin channel>.<I>.<what>: isospin amplitude
                const std::string iso = what.substr(0, dot2);
                what = what.substr(dot2 + 1);
                if (iso_index(iso) < 0)
                    throw std::runtime_error("Parameter '" + p.name + "': pair has no isospin amplitude '" + iso + "'");
                iso_spin_.insert(ch);
            }
            if (what != "f0" && what != "f0_im" && what != "d0" && what != "d0_im")
                throw std::runtime_error("Unknown channel parameter '" + p.name + "' (use f0, f0_im, d0, d0_im)");
        }
    }
    double get(const std::vector<double>& v, const std::string& n, double def) const {
        const auto it = index_.find(n);
        return (it == index_.end()) ? def : v[it->second];
    }
    Source source(const std::vector<double>& v) const {
        return Source::levy(get(v, "R", 2.0), get(v, "alpha", 2.0), get(v, "beta_T", 0.0));
    }
    // index of isospin label "I0" ("I=0" in the preset), -1 if absent
    int iso_index(const std::string& iso) const {
        for (std::size_t j = 0; j < pair_.isospin.labels.size(); ++j) {
            std::string l = pair_.isospin.labels[j];
            l.erase(std::remove(l.begin(), l.end(), '='), l.end());
            if (l == iso) return int(j);
        }
        return -1;
    }
    std::vector<Amplitude> amplitudes(const std::vector<double>& v) const {
        PairSpec p = pair_;
        for (const auto& spin : iso_spin_) {
            std::vector<Amplitude> fI;
            for (const auto& lab : p.isospin.labels) {
                std::string l = lab;
                l.erase(std::remove(l.begin(), l.end(), '='), l.end());
                const std::string pre = spin + "." + l + ".";
                if (index_.count(pre + "f0") == 0) { fI.push_back(Amplitude::none()); continue; }
                fI.push_back(Amplitude::effective_range(cplx(get(v, pre + "f0", 0.0), get(v, pre + "f0_im", 0.0)),
                                                        cplx(get(v, pre + "d0", 0.0), get(v, pre + "d0_im", 0.0))));
            }
            p.set_isospin_amplitudes(spin, fI);
        }
        std::vector<Amplitude> amps;
        for (std::size_t c = 0; c < p.channels.size(); ++c) {
            const auto& ch = p.channels[c];
            const std::string base = ch.charge_exchange ? ch.name.substr(0, ch.name.size() - 9) : ch.name;
            if (iso_spin_.count(base) || index_.count(ch.name + ".f0") == 0) {
                amps.push_back(ch.amp);
                continue;
            }
            const cplx f0(get(v, ch.name + ".f0", 0.0), get(v, ch.name + ".f0_im", 0.0));
            const cplx d0(get(v, ch.name + ".d0", 0.0), get(v, ch.name + ".d0_im", 0.0));
            amps.push_back(Amplitude::effective_range(f0, d0));
        }
        return amps;
    }

private:
    PairSpec pair_;
    std::map<std::string, int> index_;
    std::set<std::string> iso_spin_;  // spin channels whose amplitudes are given per isospin
};

class Chi2 : public ROOT::Minuit2::FCNBase {
public:
    Chi2(const FsiCalculator& calc, const Model& model, const std::vector<DataPoint>& pts)
        : calc_(calc), model_(model), pts_(pts) {}
    double operator()(const std::vector<double>& v) const override {
        const Source src = model_.source(v);
        const auto amps = model_.amplitudes(v);
        const double lam = model_.get(v, "lambda", 1.0), norm = model_.get(v, "norm", 1.0);
        double chi2 = 0.0;
        for (std::size_t i = 0; i < pts_.size(); ++i) {
            const double m = norm * calc_.evaluate(i, src, lam, amps).total;
            const double d = (pts_[i].c - m) / pts_[i].err;
            chi2 += d * d;
        }
        return std::isfinite(chi2) ? chi2 : 1e30;
    }
    double Up() const override { return 1.0; }

private:
    const FsiCalculator& calc_;
    const Model& model_;
    const std::vector<DataPoint>& pts_;
};

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            std::cerr << "usage: " << argv[0] << " config.cfg\n";
            return 1;
        }
        const Config cfg = read_config(argv[1]);
        auto key = [&](const std::string& k, const std::string& def) {
            const auto it = cfg.keys.find(k);
            return it == cfg.keys.end() ? def : it->second;
        };
        const std::string pair_name = key("pair", "pp");
        const bool qinv = (key("x_axis", "kstar") == "qinv");
        const double xmin = std::stod(key("fit_min", "0")), xmax = std::stod(key("fit_max", "1e9"));
        const int n_nodes = std::stoi(key("n_nodes", "48"));
        const bool finite_range = std::stoi(key("finite_range", "1")) != 0;
        const std::string out = key("output", "fit_" + pair_name);

        const PairSpec pair = PairSpec::preset(pair_name);
        std::cout << "Pair " << pair.name << ": " << pair.a.name << " + " << pair.b.name
                  << (pair.identical ? " (identical)" : "") << ", a_B = " << pair.bohr_radius_fm() << " fm\n  channels:";
        for (const auto& c : pair.channels) std::cout << " " << c.name << " (" << c.weight << ")";
        std::cout << "\n";

        std::vector<DataPoint> all = load_data(key("data", ""), qinv), pts;
        for (const auto& p : all)
            if (p.x >= xmin && p.x <= xmax && p.err > 0.0) pts.push_back(p);
        if (pts.empty()) throw std::runtime_error("No data points in the fit range");

        FsiCalculator calc(pair, n_nodes);
        calc.set_finite_range(finite_range);
        std::vector<double> ks;
        for (const auto& p : pts) ks.push_back(p.kstar_MeV);
        calc.set_kstar_bins(ks);

        const Model model(pair, cfg.pars);
        ROOT::Minuit2::MnUserParameters up;
        for (const auto& p : cfg.pars) {
            up.Add(p.name, p.start, p.step);
            if (p.limited) up.SetLimits(p.name, p.lo, p.hi);
            if (p.fixed) up.Fix(p.name);
        }

        Chi2 fcn(calc, model, pts);
        ROOT::Minuit2::MnMigrad migrad(fcn, ROOT::Minuit2::MnUserParameterState(up), ROOT::Minuit2::MnStrategy(1));
        ROOT::Minuit2::FunctionMinimum min = migrad(5000);
        ROOT::Minuit2::MnHesse hesse;
        hesse(fcn, min);
        const auto& st = min.UserState();

        int n_free = 0;
        for (const auto& p : cfg.pars)
            if (!p.fixed) ++n_free;
        const int ndf = int(pts.size()) - n_free;
        std::printf("\nFit %s (%zu points, %s in [%g, %g]):  %s, chi2/NDF = %.2f/%d\n", pair.name.c_str(), pts.size(),
                    qinv ? "q_inv [GeV/c]" : "k* [MeV/c]", xmin, xmax, min.IsValid() ? "converged" : "NOT CONVERGED",
                    min.Fval(), ndf);
        for (std::size_t i = 0; i < cfg.pars.size(); ++i) {
            if (cfg.pars[i].fixed)
                std::printf("  %-14s = %10.5f   (fixed)\n", cfg.pars[i].name.c_str(), st.Value(i));
            else
                std::printf("  %-14s = %10.5f +- %.5f\n", cfg.pars[i].name.c_str(), st.Value(i), st.Error(i));
        }

        std::vector<double> best(cfg.pars.size());
        for (std::size_t i = 0; i < best.size(); ++i) best[i] = st.Value(i);
        const Source src = model.source(best);
        const auto amps = model.amplitudes(best);
        const double lam = model.get(best, "lambda", 1.0), norm = model.get(best, "norm", 1.0);

        std::ofstream fp(out + "_points.csv");
        fp << "x,kstar_MeV,C,err,model\n";
        for (std::size_t i = 0; i < pts.size(); ++i)
            fp << pts[i].x << "," << pts[i].kstar_MeV << "," << pts[i].c << "," << pts[i].err << ","
               << norm * calc.evaluate(i, src, lam, amps).total << "\n";

        FsiCalculator fine(pair, n_nodes);
        fine.set_finite_range(finite_range);
        std::vector<double> kf;
        const double kmin = std::max(1.0, all.front().kstar_MeV), kmax = all.back().kstar_MeV;
        for (int i = 0; i <= 200; ++i) kf.push_back(kmin + (kmax - kmin) * i / 200.0);
        fine.set_kstar_bins(kf);
        std::ofstream fc(out + "_curve.csv");
        fc << "x,kstar_MeV,model,core,coulomb,interf,strong2,effrange\n";
        std::vector<double> xs, ys;
        for (std::size_t i = 0; i < kf.size(); ++i) {
            const auto c = fine.evaluate(i, src, lam, amps);
            const double x = qinv ? kf[i] / 500.0 : kf[i];
            fc << x << "," << kf[i] << "," << norm * c.total << "," << c.core << "," << c.coulomb << "," << c.interf
               << "," << c.strong2 << "," << c.effrange << "\n";
            xs.push_back(x);
            ys.push_back(norm * c.total);
        }
        std::cout << "Wrote " << out << "_points.csv and " << out << "_curve.csv\n";

#ifdef FSI_WITH_ROOT
        gStyle->SetOptStat(0);
        TCanvas cv("cv", "", 800, 600);
        std::vector<double> dx, dy, de;
        for (const auto& p : all) {
            dx.push_back(p.x);
            dy.push_back(p.c);
            de.push_back(p.err);
        }
        std::vector<double> zeros(dx.size(), 0.0);
        TGraphErrors gd(int(dx.size()), dx.data(), dy.data(), zeros.data(), de.data());
        gd.SetTitle((pair.name + ";" + (qinv ? "q_{inv} [GeV/c]" : "k* [MeV/c]") + ";C").c_str());
        gd.SetMarkerStyle(20);
        gd.Draw("AP");
        TGraph gm(int(xs.size()), xs.data(), ys.data());
        gm.SetLineColor(kRed + 1);
        gm.SetLineWidth(2);
        gm.Draw("L same");
        TLegend leg(0.55, 0.75, 0.88, 0.88);
        leg.AddEntry(&gd, "data", "p");
        char buf[128];
        std::snprintf(buf, sizeof buf, "fit, #chi^{2}/NDF = %.1f/%d", min.Fval(), ndf);
        leg.AddEntry(&gm, buf, "l");
        leg.Draw();
        cv.SaveAs((out + ".pdf").c_str());
#endif
        return min.IsValid() ? 0 : 2;
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
}
