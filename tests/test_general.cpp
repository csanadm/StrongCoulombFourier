// Validation of the general-pair library against independent calculations.
//   make check   (builds and runs this, plus the ppfsi regression)
//
// 1. Fourier-space kernels vs a direct coordinate-space integral (rspace_reference.hpp) for all
//    pair classes: identical charged fermions/bosons, identical neutral fermions/bosons,
//    non-identical attractive / repulsive / neutral, multi-channel and complex amplitudes,
//    Gaussian and Cauchy (alpha = 1) sources. Finite-range (d0) term off in both.
// 2. eta = 0 vs the analytic Lednicky-Lyuboshitz formula (Gaussian source).
// 3. Identities: channel splitting, charge-exchange channels vs isospin sum, kinematics round trips,
//    numerical D(0), Levy2, Flatte unitarity.

#include "fsi_calc.hpp"
#include "rspace_reference.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

using namespace fsi;

static int n_fail = 0, n_pass = 0;

static void check(const std::string& what, double got, double ref, double tol) {
    const double d = std::abs(got - ref);
    const bool ok = (d <= tol) && std::isfinite(got);
    (ok ? n_pass : n_fail)++;
    std::printf("  %-4s %-58s %12.7f %12.7f  %8.1e\n", ok ? "ok" : "FAIL", what.c_str(), got, ref, d);
}

struct Case {
    std::string name;
    PairSpec pair;
    bool cauchy;
    double R;
    std::vector<double> ks;
    double tol;
};

static void run_rspace(const Case& cs) {
    FsiCalculator calc(cs.pair, 48);
    calc.set_finite_range(false);
    calc.set_kstar_bins(cs.ks);
    const Source src = Source::levy(cs.R, cs.cauchy ? 1.0 : 2.0);
    const rref::Density dens = cs.cauchy ? rref::cauchy_density(cs.R, 400.0) : rref::gaussian_density(cs.R);
    std::printf("[r-space] %s  (a_B = %.2f fm, %s R = %.2f fm, n_inner = %d)\n", cs.name.c_str(),
                calc.bohr_radius_fm(), cs.cauchy ? "Cauchy" : "Gauss", cs.R, calc.inner_nodes());
    for (std::size_t i = 0; i < cs.ks.size(); ++i) {
        const double c = calc.evaluate(i, src, 1.0).core;
        const double ref = rref::correlation(calc.pair(), cs.ks[i], dens);
        char buf[96];
        std::snprintf(buf, sizeof buf, "k* = %5.1f MeV/c (eta = %+.4f)", cs.ks[i], calc.bin(i).eta);
        check(buf, c, ref, cs.tol);
    }
}

// F1, F2 of the Lednicky-Lyuboshitz formula
static double F1(double z) {
    std::vector<double> x, w;
    rref::gauss_legendre(200, 0.0, z, x, w);
    double s = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) s += w[i] * std::exp(x[i] * x[i] - z * z);
    return s / z;
}
static double F2(double z) { return (1.0 - std::exp(-z * z)) / z; }

int main() {
    using particles::proton;
    const auto t0 = std::chrono::steady_clock::now();
    const std::vector<double> ks = {5, 10, 20, 40, 80, 150};
    const std::vector<double> ks_hi = {40, 80, 150};
    const double tol = 3e-4;

    // ------------------------------------------------------------ 1. r-space reference
    std::vector<Case> cases;
    cases.push_back({"pp (identical fermions, eta>0), f0=7.82 d0=2.77", PairSpec::preset("pp"), false, 1.5, ks, tol});
    {
        auto p = PairSpec::preset("pi+pi+");
        p.set_amplitude("s-wave", Amplitude::effective_range(0.5, 0.0));
        cases.push_back({"pi+pi+ (identical bosons, eta>0), f0=0.5", p, false, 2.0, ks, tol});
    }
    {
        auto p = PairSpec::preset("LambdaLambda");
        p.set_amplitude("singlet", Amplitude::effective_range(0.8, 3.0));
        cases.push_back({"LambdaLambda (identical neutral fermions), f0=0.8 d0=3", p, false, 1.2, ks, tol});
    }
    {
        auto p = PairSpec::preset("K0sK0s");
        p.set_amplitude("s-wave", Amplitude::flatte(980.0, 400.0, 200.0, M_PION, M_PION));
        cases.push_back({"K0sK0s (identical neutral bosons), Flatte", p, false, 1.5, ks, tol});
    }
    {
        auto p = PairSpec::preset("pLambda");
        p.set_amplitude("singlet", Amplitude::effective_range(2.9, 2.9));
        p.set_amplitude("triplet", Amplitude::effective_range(1.7, 3.8));
        cases.push_back({"pLambda (non-identical, one neutral), 2 channels", p, false, 1.3, ks, tol});
    }
    {
        // elastic and charge-exchange amplitudes of the two spin channels from isospin amplitudes
        auto p = PairSpec::preset("pXi-");
        p.set_isospin_amplitudes("singlet", {Amplitude::effective_range(cplx(-1.0, 0.6), cplx(1.0, 0.0)),
                                             Amplitude::effective_range(-0.4, 3.0)});
        p.set_isospin_amplitudes("triplet", {Amplitude::effective_range(0.6, 2.0), Amplitude::effective_range(0.3, 1.5)});
        cases.push_back({"pXi- (attractive Coulomb), 2 spin + 2 exchange, complex f0", p, false, 1.3, ks, tol});
    }
    {
        auto p = PairSpec::preset("pi+pi-");
        p.set_isospin_amplitudes("s-wave", {Amplitude::effective_range(0.31, 0.0), Amplitude::effective_range(-0.06, 0.0)});
        cases.push_back({"pi+pi- (attractive Coulomb, light), elastic + exchange", p, false, 3.0, ks, tol});
    }
    {
        auto p = PairSpec::preset("pK+");
        p.set_amplitude("s-wave", Amplitude::effective_range(-0.3, 0.0));
        cases.push_back({"pK+ (repulsive, unequal masses)", p, false, 1.5, ks, tol});
    }
    cases.push_back({"pp, Cauchy source (alpha = 1)", PairSpec::preset("pp"), true, 1.5, ks_hi, tol});
    {
        auto p = PairSpec::preset("pXi-");
        p.set_isospin_amplitudes("singlet", {Amplitude::effective_range(cplx(-1.0, 0.6), cplx(1.0, 0.0)), Amplitude::none()});
        p.set_isospin_amplitudes("triplet", {Amplitude::none(), Amplitude::effective_range(0.3, 1.5)});
        cases.push_back({"pXi-, Cauchy source (alpha = 1)", p, true, 1.5, ks_hi, tol});
    }
    {
        // charge exchange for identical particles (pi0 pi0 fed from pi+ pi-) and a strong one (p K-)
        auto p = PairSpec::preset("pi0pi0");
        p.set_isospin_amplitudes("s-wave", {Amplitude::effective_range(0.31, 0.0), Amplitude::effective_range(-0.06, 0.0)});
        cases.push_back({"pi0pi0 (identical neutral, elastic + exchange)", p, false, 2.0, ks, tol});
        auto q = PairSpec::preset("pK-");
        q.set_isospin_amplitudes("s-wave", {Amplitude::effective_range(cplx(-1.70, 0.68), 0.0),
                                            Amplitude::effective_range(cplx(0.37, 0.60), 0.0)});
        cases.push_back({"pK- (attractive, elastic + exchange, Martin f0)", q, false, 1.5, ks, tol});
    }
    for (const auto& c : cases) run_rspace(c);

    // ------------------------------------------------------------ 2. eta = 0 vs analytic LL
    {
        std::printf("[analytic] eta = 0 non-identical vs Lednicky-Lyuboshitz (Gauss R = 1.5 fm, f0 = 1.1+0.4i)\n");
        Particle a{"a", 1000.0, 0, 0.0}, b{"b", 1500.0, 0, 0.0};
        const cplx f0(1.1, 0.4);
        PairSpec p = PairSpec::nonidentical_pair(a, b, {{"s", 1.0, 0, Amplitude::effective_range(f0, 0.0)}});
        FsiCalculator calc(p, 48);
        calc.set_finite_range(false);
        const std::vector<double> kk = {4, 10, 20, 40, 80, 150, 300};
        calc.set_kstar_bins(kk);
        const double R = 1.5;
        for (std::size_t i = 0; i < kk.size(); ++i) {
            const double k = kk[i] / HBARC;
            const cplx f = 1.0 / (1.0 / f0 - cplx(0.0, k));
            const double LL = 1.0 + std::norm(f) / (2.0 * R * R) + 2.0 * f.real() / (std::sqrt(rref::PI) * R) * F1(2 * k * R)
                              - f.imag() / R * F2(2 * k * R);
            char buf[64];
            std::snprintf(buf, sizeof buf, "k* = %5.1f MeV/c", kk[i]);
            check(buf, calc.evaluate(i, Source::levy(R, 2.0)).core, LL, 1e-4);
        }
    }

    // ------------------------------------------------------------ 3. identities
    std::printf("[identities]\n");
    {
        // splitting the pp singlet into two half-weight copies changes nothing
        PairSpec p1 = PairSpec::preset("pp");
        PairSpec p2 = p1;
        p2.channels = {{"s1", 0.125, +1, p1.channels[0].amp}, {"s2", 0.125, +1, p1.channels[0].amp},
                       {"triplet", 0.75, -1, Amplitude::none()}};
        FsiCalculator c1(p1), c2(p2);
        c1.set_kstar_bins({7.0, 33.0});
        c2.set_kstar_bins({7.0, 33.0});
        const Source s = Source::levy(2.2, 1.3);
        check("channel splitting, k* = 7", c2.C(0, s, 0.8), c1.C(0, s, 0.8), 1e-13);
        check("channel splitting, k* = 33", c2.C(1, s, 0.8), c1.C(1, s, 0.8), 1e-13);
        // per-call amplitudes equal set_amplitude
        std::vector<Amplitude> amps = {Amplitude::effective_range(5.0, 2.0), Amplitude::none()};
        FsiCalculator c3(p1);
        c3.set_amplitude("singlet", amps[0]);
        c3.set_kstar_bins({7.0});
        check("per-call amplitude override", c1.evaluate(0, s, 1.0, amps).total, c3.C(0, s, 1.0), 1e-14);
    }
    {
        // Charge-exchange channels with w = 1 reproduce the isospin-channel sum (finite-range term off),
        // and C is linear in the exchange rate w.
        const Source s = Source::levy(1.5, 1.6);
        const std::vector<double> kb = {5.0, 30.0, 120.0};
        auto iso_sum = [&](const PairSpec& charge, const std::vector<Channel>& iso, const char* label) {
            PairSpec old = charge;
            old.channels = iso;
            old.isospin = IsospinMap{};
            FsiCalculator cn(charge), co(old);
            cn.set_finite_range(false);
            co.set_finite_range(false);
            cn.set_kstar_bins(kb);
            co.set_kstar_bins(kb);
            for (std::size_t i = 0; i < kb.size(); ++i) {
                char buf[80];
                std::snprintf(buf, sizeof buf, "%s: exchange (w = 1) == isospin sum, k* = %.0f", label, kb[i]);
                check(buf, cn.C(i, s), co.C(i, s), 1e-12);
            }
        };
        const Amplitude a0 = Amplitude::effective_range(cplx(-1.70, 0.68), 0.0), a1 = Amplitude::effective_range(cplx(0.37, 0.60), 0.0);
        PairSpec pk = PairSpec::preset("pK-");
        pk.set_isospin_amplitudes("s-wave", {a0, a1});
        iso_sum(pk, {{"I=0", 0.5, 0, a0}, {"I=1", 0.5, 0, a1}}, "pK-");
        const Amplitude b0 = Amplitude::effective_range(0.31, 0.0), b2 = Amplitude::effective_range(-0.06, 0.0);
        PairSpec pz = PairSpec::preset("pi0pi0");
        pz.set_isospin_amplitudes("s-wave", {b0, b2});
        iso_sum(pz, {{"I=0", 1.0 / 3.0, +1, b0}, {"I=2", 2.0 / 3.0, +1, b2}}, "pi0pi0");
        PairSpec pm = PairSpec::preset("pi+pi-");
        pm.set_isospin_amplitudes("s-wave", {b0, b2});
        iso_sum(pm, {{"I=0", 2.0 / 3.0, 0, b0}, {"I=2", 1.0 / 3.0, 0, b2}}, "pi+pi-");
        const Amplitude x00 = Amplitude::effective_range(cplx(-1.0, 0.6), 1.0), x01 = Amplitude::effective_range(0.6, 2.0);
        const Amplitude x10 = Amplitude::effective_range(-0.4, 3.0), x11 = Amplitude::effective_range(0.3, 1.5);
        PairSpec px = PairSpec::preset("pXi-");
        px.set_isospin_amplitudes("singlet", {x00, x10});
        px.set_isospin_amplitudes("triplet", {x01, x11});
        iso_sum(px, {{"I0S0", 0.125, 0, x00}, {"I0S1", 0.375, 0, x01}, {"I1S0", 0.125, 0, x10}, {"I1S1", 0.375, 0, x11}}, "pXi-");
        // linearity in w
        PairSpec p0 = pk, ph = pk;
        p0.set_exchange_rate(0.0);
        ph.set_exchange_rate(0.5);
        FsiCalculator c0(p0), ch(ph), c1(pk);
        for (auto* c : {&c0, &ch, &c1}) c->set_kstar_bins({20.0});
        check("pK-: C(w = 1/2) = [C(w = 0) + C(w = 1)] / 2", ch.C(0, s), 0.5 * (c0.C(0, s) + c1.C(0, s)), 1e-13);
        check("pK-: exchange term > 0 at k* = 20", c1.evaluate(0, s).exchange > 0.0 ? 1.0 : 0.0, 1.0, 0.0);
    }
    {
        check("Q2 -> k*, equal masses: k* = sqrt(Q2)/2", kstar_from_Q2(0.01, 0.938, 0.938), 0.05, 1e-14);
        const double k = 0.123;
        check("k* -> Q2 -> k* round trip (p Lambda)",
              kstar_from_Q2(Q2_from_kstar(k, 0.938272, 1.115683), 0.938272, 1.115683), k, 1e-12);
        check("Q2 at threshold = -(m1-m2)^2 (p Lambda)", Q2_from_kstar(0.0, 0.938272, 1.115683),
              -(1.115683 - 0.938272) * (1.115683 - 0.938272), 1e-14);
        FsiCalculator c(PairSpec::preset("pLambda"));
        c.set_qinv_bins({0.1});
        check("set_qinv_bins: k* = q_inv / 2", c.bin(0).k_MeV, 50.0, 1e-12);
    }
    {
        for (double a : {1.0, 1.4, 2.0}) {
            const Source s = Source::general([a](double q) { return levy_fs(q, 1.7, a); });
            char buf[64];
            std::snprintf(buf, sizeof buf, "numerical D(0) vs analytic, alpha = %.1f", a);
            check(buf, s.density_at_origin() / levy_D0(1.7, a), 1.0, 1e-6);
        }
        // offset Gaussian source, f_s = exp(-(qR)^2) j0(q d): D(0) = (4 pi R^2)^(-3/2) exp(-d^2/(4R^2)).
        // For R = 1 fm, d = 2 pi fm, f_s vanishes at q = 0.5 fm^-1, where a single-point cut-off test would stop.
        for (const auto& Rd : {std::pair<double, double>{1.0, 2.0 * rref::PI}, std::pair<double, double>{1.5, 2.0}}) {
            const double R = Rd.first, d = Rd.second;
            const Source s = Source::general([R, d](double q) {
                const double x = q * d;
                return std::exp(-q * q * R * R) * (x < 1e-8 ? 1.0 : std::sin(x) / x);
            });
            const double exact = std::pow(4.0 * rref::PI * R * R, -1.5) * std::exp(-d * d / (4.0 * R * R));
            char buf[64];
            std::snprintf(buf, sizeof buf, "numerical D(0), offset Gaussian, R = %.1f, d = %.2f", R, d);
            check(buf, s.density_at_origin() / exact, 1.0, 1e-6);
        }
        const Source s2 = Source::levy2(2.0, 2.0, 1.3);
        check("levy2(R, R) == levy(R)", s2.R, 2.0, 1e-14);
        const Source sp = Source::levy_product(1.5, 1.3, 2.5, 1.3);
        const Source s3 = Source::levy2(1.5, 2.5, 1.3);
        check("levy_product(equal alphas) == levy2: f(0.4)", sp.ft(0.4), s3.ft(0.4), 1e-14);
        check("levy_product(equal alphas) == levy2: D(0)", sp.density_at_origin() / s3.density_at_origin(), 1.0, 1e-6);
    }
    {
        // Flatte with gamma2 = 0 is elastic: |1 + 2 i k f| = 1
        const Amplitude fl = Amplitude::flatte(1100.0, 300.0, 0.0, M_PION, M_PION);
        const double k = 0.5;
        const cplx f = fl.f_strong_at(k, M_KAON0, M_KAON0);
        check("Flatte elastic unitarity |S| = 1", std::abs(1.0 + cplx(0.0, 2.0 * k) * f), 1.0, 1e-13);
        check("gamow_factor(-eta) = gamow_factor(eta) exp(2 pi eta)", gamow_factor(-0.3),
              gamow_factor(0.3) * std::exp(2 * rref::PI * 0.3), 1e-13);
    }

    {
        // W3 kernel: single integral over Q_eta (default) vs the nested h_tilde form and vs more nodes.
        // At k* = 20 MeV/c the nested Mapped rule is accurate to ~1e-7; at k* = 1 MeV/c (pXi-, eta = -4.0)
        // only the single integral is reliable, so it is compared with itself at 64 nodes per piece.
        const Source src = Source::levy(1.3, 1.6);
        FsiCalculator cs(PairSpec::preset("pp"));
        FsiCalculator cm(PairSpec::preset("pp"), 48, 0, InnerRule::Mapped);
        cs.set_kstar_bins({20.0});
        cm.set_kstar_bins({20.0});
        check("I3, pp, k* = 20: Single / Mapped", cs.integrals(0, src).I3 / cm.integrals(0, src).I3, 1.0, 1e-6);
        FsiCalculator c32(PairSpec::preset("pXi-"));
        FsiCalculator c64(PairSpec::preset("pXi-"), 48, 64, InnerRule::Single);
        c32.set_kstar_bins({1.0});
        c64.set_kstar_bins({1.0});
        check("I3, pXi-, k* = 1: Single 32 / Single 64 nodes", c32.integrals(0, src).I3 / c64.integrals(0, src).I3, 1.0, 1e-9);
    }

    {
        // W4 kernel of I4: reflection identity (default) vs high-precision values (mpmath, 30 digits, from the
        // definition W4 = L(-xi) - L(xi)), both signs of eta, xi below, near and above 1. The contour-rotated
        // L_rot form (Mapped, Legacy rules) is accurate to about 1e-4 for |eta| <= 1 and fails for |eta| >~ 4.
        struct W4ref { double eta, xi, re, im; };
        const W4ref refs[] = {
            {-0.1, 0.05, -0.071909461985756659, 3.0816585827405777},
            {1.0, 0.3, -3.3083453353688137, 2.7178058314186911},
            {1.0, 1.5, -0.81807279449415579, -0.0048958285154874519},
            {-4.0, 0.999, -3.5958983863839930e-12, 0.64626220200508971},
            {-4.0, 1.01, 0.65213647166172060, 1.2368784238653821},
            {8.0, 0.6, -1.0237672994640721, -0.66950974684657823},
            {8.0, 30.0, -0.050971215982188631, -4.0556250879687698e-24},
            {13.0, 2.0, -0.23943912839129737, -1.8901444640427486e-36},
        };
        for (const auto& r : refs) {
            char buf[80];
            std::snprintf(buf, sizeof buf, "W4 reflection, eta = %+5.1f, xi = %5.3f: |W4 - ref|", r.eta, r.xi);
            check(buf, std::abs(W4_reflection(r.eta, r.xi) - cplx(r.re, r.im)), 0.0, 1e-10);
        }
    }

    // ------------------------------------------------------------ timing
    {
        std::vector<double> kb;
        for (int i = 0; i < 50; ++i) kb.push_back(4.0 + 4.0 * i);
        for (const char* n : {"pp", "pXi-", "pLambda"}) {
            FsiCalculator c(PairSpec::preset(n));
            auto a = std::chrono::steady_clock::now();
            c.set_kstar_bins(kb);
            auto b = std::chrono::steady_clock::now();
            std::printf("[timing] %-8s precompute 50 bins: %7.1f ms (n_inner = %d)\n", n,
                        std::chrono::duration<double, std::milli>(b - a).count(), c.inner_nodes());
        }
    }

    const double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("\n%d passed, %d failed (%.1f s)\n", n_pass, n_fail, secs);
    return n_fail == 0 ? 0 : 1;
}
