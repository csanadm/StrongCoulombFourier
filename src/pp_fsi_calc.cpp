#include "pp_fsi_calc.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>

namespace ppfsi {

namespace {

constexpr double PI = 3.14159265358979323846;

void compute_gauss_legendre_01(int n, std::vector<double>& xs, std::vector<double>& ws) {
    xs.assign(n, 0.0);
    ws.assign(n, 0.0);
    const int m = (n + 1) / 2;
    std::vector<std::pair<double, double>> pairs;
    pairs.reserve(n);

    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 50; ++iter) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        double w = 2.0 / ((1.0 - z * z) * pp * pp);
        pairs.emplace_back(-z, w);
        if (i != n - 1 - i) {
            pairs.emplace_back(z, w);
        }
    }
    std::sort(pairs.begin(), pairs.end(),
              [](const auto& a, const auto& b) { return a.first < b.first; });
    for (int i = 0; i < n; ++i) {
        xs[i] = 0.5 * (pairs[i].first + 1.0);
        ws[i] = 0.5 * pairs[i].second;
    }
}

struct StaticGL {
    std::vector<double> x16, w16;
    std::vector<double> x32, w32;
    StaticGL() {
        compute_gauss_legendre_01(16, x16, w16);
        compute_gauss_legendre_01(32, x32, w32);
    }
};

const StaticGL& static_gl() {
    static const StaticGL gl;
    return gl;
}

std::complex<double> hyp2f1_series(std::complex<double> a,
                                   std::complex<double> b,
                                   std::complex<double> c,
                                   std::complex<double> z) {
    std::complex<double> term(1.0, 0.0);
    std::complex<double> sum = term;
    for (int n = 1; n < 400; ++n) {
        term *= (a + double(n - 1)) * (b + double(n - 1)) * z /
                ((c + double(n - 1)) * double(n));
        sum += term;
        if (std::abs(term) < 1e-15 * std::abs(sum)) break;
    }
    return sum;
}

// Smooth, strictly positive, real-arithmetic integrand h_tilde(eta, p) in [|N|^2, 1]
double h_tilde(double eta, double p) {
    const auto& gl = static_gl();
    double tot = 0.0;
    for (std::size_t i = 0; i < gl.x32.size(); ++i) {
        const double u = gl.x32[i];
        const double v = 1.0 - u;
        const double pu = p * u;
        const double pv = p * v;
        const double decay = std::exp(-eta * (std::atan2(1.0, pu) + std::atan2(1.0, pv)));
        const double ratio = (v * v * (1.0 + pu * pu)) / (u * u * (1.0 + pv * pv));
        const double phase = 0.5 * eta * std::log(ratio);
        tot += gl.w32[i] * decay * std::cos(phase);
    }
    return tot;
}

// Universal W3(eta, xi) kernel for I3(k)
double W3_kernel(double eta, double xi, double gamma_1mieta_sq) {
    const auto& gl = static_gl();
    double tot = 0.0;
    for (std::size_t i = 0; i < gl.x32.size(); ++i) {
        const double th = 0.5 * PI * gl.x32[i];
        const double s = std::sin(th);
        const double p = xi * std::tan(th);
        tot += gl.w32[i] * (0.5 * PI) * s * s * h_tilde(eta, p);
    }
    return (4.0 / (PI * gamma_1mieta_sq)) * tot;
}

// Contour-rotated L_eta(alpha) for I4(k), pole- and cut-free in Q4 for Im(alpha) <= 0
std::complex<double> L_rot(double eta, double alpha) {
    const auto& gl = static_gl();
    const std::complex<double> ieta(0.0, eta);
    const std::complex<double> p1(-1.0, eta);
    const std::complex<double> p2(-1.0, -eta);

    auto eval_integrand = [&](double s) -> std::complex<double> {
        const std::complex<double> f1 = std::pow(std::complex<double>(1.0, 1.0 / s), ieta);
        const std::complex<double> f2 = std::pow(std::complex<double>(alpha, -s), p1);
        const std::complex<double> f3 = std::pow(std::complex<double>(alpha + 1.0, -s), p2);
        return f1 * f2 * f3;
    };

    const double edges[] = {0.0, 1e-5, 1e-3, 1e-1, 1.0, 5.0};
    std::complex<double> tot(0.0, 0.0);
    for (int seg = 0; seg < 5; ++seg) {
        const double a = edges[seg];
        const double ds = edges[seg + 1] - a;
        for (std::size_t i = 0; i < gl.x32.size(); ++i) {
            tot += gl.w32[i] * ds * eval_integrand(a + ds * gl.x32[i]);
        }
    }
    // Tail [5.0, inf) via s = 5.0 / u
    for (std::size_t i = 0; i < gl.x32.size(); ++i) {
        const double u = gl.x32[i];
        const double s = 5.0 / u;
        const double ds_du = 5.0 / (u * u);
        tot += gl.w32[i] * ds_du * eval_integrand(s);
    }
    return std::complex<double>(0.0, -1.0) * tot;
}

} // namespace

std::complex<double> cgamma(std::complex<double> z) {
    if (z.real() < 0.5) {
        return PI / (std::sin(PI * z) * cgamma(1.0 - z));
    }
    static constexpr double p[9] = {
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7
    };
    z -= 1.0;
    std::complex<double> x(p[0], 0.0);
    for (int i = 1; i < 9; ++i) {
        x += p[i] / (z + double(i));
    }
    const std::complex<double> t = z + 7.5;
    return std::sqrt(2.0 * PI) * std::pow(t, z + 0.5) * std::exp(-t) * x;
}

std::complex<double> cdigamma(std::complex<double> z) {
    if (z.real() < 0.5) {
        return cdigamma(1.0 - z) - PI / std::tan(PI * z);
    }
    std::complex<double> res(0.0, 0.0);
    while (std::abs(z) < 10.0) {
        res -= 1.0 / z;
        z += 1.0;
    }
    const std::complex<double> inv = 1.0 / z;
    const std::complex<double> inv2 = inv * inv;
    res += std::log(z) - 0.5 * inv - inv2 * (
        1.0 / 12.0 - inv2 * (
            1.0 / 120.0 - inv2 * (
                1.0 / 252.0 - inv2 * (
                    1.0 / 240.0 - inv2 * (1.0 / 132.0)))));
    return res;
}

double h_eta(double eta) {
    return cdigamma(std::complex<double>(1.0, eta)).real() - std::log(eta);
}

double gamow_factor(double eta) {
    if (eta < 1e-12) return 1.0;
    return (2.0 * PI * eta) / std::expm1(2.0 * PI * eta);
}

std::complex<double> F_plus(double eta, double z_real) {
    const std::complex<double> a(0.0, eta);
    const std::complex<double> b(1.0, eta);
    const std::complex<double> c(1.0, 0.0);

    if (z_real <= 0.5) {
        return hyp2f1_series(a, b, c, std::complex<double>(z_real, 0.0));
    } else if (z_real < 1.0) {
        const double w = 1.0 - z_real;
        const std::complex<double> g1 = cgamma(c) * cgamma(c - a - b) / (cgamma(c - a) * cgamma(c - b));
        const std::complex<double> g2 = cgamma(c) * cgamma(a + b - c) / (cgamma(a) * cgamma(b));
        return g1 * hyp2f1_series(a, b, a + b - c + 1.0, w)
             + g2 * std::pow(std::complex<double>(w, 0.0), c - a - b)
                  * hyp2f1_series(c - a, c - b, c - a - b + 1.0, w);
    } else if (z_real <= 1.5) {
        // z = z_real - i0 => 1 - z = (z_real - 1) * e^{+i*pi}
        const double w = -(z_real - 1.0);
        const std::complex<double> w_pow =
            std::pow(std::complex<double>(z_real - 1.0, 0.0), std::complex<double>(0.0, -2.0 * eta))
            * std::exp(2.0 * PI * eta);
        const std::complex<double> g1 = cgamma(c) * cgamma(c - a - b) / (cgamma(c - a) * cgamma(c - b));
        const std::complex<double> g2 = cgamma(c) * cgamma(a + b - c) / (cgamma(a) * cgamma(b));
        return g1 * hyp2f1_series(a, b, a + b - c + 1.0, w)
             + g2 * w_pow * hyp2f1_series(c - a, c - b, c - a - b + 1.0, w);
    } else {
        // DLMF 15.8.8 for 2F1(a, a+1; 1; z_real - i0), -z = z_real * e^{+i*pi}
        const std::complex<double> ln_mz(std::log(z_real), PI);
        const std::complex<double> mz_ma =
            std::pow(std::complex<double>(z_real, 0.0), -a) * std::exp(std::complex<double>(0.0, -PI) * a);
        const std::complex<double> mz_ma1 =
            std::pow(std::complex<double>(z_real, 0.0), -a - 1.0) * std::exp(std::complex<double>(0.0, -PI) * (a + 1.0));
        const std::complex<double> t1 = mz_ma / (cgamma(a + 1.0) * cgamma(1.0 - a));

        const double inv_z = 1.0 / z_real;
        std::complex<double> sum(0.0, 0.0);
        std::complex<double> coeff(1.0, 0.0);
        for (int n = 0; n < 300; ++n) {
            if (n > 0) {
                coeff *= (a + double(n)) * (a + double(n)) * inv_z / (double(n) * double(n + 1));
            }
            const std::complex<double> bracket =
                ln_mz + cdigamma(double(n + 1)) + cdigamma(double(n + 2))
                - cdigamma(a + double(n + 1)) - cdigamma(-a - double(n));
            const std::complex<double> term = coeff * bracket;
            sum += term;
            if (std::abs(term) < 1e-15 * std::abs(sum)) break;
        }
        const std::complex<double> t2 = -mz_ma1 / (cgamma(a) * cgamma(-a)) * sum;
        return t1 + t2;
    }
}

std::complex<double> fc_amplitude(double k_fminv, double a_B, const StrongParams& sp) {
    const double eta = 1.0 / (k_fminv * a_B);
    const double Ac = gamow_factor(eta);
    const double re_inv = (1.0 / sp.f0) + 0.5 * sp.d0 * k_fminv * k_fminv - (2.0 / a_B) * h_eta(eta);
    const double im_inv = -k_fminv * Ac;
    return 1.0 / std::complex<double>(re_inv, im_inv);
}

PPFsiCalculator::PPFsiCalculator(double mass_MeV, PairType pair_type, int n_nodes)
    : mass_MeV_(mass_MeV),
      a_B_(2.0 * HBARC / (ALPHA_EM * mass_MeV)),
      pair_type_(pair_type),
      n_nodes_(n_nodes) {
    if (n_nodes_ < 8) {
        throw std::invalid_argument("n_nodes must be >= 8");
    }
    compute_gauss_legendre_01(n_nodes_, gl_x_, gl_w_);
}

double PPFsiCalculator::levy_D0(double R, double alpha, double beta_T) {
    const double d0_lcms = std::tgamma(3.0 / alpha) / (2.0 * PI * PI * alpha * R * R * R);
    if (beta_T <= 0.0) return d0_lcms;
    return std::sqrt(1.0 - beta_T * beta_T) * d0_lcms;
}

double PPFsiCalculator::levy_fs(double q_fminv, double R, double alpha, double beta_T) {
    const double qR = q_fminv * R;
    if (qR <= 0.0) return 1.0;
    const double qR_a = std::pow(qR, alpha);
    if (beta_T <= 0.0) {
        return (qR_a > 700.0) ? 0.0 : std::exp(-qR_a);
    }
    // Exact LCMS -> PCMS spherical average: int_0^1 dy exp(-(qR)^alpha * (1 + beta_T^2/(1-beta_T^2) * y^2)^(alpha/2))
    const auto& gl = static_gl();
    const double g2m1 = (beta_T * beta_T) / (1.0 - beta_T * beta_T);
    const double half_a = 0.5 * alpha;
    double tot = 0.0;
    for (std::size_t i = 0; i < gl.x16.size(); ++i) {
        const double y = gl.x16[i];
        const double expo = qR_a * std::pow(1.0 + g2m1 * y * y, half_a);
        if (expo < 700.0) {
            tot += gl.w16[i] * std::exp(-expo);
        }
    }
    return tot;
}

KernelBin PPFsiCalculator::build_bin(double k_MeV) const {
    KernelBin b;
    b.k_MeV = k_MeV;
    b.k = k_MeV / HBARC;
    b.eta = 1.0 / (b.k * a_B_);
    b.Gamma_1mieta = cgamma(std::complex<double>(1.0, -b.eta));
    b.N = std::exp(-0.5 * PI * b.eta) * std::conj(b.Gamma_1mieta);
    b.N2 = std::norm(b.N);

    const double g2 = std::norm(b.Gamma_1mieta);
    const double exp_pi_eta = std::exp(PI * b.eta);
    const std::complex<double> i_over_pi_g = std::complex<double>(0.0, 1.0) / (PI * b.Gamma_1mieta);

    b.q_low.resize(n_nodes_);
    b.q_high.resize(n_nodes_);
    b.K1_low.resize(n_nodes_);
    b.K1_high.resize(n_nodes_);
    b.K2_low.resize(n_nodes_);
    b.K2_high.resize(n_nodes_);
    b.K3_low.resize(n_nodes_);
    b.K3_high.resize(n_nodes_);
    b.K4_low.resize(n_nodes_);
    b.K4_high.resize(n_nodes_);

    for (int j = 0; j < n_nodes_; ++j) {
        const double x = gl_x_[j];
        const double w = gl_w_[j];
        const double inv_x = 1.0 / x;
        const double inv_x3 = inv_x * inv_x * inv_x;

        b.q_low[j]  = 2.0 * b.k * x;
        b.q_high[j] = 2.0 * b.k * inv_x;

        // K1 from Nagy et al. (2023) Eq. (51): I1 = 1 - (2/pi) * int_0^1 dx Im[...]
        const std::complex<double> c1_low =
            std::pow(std::complex<double>(1.0 + inv_x, 0.0), std::complex<double>(0.0, 2.0 * b.eta))
            * F_plus(b.eta, inv_x * inv_x);
        const std::complex<double> c1_high =
            std::pow(std::complex<double>(1.0 + x, 0.0), std::complex<double>(0.0, 2.0 * b.eta))
            * F_plus(b.eta, x * x);
        b.K1_low[j]  = -(2.0 / PI) * w * (c1_low.imag() / x);
        b.K1_high[j] = -(2.0 / PI) * w * (c1_high.imag() / x);

        // K2 from Nagy et al. (2023) Eq. (52): I2 = f(2k) - (2/pi) * int_0^1 dx ...
        const double s_log = std::sin(b.eta * std::log((1.0 + x) / (1.0 - x))) / (x * (x + 1.0));
        b.K2_low[j]  = +(2.0 / PI) * w * s_log * (x * x * exp_pi_eta / (1.0 - x));
        b.K2_high[j] = -(2.0 / PI) * w * s_log / (1.0 - x);

        // K3 from Laplace-space W3(eta, xi)
        b.K3_low[j]  = w * x * W3_kernel(b.eta, x, g2);
        b.K3_high[j] = w * inv_x3 * W3_kernel(b.eta, inv_x, g2);

        // K4 from contour-rotated W4(eta, xi) = L_rot(-xi) - L_rot(+xi)
        b.K4_low[j]  = i_over_pi_g * w * x * (L_rot(b.eta, -x) - L_rot(b.eta, x));
        b.K4_high[j] = i_over_pi_g * w * inv_x3 * (L_rot(b.eta, -inv_x) - L_rot(b.eta, inv_x));
    }
    return b;
}

void PPFsiCalculator::precompute_bins(const std::vector<double>& k_MeV_bins) {
    bins_.clear();
    bins_.reserve(k_MeV_bins.size());
    for (double k_MeV : k_MeV_bins) {
        bins_.push_back(build_bin(k_MeV));
    }
}

ComponentBreakdown PPFsiCalculator::assemble(const KernelBin& b,
                                             double I1, double I2, double I3,
                                             std::complex<double> I4,
                                             double D0, double lambda,
                                             const StrongParams& sp) const {
    const std::complex<double> fc = fc_amplitude(b.k, a_B_, sp);
    const double fc2 = std::norm(fc);
    const double exp_half = std::exp(0.5 * PI * b.eta);
    const double exp_full = exp_half * exp_half;

    // Spin/statistics weights:
    //   ProtonProton:   1/4 singlet (symm + strong) + 3/4 triplet (antisymm, Coulomb only)
    //   IdenticalBoson: symmetrized + strong
    //   NonIdentical:   no exchange term, 1/2 of boson strong terms
    double w_exch = -0.5;
    double w_str  = 1.0; // multiplier on pp strong terms (1.0 for pp, 4.0 for boson, 2.0 for non-identical)
    if (pair_type_ == PairType::IdenticalBoson) {
        w_exch = +1.0;
        w_str  = 4.0;
    } else if (pair_type_ == PairType::NonIdentical) {
        w_exch = 0.0;
        w_str  = 2.0;
    }

    const double c_coul = b.N2 * (I1 + w_exch * I2);
    const double c_int  = w_str * 2.0 * b.k * exp_half * b.N2
                          * (std::complex<double>(0.0, 1.0) * std::conj(b.N) * std::conj(fc) * I4).real();
    const double c_sq   = w_str * 2.0 * b.k * b.k * exp_full * (b.N2 * b.N2) * fc2 * I3;
    const double c_eff  = sp.include_eff_range
                          ? (-w_str * PI * D0 * b.N2 * fc2 * sp.d0)
                          : 0.0;

    const double c_core = c_coul + c_int + c_sq + c_eff;
    ComponentBreakdown out;
    out.C_coulomb  = c_coul;
    out.C_interf   = c_int;
    out.C_strong2  = c_sq;
    out.C_effrange = c_eff;
    out.C_total    = (1.0 - lambda) + lambda * c_core;
    return out;
}

ComponentBreakdown PPFsiCalculator::evaluate_bin_general(std::size_t bin_idx,
                                                         const std::function<double(double)>& f_s,
                                                         double D0,
                                                         double lambda,
                                                         const StrongParams& sp) const {
    const KernelBin& b = bins_.at(bin_idx);
    const double f2k = f_s(2.0 * b.k);

    double I1 = 1.0;
    double I2 = f2k;
    double I3 = 0.0;
    std::complex<double> I4(0.0, 0.0);

    for (int j = 0; j < n_nodes_; ++j) {
        const double fl = f_s(b.q_low[j]);
        const double fh = f_s(b.q_high[j]);

        I1 += b.K1_low[j] * (fl - 1.0) + b.K1_high[j] * (fh - 1.0);
        I2 += b.K2_low[j] * (fl - f2k) + b.K2_high[j] * (fh - f2k);
        I3 += b.K3_low[j] * fl + b.K3_high[j] * fh;
        I4 += b.K4_low[j] * fl + b.K4_high[j] * fh;
    }
    return assemble(b, I1, I2, I3, I4, D0, lambda, sp);
}

ComponentBreakdown PPFsiCalculator::evaluate_bin_breakdown(std::size_t bin_idx,
                                                           const LevySourceParams& src,
                                                           const StrongParams& sp) const {
    const double D0 = levy_D0(src.R, src.alpha, src.beta_T);
    const KernelBin& b = bins_.at(bin_idx);
    const double f2k = levy_fs(2.0 * b.k, src.R, src.alpha, src.beta_T);

    double I1 = 1.0;
    double I2 = f2k;
    double I3 = 0.0;
    std::complex<double> I4(0.0, 0.0);

    for (int j = 0; j < n_nodes_; ++j) {
        const double fl = levy_fs(b.q_low[j],  src.R, src.alpha, src.beta_T);
        const double fh = levy_fs(b.q_high[j], src.R, src.alpha, src.beta_T);

        I1 += b.K1_low[j] * (fl - 1.0) + b.K1_high[j] * (fh - 1.0);
        I2 += b.K2_low[j] * (fl - f2k) + b.K2_high[j] * (fh - f2k);
        I3 += b.K3_low[j] * fl + b.K3_high[j] * fh;
        I4 += b.K4_low[j] * fl + b.K4_high[j] * fh;
    }
    return assemble(b, I1, I2, I3, I4, D0, src.lambda, sp);
}

double PPFsiCalculator::evaluate_bin(std::size_t bin_idx,
                                     const LevySourceParams& src,
                                     const StrongParams& sp) const {
    return evaluate_bin_breakdown(bin_idx, src, sp).C_total;
}

ComponentBreakdown PPFsiCalculator::evaluate_direct(double k_MeV,
                                                    const LevySourceParams& src,
                                                    const StrongParams& sp) const {
    const KernelBin b = build_bin(k_MeV);
    const double D0 = levy_D0(src.R, src.alpha, src.beta_T);
    const double f2k = levy_fs(2.0 * b.k, src.R, src.alpha, src.beta_T);

    double I1 = 1.0;
    double I2 = f2k;
    double I3 = 0.0;
    std::complex<double> I4(0.0, 0.0);

    for (int j = 0; j < n_nodes_; ++j) {
        const double fl = levy_fs(b.q_low[j],  src.R, src.alpha, src.beta_T);
        const double fh = levy_fs(b.q_high[j], src.R, src.alpha, src.beta_T);

        I1 += b.K1_low[j] * (fl - 1.0) + b.K1_high[j] * (fh - 1.0);
        I2 += b.K2_low[j] * (fl - f2k) + b.K2_high[j] * (fh - f2k);
        I3 += b.K3_low[j] * fl + b.K3_high[j] * fh;
        I4 += b.K4_low[j] * fl + b.K4_high[j] * fh;
    }
    return assemble(b, I1, I2, I3, I4, D0, src.lambda, sp);
}

} // namespace ppfsi
