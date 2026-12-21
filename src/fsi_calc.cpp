#include "fsi_calc.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>

namespace fsi {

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

cplx hyp2f1_series(cplx a, cplx b, cplx c, cplx z) {
    cplx term(1.0, 0.0);
    cplx sum = term;
    for (int n = 1; n < 400; ++n) {
        term *= (a + double(n - 1)) * (b + double(n - 1)) * z /
                ((c + double(n - 1)) * double(n));
        sum += term;
        if (std::abs(term) < 1e-15 * std::abs(sum)) break;
    }
    return sum;
}

// Smooth real-arithmetic integrand h_tilde(eta, p). For eta > 0 it lies in [|N|^2, 1];
// for attractive Coulomb (eta < 0) it exceeds 1 and varies faster, so more inner nodes are used.
double h_tilde(double eta, double p, const std::vector<double>& xs, const std::vector<double>& ws) {
    double tot = 0.0;
    for (std::size_t i = 0; i < xs.size(); ++i) {
        const double u = xs[i];
        const double v = 1.0 - u;
        const double pu = p * u;
        const double pv = p * v;
        const double decay = std::exp(-eta * (std::atan2(1.0, pu) + std::atan2(1.0, pv)));
        const double ratio = (v * v * (1.0 + pu * pu)) / (u * u * (1.0 + pv * pv));
        const double phase = 0.5 * eta * std::log(ratio);
        tot += ws[i] * decay * std::cos(phase);
    }
    return tot;
}

// Universal W3(eta, xi) kernel for I3(k); W3(0, xi) = 1
double W3_kernel(double eta, double xi, double gamma_1mieta_sq,
                 const std::vector<double>& xo, const std::vector<double>& wo,
                 const std::vector<double>& xu, const std::vector<double>& wu) {
    double tot = 0.0;
    for (std::size_t i = 0; i < xo.size(); ++i) {
        const double th = 0.5 * PI * xo[i];
        const double s = std::sin(th);
        const double p = xi * std::tan(th);
        tot += wo[i] * (0.5 * PI) * s * s * h_tilde(eta, p, xu, wu);
    }
    return (4.0 / (PI * gamma_1mieta_sq)) * tot;
}

// Q_eta(p) of the Nicholson-type representation F0^2 + G0^2 = 2 rho int_0^inf dp e^{-2 rho p} Q_eta(p)
// (Brune, Hale, Paris, Phys. Rev. C 97, 024603 (2018), Eq. (16) with l = 0):
//   Q_eta(p) = exp(2 eta atan p) 2F1(-i eta, i eta; 1; z),  z = p^2 / (1 + p^2),
// which is real. 2F1 is summed directly (positive terms) for z <= z_switch, and above it from the
// connection formula at z = 1 (DLMF 15.8.10 with m = 1, all terms real):
//   2F1 = (1/|Gamma(1+i eta)|^2) [1 + eta^2 w sum_k c_k w^k (ln w + beta_k)],  w = 1 - z,
//   c_k = prod_{j<=k} (j^2 + eta^2) / (k! (k+1)!),  beta_k = -psi(k+1) - psi(k+2) + 2 Re psi(k+1+i eta).
// For large |eta| that formula cancels unless w is small, so z_switch moves towards 1 there.
class QEta {
public:
    explicit QEta(double eta) : eta_(eta), eta2_(eta * eta) {
        const double a = PI * std::abs(eta);
        inv_g2_ = (a < 1e-12) ? 1.0 : std::sinh(a) / a;
        beta_.resize(kMaxConn);
        double b = 2.0 * 0.57721566490153286 - 1.0 + 2.0 * cdigamma(cplx(1.0, eta)).real();
        beta_[0] = b;
        for (int k = 1; k < kMaxConn; ++k) {
            b += -1.0 / k - 1.0 / (k + 1.0) + 2.0 * k / (double(k) * k + eta2_);
            beta_[k] = b;
        }
        // largest w = 1 - z (halving from 1/2) at which the connection formula loses < 3 digits
        double w = 0.5;
        while (w > 1.0 / 1024.0 && conn_condition(w) > 1e3) w *= 0.5;
        z_switch_ = 1.0 - w;
    }
    double operator()(double p) const {
        const double p2 = p * p;
        const double w = 1.0 / (1.0 + p2);
        const double z = p2 * w;
        const double F = (z <= z_switch_) ? F_direct(z) : F_conn(w, nullptr);
        return std::exp(2.0 * eta_ * std::atan(p)) * F;
    }
private:
    static constexpr int kMaxConn = 400;
    double eta_, eta2_, inv_g2_, z_switch_;
    std::vector<double> beta_;

    double F_direct(double z) const {
        double s = 1.0, d = 1.0;
        for (int n = 0; n < 200000; ++n) {
            const double ratio = (double(n) * n + eta2_) / ((n + 1.0) * (n + 1.0)) * z;
            d *= ratio;
            s += d;
            if (ratio < 1.0 && d < 1e-17 * s) break;
        }
        return s;
    }
    // abs_sum (optional) receives eta^2 w sum_k |term_k|, for the condition estimate
    double F_conn(double w, double* abs_sum) const {
        const double lw = std::log(w);
        double S = 0.0, A = 0.0, cw = 1.0;
        for (int k = 0; k < kMaxConn; ++k) {
            const double term = cw * (lw + beta_[k]);
            S += term;
            A += std::abs(term);
            const double ratio = ((k + 1.0) * (k + 1.0) + eta2_) / ((k + 1.0) * (k + 2.0)) * w;
            if (ratio < 1.0 && std::abs(term) < 1e-17 * std::abs(S)) break;
            cw *= ratio;
        }
        if (abs_sum) *abs_sum = eta2_ * w * A;
        return inv_g2_ * (1.0 + eta2_ * w * S);
    }
    double conn_condition(double w) const {
        double A = 0.0;
        const double F = F_conn(w, &A);
        return A / std::abs(F / inv_g2_);
    }
};

// W3(eta, xi) = (2 e^{-pi eta} xi / pi) int_0^inf dp Q_eta(p) / (p^2 + xi^2), equivalent to W3_kernel
// (detailed derivation, Proposition "Single-integral form of W3"). Three Gauss-Legendre pieces resolve
// both scales, p ~ xi of the weight and p ~ 1/(1+|eta|) ... 1+|eta| of Q_eta:
//   [0, pA] in p, [pA, pB] in ln p, [pB, inf) in u = pB / p,  pA = min(xi,1)/(1+|eta|), pB = max(xi,1)(1+|eta|).
double W3_single(const QEta& Q, double eta, double xi,
                 const std::vector<double>& xs, const std::vector<double>& ws) {
    const double s = 1.0 + std::abs(eta);
    const double pA = std::min(xi, 1.0) / s;
    const double pB = std::max(xi, 1.0) * s;
    const double xi2 = xi * xi;
    const double tA = std::log(pA);
    const double L = std::log(pB) - tA;
    double tot = 0.0;
    for (std::size_t i = 0; i < xs.size(); ++i) {
        const double pa = pA * xs[i];
        tot += ws[i] * pA * Q(pa) / (pa * pa + xi2);
        const double pb = std::exp(tA + L * xs[i]);
        tot += ws[i] * L * Q(pb) * pb / (pb * pb + xi2);
        const double u = xs[i];
        tot += ws[i] * Q(pB / u) * pB / (pB * pB + xi2 * u * u);
    }
    return (2.0 / PI) * std::exp(-PI * eta) * xi * tot;
}

// Gauss-Legendre on [0,1] mapped by u = t^3 (10 - 15 t + 6 t^2), which clusters nodes at both
// ends where h_tilde's integrand behaves like cos(eta ln u) (non-smooth for plain GL).
void mapped_rule_01(int n, std::vector<double>& xs, std::vector<double>& ws) {
    std::vector<double> t, w;
    compute_gauss_legendre_01(n, t, w);
    xs.resize(n);
    ws.resize(n);
    for (int i = 0; i < n; ++i) {
        const double ti = t[i];
        xs[i] = ti * ti * ti * (10.0 - 15.0 * ti + 6.0 * ti * ti);
        ws[i] = w[i] * 30.0 * ti * ti * (1.0 - ti) * (1.0 - ti);
    }
}

// Contour-rotated L_eta(alpha) for I4(k), pole- and cut-free in Q4 for Im(alpha) <= 0
cplx L_rot(double eta, double alpha) {
    const auto& gl = static_gl();
    const cplx ieta(0.0, eta);
    const cplx p1(-1.0, eta);
    const cplx p2(-1.0, -eta);

    auto eval_integrand = [&](double s) -> cplx {
        const cplx f1 = std::pow(cplx(1.0, 1.0 / s), ieta);
        const cplx f2 = std::pow(cplx(alpha, -s), p1);
        const cplx f3 = std::pow(cplx(alpha + 1.0, -s), p2);
        return f1 * f2 * f3;
    };

    const double edges[] = {0.0, 1e-5, 1e-3, 1e-1, 1.0, 5.0};
    cplx tot(0.0, 0.0);
    for (int seg = 0; seg < 5; ++seg) {
        const double a = edges[seg];
        const double ds = edges[seg + 1] - a;
        for (std::size_t i = 0; i < gl.x32.size(); ++i) {
            tot += gl.w32[i] * ds * eval_integrand(a + ds * gl.x32[i]);
        }
    }
    for (std::size_t i = 0; i < gl.x32.size(); ++i) {
        const double u = gl.x32[i];
        const double s = 5.0 / u;
        const double ds_du = 5.0 / (u * u);
        tot += gl.w32[i] * ds_du * eval_integrand(s);
    }
    return cplx(0.0, -1.0) * tot;
}

// Closed form of L_rot at eta = 0: ln(alpha + 1 - i0) - ln(alpha - i0)
cplx L_eta0(double alpha) {
    const cplx l1(std::log(std::abs(alpha + 1.0)), (alpha + 1.0 < 0.0) ? -PI : 0.0);
    const cplx l2(std::log(std::abs(alpha)), (alpha < 0.0) ? -PI : 0.0);
    return l1 - l2;
}

// W4(eta, xi) by the reflection identity (detailed derivation, Proposition "Reflection identity"):
//   W4 = -2 Re L(xi) - T(xi),   T = A_c xi^-2 (1 + 1/xi)^{2 i eta} 2F1(1 + i eta, 1 + i eta; 2; xi^-2 - i0),
//   L(xi) = int_0^inf dsigma exp(i eta Lambda(sigma)) / ((sigma + xi)(sigma + xi + 1)),
//   Lambda(sigma) = ln(1 + xi / (sigma (sigma + xi + 1))).
// Re L: sigma in [0, a], a = min(xi, 1)/4, from the Taylor series of the smooth factor against sigma^{-i eta}
// (the phase winds as eta ln sigma there); [a, B], B = 4 (xi + 1), Gauss-Legendre panels in ln sigma;
// [B, inf) one panel in t = B / sigma.
// T: z = xi^-2 <= zA direct series; zA < z <= zB connection formula at z = 1 (DLMF 15.8.4);
// z > zB expansion in 1/z = xi^2 (DLMF 15.8.8 with a = b), where A_c cancels:
//   T = -(1 + xi)^{2 i eta} sum_k c_k [ -2 ln xi + i pi (1 + coth(pi eta)) + 2 psi(k+1) - 2 psi(1+i eta+k) + 1/(i eta + k) ],
//   c_0 = 1, c_k = c_{k-1} (i eta + k)(i eta + k - 1) xi^2 / k^2.
class W4Refl {
public:
    explicit W4Refl(double eta) : eta_(eta), nu_(0.0, eta) {
        Ac_ = gamow_factor(eta);
        const double ae = std::abs(eta);
        zA_ = (ae <= 4.0) ? 0.5 : 0.3;
        zB_ = (ae <= 4.0) ? 1.6 : 1.8;
        // connection-formula coefficients, a = b = 1 + nu, c = 2
        g1_ = cgamma(-2.0 * nu_) / (cgamma(1.0 - nu_) * cgamma(1.0 - nu_));
        g2_ = cgamma(2.0 * nu_) / (cgamma(1.0 + nu_) * cgamma(1.0 + nu_));
        psi1nu_ = cdigamma(1.0 + nu_);
        // i pi (1 + coth(pi eta)) and, for k = 0, 1/(i eta) + i pi coth(pi eta) = i (pi coth(pi eta) - 1/eta)
        const double x = PI * eta;
        const double coth_m_inv = (std::abs(x) < 1e-3) ? (x / 3.0 - x * x * x / 45.0) : (1.0 / std::tanh(x) - 1.0 / x);
        ipi_coth_ = cplx(0.0, PI / std::tanh(x));
        k0_extra_ = cplx(0.0, PI * coth_m_inv);   // 1/(i eta) + i pi coth(pi eta)
        // panel width in ln sigma: the phase varies by up to |eta| per unit of ln sigma
        h_ = std::min(2.0, 8.0 / std::max(1.0, ae));
    }

    cplx operator()(double xi) const { return cplx(-2.0 * ReL(xi), 0.0) - T(xi); }

    double ReL(double xi) const {
        const auto& gl = static_gl();
        const double a = 0.25 * std::min(xi, 1.0);
        const double B = 4.0 * (xi + 1.0);
        double tot = left_piece(xi, a);
        // middle: u = ln sigma in [ln a, ln B]
        const double ua = std::log(a), ub = std::log(B);
        const int np = std::max(1, int(std::ceil((ub - ua) / h_)));
        const double hu = (ub - ua) / np;
        for (int p = 0; p < np; ++p) {
            const double u0 = ua + p * hu;
            for (std::size_t i = 0; i < gl.x16.size(); ++i) {
                const double s = std::exp(u0 + hu * gl.x16[i]);
                const double lam = std::log1p(xi / (s * (s + xi + 1.0)));
                tot += gl.w16[i] * hu * s * std::cos(eta_ * lam) / ((s + xi) * (s + xi + 1.0));
            }
        }
        // tail: sigma = B / t, t in (0, 1]
        for (std::size_t i = 0; i < gl.x16.size(); ++i) {
            const double t = gl.x16[i];
            const double lam = std::log1p(xi * t * t / (B * (B + (xi + 1.0) * t)));
            tot += gl.w16[i] * B * std::cos(eta_ * lam) / ((B + xi * t) * (B + (xi + 1.0) * t));
        }
        return tot;
    }

    cplx T(double xi) const {
        const double z = 1.0 / (xi * xi);
        if (z <= zA_) {
            const cplx ph = std::exp(cplx(0.0, 2.0 * eta_ * std::log1p(1.0 / xi)));
            return Ac_ * z * ph * F2_direct(z);
        }
        if (z <= zB_) {
            const cplx ph = std::exp(cplx(0.0, 2.0 * eta_ * std::log1p(1.0 / xi)));
            return Ac_ * z * ph * F2_connection(z);
        }
        return T_large_z(xi);
    }

private:
    double eta_, Ac_, zA_, zB_, h_;
    cplx nu_, g1_, g2_, psi1nu_, ipi_coth_, k0_extra_;

    // int_0^a dsigma sigma^{-nu} A(sigma), A = (1+sigma)^nu (xi+sigma)^{nu-1} (1+xi+sigma)^{-nu-1} = sum a_n sigma^n,
    // from P A' = Q A with P = (1+sigma)(xi+sigma)(1+xi+sigma); real part returned
    double left_piece(double xi, double a) const {
        const cplx nu = nu_;
        const double p0 = xi * (1.0 + xi), p1 = xi * xi + 3.0 * xi + 1.0, p2 = 2.0 * (1.0 + xi);
        const cplx q0 = nu * xi * (1.0 + xi) + (nu - 1.0) * (1.0 + xi) - (nu + 1.0) * xi;
        const cplx q1 = nu * (1.0 + 2.0 * xi) + (nu - 1.0) * (2.0 + xi) - (nu + 1.0) * (1.0 + xi);
        const cplx q2 = nu - 2.0;
        // a_0 = xi^{nu-1} (1+xi)^{-nu-1}
        cplx an = std::exp(cplx(-std::log(xi) - std::log1p(xi), eta_ * (std::log(xi) - std::log1p(xi))));
        cplx am1(0.0, 0.0), am2(0.0, 0.0);
        // sum_n a_n a^{n+1-nu} / (n+1-nu); work with a_n a^n to keep terms O(4^-n)
        const cplx a_mnu = std::exp(cplx(0.0, -eta_ * std::log(a)));
        cplx sum(0.0, 0.0);
        double apow = 1.0;   // a^n
        for (int n = 0; n < 200; ++n) {
            const cplx term = an * apow / (double(n) + 1.0 - nu);
            sum += term;
            if (n > 4 && std::abs(term) < 1e-17 * std::abs(sum)) break;
            const cplx anp1 = (q0 * an + q1 * am1 + q2 * am2 - p1 * double(n) * an - p2 * double(n - 1) * am1
                               - double(n - 2) * am2) / (p0 * (n + 1.0));
            am2 = am1; am1 = an; an = anp1;
            apow *= a;
        }
        return (a * a_mnu * sum).real();
    }

    // 2F1(1+nu, 1+nu; 2; z), 0 < z < 1
    cplx F2_direct(double z) const {
        cplx term(1.0, 0.0), s(1.0, 0.0);
        for (int k = 0; k < 5000; ++k) {
            term *= (1.0 + nu_ + double(k)) * (1.0 + nu_ + double(k)) / ((k + 1.0) * (k + 2.0)) * z;
            s += term;
            if (k > 4 && std::abs(term) < 1e-17 * std::abs(s)) break;
        }
        return s;
    }
    // DLMF 15.8.4: 2F1(a,b;c;z) = g1 2F1(a,b;a+b-c+1;1-z) + (1-z)^{c-a-b} g2 2F1(c-a,c-b;c-a-b+1;1-z),
    // a = b = 1+nu, c = 2; for z > 1 (z - i0): (1-z)^{-2nu} = (z-1)^{-2nu} e^{2 pi eta}
    cplx F2_connection(double z) const {
        const double w = 1.0 - z;
        const cplx s1 = hyp2f1_series(1.0 + nu_, 1.0 + nu_, 1.0 + 2.0 * nu_, cplx(w, 0.0));
        const cplx s2 = hyp2f1_series(1.0 - nu_, 1.0 - nu_, 1.0 - 2.0 * nu_, cplx(w, 0.0));
        const double aw = std::abs(w);
        cplx pw = std::exp(cplx(0.0, -2.0 * eta_ * std::log(aw)));
        if (w < 0.0) pw *= std::exp(2.0 * PI * eta_);
        return g1_ * s1 + pw * g2_ * s2;
    }
    cplx T_large_z(double xi) const {
        const double y = xi * xi;
        const cplx base(-2.0 * std::log(xi), 0.0);
        const cplx ipi1 = cplx(0.0, PI) + ipi_coth_;   // i pi (1 + coth(pi eta))
        cplx c(1.0, 0.0), sum(0.0, 0.0);
        double psik = -0.57721566490153286;  // psi(1)
        cplx psinu = psi1nu_;                 // psi(1 + nu)
        for (int k = 0; k < 5000; ++k) {
            if (k > 0) {
                c *= (nu_ + double(k)) * (nu_ + double(k - 1)) / (double(k) * k) * y;
                psik += 1.0 / k;
                psinu += 1.0 / (nu_ + double(k));
            }
            const cplx extra = (k == 0) ? (cplx(0.0, PI) + k0_extra_) : (ipi1 + 1.0 / (nu_ + double(k)));
            const cplx term = c * (base + 2.0 * psik - 2.0 * psinu + extra);
            sum += term;
            if (k > 4 && std::abs(term) < 1e-17 * std::abs(sum)) break;
        }
        return -std::exp(cplx(0.0, 2.0 * eta_ * std::log1p(xi))) * sum;
    }
};

template <class F>
Integrals integrate_bin(const KernelBin& b, F&& f) {
    Integrals I;
    const double f2k = f(2.0 * b.k);
    I.I1 = 1.0;
    I.I2 = f2k;
    const bool has_k1 = !b.K1_low.empty();
    const bool has_k2 = !b.K2_low.empty();
    const std::size_t n = b.q_low.size();
    for (std::size_t j = 0; j < n; ++j) {
        const double fl = f(b.q_low[j]);
        const double fh = f(b.q_high[j]);
        if (has_k1) I.I1 += b.K1_low[j] * (fl - 1.0) + b.K1_high[j] * (fh - 1.0);
        if (has_k2) I.I2 += b.K2_low[j] * (fl - f2k) + b.K2_high[j] * (fh - f2k);
        I.I3 += b.K3_low[j] * fl + b.K3_high[j] * fh;
        I.I4 += b.K4_low[j] * fl + b.K4_high[j] * fh;
    }
    return I;
}

double safe_pow_exp(double qR_a) { return (qR_a > 700.0) ? 0.0 : std::exp(-qR_a); }

} // namespace

// ================================================================ special functions

cplx cgamma(cplx z) {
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
    cplx x(p[0], 0.0);
    for (int i = 1; i < 9; ++i) {
        x += p[i] / (z + double(i));
    }
    const cplx t = z + 7.5;
    return std::sqrt(2.0 * PI) * std::pow(t, z + 0.5) * std::exp(-t) * x;
}

cplx cdigamma(cplx z) {
    if (z.real() < 0.5) {
        return cdigamma(1.0 - z) - PI / std::tan(PI * z);
    }
    cplx res(0.0, 0.0);
    while (std::abs(z) < 10.0) {
        res -= 1.0 / z;
        z += 1.0;
    }
    const cplx inv = 1.0 / z;
    const cplx inv2 = inv * inv;
    res += std::log(z) - 0.5 * inv - inv2 * (
        1.0 / 12.0 - inv2 * (
            1.0 / 120.0 - inv2 * (
                1.0 / 252.0 - inv2 * (
                    1.0 / 240.0 - inv2 * (1.0 / 132.0)))));
    return res;
}

double gamow_factor(double eta) {
    if (std::abs(eta) < 1e-12) return 1.0;
    return (2.0 * PI * eta) / std::expm1(2.0 * PI * eta);
}

double h_eta(double eta) {
    return cdigamma(cplx(1.0, eta)).real() - std::log(std::abs(eta));
}

double two_k_eta_h(double k_fminv, double eta) {
    if (eta == 0.0) return 0.0;
    return 2.0 * k_fminv * eta * h_eta(eta);
}

cplx F_plus(double eta, double z_real) {
    const cplx a(0.0, eta);
    const cplx b(1.0, eta);
    const cplx c(1.0, 0.0);

    if (z_real <= 0.5) {
        return hyp2f1_series(a, b, c, cplx(z_real, 0.0));
    } else if (z_real < 1.0) {
        const double w = 1.0 - z_real;
        const cplx g1 = cgamma(c) * cgamma(c - a - b) / (cgamma(c - a) * cgamma(c - b));
        const cplx g2 = cgamma(c) * cgamma(a + b - c) / (cgamma(a) * cgamma(b));
        return g1 * hyp2f1_series(a, b, a + b - c + 1.0, w)
             + g2 * std::pow(cplx(w, 0.0), c - a - b)
                  * hyp2f1_series(c - a, c - b, c - a - b + 1.0, w);
    } else if (z_real <= 1.5) {
        // z = z_real - i0 => 1 - z = (z_real - 1) * e^{+i*pi}
        const double w = -(z_real - 1.0);
        const cplx w_pow =
            std::pow(cplx(z_real - 1.0, 0.0), cplx(0.0, -2.0 * eta)) * std::exp(2.0 * PI * eta);
        const cplx g1 = cgamma(c) * cgamma(c - a - b) / (cgamma(c - a) * cgamma(c - b));
        const cplx g2 = cgamma(c) * cgamma(a + b - c) / (cgamma(a) * cgamma(b));
        return g1 * hyp2f1_series(a, b, a + b - c + 1.0, w)
             + g2 * w_pow * hyp2f1_series(c - a, c - b, c - a - b + 1.0, w);
    } else {
        // DLMF 15.8.8 for 2F1(a, a+1; 1; z_real - i0), -z = z_real * e^{+i*pi}
        const cplx ln_mz(std::log(z_real), PI);
        const cplx mz_ma = std::pow(cplx(z_real, 0.0), -a) * std::exp(cplx(0.0, -PI) * a);
        const cplx mz_ma1 = std::pow(cplx(z_real, 0.0), -a - 1.0) * std::exp(cplx(0.0, -PI) * (a + 1.0));
        const cplx t1 = mz_ma / (cgamma(a + 1.0) * cgamma(1.0 - a));

        const double inv_z = 1.0 / z_real;
        cplx sum(0.0, 0.0);
        cplx coeff(1.0, 0.0);
        for (int n = 0; n < 300; ++n) {
            if (n > 0) {
                coeff *= (a + double(n)) * (a + double(n)) * inv_z / (double(n) * double(n + 1));
            }
            const cplx bracket =
                ln_mz + cdigamma(double(n + 1)) + cdigamma(double(n + 2))
                - cdigamma(a + double(n + 1)) - cdigamma(-a - double(n));
            const cplx term = coeff * bracket;
            sum += term;
            if (std::abs(term) < 1e-15 * std::abs(sum)) break;
        }
        const cplx t2 = -mz_ma1 / (cgamma(a) * cgamma(-a)) * sum;
        return t1 + t2;
    }
}

// ================================================================ kinematics

double kstar_from_Q2(double Q2, double m1, double m2) {
    const double s = Q2 + 2.0 * (m1 * m1 + m2 * m2);
    const double sp = (m1 + m2) * (m1 + m2);
    const double sm = (m1 - m2) * (m1 - m2);
    const double k2 = (s - sp) * (s - sm) / (4.0 * s);
    return std::sqrt(std::max(0.0, k2));
}

double Q2_from_kstar(double kstar, double m1, double m2) {
    const double E = std::sqrt(m1 * m1 + kstar * kstar) + std::sqrt(m2 * m2 + kstar * kstar);
    return E * E - 2.0 * (m1 * m1 + m2 * m2);
}

// ================================================================ particles

bool Particle::is_fermion() const {
    return (std::lround(2.0 * spin) % 2) == 1;
}

namespace particles {
Particle proton()   { return {"p", M_PROTON, +1, 0.5}; }
Particle neutron()  { return {"n", M_NEUTRON, 0, 0.5}; }
Particle lambda()   { return {"Lambda", M_LAMBDA, 0, 0.5}; }
Particle sigma0()   { return {"Sigma0", M_SIGMA0, 0, 0.5}; }
Particle xi_minus() { return {"Xi-", M_XI_MINUS, -1, 0.5}; }
Particle pi_plus()  { return {"pi+", M_PION, +1, 0.0}; }
Particle pi_minus() { return {"pi-", M_PION, -1, 0.0}; }
Particle pi0()      { return {"pi0", M_PION0, 0, 0.0}; }
Particle k_plus()   { return {"K+", M_KAON, +1, 0.0}; }
Particle k_minus()  { return {"K-", M_KAON, -1, 0.0}; }
Particle k0s()      { return {"K0s", M_KAON0, 0, 0.0}; }
Particle deuteron() { return {"d", M_DEUTERON, +1, 1.0}; }
} // namespace particles

// ================================================================ amplitudes

Amplitude Amplitude::none() { return Amplitude{}; }

Amplitude Amplitude::effective_range(cplx f0, cplx d0) {
    Amplitude a;
    a.kind = Kind::EffectiveRange;
    a.f0 = f0;
    a.d0 = d0;
    return a;
}

Amplitude Amplitude::flatte(double mR, double gamma1, double gamma2, double m2a, double m2b) {
    Amplitude a;
    a.kind = Kind::Flatte;
    a.mR = mR;
    a.gamma1 = gamma1;
    a.gamma2 = gamma2;
    a.m2a = m2a;
    a.m2b = m2b;
    return a;
}

Amplitude Amplitude::callback(std::function<cplx(double)> f, double d0_corr) {
    Amplitude a;
    a.kind = Kind::Callback;
    a.f_strong = std::move(f);
    a.d0_correction = d0_corr;
    return a;
}

Amplitude Amplitude::mix(const std::vector<double>& coeff, const std::vector<Amplitude>& parts,
                         double d0_corr) {
    if (coeff.size() != parts.size()) throw std::invalid_argument("Amplitude::mix: one coefficient per part needed");
    Amplitude a;
    a.kind = Kind::Mix;
    a.mix_coeff = coeff;
    a.mix_parts = parts;
    a.d0_correction = d0_corr;
    return a;
}

cplx Amplitude::K(double k, double m1, double m2) const {
    switch (kind) {
    case Kind::EffectiveRange: {
        if (f0 == cplx(0.0, 0.0)) return cplx(1e300, 0.0);
        return cplx(1.0, 0.0) / f0 + 0.5 * d0 * k * k;
    }
    case Kind::Flatte: {
        const double kM = k * HBARC;
        const double E = std::sqrt(m1 * m1 + kM * kM) + std::sqrt(m2 * m2 + kM * kM);
        const double s = E * E;
        const double q2 = (s - (m2a + m2b) * (m2a + m2b)) * (s - (m2a - m2b) * (m2a - m2b)) / (4.0 * s);
        const cplx k2 = (q2 >= 0.0) ? cplx(std::sqrt(q2), 0.0) : cplx(0.0, std::sqrt(-q2));
        // K = 1/f + i k with f = hbarc gamma1 / (mR^2 - s - i gamma1 kM - i gamma2 k2)
        return (cplx(mR * mR - s, 0.0) - cplx(0.0, gamma2) * k2) / (HBARC * gamma1);
    }
    case Kind::Callback: {
        const cplx f = f_strong(k);
        if (f == cplx(0.0, 0.0)) return cplx(1e300, 0.0);
        return cplx(1.0, 0.0) / f + cplx(0.0, k);
    }
    case Kind::Mix: {
        const cplx f = f_strong_at(k, m1, m2);
        if (f == cplx(0.0, 0.0)) return cplx(1e300, 0.0);
        return cplx(1.0, 0.0) / f + cplx(0.0, k);
    }
    case Kind::None:
    default:
        return cplx(1e300, 0.0);
    }
}

cplx Amplitude::f_strong_at(double k, double m1, double m2) const {
    if (kind == Kind::None) return cplx(0.0, 0.0);
    if (kind == Kind::Callback) return f_strong(k);
    if (kind == Kind::Mix) {
        cplx f(0.0, 0.0);
        for (std::size_t j = 0; j < mix_parts.size(); ++j) f += mix_coeff[j] * mix_parts[j].f_strong_at(k, m1, m2);
        return f;
    }
    return cplx(1.0, 0.0) / (K(k, m1, m2) - cplx(0.0, k));
}

double Amplitude::d0_finite_range() const {
    if (kind == Kind::EffectiveRange) return d0.real();
    if (kind == Kind::None) return 0.0;
    return d0_correction;
}

cplx fc_amplitude(const Amplitude& amp, double k, double eta, double m1, double m2) {
    if (!amp.active()) return cplx(0.0, 0.0);
    if (amp.kind == Amplitude::Kind::Mix) {
        // each part is Coulomb-modified with the Coulomb interaction of this pair
        cplx f(0.0, 0.0);
        for (std::size_t j = 0; j < amp.mix_parts.size(); ++j)
            f += amp.mix_coeff[j] * fc_amplitude(amp.mix_parts[j], k, eta, m1, m2);
        return f;
    }
    const double Ac = gamow_factor(eta);
    return cplx(1.0, 0.0) / (amp.K(k, m1, m2) - two_k_eta_h(k, eta) - cplx(0.0, k * Ac));
}

// ================================================================ pairs

double PairSpec::reduced_mass() const {
    return a.mass * b.mass / (a.mass + b.mass);
}

double PairSpec::inv_bohr_radius() const {
    return double(a.charge * b.charge) * ALPHA_EM * reduced_mass() / HBARC;
}

double PairSpec::bohr_radius_fm() const {
    const double inv = inv_bohr_radius();
    return (inv == 0.0) ? HUGE_VAL : 1.0 / inv;
}

double PairSpec::exchange_weight() const {
    if (!identical) return 0.0;
    double e = 0.0;
    for (const auto& c : channels)
        if (!c.charge_exchange) e += c.weight * c.space_symmetry;
    return e;
}

void PairSpec::validate() const {
    if (a.mass <= 0.0 || b.mass <= 0.0) throw std::invalid_argument("PairSpec " + name + ": masses must be > 0");
    if (channels.empty()) throw std::invalid_argument("PairSpec " + name + ": no channels");
    double wsum = 0.0;
    for (const auto& c : channels) {
        if (c.weight < 0.0) throw std::invalid_argument("PairSpec " + name + ": negative channel weight");
        if (c.charge_exchange && identical && c.space_symmetry != 1)
            throw std::invalid_argument("PairSpec " + name + ": charge-exchange channel '" + c.name +
                                        "' of identical particles needs space_symmetry = +1");
        if (!c.charge_exchange) wsum += c.weight;
        if (identical) {
            if (c.space_symmetry != 1 && c.space_symmetry != -1)
                throw std::invalid_argument("PairSpec " + name + ": identical-pair channel '" + c.name +
                                            "' needs space_symmetry = +1 or -1");
            if (c.space_symmetry == -1 && c.amp.active())
                throw std::invalid_argument("PairSpec " + name + ": channel '" + c.name +
                                            "' is spatially antisymmetric, an s-wave amplitude is not allowed");
        } else if (c.space_symmetry != 0) {
            throw std::invalid_argument("PairSpec " + name + ": non-identical channel '" + c.name +
                                        "' needs space_symmetry = 0");
        }
    }
    if (std::abs(wsum - 1.0) > 1e-9)
        throw std::invalid_argument("PairSpec " + name + ": channel weights (without charge-exchange channels) sum to " +
                                    std::to_string(wsum) + ", not 1");
    if (!isospin.empty() && (isospin.elastic.size() != isospin.labels.size() ||
                             isospin.exchange.size() != isospin.labels.size()))
        throw std::invalid_argument("PairSpec " + name + ": inconsistent isospin map");
    if (identical && (a.mass != b.mass || a.charge != b.charge || a.spin != b.spin))
        throw std::invalid_argument("PairSpec " + name + ": identical pair with different particles");
}

int PairSpec::channel_index(const std::string& n) const {
    for (std::size_t i = 0; i < channels.size(); ++i)
        if (channels[i].name == n) return int(i);
    return -1;
}

void PairSpec::set_amplitude(const std::string& n, const Amplitude& amp) {
    const int i = channel_index(n);
    if (i < 0) {
        std::string list;
        for (const auto& c : channels) list += " '" + c.name + "'";
        throw std::invalid_argument("PairSpec " + name + ": no channel '" + n + "' (channels:" + list + ")");
    }
    if (identical && channels[i].space_symmetry == -1 && amp.active())
        throw std::invalid_argument("PairSpec " + name + ": channel '" + n + "' is spatially antisymmetric");
    channels[i].amp = amp;
}

void PairSpec::set_isospin_amplitudes(const std::string& spin_channel, const std::vector<Amplitude>& f_I,
                                      double d0_corr) {
    if (isospin.empty()) throw std::invalid_argument("PairSpec " + name + ": no isospin map (not a charge-exchange pair)");
    if (f_I.size() != isospin.labels.size())
        throw std::invalid_argument("PairSpec " + name + ": need " + std::to_string(isospin.labels.size()) +
                                    " isospin amplitudes");
    set_amplitude(spin_channel, Amplitude::mix(isospin.elastic, f_I, d0_corr));
    const int ix = channel_index(spin_channel + "-exchange");
    if (ix >= 0) channels[ix].amp = Amplitude::mix(isospin.exchange, f_I, 0.0);
}

void PairSpec::set_exchange_rate(double w) {
    if (w < 0.0) throw std::invalid_argument("PairSpec " + name + ": negative exchange rate");
    const std::string suffix = "-exchange";
    for (auto& c : channels) {
        if (!c.charge_exchange) continue;
        const std::string base = (c.name.size() > suffix.size() &&
                                  c.name.compare(c.name.size() - suffix.size(), suffix.size(), suffix) == 0)
                                     ? c.name.substr(0, c.name.size() - suffix.size()) : "";
        const int i = channel_index(base);
        if (i < 0) throw std::invalid_argument("PairSpec " + name + ": charge-exchange channel '" + c.name +
                                               "' has no spin channel '" + base + "'");
        c.weight = w * channels[i].weight;
    }
}

PairSpec PairSpec::identical_pair(const Particle& p, const Amplitude& s_wave, const std::string& name) {
    PairSpec ps;
    ps.name = name.empty() ? (p.name + p.name) : name;
    ps.a = p;
    ps.b = p;
    ps.identical = true;
    const double j = p.spin;
    const double w_symspin = (j + 1.0) / (2.0 * j + 1.0);
    const double w_antispin = j / (2.0 * j + 1.0);
    const double w_sym = p.is_fermion() ? w_antispin : w_symspin;    // spatially symmetric
    const double w_anti = p.is_fermion() ? w_symspin : w_antispin;   // spatially antisymmetric
    const bool half = std::abs(j - 0.5) < 1e-12;
    const bool zero = std::abs(j) < 1e-12;
    const std::string n_sym = half ? "singlet" : (zero ? "s-wave" : "space-symmetric");
    const std::string n_anti = half ? "triplet" : "space-antisymmetric";
    if (w_sym > 0.0) ps.channels.push_back({n_sym, w_sym, +1, s_wave});
    if (w_anti > 0.0) ps.channels.push_back({n_anti, w_anti, -1, Amplitude::none()});
    ps.validate();
    return ps;
}

PairSpec PairSpec::nonidentical_pair(const Particle& a, const Particle& b, const std::vector<Channel>& channels,
                                     const std::string& name) {
    PairSpec ps;
    ps.name = name.empty() ? (a.name + b.name) : name;
    ps.a = a;
    ps.b = b;
    ps.identical = false;
    ps.channels = channels;
    for (auto& c : ps.channels) c.space_symmetry = 0;  // charge-exchange channels keep their flag
    ps.validate();
    return ps;
}

PairSpec PairSpec::spin_half_pair(const Particle& a, const Particle& b, const Amplitude& singlet,
                                  const Amplitude& triplet, const std::string& name) {
    return nonidentical_pair(a, b, {{"singlet", 0.25, 0, singlet}, {"triplet", 0.75, 0, triplet}}, name);
}

std::vector<std::string> PairSpec::preset_names() {
    return {"pp", "Xi-Xi-", "pi+pi+", "K+K+", "LambdaLambda", "K0sK0s", "pi0pi0",
            "pLambda", "pXi-", "pi+pi-", "pK-", "pK+"};
}

PairSpec PairSpec::preset(const std::string& n) {
    using namespace particles;
    const Amplitude none = Amplitude::none();
    if (n == "pp")
        return identical_pair(proton(), Amplitude::effective_range(F0_PP_DEFAULT, D0_PP_DEFAULT), "pp");
    if (n == "Xi-Xi-") return identical_pair(xi_minus(), none, n);
    if (n == "pi+pi+") return identical_pair(pi_plus(), none, n);
    if (n == "K+K+") return identical_pair(k_plus(), none, n);
    if (n == "LambdaLambda") return identical_pair(lambda(), none, n);
    if (n == "K0sK0s") {
        // K0s K0s pairs come from K0 K0bar (strong s-wave interaction via f0(980), a0(980)) and from
        // K0 K0 or K0bar K0bar (no resonant interaction). For symmetric K0/K0bar production half of the
        // pairs are K0 K0bar (Lednicky-Lyuboshitz; ALICE). Both parts are Bose symmetric, so eps = 1.
        // For a physical amplitude, use (f_f0 + f_a0)/2 in the "s-wave" channel.
        PairSpec ps = identical_pair(k0s(), none, n);
        ps.channels = {{"s-wave", 0.5, +1, none}, {"K0K0", 0.5, +1, none}};
        ps.validate();
        return ps;
    }
    // Pairs with a charge-exchange partner: one channel per spin state with the elastic amplitude, plus a
    // charge-exchange channel (|f_x|^2 term only, weight rho_c * w with w = 1). With amplitudes from
    // set_isospin_amplitudes() this reproduces the isospin-channel sum exactly (finite-range term aside).
    const double r2_3 = std::sqrt(2.0) / 3.0;
    if (n == "pi0pi0") {
        // s-wave of pi0 pi0: I = 0 weight 1/3, I = 2 weight 2/3; partner: the symmetrised pi+ pi- state
        PairSpec ps = identical_pair(pi0(), none, n);
        ps.channels = {{"s-wave", 1.0, +1, none}, {"s-wave-exchange", 1.0, +1, none, true}};
        ps.isospin = {{"I=0", "I=2"}, {1.0 / 3.0, 2.0 / 3.0}, {-r2_3, r2_3}, "pi+ pi-"};
        ps.validate();
        return ps;
    }
    if (n == "pLambda") return spin_half_pair(proton(), lambda(), none, none, n);
    if (n == "pXi-") {
        PairSpec ps = nonidentical_pair(proton(), xi_minus(),
                                        {{"singlet", 0.25, 0, none}, {"triplet", 0.75, 0, none},
                                         {"singlet-exchange", 0.25, 0, none, true},
                                         {"triplet-exchange", 0.75, 0, none, true}}, n);
        // p Xi- = (|1,0> + |0,0>)/sqrt2, n Xi0 = (|1,0> - |0,0>)/sqrt2
        ps.isospin = {{"I=0", "I=1"}, {0.5, 0.5}, {-0.5, 0.5}, "n Xi0"};
        ps.validate();
        return ps;
    }
    if (n == "pi+pi-") {
        // Pions are treated as identical isovector bosons, so the s-wave of a pi+pi- pair belongs to the
        // symmetrised charge state (|+-> + |-+>)/sqrt2 = sqrt(2/3)|0,0> + sqrt(1/3)|2,0>; the I = 1 part is
        // odd in r and has no s-wave. The elastic s-wave amplitude is (2 f_0 + f_2)/3 (Lednicky,
        // nucl-th/0501065, Eq. (136)); the charge-exchange partner is pi0 pi0 = sqrt(2/3)|2,0> - sqrt(1/3)|0,0>.
        PairSpec ps = nonidentical_pair(pi_plus(), pi_minus(),
                                        {{"s-wave", 1.0, 0, none}, {"s-wave-exchange", 1.0, 0, none, true}}, n);
        ps.isospin = {{"I=0", "I=2"}, {2.0 / 3.0, 1.0 / 3.0}, {-r2_3, r2_3}, "pi0 pi0"};
        ps.validate();
        return ps;
    }
    if (n == "pK-") {
        // p K- = (|1,0> + |0,0>)/sqrt2, n K0bar = (|1,0> - |0,0>)/sqrt2
        PairSpec ps = nonidentical_pair(proton(), k_minus(),
                                        {{"s-wave", 1.0, 0, none}, {"s-wave-exchange", 1.0, 0, none, true}}, n);
        ps.isospin = {{"I=0", "I=1"}, {0.5, 0.5}, {-0.5, 0.5}, "n K0bar"};
        ps.validate();
        return ps;
    }
    if (n == "pK+") return nonidentical_pair(proton(), k_plus(), {{"s-wave", 1.0, 0, none}}, n);

    std::string list;
    for (const auto& s : preset_names()) list += " " + s;
    throw std::invalid_argument("Unknown pair preset '" + n + "'. Available:" + list);
}

// ================================================================ sources

double levy_D0(double R, double alpha, double beta_T) {
    const double d0_lcms = std::tgamma(3.0 / alpha) / (2.0 * PI * PI * alpha * R * R * R);
    if (beta_T <= 0.0) return d0_lcms;
    return std::sqrt(1.0 - beta_T * beta_T) * d0_lcms;
}

double levy_fs(double q_fminv, double R, double alpha, double beta_T) {
    const double qR = q_fminv * R;
    if (qR <= 0.0) return 1.0;
    const double qR_a = std::pow(qR, alpha);
    if (beta_T <= 0.0) {
        return safe_pow_exp(qR_a);
    }
    // Exact LCMS -> PCMS spherical average:
    // int_0^1 dy exp(-(qR)^alpha * (1 + beta_T^2/(1-beta_T^2) * y^2)^(alpha/2))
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

double density_at_origin(const std::function<double(double)>& fs) {
    // Find an upper limit beyond which q^3 f(q) is negligible. An oscillating f_s (e.g. an offset
    // source, f_s = f_0(q) j0(q d)) can vanish at an isolated q, so the test samples the whole
    // interval [qmax, 2 qmax] rather than a single point.
    auto tail_small = [&fs](double q0) {
        for (int j = 0; j <= 32; ++j) {
            const double q = q0 * (1.0 + j / 32.0);
            if (std::abs(fs(q)) * q * q * q > 1e-13) return false;
        }
        return true;
    };
    double qmax = 0.5;
    while (qmax < 1e5 && !tail_small(qmax)) qmax *= 1.5;
    const auto& gl = static_gl();
    const int nseg = 400;
    // map q = qmax * t^2 to resolve small q and cusps at the origin
    double tot = 0.0;
    for (int s = 0; s < nseg; ++s) {
        const double t0 = double(s) / nseg, dt = 1.0 / nseg;
        for (std::size_t i = 0; i < gl.x16.size(); ++i) {
            const double t = t0 + dt * gl.x16[i];
            const double q = qmax * t * t;
            tot += gl.w16[i] * dt * (2.0 * qmax * t) * q * q * fs(q);
        }
    }
    return tot / (2.0 * PI * PI);
}

Source Source::levy(double R, double alpha, double beta_T) {
    Source s;
    s.kind = Kind::Levy;
    s.R = R;
    s.alpha = alpha;
    s.beta_T = beta_T;
    return s;
}

Source Source::levy2(double R1, double R2, double alpha, double beta_T) {
    const double Ra = 0.5 * (std::pow(R1, alpha) + std::pow(R2, alpha));
    return levy(std::pow(Ra, 1.0 / alpha), alpha, beta_T);
}

Source Source::levy_product(double R1, double a1, double R2, double a2) {
    auto f = [R1, a1, R2, a2](double q) {
        if (q <= 0.0) return 1.0;
        return safe_pow_exp(0.5 * (std::pow(q * R1, a1) + std::pow(q * R2, a2)));
    };
    return general(f, -1.0);
}

Source Source::general(std::function<double(double)> fs, double D0) {
    Source s;
    s.kind = Kind::General;
    s.fs = std::move(fs);
    s.D0 = (D0 < 0.0) ? fsi::density_at_origin(s.fs) : D0;
    return s;
}

double Source::ft(double q) const {
    if (kind == Kind::Levy) return levy_fs(q, R, alpha, beta_T);
    return fs(q);
}

double Source::density_at_origin() const {
    if (kind == Kind::Levy) return levy_D0(R, alpha, beta_T);
    return D0;
}

// ================================================================ calculator

FsiCalculator::FsiCalculator(PairSpec pair, int n_nodes, int n_inner, InnerRule rule)
    : pair_(std::move(pair)), n_nodes_(n_nodes), rule_(rule) {
    pair_.validate();
    if (n_nodes_ < 8) throw std::invalid_argument("n_nodes must be >= 8");
    inv_aB_ = pair_.inv_bohr_radius();
    eps_ = pair_.exchange_weight();
    if (n_inner > 0) {
        n_inner_ = n_inner;
    } else if (rule_ == InnerRule::Legacy) {
        n_inner_ = (inv_aB_ < 0.0) ? 96 : 32;
    } else if (rule_ == InnerRule::Single) {
        n_inner_ = DEFAULT_SINGLE_NODES;
    } else {
        n_inner_ = DEFAULT_INNER_NODES;
    }
    if (n_inner_ < 8) throw std::invalid_argument("n_inner must be >= 8");
    compute_gauss_legendre_01(n_nodes_, gl_x_, gl_w_);
    compute_gauss_legendre_01(n_inner_, in_x_, in_w_);
    if (rule_ == InnerRule::Legacy) {
        inu_x_ = in_x_;
        inu_w_ = in_w_;
    } else {
        mapped_rule_01(n_inner_, inu_x_, inu_w_);
    }
}

void FsiCalculator::set_amplitude(const std::string& channel_name, const Amplitude& amp) {
    pair_.set_amplitude(channel_name, amp);
}

KernelBin FsiCalculator::build_bin(double k_MeV) const {
    KernelBin b;
    b.k_MeV = k_MeV;
    b.k = k_MeV / HBARC;
    const bool neutral = (inv_aB_ == 0.0);
    b.eta = neutral ? 0.0 : inv_aB_ / b.k;
    if (!neutral) {
        b.Gamma_1mieta = cgamma(cplx(1.0, -b.eta));
        b.N = std::exp(-0.5 * PI * b.eta) * std::conj(b.Gamma_1mieta);
        b.N2 = std::norm(b.N);
    }

    const int n = n_nodes_;
    b.q_low.resize(n);
    b.q_high.resize(n);
    b.K3_low.resize(n);
    b.K3_high.resize(n);
    b.K4_low.resize(n);
    b.K4_high.resize(n);
    if (!neutral) {
        b.K1_low.resize(n);
        b.K1_high.resize(n);
        if (pair_.identical) {
            b.K2_low.resize(n);
            b.K2_high.resize(n);
        }
    }

    const double g2 = std::norm(b.Gamma_1mieta);
    const double exp_pi_eta = std::exp(PI * b.eta);
    const cplx i_over_pi_g = cplx(0.0, 1.0) / (PI * b.Gamma_1mieta);
    std::unique_ptr<QEta> Qeta;
    std::unique_ptr<W4Refl> W4r;
    if (!neutral && rule_ == InnerRule::Single) {
        Qeta = std::make_unique<QEta>(b.eta);
        W4r = std::make_unique<W4Refl>(b.eta);
    }

    for (int j = 0; j < n; ++j) {
        const double x = gl_x_[j];
        const double w = gl_w_[j];
        const double inv_x = 1.0 / x;
        const double inv_x3 = inv_x * inv_x * inv_x;

        b.q_low[j]  = 2.0 * b.k * x;
        b.q_high[j] = 2.0 * b.k * inv_x;

        if (!neutral) {
            // K1 from Nagy et al. (2023) Eq. (51): I1 = 1 - (2/pi) * int_0^1 dx Im[...]
            const cplx c1_low = std::pow(cplx(1.0 + inv_x, 0.0), cplx(0.0, 2.0 * b.eta)) * F_plus(b.eta, inv_x * inv_x);
            const cplx c1_high = std::pow(cplx(1.0 + x, 0.0), cplx(0.0, 2.0 * b.eta)) * F_plus(b.eta, x * x);
            b.K1_low[j]  = -(2.0 / PI) * w * (c1_low.imag() / x);
            b.K1_high[j] = -(2.0 / PI) * w * (c1_high.imag() / x);

            if (pair_.identical) {
                // K2 from Nagy et al. (2023) Eq. (52): I2 = f(2k) - (2/pi) * int_0^1 dx ...
                const double s_log = std::sin(b.eta * std::log((1.0 + x) / (1.0 - x))) / (x * (x + 1.0));
                b.K2_low[j]  = +(2.0 / PI) * w * s_log * (x * x * exp_pi_eta / (1.0 - x));
                b.K2_high[j] = -(2.0 / PI) * w * s_log / (1.0 - x);
            }

            // K3 from W3(eta, xi): single integral over Q_eta (default) or the nested h_tilde form
            if (rule_ == InnerRule::Single) {
                b.K3_low[j]  = w * x * W3_single(*Qeta, b.eta, x, in_x_, in_w_);
                b.K3_high[j] = w * inv_x3 * W3_single(*Qeta, b.eta, inv_x, in_x_, in_w_);
            } else {
                b.K3_low[j]  = w * x * W3_kernel(b.eta, x, g2, in_x_, in_w_, inu_x_, inu_w_);
                b.K3_high[j] = w * inv_x3 * W3_kernel(b.eta, inv_x, g2, in_x_, in_w_, inu_x_, inu_w_);
            }

            // K4 from W4(eta, xi): reflection identity (default) or contour-rotated L_rot(-xi) - L_rot(+xi)
            if (rule_ == InnerRule::Single) {
                b.K4_low[j]  = i_over_pi_g * w * x * (*W4r)(x);
                b.K4_high[j] = i_over_pi_g * w * inv_x3 * (*W4r)(inv_x);
            } else {
                b.K4_low[j]  = i_over_pi_g * w * x * (L_rot(b.eta, -x) - L_rot(b.eta, x));
                b.K4_high[j] = i_over_pi_g * w * inv_x3 * (L_rot(b.eta, -inv_x) - L_rot(b.eta, inv_x));
            }
        } else {
            // eta = 0: W3 = 1, L_rot(0, alpha) = ln(alpha + 1 - i0) - ln(alpha - i0)
            b.K3_low[j]  = w * x;
            b.K3_high[j] = w * inv_x3;
            b.K4_low[j]  = i_over_pi_g * w * x * (L_eta0(-x) - L_eta0(x));
            b.K4_high[j] = i_over_pi_g * w * inv_x3 * (L_eta0(-inv_x) - L_eta0(inv_x));
        }
    }
    return b;
}

void FsiCalculator::set_kstar_bins(const std::vector<double>& k_MeV) {
    bins_.clear();
    bins_.reserve(k_MeV.size());
    for (double k : k_MeV) {
        if (!(k > 0.0)) throw std::invalid_argument("k* bins must be > 0");
        bins_.push_back(build_bin(k));
    }
}

void FsiCalculator::set_qinv_bins(const std::vector<double>& q_inv_GeV) {
    std::vector<double> k;
    k.reserve(q_inv_GeV.size());
    for (double q : q_inv_GeV) k.push_back(500.0 * q);
    set_kstar_bins(k);
}

Integrals FsiCalculator::integrals(const KernelBin& b, const Source& src) const {
    if (src.kind == Source::Kind::Levy) {
        const double R = src.R, a = src.alpha, bT = src.beta_T;
        return integrate_bin(b, [R, a, bT](double q) { return levy_fs(q, R, a, bT); });
    }
    return integrate_bin(b, [&src](double q) { return src.fs(q); });
}

Integrals FsiCalculator::integrals(std::size_t i, const Source& src) const {
    return integrals(bins_.at(i), src);
}

Components FsiCalculator::assemble(const KernelBin& b, const Integrals& I, double D0, double lambda,
                                   const Amplitude* amps, bool finite_range) const {
    const double exp_half = std::exp(0.5 * PI * b.eta);
    const double exp_full = exp_half * exp_half;
    const double m1 = pair_.a.mass, m2 = pair_.b.mass;

    Components out;
    out.coulomb = b.N2 * (I.I1 + eps_ * I.I2);
    double c_int = 0.0, c_sq = 0.0, c_eff = 0.0, c_x = 0.0;
    for (std::size_t c = 0; c < pair_.channels.size(); ++c) {
        const Channel& ch = pair_.channels[c];
        const Amplitude& amp = amps ? amps[c] : ch.amp;
        if (!amp.active()) continue;
        // multiplier relative to the pp-normalised strong terms:
        //   identical, space-symmetric: 4 rho_c; identical antisymmetric: 0; non-identical: 2 rho_c
        const double g = pair_.identical ? (ch.space_symmetry > 0 ? 4.0 : 0.0) : 2.0;
        const double wg = ch.weight * g;
        if (wg == 0.0) continue;
        const cplx fc = fc_amplitude(amp, b.k, b.eta, m1, m2);
        const double fc2 = std::norm(fc);
        if (ch.charge_exchange) {
            // pairs fed from the partner charge state: only the scattered wave, no interference, no d0 term
            c_x += wg * 2.0 * b.k * b.k * exp_full * (b.N2 * b.N2) * fc2 * I.I3;
            continue;
        }
        c_int += wg * 2.0 * b.k * exp_half * b.N2 * (cplx(0.0, 1.0) * std::conj(b.N) * std::conj(fc) * I.I4).real();
        c_sq  += wg * 2.0 * b.k * b.k * exp_full * (b.N2 * b.N2) * fc2 * I.I3;
        if (finite_range) c_eff += -wg * PI * D0 * b.N2 * fc2 * amp.d0_finite_range();
    }
    out.interf = c_int;
    out.strong2 = c_sq;
    out.effrange = c_eff;
    out.exchange = c_x;
    out.core = out.coulomb + c_int + c_sq + c_eff + c_x;
    out.total = (1.0 - lambda) + lambda * out.core;
    return out;
}

Components FsiCalculator::evaluate(std::size_t i, const Source& src, double lambda) const {
    const KernelBin& b = bins_.at(i);
    return assemble(b, integrals(b, src), src.density_at_origin(), lambda, nullptr, finite_range_);
}

Components FsiCalculator::evaluate(std::size_t i, const Source& src, double lambda,
                                   const std::vector<Amplitude>& amps) const {
    if (amps.size() != pair_.channels.size())
        throw std::invalid_argument("evaluate: need one amplitude per channel");
    const KernelBin& b = bins_.at(i);
    return assemble(b, integrals(b, src), src.density_at_origin(), lambda, amps.data(), finite_range_);
}

std::vector<double> FsiCalculator::curve(const Source& src, double lambda) const {
    std::vector<double> out(bins_.size());
    const double D0 = src.density_at_origin();
    for (std::size_t i = 0; i < bins_.size(); ++i)
        out[i] = assemble(bins_[i], integrals(bins_[i], src), D0, lambda, nullptr, finite_range_).total;
    return out;
}

Components FsiCalculator::evaluate_direct(double k_MeV, const Source& src, double lambda) const {
    const KernelBin b = build_bin(k_MeV);
    return assemble(b, integrals(b, src), src.density_at_origin(), lambda, nullptr, finite_range_);
}

} // namespace fsi

// ---------------------------------------------------------------- test hooks (W4 kernels)
namespace fsi {
cplx W4_reflection(double eta, double xi) { return W4Refl(eta)(xi); }
cplx W4_rotated(double eta, double xi) { return L_rot(eta, -xi) - L_rot(eta, xi); }
}
