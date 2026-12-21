#pragma once
// Independent coordinate-space reference for the asymptotic-wave-function model (no d0 term):
//
//   non-identical:  Psi = psi_c(r) + X(r)
//   identical, space symmetry s = +-1:  Psi = [psi_c(r) + s psi_c(-r) + (1 + s) X(r)] / sqrt(2)
//   charge-exchange channel (fed from the partner charge state): X(r), or (1 + s) X(r) / sqrt(2) if identical
//
//   psi_c(r) = sqrt(A_c) exp(i k r c) 1F1(-i eta; 1; i k r (1 - c)),   c = cos(theta)
//   X(r)     = A_c f_c H+(eta, k r) / r,   H+ = G0 + i F0   (common phase e^{i sigma0} dropped)
//
//   C(k) = sum_c rho_c int d^3r D(r) <|Psi_c|^2>_angles
//
// 1F1 is tabulated by integrating Kummer's equation  xi w'' + (1 - i xi) w' - eta w = 0
// forward from the origin; H+ by integrating the Coulomb equation inward from its asymptotic
// series. Both are stable for eta of either sign and for eta = 0. Slow but independent of the
// Fourier-space derivation of the library.

#include "fsi_calc.hpp"

#include <cmath>
#include <complex>
#include <functional>
#include <vector>

namespace rref {

using cd = std::complex<double>;
constexpr double PI = 3.14159265358979323846;

inline void gauss_legendre(int n, double a, double b, std::vector<double>& x, std::vector<double>& w) {
    x.resize(n);
    w.resize(n);
    for (int i = 0; i < n; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5)), pp = 0.0;
        for (int it = 0; it < 100; ++it) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                const double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            const double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        x[i] = 0.5 * (a + b) + 0.5 * (b - a) * z;
        w[i] = (b - a) / ((1.0 - z * z) * pp * pp);
    }
}

// Tabulated function on a uniform grid with linear interpolation
struct Table {
    double x0 = 0.0, h = 1.0;
    std::vector<cd> y;
    cd at(double x) const {
        double t = (x - x0) / h;
        if (t <= 0.0) return y.front();
        std::size_t j = std::size_t(t);
        if (j >= y.size() - 1) return y.back();
        t -= double(j);
        return y[j] * (1.0 - t) + y[j + 1] * t;
    }
};

// w(xi) = 1F1(-i eta; 1; i xi), xi in [0, xi_max]
inline Table kummer_table(double eta, double xi_max, double h = 0.002) {
    Table T;
    T.x0 = 0.0;
    T.h = h;
    const std::size_t n = std::size_t(xi_max / h) + 2;
    T.y.resize(n);
    const cd a(0.0, -eta);
    // series for the first point(s)
    auto series = [&](double xi, cd& w, cd& dw) {
        cd t(1.0, 0.0), s(1.0, 0.0), ds(0.0, 0.0);
        const cd z(0.0, xi);
        for (int m = 1; m < 200; ++m) {
            t *= (a + double(m - 1)) * z / (double(m) * double(m));
            s += t;
            ds += t * double(m) / xi;
            if (std::abs(t) < 1e-18) break;
        }
        w = s;
        dw = ds;
    };
    cd w, dw;
    double xi = h;
    series(xi, w, dw);
    T.y[0] = 1.0;
    T.y[1] = w;
    auto rhs = [&](double x, cd y, cd yp, cd& d1, cd& d2) {
        d1 = yp;
        d2 = (eta * y - (cd(1.0, -x)) * yp) / x;
    };
    for (std::size_t i = 2; i < n; ++i) {
        cd k1, l1, k2, l2, k3, l3, k4, l4;
        rhs(xi, w, dw, k1, l1);
        rhs(xi + h / 2, w + h / 2 * k1, dw + h / 2 * l1, k2, l2);
        rhs(xi + h / 2, w + h / 2 * k2, dw + h / 2 * l2, k3, l3);
        rhs(xi + h, w + h * k3, dw + h * l3, k4, l4);
        w += h / 6 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        dw += h / 6 * (l1 + 2.0 * l2 + 2.0 * l3 + l4);
        xi += h;
        T.y[i] = w;
    }
    return T;
}

// H+(eta, rho) = G0 + i F0 on [0, rho_max]
inline Table hplus_table(double eta, double rho_max, double h = 0.0005) {
    const double s0 = std::arg(fsi::cgamma(cd(1.0, eta)));
    const double R0 = std::max(400.0, rho_max + 50.0);
    auto asym = [&](double r, cd& u, cd& du) {
        const cd a(1.0, eta), b(0.0, eta), z(0.0, 2.0 * r);
        cd t(1.0, 0.0), s(1.0, 0.0), ds(0.0, 0.0);
        for (int k = 1; k < 30; ++k) {
            t *= (a + double(k - 1)) * (b + double(k - 1)) / (double(k) * z);
            s += t;
            ds += -double(k) * t / r;
            if (std::abs(t) < 1e-17) break;
        }
        const double th = r - eta * std::log(2.0 * r) + s0;
        const cd e = std::exp(cd(0.0, th));
        u = e * s;
        du = e * (cd(0.0, 1.0 - eta / r) * s + ds);
    };
    Table T;
    T.x0 = 0.0;
    T.h = h;
    const std::size_t n = std::size_t(R0 / h);
    T.y.resize(n + 1);
    cd u, du;
    double r = h * double(n);
    asym(r, u, du);
    T.y[n] = u;
    auto rhs = [&](double rr, cd y, cd yp, cd& d1, cd& d2) {
        d1 = yp;
        d2 = -(1.0 - 2.0 * eta / rr) * y;
    };
    const double hh = -h;
    for (std::size_t i = n; i > 1; --i) {
        cd k1, l1, k2, l2, k3, l3, k4, l4;
        rhs(r, u, du, k1, l1);
        rhs(r + hh / 2, u + hh / 2 * k1, du + hh / 2 * l1, k2, l2);
        rhs(r + hh / 2, u + hh / 2 * k2, du + hh / 2 * l2, k3, l3);
        rhs(r + hh, u + hh * k3, du + hh * l3, k4, l4);
        u += hh / 6 * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
        du += hh / 6 * (l1 + 2.0 * l2 + 2.0 * l3 + l4);
        r += hh;
        T.y[i - 1] = u;
    }
    T.y[0] = T.y[1];  // G0(0) finite; only H+/r * r^2 enters
    return T;
}

struct Density {
    std::function<double(double)> D;  // pair density D(r) [fm^-3]
    double r_max;                     // integrate up to here, treat the tail as <|Psi|^2> = 1
};

inline Density gaussian_density(double R) {
    return {[R](double r) { return std::pow(4.0 * PI * R * R, -1.5) * std::exp(-r * r / (4.0 * R * R)); },
            12.0 * R};
}
// alpha = 1 Levy (Cauchy): f(q) = exp(-qR)
inline Density cauchy_density(double R, double r_max) {
    return {[R](double r) { return R / (PI * PI * (r * r + R * R) * (r * r + R * R)); }, r_max};
}

// C_core(k) for a pair and per-channel amplitudes (finite-range term excluded)
inline double correlation(const fsi::PairSpec& pair, double k_MeV, const Density& dens,
                          int n_cos = 256, int n_r_per_seg = 32) {
    const double k = k_MeV / fsi::HBARC;
    const double inv_aB = pair.inv_bohr_radius();
    const double eta = (inv_aB == 0.0) ? 0.0 : inv_aB / k;
    const double Ac = fsi::gamow_factor(eta);
    const double sAc = std::sqrt(Ac);
    const Table W = kummer_table(eta, 2.0 * k * dens.r_max + 1.0);
    const Table H = hplus_table(eta, k * dens.r_max + 1.0);

    std::vector<double> cx, cw;
    gauss_legendre(n_cos, -1.0, 1.0, cx, cw);
    std::vector<double> edges = {0.0, 0.25, 0.5, 1.0};
    while (edges.back() < dens.r_max) edges.push_back(std::min(dens.r_max, edges.back() * 1.5));

    std::vector<cd> fcs;
    for (const auto& ch : pair.channels)
        fcs.push_back(fsi::fc_amplitude(ch.amp, k, eta, pair.a.mass, pair.b.mass));

    double C = 0.0, norm = 0.0;
    std::vector<double> rx, rw;
    for (std::size_t s = 0; s + 1 < edges.size(); ++s) {
        gauss_legendre(n_r_per_seg, edges[s], edges[s + 1], rx, rw);
        for (int a = 0; a < n_r_per_seg; ++a) {
            const double r = rx[a];
            const double wr = rw[a] * 4.0 * PI * r * r * dens.D(r);
            norm += wr;
            const cd Hr = H.at(k * r) / r;
            double val = 0.0;
            for (std::size_t ic = 0; ic < pair.channels.size(); ++ic) {
                const auto& ch = pair.channels[ic];
                const cd X = Ac * fcs[ic] * Hr;
                double ang = 0.0;
                for (int c = 0; c < n_cos; ++c) {
                    const double cc = cx[c];
                    const cd psi = sAc * std::exp(cd(0.0, k * r * cc)) * W.at(k * r * (1.0 - cc));
                    cd Psi;
                    if (ch.charge_exchange) {
                        // pairs fed from the partner charge state: scattered wave only
                        Psi = pair.identical ? (1.0 + ch.space_symmetry) * X / std::sqrt(2.0) : X;
                    } else if (!pair.identical) {
                        Psi = psi + X;
                    } else {
                        const cd psim = sAc * std::exp(cd(0.0, -k * r * cc)) * W.at(k * r * (1.0 + cc));
                        const double sg = ch.space_symmetry;
                        Psi = (psi + sg * psim + (1.0 + sg) * X) / std::sqrt(2.0);
                    }
                    ang += 0.5 * cw[c] * std::norm(Psi);
                }
                val += ch.weight * ang;
            }
            C += wr * val;
        }
    }
    return C + (1.0 - norm);
}

// C_core(k) for a pair and per-channel amplitudes (finite-range term excluded)
inline std::vector<double> correlation_parts(const fsi::PairSpec& pair, double k_MeV, const Density& dens,
                          int n_cos = 256, int n_r_per_seg = 32) {
    const double k = k_MeV / fsi::HBARC;
    const double inv_aB = pair.inv_bohr_radius();
    const double eta = (inv_aB == 0.0) ? 0.0 : inv_aB / k;
    const double Ac = fsi::gamow_factor(eta);
    const double sAc = std::sqrt(Ac);
    const Table W = kummer_table(eta, 2.0 * k * dens.r_max + 1.0);
    const Table H = hplus_table(eta, k * dens.r_max + 1.0);

    std::vector<double> cx, cw;
    gauss_legendre(n_cos, -1.0, 1.0, cx, cw);
    std::vector<double> edges = {0.0, 0.25, 0.5, 1.0};
    while (edges.back() < dens.r_max) edges.push_back(std::min(dens.r_max, edges.back() * 1.5));

    std::vector<cd> fcs;
    for (const auto& ch : pair.channels)
        fcs.push_back(fsi::fc_amplitude(ch.amp, k, eta, pair.a.mass, pair.b.mass));

    double C = 0.0, norm = 0.0, Cc = 0.0, Cs = 0.0;
    std::vector<double> rx, rw;
    for (std::size_t s = 0; s + 1 < edges.size(); ++s) {
        gauss_legendre(n_r_per_seg, edges[s], edges[s + 1], rx, rw);
        for (int a = 0; a < n_r_per_seg; ++a) {
            const double r = rx[a];
            const double wr = rw[a] * 4.0 * PI * r * r * dens.D(r);
            norm += wr;
            const cd Hr = H.at(k * r) / r;
            double val = 0.0, vc = 0.0, vs = 0.0;
            for (std::size_t ic = 0; ic < pair.channels.size(); ++ic) {
                const auto& ch = pair.channels[ic];
                const cd X = Ac * fcs[ic] * Hr;
                double ang = 0.0, angc = 0.0, angs = 0.0;
                for (int c = 0; c < n_cos; ++c) {
                    const double cc = cx[c];
                    const cd psi = sAc * std::exp(cd(0.0, k * r * cc)) * W.at(k * r * (1.0 - cc));
                    cd Psi, Pc, Ps;
                    if (ch.charge_exchange) {
                        Pc = 0.0;
                        Ps = pair.identical ? (1.0 + ch.space_symmetry) * X / std::sqrt(2.0) : X;
                    } else if (!pair.identical) {
                        Pc = psi; Ps = X;
                    } else {
                        const cd psim = sAc * std::exp(cd(0.0, -k * r * cc)) * W.at(k * r * (1.0 + cc));
                        const double sg = ch.space_symmetry;
                        Pc = (psi + sg * psim) / std::sqrt(2.0);
                        Ps = (1.0 + sg) * X / std::sqrt(2.0);
                    }
                    Psi = Pc + Ps;
                    ang += 0.5 * cw[c] * std::norm(Psi);
                    angc += 0.5 * cw[c] * std::norm(Pc);
                    angs += 0.5 * cw[c] * std::norm(Ps);
                }
                val += ch.weight * ang; vc += ch.weight * angc; vs += ch.weight * angs;
            }
            C += wr * val; Cc += wr * vc; Cs += wr * vs;
        }
    }
    Cc += 1.0 - norm;
    return {Cc, C + (1.0 - norm) - Cc - Cs, Cs};
}

} // namespace rref
