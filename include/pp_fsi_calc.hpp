#pragma once

#include <complex>
#include <functional>
#include <vector>

namespace ppfsi {

// Physical constants
constexpr double HBARC      = 197.3269804;          // MeV * fm
constexpr double ALPHA_EM   = 1.0 / 137.035999084;  // Fine structure constant
constexpr double M_PROTON   = 938.27208816;         // MeV/c^2
constexpr double M_PION     = 139.57039;            // MeV/c^2
constexpr double M_KAON     = 493.677;              // MeV/c^2

// Default pp 1S0 scattering parameters (Lednicky convention: f0 = -a0 > 0 for attractive pp)
constexpr double F0_PP_DEFAULT = 7.82;  // fm
constexpr double D0_PP_DEFAULT = 2.77;  // fm

enum class PairType {
    ProtonProton,   // Identical spin-1/2 fermions: 1/4 singlet (symm + strong) + 3/4 triplet (antisymm, Coulomb only)
    IdenticalBoson, // Identical spin-0 bosons (pi+-pi+-, K+-K+-): symmetrized + strong
    NonIdentical    // Repulsive Coulomb + s-wave strong, no symmetrization
};

struct StrongParams {
    double f0 = F0_PP_DEFAULT;   // Scattering length [fm] (Lednicky sign: +7.82 fm for pp)
    double d0 = D0_PP_DEFAULT;   // Effective range [fm] (+2.77 fm for pp)
    bool include_eff_range = true; // Lednicky-Lyuboshitz finite-range d0 correction
};

struct LevySourceParams {
    double R      = 2.0;  // Single-particle Levy scale [fm] (pair FT: f(q) = exp(-(q*R)^alpha))
    double alpha  = 2.0;  // Levy stability index (0 < alpha <= 2; alpha=2 Gaussian, alpha=1 Cauchy)
    double lambda = 1.0;  // Core-halo correlation strength (Bowler-Sinyukov intercept)
    double beta_T = 0.0;  // Optional LCMS -> PCMS transverse pair velocity (0 = already in PCMS)
};

// Special functions
std::complex<double> cgamma(std::complex<double> z);
std::complex<double> cdigamma(std::complex<double> z);
double h_eta(double eta);
double gamow_factor(double eta);
std::complex<double> F_plus(double eta, double z_real); // 2F1(i*eta, 1+i*eta; 1; z_real - i0)

// Coulomb-modified strong scattering amplitude fc(k) [fm], k in fm^-1
std::complex<double> fc_amplitude(double k_fminv, double a_B, const StrongParams& sp);

// Precomputed source-independent kernel row for a single momentum bin k* = Q/2
struct KernelBin {
    double k_MeV  = 0.0;
    double k      = 0.0;  // fm^-1
    double eta    = 0.0;
    double N2     = 0.0;  // |N|^2 = Gamow factor
    std::complex<double> N{1.0, 0.0};
    std::complex<double> Gamma_1mieta{1.0, 0.0};

    // Quadrature nodes x_j in (0, 1) and weights w_j
    // For each node j:
    //   q_low[j]  = 2*k*x_j
    //   q_high[j] = 2*k/x_j
    std::vector<double> q_low;
    std::vector<double> q_high;

    // Precomputed weights (already including quadrature weight w_j and Jacobians):
    //   I1 = 1 + sum_j [ K1_low[j]*(f(q_low[j]) - 1) + K1_high[j]*(f(q_high[j]) - 1) ]
    //   I2 = f(2k) + sum_j [ K2_low[j]*(f(q_low[j]) - f(2k)) + K2_high[j]*(f(q_high[j]) - f(2k)) ]
    //   I3 = sum_j [ K3_low[j]*f(q_low[j]) + K3_high[j]*f(q_high[j]) ]
    //   I4 = sum_j [ K4_low[j]*f(q_low[j]) + K4_high[j]*f(q_high[j]) ]
    std::vector<double> K1_low;
    std::vector<double> K1_high;
    std::vector<double> K2_low;
    std::vector<double> K2_high;
    std::vector<double> K3_low;
    std::vector<double> K3_high;
    std::vector<std::complex<double>> K4_low;
    std::vector<std::complex<double>> K4_high;
};

struct ComponentBreakdown {
    double C_total    = 1.0;
    double C_coulomb  = 1.0;
    double C_interf   = 0.0;
    double C_strong2  = 0.0;
    double C_effrange = 0.0;
};

class PPFsiCalculator {
public:
    // mass_MeV: single-particle mass (default: proton)
    // n_nodes:  Gauss-Legendre nodes on [0, 1] (32 or 48 recommended)
    explicit PPFsiCalculator(double mass_MeV = M_PROTON,
                             PairType pair_type = PairType::ProtonProton,
                             int n_nodes = 40);

    double bohr_radius_fm() const { return a_B_; }
    PairType pair_type() const { return pair_type_; }

    // Precompute all four universal kernels for a list of k* = Q/2 bin centers [MeV/c].
    // Call ONCE before fitting! Subsequent evaluate_bin() calls take ~microseconds.
    void precompute_bins(const std::vector<double>& k_MeV_bins);

    std::size_t num_bins() const { return bins_.size(); }
    const KernelBin& bin(std::size_t idx) const { return bins_.at(idx); }

    // Fast cached evaluation for a Levy source (with optional LCMS -> PCMS boost beta_T)
    double evaluate_bin(std::size_t bin_idx,
                        const LevySourceParams& src,
                        const StrongParams& sp = StrongParams{}) const;

    ComponentBreakdown evaluate_bin_breakdown(std::size_t bin_idx,
                                              const LevySourceParams& src,
                                              const StrongParams& sp = StrongParams{}) const;

    // Fast cached evaluation for an arbitrary spherical (or spherically-averaged 3D) source FT f_s(q)
    // with f_s(0) = 1 and pair density at origin D0 = D(r=0) [fm^-3]
    ComponentBreakdown evaluate_bin_general(std::size_t bin_idx,
                                            const std::function<double(double)>& f_s,
                                            double D0,
                                            double lambda,
                                            const StrongParams& sp = StrongParams{}) const;

    // Direct (uncached) evaluation at an arbitrary k* [MeV/c]
    ComponentBreakdown evaluate_direct(double k_MeV,
                                       const LevySourceParams& src,
                                       const StrongParams& sp = StrongParams{}) const;

    // Helper: D(0) [fm^-3] for a spherical (or boosted) Levy source
    static double levy_D0(double R, double alpha, double beta_T = 0.0);

    // Helper: spherically averaged Levy Fourier kernel f_s(q) in PCMS (exact for beta_T >= 0)
    static double levy_fs(double q_fminv, double R, double alpha, double beta_T = 0.0);

private:
    double mass_MeV_;
    double a_B_;
    PairType pair_type_;
    int n_nodes_;
    std::vector<double> gl_x_;
    std::vector<double> gl_w_;
    std::vector<KernelBin> bins_;

    KernelBin build_bin(double k_MeV) const;
    ComponentBreakdown assemble(const KernelBin& b,
                                double I1, double I2, double I3,
                                std::complex<double> I4,
                                double D0, double lambda,
                                const StrongParams& sp) const;
};

} // namespace ppfsi
