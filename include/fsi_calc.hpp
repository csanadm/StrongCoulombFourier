#pragma once
// General-pair Coulomb + s-wave strong final-state-interaction calculator for
// spherical (Levy or arbitrary) sources, in Fourier space.
//
// Pair classes covered:
//   identical charged    (pp, Xi-Xi-, pi+pi+, K+K+)           eta > 0, exchange term
//   identical neutral    (Lambda-Lambda, K0sK0s, pi0pi0)       eta = 0, exchange term
//   non-identical charged (p-Xi-, pi+pi-, p-K-, p-K+)         eta < 0 or > 0, no exchange term
//   non-identical, one neutral (p-Lambda, p-Sigma0, Lambda-K) eta = 0, no exchange
//
// Units: k* in MeV/c at the interface (fm^-1 internally), q in fm^-1, R, f0, d0 in fm,
// masses in MeV/c^2. Lednicky sign convention: f0 > 0 for an attractive interaction.

#include <complex>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace fsi {

using cplx = std::complex<double>;

// ---------------------------------------------------------------- constants
constexpr double HBARC    = 197.3269804;          // MeV fm
constexpr double ALPHA_EM = 1.0 / 137.035999084;  // fine-structure constant

// Masses [MeV/c^2] (PDG)
constexpr double M_PROTON   = 938.27208816;
constexpr double M_NEUTRON  = 939.56542052;
constexpr double M_LAMBDA   = 1115.683;
constexpr double M_SIGMA0   = 1192.642;
constexpr double M_SIGMAP   = 1189.37;
constexpr double M_XI_MINUS = 1321.71;
constexpr double M_XI0      = 1314.86;
constexpr double M_PION     = 139.57039;   // charged
constexpr double M_PION0    = 134.9768;
constexpr double M_KAON     = 493.677;     // charged
constexpr double M_KAON0    = 497.611;
constexpr double M_DEUTERON = 1875.61294;

// Default pp 1S0 parameters (Lednicky convention, f0 = -a0 > 0 for attractive pp)
constexpr double F0_PP_DEFAULT = 7.82;  // fm
constexpr double D0_PP_DEFAULT = 2.77;  // fm

// ---------------------------------------------------------------- special functions
cplx cgamma(cplx z);
cplx cdigamma(cplx z);
// W4(eta, xi) kernel of I4 (eta != 0): reflection identity (default rule) and contour-rotated form (Mapped, Legacy)
cplx W4_reflection(double eta, double xi);
cplx W4_rotated(double eta, double xi);
double gamow_factor(double eta);             // A_c = 2 pi eta / (exp(2 pi eta) - 1), any sign of eta
double h_eta(double eta);                    // h(eta) = Re psi(1 + i eta) - ln|eta|, eta != 0
double two_k_eta_h(double k_fminv, double eta); // 2 k eta h(eta) [fm^-1] = (2/a_B) h(eta); 0 at eta = 0
cplx F_plus(double eta, double z_real);      // 2F1(i eta, 1 + i eta; 1; z_real - i0)

// ---------------------------------------------------------------- kinematics
// The library works with k*, the momentum of either particle in the pair rest frame.
// Its invariant form is q_inv = 2 k* = sqrt(-qt^2) with qt = q - (q.P / P^2) P, q = p1 - p2, P = p1 + p2;
// set_qinv_bins() uses this definition. For equal masses it equals sqrt(-(p1-p2)^2).
// For unequal masses Q2 = -(p1-p2)^2 differs from 4 k*^2 (it is negative near threshold);
// these helpers convert it. Same units for momenta and masses.
double kstar_from_Q2(double Q2, double m1, double m2);
double Q2_from_kstar(double kstar, double m1, double m2);

// ---------------------------------------------------------------- particles
struct Particle {
    std::string name;
    double mass = 0.0;   // MeV/c^2
    int charge = 0;      // in units of e
    double spin = 0.0;   // 0, 1/2, 1, 3/2, ...
    bool is_fermion() const;
};

namespace particles {
Particle proton();
Particle neutron();
Particle lambda();
Particle sigma0();
Particle xi_minus();
Particle pi_plus();
Particle pi_minus();
Particle pi0();
Particle k_plus();
Particle k_minus();
Particle k0s();
Particle deuteron();
} // namespace particles

// ---------------------------------------------------------------- strong amplitude
// The library builds the Coulomb-modified amplitude
//     f_c(k) = 1 / [ K(k) - 2 k eta h(eta) - i k A_c(eta) ],
// where K(k) = 1/f_strong(k) + i k is the "unitarity-stripped" inverse strong amplitude
// (K = k cot(delta) for an elastic channel). For a neutral pair f_c = f_strong.
struct Amplitude {
    enum class Kind { None, EffectiveRange, Flatte, Callback, Mix };

    Kind kind = Kind::None;

    // EffectiveRange: K(k) = 1/f0 + d0 k^2 / 2. Complex f0, d0 allowed (inelastic channels).
    cplx f0{0.0, 0.0};
    cplx d0{0.0, 0.0};

    // Flatte (s-wave resonance coupled to the pair channel and one other channel):
    //   f(k) = hbar c * gamma1 / (mR^2 - s - i gamma1 k - i gamma2 k2)   [fm]
    // s = (E1 + E2)^2 of the pair, k2 the momentum in the other channel (masses m2a, m2b),
    // analytically continued below its threshold. mR, gamma1, gamma2, m2a, m2b in MeV.
    double mR = 0.0, gamma1 = 0.0, gamma2 = 0.0, m2a = 0.0, m2b = 0.0;

    // Callback: complex strong amplitude f_strong(k) [fm], k in fm^-1.
    std::function<cplx(double)> f_strong;

    // Mix: linear combination sum_j mix_coeff[j] * f_c[mix_parts[j]] of Coulomb-modified amplitudes,
    // all evaluated with the Coulomb interaction of this pair. Used for the elastic and the
    // charge-exchange amplitudes built from isospin amplitudes (PairSpec::set_isospin_amplitudes).
    std::vector<double> mix_coeff;
    std::vector<Amplitude> mix_parts;

    // Effective range used in the Lednicky-Lyuboshitz finite-range term for Flatte / Callback / Mix
    // amplitudes (EffectiveRange uses Re d0). Default 0: no finite-range correction.
    double d0_correction = 0.0;

    static Amplitude none();
    static Amplitude effective_range(cplx f0, cplx d0);
    static Amplitude flatte(double mR, double gamma1, double gamma2, double m2a, double m2b);
    static Amplitude callback(std::function<cplx(double)> f_strong, double d0_correction = 0.0);
    static Amplitude mix(const std::vector<double>& coeff, const std::vector<Amplitude>& parts,
                         double d0_correction = 0.0);

    bool active() const { return kind != Kind::None; }
    // K(k) [fm^-1]; m1, m2 are the pair masses (needed for Flatte)
    cplx K(double k_fminv, double m1, double m2) const;
    // f_strong(k) [fm] (no Coulomb); for Mix the same combination of the parts' f_strong
    cplx f_strong_at(double k_fminv, double m1, double m2) const;
    double d0_finite_range() const;
};

// Coulomb-modified amplitude f_c(k) [fm]
cplx fc_amplitude(const Amplitude& amp, double k_fminv, double eta, double m1, double m2);

// ---------------------------------------------------------------- pair specification
// A channel is one spin component of the pair, with
//   weight          : its probability rho_c (the weights of the ordinary channels sum to 1),
//   space_symmetry  : +1 / -1 for identical particles (spatially symmetric / antisymmetric
//                     part of the wave function), 0 for non-identical particles,
//   amp             : its elastic s-wave strong amplitude (None = Coulomb + quantum statistics only),
//   charge_exchange : false for an ordinary channel. True for a charge-exchange channel: pairs emitted
//                     in a partner charge state (e.g. n K0bar for p K-) that end up in the measured one.
//                     It contributes only the |f|^2 (I3) term, with its amplitude f_x, the Coulomb
//                     interaction of the measured pair, and no finite-range term; its weight is
//                     rho_c * w (w: emission rate of the partner pairs relative to the measured ones)
//                     and does not count in the sum of the weights or in the exchange weight epsilon.
// The s-wave strong interaction acts only in channels with space_symmetry >= 0.
// Different channels add incoherently. With w = 1 and amplitudes from isospin amplitudes, the
// elastic + charge-exchange channels give exactly the isospin-channel sum (equal masses assumed).
struct Channel {
    std::string name;
    double weight = 1.0;
    int space_symmetry = 0;
    Amplitude amp;
    bool charge_exchange = false;
};

// Isospin structure of a pair with a charge-exchange partner: for isospin amplitudes f_I (in the
// order of labels), the elastic amplitude is sum_I elastic[I] f_I and the charge-exchange amplitude
// is sum_I exchange[I] f_I (Clebsch-Gordan products; Coulomb-modified amplitudes, Amplitude::mix).
struct IsospinMap {
    std::vector<std::string> labels;   // e.g. {"I=0", "I=1"}
    std::vector<double> elastic;       // |<a|I>|^2
    std::vector<double> exchange;      // <partner|I><a|I>
    std::string partner;               // e.g. "n K0bar"
    bool empty() const { return labels.empty(); }
};

struct PairSpec {
    std::string name;
    Particle a, b;
    bool identical = false;
    std::vector<Channel> channels;
    IsospinMap isospin;                 // empty unless the pair has a charge-exchange partner

    double reduced_mass() const;        // MeV/c^2
    double inv_bohr_radius() const;     // 1/a_B = z1 z2 alpha mu / (hbar c) [fm^-1], signed; 0 if neutral
    double bohr_radius_fm() const;      // a_B (infinite for neutral pairs), signed
    double exchange_weight() const;     // epsilon = sum_c rho_c s_c (identical pairs), 0 otherwise
    void validate() const;              // throws std::invalid_argument on inconsistent input

    int channel_index(const std::string& channel_name) const;  // -1 if absent
    void set_amplitude(const std::string& channel_name, const Amplitude& amp);
    // For pairs with an IsospinMap: set the elastic amplitude of spin channel `spin_channel` and the
    // amplitude of its charge-exchange channel `spin_channel + "-exchange"` from isospin amplitudes
    // f_I (order of isospin.labels). d0_correction: effective range of the elastic channel for the
    // finite-range term (default 0: none).
    void set_isospin_amplitudes(const std::string& spin_channel, const std::vector<Amplitude>& f_I,
                                double d0_correction = 0.0);
    // Relative emission rate w of the charge-exchange partner pairs (default 1): sets the weight of
    // each charge-exchange channel to w times the weight of its spin channel. w = 0 removes them.
    void set_exchange_rate(double w);

    // Identical particles with the unpolarised spin channels filled in automatically:
    //   fermions of spin j: space-symmetric weight j/(2j+1), antisymmetric (j+1)/(2j+1)
    //   bosons   of spin j: space-symmetric weight (j+1)/(2j+1), antisymmetric j/(2j+1)
    // Spin 1/2 channels are named "singlet" (symmetric) and "triplet"; spin 0 has "s-wave".
    // s_wave is the amplitude of the space-symmetric channel.
    static PairSpec identical_pair(const Particle& p, const Amplitude& s_wave = Amplitude::none(),
                                   const std::string& name = "");
    // Non-identical particles with explicit channels (weights must sum to 1).
    static PairSpec nonidentical_pair(const Particle& a, const Particle& b,
                                      const std::vector<Channel>& channels,
                                      const std::string& name = "");
    // Non-identical spin-1/2 + spin-1/2 pair: "singlet" (1/4) and "triplet" (3/4) channels.
    static PairSpec spin_half_pair(const Particle& a, const Particle& b,
                                   const Amplitude& singlet = Amplitude::none(),
                                   const Amplitude& triplet = Amplitude::none(),
                                   const std::string& name = "");

    // Ready-made pair definitions. Only "pp" carries default strong parameters; for all other
    // presets the channel amplitudes are None until set with set_amplitude() (elastic amplitudes) or
    // set_isospin_amplitudes(). The presets pK-, pXi-, pi+pi- and pi0pi0 have, for each spin channel,
    // a charge-exchange channel "<spin channel>-exchange" with w = 1.
    static PairSpec preset(const std::string& name);
    static std::vector<std::string> preset_names();
};

// ---------------------------------------------------------------- sources
// Spherical (or direction-averaged) pair source, given by its Fourier transform f_s(q)
// with f_s(0) = 1 (q conjugate to the pair separation r) and its density at the origin D(0).
// Levy convention: single-particle characteristic function exp(-|qR|^alpha / 2), so a pair of
// identical sources gives f_s(q) = exp(-(qR)^alpha) and C = 1 + lambda exp(-(2 k* R)^alpha).
struct Source {
    enum class Kind { Levy, General };
    Kind kind = Kind::Levy;
    double R = 2.0;       // fm (effective pair Levy scale)
    double alpha = 2.0;   // 0 < alpha <= 2
    double beta_T = 0.0;  // optional LCMS -> PCMS transverse pair velocity (0: source given in PCMS)
    std::function<double(double)> fs;  // General
    double D0 = 0.0;                   // General: D(r = 0) [fm^-3]

    static Source levy(double R, double alpha, double beta_T = 0.0);
    // Non-identical particles with single-particle Levy scales R1, R2 and a common alpha:
    // pair scale R^alpha = (R1^alpha + R2^alpha) / 2.
    static Source levy2(double R1, double R2, double alpha, double beta_T = 0.0);
    // Different single-particle alphas: f_s(q) = exp(-[(qR1)^a1 + (qR2)^a2] / 2), D(0) numerical.
    static Source levy_product(double R1, double alpha1, double R2, double alpha2);
    // Arbitrary spherical source; D0 < 0 means "compute D(0) numerically from fs".
    static Source general(std::function<double(double)> fs, double D0 = -1.0);

    double ft(double q_fminv) const;
    double density_at_origin() const;
};

double levy_fs(double q_fminv, double R, double alpha, double beta_T = 0.0);
double levy_D0(double R, double alpha, double beta_T = 0.0);
// D(0) = (1 / 2 pi^2) int_0^inf q^2 f_s(q) dq, numerically
double density_at_origin(const std::function<double(double)>& fs);

// ---------------------------------------------------------------- kernels
// Precomputed source-independent kernel row for a single k* bin.
struct KernelBin {
    double k_MeV  = 0.0;
    double k      = 0.0;  // fm^-1
    double eta    = 0.0;  // signed Sommerfeld parameter 1/(k a_B)
    double N2     = 1.0;  // |N|^2 = Gamow factor A_c
    cplx N{1.0, 0.0};
    cplx Gamma_1mieta{1.0, 0.0};

    // Nodes q_low[j] = 2 k x_j, q_high[j] = 2 k / x_j, and the weights of
    //   I1 = 1 + sum_j [ K1_low (f(q_low) - 1) + K1_high (f(q_high) - 1) ]
    //   I2 = f(2k) + sum_j [ K2_low (f(q_low) - f(2k)) + K2_high (f(q_high) - f(2k)) ]
    //   I3 = sum_j [ K3_low f(q_low) + K3_high f(q_high) ]
    //   I4 = sum_j [ K4_low f(q_low) + K4_high f(q_high) ]
    // K1, K2 are empty for neutral pairs (I1 = 1, I2 = f(2k)); K2 is empty for non-identical pairs.
    std::vector<double> q_low, q_high;
    std::vector<double> K1_low, K1_high;
    std::vector<double> K2_low, K2_high;
    std::vector<double> K3_low, K3_high;
    std::vector<cplx> K4_low, K4_high;
};

struct Integrals {
    double I1 = 1.0, I2 = 0.0, I3 = 0.0;
    cplx I4{0.0, 0.0};
};

struct Components {
    double total    = 1.0;  // (1 - lambda) + lambda * core
    double core     = 1.0;  // lambda = 1 correlation (for user-side lambda / feed-down decompositions)
    double coulomb  = 1.0;  // A_c [I1 + epsilon I2]
    double interf   = 0.0;  // strong-Coulomb interference, summed over channels
    double strong2  = 0.0;  // |f_c|^2 term, summed over the ordinary channels
    double exchange = 0.0;  // |f_x|^2 term of the charge-exchange channels
    double effrange = 0.0;  // finite-range (d0) correction, summed over channels
};

// ---------------------------------------------------------------- calculator
// Evaluation of the I3 kernel W3(eta, xi):
//   Single (default): single integral over Q_eta of the Nicholson-type representation of F0^2 + G0^2,
//     three Gauss-Legendre pieces of n_inner nodes each; better than 2e-8 relative for |eta| <= 14 at 32 nodes
//   Mapped: nested h_tilde form, endpoint-clustered rule for the inner integral; ~1e-6 relative at 48-64 nodes
//   Legacy: nested form with plain Gauss-Legendre as in the original pp code (~1e-4 relative error in the
//     |f_c|^2 term at 32 nodes); used by the ppfsi compatibility API
// The rule also selects the I4 kernel W4: Single uses the reflection identity (one real integral plus a
// hypergeometric function, ~1e-12 for |eta| <= 8); Mapped and Legacy keep the contour-rotated integral of
// L(-xi) - L(xi) (~1e-4 for |eta| <~ 1, failing for |eta| >~ 4), so the ppfsi regression stays identical.
enum class InnerRule { Single, Mapped, Legacy };
constexpr int DEFAULT_INNER_NODES = 48;   // Mapped
constexpr int DEFAULT_SINGLE_NODES = 32;  // Single, per piece

class FsiCalculator {
public:
    // n_nodes: Gauss-Legendre nodes of the outer x-integrals (default 48, the value validated in tests/test_general.cpp)
    // n_inner: nodes of the W3 integrals; 0 = default (Single: 32 per piece; Mapped: 48; Legacy: 32, or 96 if attractive)
    explicit FsiCalculator(PairSpec pair, int n_nodes = 48, int n_inner = 0, InnerRule rule = InnerRule::Single);

    const PairSpec& pair() const { return pair_; }
    void set_amplitude(const std::string& channel_name, const Amplitude& amp);
    void set_finite_range(bool on) { finite_range_ = on; }
    bool finite_range() const { return finite_range_; }

    double bohr_radius_fm() const { return pair_.bohr_radius_fm(); }
    double inv_bohr_radius() const { return inv_aB_; }
    bool is_neutral() const { return inv_aB_ == 0.0; }
    int inner_nodes() const { return n_inner_; }
    InnerRule inner_rule() const { return rule_; }

    // Precompute kernels once: k* in MeV/c, or q_inv = 2 k* in GeV/c.
    void set_kstar_bins(const std::vector<double>& k_MeV);
    void set_qinv_bins(const std::vector<double>& q_inv_GeV);
    std::size_t num_bins() const { return bins_.size(); }
    const KernelBin& bin(std::size_t i) const { return bins_.at(i); }

    // Cached evaluation with the pair's own channel amplitudes
    Components evaluate(std::size_t i, const Source& src, double lambda = 1.0) const;
    // ... or with per-channel amplitudes (same order as pair().channels)
    Components evaluate(std::size_t i, const Source& src, double lambda,
                        const std::vector<Amplitude>& amps) const;
    double C(std::size_t i, const Source& src, double lambda = 1.0) const {
        return evaluate(i, src, lambda).total;
    }
    std::vector<double> curve(const Source& src, double lambda = 1.0) const;

    // Uncached evaluation at an arbitrary k* [MeV/c]
    Components evaluate_direct(double k_MeV, const Source& src, double lambda = 1.0) const;

    Integrals integrals(std::size_t i, const Source& src) const;
    Integrals integrals(const KernelBin& b, const Source& src) const;

    // Low-level: assemble C from given integrals; amps may be nullptr (use the pair's amplitudes)
    Components assemble(const KernelBin& b, const Integrals& I, double D0, double lambda,
                        const Amplitude* amps, bool finite_range) const;

    KernelBin build_bin(double k_MeV) const;

private:
    PairSpec pair_;
    double inv_aB_;
    double eps_;
    int n_nodes_;
    int n_inner_;
    bool finite_range_ = true;
    std::vector<double> gl_x_, gl_w_;
    InnerRule rule_;
    std::vector<double> in_x_, in_w_;    // Gauss-Legendre rule of W3 (Single: each piece; nested: outer theta rule)
    std::vector<double> inu_x_, inu_w_;  // inner u rule of h_tilde
    std::vector<KernelBin> bins_;
};

} // namespace fsi
