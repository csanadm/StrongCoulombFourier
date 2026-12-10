#pragma once
// Backward-compatible pp API (the original pp code, used in the pp paper examples).
// Everything is implemented on top of the general library in fsi_calc.hpp;
// results agree with the original pp code to ~1e-15 (see tests/regression).

#include "fsi_calc.hpp"

#include <complex>
#include <functional>
#include <vector>

namespace ppfsi {

using fsi::HBARC;
using fsi::ALPHA_EM;
using fsi::M_PROTON;
using fsi::M_PION;
using fsi::M_KAON;
using fsi::F0_PP_DEFAULT;
using fsi::D0_PP_DEFAULT;

using fsi::cgamma;
using fsi::cdigamma;
using fsi::h_eta;
using fsi::gamow_factor;
using fsi::F_plus;
using fsi::KernelBin;

enum class PairType {
    ProtonProton,   // Identical spin-1/2 fermions: 1/4 singlet (symm + strong) + 3/4 triplet (antisymm, Coulomb only)
    IdenticalBoson, // Identical spin-0 bosons (pi+-pi+-, K+-K+-): symmetrized + strong
    NonIdentical    // Equal-mass, like-charge pair: repulsive Coulomb + s-wave strong, no symmetrization
};

struct StrongParams {
    double f0 = F0_PP_DEFAULT;   // Scattering length [fm] (Lednicky sign: +7.82 fm for pp)
    double d0 = D0_PP_DEFAULT;   // Effective range [fm] (+2.77 fm for pp)
    bool include_eff_range = true; // Lednicky-Lyuboshitz finite-range d0 correction
};

struct LevySourceParams {
    double R      = 2.0;  // Levy scale [fm] (pair FT: f(q) = exp(-(q*R)^alpha))
    double alpha  = 2.0;  // Levy stability index (0 < alpha <= 2)
    double lambda = 1.0;  // Core-halo correlation strength
    double beta_T = 0.0;  // Optional LCMS -> PCMS transverse pair velocity (0 = already in PCMS)
};

struct ComponentBreakdown {
    double C_total    = 1.0;
    double C_coulomb  = 1.0;
    double C_interf   = 0.0;
    double C_strong2  = 0.0;
    double C_effrange = 0.0;
};

// Coulomb-modified strong scattering amplitude fc(k) [fm], k in fm^-1 (equal-mass like-charge pair)
std::complex<double> fc_amplitude(double k_fminv, double a_B, const StrongParams& sp);

class PPFsiCalculator {
public:
    explicit PPFsiCalculator(double mass_MeV = M_PROTON,
                             PairType pair_type = PairType::ProtonProton,
                             int n_nodes = 40);

    double bohr_radius_fm() const { return calc_.bohr_radius_fm(); }
    PairType pair_type() const { return pair_type_; }

    void precompute_bins(const std::vector<double>& k_MeV_bins) { calc_.set_kstar_bins(k_MeV_bins); }
    std::size_t num_bins() const { return calc_.num_bins(); }
    const KernelBin& bin(std::size_t idx) const { return calc_.bin(idx); }

    double evaluate_bin(std::size_t bin_idx, const LevySourceParams& src,
                        const StrongParams& sp = StrongParams{}) const;
    ComponentBreakdown evaluate_bin_breakdown(std::size_t bin_idx, const LevySourceParams& src,
                                              const StrongParams& sp = StrongParams{}) const;
    ComponentBreakdown evaluate_bin_general(std::size_t bin_idx, const std::function<double(double)>& f_s,
                                            double D0, double lambda,
                                            const StrongParams& sp = StrongParams{}) const;
    ComponentBreakdown evaluate_direct(double k_MeV, const LevySourceParams& src,
                                       const StrongParams& sp = StrongParams{}) const;

    static double levy_D0(double R, double alpha, double beta_T = 0.0) { return fsi::levy_D0(R, alpha, beta_T); }
    static double levy_fs(double q_fminv, double R, double alpha, double beta_T = 0.0) {
        return fsi::levy_fs(q_fminv, R, alpha, beta_T);
    }

    const fsi::FsiCalculator& general() const { return calc_; }

private:
    PairType pair_type_;
    fsi::FsiCalculator calc_;

    std::vector<fsi::Amplitude> amps_for(const StrongParams& sp) const;
    ComponentBreakdown run(const KernelBin& b, const fsi::Source& src, double lambda, const StrongParams& sp) const;
};

} // namespace ppfsi
