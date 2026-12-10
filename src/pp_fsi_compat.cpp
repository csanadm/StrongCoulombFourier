#include "pp_fsi_calc.hpp"

namespace ppfsi {

namespace {

fsi::PairSpec make_pair(double m, PairType t) {
    using fsi::Particle;
    switch (t) {
    case PairType::ProtonProton:
        return fsi::PairSpec::identical_pair(Particle{"p", m, +1, 0.5},
                                             fsi::Amplitude::effective_range(F0_PP_DEFAULT, D0_PP_DEFAULT), "pp");
    case PairType::IdenticalBoson:
        return fsi::PairSpec::identical_pair(Particle{"b", m, +1, 0.0},
                                             fsi::Amplitude::effective_range(F0_PP_DEFAULT, D0_PP_DEFAULT), "boson");
    case PairType::NonIdentical:
    default:
        return fsi::PairSpec::nonidentical_pair(
            Particle{"a", m, +1, 0.0}, Particle{"b", m, +1, 0.0},
            {{"s-wave", 1.0, 0, fsi::Amplitude::effective_range(F0_PP_DEFAULT, D0_PP_DEFAULT)}}, "nonidentical");
    }
}

ComponentBreakdown to_breakdown(const fsi::Components& c) {
    ComponentBreakdown o;
    o.C_total = c.total;
    o.C_coulomb = c.coulomb;
    o.C_interf = c.interf;
    o.C_strong2 = c.strong2;
    o.C_effrange = c.effrange;
    return o;
}

} // namespace

std::complex<double> fc_amplitude(double k_fminv, double a_B, const StrongParams& sp) {
    const double eta = 1.0 / (k_fminv * a_B);
    return fsi::fc_amplitude(fsi::Amplitude::effective_range(sp.f0, sp.d0), k_fminv, eta, 0.0, 0.0);
}

PPFsiCalculator::PPFsiCalculator(double mass_MeV, PairType pair_type, int n_nodes)
    : pair_type_(pair_type), calc_(make_pair(mass_MeV, pair_type), n_nodes, 0, fsi::InnerRule::Legacy) {}

std::vector<fsi::Amplitude> PPFsiCalculator::amps_for(const StrongParams& sp) const {
    std::vector<fsi::Amplitude> amps;
    for (const auto& ch : calc_.pair().channels)
        amps.push_back(ch.space_symmetry >= 0 ? fsi::Amplitude::effective_range(sp.f0, sp.d0)
                                              : fsi::Amplitude::none());
    return amps;
}

ComponentBreakdown PPFsiCalculator::run(const KernelBin& b, const fsi::Source& src, double lambda,
                                        const StrongParams& sp) const {
    const auto amps = amps_for(sp);
    return to_breakdown(calc_.assemble(b, calc_.integrals(b, src), src.density_at_origin(), lambda,
                                       amps.data(), sp.include_eff_range));
}

ComponentBreakdown PPFsiCalculator::evaluate_bin_breakdown(std::size_t i, const LevySourceParams& s,
                                                           const StrongParams& sp) const {
    return run(calc_.bin(i), fsi::Source::levy(s.R, s.alpha, s.beta_T), s.lambda, sp);
}

double PPFsiCalculator::evaluate_bin(std::size_t i, const LevySourceParams& s, const StrongParams& sp) const {
    return evaluate_bin_breakdown(i, s, sp).C_total;
}

ComponentBreakdown PPFsiCalculator::evaluate_bin_general(std::size_t i, const std::function<double(double)>& f_s,
                                                         double D0, double lambda, const StrongParams& sp) const {
    return run(calc_.bin(i), fsi::Source::general(f_s, D0), lambda, sp);
}

ComponentBreakdown PPFsiCalculator::evaluate_direct(double k_MeV, const LevySourceParams& s,
                                                    const StrongParams& sp) const {
    return run(calc_.build_bin(k_MeV), fsi::Source::levy(s.R, s.alpha, s.beta_T), s.lambda, sp);
}

} // namespace ppfsi
