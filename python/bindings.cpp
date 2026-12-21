// pybind11 bindings: module `strongcoulomb`
#include "fsi_calc.hpp"

#include <pybind11/complex.h>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace fsi;

PYBIND11_MODULE(strongcoulomb, m) {
    m.doc() = "Coulomb + s-wave strong FSI correlation functions for Levy (or any spherical) sources";

    m.attr("HBARC") = HBARC;
    m.attr("M_PROTON") = M_PROTON;
    m.attr("M_LAMBDA") = M_LAMBDA;
    m.attr("M_XI_MINUS") = M_XI_MINUS;
    m.attr("M_PION") = M_PION;
    m.attr("M_PION0") = M_PION0;
    m.attr("M_KAON") = M_KAON;
    m.attr("M_KAON0") = M_KAON0;

    m.def("gamow_factor", &gamow_factor, py::arg("eta"));
    m.def("kstar_from_Q2", &kstar_from_Q2, py::arg("Q2"), py::arg("m1"), py::arg("m2"));
    m.def("Q2_from_kstar", &Q2_from_kstar, py::arg("kstar"), py::arg("m1"), py::arg("m2"));
    m.def("levy_fs", &levy_fs, py::arg("q"), py::arg("R"), py::arg("alpha"), py::arg("beta_T") = 0.0);
    m.def("levy_D0", &levy_D0, py::arg("R"), py::arg("alpha"), py::arg("beta_T") = 0.0);

    py::class_<Particle>(m, "Particle")
        .def(py::init([](std::string n, double mass, int charge, double spin) {
                 return Particle{std::move(n), mass, charge, spin};
             }),
             py::arg("name"), py::arg("mass"), py::arg("charge"), py::arg("spin"))
        .def_readwrite("name", &Particle::name)
        .def_readwrite("mass", &Particle::mass)
        .def_readwrite("charge", &Particle::charge)
        .def_readwrite("spin", &Particle::spin)
        .def("__repr__", [](const Particle& p) {
            return "Particle(" + p.name + ", m=" + std::to_string(p.mass) + ", q=" + std::to_string(p.charge) +
                   ", s=" + std::to_string(p.spin) + ")";
        });

    py::class_<Amplitude>(m, "Amplitude")
        .def_static("none", &Amplitude::none)
        .def_static("effective_range", &Amplitude::effective_range, py::arg("f0"), py::arg("d0") = cplx(0.0, 0.0))
        .def_static("flatte", &Amplitude::flatte, py::arg("mR"), py::arg("gamma1"), py::arg("gamma2"),
                    py::arg("m2a"), py::arg("m2b"))
        .def_static("callback", &Amplitude::callback, py::arg("f_strong"), py::arg("d0_correction") = 0.0)
        .def_static("mix", &Amplitude::mix, py::arg("coeff"), py::arg("parts"), py::arg("d0_correction") = 0.0)
        .def_readwrite("f0", &Amplitude::f0)
        .def_readwrite("d0", &Amplitude::d0)
        .def("active", &Amplitude::active);

    py::class_<Channel>(m, "Channel")
        .def(py::init([](std::string n, double w, int s, Amplitude a, bool x) {
                 return Channel{std::move(n), w, s, std::move(a), x};
             }),
             py::arg("name"), py::arg("weight"), py::arg("space_symmetry") = 0, py::arg("amp") = Amplitude::none(),
             py::arg("charge_exchange") = false)
        .def_readwrite("name", &Channel::name)
        .def_readwrite("weight", &Channel::weight)
        .def_readwrite("space_symmetry", &Channel::space_symmetry)
        .def_readwrite("amp", &Channel::amp)
        .def_readwrite("charge_exchange", &Channel::charge_exchange);

    py::class_<PairSpec>(m, "PairSpec")
        .def_static("preset", &PairSpec::preset, py::arg("name"))
        .def_static("preset_names", &PairSpec::preset_names)
        .def_static("identical_pair", &PairSpec::identical_pair, py::arg("particle"),
                    py::arg("s_wave") = Amplitude::none(), py::arg("name") = "")
        .def_static("nonidentical_pair", &PairSpec::nonidentical_pair, py::arg("a"), py::arg("b"),
                    py::arg("channels"), py::arg("name") = "")
        .def_static("spin_half_pair", &PairSpec::spin_half_pair, py::arg("a"), py::arg("b"),
                    py::arg("singlet") = Amplitude::none(), py::arg("triplet") = Amplitude::none(),
                    py::arg("name") = "")
        .def_readwrite("name", &PairSpec::name)
        .def_readwrite("a", &PairSpec::a)
        .def_readwrite("b", &PairSpec::b)
        .def_readwrite("identical", &PairSpec::identical)
        .def_readwrite("channels", &PairSpec::channels)
        .def("set_amplitude", &PairSpec::set_amplitude, py::arg("channel"), py::arg("amp"))
        .def("set_isospin_amplitudes", &PairSpec::set_isospin_amplitudes, py::arg("spin_channel"), py::arg("f_I"),
             py::arg("d0_correction") = 0.0)
        .def("set_exchange_rate", &PairSpec::set_exchange_rate, py::arg("w"))
        .def("isospin_labels", [](const PairSpec& p) { return p.isospin.labels; })
        .def("channel_names", [](const PairSpec& p) {
            std::vector<std::string> n;
            for (const auto& c : p.channels) n.push_back(c.name);
            return n;
        })
        .def("bohr_radius_fm", &PairSpec::bohr_radius_fm)
        .def("reduced_mass", &PairSpec::reduced_mass)
        .def("exchange_weight", &PairSpec::exchange_weight);

    py::class_<Source>(m, "Source")
        .def_static("levy", &Source::levy, py::arg("R"), py::arg("alpha"), py::arg("beta_T") = 0.0)
        .def_static("levy2", &Source::levy2, py::arg("R1"), py::arg("R2"), py::arg("alpha"), py::arg("beta_T") = 0.0)
        .def_static("levy_product", &Source::levy_product, py::arg("R1"), py::arg("alpha1"), py::arg("R2"),
                    py::arg("alpha2"))
        .def_static("general", &Source::general, py::arg("fs"), py::arg("D0") = -1.0)
        .def_readonly("R", &Source::R)
        .def_readonly("alpha", &Source::alpha)
        .def("ft", &Source::ft)
        .def("density_at_origin", &Source::density_at_origin);

    py::class_<Components>(m, "Components")
        .def_readonly("total", &Components::total)
        .def_readonly("core", &Components::core)
        .def_readonly("coulomb", &Components::coulomb)
        .def_readonly("interf", &Components::interf)
        .def_readonly("strong2", &Components::strong2)
        .def_readonly("effrange", &Components::effrange)
        .def_readonly("exchange", &Components::exchange)
        .def("__repr__", [](const Components& c) {
            return "Components(total=" + std::to_string(c.total) + ", core=" + std::to_string(c.core) +
                   ", coulomb=" + std::to_string(c.coulomb) + ", interf=" + std::to_string(c.interf) +
                   ", strong2=" + std::to_string(c.strong2) + ", effrange=" + std::to_string(c.effrange) +
                   ", exchange=" + std::to_string(c.exchange) + ")";
        });

    py::enum_<InnerRule>(m, "InnerRule").value("Single", InnerRule::Single).value("Mapped", InnerRule::Mapped).value("Legacy", InnerRule::Legacy);

    py::class_<FsiCalculator>(m, "FsiCalculator")
        .def(py::init<PairSpec, int, int, InnerRule>(), py::arg("pair"), py::arg("n_nodes") = 48,
             py::arg("n_inner") = 0, py::arg("rule") = InnerRule::Single)
        .def_property_readonly("pair", &FsiCalculator::pair)
        .def("set_amplitude", &FsiCalculator::set_amplitude, py::arg("channel"), py::arg("amp"))
        .def_property("finite_range", &FsiCalculator::finite_range, &FsiCalculator::set_finite_range)
        .def("bohr_radius_fm", &FsiCalculator::bohr_radius_fm)
        .def("set_kstar_bins", &FsiCalculator::set_kstar_bins, py::arg("kstar_MeV"))
        .def("set_qinv_bins", &FsiCalculator::set_qinv_bins, py::arg("qinv_GeV"))
        .def("num_bins", &FsiCalculator::num_bins)
        .def("kstar", [](const FsiCalculator& c) {
            py::array_t<double> out(c.num_bins());
            auto r = out.mutable_unchecked<1>();
            for (std::size_t i = 0; i < c.num_bins(); ++i) r(i) = c.bin(i).k_MeV;
            return out;
        })
        .def("evaluate",
             [](const FsiCalculator& c, std::size_t i, const Source& s, double lam) { return c.evaluate(i, s, lam); },
             py::arg("i"), py::arg("source"), py::arg("lam") = 1.0)
        .def("evaluate_direct", &FsiCalculator::evaluate_direct, py::arg("kstar_MeV"), py::arg("source"),
             py::arg("lam") = 1.0)
        .def(
            "curve",
            [](const FsiCalculator& c, const Source& s, double lam, py::object amps, const std::string& what) {
                std::vector<Amplitude> av;
                const bool use = !amps.is_none();
                if (use) av = amps.cast<std::vector<Amplitude>>();
                py::array_t<double> out(c.num_bins());
                auto r = out.mutable_unchecked<1>();
                for (std::size_t i = 0; i < c.num_bins(); ++i) {
                    const Components x = use ? c.evaluate(i, s, lam, av) : c.evaluate(i, s, lam);
                    r(i) = (what == "total") ? x.total
                         : (what == "core") ? x.core
                         : (what == "coulomb") ? x.coulomb
                         : (what == "interf") ? x.interf
                         : (what == "strong2") ? x.strong2
                         : (what == "effrange") ? x.effrange
                         : throw std::invalid_argument("what must be total/core/coulomb/interf/strong2/effrange");
                }
                return out;
            },
            py::arg("source"), py::arg("lam") = 1.0, py::arg("amps") = py::none(), py::arg("what") = "total",
            "C on all precomputed bins; amps: optional list of per-channel Amplitudes");
}
