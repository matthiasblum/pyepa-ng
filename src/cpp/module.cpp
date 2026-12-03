// pybind11 bindings for the in-memory EPA-ng driver.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <stdexcept>
#include <string>

#include "epang.hpp"

namespace py = pybind11;
using namespace pybind11::literals;

#ifndef EPA_VERSION
#define EPA_VERSION "unknown"
#endif

namespace {

pyepang::Heuristic parse_heuristic(const std::string& name) {
  if (name == "dynamic") return pyepang::Heuristic::kDynamic;
  if (name == "fixed") return pyepang::Heuristic::kFixed;
  if (name == "baseball") return pyepang::Heuristic::kBaseball;
  if (name == "none") return pyepang::Heuristic::kNone;
  throw std::invalid_argument{"heuristic must be one of 'dynamic', 'fixed', 'baseball', 'none'; got '" +
                              name + "'"};
}

pyepang::Scaling parse_scaling(const std::string& name) {
  if (name == "auto") return pyepang::Scaling::kAuto;
  if (name == "on") return pyepang::Scaling::kOn;
  if (name == "off") return pyepang::Scaling::kOff;
  throw std::invalid_argument{"rate_scalers must be one of 'auto', 'on', 'off'; got '" + name +
                              "'"};
}

}  // namespace

PYBIND11_MODULE(_epang, m) {
  m.doc() = "Low-level bindings to EPA-ng. Use the `pyepang` package instead.";
  m.attr("EPA_VERSION") = EPA_VERSION;
#ifdef __OMP
  m.attr("OPENMP") = true;
#else
  m.attr("OPENMP") = false;
#endif

  pyepang::set_verbose(false);
  m.def("set_verbose", &pyepang::set_verbose, "verbose"_a,
        "Enable or silence EPA-ng's log messages (written to stderr).");

  py::class_<pyepang::Reference>(m, "Reference")
      .def(py::init([](const std::string& tree_path, const pyepang::SeqList& alignment,
                       const std::string& model, const pyepang::SeqList& mask_with,
                       bool premasking, const std::string& rate_scalers, bool preserve_rooting) {
             pyepang::ReferenceSettings settings;
             settings.premasking = premasking;
             settings.rate_scalers = parse_scaling(rate_scalers);
             settings.preserve_rooting = preserve_rooting;
             return std::make_unique<pyepang::Reference>(tree_path, alignment, model, mask_with,
                                                         settings);
           }),
           "tree_path"_a, "alignment"_a, "model"_a, "mask_with"_a = pyepang::SeqList{},
           "premasking"_a = true, "rate_scalers"_a = "auto", "preserve_rooting"_a = true,
           py::call_guard<py::gil_scoped_release>())
      .def(
          "place",
          [](pyepang::Reference& self, const pyepang::SeqList& queries,
             const std::string& heuristic, double heuristic_threshold, double filter_min_lwr,
             double filter_acc_lwr, unsigned int filter_min, unsigned int filter_max,
             unsigned int threads, unsigned int chunk_size, bool sliding_blo,
             unsigned int precision) {
            pyepang::PlaceSettings s;
            s.heuristic = parse_heuristic(heuristic);
            s.heuristic_threshold = heuristic_threshold;
            s.filter_min_lwr = filter_min_lwr;
            s.filter_acc_lwr = filter_acc_lwr;
            s.filter_min = filter_min;
            s.filter_max = filter_max;
            s.threads = threads;
            s.chunk_size = chunk_size;
            s.sliding_blo = sliding_blo;
            s.precision = precision;

            pyepang::PlacementResult result;
            {
              py::gil_scoped_release release;
              result = self.place(queries, s);
            }

            py::list pqueries(result.pqueries.size());
            for (std::size_t i = 0; i < result.pqueries.size(); ++i) {
              const auto& pq = result.pqueries[i];
              py::list placements(pq.placements.size());
              for (std::size_t j = 0; j < pq.placements.size(); ++j) {
                const auto& p = pq.placements[j];
                placements[j] = py::make_tuple(p.edge_num, p.likelihood, p.like_weight_ratio,
                                               p.distal_length, p.pendant_length);
              }
              pqueries[i] = py::make_tuple(pq.name, std::move(placements));
            }
            return py::make_tuple(result.tree, std::move(pqueries));
          },
          "queries"_a, "heuristic"_a = "dynamic", "heuristic_threshold"_a = 0.99999,
          "filter_min_lwr"_a = 0.01, "filter_acc_lwr"_a = -1.0, "filter_min"_a = 1,
          "filter_max"_a = 7, "threads"_a = 0, "chunk_size"_a = 5000, "sliding_blo"_a = true,
          "precision"_a = 10,
          "Place aligned queries. Returns (numbered_newick, [(name, [(edge_num, likelihood, "
          "like_weight_ratio, distal_length, pendant_length), ...]), ...]).")
      .def("newick", &pyepang::Reference::numbered_newick, "precision"_a = 10,
           py::call_guard<py::gil_scoped_release>(),
           "Edge-numbered newick string of the reference tree (jplace format).")
      .def("log_likelihood", &pyepang::Reference::log_likelihood,
           py::call_guard<py::gil_scoped_release>(),
           "Log-likelihood of the reference tree under the model.")
      .def_property_readonly("width", &pyepang::Reference::width)
      .def_property_readonly("masked_width", &pyepang::Reference::masked_width)
      .def_property_readonly("num_sequences", &pyepang::Reference::num_sequences)
      .def_property_readonly("num_tips", &pyepang::Reference::num_tips)
      .def_property_readonly("num_branches", &pyepang::Reference::num_branches)
      .def_property_readonly("num_states", &pyepang::Reference::num_states)
      .def_property_readonly("model", &pyepang::Reference::model_description);
}
