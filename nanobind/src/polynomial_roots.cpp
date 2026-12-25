// Copyright 2026 Nick Thompson
// Distributed under the Boost Software License, Version 1.0.
// https://www.boost.org/LICENSE_1_0.txt
//
// tools::polynomial_roots in double, by either polish, coefficients in increasing degree (a_0 first). Also the global
// Aberth iteration it falls back to, for comparison (polynomial_roots then polishes the iteration's roots;
// polynomial_roots_aberth returns them as they are), and tools::polynomial_roots_hyper_catalan.

#include "bindings.hpp"

#include <boost/math/tools/polynomial_roots.hpp>
#include <boost/math/tools/polynomial_roots_hyper_catalan.hpp>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <complex>
#include <cstddef>
#include <iterator>
#include <string>
#include <vector>

namespace bmpy {

namespace {

using C = std::complex<double>;

nb::ndarray<nb::numpy, C, nb::ndim<1>> to_array(std::vector<C>&& roots)
{
   auto* data = new std::vector<C>(std::move(roots));
   nb::capsule owner(data, [](void* p) noexcept { delete static_cast<std::vector<C>*>(p); });
   return nb::ndarray<nb::numpy, C, nb::ndim<1>>(data->data(), {data->size()}, owner);
}

namespace prd = boost::math::tools::polynomial_roots_detail;

using solver = std::vector<C> (*)(std::vector<double> const&);

template <class Polish>
std::vector<C> piecewise(std::vector<double> const& a)
{
   return boost::math::tools::polynomial_roots(a, Polish());
}

// The Aberth iteration as polynomial_roots falls back to it with the polish Polish: on the coefficients without their
// exact leading and trailing zeros, with the Newton corrections and the stopping test evaluated by Polish, and the roots
// at zero appended.
template <class Polish>
std::vector<C> aberth(std::vector<double> const& a)
{
   auto const trimmed = prd::prepare_coefficients(a, "polynomial_roots_aberth");
   auto roots = prd::global_aberth(trimmed.coefficients, Polish());
   roots.insert(roots.end(), trimmed.zero_roots, C(0, 0));
   return roots;
}

// The solver for the polish named, given its instantiations for each; name is the Python function's, for the error.
template <class Solver>
auto select_polish(std::string const& polish, char const* name, Solver compensated, Solver plain)
{
   if (polish == "compensated")
      return compensated;
   if (polish == "plain")
      return plain;
   throw nb::value_error((std::string(name) + ": polish must be 'compensated' or 'plain'").c_str());
}

// polynomial_roots_hyper_catalan's policies are template parameters: one instantiation per combination, all with
// vertex_layers, its only truncation.
namespace hc = boost::math::tools::hyper_catalan;

using hyper_catalan_solver = std::vector<C> (*)(std::vector<double> const&, unsigned);

template <class Strategy, class Evaluation, class Polish>
std::vector<C> hyper_catalan(std::vector<double> const& a, unsigned order)
{
   std::vector<C> roots;
   roots.reserve(a.size());
   boost::math::tools::polynomial_roots_hyper_catalan<Strategy, hc::vertex_layers, Evaluation, Polish>(
      a.cbegin(), a.cend(), std::back_inserter(roots), order);
   return roots;
}

template <class Strategy, class Evaluation>
auto hyper_catalan_by_polish(std::string const& polish)
{
   namespace bmt = boost::math::tools;
   return select_polish(polish, "polynomial_roots_hyper_catalan",
                        &hyper_catalan<Strategy, Evaluation, bmt::compensated_polish>,
                        &hyper_catalan<Strategy, Evaluation, bmt::plain_polish>);
}

template <class Strategy>
auto hyper_catalan_by_evaluation(std::string const& evaluation, std::string const& polish)
{
   if (evaluation == "direct")
      return hyper_catalan_by_polish<Strategy, hc::direct_sum>(polish);
   if (evaluation == "geode")
      return hyper_catalan_by_polish<Strategy, hc::geode_factorization>(polish);
   throw nb::value_error("polynomial_roots_hyper_catalan: evaluation must be 'direct' or 'geode'");
}

auto select_hyper_catalan(std::string const& strategy, std::string const& evaluation, std::string const& polish)
{
   if (strategy == "deflation")
      return hyper_catalan_by_evaluation<hc::deflation>(evaluation, polish);
   if (strategy == "seeds")
      return hyper_catalan_by_evaluation<hc::newton_polygon_seeds>(evaluation, polish);
   throw nb::value_error("polynomial_roots_hyper_catalan: strategy must be 'deflation' or 'seeds'");
}

}  // namespace

void bind_polynomial_roots(nb::module_& m)
{
   namespace bm = boost::math;
   m.def("polynomial_roots", [](std::vector<double> a, std::string const& polish) {
      auto const solve = select_polish(polish, "polynomial_roots", &piecewise<bm::tools::compensated_polish>,
                                       &piecewise<bm::tools::plain_polish>);
      std::vector<C> roots;
      {
         nb::gil_scoped_release release;
         roots = solve(a);
      }
      return to_array(std::move(roots));
   }, nb::arg("coefficients"), nb::arg("polish") = "compensated",
      "The n complex roots of a_0 + a_1 x + ... + a_n x^n, given the coefficients in increasing order (the reverse of "
      "numpy.roots). polish is 'compensated' (the default) or 'plain', and evaluates the polynomial while the roots "
      "are polished, accepted and merged, and in the Aberth fallback, by the compensated Horner scheme or by Horner's "
      "scheme: the compensated scheme finds ill-conditioned roots about as accurately as double allows."
      BMPY_URL("polynomial_roots"));
   m.def("polynomial_roots_aberth", [](std::vector<double> a, std::string const& polish) {
      if (a.empty())
         throw nb::value_error("polynomial_roots_aberth: no coefficients");
      auto const solve = select_polish(polish, "polynomial_roots_aberth", &aberth<bm::tools::compensated_polish>,
                                       &aberth<bm::tools::plain_polish>);
      std::vector<C> roots;
      {
         nb::gil_scoped_release release;
         roots = solve(a);
      }
      return to_array(std::move(roots));
   }, nb::arg("coefficients"), nb::arg("polish") = "compensated",
      "The roots by the Aberth-Ehrlich iteration alone, the fallback of polynomial_roots, for comparison; "
      "coefficients in increasing order. polish is 'compensated' (the default, as in polynomial_roots) or 'plain', "
      "and evaluates the polynomial for the Newton corrections and the stopping test by the compensated Horner scheme "
      "or by Horner's scheme. Unlike polynomial_roots, the roots are not polished afterwards."
      BMPY_URL("polynomial_roots"));
   m.def("polynomial_roots_companion_matrix", [](std::vector<double> a) {
      std::vector<C> roots;
      {
         nb::gil_scoped_release release;
         roots = bm::tools::polynomial_roots_companion_matrix(a);
      }
      return to_array(std::move(roots));
   }, nb::arg("coefficients"),
      "The roots as the eigenvalues of the companion matrix, by the QR algorithm of Aurentz, Mach, Vandebril and "
      "Watkins; coefficients in increasing order." BMPY_URL("polynomial_roots"));
   m.def("polynomial_roots_hyper_catalan", [](std::vector<double> a, std::string const& strategy,
                                             std::string const& evaluation, unsigned order, std::string const& polish) {
      auto const solve = select_hyper_catalan(strategy, evaluation, polish);
      std::vector<C> roots;
      {
         nb::gil_scoped_release release;
         roots = solve(a, order);
      }
      return to_array(std::move(roots));
   }, nb::arg("coefficients"), nb::arg("strategy") = "deflation", nb::arg("evaluation") = "direct",
      nb::arg("order") = 1, nb::arg("polish") = "compensated",
      "The roots by the hyper-Catalan series of Wildberger and Rubine; coefficients in increasing order. strategy is "
      "'deflation' (the default) or 'seeds' (one seed per root on the Newton polygon), evaluation 'direct' (the "
      "default) or 'geode', order N gives steps of convergence order N + 2, and polish is 'compensated' (the default) "
      "or 'plain', as in polynomial_roots." BMPY_URL("polynomial_roots_hyper_catalan"));
}

}  // namespace bmpy
