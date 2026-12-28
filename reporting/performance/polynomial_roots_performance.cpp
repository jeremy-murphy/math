//  Copyright Jeremy W. Murphy 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)
//
// Speed and accuracy of polynomial_roots, polynomial_roots_companion_matrix and polynomial_roots_hyper_catalan.
// Beside the time, each benchmark reports counters:
//    backward_ulps  the largest scaled backward error |p(z)| / sum |a_i| |z|^i of a root, in ulps;
//    forward_error  (double, up to degree 1024) the largest distance from a root to the nearest root computed in
//                   100 digits, relative to that root's modulus;
//    steps_per_root (hyper-Catalan only) the series steps taken, per root;
//    fallback       (hyper-Catalan only) 1 if the Aberth fallback ran.
//
// This is opt-in: it is not part of any test suite. Build it with Google Benchmark through the explicit b2 target,
//    b2 polynomial_roots_performance [include=<benchmark include dir> library-path=<benchmark lib dir>]
// or directly, for example
//    g++ -std=c++17 -O3 -march=native -DNDEBUG -I../../../.. polynomial_roots_performance.cpp -lbenchmark -lpthread
// and select benchmarks with --benchmark_filter, e.g. --benchmark_filter='HyperCatalan<double, .*deflation'. The
// family and degree are the two arguments: family 0 is Kac, 1 is z^n - 1, 2 Chebyshev, 3 Wilkinson and 4 graded, and
// 5 to 13 are the polynomials from the literature that test_polynomial_roots_hyper_catalan.cpp also uses (see family).
// For steady timings, run on one core at a fixed clock, with --benchmark_enable_random_interleaving=true.

#include <benchmark/benchmark.h>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/tools/polynomial_roots.hpp>
#include <boost/math/tools/polynomial_roots_hyper_catalan.hpp>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

namespace bmt = boost::math::tools;
namespace hc = boost::math::tools::hyper_catalan;
namespace hcd = boost::math::tools::hyper_catalan_roots_detail;
using boost::multiprecision::cpp_bin_float_50;
using boost::multiprecision::cpp_bin_float_100;

namespace {

// The polynomial families, by index: random normal coefficients (Kac), z^n - 1, the Chebyshev polynomial T_n,
// Wilkinson's prod (z - k) and the graded prod (z - 10^-k); then, from the literature, as in the tests (which give the
// sources), the Mandelbrot polynomial p_(j+1) = z p_j^2 + 1 of degree n = 2^k - 1, the truncated exponential
// sum z^k / k!, the Laguerre polynomial L_n, Mignotte's z^n - 2 (10 z - 1)^2, Kameny's c^2 z^9 + (c^2 z^2 - 3)^2 with
// c = 1000 (degree 9), Zeng's (z - 1)^20 (z - 2)^15 (z - 3)^10 (z - 4)^5 (degree 50) and
// (z - 0.9)^18 (z - 1)^10 (z - 1.1)^16 (degree 44), the reverse Wilkinson prod (z - 1/k), and prod (z - (2^j - 3)),
// j = -n/2 ... n/2 - 1.
enum family : int
{
   kac, unity, chebyshev, wilkinson, graded,
   mandelbrot, truncated_exponential, laguerre, mignotte, kameny, zeng_four, zeng_three, reverse_wilkinson,
   shifted_powers
};

// Standard normal deviates that are the same on every platform, for the Kac polynomials. std::normal_distribution's
// algorithm is left to the standard library, and libm's log and cos are not correctly rounded, so the Box-Muller
// transform is evaluated in cpp_bin_float_50 and rounded once to double. Its uniforms take 53 bits of
// std::mt19937_64, whose output the standard specifies, exactly.
std::vector<double> standard_normals(std::size_t count, std::uint64_t seed)
{
   std::mt19937_64 generator(seed);
   auto const uniform = [&generator]
   {
      // In (0, 1], so that the logarithm is finite.
      return ldexp(cpp_bin_float_50((generator() >> 11) + 1), -53);
   };
   auto const normal = [&uniform]
   {
      auto const u = uniform();
      auto const v = uniform();
      auto const z = sqrt(-2 * log(u)) * cos(boost::math::constants::two_pi<cpp_bin_float_50>() * v);
      return z.convert_to<double>();
   };
   std::vector<double> result(count);
   std::generate(result.begin(), result.end(), normal);
   return result;
}

// The ascending coefficients of prod (z - r) over the roots r.
template <class Real>
auto from_roots(std::vector<Real> const& roots)
{
   // p (z - r), whose coefficient of z^i is p_(i-1) - r p_i.
   auto times_linear = [](std::vector<Real> const& p, Real const& r)
   {
      auto coefficient = [&r](Real const& previous, Real const& c) { return Real(previous - r * c); };
      std::vector<Real> q(p.size() + 1);
      q.front() = -(r * p.front());
      std::transform(p.cbegin(), std::prev(p.cend()), std::next(p.cbegin()), std::next(q.begin()), coefficient);
      q.back() = p.back();
      return q;
   };
   return std::accumulate(roots.cbegin(), roots.cend(), std::vector<Real>(1, Real(1)), times_linear);
}

// The polynomial with each root repeated its multiplicity times.
template <class Real>
auto from_multiple_roots(std::vector<std::pair<double, int> > const& roots)
{
   std::vector<Real> listed;
   for(auto const& root : roots)
      std::fill_n(std::back_inserter(listed), root.second, Real(root.first));
   return from_roots(listed);
}

template <class Real>
auto make_polynomial(std::int64_t which, std::size_t n)
{
   switch(which)
   {
   case kac:
   {
      auto const normals = standard_normals(n + 1, 2026 + n);
      return std::vector<Real>(normals.cbegin(), normals.cend());
   }
   case unity:
   {
      std::vector<Real> p(n + 1);
      p.front() = -1;
      p.back() = 1;
      return p;
   }
   case chebyshev:
   {
      // T_(k+1) = 2 z T_k - T_(k-1).
      auto twice = [](Real const& c) { return Real(2 * c); };
      std::vector<Real> a{Real(1)}, b{Real(0), Real(1)};
      for(std::size_t k = 1; k < n; ++k)
      {
         std::vector<Real> c(b.size() + 1);
         std::transform(b.cbegin(), b.cend(), std::next(c.begin()), twice);
         std::transform(c.begin(), c.begin() + a.size(), a.cbegin(), c.begin(), std::minus<Real>());
         a.swap(b);
         b.swap(c);
      }
      return b;
   }
   case wilkinson:
   {
      std::vector<Real> roots(n);
      std::iota(roots.begin(), roots.end(), Real(1));
      return from_roots(roots);
   }
   case graded:
   {
      int k = 0;
      auto next_root = [&k] { return Real(std::pow(10.0, -double(++k))); };
      std::vector<Real> roots(n);
      std::generate(roots.begin(), roots.end(), next_root);
      return from_roots(roots);
   }
   case mandelbrot:
   {
      // z p^2 + 1, whose coefficient of z^(k+1) gathers p_i p_(k-i) in increasing i.
      std::vector<Real> p{Real(1)};
      while(p.size() < n + 1)
      {
         std::vector<Real> next(2 * p.size());
         auto term = std::next(next.begin());
         for(auto const& c : p)
         {
            auto add_product = [&c](Real const& d, Real const& sum) { return Real(sum + c * d); };
            std::transform(p.cbegin(), p.cend(), term, term, add_product);
            ++term;
         }
         next.front() = 1;
         p.swap(next);
      }
      return p;
   }
   case truncated_exponential:
   {
      // 1 / k!, each from the last.
      auto next_term = [](Real const& term, Real const& k) { return Real(term / k); };
      std::vector<Real> p(n + 1);
      std::iota(p.begin(), p.end(), Real(0));
      p.front() = 1;
      std::partial_sum(p.begin(), p.end(), p.begin(), next_term);
      return p;
   }
   case laguerre:
   {
      // (-1)^k binomial(n, k) / k!, each from the last.
      auto next_term = [n](Real const& term, Real const& k) { return Real(-term * (Real(n) - k + 1) / (k * k)); };
      std::vector<Real> p(n + 1);
      std::iota(p.begin(), p.end(), Real(0));
      p.front() = 1;
      std::partial_sum(p.begin(), p.end(), p.begin(), next_term);
      return p;
   }
   case mignotte:
   {
      std::vector<Real> p(n + 1);
      p[0] = -2;
      p[1] = 40;
      p[2] = -200;
      p[n] = 1;
      return p;
   }
   case kameny:
   {
      Real const c = 1000;
      std::vector<Real> p(10);
      p[0] = 9;
      p[2] = -6 * c * c;
      p[4] = c * c * c * c;
      p[9] = c * c;
      return p;
   }
   case zeng_four:
      return from_multiple_roots<Real>({{1, 20}, {2, 15}, {3, 10}, {4, 5}});
   case zeng_three:
      return from_multiple_roots<Real>({{0.9, 18}, {1, 10}, {1.1, 16}});
   case reverse_wilkinson:
   {
      auto reciprocal = [](Real const& k) { return Real(1 / k); };
      std::vector<Real> roots(n);
      std::iota(roots.begin(), roots.end(), Real(1));
      std::transform(roots.begin(), roots.end(), roots.begin(), reciprocal);
      return from_roots(roots);
   }
   case shifted_powers:
   {
      auto j = -int(n / 2);
      auto next_root = [&j] { return Real(std::ldexp(1.0, j++) - 3); };
      std::vector<Real> roots(n);
      std::generate(roots.begin(), roots.end(), next_root);
      return from_roots(roots);
   }
   }
   throw std::invalid_argument("polynomial_roots_performance: no such family");
}

// The family and degree pairs to run: Kac and z^n - 1 at the powers of 4 up to max_degree, Chebyshev up to degree 64,
// and Wilkinson's and the graded polynomials only at the degree up to which double can still represent them
// meaningfully. (A template, as Google Benchmark 1.10 renamed benchmark::internal::Benchmark to benchmark::Benchmark.)
template <class Benchmark>
void arguments(Benchmark* b, std::int64_t max_degree)
{
   for(std::int64_t degree = 4; degree <= max_degree; degree *= 4)
   {
      b->Args({kac, degree});
      b->Args({unity, degree});
      if(degree <= 64)
         b->Args({chebyshev, degree});
   }
   if(max_degree >= 15)
   {
      b->Args({wilkinson, 15});
      b->Args({graded, 12});
   }
}

// The polynomials from the literature, in double only, each at the degree at which the tests find it tells the solvers
// apart.
template <class Benchmark>
void literature(Benchmark* b)
{
   for(std::int64_t degree : {63, 255})
      b->Args({mandelbrot, degree});
   b->Args({truncated_exponential, 100});
   b->Args({laguerre, 40});
   b->Args({mignotte, 20});
   b->Args({kameny, 9});
   b->Args({zeng_four, 50});
   b->Args({zeng_three, 44});
   b->Args({reverse_wilkinson, 20});
   b->Args({shifted_powers, 20});
}

auto const all_degrees = [](auto* b) { arguments(b, 4096); literature(b); b->Unit(benchmark::kMicrosecond); };
auto const moderate_degrees = [](auto* b) { arguments(b, 64); b->Unit(benchmark::kMicrosecond); };

// The largest backward error of a root, in ulps.
template <class Real, class Roots>
auto backward_ulps(std::vector<Real> const& p, Roots const& roots)
{
   using Complex = typename Roots::value_type;
   auto worse = [&p](Real const& worst, Complex const& z)
   {
      return (std::max)(worst, Real(bmt::polynomial_roots_detail::scaled_residual(p, z)));
   };
   auto const worst = std::accumulate(roots.cbegin(), roots.cend(), Real(0), worse);
   return static_cast<double>(worst / std::numeric_limits<Real>::epsilon());
}

// The roots of p computed in 100 digits, once per polynomial, with polynomial_roots_hyper_catalan: in 100 digits it
// takes 18 s at degree 1024, where polynomial_roots, whose time grows like n^3 there, takes over a minute from degree
// 256. Up to degree 128, where both are affordable, their roots rounded to double agree.
auto const& reference_roots(std::vector<double> const& p)
{
   using Wide = bmt::detail::complex_from_real_t<cpp_bin_float_100>;
   static std::map<std::vector<double>, std::vector<std::complex<double> > > cache;
   auto found = cache.find(p);
   if(found == cache.end())
   {
      auto to_double = [](Wide const& w)
      {
         return std::complex<double>(static_cast<double>(w.real()), static_cast<double>(w.imag()));
      };
      std::vector<cpp_bin_float_100> const q(p.cbegin(), p.cend());
      std::vector<Wide> exact;
      bmt::polynomial_roots_hyper_catalan(q.cbegin(), q.cend(), std::back_inserter(exact));
      std::vector<std::complex<double> > roots(exact.size());
      std::transform(exact.cbegin(), exact.cend(), roots.begin(), to_double);
      found = cache.emplace(p, std::move(roots)).first;
   }
   return found->second;
}

// The largest distance from a root to the nearest 100-digit root, relative to that root's modulus, in double up to
// degree 1024: the 100-digit roots at degree 4096 would take about five minutes per polynomial.
template <class Roots>
auto forward_error(std::vector<double> const& p, Roots const& roots)
{
   if(p.size() - 1 > 1024)
      return benchmark::UserCounters();
   auto const& reference = reference_roots(p);
   auto distance = [&reference](std::complex<double> const& z)
   {
      auto closer = [&z](double nearest, std::complex<double> const& w)
      {
         return (std::min)(nearest, std::abs(z - w) / (std::abs(w) > 0 ? std::abs(w) : 1.0));
      };
      return std::accumulate(reference.cbegin(), reference.cend(), std::numeric_limits<double>::infinity(), closer);
   };
   auto worse = [&distance](double worst, std::complex<double> const& z) { return (std::max)(worst, distance(z)); };
   return benchmark::UserCounters{{"forward_error", std::accumulate(roots.cbegin(), roots.cend(), 0.0, worse)}};
}

// None in multiprecision.
template <class Real, class Roots>
auto forward_error(std::vector<Real> const&, Roots const&)
{
   return benchmark::UserCounters();
}

template <class Real, class Roots>
auto accuracy(std::vector<Real> const& p, Roots const& roots)
{
   auto counters = forward_error(p, roots);
   counters["backward_ulps"] = backward_ulps(p, roots);
   return counters;
}

// Times solve on p, and returns its last result: the accuracy is that of the last timed solve, so the large degrees are
// not solved again.
template <class Real, class Solve>
auto timed_solve(benchmark::State& state, std::vector<Real> const& p, Solve solve)
{
   decltype(solve(p)) result;
   for(auto _ : state)
   {
      result = solve(p);
      benchmark::DoNotOptimize(result);
   }
   state.SetComplexityN(state.range(1));
   return result;
}

template <class Real, class Polish = bmt::compensated_polish>
void PolynomialRoots(benchmark::State& state)
{
   auto solve = [](std::vector<Real> const& p) { return bmt::polynomial_roots(p, Polish()); };
   auto const p = make_polynomial<Real>(state.range(0), state.range(1));
   state.counters = accuracy(p, timed_solve(state, p, solve));
}

template <class Real>
void CompanionMatrix(benchmark::State& state)
{
   auto solve = [](std::vector<Real> const& p) { return bmt::polynomial_roots_companion_matrix(p); };
   auto const p = make_polynomial<Real>(state.range(0), state.range(1));
   state.counters = accuracy(p, timed_solve(state, p, solve));
}

template <class Complex>
struct hyper_catalan_result
{
   std::vector<Complex> roots;
   std::uintmax_t iterations = 0;
   bool fell_back = false;
};

// Timed through hyper_catalan_roots_detail::solve, which polynomial_roots_hyper_catalan calls, for the series steps it
// took and whether it fell back.
template <class Real, class Strategy, class Truncation, class Evaluation, unsigned Order,
          class Polish = bmt::compensated_polish>
void HyperCatalan(benchmark::State& state)
{
   using Complex = bmt::detail::complex_from_real_t<Real>;
   auto solve = [](std::vector<Real> const& p)
   {
      std::vector<Complex> roots;
      roots.reserve(p.size());
      auto const solved = hcd::solve<Strategy, Truncation, Evaluation>(p.cbegin(), p.cend(), std::back_inserter(roots),
                                                                       Order, Polish());
      return hyper_catalan_result<Complex>{std::move(roots), solved.iterations, solved.fell_back};
   };
   auto const p = make_polynomial<Real>(state.range(0), state.range(1));
   auto const last = timed_solve(state, p, solve);
   state.counters = accuracy(p, last.roots);
   state.counters["steps_per_root"] = double(last.iterations) / double(state.range(1));
   state.counters["fallback"] = last.fell_back ? 1 : 0;
}

} // namespace

BENCHMARK_TEMPLATE(PolynomialRoots, double)->Apply(all_degrees);
BENCHMARK_TEMPLATE(PolynomialRoots, double, bmt::plain_polish)->Apply(all_degrees);
BENCHMARK_TEMPLATE(CompanionMatrix, double)->Apply(all_degrees);

// Every strategy and evaluation, at each order.
#define HYPER_CATALAN_ORDER(N)                                                                                         \
   BENCHMARK_TEMPLATE(HyperCatalan, double, hc::deflation, hc::vertex_layers, hc::direct_sum, N)                       \
      ->Apply(all_degrees);                                                                                            \
   BENCHMARK_TEMPLATE(HyperCatalan, double, hc::deflation, hc::vertex_layers, hc::geode_factorization, N)              \
      ->Apply(all_degrees);                                                                                            \
   BENCHMARK_TEMPLATE(HyperCatalan, double, hc::newton_polygon_seeds, hc::vertex_layers, hc::direct_sum, N)            \
      ->Apply(all_degrees);                                                                                            \
   BENCHMARK_TEMPLATE(HyperCatalan, double, hc::newton_polygon_seeds, hc::vertex_layers, hc::geode_factorization, N)   \
      ->Apply(all_degrees)

HYPER_CATALAN_ORDER(0);
HYPER_CATALAN_ORDER(1);
HYPER_CATALAN_ORDER(2);
HYPER_CATALAN_ORDER(3);
HYPER_CATALAN_ORDER(4);
HYPER_CATALAN_ORDER(6);

// The defaults with Horner's scheme for the polish, for the cost of the compensated scheme.
BENCHMARK_TEMPLATE(HyperCatalan, double, hc::deflation, hc::vertex_layers, hc::direct_sum, 1, bmt::plain_polish)
   ->Apply(all_degrees);

// Multiprecision, where the steps' order matters more.
BENCHMARK_TEMPLATE(PolynomialRoots, cpp_bin_float_50)->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(PolynomialRoots, cpp_bin_float_50, bmt::plain_polish)->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(CompanionMatrix, cpp_bin_float_50)->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(HyperCatalan, cpp_bin_float_50, hc::deflation, hc::vertex_layers, hc::direct_sum, 0)
   ->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(HyperCatalan, cpp_bin_float_50, hc::deflation, hc::vertex_layers, hc::direct_sum, 1)
   ->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(HyperCatalan, cpp_bin_float_50, hc::deflation, hc::vertex_layers, hc::direct_sum, 1,
                   bmt::plain_polish)->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(HyperCatalan, cpp_bin_float_50, hc::deflation, hc::vertex_layers, hc::direct_sum, 2)
   ->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(HyperCatalan, cpp_bin_float_50, hc::deflation, hc::vertex_layers, hc::direct_sum, 4)
   ->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(HyperCatalan, cpp_bin_float_50, hc::newton_polygon_seeds, hc::vertex_layers, hc::direct_sum, 1)
   ->Apply(moderate_degrees);
BENCHMARK_TEMPLATE(HyperCatalan, cpp_bin_float_50, hc::newton_polygon_seeds, hc::vertex_layers, hc::direct_sum, 2)
   ->Apply(moderate_degrees);

BENCHMARK_MAIN();
