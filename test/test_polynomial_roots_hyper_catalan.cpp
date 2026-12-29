//  Copyright Jeremy W. Murphy 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)
//
// Paper values are from N. J. Wildberger and D. Rubine, "A Hyper-Catalan Series Solution to Polynomial Equations, and
// the Geode", Amer. Math. Monthly 132 (2025), 383-402.

#ifndef BOOST_MATH_BUILD_MODULE
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_complex.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/multiprecision/complex_adaptor.hpp>
#include <boost/math/tools/polynomial_roots_hyper_catalan.hpp>
#include <boost/math/special_functions/hyper_catalan.hpp>
#else
import boost.math;
#endif

#include "math_unit_test.hpp"
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <sstream>
#include <iterator>
#include <random>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>
#if defined(__cpp_lib_span) || (__cplusplus >= 202002L && __has_include(<span>))
#include <span>
#endif
#endif

namespace hc = boost::math::tools::hyper_catalan;
namespace detail = boost::math::tools::hyper_catalan_roots_detail;

// The paper's truncation (its Section 8 uses N = 3), as a user-supplied policy: it keeps the terms with at most N
// faces. It has the same convergence order as hyper_catalan::vertex_layers but many more terms, so the library does
// not provide it; the paper's values, and the identity of the direct sum and the Geode factorization, are checked with
// it.
struct face_layers
{
   static bool keeps(std::uintmax_t, std::uintmax_t faces, unsigned order) { return faces <= order; }
   static std::size_t max_shape(unsigned order, std::size_t degree)
   {
      return order == 0 ? (std::min)(std::size_t{1}, degree) : degree;
   }
};

namespace {

// Whether a root is real, or not.
auto const is_real = [](auto const& z) { return z.imag() == 0; };
auto const is_complex = [](auto const& z) { return z.imag() != 0; };

// The hyper-Catalan number, or the Geode coefficient if geode is set, of the type of node i of a table, from the public
// functions.
template <class Real>
double public_value(detail::term_table<Real> const& table, std::size_t i, bool geode)
{
   std::vector<unsigned> parts, m(table.max_shape > 1 ? table.max_shape - 1 : 0, 0u);
   table.tree.parts(i, std::back_inserter(parts));
   for(unsigned k : parts)
      ++m[k - 2];
   return geode ? boost::math::geode<double>(m.begin(), m.end())
                : boost::math::hyper_catalan<double>(m.begin(), m.end());
}

// V - 2 for the type of node i of a table: shape k, a (k + 1)-gon, adds k - 1 vertices.
template <class Real>
auto vertices(detail::term_table<Real> const& table, std::size_t i)
{
   std::vector<unsigned> parts;
   table.tree.parts(i, std::back_inserter(parts));
   auto add_vertices = [](std::uintmax_t sum, unsigned k) { return sum + (k - 1); };
   return std::accumulate(parts.cbegin(), parts.cend(), std::uintmax_t{0}, add_vertices);
}

std::size_t binomial(std::size_t n, std::size_t k)
{
   std::size_t result = 1;
   for(std::size_t i = 1; i <= k; ++i)
      result = result * (n - k + i) / i;
   return result;
}

// The tables hold each kept type once, with its hyper-Catalan or Geode coefficient.
void test_tables()
{
   // Vertex layers up to N: the partitions of 0 ... N into parts k - 1 (when the degree allows every shape).
   static const std::size_t partitions[] = {1, 1, 2, 3, 5, 7, 11, 15};
   std::size_t cumulative = 0;
   for(unsigned N = 0; N < 8; ++N)
   {
      cumulative += partitions[N];
      auto direct = hc::direct_sum::build<double, hc::vertex_layers>(N, 20);
      CHECK_EQUAL(direct.tree.size(), cumulative);
      CHECK_EQUAL(direct.max_shape, N + 1);
      for(std::size_t i = 0; i < direct.tree.size(); ++i)
      {
         CHECK_LE(vertices(direct, i), std::uintmax_t{N});
         CHECK_ULP_CLOSE(public_value(direct, i, false), direct.coefficient[i], 4);
      }
      auto geode = hc::geode_factorization::build<double, hc::vertex_layers>(N, 20);
      CHECK_EQUAL(geode.tree.size(), N == 0 ? std::size_t{1} : cumulative - partitions[N]);
      if(N > 0)
         for(std::size_t i = 0; i < geode.tree.size(); ++i)
            CHECK_ULP_CLOSE(public_value(geode, i, true), geode.coefficient[i], 4);
   }
   // A vertex table is limited by the degree: shapes k <= n.
   CHECK_EQUAL((hc::direct_sum::build<double, hc::vertex_layers>(5, 3).max_shape), 3u);

   // Face layers up to N, with shapes 2 ... n: the multisets of at most N of the n - 1 shapes.
   for(unsigned n = 2; n < 7; ++n)
   {
      for(unsigned N = 1; N < 5; ++N)
      {
         auto direct = hc::direct_sum::build<double, face_layers>(N, n);
         CHECK_EQUAL(direct.tree.size(), binomial(N + n - 1, N));
         for(std::size_t i = 0; i < direct.tree.size(); ++i)
            CHECK_ULP_CLOSE(public_value(direct, i, false), direct.coefficient[i], 4);
         auto geode = hc::geode_factorization::build<double, face_layers>(N, n);
         CHECK_EQUAL(geode.tree.size(), binomial(N - 1 + n - 1, N - 1));
         for(std::size_t i = 0; i < geode.tree.size(); ++i)
            CHECK_ULP_CLOSE(public_value(geode, i, true), geode.coefficient[i], 4);
      }
   }
}

template <class Truncation, class Evaluation, class Real>
std::complex<Real> correction(std::vector<Real> const& p, unsigned order, std::complex<Real> x0)
{
   detail::series_stepper<Real, Truncation, Evaluation> stepper(order, p.size() - 1);
   return stepper.correction(p.cbegin(), p.cend(), x0);
}

// Section 8: Wallis's cubic x^3 - 2x - 5 = 0 by K(c0, c1, c2, c3) = (c0 / c1) Q(c0 c2 / c1^2, c0^2 c3 / c1^3), with Q
// the face layers of S up to 3 faces (equation 10), or equivalently their Geode factorization (equation 12).
template <class Evaluation>
void test_wallis_bootstrapping()
{
   std::vector<double> wallis{-5, -2, 0, 1};
   // K(-5, 2, 0, 1) = -999.08203125: "clearly a fail".
   std::complex<double> k = correction<face_layers, Evaluation>(wallis, 3, std::complex<double>{0});
   CHECK_ULP_CLOSE(-999.08203125, k.real(), 4);
   CHECK_EQUAL(k.imag(), 0.0);
   // From x = 2, f(x + 2) = -1 + 10x + 6x^2 + x^3 and K(-1, -10, 6, 1) = 0.0945345708, exactly in decimal.
   k = correction<face_layers, Evaluation>(wallis, 3, std::complex<double>{2});
   CHECK_ULP_CLOSE(0.0945345708, k.real(), 16);
   // Bootstrapping from 2.0945 gives 2.0945514815423265098, "agreeing with our computer to 16 decimal places": the
   // paper's arithmetic was double precision (it prints f(2.0945) = -0.000574591374999045 for -0.000574591375).
   k = correction<face_layers, Evaluation>(wallis, 3, std::complex<double>{2.0945});
   CHECK_ULP_CLOSE(2.0945514815423265098, 2.0945 + k.real(), 2);

   using boost::multiprecision::cpp_bin_float_50;
   std::vector<cpp_bin_float_50> wallis50{-5, -2, 0, 1};
   using boost::multiprecision::cpp_complex_50;
   cpp_complex_50 x0{cpp_bin_float_50{2}};
   detail::series_stepper<cpp_bin_float_50, face_layers, Evaluation> stepper(3, 3);
   auto k50 = stepper.correction(wallis50.cbegin(), wallis50.cend(), x0);
   CHECK_LE(abs(k50.real() - cpp_bin_float_50{"0.0945345708"}), cpp_bin_float_50{1e-45});
   // In exact arithmetic that step's error is that of the truncation, of order (5e-5)^5.
   x0 = cpp_complex_50{cpp_bin_float_50{"2.0945"}};
   auto x1 = x0 + stepper.correction(wallis50.cbegin(), wallis50.cend(), x0);
   CHECK_LE(abs(x1.real() - cpp_bin_float_50{"2.09455148154232659148238654057930296385730610562823918030"}),
            cpp_bin_float_50{1e-19});
}

// Under face layers the direct sum and the Geode factorization are the same polynomial in the t_k. Far from a root
// the terms are large and cancel, so compare them with precision to spare.
void test_forms_agree()
{
   using Real = boost::multiprecision::cpp_bin_float_50;
   using Complex = boost::multiprecision::cpp_complex_50;
   std::vector<std::vector<Real> > polynomials = {
      {-5, -2, 0, 1}, {1, -6, 0, 8}, {3, -1, 2, -4, 1, Real{1} / 2}, {1, 2, 3, 4, 5, 6, 7}};
   std::vector<Complex> points = {Complex{Real{"0.1"}}, Complex{Real{"0.3"}, Real{"0.2"}},
                                  Complex{Real{"-0.2"}, Real{"0.05"}}, Complex{Real{2}}};
   for(auto const& p : polynomials)
      for(unsigned N = 0; N < 5; ++N)
      {
         detail::series_stepper<Real, face_layers, hc::direct_sum> direct(N, p.size() - 1);
         detail::series_stepper<Real, face_layers, hc::geode_factorization> geode(N, p.size() - 1);
         for(auto const& x0 : points)
         {
            Complex a = direct.correction(p.cbegin(), p.cend(), x0), b = geode.correction(p.cbegin(), p.cend(), x0);
            CHECK_LE(Real{abs(a - b)}, Real{1e-40} * Real{abs(a)});
         }
      }
}

// Order 0 is Newton's step and vertex order 1 is Chebyshev's, x0 - (p / p')(1 + p p'' / (2 p'^2)), inside the unit disc
// where the step works on p itself.
template <class Evaluation>
void test_classical_steps()
{
   std::vector<double> p{1, -6, 0, 8}; // 8x^3 - 6x + 1, with roots sin 10, sin 50 and -sin 70 degrees
   for(double x : {0.2, 0.6, -0.8, 0.9})
   {
      double f = 8 * x * x * x - 6 * x + 1, df = 24 * x * x - 6, ddf = 48 * x;
      detail::series_stepper<double, hc::vertex_layers, Evaluation> newton(0, 3), chebyshev(1, 3);
      std::complex<double> x0{x};
      double expected = x - f / df;
      CHECK_LE(std::abs(newton.correction(p.cbegin(), p.cend(), x0) + x0 - expected),
               8 * std::numeric_limits<double>::epsilon());
      expected = x - (f / df) * (1 + f * ddf / (2 * df * df));
      CHECK_LE(std::abs(chebyshev.correction(p.cbegin(), p.cend(), x0) + x0 - expected),
               8 * std::numeric_limits<double>::epsilon());
   }
}

// One step from root + delta for two deltas: the error falls like delta^(N + 2).
template <class Truncation, class Evaluation>
void test_convergence_order()
{
   using Real = boost::multiprecision::cpp_bin_float_100;
   using Complex = boost::multiprecision::cpp_complex_100;
   // Wallis's cubic has its real root outside the unit disc, where the step works on the reversed polynomial;
   // 8x^3 - 6x + 1 has one inside it.
   std::vector<std::vector<Real> > polynomials{{-5, -2, 0, 1}, {1, -6, 0, 8}, {-Real{1} / 2, 1, 0, 0, 0, 1}};
   std::vector<Real> starts{Real{2}, Real{"0.17"}, Real{"0.47"}};
   for(std::size_t j = 0; j < polynomials.size(); ++j)
   {
      std::vector<Real> const& p = polynomials[j];
      std::size_t const degree = p.size() - 1;
      detail::series_stepper<Real, Truncation, Evaluation> reference(4, degree);
      Complex root = reference.refine(p.cbegin(), p.cend(), Complex{starts[j]});
      CHECK_LE(Real{abs(detail::horner(p.cbegin(), p.cend(), root))}, Real{1e-90});
      for(unsigned N = 0; N < 6; ++N)
      {
         detail::series_stepper<Real, Truncation, Evaluation> stepper(N, degree);
         Real delta1{"1e-3"}, delta2{"1e-4"};
         auto r1 = stepper.step(p.cbegin(), p.cend(), root + delta1);
         auto r2 = stepper.step(p.cbegin(), p.cend(), root + delta2);
         CHECK_TRUE(r1.outcome == detail::step_outcome::moved);
         CHECK_TRUE(r2.outcome == detail::step_outcome::moved);
         Real e1 = abs(r1.x - root), e2 = abs(r2.x - root);
         Real order = log(e1 / e2) / log(delta1 / delta2);
         CHECK_LE(abs(order - Real(N + 2)), Real{"0.3"});
      }
   }
}

// refine converges to a root from a nearby start, real or complex.
void test_refine()
{
   detail::series_stepper<double, hc::vertex_layers, hc::direct_sum> stepper(2, 3);
   std::vector<double> const wallis{-5, -2, 0, 1};
   auto const before = stepper.iterations();
   std::complex<double> root = stepper.refine(wallis.cbegin(), wallis.cend(), std::complex<double>{2});
   CHECK_ULP_CLOSE(2.0945514815423265915, root.real(), 2);
   CHECK_LE(stepper.iterations() - before, std::uintmax_t(4));
   // The complex pair -1.0472757407711633 +- 1.1359398106897... i.
   root = stepper.refine(wallis.cbegin(), wallis.cend(), std::complex<double>{-1, 1});
   CHECK_LE(std::abs(detail::horner(wallis.cbegin(), wallis.cend(), root)),
            32 * std::numeric_limits<double>::epsilon());
   CHECK_LE(std::abs(root + std::conj(root) + 2.0945514815423265915), 8 * std::numeric_limits<double>::epsilon());
   // From the paper's failed start x = 0 the iterates stay real and stall near the critical point -sqrt(2/3), where |p|
   // is least on the real line; off the axis the damped steps descend to a root.
   root = stepper.refine(wallis.cbegin(), wallis.cend(), std::complex<double>{0, 0.5});
   CHECK_LE(std::abs(detail::horner(wallis.cbegin(), wallis.cend(), root)),
            64 * std::numeric_limits<double>::epsilon());
}

// The whole solver: the cases of test_polynomial_roots.cpp, held to the same acceptance test.

// |p(z)| / sum |p_i| |z|^i, from the reversed polynomial in 1/z when |z| > 1.
double backward_error(std::vector<double> const& p, std::complex<double> z)
{
   std::size_t n = p.size() - 1;
   bool reversed = std::abs(z) > 1;
   std::complex<double> x = reversed ? 1.0 / z : z;
   std::complex<double> value = reversed ? p[0] : p[n];
   double scale = std::abs(value);
   for(std::size_t i = 1; i <= n; ++i)
   {
      double c = reversed ? p[i] : p[n - i];
      value = value * x + c;
      scale = scale * std::abs(x) + std::abs(c);
   }
   return std::abs(value) / (std::max)(scale, (std::numeric_limits<double>::min)());
}

void check_residuals(std::vector<double> const& p, std::vector<std::complex<double> > const& roots,
                     double tolerance = 1e-12)
{
   CHECK_EQUAL(roots.size() + 1, p.size());
   for(auto root : roots)
   {
      CHECK_TRUE(std::isfinite(root.real()));
      CHECK_TRUE(std::isfinite(root.imag()));
      CHECK_LE(backward_error(p, root), tolerance);
   }
}

std::vector<double> polynomial_from_real_roots(std::vector<double> const& roots)
{
   std::vector<double> p(1, 1);
   for(double root : roots)
   {
      std::vector<double> next(p.size() + 1);
      for(std::size_t i = 0; i < p.size(); ++i)
      {
         next[i] -= root * p[i];
         next[i + 1] += p[i];
      }
      p.swap(next);
   }
   return p;
}

// The Chebyshev polynomial T_n in the monomial basis.
std::vector<double> chebyshev(int n)
{
   std::vector<double> a{1}, b{0, 1};
   for(int k = 1; k < n; ++k)
   {
      std::vector<double> c(b.size() + 1, 0.0);
      for(std::size_t i = 0; i < b.size(); ++i)
         c[i + 1] += 2 * b[i];
      for(std::size_t i = 0; i < a.size(); ++i)
         c[i] -= a[i];
      a.swap(b);
      b.swap(c);
   }
   return b;
}

// The polynomial with the given roots, each repeated its multiplicity times.
std::vector<double> polynomial_from_multiple_roots(std::vector<std::pair<double, int> > const& roots)
{
   std::vector<double> listed;
   for(auto const& root : roots)
      std::fill_n(std::back_inserter(listed), root.second, root.first);
   return polynomial_from_real_roots(listed);
}

// Test polynomials from the literature on polynomial root finding.

// The Mandelbrot polynomial p_k, with p_0 = 1 and p_{j+1} = z p_j^2 + 1, of degree 2^k - 1, from the tests of
// D. A. Bini and G. Fiorentino, "Design, analysis, and implementation of a multiprecision polynomial rootfinder",
// Numer. Algorithms 23 (2000), 127-173. Its roots are the centres c != 0 of the components of the Mandelbrot set whose
// period divides k + 1, so it has one real root fewer than there are real centres of those periods: 7 for k = 5, 9 for
// k = 6 and 19 for k = 7. Its coefficients are exact in double up to k = 6.
template <class Real>
std::vector<Real> mandelbrot(int k)
{
   std::vector<Real> p{1};
   for(int j = 0; j < k; ++j)
   {
      // z p^2 + 1.
      std::vector<Real> next(2 * p.size());
      for(std::size_t i = 0; i < p.size(); ++i)
      {
         auto add_term = [&](Real const& c, Real const& sum) -> Real { return sum + p[i] * c; };
         std::transform(p.cbegin(), p.cend(), next.begin() + i + 1, next.begin() + i + 1, add_term);
      }
      next[0] = 1;
      p.swap(next);
   }
   return p;
}

// The truncated exponential, sum_k z^k / k!, from K.-C. Toh and L. N. Trefethen, "Pseudozeros of polynomials and
// pseudospectra of companion matrices", Numer. Math. 68 (1994), 403-425. Its coefficients span 158 orders of magnitude
// at degree 100.
std::vector<double> truncated_exponential(int n)
{
   std::vector<double> p(n + 1);
   std::iota(p.begin(), p.end(), 0.0);
   p[0] = 1;
   auto next_term = [](double term, double k) { return term / k; };
   std::partial_sum(p.begin(), p.end(), p.begin(), next_term);
   return p;
}

// The Laguerre polynomial L_n, sum_k (-1)^k binomial(n, k) z^k / k!. Its roots are real and positive, but its
// coefficients span many orders of magnitude, and rounding them to double makes some of the roots of L_40 complex.
std::vector<double> laguerre(int n)
{
   std::vector<double> p(n + 1);
   std::iota(p.begin(), p.end(), 0.0);
   p[0] = 1;
   auto next_term = [n](double term, double k) { return -term * (n - k + 1) / (k * k); };
   std::partial_sum(p.begin(), p.end(), p.begin(), next_term);
   return p;
}

// Mignotte's polynomial z^n - 2 (a z - 1)^2, whose two real roots near 1 / a are about sqrt(2) a^(-(n + 2) / 2) apart,
// close to the least separation possible, as in the tests of R. Imbach, V. Y. Pan and C. Yap, "Implementation of a
// near-optimal complex root clustering algorithm", arXiv:1806.10584.
std::vector<double> mignotte(int n, double a)
{
   std::vector<double> p(n + 1);
   p[0] = -2;
   p[1] = 4 * a;
   p[2] = -2 * a * a;
   p[n] = 1;
   return p;
}

// Kameny's polynomial (c^2 z^2 - 3)^2 + c^2 z^9, from Bini and Fiorentino (above): two real roots near -sqrt(3) / c,
// about 7 c^(-9/2) apart, a complex pair near sqrt(3) / c with imaginary parts of that order, and five more roots, one
// of them real.
std::vector<double> kameny(double c)
{
   std::vector<double> p(10);
   p[0] = 9;
   p[2] = -6 * c * c;
   p[4] = c * c * c * c;
   p[9] = c * c;
   return p;
}

// The test polynomials from the literature other than the Mandelbrot polynomials, at moderate degree. Besides those
// above, the multiple roots (x - 1)^20 (x - 2)^15 (x - 3)^10 (x - 4)^5 and (x - 0.9)^18 (x - 1)^10 (x - 1.1)^16, from
// Sections 4.6 and 3.6.2 of Z. Zeng, "Computing multiple roots of inexact polynomials", Math. Comp. 74 (2005), 869-903,
// and from Table 2 of J. L. Aurentz, T. Mach, R. Vandebril and D. S. Watkins, "Fast and backward stable computation of
// roots of polynomials", SIAM J. Matrix Anal. Appl. 36 (2015), 942-973, the reverse Wilkinson polynomial, with roots
// 1, 1/2, ..., 1/20, and the roots 2^k - 3, k = -10 ... 9, which crowd towards -3.
std::vector<std::vector<double> > literature_polynomials()
{
   std::vector<int> integers(20);
   std::iota(integers.begin(), integers.end(), 1);
   std::vector<double> reciprocals(integers.size());
   auto reciprocal = [](int k) { return 1.0 / k; };
   std::transform(integers.cbegin(), integers.cend(), reciprocals.begin(), reciprocal);
   std::vector<double> shifted(integers.size());
   auto shifted_power = [](int k) { return std::ldexp(1.0, k - 11) - 3; };
   std::transform(integers.cbegin(), integers.cend(), shifted.begin(), shifted_power);
   return {truncated_exponential(20), truncated_exponential(50), laguerre(20), laguerre(40),
           mignotte(10, 10), mignotte(14, 10), mignotte(20, 10),
           kameny(10), kameny(1e2), kameny(1e3), kameny(1e4),
           polynomial_from_multiple_roots({{1, 20}, {2, 15}, {3, 10}, {4, 5}}),
           polynomial_from_multiple_roots({{0.9, 18}, {1, 10}, {1.1, 16}}),
           polynomial_from_real_roots(reciprocals), polynomial_from_real_roots(shifted)};
}

// The face layers have binomial(N + n - 1, N) terms, so the high degree cases are run for vertex layers only.
template <class Strategy, class Truncation, class Evaluation>
void test_solver(unsigned order, bool high_degree)
{
   auto solve = [order](std::vector<double> const& p)
   {
      std::vector<std::complex<double> > roots;
      boost::math::tools::polynomial_roots_hyper_catalan<Strategy, Truncation, Evaluation>(
         p.begin(), p.end(), std::back_inserter(roots), order);
      return roots;
   };
   const double eps = std::numeric_limits<double>::epsilon();

   check_residuals({1, 0, 1}, solve({1, 0, 1}));
   check_residuals({-1, 1}, solve({-1, 1}));
   CHECK_TRUE(solve({3}).empty());

   std::vector<double> with_zero_roots{0, 0, -2, 1};
   auto zero_roots = solve(with_zero_roots);
   check_residuals(with_zero_roots, zero_roots);
   CHECK_EQUAL(std::count(zero_roots.begin(), zero_roots.end(), std::complex<double>{0, 0}), std::ptrdiff_t{2});
   CHECK_EQUAL(solve({0, 0, 5}).size(), std::size_t{2});

   std::mt19937_64 generator(0x5eed);
   std::uniform_real_distribution<double> distribution(-2, 2);
   auto uniform = [&]() { return distribution(generator); };
   for(unsigned degree = 2; degree <= 32; ++degree)
   {
      std::vector<double> known(degree);
      std::generate(known.begin(), known.end(), uniform);
      auto p = polynomial_from_real_roots(known);
      check_residuals(p, solve(p));
   }

   std::normal_distribution<double> normal;
   auto standard_normal = [&]() { return normal(generator); };
   for(unsigned degree : {5u, 12u, 25u})
   {
      std::vector<double> kac(degree + 1);
      std::generate(kac.begin(), kac.end(), standard_normal);
      check_residuals(kac, solve(kac), 16 * double(degree) * eps);
   }
   if(high_degree)
   {
      std::vector<double> roots_of_unity(257);
      roots_of_unity.front() = -1;
      roots_of_unity.back() = 1;
      check_residuals(roots_of_unity, solve(roots_of_unity), 2e-8);
      std::vector<double> kac(301);
      std::generate(kac.begin(), kac.end(), standard_normal);
      check_residuals(kac, solve(kac));
   }

   // Wilkinson's polynomial of degree 15: every root found once.
   std::vector<double> integers(15);
   for(std::size_t i = 0; i < integers.size(); ++i)
      integers[i] = double(i + 1);
   auto wilkinson = solve(polynomial_from_real_roots(integers));
   CHECK_EQUAL(wilkinson.size(), integers.size());
   std::vector<int> found(integers.size() + 1, 0);
   for(auto z : wilkinson)
   {
      long k = std::lround(z.real());
      CHECK_LE(std::abs(z - std::complex<double>{double(k), 0}), 1e-4);
      if(k >= 1 && k <= long(integers.size()))
         ++found[k];
   }
   for(std::size_t k = 1; k <= integers.size(); ++k)
      CHECK_EQUAL(found[k], 1);

   // A close pair is not merged.
   auto close = solve(polynomial_from_real_roots({1, 1 + 1e-5, -2}));
   std::vector<double> close_real;
   for(auto z : close)
      close_real.push_back(z.real());
   std::sort(close_real.begin(), close_real.end());
   CHECK_EQUAL(close.size(), std::size_t{3});
   CHECK_LE(std::abs(close_real[1] - 1), 1e-9);
   CHECK_LE(std::abs(close_real[2] - (1 + 1e-5)), 1e-9);

   // Roots spanning many orders of magnitude, prod (z - 10^-k): each to nearly full relative precision.
   std::vector<double> scales;
   for(int k = 1; k <= 12; ++k)
      scales.push_back(std::pow(10.0, -k));
   auto graded = solve(polynomial_from_real_roots(scales));
   CHECK_EQUAL(graded.size(), scales.size());
   for(double r : scales)
   {
      double nearest = std::numeric_limits<double>::infinity();
      for(auto z : graded)
         nearest = (std::min)(nearest, std::abs(z - r) / r);
      CHECK_LE(nearest, 1e-10);
   }

   // A cluster, and multiple roots of every kind: each root passes the acceptance test.
   std::vector<double> cluster{1, 0, 8, 0, 28, 0, 56, 0, 70, 0, 56, 0, 28, 0, 8, 0, 1};
   check_residuals(cluster, solve(cluster), 16 * 16 * eps);
   for(int m = 2; m <= 6; ++m)
      for(double c : {0.25, 1.0, 3.0})
      {
         std::vector<double> factors[3] = {{-c, 1}, {c, 0, 1}, {c, -1, 1}};
         for(auto const& factor : factors)
         {
            std::vector<double> p(1, 1);
            for(int i = 0; i < m; ++i)
            {
               std::vector<double> next(p.size() + factor.size() - 1);
               for(std::size_t j = 0; j < p.size(); ++j)
                  for(std::size_t k = 0; k < factor.size(); ++k)
                     next[j + k] += p[j] * factor[k];
               p.swap(next);
            }
            check_residuals(p, solve(p), 16 * double(p.size() - 1) * eps);
         }
      }

   // Chebyshev polynomials: from about T_40 in double the roots near +-1 are closer than Horner's scheme can tell
   // apart, so merging copies leaves too few and the fallback runs. Each root must pass the acceptance test, and every
   // root must be real (the test of whether a real point is a root, below, must not turn real roots into conjugate
   // pairs): up to T_40, and beyond for deflation, whose fallback the compensated polish lets find each root of the
   // cluster. The seeds' fallback starts afresh, by Horner's scheme, and can find one root twice.
   for(int n : {30, 40, 50, 60})
   {
      auto t = chebyshev(n);
      auto roots = solve(t);
      check_residuals(t, roots, 16 * double(n) * eps);
      if(n <= 40 || std::is_same<Strategy, hc::deflation>::value)
         CHECK_EQUAL(std::count_if(roots.cbegin(), roots.cend(), is_complex),
                     std::ptrdiff_t{0});
   }

   // (z - 1)^4 + 2^-51 has no real roots: four at 1 + 1.45e-4 exp(i pi (2k + 1) / 4). Near 1 the rounding error in
   // evaluating it in double is up to twice its value, so the region where the backward error is acceptable is wider
   // than the cluster. On the real axis the polynomial is positive, with its minimum 2^-51 at 1, and is computed as
   // zero nearby: deflation, seeded there, used to take such points as two real roots and then the rest of the cluster
   // collapsed, all within 6e-5 of 1. A real point is a root only if the polynomial changes sign around it, so every
   // strategy must return two conjugate pairs, not collapsed onto the centre of the cluster.
   std::vector<double> perturbed{1.0000000000000004, -4, 6, -4, 1};
   auto no_real = solve(perturbed);
   check_residuals(perturbed, no_real);
   auto in_upper_half = [](std::complex<double> z) { return z.imag() > 0; };
   auto in_lower_half = [](std::complex<double> z) { return z.imag() < 0; };
   auto upper = std::count_if(no_real.cbegin(), no_real.cend(), in_upper_half);
   auto lower = std::count_if(no_real.cbegin(), no_real.cend(), in_lower_half);
   CHECK_EQUAL(upper, std::ptrdiff_t{2});
   CHECK_EQUAL(lower, std::ptrdiff_t{2});
   for(auto z : no_real)
      CHECK_LE(3e-5, std::abs(z - 1.0));

   // The test polynomials from the literature: every root passes the acceptance test. The Mandelbrot polynomial p_5 and
   // Mignotte's and Kameny's polynomials have exact coefficients, so their real roots are known, and every strategy
   // returns them as real. Only the accuracy of the default and of newton_polygon_seeds is checked (in test_polish):
   // deflation can still find one root twice and miss another, by 0.034, on the roots 2^j - 3, with the Geode
   // evaluation at order 2, or with -mfma -ffp-contract=fast on x86-64, the face layers at order 3.
   auto literature = literature_polynomials();
   literature.push_back(mandelbrot<double>(5));
   literature.push_back(mandelbrot<double>(6));
   if(high_degree)
   {
      literature.push_back(mandelbrot<double>(7));
      literature.push_back(truncated_exponential(100));
   }
   for(auto const& p : literature)
      check_residuals(p, solve(p), 16 * double(p.size() - 1) * eps);
   auto real_roots = [&](std::vector<double> const& p)
   {
      auto roots = solve(p);
      return std::count_if(roots.cbegin(), roots.cend(), is_real);
   };
   CHECK_EQUAL(real_roots(mandelbrot<double>(5)), std::ptrdiff_t{7});
   for(int n : {10, 14, 20})
      CHECK_EQUAL(real_roots(mignotte(n, 10)), std::ptrdiff_t{4});
   for(double c : {10.0, 1e2, 1e3, 1e4})
      CHECK_EQUAL(real_roots(kameny(c)), std::ptrdiff_t{3});

   // The paper's examples. Wallis's cubic: the real root and a conjugate pair.
   auto wallis = solve({-5, -2, 0, 1});
   check_residuals({-5, -2, 0, 1}, wallis, 4 * eps);
   CHECK_EQUAL(std::count_if(wallis.cbegin(), wallis.cend(), is_real), std::ptrdiff_t{1});
   for(auto z : wallis)
      if(z.imag() == 0)
         CHECK_ULP_CLOSE(2.0945514815423265915, z.real(), 2);
   // 8x^3 - 6x + 1 = 0 is sin(3 theta) = 1/2: the roots are sin 10, sin 50 and -sin 70 degrees.
   auto trisection = solve({1, -6, 0, 8});
   CHECK_EQUAL(trisection.size(), std::size_t{3});
   const double degree = 3.14159265358979323846 / 180;
   for(double angle : {10.0, 50.0, -70.0})
   {
      double nearest = std::numeric_limits<double>::infinity();
      for(auto z : trisection)
         nearest = (std::min)(nearest, std::abs(z - std::sin(angle * degree)));
      CHECK_LE(nearest, 4 * eps);
   }
   // Eisenstein's quintic x^5 + x - t = 0, Section 9: x = sum_m (5m)! (-1)^m t^(4m+1) / ((4m+1)! m!).
   for(double t : {0.05, 0.2, 0.4})
   {
      double series = 0, term = t;
      for(int m = 0; m < 60; ++m)
      {
         series += term;
         // term(m+1) / term(m) = -t^4 (5m+1)...(5m+5) / ((4m+2)...(4m+5) (m+1)).
         double ratio = -t * t * t * t / (m + 1);
         for(int i = 1; i <= 5; ++i)
            ratio *= 5 * m + i;
         for(int i = 2; i <= 5; ++i)
            ratio /= 4 * m + i;
         term *= ratio;
      }
      auto quintic = solve({-t, 1, 0, 0, 0, 1});
      CHECK_EQUAL(quintic.size(), std::size_t{5});
      double nearest = std::numeric_limits<double>::infinity();
      for(auto z : quintic)
         nearest = (std::min)(nearest, std::abs(z - series));
      CHECK_LE(nearest, 4 * eps * series);
   }

   // Any input iterators, and any output iterator: here pointers, with the end of the output returned. (x - 1)(x - 2).
   const double array_coefficients[] = {2, -3, 1};
   std::complex<double> from_array[2];
   std::complex<double>* end = boost::math::tools::polynomial_roots_hyper_catalan<Strategy, Truncation, Evaluation>(
      std::begin(array_coefficients), std::end(array_coefficients), from_array, order);
   CHECK_EQUAL(end - from_array, std::ptrdiff_t{2});
   for(auto z : from_array)
      CHECK_LE((std::min)(std::abs(z - 1.0), std::abs(z - 2.0)), 16 * eps);
   // A single-pass input range.
   std::istringstream text("2 -3 1");
   std::vector<std::complex<double> > from_stream;
   boost::math::tools::polynomial_roots_hyper_catalan<Strategy, Truncation, Evaluation>(
      std::istream_iterator<double>(text), std::istream_iterator<double>(), std::back_inserter(from_stream), order);
   CHECK_EQUAL(from_stream.size(), std::size_t{2});
#ifdef __cpp_lib_span
   std::span<const double> span_coefficients(array_coefficients);
   std::vector<std::complex<double> > from_span;
   boost::math::tools::polynomial_roots_hyper_catalan<Strategy, Truncation, Evaluation>(
      span_coefficients.begin(), span_coefficients.end(), std::back_inserter(from_span), order);
   CHECK_EQUAL(from_span.size(), std::size_t{2});
#endif

   CHECK_THROW(solve({0, 0}), std::domain_error);
   CHECK_THROW(solve({1, std::numeric_limits<double>::infinity()}), std::domain_error);
}

template <class Strategy, class Truncation, class Evaluation>
void test_solver_multiprecision(unsigned order)
{
   using T = boost::multiprecision::cpp_bin_float_50;
   using C = boost::multiprecision::cpp_complex_50;
   T eps = std::numeric_limits<T>::epsilon();
   auto backward = [](std::vector<T> const& p, C z)
   {
      return T{boost::math::tools::polynomial_roots_detail::scaled_residual(p, z)};
   };
   std::vector<T> two{-2, 0, 1};
   std::vector<C> roots;
   boost::math::tools::polynomial_roots_hyper_catalan<Strategy, Truncation, Evaluation>(two.begin(), two.end(),
                                                                                      std::back_inserter(roots), order);
   CHECK_EQUAL(roots.size(), std::size_t{2});
   for(auto const& z : roots)
   {
      CHECK_LE(T{abs(abs(z.real()) - sqrt(T{2}))}, 4 * eps * sqrt(T{2}));
      CHECK_LE(T{abs(z.imag())}, 4 * eps);
   }
   // A type with expression templates on.
   using D = boost::multiprecision::cpp_dec_float_50;
   std::vector<D> two_dec{-2, 0, 1};
   std::vector<boost::math::tools::detail::complex_from_real_t<D> > dec_roots;
   boost::math::tools::polynomial_roots_hyper_catalan<Strategy, Truncation, Evaluation>(
      two_dec.begin(), two_dec.end(), std::back_inserter(dec_roots), order);
   for(auto const& z : dec_roots)
      CHECK_LE(D{abs(abs(z.real()) - sqrt(D{2}))}, 16 * std::numeric_limits<D>::epsilon());

   std::mt19937_64 generator(0xbee5);
   std::normal_distribution<double> normal;
   auto standard_normal = [&]() { return T{normal(generator)}; };
   std::vector<T> kac(21);
   std::generate(kac.begin(), kac.end(), standard_normal);
   std::vector<T> repeated{2, -3, 0, 1}; // (x - 1)^2 (x + 2)
   for(auto const& p : {kac, repeated})
   {
      std::vector<C> r;
      boost::math::tools::polynomial_roots_hyper_catalan<Strategy, Truncation, Evaluation>(p.begin(), p.end(),
                                                                                         std::back_inserter(r), order);
      CHECK_EQUAL(r.size() + 1, p.size());
      for(auto const& z : r)
         CHECK_LE(backward(p, z), T(16 * (p.size() - 1)) * eps);
   }
}

template <class Strategy, class Truncation, class Evaluation>
void test_solver_combination(bool high_degree)
{
   for(unsigned order : {0u, 1u, 2u, 3u})
      test_solver<Strategy, Truncation, Evaluation>(order, high_degree && order == 2);
   test_solver_multiprecision<Strategy, Truncation, Evaluation>(3);
}

// Lengthened steps (see series_stepper::extend). Near the origin the truncated exponential behaves like e^z, on which
// every Newton step is -1, while its roots lie between 0.28 n and n: without them the search crawled, every refine at
// degree 50 taking its 64 steps (78 per root), and the deflated roots were then poor enough to need the fallback. And
// not in the polish: Kameny's polynomial with c = 1000 has a pair of real roots 2e-13 apart, which looks like a double
// root from deflation's candidates either side of it, and lengthened steps took both to the same root, again needing
// the fallback.
// The lengthening is triggered by m alone: at order 3 the series step covers only 2% of the distance to the truncated
// exponential's roots yet cuts |p| eightfold, so a test on that missed it.
void test_lengthened_steps()
{
   // The number of roots found, the series steps taken and whether the fallback ran.
   struct outcome
   {
      std::size_t roots;
      std::uintmax_t iterations;
      bool fell_back;
   };
   auto solve = [](std::vector<double> const& p, unsigned order)
   {
      std::vector<std::complex<double> > roots;
      auto const result = detail::solve<hc::deflation, hc::vertex_layers, hc::direct_sum>(
         p.cbegin(), p.cend(), std::back_inserter(roots), order, boost::math::tools::compensated_polish());
      return outcome{roots.size(), result.iterations, result.fell_back};
   };
   for(unsigned order : {0u, 1u, 2u, 3u})
   {
      auto const exponential = solve(truncated_exponential(50), order);
      CHECK_EQUAL(exponential.roots, std::size_t{50});
      CHECK_LE(double(exponential.iterations) / 50, 20.0);
      CHECK_EQUAL(exponential.fell_back, false);
   }
   auto const pair = solve(kameny(1000), 1);
   CHECK_EQUAL(pair.roots, std::size_t{9});
   CHECK_EQUAL(pair.fell_back, false);
}

// The compensated polish, the default, finds the roots of ill-conditioned polynomials about as accurately as the
// precision allows, where Horner's scheme leaves them only as accurate as its rounding noise: Wilkinson's of degree 15
// to 2.4e-7, T_20 and T_32 to 8e-12 and 5e-8, T_50 and T_64 to 3e-2 and 0.1, and the cluster of (z - 1)^4 + 2^-51 to
// 2e-5. The coefficients are exact in double, so the roots are known exactly, except for Wilkinson's of degree 20.
void test_polish()
{
   using boost::multiprecision::cpp_bin_float_50;
   const double eps = std::numeric_limits<double>::epsilon();
   auto solve = [](std::vector<double> const& p)
   {
      std::vector<std::complex<double> > roots;
      boost::math::tools::polynomial_roots_hyper_catalan(p.begin(), p.end(), std::back_inserter(roots));
      return roots;
   };
   auto by_real_part = [](auto const& a, auto const& b) { return a.real() < b.real(); };

   // Wilkinson's polynomial of degree 15, whose coefficients are below 2^53: the integers 1 ... 15.
   std::vector<double> integers(15);
   std::iota(integers.begin(), integers.end(), 1.0);
   auto wilkinson_polynomial = polynomial_from_real_roots(integers);
   auto wilkinson = solve(wilkinson_polynomial);
   CHECK_EQUAL(wilkinson.size(), integers.size());
   std::sort(wilkinson.begin(), wilkinson.end(), by_real_part);
   for(std::size_t i = 0; i < (std::min)(wilkinson.size(), integers.size()); ++i)
      CHECK_LE(std::abs(wilkinson[i] - integers[i]), 4 * eps * integers[i]);

   // T_n: cos((2k - 1) pi / (2n)), k = 1 ... n, each found once. From about T_40 the roots near +-1 are closer than
   // Horner's scheme can tell apart (at T_64 every solver's error there was about 0.1); the compensated scheme resolves
   // T_62 ... T_65's to about 1e-11. With -ffp-contract=fast, T_62 and T_64 once returned a root twice and missed one,
   // and T_65 one 6e-3 out, from how the fallback dealt with copies (see finish_roots).
   for(int n : {20, 32, 50, 62, 64, 65})
   {
      auto roots = solve(chebyshev(n));
      CHECK_EQUAL(roots.size(), std::size_t(n));
      std::sort(roots.begin(), roots.end(), by_real_part);
      double tolerance = n <= 50 ? 4 * eps : 1e-10;
      for(int k = 1; k <= (std::min)(int(roots.size()), n); ++k)
      {
         // Descending in k, so the k-th largest root.
         double exact{cos(boost::math::constants::pi<cpp_bin_float_50>() * (2 * k - 1) / (2 * n))};
         CHECK_LE(std::abs(roots[n - k] - exact), tolerance);
      }
   }

   // (z - 1)^4 + 2^-51: 1 + 2^(-51/4) exp(i pi (2k + 1) / 4), k = 0 ... 3.
   std::vector<double> perturbed{1 + std::ldexp(1.0, -51), -4, 6, -4, 1};
   auto cluster = solve(perturbed);
   CHECK_EQUAL(cluster.size(), std::size_t{4});
   for(auto z : cluster)
   {
      double nearest = std::numeric_limits<double>::infinity();
      for(int k = 0; k < 4; ++k)
      {
         cpp_bin_float_50 angle = boost::math::constants::pi<cpp_bin_float_50>() * (2 * k + 1) / 4;
         cpp_bin_float_50 radius = pow(cpp_bin_float_50{2}, cpp_bin_float_50{-51} / 4);
         double real{1 + radius * cos(angle)}, imag{radius * sin(angle)};
         nearest = (std::min)(nearest, std::abs(z - std::complex<double>{real, imag}));
      }
      CHECK_LE(nearest, 4 * eps);
   }

   // The same for Wilkinson's polynomial in cpp_bin_float_50, which has no fused multiply-add.
   using C = boost::multiprecision::cpp_complex_50;
   std::vector<cpp_bin_float_50> wide(wilkinson_polynomial.begin(), wilkinson_polynomial.end());
   std::vector<C> wide_roots;
   boost::math::tools::polynomial_roots_hyper_catalan(wide.begin(), wide.end(), std::back_inserter(wide_roots));
   CHECK_EQUAL(wide_roots.size(), integers.size());
   std::sort(wide_roots.begin(), wide_roots.end(), by_real_part);
   for(std::size_t i = 0; i < (std::min)(wide_roots.size(), integers.size()); ++i)
      CHECK_LE(cpp_bin_float_50{abs(wide_roots[i] - C{integers[i]})},
               4 * std::numeric_limits<cpp_bin_float_50>::epsilon() * integers[i]);

   // Wilkinson's polynomial of degree 20, whose rounded coefficients move its roots, against the roots of the same
   // coefficients in 50 digits: every one must be found (with Horner's scheme in the fallback, one root came out twice
   // and a neighbour not at all).
   std::vector<double> twenty(20);
   std::iota(twenty.begin(), twenty.end(), 1.0);
   auto wilkinson_20 = polynomial_from_real_roots(twenty);
   auto roots_20 = solve(wilkinson_20);
   CHECK_EQUAL(roots_20.size(), twenty.size());
   std::vector<cpp_bin_float_50> wide_20(wilkinson_20.begin(), wilkinson_20.end());
   std::vector<C> exact_20;
   boost::math::tools::polynomial_roots_hyper_catalan(wide_20.begin(), wide_20.end(), std::back_inserter(exact_20));
   for(auto const& w : exact_20)
   {
      std::complex<double> root(static_cast<double>(w.real()), static_cast<double>(w.imag()));
      double nearest = std::numeric_limits<double>::infinity();
      for(auto const& z : roots_20)
         nearest = (std::min)(nearest, std::abs(z - root));
      CHECK_LE(nearest, 4 * eps * std::abs(root));
   }

   // Horner's scheme: less accurate, but every root still passes the acceptance test.
   std::vector<std::complex<double> > plain;
   boost::math::tools::polynomial_roots_hyper_catalan<hc::deflation, hc::vertex_layers, hc::direct_sum,
                                                      boost::math::tools::plain_polish>(
      wilkinson_polynomial.begin(), wilkinson_polynomial.end(), std::back_inserter(plain));
   check_residuals(wilkinson_polynomial, plain, 16 * 15 * eps);

   // The test polynomials from the literature, against the roots of the same coefficients in 50 digits: every root
   // found to within the tolerance, relative, and the real roots returned as real.
   auto check_against_wide = [&](auto const& solver, std::vector<double> const& p, double tolerance)
   {
      auto roots = solver(p);
      CHECK_EQUAL(roots.size() + 1, p.size());
      std::vector<cpp_bin_float_50> wide_p(p.begin(), p.end());
      std::vector<C> exact;
      boost::math::tools::polynomial_roots_hyper_catalan(wide_p.begin(), wide_p.end(), std::back_inserter(exact));
      for(auto const& w : exact)
      {
         std::complex<double> root(static_cast<double>(w.real()), static_cast<double>(w.imag()));
         auto closer = [&](double best, std::complex<double> z) { return (std::min)(best, std::abs(z - root)); };
         auto nearest = std::accumulate(roots.cbegin(), roots.cend(), std::numeric_limits<double>::infinity(), closer);
         CHECK_LE(nearest, tolerance * std::abs(root));
      }
      CHECK_EQUAL(std::count_if(roots.cbegin(), roots.cend(), is_real),
                  std::count_if(exact.cbegin(), exact.cend(), is_real));
      return roots;
   };
   for(auto const& p : literature_polynomials())
      check_against_wide(solve, p, 4 * eps);
   // The Mandelbrot polynomials p_5 and p_6 have exact coefficients, so their roots are those of the 50-digit solve.
   // The real roots of p_6 near -2 have condition numbers near 1e16, where the compensated scheme's error, about the
   // condition number times (2n eps)^2, is 3e-11; elsewhere it finds every root to 4 eps. And all 9 real roots are
   // real.
   check_against_wide(solve, mandelbrot<double>(5), 4 * eps);
   auto mandelbrot_6 = check_against_wide(solve, mandelbrot<double>(6), 1e-10);
   CHECK_EQUAL(std::count_if(mandelbrot_6.cbegin(), mandelbrot_6.cend(), is_real),
               std::ptrdiff_t{9});
   // newton_polygon_seeds, whose candidates are not every root, so that its fallback starts afresh, by the compensated
   // scheme too: with Horner's scheme there, the polish then took two roots to one and missed a neighbour, by up to
   // 0.55 on L_40, Zeng's polynomials, p_6 and the truncated exponential of degree 100.
   auto seeds = [](std::vector<double> const& p)
   {
      std::vector<std::complex<double> > roots;
      boost::math::tools::polynomial_roots_hyper_catalan<hc::newton_polygon_seeds>(
         p.begin(), p.end(), std::back_inserter(roots));
      return roots;
   };
   for(auto const& p : literature_polynomials())
      check_against_wide(seeds, p, 4 * eps);
   check_against_wide(seeds, mandelbrot<double>(6), 1e-10);
   check_against_wide(seeds, truncated_exponential(100), 4 * eps);
   // The coefficients of p_7, up to 3e21, are exact in 50 digits but not in double, where rounding them leaves as few
   // as one of its 19 real roots: in 50 digits every one is returned as real.
   auto wide_mandelbrot = mandelbrot<cpp_bin_float_50>(7);
   std::vector<C> mandelbrot_roots;
   boost::math::tools::polynomial_roots_hyper_catalan(wide_mandelbrot.begin(), wide_mandelbrot.end(),
                                                      std::back_inserter(mandelbrot_roots));
   CHECK_EQUAL(mandelbrot_roots.size(), std::size_t{127});
   CHECK_EQUAL(std::count_if(mandelbrot_roots.cbegin(), mandelbrot_roots.cend(), is_real),
               std::ptrdiff_t{19});
}

} // namespace

int main()
{
   test_tables();
   test_wallis_bootstrapping<hc::direct_sum>();
   test_wallis_bootstrapping<hc::geode_factorization>();
   test_forms_agree();
   test_classical_steps<hc::direct_sum>();
   test_classical_steps<hc::geode_factorization>();
   test_convergence_order<hc::vertex_layers, hc::direct_sum>();
   test_convergence_order<hc::vertex_layers, hc::geode_factorization>();
   test_convergence_order<face_layers, hc::direct_sum>();
   test_convergence_order<face_layers, hc::geode_factorization>();
   test_refine();

   test_solver_combination<hc::deflation, hc::vertex_layers, hc::direct_sum>(true);
   test_solver_combination<hc::deflation, hc::vertex_layers, hc::geode_factorization>(false);
   test_solver_combination<hc::deflation, face_layers, hc::direct_sum>(false);
   test_solver_combination<hc::deflation, face_layers, hc::geode_factorization>(false);
   test_solver_combination<hc::newton_polygon_seeds, hc::vertex_layers, hc::direct_sum>(true);
   test_solver_combination<hc::newton_polygon_seeds, hc::vertex_layers, hc::geode_factorization>(false);
   test_solver_combination<hc::newton_polygon_seeds, face_layers, hc::direct_sum>(false);
   test_solver_combination<hc::newton_polygon_seeds, face_layers, hc::geode_factorization>(false);
   // The defaults.
   std::vector<double> wallis{-5, -2, 0, 1};
   std::vector<std::complex<double> > defaults;
   boost::math::tools::polynomial_roots_hyper_catalan(wallis.begin(), wallis.end(), std::back_inserter(defaults));
   check_residuals(wallis, defaults, 4 * std::numeric_limits<double>::epsilon());
   test_lengthened_steps();
   test_polish();
   return boost::math::test::report_errors();
}
