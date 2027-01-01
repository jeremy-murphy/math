//  Copyright Nick Thompson 2026.
//  Copyright Jeremy W. Murphy 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)

#ifndef BOOST_MATH_TOOLS_DETAIL_POLYNOMIAL_ROOTS_POLISH_HPP
#define BOOST_MATH_TOOLS_DETAIL_POLYNOMIAL_ROOTS_POLISH_HPP

// What the polynomial root finders share: the Newton polygon, the evaluations by Horner's and the compensated Horner
// scheme, the polishes, the Aberth iteration, and the setup and ending of a root finder.

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/assert.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/tools/detail/complex_from_real.hpp>
#include <boost/math/special_functions/fpclassify.hpp>

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
#endif

BOOST_MATH_NAMESPACE_BEGIN namespace tools {
namespace polynomial_roots_detail {


template <class Real>
inline Real log2_abs(Real x)
{
   using std::abs;
   using std::log2;
   return x == 0 ? std::numeric_limits<Real>::infinity() : -log2(abs(x));
}

template <class Real>
struct hull_point
{
   std::size_t index;
   Real height;
};

template <class Real>
inline Real slope(hull_point<Real> const& a, hull_point<Real> const& b)
{
   return (b.height - a.height) / Real(b.index - a.index);
}

template <class Real>
std::vector<hull_point<Real> > lower_newton_hull(std::vector<Real> const& a)
{
   std::vector<hull_point<Real> > hull;
   hull.reserve(a.size());
   for(std::size_t j = 0; j < a.size(); ++j)
   {
      if(a[j] == 0)
         continue;
      hull_point<Real> p{j, log2_abs(a[j])};
      while(hull.size() >= 2 &&
            slope(hull[hull.size() - 2], hull.back()) >= slope(hull.back(), p))
         hull.pop_back();
      hull.push_back(p);
   }
   return hull;
}

// The Newton correction p(z)/p'(z). For |z| > 1 Horner would overflow at high degree, so it uses the
// reversed polynomial q(w) = w^n p(1/w), w = 1/z: p/p' = z / (n - w q'(w) / q(w)). Returns zero where
// p'(z) vanishes and p(z) does not, so callers take no step there.
template <class Coefficient, class Complex>
Complex newton_correction(std::vector<Coefficient> const& a, Complex z)
{
   using std::abs;
   using complex_type = Complex;
   using Real = detail::real_from_complex_t<Complex>;
   std::size_t n = a.size() - 1;
   if(abs(z) <= 1)
   {
      complex_type f(a[n]), df(0, 0);
      for(std::size_t i = n; i-- > 0;)
      {
         df = df * z + f;
         f = f * z + complex_type(a[i]);
      }
      if(f == complex_type(0, 0))
         return f;
      return df == complex_type(0, 0) ? complex_type(0, 0) : f / df;
   }
   complex_type w = Real(1) / z;
   complex_type q(a[0]), dq(0, 0);
   for(std::size_t i = 1; i <= n; ++i)
   {
      dq = dq * w + q;
      q = q * w + complex_type(a[i]);
   }
   if(q == complex_type(0, 0))
      return q;
   complex_type denominator = Real(n) - w * dq / q;
   return denominator == complex_type(0, 0) ? complex_type(0, 0) : z / denominator;
}

// All roots of the polynomial a by Aberth's method. Only the roots inside |z| <= interest are wanted
// (the default wants all): a root still moving well outside that disc after a sweep is a root of a
// truncated Taylor polynomial that the caller will discard, so it is frozen rather than iterated.
// |p(z)| / sum |a_i| |z|^i, the backward error of z as a root. For |z| > 1 the same ratio is formed from
// the reversed polynomial in w = 1/z, so that neither sum overflows.
template <class Coefficient, class Complex>
detail::real_from_complex_t<Complex> scaled_residual(std::vector<Coefficient> const& a, Complex z)
{
   using std::abs;
   using Real = detail::real_from_complex_t<Complex>;
   std::size_t n = a.size() - 1;
   bool reversed = abs(z) > 1;
   Complex x = reversed ? Complex(Real(1) / z) : z;
   Real ax = abs(x);
   Complex f(reversed ? a[0] : a[n]);
   Real scale = abs(f);
   for(std::size_t i = 1; i <= n; ++i)
   {
      Coefficient c = reversed ? a[i] : a[n - i];
      f = f * x + c;
      scale = scale * ax + abs(c);
   }
   return abs(f) / ((std::max)(scale, tools::min_value<Real>()));
}

// The largest backward error (see scaled_residual) at which a point is accepted as a root of a polynomial of degree n:
// 16 n eps.
template <class Real>
auto acceptable_residual(std::size_t n)
{
   return Real(Real(16) * Real(n) * tools::epsilon<Real>());
}

// The Aberth iteration on the polynomial a (see aberth_iteration), in place on the n starting points [roots, roots + n),
// of which those that [frozen, frozen + n) marks are frozen. A frozen root is no longer updated, but still repels the
// others. In the global iteration, stops(negligible, acceptable) says whether a root is frozen, given whether its step
// was negligible and whether it passes the acceptance test.
template <class Complex, class RandomIt, class FrozenIt, class Stops, class Correction, class Acceptable>
void aberth_sweeps(std::vector<Complex> const& a, detail::real_from_complex_t<Complex> interest, RandomIt roots,
                   FrozenIt frozen, Stops stops, Correction correction_at, Acceptable acceptable_at)
{
   using std::abs;
   using std::log2;
   using Real = detail::real_from_complex_t<Complex>;
   BOOST_MATH_ASSERT(a.size() == 1 || abs(a.back()) != 0);
   std::size_t n = a.size() - 1;
   if(n == 0)
      return;
   if(n == 1)
   {
      roots[0] = -a[0] / a[1];
      return;
   }
   Real eps = tools::epsilon<Real>();
   // A root whose last correction was negligible is frozen: it still repels the others but is no longer
   // updated. Each sweep then costs O(n * active) instead of O(n^2).
   const bool global = !(BOOST_MATH_NAMESPACE::isfinite)(interest);
   std::vector<Complex > last_acceptable(global ? n : 0);
   std::vector<char> has_acceptable(global ? n : 0, 0);
   std::vector<char> active(n);
   auto unfrozen = [](char const& f) { return char(!f); };
   std::transform(frozen, frozen + n, active.begin(), unfrozen);
   std::size_t remaining = std::count(active.cbegin(), active.cend(), char(1));
   // Simple roots converge in a few sweeps; a cluster of multiplicity m only linearly, at a rate of about
   // 1 - 1/m. The global fallback (no disc of interest) is what such clusters reach, so it gets a far
   // larger budget, which costs little because converged roots are frozen.
   unsigned max_iterations = 20 + static_cast<unsigned>(log2(Real(n)));
   if(!(BOOST_MATH_NAMESPACE::isfinite)(interest))
      max_iterations = 400 + static_cast<unsigned>(log2(Real(n)));
   for(unsigned iteration = 0; iteration < max_iterations && remaining; ++iteration)
   {
      for(std::size_t i = 0; i < n; ++i)
      {
         if(!active[i])
            continue;
         Complex newton = correction_at(roots[i]);
         // sum 1/(z_i - z_j) in real arithmetic: 1/d = conj(d)/|d|^2, without the library's slow
         // general-purpose complex division.
         Real repulsion_re = 0, repulsion_im = 0;
         Real xi = roots[i].real(), yi = roots[i].imag();
         for(std::size_t j = 0; j < n; ++j)
         {
            Real dx = xi - roots[j].real(), dy = yi - roots[j].imag();
            Real norm = dx * dx + dy * dy;
            if(j != i && norm > 0)
            {
               repulsion_re += dx / norm;
               repulsion_im -= dy / norm;
            }
         }
         Complex repulsion(repulsion_re, repulsion_im);
         Complex denominator = Real(1) - newton * repulsion;
         Complex correction = denominator == Complex(0, 0)
            ? newton : newton / denominator;
         // One non-finite root would poison every other root through the repulsion sum.
         if(!(BOOST_MATH_NAMESPACE::isfinite)(correction.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(correction.imag()))
            correction = newton;
         if(!(BOOST_MATH_NAMESPACE::isfinite)(correction.real()) || !(BOOST_MATH_NAMESPACE::isfinite)(correction.imag()))
            continue;
         roots[i] -= correction;
         // A root stops once its step is negligible. In the global fallback, which is where multiple roots
         // end up, a small step can be noise long before z is acceptable, so there stops decides, with the
         // backward-error test the caller accepts roots by; the last iterate that passed is kept in case the
         // noise carries the root out again.
         bool converged = abs(correction) <= Real(4) * eps * abs(roots[i]);
         if(global)
         {
            bool acceptable_now = acceptable_at(roots[i]);
            if(acceptable_now)
            {
               last_acceptable[i] = roots[i];
               has_acceptable[i] = 1;
            }
            converged = stops(converged, acceptable_now);
         }
         if(converged || (iteration >= 2 && abs(roots[i]) > Real(2) * interest))
         {
            active[i] = 0;
            --remaining;
         }
      }
      // Done once every root still moving lies well outside the disc of interest.
      if(iteration >= 2 && (BOOST_MATH_NAMESPACE::isfinite)(interest))
      {
         bool wanted_moving = false;
         for(std::size_t i = 0; i < n && !wanted_moving; ++i)
            wanted_moving = active[i] && abs(roots[i]) <= Real(1.25) * interest;
         if(!wanted_moving)
            break;
      }
   }
   if(global)
      for(std::size_t i = 0; i < n; ++i)
         if(has_acceptable[i] && !acceptable_at(roots[i]))
            roots[i] = last_acceptable[i];
}

// The Aberth iteration on the polynomial a, which has no exact zero coefficient at the top unless it is a constant,
// starting from the Newton polygon's circles. correction_at(z) gives the Newton correction p(z)/p'(z), and
// acceptable_at(z) whether z passes the acceptance test (see plain_polish) at which the global iteration stops.
template <class Complex, class Correction, class Acceptable>
std::vector<Complex> aberth_iteration(std::vector<Complex> const& a, detail::real_from_complex_t<Complex> interest,
                                      Correction correction_at, Acceptable acceptable_at)
{
   using std::abs;
   using std::log;
   using std::log2;
   using std::exp;
   using std::exp2;
   using std::fmod;
   using std::cos;
   using std::sin;
   using Real = detail::real_from_complex_t<Complex>;
   BOOST_MATH_ASSERT(a.size() == 1 || abs(a.back()) != 0);
   std::size_t n = a.size() - 1;
   Complex leading = a.back();
   Real log_leading = log(abs(leading));
   Real log_radius = -std::numeric_limits<Real>::infinity();
   for(std::size_t i = 0; i < n; ++i)
      if(a[i] != Complex(0, 0))
         log_radius = (std::max)(log_radius,
            (log(abs(a[i])) - log_leading) / Real(n - i));
   // Fujiwara's bound is far tighter than 1+max|a_i/a_n| for a
   // translated high-degree polynomial, and computing it logarithmically
   // prevents the initial circle itself from overflowing.
   Real radius = Real(2) * exp(log_radius);
   if(!(radius > 0) || !(BOOST_MATH_NAMESPACE::isfinite)(radius))
      radius = Real(1);
   Real pi = BOOST_MATH_NAMESPACE::constants::pi<Real>();
   std::vector<Complex > roots(n);
   std::vector<hull_point<Real> > polygon;
   for(std::size_t i = 0; i <= n; ++i)
      if(a[i] != Complex(0, 0))
      {
         hull_point<Real> p{i, -log2(abs(a[i]))};
         while(polygon.size() >= 2 &&
               slope(polygon[polygon.size() - 2], polygon.back()) >=
               slope(polygon.back(), p))
            polygon.pop_back();
         polygon.push_back(p);
      }
   std::size_t root_index = 0;
   for(std::size_t edge = 1; edge < polygon.size(); ++edge)
   {
      std::size_t count = polygon[edge].index - polygon[edge - 1].index;
      Real edge_radius = exp2(slope(polygon[edge - 1], polygon[edge]));
      if(!(edge_radius > 0) || !(BOOST_MATH_NAMESPACE::isfinite)(edge_radius))
         edge_radius = radius;
      for(std::size_t k = 0; k < count; ++k, ++root_index)
      {
         Real scramble = fmod(Real(root_index + 1) * Real(0.6180339887498948482), Real(1));
         Real angle = Real(2) * pi *
            (Real(k) + Real(0.25) + Real(edge) / Real(polygon.size()) +
             Real(0.2) * scramble) / Real(count);
         Real radial_jitter = Real(0.95) + Real(0.1) * scramble;
         roots[root_index] = radial_jitter * edge_radius *
            Complex(cos(angle), sin(angle));
      }
   }
   std::vector<char> const frozen(n, 0);
   auto stops = [](bool negligible, bool acceptable) { return negligible && acceptable; };
   aberth_sweeps(a, interest, roots.begin(), frozen.cbegin(), stops, correction_at, acceptable_at);
   return roots;
}

// The Aberth iteration on the polynomial a, by Horner's scheme.
template <class Complex>
std::vector<Complex> aberth(std::vector<Complex> a,
                           detail::real_from_complex_t<Complex> interest = std::numeric_limits<detail::real_from_complex_t<Complex> >::infinity())
{
   using std::abs;
   using Real = detail::real_from_complex_t<Complex>;
   // Without the exact zeros of the highest powers, which the iteration requires; the constant stays.
   auto nonzero = [](Complex const& c) { return abs(c) != 0; };
   a.erase(std::find_if(a.rbegin(), std::prev(a.rend()), nonzero).base(), a.end());
   auto correction = [&a](Complex const& z) { return newton_correction(a, z); };
   auto acceptable = [&a](Complex const& z)
   {
      return scaled_residual(a, z) <= acceptable_residual<Real>(a.size() - 1);
   };
   return aberth_iteration(a, interest, correction, acceptable);
}


// The radius n max(|p(z)|, eps sum |a_i| |z|^i) / |p'(z)| of a disc about z that contains a root of p:
// the Newton inclusion radius, floored at the rounding error of evaluating p, which is eps cond(z) |z|.
// Copies of one root found in overlapping sectors have overlapping discs; distinct roots have disjoint
// ones unless they are closer than the data can resolve. For |z| > 1 it uses the reversed polynomial
// q(w) = w^n p(1/w), w = 1/z, where p'(z) = z^(n-1) (n q - w q').
template <class Real, class Complex>
Real inclusion_radius(std::vector<Real> const& a, Complex z)
{
   using std::abs;
   using complex_type = Complex;
   std::size_t n = a.size() - 1;
   Real eps = tools::epsilon<Real>();
   bool reversed = abs(z) > 1;
   complex_type x = reversed ? complex_type(Real(1) / z) : z;
   Real ax = abs(x);
   complex_type f(reversed ? a[0] : a[n]), df(0, 0);
   Real scale = abs(f);
   for(std::size_t i = 1; i <= n; ++i)
   {
      Real c = reversed ? a[i] : a[n - i];
      df = df * x + f;
      f = f * x + c;
      scale = scale * ax + abs(c);
   }
   // In the reversed case f, df and scale are q(w), q'(w) and |z|^-n sum |a_i||z|^i, and |p'(z)| is
   // |z|^(n-1) |n q - w q'|, so the radius is |z| max(|q|, eps scale) / |n q - w q'|.
   Real derivative = reversed ? abs(Real(n) * f - x * df) : abs(df);
   Real numerator = (std::max)(Real(abs(f)), Real(eps * scale)) * (reversed ? Real(abs(z)) : Real(1));
   if(!(derivative > 0))
      return std::numeric_limits<Real>::infinity();
   return Real(n) * numerator / derivative;
}

// A value of the compensated Horner scheme for real coefficients at a complex point (S. Graillat and V. Menissier-Morain,
// "Accurate summation, dot product and polynomial evaluation in complex floating point arithmetic", Information and
// Computation 216 (2012), 57-71): f as Horner's scheme computes it and the error g carried with it, by real and imaginary
// parts. f + g is as accurate as Horner's scheme in twice the precision, so near an ill-conditioned root it resolves p
// where Horner's scheme gives only rounding noise.
template <class Real>
struct compensated_value
{
   Real fr, fi, gr, gi;
};

// A step's value, with the sum of the moduli (as |re| + |im|) of its rounding errors.
template <class Real>
struct compensated_term
{
   compensated_value<Real> value;
   Real error;
};

// The product f w for v = f + g, with its rounding error in place of g, found exactly by TwoProduct for the four real
// products and TwoSum for the two additions. This and the steps below are forced inline: they are the body of the
// compensated Horner scheme's loop, and GCC otherwise leaves them out of line in some programs and not others, which
// made the polish up to twice as slow.
template <class Real>
BOOST_MATH_FORCEINLINE compensated_term<Real> compensated_product(
   BOOST_MATH_NAMESPACE::detail::two_product<Real> const& product, compensated_value<Real> const& v, Real const& wr,
   Real const& wi)
{
   using std::abs;
   using BOOST_MATH_NAMESPACE::detail::two_sum_error;
   Real p1, e1, p2, e2, p3, e3, p4, e4;
   product(v.fr, wr, p1, e1);
   product(v.fi, wi, p2, e2);
   product(v.fr, wi, p3, e3);
   product(v.fi, wr, p4, e4);
   Real real = p1 - p2;
   Real imag = p3 + p4;
   Real const t1 = two_sum_error(p1, Real(-p2), real);
   Real const t2 = two_sum_error(p3, p4, imag);
   return {{real, imag, e1 - e2 + t1, e3 + e4 + t2}, Real(abs(e1) + abs(e2) + abs(e3) + abs(e4) + abs(t1) + abs(t2))};
}

// The step v w + a for a real a: the rounding error of the step is added to the error carried, g w.
template <class Real>
BOOST_MATH_FORCEINLINE compensated_term<Real> compensated_step(
   BOOST_MATH_NAMESPACE::detail::two_product<Real> const& product, compensated_value<Real> const& v, Real const& wr,
   Real const& wi, Real const& a)
{
   using std::abs;
   using BOOST_MATH_NAMESPACE::detail::two_sum_error;
   auto const p = compensated_product(product, v, wr, wi);
   Real real = p.value.fr + a;
   Real const sigma = two_sum_error(p.value.fr, a, real);
   Real real_error = p.value.gr + sigma;
   return {{real, p.value.fi, v.gr * wr - v.gi * wi + real_error, v.gr * wi + v.gi * wr + p.value.gi},
           Real(p.error + abs(sigma))};
}

// The step v w + u for a complex u with an error of its own, as in the recurrence p' <- p' w + p for the derivative.
template <class Real>
BOOST_MATH_FORCEINLINE compensated_term<Real> compensated_step(
   BOOST_MATH_NAMESPACE::detail::two_product<Real> const& product, compensated_value<Real> const& v, Real const& wr,
   Real const& wi, compensated_value<Real> const& u)
{
   using std::abs;
   using BOOST_MATH_NAMESPACE::detail::two_sum_error;
   auto const p = compensated_product(product, v, wr, wi);
   Real real = p.value.fr + u.fr;
   Real imag = p.value.fi + u.fi;
   Real const sigma_r = two_sum_error(p.value.fr, u.fr, real);
   Real const sigma_i = two_sum_error(p.value.fi, u.fi, imag);
   Real real_error = p.value.gr + sigma_r;
   Real imag_error = p.value.gi + sigma_i;
   return {{real, imag, v.gr * wr - v.gi * wi + u.gr + real_error, v.gr * wi + v.gi * wr + u.gi + imag_error},
           Real(p.error + abs(sigma_r) + abs(sigma_i))};
}

// f + g, rounded.
template <class Complex, class Real>
auto rounded_sum(compensated_value<Real> const& v)
{
   return Complex{v.fr + v.gr, v.fi + v.gi};
}

// The polynomial with the coefficients [first, last), of which there is at least one, in ascending order, at w by the
// compensated Horner scheme, without the derivative and the error sums.
template <class BidirIt, class Complex>
auto compensated_horner(BidirIt first, BidirIt last, Complex const& w)
{
   using Real = detail::real_from_complex_t<Complex>;
   BOOST_MATH_NAMESPACE::detail::two_product<Real> const product;
   Real const wr = w.real(), wi = w.imag();
   auto horner_step = [&](compensated_value<Real> const& v, Real const& a)
   {
      return compensated_step(product, v, wr, wi, a).value;
   };
   auto const leading = std::make_reverse_iterator(last);
   Real const zero(0);
   compensated_value<Real> const start{*leading, zero, zero, zero};
   return rounded_sum<Complex>(
      std::accumulate(std::next(leading), std::make_reverse_iterator(first), start, horner_step));
}

// The polynomial with the coefficients [first, last), of which there is at least one, in ascending order, and its
// derivative at w, both by the compensated Horner scheme: Horner's rule in dual numbers, for p(w + e) = p(w) + p'(w) e
// where e^2 = 0. For the derivative it is the compensated Horner derivative algorithm of H. Jiang, S. Graillat, C. Hu,
// S. Li, X. Liao, L. Cheng and F. Su, "Accurate evaluation of the k-th derivative of a polynomial and its application",
// Journal of Computational and Applied Mathematics 243 (2013), 28-47, with k = 1, at a complex point instead of a real
// one. Also the running sums s and s' of the steps' rounding errors at r = |w|, which bound its errors.
template <class BidirIt, class Complex>
auto compensated_horner_derivative(BidirIt first, BidirIt last, Complex const& w,
                                   detail::real_from_complex_t<Complex> const& r)
{
   using Real = detail::real_from_complex_t<Complex>;
   BOOST_MATH_NAMESPACE::detail::two_product<Real> const product;
   Real const wr = w.real(), wi = w.imag();
   struct dual { compensated_value<Real> f, df; Real s, ds; };
   // v (w + e) + a.
   auto horner_step = [&](dual const& v, Real const& a)
   {
      auto const f = compensated_step(product, v.f, wr, wi, a);
      auto const df = compensated_step(product, v.df, wr, wi, v.f);
      return dual{f.value, df.value, Real(v.s * r + f.error), Real(v.ds * r + v.s + df.error)};
   };
   auto const leading = std::make_reverse_iterator(last);
   Real const zero(0);
   dual const start{{*leading, zero, zero, zero}, {zero, zero, zero, zero}, zero, zero};
   auto const v = std::accumulate(std::next(leading), std::make_reverse_iterator(first), start, horner_step);
   struct value_and_derivative { Complex f, df; Real s, ds; };
   return value_and_derivative{rounded_sum<Complex>(v.f), rounded_sum<Complex>(v.df), v.s, v.ds};
}

// Writes b_j, j = 0 ... K, the Taylor coefficients about w0 of the polynomial with the ascending coefficients in
// [first, last), to b, by K + 1 passes of synthetic division. work is a random-access iterator to space for one value
// per coefficient.
template <class InputIt, class Complex, class WorkIt, class OutputIt>
auto taylor_prefix(InputIt first, InputIt last, Complex const& w0, std::size_t K, WorkIt work, OutputIt b)
{
   using Real = typename std::iterator_traits<InputIt>::value_type;
   auto to_complex = [](Real const& a) { return Complex{a}; };
   std::size_t const n = std::transform(first, last, work, to_complex) - work - 1;
   for(std::size_t j = 0; j <= K; ++j)
   {
      for(std::size_t i = n; i-- > j;)
         work[i] += w0 * work[i + 1];
      *b++ = work[j];
   }
   return b;
}

// The polynomial with the ascending coefficients in [first, last), at w.
template <class BidirIt, class Complex>
auto horner(BidirIt first, BidirIt last, Complex const& w)
{
   Complex f{*--last};
   while(last != first)
      f = f * w + *--last;
   return f;
}

// The Taylor coefficients b_j, j = 0 ... K (K >= 1), about w of the polynomial with the ascending coefficients in
// [first, last), written to b, in one pass: b0 by the compensated Horner scheme, the others by Horner's scheme for the
// derivatives. Returns sum i |a_i| |w|^(i-1), which bounds the rounding error of b1 relative to the unit roundoff.
template <class BidirIt, class Complex, class RandomIt>
auto compensated_taylor_prefix(BidirIt first, BidirIt last, Complex const& w, std::size_t K, RandomIt b)
{
   using std::abs;
   using Real = detail::real_from_complex_t<Complex>;
   BOOST_MATH_NAMESPACE::detail::two_product<Real> const product;
   Real const wr = w.real(), wi = w.imag(), modulus = abs(w);
   compensated_value<Real> f{*--last, Real{0}, Real{0}, Real{0}};
   Real scale = abs(f.fr), derivative_scale = 0;
   std::fill(b + 1, b + K + 1, Complex{0});
   while(last != first)
   {
      Real const& a = *--last;
      // b_j <- b_j w + b_(j-1), from the top so that each reads the previous b_(j-1).
      for(std::size_t j = K; j > 1; --j)
         b[j] = b[j] * w + b[j - 1];
      b[1] = b[1] * w + Complex{f.fr, f.fi};
      derivative_scale = derivative_scale * modulus + scale;
      scale = scale * modulus + abs(a);
      f = compensated_step(product, f, wr, wi, a).value;
   }
   b[0] = rounded_sum<Complex>(f);
   return derivative_scale;
}

} // namespace polynomial_roots_detail

// What a polish's fallback_start returns: where the fallback from complete candidates starts a root, and whether it is
// frozen there (see finish_roots).
BOOST_MATH_EXPORT template <class Complex>
struct fallback_seed
{
   Complex z;
   bool frozen;
};

namespace polynomial_roots_detail {

// compensated_polish's fallback_start, with polish's acceptance test: the root that the merge kept for the candidate,
// frozen if polish accepts it, or the candidate itself where the merge dropped it (kept is NaN).
template <class Polish, class Real, class Complex>
auto reseeded_start(Polish const& polish, std::vector<Real> const& a, Complex const& candidate, Complex const& kept)
{
   if((BOOST_MATH_NAMESPACE::isnan)(kept.real()))
      return fallback_seed<Complex>{candidate, false};
   return fallback_seed<Complex>{kept, polish.acceptable(a, kept)};
}

} // namespace polynomial_roots_detail

// Polishes, the second argument of polynomial_roots: policies for evaluating the input polynomial p while the
// candidates for its roots are polished. The root finder calls back the members below, each with the real coefficients
// of p in ascending order as the std::vector a, of which there is at least one and the last is nonzero:
//
// - correction(a, z): the Newton correction p(z)/p'(z), or zero where p'(z) vanishes, for the Newton steps of the
//   polish and of the Aberth fallback;
// - residual(a, z): a backward error of z as a root, by which a polished root replaces the point it started from only
//   if it is no worse, and a root is made real only if that is no worse;
// - acceptable(a, z): whether z is close enough to a root for the Aberth fallback to stop at it, and for a polished
//   root to be kept whatever its residual;
// - radii(a, roots_first, roots_last, out): for each root in the random access range [roots_first,
//   roots_last), the radius of a disc about it that contains a root of p, written to out, which is returned. Roots
//   whose discs overlap are merged as copies of one root, and an isolated root whose disc reaches the real axis is
//   made real.
//
// For the series steps that polish the candidates in polynomial_roots_hyper_catalan, a polish may also have the three
// members below, each with the coefficients of a polynomial in ascending order in the random access range [first,
// last); a polish without them gets compensated_polish's:
//
// - taylor_coefficients(first, last, w, b_first, b_last, scratch): the Taylor coefficients b_0, b_1, ... about w,
//   written to the random access range [b_first, b_last), with scratch, a random access iterator to room for
//   last - first values, if need be;
// - value(first, last, w): the polynomial at w, for the test that a step reduces its modulus;
// - fallback_step(w, s): where the series step from w does not reduce the modulus, the step to try next, given the
//   Newton step s: zero if w is as close to a root as the scheme can tell, or NaN for none.
//
// Where the candidates are the whole multiset of roots (see finish_roots), a polish may also have
//
// - fallback_start(a, candidate, polished, kept): where the fallback starts the root of a candidate that polishing took
//   to polished, and for which the merge kept the root kept (NaN where it dropped the candidate), as a fallback_seed:
//   the point, and whether it is frozen there. A polish without it gets compensated_polish's, with its own acceptance
//   test.
//
// Whatever the polish, the candidates are found by Horner's scheme, and kept only with a backward error, by Horner's
// scheme, of at most 16 n eps.

// Horner's scheme: the roots of ill-conditioned polynomials are only as accurate as its rounding noise allows, but
// well-conditioned polynomials are faster to polish, particularly in a type without a fused multiply-add. The residual
// is the backward error |p(z)| / sum |a_i| |z|^i, which is acceptable up to 16 n eps, and the radii are the Newton
// inclusion radii n |p(z)| / |p'(z)|, with |p(z)| floored at the rounding error of Horner's scheme.
BOOST_MATH_EXPORT struct plain_polish
{
   template <class Real, class Complex>
   auto correction(std::vector<Real> const& a, Complex const& z) const
   {
      return polynomial_roots_detail::newton_correction(a, z);
   }

   template <class Real, class Complex>
   auto residual(std::vector<Real> const& a, Complex const& z) const
   {
      return polynomial_roots_detail::scaled_residual(a, z);
   }

   template <class Real, class Complex>
   auto acceptable(std::vector<Real> const& a, Complex const& z) const
   {
      return polynomial_roots_detail::scaled_residual(a, z) <= polynomial_roots_detail::acceptable_residual<Real>(a.size() - 1);
   }

   template <class Real, class RootIt, class OutputIt>
   auto radii(std::vector<Real> const& a, RootIt roots_first, RootIt roots_last, OutputIt out) const
   {
      using Complex = typename std::iterator_traits<RootIt>::value_type;
      auto radius = [&](Complex const& z) { return polynomial_roots_detail::inclusion_radius(a, z); };
      return std::transform(roots_first, roots_last, out, radius);
   }

   template <class RandomIt, class Complex, class OutRandomIt, class ScratchIt>
   void taylor_coefficients(RandomIt first, RandomIt last, Complex const& w, OutRandomIt b_first, OutRandomIt b_last,
                            ScratchIt scratch) const
   {
      polynomial_roots_detail::taylor_prefix(first, last, w, b_last - b_first - 1, scratch, b_first);
   }

   template <class RandomIt, class Complex>
   auto value(RandomIt first, RandomIt last, Complex const& w) const
   {
      return polynomial_roots_detail::horner(first, last, w);
   }

   // None: Horner's b1 may be rounding noise, so the Newton step is no better than the series step.
   template <class Complex>
   auto fallback_step(Complex const&, Complex const&) const
   {
      using Real = detail::real_from_complex_t<Complex>;
      Real const nan = std::numeric_limits<Real>::quiet_NaN();
      return Complex{nan, nan};
   }

   // Where polishing took the candidate, frozen if acceptable.
   template <class Real, class Complex>
   auto fallback_start(std::vector<Real> const& a, Complex const&, Complex const& polished, Complex const&) const
   {
      return fallback_seed<Complex>{polished, acceptable(a, polished)};
   }
};

// The compensated Horner scheme, as accurate as Horner's scheme in twice the precision. Near an ill-conditioned root
// Horner's scheme gives only rounding noise, in which the polish stops early; with the compensated scheme such roots
// are found about as accurately as the precision allows. Its error is about eps^2 sum |a_i| |z|^i where Horner's
// scheme's is eps sum |a_i| |z|^i, so the inclusion discs of the roots of an ill-conditioned cluster, which overlap by
// Horner's scheme, can be disjoint. The compensated radii take a few passes, so they replace Horner's only for the
// roots whose discs overlap another's. Its error bounds are proven (see value_error).
BOOST_MATH_EXPORT class compensated_polish
{
public:
   template <class Real, class Complex>
   auto correction(std::vector<Real> const& a, Complex const& z) const
   {
      auto l = at(a, z);
      if(l.f == Complex(0))
         return l.f;
      if(!l.reversed)
         return l.df == Complex(0) ? Complex(0) : Complex(l.f / l.df);
      // p/p' = z / (n - w q'/q), as in newton_correction.
      Complex denominator = Real(a.size() - 1) - l.x * l.df / l.f;
      return denominator == Complex(0) ? Complex(0) : Complex(z / denominator);
   }

   // The backward error, floored at the scheme's error bound.
   template <class Real, class Complex>
   auto residual(std::vector<Real> const& a, Complex const& z) const
   {
      using std::abs;
      auto l = at(a, z);
      Real const f = abs(l.f);
      return Real((std::max)(f, value_error(a.size() - 1, f, l.s)) /
                  (std::max)(l.scale, tools::min_value<Real>()));
   }

   // Acceptable by Horner's backward error, and as close to a root as the compensated scheme can tell: the Newton step
   // is within a few ulps of z, or |p(z)| is within the scheme's error bound.
   template <class Real, class Complex>
   auto acceptable(std::vector<Real> const& a, Complex const& z) const
   {
      using std::abs;
      if(!(polynomial_roots_detail::scaled_residual(a, z) <=
           polynomial_roots_detail::acceptable_residual<Real>(a.size() - 1)))
         return false;
      Real const eps = tools::epsilon<Real>();
      auto l = at(a, z);
      Real const f = abs(l.f);
      return f <= 4 * eps * l.modulus * abs(l.df) + value_error(a.size() - 1, f, l.s);
   }

   template <class Real, class RootIt, class OutputIt>
   auto radii(std::vector<Real> const& a, RootIt roots_first, RootIt roots_last, OutputIt out) const
   {
      using std::abs;
      std::vector<Real> horner_radii(roots_last - roots_first);
      plain_polish().radii(a, roots_first, roots_last, horner_radii.begin());
      auto larger = [](Real const& x, Real const& y) { return (std::max)(x, y); };
      Real const largest = std::accumulate(horner_radii.cbegin(), horner_radii.cend(), Real(0), larger);
      std::vector<RootIt> roots(horner_radii.size());
      std::iota(roots.begin(), roots.end(), roots_first);
      auto by_real_part = [](RootIt z, RootIt w) { return z->real() < w->real(); };
      auto order = roots;
      std::sort(order.begin(), order.end(), by_real_part);
      auto replace_overlapping = [&](RootIt z, Real const& r)
      {
         // Only the roots within reach of z in real part can overlap it, and they are consecutive in order.
         Real const reach = r + largest;
         auto too_far_left = [&](RootIt w) { return z->real() - w->real() > reach; };
         auto not_too_far_right = [&](RootIt w) { return w->real() - z->real() <= reach; };
         auto overlaps = [&](RootIt w) { return w != z && abs(*z - *w) <= r + horner_radii[w - roots_first]; };
         auto const reach_first = std::partition_point(order.cbegin(), order.cend(), too_far_left);
         auto const reach_last = std::partition_point(reach_first, order.cend(), not_too_far_right);
         return std::any_of(reach_first, reach_last, overlaps) ? radius(a, *z) : r;
      };
      return std::transform(roots.cbegin(), roots.cend(), horner_radii.cbegin(), out, replace_overlapping);
   }

   // b0 by the compensated scheme, and b1 too where Horner's rounding error could reach it, as near an ill-conditioned
   // cluster: there Horner's b1 is noise, and so is every step taken with it.
   template <class RandomIt, class Complex, class OutRandomIt, class ScratchIt>
   void taylor_coefficients(RandomIt first, RandomIt last, Complex const& w, OutRandomIt b_first, OutRandomIt b_last,
                            ScratchIt) const
   {
      using std::abs;
      using Real = detail::real_from_complex_t<Complex>;
      std::size_t const n = last - first - 1;
      auto const derivative_scale =
         polynomial_roots_detail::compensated_taylor_prefix(first, last, w, b_last - b_first - 1, b_first);
      if(!(abs(b_first[1]) > 16 * Real(n) * tools::epsilon<Real>() * derivative_scale))
         b_first[1] = polynomial_roots_detail::compensated_horner_derivative(first, last, w, Real{abs(w)}).df;
   }

   template <class RandomIt, class Complex>
   auto value(RandomIt first, RandomIt last, Complex const& w) const
   {
      return polynomial_roots_detail::compensated_horner(first, last, w);
   }

   // b0 and b1 are accurate, so a negligible Newton step means w is as close to a root as the precision allows.
   // Otherwise the Newton step itself may do, where the higher Taylor coefficients, from Horner's scheme, are noise.
   template <class Complex>
   auto fallback_step(Complex const& w, Complex const& s) const
   {
      using std::abs;
      using Real = detail::real_from_complex_t<Complex>;
      return abs(s) <= 4 * tools::epsilon<Real>() * abs(w) ? Complex{0} : s;
   }

   // The root kept for the candidate, frozen if acceptable, or the candidate where the merge dropped it: the copies of
   // a root restart from their candidates (see finish_roots).
   template <class Real, class Complex>
   auto fallback_start(std::vector<Real> const& a, Complex const& candidate, Complex const&, Complex const& kept) const
   {
      return polynomial_roots_detail::reseeded_start(*this, a, candidate, kept);
   }

private:
   // gamma_k = k u / (1 - k u), u = eps / 2 (Higham, "Accuracy and Stability of Numerical Algorithms", section 3.1).
   template <class Real>
   static Real gamma(Real const& k)
   {
      Real const u = tools::epsilon<Real>() / 2;
      return Real(k * u / (1 - k * u));
   }

   // Covers the rounding of a bound's own evaluation.
   template <class Real>
   static Real widen(Real const& bound)
   {
      return Real(bound * (1 + 16 * tools::epsilon<Real>()));
   }

   // The bounds below need (18 n + 5) u < 1.
   template <class Real>
   static bool bounded(std::size_t n)
   {
      return (18 * Real(n) + 5) * tools::epsilon<Real>() / 2 < 1;
   }

   // Error bounds on the scheme's p and p' of degree n, from f = |fl(h + g)|, df = |fl(h' + g')| and the sums s, s':
   //   |fl(h + g) - p(x)| <= u f + n gamma_4 (1 + gamma_(8n+3)) s,
   //   |fl(h' + g') - p'(x)| <= u df + (n gamma_5 + (n - 1) gamma_4) (1 + gamma_(18n)) s',
   // rounding to nearest without underflow or overflow. The first is Cameron and Graillat's running bound (see
   // global_aberth, Theorem 3.2) for this scheme; the second is the same argument in dual numbers.
   template <class Real>
   static Real value_error(std::size_t n, Real const& f, Real const& s)
   {
      if(!bounded<Real>(n))
         return std::numeric_limits<Real>::infinity();
      Real const m(n);
      Real const u = tools::epsilon<Real>() / 2;
      return widen(Real(u * f + m * gamma(Real(4)) * (1 + gamma(Real(8 * m + 3))) * s));
   }

   template <class Real>
   static Real derivative_error(std::size_t n, Real const& df, Real const& ds)
   {
      if(!bounded<Real>(n))
         return std::numeric_limits<Real>::infinity();
      Real const m(n);
      Real const u = tools::epsilon<Real>() / 2;
      Real const steps = m * gamma(Real(5)) + Real(n > 0 ? n - 1 : 0) * gamma(Real(4));
      return widen(Real(u * df + steps * (1 + gamma(Real(18 * m))) * ds));
   }

   // p and p' at x = z, or for |z| > 1, where p could overflow, q and q' at x = 1/z, where q(w) = w^n p(1/w) has p's
   // coefficients reversed. With them, sum |a_i| |x|^i, the computed |x| and the running error sums.
   template <class Complex>
   struct local
   {
      Complex f, df, x;
      detail::real_from_complex_t<Complex> scale, modulus, s, ds;
      bool reversed;
   };

   template <class Real, class Complex>
   static auto at(std::vector<Real> const& a, Complex const& z)
   {
      using std::abs;
      if(abs(z) > 1)
         return evaluate(a.crbegin(), a.crend(), Complex(Real(1) / z), true);
      return evaluate(a.cbegin(), a.cend(), z, false);
   }

   // The polynomial with the coefficients [first, last), in ascending order, at x; reversed says whether it is q.
   template <class BidirIt, class Complex>
   static local<Complex> evaluate(BidirIt first, BidirIt last, Complex const& x, bool reversed)
   {
      using std::abs;
      using Real = detail::real_from_complex_t<Complex>;
      Real const modulus = abs(x);
      auto const v = polynomial_roots_detail::compensated_horner_derivative(first, last, x, modulus);
      auto scale_step = [&modulus](Real const& scale, Real const& a) { return Real(scale * modulus + abs(a)); };
      auto const scale =
         std::accumulate(std::make_reverse_iterator(last), std::make_reverse_iterator(first), Real(0), scale_step);
      return {v.f, v.df, x, scale, modulus, v.s, v.ds, reversed};
   }

   // The Newton inclusion radius n |p| / |p'|, with |p| and |p'| at their error bounds, so that the disc contains a
   // root; infinite where p' is within its error. For |z| > 1, q was evaluated at w = fl(1/z), so the disc about 1/w
   // is widened by |z - 1/w|.
   template <class Real, class Complex>
   static auto radius(std::vector<Real> const& a, Complex const& z)
   {
      using std::abs;
      std::size_t const m = a.size() - 1;
      Real const n(m);
      auto l = at(a, z);
      Real const f = abs(l.f);
      Real const df = abs(l.df);
      Real const f_error = value_error(m, f, l.s);
      Real const df_error = derivative_error(m, df, l.ds);
      if(!l.reversed)
      {
         if(!(df > df_error))
            return std::numeric_limits<Real>::infinity();
         return widen(Real(n * (f + f_error) / (df - df_error)));
      }
      // n q - w q' is out by n B_q + |w| B_q' and its own rounding.
      Real const derivative = abs(n * l.f - l.x * l.df);
      Real const error = widen(Real(n * f_error + l.modulus * df_error + gamma(Real(8)) * (n * f + l.modulus * df)));
      if(!(derivative > error))
         return std::numeric_limits<Real>::infinity();
      return widen(Real(n * (f + f_error) / (l.modulus * (derivative - error)) + offset(z, l.x, l.modulus)));
   }

   // |z - 1/w| = |z w - 1| / |w|, with z w by the error-free transformations: zero where 1/z is exact.
   template <class Complex, class Real>
   static Real offset(Complex const& z, Complex const& w, Real const& modulus)
   {
      using std::abs;
      BOOST_MATH_NAMESPACE::detail::two_product<Real> const product;
      polynomial_roots_detail::compensated_value<Real> const v{z.real(), z.imag(), Real(0), Real(0)};
      auto const zw = polynomial_roots_detail::compensated_product(product, v, w.real(), w.imag());
      Real const real = zw.value.fr - 1;
      Complex const d(real + zw.value.gr, zw.value.fi + zw.value.gi);
      Real const parts = abs(real) + abs(zw.value.gr) + abs(zw.value.fi) + abs(zw.value.gi) + zw.error;
      return Real((abs(d) + gamma(Real(3)) * parts) / modulus);
   }
};

namespace polynomial_roots_detail {

// The Aberth iteration on all of the polynomial with the real coefficients a, in ascending order, whose last is
// nonzero, with the Newton corrections and the acceptance test by polish (see plain_polish). By
// compensated_polish it is the compensated Ehrlich-Aberth method of T. R. Cameron and S. Graillat, "On a compensated
// Ehrlich-Aberth method for the accurate computation of all polynomial roots", Electronic Transactions on Numerical
// Analysis 55 (2022), 401-423, with real coefficients and its own stopping test.
template <class Real, class Polish>
auto global_aberth(std::vector<Real> const& a, Polish const& polish)
{
   using complex_type = detail::complex_from_real_t<Real>;
   auto correction = [&](complex_type const& z) { return polish.correction(a, z); };
   auto acceptable = [&](complex_type const& z) { return polish.acceptable(a, z); };
   std::vector<complex_type> const coefficients(a.cbegin(), a.cend());
   return aberth_iteration(coefficients, std::numeric_limits<Real>::infinity(), correction, acceptable);
}

// The same in place on the degree starting points [roots, roots + degree), for starting points that are already the
// whole multiset of roots: the iteration freezes those that [frozen, frozen + degree) marks, and any root as soon as it
// is acceptable, where a cluster's steps would otherwise be rounding noise that never meets the step test.
template <class Real, class Polish, class RandomIt, class FrozenIt>
void global_aberth(std::vector<Real> const& a, Polish const& polish, RandomIt roots, FrozenIt frozen)
{
   using complex_type = detail::complex_from_real_t<Real>;
   auto correction = [&](complex_type const& z) { return polish.correction(a, z); };
   auto acceptable = [&](complex_type const& z) { return polish.acceptable(a, z); };
   std::vector<complex_type> const coefficients(a.cbegin(), a.cend());
   auto stops = [](bool, bool acceptable) { return acceptable; };
   aberth_sweeps(coefficients, std::numeric_limits<Real>::infinity(), roots, frozen, stops, correction, acceptable);
}

// Whether Polish has fallback_start (see plain_polish).
template <class Polish, class Real, class Complex, class = void>
struct has_fallback_start : std::false_type {};
template <class Polish, class Real, class Complex>
struct has_fallback_start<Polish, Real, Complex,
                          decltype(void(std::declval<Polish const&>().fallback_start(
                             std::declval<std::vector<Real> const&>(), std::declval<Complex const&>(),
                             std::declval<Complex const&>(), std::declval<Complex const&>())))> : std::true_type {};

// Where the fallback from complete candidates starts a candidate's root: by polish.fallback_start, or by default
// compensated_polish's rule with polish's acceptance test.
template <class Polish, class Real, class Complex,
          std::enable_if_t<has_fallback_start<Polish, Real, Complex>::value, int> = 0>
auto seed_for(Polish const& polish, std::vector<Real> const& a, Complex const& candidate, Complex const& polished,
              Complex const& kept)
{
   return polish.fallback_start(a, candidate, polished, kept);
}

template <class Polish, class Real, class Complex,
          std::enable_if_t<!has_fallback_start<Polish, Real, Complex>::value, int> = 0>
auto seed_for(Polish const& polish, std::vector<Real> const& a, Complex const& candidate, Complex const&,
              Complex const& kept)
{
   return reseeded_start(polish, a, candidate, kept);
}

// The fallbacks of finish_roots, given from_candidates() and from_circles(), which run it from the candidates or from
// the Newton polygon's circles.
struct fall_back_from_candidates
{
   template <class FromCandidates, class FromCircles>
   auto operator()(FromCandidates from_candidates, FromCircles) const
   {
      return from_candidates();
   }
};

struct fall_back_from_circles
{
   template <class FromCandidates, class FromCircles>
   auto operator()(FromCandidates, FromCircles from_circles) const
   {
      return from_circles();
   }
};

// The roots that finish_roots found, and whether it fell back to the Aberth iteration.
template <class Complex>
struct finished_roots
{
   std::vector<Complex> roots;
   bool fell_back;
};

// The coefficients of a polynomial, in ascending order, without their exact leading zeros (of the highest powers) and
// without their exact trailing zeros, whose number is the multiplicity of the root at zero. A nonzero constant keeps
// its coefficient and has no root at zero.
template <class Real>
struct trimmed_coefficients
{
   std::vector<Real> coefficients;
   std::size_t zero_roots;
};

// The setup of a root finder, on the coefficients, in ascending order. Throws std::domain_error for the zero polynomial
// or a non-finite coefficient, with name, the root finder's, in the message. Returns the coefficients that remain, as
// trimmed_coefficients describes.
template <class Real>
trimmed_coefficients<Real> prepare_coefficients(std::vector<Real> coefficients, const char* name)
{
   auto nonzero = [](Real const& c) { return c != 0; };
   coefficients.erase(std::find_if(coefficients.rbegin(), coefficients.rend(), nonzero).base(), coefficients.end());
   if(coefficients.empty())
      throw std::domain_error(std::string(name) + ": the zero polynomial has no finite root set");
   auto finite = [](Real const& c) { return (BOOST_MATH_NAMESPACE::isfinite)(c); };
   if(!std::all_of(coefficients.cbegin(), coefficients.cend(), finite))
      throw std::domain_error(std::string(name) + ": coefficients must be finite");
   // The last coefficient is nonzero, so the search stops at it at the latest.
   auto const lowest = std::find_if(coefficients.cbegin(), coefficients.cend(), nonzero);
   auto const zero_roots = static_cast<std::size_t>(lowest - coefficients.cbegin());
   coefficients.erase(coefficients.cbegin(), lowest);
   return {std::move(coefficients), zero_roots};
}

// The ending of a root finder, given the coefficients left by prepare_coefficients, one candidate per root
// found, and refine(z), which returns the candidate z refined against the coefficients. Polishes each candidate, keeps
// those with a backward error of a few eps, merges copies of one root, falls back to the Aberth iteration if the number
// left is not the degree, snaps isolated roots to the real axis, and appends the roots at zero.
//
// polish (see plain_polish) gives the inclusion radii, and the corrections, backward errors and acceptance test of the
// fallback and the polish after it. By the compensated scheme (see compensated_polish) the fallback converges on the
// roots of an ill-conditioned cluster as the polish does; by Horner's scheme it stops in the rounding noise, from where
// the compensated polish took polynomial_roots' roots of T_64 near +-1 in double no closer than 6e-2.
//
// fallback(from_candidates, from_circles) chooses where the fallback starts by calling one of them (see
// fall_back_from_circles, the default). from_circles() starts it from the Newton polygon's circles. from_candidates(),
// for candidates that are the whole multiset of roots, such as a deflation's, starts it from the candidates, each where
// the polish's fallback_start says (see plain_polish), or from the circles if any is not finite. By default, which
// suits a polish that judges more accurately than Horner's scheme, it freezes only the roots kept by the merge that the
// polish accepts, and starts the rest from their unpolished candidates: when polishing has taken two candidates to the
// same root, the copy then moves to a root still missing, where plain_polish's, which starts each from where polishing
// took it, would keep both. The root kept is the most accurate copy, frozen in place of the candidate that polishing
// moved least, as the others were headed elsewhere.
//
// Before falling back, a conjugate pair of candidates whose copies were polished to the same real root is taken for two
// real roots, as when deflation by inaccurate roots has turned two real roots closer than Horner's scheme can separate
// into a complex pair: the other root is polished from 2 Re(candidate) - root, as the pair's quadratic factor keeps the
// sum of the two. The repair is kept only if it completes the roots, so the fallback otherwise starts as it would have.
//
// Returns the roots, and whether it fell back.
template <class Real, class RefineFunction, class Polish, class FallBack = fall_back_from_circles>
auto finish_roots(std::vector<Real> const& coefficients, std::vector<detail::complex_from_real_t<Real> > const& candidates,
                  std::size_t zero_roots, RefineFunction refine, Polish const& polish, FallBack fallback = FallBack())
{
   using std::abs;
   using complex_type = detail::complex_from_real_t<Real>;
   std::size_t degree = coefficients.size() - 1;
   Real eps = tools::epsilon<Real>();
   auto by_real = [](complex_type a, complex_type b) { return a.real() < b.real() || (a.real() == b.real() && a.imag() < b.imag()); };

   // A candidate need not be a root of the input polynomial (the piecewise method's are roots of truncated local
   // Taylor polynomials): Algorithm 3 validates local factors against f and f', and scaled backward error is the
   // floating-point analogue.
   // A polished root has a backward error of a few eps even in a cluster; a larger one means Newton has
   // not converged, and such a candidate can sit a long way from the root it was headed for.
   // Copies of one root are then merged when their Newton inclusion discs overlap, which separates
   // distinct roots as finely as their conditioning allows.
   // Each candidate, where polishing took it, and its backward error there.
   struct track { complex_type candidate; complex_type z; Real residual; };
   using track_iterator = typename std::vector<track>::iterator;
   struct accepted_root { complex_type z; Real radius; Real residual; track_iterator from; };
   auto polish_candidate = [&](complex_type const& candidate)
   {
      auto const z = refine(candidate);
      return track{candidate, z, scaled_residual(coefficients, z)};
   };
   std::vector<track> tracks(candidates.size());
   std::transform(candidates.cbegin(), candidates.cend(), tracks.begin(), polish_candidate);
   auto unacceptable = [&](track const& t)
   {
      return !((BOOST_MATH_NAMESPACE::isfinite)(t.z.real()) && (BOOST_MATH_NAMESPACE::isfinite)(t.z.imag()) &&
               (BOOST_MATH_NAMESPACE::isfinite)(t.residual) && t.residual <= acceptable_residual<Real>(degree));
   };
   std::vector<track_iterator> from(tracks.size());
   std::iota(from.begin(), from.end(), tracks.begin());
   std::vector<accepted_root> found;
   std::vector<complex_type> roots;
   std::vector<Real> accepted_radii;
   auto root = [](accepted_root const& c) { return c.z; };
   // The candidates that polishing took to an acceptable root, with their inclusion radii by the polish.
   auto gather = [&]()
   {
      found.resize(from.size());
      auto accept = [](track_iterator t) { return accepted_root{t->z, Real{0}, t->residual, t}; };
      std::transform(from.cbegin(), from.cend(), found.begin(), accept);
      auto unaccepted = [&](accepted_root const& c) { return unacceptable(*c.from); };
      found.erase(std::remove_if(found.begin(), found.end(), unaccepted), found.end());
      roots.resize(found.size());
      std::transform(found.cbegin(), found.cend(), roots.begin(), root);
      accepted_radii.resize(roots.size());
      polish.radii(coefficients, roots.cbegin(), roots.cend(), accepted_radii.begin());
      auto with_radius = [](accepted_root const& c, Real const& radius) { return accepted_root{c.z, radius, c.residual, c.from}; };
      std::transform(found.begin(), found.end(), accepted_radii.begin(), found.begin(), with_radius);
   };
   // Copies of one root from a conjugate pair of candidates, as merge finds them: the root kept and the candidate dropped.
   struct conjugate_copy { typename std::vector<accepted_root>::iterator kept; track_iterator dropped; };
   std::vector<conjugate_copy> conjugate_copies;
   auto moved = [](track_iterator t) { return abs(t->z - t->candidate); };
   auto conjugates = [](track_iterator s, track_iterator t)
   {
      return s->candidate.imag() != 0 && s->candidate.real() == t->candidate.real() &&
             s->candidate.imag() == -t->candidate.imag();
   };
   auto by_root = [&](accepted_root const& a, accepted_root const& b) { return by_real(a.z, b.z); };
   // The copies are merged in place: the roots kept are those before kept, which is never after c.
   auto merge = [&]()
   {
      std::sort(found.begin(), found.end(), by_root);
      conjugate_copies.clear();
      auto kept = found.begin();
      Real largest_radius = 0;
      for(auto const& c : found)
      {
         bool copy = false;
         for(auto k = std::make_reverse_iterator(kept); k != found.rend() &&
             c.z.real() - k->z.real() <= c.radius + largest_radius; ++k)
            if(abs(c.z - k->z) <= c.radius + k->radius)
            {
               // The most accurate copy, but standing for the candidate that polishing moved least: the reseeded
               // fallback restarts the others from their candidates, and a copy polished in from further away was
               // headed for another root.
               auto const stayed = moved(c.from) < moved(k->from) ? c.from : k->from;
               auto const dropped = stayed == c.from ? k->from : c.from;
               if(conjugates(c.from, k->from))
                  conjugate_copies.push_back({std::prev(k.base()), dropped});
               if(c.residual < k->residual)
                  *k = c;
               k->from = stayed;
               copy = true;
               break;
            }
         if(!copy)
         {
            *kept++ = c;
            largest_radius = (std::max)(largest_radius, c.radius);
         }
      }
      found.erase(kept, found.end());
   };
   gather();
   merge();
   // A conjugate pair of candidates is polished symmetrically, so where it stands for two real roots both copies reach
   // the same real root. The pair's quadratic factor keeps the sum of the two roots, so the other is near
   // 2 Re(candidate) - root: polish from there, on the real axis, before falling back.
   if(found.size() < degree && !conjugate_copies.empty())
   {
      // Only a repair that completes the roots is kept: otherwise the fallback starts as it would have.
      std::vector<track> const tracks_before = tracks;
      std::vector<accepted_root> const found_before = found;
      bool added = false;
      for(auto const& m : conjugate_copies)
      {
         complex_type const w = m.kept->z;
         if(!(w.imag() == 0 || abs(w.imag()) <= m.kept->radius))
            continue;
         auto const z = refine(complex_type{Real{2 * m.dropped->candidate.real() - w.real()}});
         track const repaired{m.dropped->candidate, z, scaled_residual(coefficients, z)};
         if(unacceptable(repaired))
            continue;
         *m.dropped = repaired;
         added = true;
      }
      if(added)
      {
         gather();
         merge();
         if(found.size() != degree)
         {
            // Restored, not merged again: the sort is not stable, and copies at the same point could swap.
            std::copy(tracks_before.cbegin(), tracks_before.cend(), tracks.begin());
            found = found_before;
         }
      }
   }
   // No more roots are kept than were found, so roots doesn't grow.
   roots.resize(found.size());
   std::transform(found.cbegin(), found.cend(), roots.begin(), root);

   // The piecewise algorithm resolves only roots meaningful at the precision of Real. Fall back to a
   // global factorization when an ill-conditioned cluster leaves a different number of roots than the degree.
   bool const fell_back = roots.size() != degree;
   if(fell_back)
   {
      // Polish each root, but keep the result only if it is still acceptable or no worse: near a multiple
      // root Newton's steps are noise and can move an acceptable root to an unacceptable place. (Comparing
      // residuals alone would discard good polishing of simple roots, whose residuals are both rounding.)
      auto polish_unless_worse = [&](complex_type const& z)
      {
         auto const candidate = refine(z);
         bool const keep = polish.acceptable(coefficients, candidate) ||
                           polish.residual(coefficients, candidate) <= polish.residual(coefficients, z);
         return keep ? candidate : z;
      };
      auto from_circles = [&]()
      {
         auto restarted = global_aberth(coefficients, polish);
         std::transform(restarted.begin(), restarted.end(), restarted.begin(), polish_unless_worse);
         return restarted;
      };
      auto finite = [](track const& t)
      {
         return (BOOST_MATH_NAMESPACE::isfinite)(t.z.real()) && (BOOST_MATH_NAMESPACE::isfinite)(t.z.imag());
      };
      auto from_candidates = [&]()
      {
         if(!(tracks.size() == degree && std::all_of(tracks.cbegin(), tracks.cend(), finite)))
            return from_circles();
         // The root that the merge kept for each candidate, NaN where it dropped the candidate.
         Real const nan = std::numeric_limits<Real>::quiet_NaN();
         std::vector<complex_type> kept(degree, complex_type{nan, nan});
         for(auto const& c : found)
            kept[c.from - tracks.begin()] = c.z;
         auto start = [&](track const& t, complex_type const& k)
         {
            return seed_for(polish, coefficients, t.candidate, t.z, k);
         };
         std::vector<fallback_seed<complex_type> > starts(degree);
         std::transform(tracks.cbegin(), tracks.cend(), kept.cbegin(), starts.begin(), start);
         std::vector<complex_type> seeds(degree);
         std::vector<char> frozen(degree);
         auto point = [](fallback_seed<complex_type> const& f) { return f.z; };
         auto is_frozen = [](fallback_seed<complex_type> const& f) { return char(f.frozen); };
         std::transform(starts.cbegin(), starts.cend(), seeds.begin(), point);
         std::transform(starts.cbegin(), starts.cend(), frozen.begin(), is_frozen);
         global_aberth(coefficients, polish, seeds.begin(), frozen.cbegin());
         // A seed that the iteration froze where polishing left it has been polished already.
         auto unless_polished = [&](complex_type const& z, track const& t) { return z == t.z ? z : polish_unless_worse(z); };
         std::transform(seeds.begin(), seeds.end(), tracks.cbegin(), seeds.begin(), unless_polished);
         return seeds;
      };
      roots = fallback(from_candidates, from_circles);
   }

   // The coefficients are real, so the roots are closed under conjugation: an inclusion disc that reaches
   // the real axis and overlaps no other root's disc can't hold a non-real root without its conjugate, so
   // that root is real. In a cluster the discs overlap and nothing is snapped: a complex pair there would
   // otherwise become two reals.
   std::vector<Real> radii(roots.size());
   polish.radii(coefficients, roots.cbegin(), roots.cend(), radii.begin());
   std::vector<complex_type> snapped = roots;
   for(std::size_t k = 0; k < roots.size(); ++k)
   {
      complex_type z = roots[k];
      if(z.imag() == 0 || !(abs(z.imag()) <= radii[k]))
         continue;
      // An imaginary part below the rounding of the real part is noise; a conjugate pair that close
      // snaps together.
      if(abs(z.imag()) <= eps * abs(z.real()))
      {
         snapped[k] = complex_type(z.real(), Real(0));
         continue;
      }
      bool isolated = true;
      for(std::size_t j = 0; j < roots.size() && isolated; ++j)
         if(j != k && abs(roots[j] - z) <= radii[j] + radii[k])
            isolated = false;
      if(isolated && polish.residual(coefficients, complex_type(z.real(), Real(0))) <= polish.residual(coefficients, z))
         snapped[k] = complex_type(z.real(), Real(0));
   }
   snapped.insert(snapped.end(), zero_roots, complex_type(0, 0));
   return finished_roots<complex_type>{std::move(snapped), fell_back};
}

} // namespace polynomial_roots_detail
} BOOST_MATH_NAMESPACE_END

#endif
