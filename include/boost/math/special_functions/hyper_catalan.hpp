//  Copyright Jeremy W. Murphy 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)
//
// The hyper-Catalan numbers C_m and the Geode coefficients G_m of
// N. J. Wildberger and D. Rubine, "A Hyper-Catalan Series Solution to Polynomial Equations, and the Geode",
// Amer. Math. Monthly 132 (2025), 383-402.
//
// A type m = [m2, m3, m4, ...] counts the faces of a subdivided polygon: m2 triangles, m3 quadrilaterals, and so on.
// With F = sum m_k faces, E = 1 + sum k m_k edges and V = 2 + sum (k - 1) m_k vertices,
//
//    C_m = (E - 1)! / ((V - 1)! m2! m3! ...),
//
// and S = sum_m C_m t2^m2 t3^m3 ... is the formal zero of 1 - a + t2 a^2 + t3 a^3 + ...  The Geode G is the unique series
// with S - 1 = (t2 + t3 + ...) G.

#ifndef BOOST_MATH_SPECIAL_FUNCTIONS_HYPER_CATALAN_HPP
#define BOOST_MATH_SPECIAL_FUNCTIONS_HYPER_CATALAN_HPP

#ifdef _MSC_VER
#pragma once
#endif

#include <boost/math/tools/config.hpp>
#include <boost/math/policies/error_handling.hpp>
#include <boost/math/policies/policy.hpp>
#include <boost/math/special_functions/binomial.hpp>
#include <boost/math/special_functions/fpclassify.hpp>
#include <boost/math/special_functions/prime.hpp>
#include <boost/math/special_functions/detail/unchecked_factorial.hpp>
#include <boost/math/tools/compensated_arithmetic.hpp>

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
#endif

BOOST_MATH_NAMESPACE_BEGIN
namespace detail {

// The edge and face counts of a type, less their minimum values: E - 1 = sum k m_k and F = sum m_k, both linear in
// the type. (V - 2 = (E - 1) - F, by Euler's formula V - E + F = 1.) Called on m2, m3, ... in turn, as by
// std::for_each. The type must be checked by check_hyper_catalan_type, or be made from a checked type by taking faces
// away, or by moving faces between shapes and adding one, as exact_geode does: then E - 1 <= (slots + 1) F, so that no
// sum overflows.
struct hyper_catalan_counts
{
   std::uintmax_t edges = 0; // E - 1 = sum k m_k
   std::uintmax_t faces = 0; // F = sum m_k
   std::uintmax_t k = 2;     // the next count is m_k

   void operator()(std::uintmax_t m_k)
   {
      edges += k * m_k;
      faces += m_k;
      ++k;
   }
};

// Whether a face count is negative; for an unsigned type there is no comparison, which would always be false.
template <class Integer>
inline std::enable_if_t<std::is_signed<Integer>::value, bool> hyper_catalan_is_negative(Integer value) { return value < 0; }
template <class Integer>
inline std::enable_if_t<!std::is_signed<Integer>::value, bool> hyper_catalan_is_negative(Integer) { return false; }

// The number of bits of n: the least c with n < 2^c.
constexpr int hyper_catalan_bit_width(std::uintmax_t n) { return n == 0 ? 0 : 1 + hyper_catalan_bit_width(n >> 1); }

// Checks the face counts {m2, m3, ...} in [first, last). Returns true and the end of the type without its trailing zeros,
// or false (after raising a domain error or an overflow error) for a negative count or a type whose E - 1 = sum k m_k is
// too large for unsigned. The counts are read again from the range returned, so the iterators must be forward iterators.
template <class T, class ForwardIt, class Policy>
std::pair<bool, ForwardIt> check_hyper_catalan_type(ForwardIt first, ForwardIt last, const char* function, Policy const& pol)
{
   using value_type = typename std::iterator_traits<ForwardIt>::value_type;
   static_assert(std::is_integral<value_type>::value, "The face counts of a hyper-Catalan type must be integers.");
   constexpr std::uintmax_t limit = (std::numeric_limits<unsigned>::max)();
   ForwardIt first_trailing_zero = first;
   std::uintmax_t edges = 0;
   for(std::uintmax_t k = 2; first != last; ++first, ++k)
   {
      value_type faces = *first; // m_k in the paper
      if(hyper_catalan_is_negative(faces))
      {
         policies::raise_domain_error<T>(function, "Face counts must be non-negative, but got %1%.", static_cast<T>(faces), pol);
         return {false, first_trailing_zero};
      }
      if(faces == 0)
         continue;
      if(k > (limit - edges) / faces)
      {
         policies::raise_overflow_error<T>(function, "Type is too large.", pol);
         return {false, first_trailing_zero};
      }
      edges += k * faces;
      first_trailing_zero = std::next(first);
   }
   return {true, first_trailing_zero};
}

// scale * binomial(n, k), for 0 <= k <= n and scale > 0. Within the factorial table binomial_coefficient is exact to
// rounding. Beyond it the product of the ratios (n - k + i) / i, i = 1 ... min(k, n - k), is used, started from scale:
// each ratio is at least 1, so no partial product exceeds the result, and so scale = 1 / n gives binomial(n, k) / n
// even where binomial(n, k) itself overflows. The product is also the more accurate: at these sizes the beta function
// that binomial_coefficient uses loses up to hundreds of ulps, where the product keeps within tens.
template <class T, class Policy>
T hyper_catalan_binomial(unsigned n, unsigned k, T scale, Policy const& pol)
{
   k = (std::min)(k, n - k);
   if(n <= max_factorial<T>::value)
      return scale * boost::math::binomial_coefficient<T>(n, k, pol);
   for(unsigned i = 1; i <= k && (BOOST_MATH_NAMESPACE::isfinite)(scale); ++i)
      scale *= static_cast<T>(n - k + i) / static_cast<T>(i);
   return scale;
}

// The multinomial coefficient F! / (m2! m3! ...) of the type [first, last), as a product of binomial coefficients.
template <class T, class InputIt, class Policy>
T hyper_catalan_multinomial(InputIt first, InputIt last, Policy const& pol)
{
   auto times_binomial = [partial = unsigned{0}, &pol](T product, unsigned faces) mutable
   {
      partial += faces;
      return faces == 0 || faces == partial ? product : product * hyper_catalan_binomial(partial, faces, T{1}, pol);
   };
   return std::accumulate(first, last, T{1}, times_binomial);
}

// [t^m] S^r = r (r + E - 2)! / ((r + V - 2)! m!) = r / (r + E - 1) binomial(r + E - 1, F) F! / m!, for a type m with
// hyper_catalan_counts counts and multinomial coefficient F! / m!. For r = 0 it is 1 at m = [] and 0 elsewhere; for
// r = 1 it is the hyper-Catalan number C_m.
template <class T, class Policy>
T powered_hyper_catalan(unsigned r, hyper_catalan_counts const& counts, T multinomial, Policy const& pol)
{
   BOOST_MATH_STD_USING
   constexpr decltype(auto) function = "boost::math::hyper_catalan<%1%>(m)";
   if(counts.faces == 0)
      return T{1};
   if(r == 0)
      return T{0};
   // counts.edges is E - 1, so n = r + E - 1:
   std::uintmax_t top = counts.edges + r;
   if(top > (std::numeric_limits<unsigned>::max)() || top < counts.edges)
      return policies::raise_overflow_error<T>(function, "Type is too large.", pol);
   unsigned n = static_cast<unsigned>(top);
   // binomial(n, F) / n <= binomial(n, F) / n * F! / m! <= the result, and F! / m! is a product of binomial coefficients
   // no larger than itself, so nothing overflows unless the result does.
   T result = hyper_catalan_binomial<T>(n, static_cast<unsigned>(counts.faces), T{1} / static_cast<T>(n), pol);
   result *= multinomial;
   result *= static_cast<T>(r);
   if(!(BOOST_MATH_NAMESPACE::isfinite)(result))
      return policies::raise_overflow_error<T>(function, nullptr, pol);
   // The exact value is an integer, so remove the rounding error of the products and the division:
   return ceil(result - T{0.5});
}

// The Geode coefficient G_m of the type m in [first, last), from the coefficients on the box {b : b <= m}, indexed in
// mixed radix with slot 0 least significant.
//
// From 1 - S + sum t_n S^n = 0 and S^n = 1 + (S - 1)(1 + S + ... + S^(n-1)):
//
//    S - 1 = S1 + (S - 1) U,   U = sum_n t_n (1 + S + ... + S^(n-1)),
//
// so G = (S - 1) / S1 = 1 / (1 - U), that is G = 1 + U G. Every coefficient of U is positive, so the recurrence
//
//    G_b = [b = 0] + sum_{n : b_n >= 1} sum_{a <= b - e_n} P_n(a) G_(b - e_n - a),   P_n(a) = sum_{j < n} [t^a] S^j,
//
// has no cancellation.
template <class T, class ForwardIt, class Policy>
T geode_at(ForwardIt first, ForwardIt last, Policy const& pol)
{
   auto slots = static_cast<std::size_t>(std::distance(first, last));
   // stride[i] is the product of m_j + 1 for j < i: write the factors after stride[0] = 1, then take their running
   // product in place, which partial_sum allows and computes in order.
   std::vector<std::size_t> stride(slots + 1, 1);
   auto radix = [](auto m) { return static_cast<std::size_t>(m) + 1; };
   std::transform(first, last, std::next(stride.begin()), radix);
   std::partial_sum(stride.begin(), stride.end(), stride.begin(), std::multiplies<std::size_t>());
   auto size = stride[slots];

   // P[b * slots + i] = sum_{j < i + 2} [t^b] S^j, for the shape in slot i: the (i + 3)-gon, with variable t_(i+2). G_b
   // needs P and G only at points below b, so one pass in index order fills both.
   std::vector<T> P(slots * size), G(size);
   std::vector<unsigned> b(slots);
   // The odometer that counts the points a: a wheel per slot, holding a's digit there and that digit's limit.
   struct wheel
   {
      unsigned limit;
      unsigned value;
   };
   std::vector<wheel> odometer(slots);
   auto at_zero = [](unsigned limit) { return wheel{limit, 0u}; };
   for(std::size_t index = 0; index < size; ++index)
   {
      auto digit = [index](auto m, std::size_t s) { return index / s % (m + 1); };
      std::transform(first, last, stride.cbegin(), b.begin(), digit);
      auto counts = std::for_each(b.cbegin(), b.cend(), hyper_catalan_counts());
      auto multinomial = hyper_catalan_multinomial<T>(b.cbegin(), b.cend(), pol);
      // The partial sums of [t^b] S^r over r = 0, 1, ..., slots, but the first:
      auto running_sum = [&, r = 0u, sum = powered_hyper_catalan<T>(0, counts, multinomial, pol)]() mutable
      {
         sum += powered_hyper_catalan<T>(++r, counts, multinomial, pol);
         return sum;
      };
      // Slot i's entry is read only where b_i < m_i, so fill only the slots below the first k from which every digit
      // is at its limit, that is index >= size - stride[k]. Each entry filled is then at most G_m, so none overflows
      // unless G_m does.
      auto const filled = std::lower_bound(stride.cbegin(), stride.cend(), size - index) - stride.cbegin();
      std::generate_n(P.begin() + index * slots, filled, running_sum);
      // Neumaier's summation, started from the [b = 0] term: with it, the values beyond 2^digits in the tests are
      // within 1 ulp, where plain summation was out by up to 29.
      compensated_sum<T> total{index == 0 ? T{1} : T{0}};
      for(std::size_t i = 0; i < slots; ++i)
      {
         if(b[i] == 0)
            continue;
         std::size_t c_index = index - stride[i];
         // Sum over a <= b - e_i, counted by the odometer; (b - e_i) - a has linear index c_index - a_index.
         std::transform(b.cbegin(), b.cend(), odometer.begin(), at_zero);
         --odometer[i].limit;
         std::size_t a_index = 0;
         while(true)
         {
            total.add(P[a_index * slots + i] * G[c_index - a_index]);
            std::size_t s = 0;
            for(; s < slots; ++s)
            {
               if(odometer[s].value < odometer[s].limit)
               {
                  ++odometer[s].value;
                  a_index += stride[s];
                  break;
               }
               a_index -= odometer[s].value * stride[s];
               odometer[s].value = 0;
            }
            if(s == slots)
               break;
         }
      }
      G[index] = total.value();
   }
   return G.back();
}

// C_m = (E - 1)! / ((V - 1)! m2! m3! ...) exactly, for the type [first, last), if it fits in std::uintmax_t: the
// exponent of each prime p in it by Legendre's formula, nu_p(n!) = sum_i floor(n / p^i), then the product of the prime
// powers. The product only grows, so it overflows only if C_m does. Returns false if C_m doesn't fit, or if E - 1 is
// beyond the table of primes.
template <class ForwardIt, class Policy>
std::pair<bool, std::uintmax_t> exact_hyper_catalan(ForwardIt first, ForwardIt last, Policy const& pol)
{
   auto counts = std::for_each(first, last, hyper_catalan_counts());
   if(counts.edges > BOOST_MATH_NAMESPACE::prime(max_prime, pol))
      return {false, 0};
   // Within the table, E - 1 fits in unsigned, whose division is the faster.
   unsigned const top = counts.edges;                       // E - 1
   unsigned const bottom = counts.edges + 1 - counts.faces; // V - 1
   auto legendre = [](unsigned n, unsigned p)
   {
      unsigned exponent = 0;
      while(n >= p)
      {
         n /= p;
         exponent += n;
      }
      return exponent;
   };
   constexpr auto largest = (std::numeric_limits<std::uintmax_t>::max)();
   std::uintmax_t value = 1;
   for(unsigned i = 0; i <= max_prime; ++i)
   {
      auto const p = BOOST_MATH_NAMESPACE::prime(i, pol);
      if(p > top)
         break;
      auto less_count = [&](unsigned exponent, unsigned faces) { return exponent - legendre(faces, p); };
      auto exponent = std::accumulate(first, last, legendre(top, p) - legendre(bottom, p), less_count);
      for(; exponent != 0; --exponent)
      {
         if(value > largest / p)
            return {false, 0};
         value *= p;
      }
   }
   return {true, value};
}

// G_m exactly, for the type [first, last), if every value it needs fits in std::uintmax_t, by D. Rubine's Geode
// recurrence (arXiv:2507.04552, Theorem 8), the lesser-sum identity at m + e_k:
//
//    G_m = C_(m + e_k) - sum_{i != k : m_i >= 1} G_(m + e_k - e_i),
//
// with k the slot of the first largest count. Each term moves a face from a slot i != k to slot k, so the types needed
// are m with d_i <= m_i faces moved from each slot i != k: a box of prod_{i != k} (m_i + 1) points, filled from the
// last, every face moved, back to the first, m itself. The subtractions are of integers, so exact.
template <class ForwardIt, class Policy>
std::pair<bool, std::uintmax_t> exact_geode(ForwardIt first, ForwardIt last, Policy const& pol)
{
   std::vector<unsigned> const m(first, last);
   auto const k = std::max_element(m.cbegin(), m.cend()) - m.cbegin();
   // stride[i] is the product of m_j + 1 for j < i, j != k; stride[k] = 0 marks slot k, from which no face moves.
   std::vector<std::size_t> stride(m.size() + 1, 1);
   auto radix = [](unsigned m_i) { return std::size_t{m_i} + 1; };
   std::transform(m.cbegin(), m.cend(), std::next(stride.begin()), radix);
   stride[k + 1] = 1;
   std::partial_sum(stride.begin(), stride.end(), stride.begin(), std::multiplies<std::size_t>());
   auto const size = stride.back();
   stride[k] = 0;
   auto const total = std::accumulate(m.cbegin(), m.cend(), std::uintmax_t{0});

   std::vector<std::uintmax_t> G(size);
   std::vector<unsigned> t(m.size());
   for(std::size_t index = size; index-- != 0;)
   {
      // t = m + e_k with d_i = index / stride[i] % (m_i + 1) faces moved from each slot i != k to slot k.
      auto keep = [index](unsigned m_i, std::size_t s) { return s == 0 ? m_i : m_i - index / s % (m_i + 1); };
      std::transform(m.cbegin(), m.cend(), stride.cbegin(), t.begin(), keep);
      t[k] += total - std::accumulate(t.cbegin(), t.cend(), std::uintmax_t{0}) + 1;
      auto catalan = exact_hyper_catalan(t.cbegin(), t.cend(), pol);
      if(!catalan.first)
         return {false, 0};
      // Less G at the point with one more face moved from slot i, for each slot i != k with a face left.
      auto moved = [&](unsigned t_i, std::size_t s) { return s != 0 && t_i != 0 ? G[index + s] : std::uintmax_t{0}; };
      G[index] = std::inner_product(t.cbegin(), t.cend(), stride.cbegin(), catalan.second,
                                    std::minus<std::uintmax_t>(), moved);
   }
   return {true, G.front()};
}

template <class T, class ForwardIt, class Policy>
T hyper_catalan_imp(ForwardIt first, ForwardIt last, Policy const& pol)
{
   BOOST_MATH_STD_USING
   static_assert(!std::is_integral<T>::value, "Type T must not be an integral type");
   auto checked = check_hyper_catalan_type<T>(first, last, "boost::math::hyper_catalan<%1%>(m)", pol);
   if (!checked.first)
      return std::numeric_limits<T>::quiet_NaN();
   auto counts = std::for_each(first, checked.second, hyper_catalan_counts());
   auto multinomial = hyper_catalan_multinomial<T>(first, checked.second, pol);
   auto result = powered_hyper_catalan<T>(1, counts, multinomial, pol);
   // C_m < 2^64 leaves the result below 2^65, whatever its rounding: from there up, C_m doesn't fit in std::uintmax_t.
   constexpr int bound_exponent = std::numeric_limits<std::uintmax_t>::digits + 1;
   if(result >= ldexp(T{1}, bound_exponent))
      return result;
   // Within the factorial table, the result before its rounding to an integer is within gamma_N C_m, N = 11 D + 2 for D
   // nonzero counts, so below 2^(digits - 2 - c), with N <= 2^c, it is C_m.
   BOOST_MATH_IF_CONSTEXPR(std::numeric_limits<T>::radix == 2)
   {
      if(counts.edges < max_factorial<T>::value)
      {
         constexpr int digits = std::numeric_limits<T>::digits;
         // Each nonzero count adds at least 2 to E - 1, so D <= max_factorial / 2: if even that D leaves
         // 2^(digits - 2 - c) >= 2^65, every result here is C_m.
         constexpr int widest = hyper_catalan_bit_width(11 * (max_factorial<T>::value / 2) + 1);
         BOOST_MATH_IF_CONSTEXPR(digits - 2 - widest >= bound_exponent)
            return result;
         auto nonzero = [](auto m_k) { return m_k != 0; };
         auto const c = hyper_catalan_bit_width(11 * std::count_if(first, checked.second, nonzero) + 1); // N - 1 < 2^c
         // Scaling by 2^c is exact, and leaves a constant on the right.
         if(result * T(std::uintmax_t{1} << c) < ldexp(T{1}, digits - 2))
            return result;
      }
   }
   auto exact = exact_hyper_catalan(first, checked.second, pol);
   return exact.first ? T(exact.second) : result;
}

template <class T, class ForwardIt, class Policy>
T geode_imp(ForwardIt first, ForwardIt last, Policy const& pol)
{
   BOOST_MATH_STD_USING
   static_assert(!std::is_integral<T>::value, "Type T must not be an integral type");
   constexpr decltype(auto) function = "boost::math::geode<%1%>(m)";
   auto checked = check_hyper_catalan_type<T>(first, last, function, pol);
   if (!checked.first)
      return std::numeric_limits<T>::quiet_NaN();
   auto counts = std::for_each(first, checked.second, hyper_catalan_counts());
   if(counts.faces == 0)
      return T{1};
   // geode_at's table P has slots * prod (m_k + 1) entries, one per slot on the box {b : b <= m}, which must fit in
   // size_t; a product that doesn't is marked 0.
   auto times_radix = [](std::size_t product, std::size_t m)
   {
      return product == 0 || product > (std::numeric_limits<std::size_t>::max)() / (m + 1) ? 0 : product * (m + 1);
   };
   std::size_t const slots = std::distance(first, checked.second);
   if(std::accumulate(first, checked.second, slots, times_radix) == 0)
      return policies::raise_overflow_error<T>(function, "Type is too large.", pol);
   // The terms a = 0 of geode_at's recurrence give G_m >= sum_n n G_(m - e_n) >= 2 C_m, by the lesser-sum identity
   // C_m = sum_n G_(m - e_n), so G_m overflows if C_m does.
   auto multinomial = hyper_catalan_multinomial<T>(first, checked.second, pol);
   auto catalan = powered_hyper_catalan<T>(1, counts, multinomial, pol);
   if(!(BOOST_MATH_NAMESPACE::isfinite)(catalan))
      return policies::raise_overflow_error<T>(function, nullptr, pol);
   // As G_m >= 2 C_m, it fits in std::uintmax_t only if C_m < 2^(digits - 1).
   if(catalan < ldexp(T{1}, std::numeric_limits<std::uintmax_t>::digits - 1))
   {
      auto exact = exact_geode(first, checked.second, pol);
      if(exact.first)
         return T(exact.second);
   }
   T result = geode_at<T>(first, checked.second, pol);
   if(!(BOOST_MATH_NAMESPACE::isfinite)(result))
      return policies::raise_overflow_error<T>(function, nullptr, pol);
   return ceil(result - T{0.5});
}

} // namespace detail

// The hyper-Catalan number C[m2, m3, m4, ...]: the number of subdivisions of a roofed polygon into m2 triangles,
// m3 quadrilaterals, m4 pentagons, and so on. The type is the integers in [first, last), which are read more than once
// (so forward iterators), or a braced list.
BOOST_MATH_EXPORT template <class T, class ForwardIt, class Policy>
inline T hyper_catalan(ForwardIt first, ForwardIt last, Policy const& pol)
{
   return detail::hyper_catalan_imp<T>(first, last, pol);
}

BOOST_MATH_EXPORT template <class T, class ForwardIt>
inline T hyper_catalan(ForwardIt first, ForwardIt last)
{
   return detail::hyper_catalan_imp<T>(first, last, policies::policy<>());
}

BOOST_MATH_EXPORT template <class T, class Policy>
inline T hyper_catalan(std::initializer_list<unsigned> m, Policy const& pol)
{
   return detail::hyper_catalan_imp<T>(m.begin(), m.end(), pol);
}

BOOST_MATH_EXPORT template <class T>
inline T hyper_catalan(std::initializer_list<unsigned> m)
{
   return detail::hyper_catalan_imp<T>(m.begin(), m.end(), policies::policy<>());
}

// The Geode coefficient G[m2, m3, m4, ...], defined by S - 1 = (t2 + t3 + ...) G.
BOOST_MATH_EXPORT template <class T, class ForwardIt, class Policy>
inline T geode(ForwardIt first, ForwardIt last, Policy const& pol)
{
   return detail::geode_imp<T>(first, last, pol);
}

BOOST_MATH_EXPORT template <class T, class ForwardIt>
inline T geode(ForwardIt first, ForwardIt last)
{
   return detail::geode_imp<T>(first, last, policies::policy<>());
}

BOOST_MATH_EXPORT template <class T, class Policy>
inline T geode(std::initializer_list<unsigned> m, Policy const& pol)
{
   return detail::geode_imp<T>(m.begin(), m.end(), pol);
}

BOOST_MATH_EXPORT template <class T>
inline T geode(std::initializer_list<unsigned> m)
{
   return detail::geode_imp<T>(m.begin(), m.end(), policies::policy<>());
}

BOOST_MATH_NAMESPACE_END

#endif // BOOST_MATH_SPECIAL_FUNCTIONS_HYPER_CATALAN_HPP
