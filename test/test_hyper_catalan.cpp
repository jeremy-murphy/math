//  Copyright Jeremy W. Murphy 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)
//
// Values are from N. J. Wildberger and D. Rubine, "A Hyper-Catalan Series Solution to Polynomial Equations, and the
// Geode", Amer. Math. Monthly 132 (2025), 383-402, unless noted.

#ifndef BOOST_MATH_BUILD_MODULE
#include <boost/math/special_functions/hyper_catalan.hpp>
#else
import boost.math;
#endif

#include "math_unit_test.hpp"
#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <array>
#include <forward_list>
#include <cstdint>
#include <functional>
#include <iterator>
#include <stdexcept>
#include <vector>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#endif

using boost::math::geode;
using boost::math::hyper_catalan;

namespace {

using type = std::vector<unsigned>;

// Every type m with sum_k weight(k) m_k == total, for shapes k = 2, ..., max_k (slot k - 2), passed to f.
void for_each_type(unsigned total, unsigned max_k, std::function<unsigned(unsigned)> const& weight,
                   std::function<void(type const&)> const& f)
{
   type m(max_k - 1, 0);
   std::function<void(unsigned, unsigned)> recurse = [&](unsigned k, unsigned remaining)
   {
      if(remaining == 0)
      {
         f(m);
         return;
      }
      if(k > max_k)
         return;
      unsigned w = weight(k);
      for(unsigned count = 0; count * w <= remaining; ++count)
      {
         m[k - 2] = count;
         recurse(k + 1, remaining - count * w);
      }
      m[k - 2] = 0;
   };
   recurse(2, total);
}

template <class Real>
void test_bi_tri_arrays()
{
   // Page 394: the Bi-Tri array C[m2, m3]; row m2 = 0..7, column m3 = 0..5.
   static const std::uint64_t C[8][6] = {
      {1, 1, 3, 12, 55, 273},
      {1, 5, 28, 165, 1001, 6188},
      {2, 21, 180, 1430, 10920, 81396},
      {5, 84, 990, 10010, 92820, 813960},
      {14, 330, 5005, 61880, 678300, 6864396},
      {42, 1287, 24024, 352716, 4476780, 51482970},
      {132, 5005, 111384, 1899240, 27457584, 354323970},
      {429, 19448, 503880, 9806280, 159352050, 2283421140},
   };
   // Page 399: the Geode Bi-Tri array G[m2, m3].
   static const std::uint64_t G[8][6] = {
      {1, 3, 12, 55, 273, 1428},
      {2, 16, 110, 728, 4760, 31008},
      {5, 70, 702, 6160, 50388, 395010},
      {14, 288, 3850, 42432, 418950, 3853696},
      {42, 1155, 19448, 259350, 3010700, 31870410},
      {132, 4576, 93366, 1466080, 19612560, 235282320},
      {429, 18018, 433160, 7845024, 119041650, 1598394798},
      {1430, 70720, 1961256, 40310400, 685026342, 10189625600ull},
   };
   for(unsigned m2 = 0; m2 < 8; ++m2)
   {
      for(unsigned m3 = 0; m3 < 6; ++m3)
      {
         CHECK_EQUAL(hyper_catalan<Real>({m2, m3}), Real(C[m2][m3]));
         CHECK_EQUAL(geode<Real>({m2, m3}), Real(G[m2][m3]));
      }
   }
}

template <class Real>
void test_listed_values()
{
   // Catalan numbers.
   static const std::uint64_t catalan[] = {1, 1, 2, 5, 14, 42, 132, 429, 1430, 4862, 16796, 58786, 208012, 742900};
   for(unsigned n = 0; n < sizeof(catalan) / sizeof(catalan[0]); ++n)
      CHECK_EQUAL(hyper_catalan<Real>({n}), Real(catalan[n]));
   type empty;
   CHECK_EQUAL(hyper_catalan<Real>(empty.begin(), empty.end()), Real{1});
   CHECK_EQUAL(hyper_catalan<Real>({0, 0, 0}), Real{1});

   // Figure 3 and the face layers of S on page 398: [type, C].
   struct entry { type m; std::uint64_t value; };
   const std::vector<entry> c_values = {
      {{2, 0, 1}, 28},
      {{1}, 1}, {{0, 1}, 1}, {{0, 0, 1}, 1},
      {{2}, 2}, {{1, 1}, 5}, {{0, 2}, 3}, {{1, 0, 1}, 6}, {{0, 1, 1}, 7}, {{0, 0, 2}, 4},
      {{3}, 5}, {{2, 1}, 21}, {{1, 2}, 28}, {{0, 3}, 12}, {{2, 0, 1}, 28}, {{1, 1, 1}, 72}, {{1, 0, 2}, 45},
      {{0, 2, 1}, 45}, {{0, 1, 2}, 55}, {{0, 0, 3}, 22},
      {{4}, 14}, {{3, 1}, 84}, {{2, 2}, 180}, {{1, 3}, 165}, {{0, 4}, 55}, {{3, 0, 1}, 120}, {{2, 1, 1}, 495},
      {{1, 2, 1}, 660}, {{0, 3, 1}, 286}, {{2, 0, 2}, 330}, {{1, 1, 2}, 858}, {{0, 2, 2}, 546}, {{1, 0, 3}, 364},
      {{0, 1, 3}, 455}, {{0, 0, 4}, 140},
      // The vertex layer v^6 on page 397: 14 t2^4 + 21 t2^2 t3 + 3 t3^2 + 6 t2 t4 + t5.
      {{2, 1}, 21}, {{1, 0, 1}, 6}, {{0, 0, 0, 1}, 1},
   };
   for(auto const& e : c_values)
      CHECK_EQUAL(hyper_catalan<Real>(e.m.begin(), e.m.end()), Real(e.value));

   // The Geode terms on page 399, and G[1,0,1], G[2,0,2], G[3,0,3] from the text.
   const std::vector<entry> g_values = {
      {{}, 1}, {{1}, 2}, {{0, 1}, 3}, {{0, 0, 1}, 4},
      {{2}, 5}, {{1, 1}, 16}, {{0, 2}, 12}, {{1, 0, 1}, 23}, {{0, 1, 1}, 33}, {{0, 0, 2}, 22},
      {{3}, 14}, {{2, 1}, 70}, {{1, 2}, 110}, {{0, 3}, 55}, {{2, 0, 1}, 106}, {{1, 1, 1}, 319}, {{1, 0, 2}, 224},
      {{2, 0, 2}, 1549}, {{3, 0, 3}, 145687},
   };
   for(auto const& e : g_values)
      CHECK_EQUAL(geode<Real>(e.m.begin(), e.m.end()), Real(e.value));

   // Iterators over other integer types, including pointers into an array.
   std::array<int, 3> ints{{2, 1, 1}};
   CHECK_EQUAL(hyper_catalan<Real>(ints.begin(), ints.end()), Real{495});
   std::vector<std::size_t> sizes{1, 1, 1};
   CHECK_EQUAL(geode<Real>(sizes.begin(), sizes.end()), Real{319});
   const long counts[] = {1, 1, 1};
   CHECK_EQUAL(geode<Real>(std::begin(counts), std::end(counts)), Real{319});
   // Forward iterators that are not random access: the counts are read more than once. The trailing zero is ignored.
   const std::forward_list<unsigned> listed{2, 0, 1, 0};
   CHECK_EQUAL(hyper_catalan<Real>(listed.begin(), listed.end()), Real{28});
   const std::forward_list<short> quadrilateral{0, 1, 0, 0};
   CHECK_EQUAL(hyper_catalan<Real>(quadrilateral.begin(), quadrilateral.end()), Real{1});
}

// Sums of C_m over layers of S, page 397.
template <class Real>
void test_layer_sums()
{
   // Vertex layers, V - 2 = sum (k - 1) m_k: the little Schroeder numbers.
   static const std::uint64_t schroeder[] = {1, 1, 3, 11, 45, 197, 903, 4279, 20793, 103049};
   for(unsigned d = 0; d < sizeof(schroeder) / sizeof(schroeder[0]); ++d)
   {
      Real sum = 0;
      for_each_type(d, d + 1, [](unsigned k) { return k - 1; }, [&](type const& m) { sum += hyper_catalan<Real>(m.begin(), m.end()); });
      CHECK_EQUAL(sum, Real(schroeder[d]));
   }
   // Edge layers, E - 1 = sum k m_k: the Riordan numbers.
   static const std::uint64_t riordan[] = {1, 0, 1, 1, 3, 6, 15, 36, 91, 232, 603};
   for(unsigned e = 0; e < sizeof(riordan) / sizeof(riordan[0]); ++e)
   {
      Real sum = 0;
      for_each_type(e, (std::max)(e, 2u), [](unsigned k) { return k; }, [&](type const& m) { sum += hyper_catalan<Real>(m.begin(), m.end()); });
      CHECK_EQUAL(sum, Real(riordan[e]));
   }
   // Page 394: the alternating sums of the cross diagonals of the Bi-Tri array vanish, 0 = 1 - 1 = 2 - 5 + 3 = ...,
   // since S[f, -f] = 1 when S1 = t2 + t3 = 0.
   for(unsigned f = 1; f < 16; ++f)
   {
      Real sum = 0;
      for(unsigned m3 = 0; m3 <= f; ++m3)
         sum += (m3 % 2 ? -1 : 1) * hyper_catalan<Real>({f - m3, m3});
      CHECK_EQUAL(sum, Real{0});
   }
}

template <class Real>
void test_identities()
{
   // Single shapes: G[0, ..., 0, m] = C[0, ..., 0, m + 1].
   for(unsigned slot = 0; slot < 4; ++slot)
   {
      for(unsigned m = 0; m < 8; ++m)
      {
         type g(slot + 1, 0), c(slot + 1, 0);
         g[slot] = m;
         c[slot] = m + 1;
         CHECK_EQUAL(geode<Real>(g.begin(), g.end()), hyper_catalan<Real>(c.begin(), c.end()));
      }
   }
#ifndef BOOST_MATH_BUILD_MODULE
   // The bi-tri closed form (conjectured on page 399, proved in D. Rubine, arXiv:2507.04552, Theorem 9):
   // G[m2, m3] = (2 m2 + 3 m3 + 3)! / ((2 m2 + 2 m3 + 3)(m2 + m3 + 1)(m2 + 2 m3 + 2)! m2! m3!).
   for(unsigned m2 = 0; m2 < 12; ++m2)
   {
      for(unsigned m3 = 0; m3 < 10; ++m3)
      {
         using boost::multiprecision::cpp_bin_float_100;
         cpp_bin_float_100 value = boost::math::factorial<cpp_bin_float_100>(2 * m2 + 3 * m3 + 3)
            / (cpp_bin_float_100(2 * m2 + 2 * m3 + 3) * (m2 + m3 + 1) * boost::math::factorial<cpp_bin_float_100>(m2 + 2 * m3 + 2)
               * boost::math::factorial<cpp_bin_float_100>(m2) * boost::math::factorial<cpp_bin_float_100>(m3));
         // Each is below 2^64, so computed in integers and rounded once: exact, or correctly rounded.
         CHECK_EQUAL(geode<Real>({m2, m3}), Real(round(value).template convert_to<std::uint64_t>()));
      }
   }
#endif
   // The lesser-sum identity C_m = sum_{j : m_j >= 1} G_(m - e_j), from S - 1 = S1 G.
   for(unsigned m2 = 0; m2 < 5; ++m2)
      for(unsigned m3 = 0; m3 < 4; ++m3)
         for(unsigned m4 = 0; m4 < 3; ++m4)
            for(unsigned m5 = 0; m5 < 3; ++m5)
            {
               type m{m2, m3, m4, m5};
               if(m2 + m3 + m4 + m5 == 0)
                  continue;
               Real sum = 0;
               for(std::size_t j = 0; j < m.size(); ++j)
               {
                  if(m[j] == 0)
                     continue;
                  type lesser = m;
                  --lesser[j];
                  sum += geode<Real>(lesser.begin(), lesser.end());
               }
               CHECK_EQUAL(sum, hyper_catalan<Real>(m.begin(), m.end()));
            }
}

#ifndef BOOST_MATH_BUILD_MODULE
// Values beyond 2^53 with up to six shapes, against geode in 50 digits: within 1 ulp, where plain summation was out
// by 2 to 10 ulps on each of these.
void test_large_values()
{
   using boost::multiprecision::cpp_bin_float_50;
   const type types[] = {{120}, {4, 4, 4, 4}, {2, 2, 2, 2, 2, 2}, {40, 3, 1}, {1, 2, 3, 4, 3}, {30, 0, 0, 7}};
   for(auto const& m : types)
      CHECK_ULP_CLOSE(static_cast<double>(geode<cpp_bin_float_50>(m.begin(), m.end())), geode<double>(m.begin(), m.end()), 1);
}

// C_m = (E - 1)! / ((V - 1)! m2! m3! ...) in integers.
boost::multiprecision::cpp_int exact_hyper_catalan(type const& m)
{
   using boost::multiprecision::cpp_int;
   auto factorial = [](unsigned n)
   {
      cpp_int product = 1;
      for(unsigned i = 2; i <= n; ++i)
         product *= i;
      return product;
   };
   unsigned edges = 0, vertices = 1; // E - 1 and V - 1
   cpp_int counts = 1;
   for(std::size_t i = 0; i < m.size(); ++i)
   {
      edges += (i + 2) * m[i];
      vertices += (i + 1) * m[i];
      counts *= factorial(m[i]);
   }
   return factorial(edges) / (factorial(vertices) * counts);
}

// Below 2^64 both functions compute in integers, so each value is the exact one, rounded once to Real: exact below
// 2^digits, correctly rounded above. Every type with sum k m_k <= 60 over the shapes k = 2 ... 5: hyper_catalan against
// the factorials, and geode below 2^digits by the lesser-sum identity C_m = sum_j G_(m - e_j), in integers.
template <class Real>
void test_exact_below_2_64()
{
   using boost::multiprecision::cpp_int;
   cpp_int const limit = cpp_int(1) << 64, below_digits = cpp_int(1) << std::numeric_limits<Real>::digits;
   for(unsigned total = 1; total <= 60; ++total)
   {
      for_each_type(total, 5, [](unsigned k) { return k; }, [&](type const& m)
      {
         cpp_int const c = exact_hyper_catalan(m);
         if(c < limit)
            CHECK_EQUAL(hyper_catalan<Real>(m.begin(), m.end()), Real(c.convert_to<std::uint64_t>()));
         if(c >= below_digits)
            return;
         cpp_int sum = 0;
         for(std::size_t j = 0; j < m.size(); ++j)
         {
            if(m[j] == 0)
               continue;
            type lesser = m;
            --lesser[j];
            sum += cpp_int(geode<Real>(lesser.begin(), lesser.end()));
         }
         CHECK_EQUAL(sum, c);
      });
   }
   // Values that geode_at's floating-point recurrence rounded wrongly in float or double, computed in integers with
   // D. Rubine's SymPy code (arXiv:2507.13045, Solution 22).
   struct entry { type m; std::uint64_t value; };
   const entry values[] = {
      {{0, 2, 2, 0, 0, 2}, 12523689}, {{0, 2, 1, 2, 1}, 15879177}, {{0, 2, 0, 3, 0, 1}, 8509997},
      {{4, 1, 0, 0, 8}, 4905994654993679}, {{0, 8, 7}, 5469612348818475}, {{1, 16, 1}, 4956225268991535},
      {{6, 4, 0, 4}, 4597932499260009}, {{2, 2, 2, 2, 2, 2}, 530401433120292060u},
      {{1, 2, 3, 4, 3}, 2276274726297838760u}, {{0, 25}, 6568517413771094628u}};
   for(auto const& e : values)
      CHECK_EQUAL(geode<Real>(e.m.begin(), e.m.end()), Real(e.value));
}

// Geode coefficients from D. Rubine: the entries after Solution 22 of arXiv:2507.13045, and G[n, n, n, n] for
// n = 1 ... 6 from "Computing the 4D Geode", arXiv:2512.21785. They are exact in 50 digits, and within 1 ulp in double.
void test_rubine_values()
{
   using boost::multiprecision::cpp_bin_float_50;
   using boost::multiprecision::cpp_int;
   struct entry { type m; const char* value; };
   const entry values[] = {
      {{2, 2, 2}, "669123"}, {{2, 3, 2}, "8754130"}, {{3, 3, 1}, "2580200"}, {{3, 2, 2}, "5826660"},
      {{3, 3, 2}, "88952776"}, {{3, 3, 0, 1}, "3836840"}, {{3, 2, 1, 1}, "16990113"}, {{4, 3}, "259350"},
      {{4, 2, 1}, "1230250"}, {{4, 3, 1}, "18907196"}, {{4, 1, 2}, "1896650"}, {{4, 2, 2}, "43560528"},
      {{4, 3, 2}, "762192600"}, {{4, 2, 0, 1}, "1872850"}, {{4, 3, 0, 1}, "28713476"}, {{4, 1, 1, 1}, "5648272"},
      {{4, 2, 1, 1}, "129754776"},
      {{1, 1, 1, 1}, "12344"}, {{2, 2, 2, 2}, "2408941884"}, {{3, 3, 3, 3}, "894971463204720"},
      {{4, 4, 4, 4}, "446324644841317281200"}, {{5, 5, 5, 5}, "263656050352833337510832640"},
      {{6, 6, 6, 6}, "173882340006327290808417397911384"}};
   for(auto const& e : values)
   {
      cpp_bin_float_50 const exact{cpp_int(e.value)};
      CHECK_EQUAL(geode<cpp_bin_float_50>(e.m.begin(), e.m.end()), exact);
      CHECK_ULP_CLOSE(static_cast<double>(exact), geode<double>(e.m.begin(), e.m.end()), 1);
   }
}

// Near the largest double: each value that fits is within a few tens of ulps of one computed in 100 digits, and each
// that does not raises an overflow error. Forming binomial(E, F) before dividing by E used to overflow up to a factor of
// about E early, and binomial_coefficient's beta function loses hundreds of ulps at these sizes.
void test_near_overflow()
{
   using big = boost::multiprecision::cpp_bin_float_100;
   struct family { type base; std::size_t slot; unsigned from, to; };
   const family families[] = {
      {{0}, 0, 490, 530}, {{0, 0}, 1, 350, 385}, {{1, 0}, 1, 350, 385}, {{0, 0, 1}, 0, 490, 530},
      {{0, 0, 0, 0}, 3, 180, 215}, {{2, 3, 0}, 2, 250, 290}};
   for(auto const& f : families)
   {
      for(unsigned k = f.from; k <= f.to; ++k)
      {
         type m = f.base;
         m[f.slot] = k;
         big exact = hyper_catalan<big>(m.begin(), m.end());
         if(exact <= big{(std::numeric_limits<double>::max)()})
            CHECK_ULP_CLOSE(static_cast<double>(exact), hyper_catalan<double>(m.begin(), m.end()), 64);
         else
            CHECK_THROW(hyper_catalan<double>(m.begin(), m.end()), std::overflow_error);
      }
   }
}

// geode near the largest double: each value that fits is within 8 ulps (at most 5 on x86-64) of the same recurrence in
// 50 digits, and each that does not raises an overflow error. Bounding G_m by C_(m + e_2) used to raise the error for
// values that fit, such as [0, 376], and so did geode_at's unused entries of P at [511, 0, 1].
void test_geode_near_overflow()
{
   using boost::multiprecision::cpp_bin_float_50;
   struct family { type base; std::size_t slot; unsigned from, to; };
   const family families[] = {
      {{0, 0}, 1, 370, 380}, {{1, 0}, 1, 366, 376}, {{0, 0, 1}, 0, 506, 516}, {type(10, 0), 9, 208, 218}};
   for(auto const& f : families)
   {
      for(unsigned k = f.from; k <= f.to; ++k)
      {
         type m = f.base;
         m[f.slot] = k;
         auto exact = geode<cpp_bin_float_50>(m.begin(), m.end());
         if(exact <= cpp_bin_float_50{(std::numeric_limits<double>::max)()})
            CHECK_ULP_CLOSE(static_cast<double>(exact), geode<double>(m.begin(), m.end()), 8);
         else
            CHECK_THROW(geode<double>(m.begin(), m.end()), std::overflow_error);
      }
   }
}
#endif

void test_errors()
{
   CHECK_THROW(hyper_catalan<double>({200, 200}), std::overflow_error);
   CHECK_THROW(geode<double>({200, 200}), std::overflow_error);
   // Each count fits in unsigned, but E - 1 = sum k m_k doesn't:
   unsigned const half = (std::numeric_limits<unsigned>::max)() / 2 + 1;
   CHECK_THROW(hyper_catalan<double>({half}), std::overflow_error);
   CHECK_THROW(geode<double>({0, half}), std::overflow_error);
   // E - 1 and G_m are small, but geode's box of 2^64 points doesn't fit in size_t:
   type const wide(64, 1);
   CHECK_THROW(geode<double>(wide.begin(), wide.end()), std::overflow_error);
   std::vector<int> negative{1, -1};
   CHECK_THROW(hyper_catalan<double>(negative.begin(), negative.end()), std::domain_error);
   CHECK_THROW(geode<double>(negative.begin() + 1, negative.end()), std::domain_error);
}

} // namespace

int main()
{
   test_bi_tri_arrays<double>();
   test_bi_tri_arrays<long double>();
   test_listed_values<float>();
   test_listed_values<double>();
   test_layer_sums<double>();
   test_identities<double>();
#ifndef BOOST_MATH_BUILD_MODULE
   test_bi_tri_arrays<boost::multiprecision::cpp_bin_float_50>();
   test_listed_values<boost::multiprecision::cpp_bin_float_50>();
   test_layer_sums<boost::multiprecision::cpp_bin_float_50>();
   test_identities<boost::multiprecision::cpp_bin_float_50>();
   test_large_values();
   test_near_overflow();
   test_geode_near_overflow();
   test_exact_below_2_64<float>();
   test_exact_below_2_64<double>();
   test_exact_below_2_64<long double>();
   test_rubine_values();
#endif
   test_errors();
   return boost::math::test::report_errors();
}
