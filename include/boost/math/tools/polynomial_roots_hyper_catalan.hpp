//  Copyright Jeremy W. Murphy 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)
//
// Roots of a polynomial by the hyper-Catalan series of N. J. Wildberger and D. Rubine, "A Hyper-Catalan Series
// Solution to Polynomial Equations, and the Geode", Amer. Math. Monthly 132 (2025), 383-402.
//
// The equation 0 = c0 - c1 x + c2 x^2 + c3 x^3 + ... has the formal zero x = (c0 / c1) S[t2, t3, ...], with
// t_k = c0^(k-1) c_k / c1^k and S = sum_m C_m t^m the generating series of the hyper-Catalan numbers (Theorem 7).
// Applied to the Taylor expansion of p about an approximation x0, with b_k the Taylor coefficients, s = -b0 / b1 the
// Newton step and t_k = -s^(k-1) b_k / b1, it gives the correction x1 = x0 + s S: the "bootstrapping" of Section 8.
// The term t^m carries b0^(V_m - 2), so keeping the terms with V_m - 2 <= N gives a step of convergence order N + 2.

#ifndef BOOST_MATH_TOOLS_POLYNOMIAL_ROOTS_HYPER_CATALAN_HPP
#define BOOST_MATH_TOOLS_POLYNOMIAL_ROOTS_HYPER_CATALAN_HPP

#include <boost/math/tools/config.hpp>
#include <boost/math/tools/assert.hpp>
#include <boost/math/tools/detail/polynomial_roots_polish.hpp>
#include <boost/math/tools/precision.hpp>
#include <boost/math/constants/constants.hpp>
#include <boost/math/tools/detail/complex_from_real.hpp>
#include <boost/math/special_functions/fpclassify.hpp>

#ifndef BOOST_MATH_BUILD_MODULE
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <limits>
#include <numeric>
#include <type_traits>
#include <utility>
#include <vector>
#endif

BOOST_MATH_NAMESPACE_BEGIN namespace tools {
namespace hyper_catalan_roots_detail {

// A set of types m = [m2, m3, ...] closed under removing faces, as a prefix tree in depth-first order. Each node adds
// one face, a k-gon's worth (shape k, for the variable t_k), to its parent's type, and the shapes along a path from
// the root never decrease, so each type appears once. Node 0 is the empty type.
struct shape_tree
{
   std::vector<std::size_t> parent;
   std::vector<std::size_t> subtree_end; // one past the last node of the subtree rooted at each node
   std::vector<unsigned> shape;

   std::size_t size() const { return parent.size(); }

   // Writes the shapes of the type of node i to out, in nondecreasing order: the path from the root.
   template <class OutputIt>
   auto parts(std::size_t i, OutputIt out) const
   {
      if(i == 0)
         return out;
      out = parts(parent[i], out);
      *out++ = shape[i];
      return out;
   }

   // The child of node with shape k, or size() if there is none or node is size(). A node's children follow it in
   // increasing shape, each starting where the subtree of the one before ends.
   auto child(std::size_t node, unsigned k) const
   {
      if(node == size())
         return node;
      auto next = node + 1;
      while(next != subtree_end[node] && shape[next] < k)
         next = subtree_end[next];
      return next != subtree_end[node] && shape[next] == k ? next : size();
   }
};

// A shape tree with the counts of each node's type, which only building a term table needs.
struct annotated_shape_tree : shape_tree
{
   std::vector<unsigned> run;            // the multiplicity of shape[i] in the type of node i: m_(shape[i])
   std::vector<std::uintmax_t> vertices; // V - 2
   std::vector<std::uintmax_t> edges;    // E - 1
   std::vector<std::uintmax_t> faces;    // F
};

// Grows the tree of the types that keep(vertices, faces) accepts, with shapes 2 ... max_shape. keep must be monotone,
// rejecting every type with at least as many vertices and faces as one it rejects, so the set is closed under removing
// faces, and it must accept finitely many types.
template <class Keep>
auto make_shape_tree(unsigned max_shape, Keep keep)
{
   annotated_shape_tree tree;
   auto push = [&tree](std::size_t parent, unsigned shape, unsigned run, std::uintmax_t vertices, std::uintmax_t edges,
                       std::uintmax_t faces)
   {
      tree.parent.push_back(parent);
      tree.subtree_end.push_back(0);
      tree.shape.push_back(shape);
      tree.run.push_back(run);
      tree.vertices.push_back(vertices);
      tree.edges.push_back(edges);
      tree.faces.push_back(faces);
   };
   // Adds the subtree below node, with shapes from first up; it is passed itself, to recurse.
   auto grow = [&](auto const& self, std::size_t node, unsigned first) -> void
   {
      for(unsigned k = first; k <= max_shape; ++k)
      {
         std::uintmax_t vertices = tree.vertices[node] + (k - 1);
         std::uintmax_t faces = tree.faces[node] + 1;
         if(!keep(vertices, faces))
            continue;
         std::size_t child = tree.size();
         push(node, k, tree.shape[node] == k ? tree.run[node] + 1 : 1, vertices, tree.edges[node] + k, faces);
         self(self, child, k);
         tree.subtree_end[child] = tree.size();
      }
   };
   push(0, 0, 0, 0, 0, 0);
   grow(grow, 0, 2);
   tree.subtree_end[0] = tree.size();
   return tree;
}

// The hyper-Catalan number of every node, from its parent's: adding a k-gon to a type with E edges and V vertices
// multiplies (E - 1)! / ((V - 1)! m!) by E (E + 1) ... (E + k - 1) / (V (V + 1) ... (V + k - 2) m_k).
template <class Real, class OutputIt>
auto hyper_catalan_numbers(annotated_shape_tree const& tree, OutputIt out)
{
   // The integers 0, 1, 2, ..., with E and V at 1 and 2, so that E + edges[i] and V + vertices[i] are at node i's E
   // and V. Each count is at most the largest edges.
   std::vector<Real> integers(*std::max_element(tree.edges.cbegin(), tree.edges.cend()) + 2);
   std::iota(integers.begin(), integers.end(), Real{0});
   auto const E = integers.cbegin() + 1, V = integers.cbegin() + 2;
   std::vector<Real> C(tree.size());
   C[0] = 1;
   for(std::size_t i = 1; i < tree.size(); ++i)
   {
      std::size_t p = tree.parent[i];
      // The factors E_p ... E_i - 1 and V_p ... V_i - 1.
      Real value = std::accumulate(E + tree.edges[p], E + tree.edges[i], C[p], std::multiplies<Real>());
      value = std::accumulate(V + tree.vertices[p], V + tree.vertices[i], value, std::divides<Real>());
      C[i] = value / Real(tree.run[i]);
   }
   return std::copy(C.cbegin(), C.cend(), out);
}

// The Geode coefficient of every node, by G = 1 + U G with U = sum_n t_n (1 + S + ... + S^(n-1)): every term is
// positive. For a type b and each shape n in it, with c = b - e_n,
//
//    G_b = sum_n sum_{a <= c} P_n(a) G_(c - a),   P_n(a) = sum_{j < n} [t^a] S^j,
//
// where [t^a] S^j = j (j + E - 2)! / ((j + V - 2)! a!) for a != [], so
// [t^a] S^(j+1) / [t^a] S^j = (j + 1)(j + E - 1) / (j (j + V - 1)).
template <class Real, class OutputIt>
auto geode_numbers(annotated_shape_tree const& tree, OutputIt out)
{
   std::vector<Real> C;
   C.reserve(tree.size());
   hyper_catalan_numbers<Real>(tree, std::back_inserter(C));
   // The parts of every type, flattened: those of node i are shapes[offset[i]] ... shapes[offset[i + 1] - 1].
   std::vector<unsigned> shapes;
   std::vector<std::size_t> offset(tree.size() + 1, 0);
   for(std::size_t i = 0; i < tree.size(); ++i)
   {
      tree.parts(i, std::back_inserter(shapes));
      offset[i + 1] = shapes.size();
   }
   auto P = [&](unsigned n, std::size_t a) -> Real
   {
      if(a == 0)
         return Real(n);
      Real E = Real(tree.edges[a] + 1), V = Real(tree.vertices[a] + 2);
      Real term = C[a], sum = 0;
      for(unsigned j = 1; j < n; ++j)
      {
         sum += term;
         term *= Real(j + 1) / Real(j) * (Real(j) + E - 1) / (Real(j) + V - 1);
      }
      return sum;
   };

   // Every proper part of a type has fewer faces, so process the types by face count.
   std::vector<std::size_t> by_faces(tree.size());
   std::iota(by_faces.begin(), by_faces.end(), std::size_t{0});
   auto fewer_faces = [&](std::size_t x, std::size_t y) { return tree.faces[x] < tree.faces[y]; };
   std::stable_sort(by_faces.begin(), by_faces.end(), fewer_faces);

   std::vector<Real> G(tree.size(), Real{0});
   G[0] = 1;
   std::vector<std::pair<unsigned, unsigned> > groups, c; // (shape, multiplicity)
   std::vector<unsigned> taken;
   // Whether a wheel of the odometer below has taken all of its group.
   auto full = [](unsigned count, std::pair<unsigned, unsigned> const& group) { return count == group.second; };
   // The node of a type is the end of its path from the root, which adds its groups' faces in increasing shape.
   auto descend = [&tree](std::size_t node, std::pair<unsigned, unsigned> const& faces)
   {
      for(unsigned i = 0; i != faces.second; ++i)
         node = tree.child(node, faces.first);
      return node;
   };
   // The faces of a group of c that a takes, and those that it leaves to c - a.
   auto taken_faces = [](std::pair<unsigned, unsigned> const& group, unsigned count)
   {
      return std::make_pair(group.first, count);
   };
   auto left_faces = [](std::pair<unsigned, unsigned> const& group, unsigned count)
   {
      return std::make_pair(group.first, group.second - count);
   };
   for(std::size_t b : by_faces)
   {
      if(b == 0)
         continue;
      // b grouped by shape: its parts are in nondecreasing order.
      auto const b_last = shapes.cbegin() + offset[b + 1];
      groups.clear();
      for(auto run = shapes.cbegin() + offset[b]; run != b_last;)
      {
         auto const next = std::upper_bound(run, b_last, *run);
         groups.push_back({*run, next - run});
         run = next;
      }
      Real value = 0;
      for(auto group = groups.cbegin(); group != groups.cend(); ++group)
      {
         unsigned n = group->first;
         // c = b - e_n.
         c = groups;
         auto const c_n = c.begin() + (group - groups.cbegin());
         if(--c_n->second == 0)
            c.erase(c_n);
         // Every a <= c, by an odometer on the multiplicities.
         taken.assign(c.size(), 0u);
         while(true)
         {
            auto const a = std::inner_product(c.cbegin(), c.cend(), taken.cbegin(), std::size_t{0}, descend,
                                              taken_faces);
            auto const rest = std::inner_product(c.cbegin(), c.cend(), taken.cbegin(), std::size_t{0}, descend,
                                                 left_faces);
            BOOST_MATH_ASSERT_MSG(a != tree.size() && rest != tree.size(),
                                  "The truncation must keep a set of types closed under removing faces.");
            value += P(n, a) * G[rest];
            // The next a: the first wheel that is not full turns, and the full ones before it go back to zero.
            auto const wheel = std::mismatch(taken.begin(), taken.end(), c.cbegin(), full).first;
            std::fill(taken.begin(), wheel, 0u);
            if(wheel == taken.end())
               break;
            ++*wheel;
         }
      }
      G[b] = value;
   }
   return std::copy(G.cbegin(), G.cend(), out);
}

// The truncated series as a list of coefficients over a shape tree.
template <class Real>
struct term_table
{
   shape_tree tree;
   std::vector<Real> coefficient;
   // The largest k with a t_k in the table; a step needs the Taylor coefficients b_0 ... b_max_shape.
   unsigned max_shape = 1;
};

// sum_i coefficient[i] t^(type of node i), skipping the subtrees of shapes above max_shape: their t_k are zero. t[k] is
// t_k for 2 <= k <= max_shape, and monomial is scratch space for table.tree.size() values.
template <class Real, class RandomIt, class ScratchIt>
auto evaluate_table(term_table<Real> const& table, RandomIt t, std::size_t max_shape, ScratchIt monomial)
{
   using Complex = typename std::iterator_traits<RandomIt>::value_type;
   shape_tree const& tree = table.tree;
   monomial[0] = Complex{1};
   Complex sum = Complex{table.coefficient[0]};
   for(std::size_t i = 1; i < tree.size();)
   {
      unsigned k = tree.shape[i];
      if(k > max_shape)
      {
         i = tree.subtree_end[i];
         continue;
      }
      monomial[i] = monomial[tree.parent[i]] * t[k];
      sum += monomial[i] * table.coefficient[i];
      ++i;
   }
   return sum;
}

} // namespace hyper_catalan_roots_detail

namespace hyper_catalan {

// Truncations: which terms of S a step keeps for a given order N. A truncation supplies
//    static bool keeps(std::uintmax_t vertices, std::uintmax_t faces, unsigned order),
// which is passed V_m - 2 and F_m, must be monotone in both and must keep finitely many types; and
//    static std::size_t max_shape(unsigned order, std::size_t degree),
// the largest k for which a kept type can contain a k-gon, at least 1.

// Keeps the terms with V_m - 2 <= N, the fewest that give convergence order N + 2. N = 0 is Newton's method, N = 1 is
// Chebyshev's, and in general this is the Euler-Chebyshev family (Section 10: the vertex layers are Lagrange's series
// reversion).
BOOST_MATH_EXPORT struct vertex_layers
{
   static auto keeps(std::uintmax_t vertices, std::uintmax_t, unsigned order) { return vertices <= order; }
   static auto max_shape(unsigned order, std::size_t degree) { return (std::min)(std::size_t{order} + 1, degree); }
};

// Evaluations: how the kept terms are summed. An evaluation supplies
//    template <class Real, class Truncation> static term_table<Real> build(unsigned order, std::size_t degree);
//    template <class Real, class RandomIt, class ScratchIt>
//    static Complex evaluate(term_table<Real> const&, RandomIt t, std::size_t max_shape, ScratchIt scratch);
// where t is a random-access iterator with t[k] = t_k for 2 <= k <= max_shape, Complex is its value type, and scratch
// is a random-access iterator to space for one value per node of the table's tree.

// S = sum_m C_m t^m over the kept types (equation 10).
BOOST_MATH_EXPORT struct direct_sum
{
   template <class Real, class Truncation>
   static auto build(unsigned order, std::size_t degree)
   {
      hyper_catalan_roots_detail::term_table<Real> table;
      table.max_shape = Truncation::max_shape(order, degree);
      auto kept = [order](std::uintmax_t vertices, std::uintmax_t faces) {
         return Truncation::keeps(vertices, faces, order);
      };
      auto tree = hyper_catalan_roots_detail::make_shape_tree(table.max_shape, kept);
      hyper_catalan_roots_detail::hyper_catalan_numbers<Real>(tree, std::back_inserter(table.coefficient));
      table.tree = std::move(tree);
      return table;
   }

   template <class Real, class RandomIt, class ScratchIt>
   static auto evaluate(hyper_catalan_roots_detail::term_table<Real> const& table, RandomIt t, std::size_t max_shape,
                        ScratchIt scratch)
   {
      return hyper_catalan_roots_detail::evaluate_table(table, t, max_shape, scratch);
   }
};

// S = 1 + S1 G, with S1 = t2 + t3 + ... and G the Geode (Theorem 12, equation 12), over the types g for which g + e_2
// is kept. Under the paper's truncation by faces this is exactly the direct sum; under vertex_layers it adds terms
// beyond the order.
BOOST_MATH_EXPORT struct geode_factorization
{
   template <class Real, class Truncation>
   static auto build(unsigned order, std::size_t degree)
   {
      hyper_catalan_roots_detail::term_table<Real> table;
      table.max_shape = Truncation::max_shape(order, degree);
      // Adding a triangle adds one vertex and one face.
      auto kept_with_triangle = [order](std::uintmax_t vertices, std::uintmax_t faces)
      {
         return Truncation::keeps(vertices + 1, faces + 1, order);
      };
      auto tree = hyper_catalan_roots_detail::make_shape_tree(table.max_shape, kept_with_triangle);
      if(Truncation::keeps(1, 1, order))
         hyper_catalan_roots_detail::geode_numbers<Real>(tree, std::back_inserter(table.coefficient));
      else
         table.coefficient.assign(tree.size(), Real{0}); // Not even a triangle is kept: S = 1.
      table.tree = std::move(tree);
      return table;
   }

   template <class Real, class RandomIt, class ScratchIt>
   static auto evaluate(hyper_catalan_roots_detail::term_table<Real> const& table, RandomIt t, std::size_t max_shape,
                        ScratchIt scratch)
   {
      using Complex = typename std::iterator_traits<RandomIt>::value_type;
      std::size_t top = (std::min)(max_shape, std::size_t{table.max_shape});
      // top >= 1, as a truncation's max_shape is at least 1.
      auto const S1 = std::accumulate(t + 2, t + top + 1, Complex{0});
      return Complex{Complex{1} + S1 * hyper_catalan_roots_detail::evaluate_table(table, t, max_shape, scratch)};
   }
};

} // namespace hyper_catalan

namespace hyper_catalan_roots_detail {

using polynomial_roots_detail::horner;

template <class Complex>
inline auto is_finite(Complex const& z)
{
   return (BOOST_MATH_NAMESPACE::isfinite)(z.real()) && (BOOST_MATH_NAMESPACE::isfinite)(z.imag());
}

enum class step_outcome { moved, root, stalled, failed };

template <class Complex>
struct step_result
{
   Complex x;
   step_outcome outcome;
};

// What becomes of an accepted series step w1, given lengthened(), which returns it lengthened (see
// series_stepper::extend). In the search for the candidates it is lengthened. In their polish it is kept: a close pair
// of roots looks like a double root (m = 2) from a little way off, and there a lengthened step jumps to the middle of
// the pair, so that candidates on either side of it would be polished to the same root.
struct lengthened_step
{
   template <class Complex, class Lengthened>
   auto operator()(Complex const&, Lengthened lengthened) const
   {
      return lengthened();
   }
};

struct unlengthened_step
{
   template <class Complex, class Lengthened>
   auto operator()(Complex const& w1, Lengthened) const
   {
      return w1;
   }
};

// Series steps for the truncation and evaluation chosen, with the term table built once for the largest degree.
template <class Real, class Truncation, class Evaluation>
class series_stepper
{
public:
   using real_type = Real;
   using complex_type = detail::complex_from_real_t<Real>;
   static constexpr unsigned max_iterations = 64;

   series_stepper(unsigned order, std::size_t degree)
      : table_(Evaluation::template build<Real, Truncation>(order, degree)), order_(order),
        monomial_(table_.tree.size()) {}

   auto order() const { return order_; }
   auto const& table() const { return table_; }

   // The correction s S at x0 for the polynomial in the variable x, with no safeguard: the paper's K(c0, c1, ...). Here
   // and below, steps gives the Taylor coefficients and the other callbacks of a polish (see plain_polish); by default
   // Horner's scheme, as in the search.
   template <class RandomIt, class Steps = plain_polish>
   auto correction(RandomIt first, RandomIt last, complex_type const& x0, Steps const& steps = Steps()) const
   {
      auto const terms = series(first, last, x0, steps);
      return complex_type{terms.s * terms.S};
   }

   // One step from x0. Inside the unit disc it works on p in x, outside it on q(w) = w^n p(1/w) in w = 1/x. The
   // series step is taken if it reduces the modulus of the polynomial; otherwise (after the fallback step, if any) a
   // step towards the nearer root of the local quadratic b0 + b1 h + b2 h^2, cut to the distance at which the higher
   // Taylor terms take over and then halved until it does. Such a step always does unless the modulus is already at the
   // level of rounding, since |p| has no local minimum away from a root. lengthen then gives the step taken (see
   // lengthened_step); by default it is lengthened, as in the search.
   template <class RandomIt, class Steps = plain_polish, class Lengthen = lengthened_step>
   auto step(RandomIt first, RandomIt last, complex_type const& x0, Steps const& steps = Steps(),
             Lengthen lengthen = Lengthen()) const
   {
      using std::abs;
      if(abs(x0) > 1)
      {
         auto const r = step_from(std::make_reverse_iterator(last), std::make_reverse_iterator(first),
                                  complex_type{Real{1} / x0}, steps, lengthen);
         if(r.outcome != step_outcome::moved || r.x == complex_type{0})
            return step_result<complex_type>{x0, r.outcome == step_outcome::moved ? step_outcome::stalled : r.outcome};
         return step_result<complex_type>{complex_type{Real{1} / r.x}, step_outcome::moved};
      }
      return step_from(first, last, x0, steps, lengthen);
   }

   // One step from w0 on the polynomial with the ascending coefficients in [first, last), as step describes.
   template <class RandomIt, class Steps, class Lengthen>
   step_result<complex_type> step_from(RandomIt first, RandomIt last, complex_type const& w0, Steps const& steps,
                                       Lengthen lengthen) const
   {
      using std::abs;
      using std::pow;
      auto const terms = series(first, last, w0, steps);
      complex_type const& s = terms.s;
      if(!is_finite(s))
         return {w0, b_[0] == complex_type{0} ? step_outcome::root : step_outcome::failed};
      Real f0 = abs(b_[0]), f1 = 0;
      // Whether |p| at w is below f0, with |p(w)| left in f1.
      auto reduces = [&](complex_type const& w)
      {
         if(!is_finite(w))
            return false;
         f1 = abs(steps.value(first, last, w));
         return f1 < f0;
      };
      complex_type w1 = w0 + s * terms.S;
      bool accepted = reduces(w1);
      if(!accepted)
      {
         // A NaN step, for none, does not reduce |p|.
         auto const h = steps.fallback_step(w0, s);
         if(h == complex_type{0})
            return {w0, step_outcome::stalled};
         w1 = w0 + h;
         accepted = reduces(w1);
      }
      if(!accepted)
      {
         auto h = quadratic_step(last - first - 1, w0, s);
         auto size = abs(h);
         // The fraction of h, at most 1, within which no Taylor term b_k h^k with k >= 3 exceeds f0.
         auto within = [&, k = std::size_t{3}](Real const& lambda, complex_type const& b) mutable
         {
            Real const limit = b == complex_type{0} ? lambda : Real{pow(f0 / abs(b), Real{1} / Real(k)) / size};
            ++k;
            return (std::min)(lambda, limit);
         };
         auto const higher = b_.size() > 3 ? b_.cbegin() + 3 : b_.cend();
         auto lambda = std::accumulate(higher, b_.cend(), Real{1}, within);
         auto smallest = tools::epsilon<Real>() * (std::max)(Real{abs(w0)}, tools::min_value<Real>());
         for(; !accepted && lambda * size > smallest; lambda /= 2)
         {
            w1 = w0 + lambda * h;
            accepted = reduces(w1);
         }
      }
      if(!accepted)
         return {w0, step_outcome::stalled};
      auto lengthened = [&] { return extend(first, last, w0, w1, f1, steps); };
      return {lengthen(w1, lengthened), step_outcome::moved};
   }

   // The step from w0 to w1, at which |p| is f1, lengthened where it heads for several roots at once. Far from every
   // root a step heads for about m of them, where m = |b1^2 / (b1^2 - 2 b0 b2)| from the Taylor coefficients at w0
   // (Ostrowski's and Schroeder's estimate of the multiplicity), and covers only about 1/m of the distance to them: on
   // e^z, where m is unbounded, every Newton step is -1, and so it is near the origin on the truncated exponential sum
   // z^k / k!, whose roots lie between 0.28 n and n. So where m > 2, this tries m times the step (Schroeder's), halving
   // down to twice it, then doubles it while |p| keeps falling. Near a simple root m is about 1, so the cost there is
   // computing m. The test is on m alone: how much the step cut |p| does not tell the two apart, as a step of higher
   // order that covers only 2% of the distance to 100 roots still cuts |p| eightfold.
   template <class RandomIt, class Steps>
   auto extend(RandomIt first, RandomIt last, complex_type const& w0, complex_type const& w1, Real const& f1,
               Steps const& steps) const
   {
      using std::abs;
      if(last - first < 3)
         return w1;
      complex_type const square = b_[1] * b_[1];
      complex_type const denominator = square - Real{2} * b_[0] * b_[2];
      Real const n(last - first - 1);
      Real const m = denominator == complex_type{0} ? n : Real{abs(square / denominator)};
      if(!(m > 2))
         return w1;
      complex_type const d = w1 - w0;
      complex_type w, longest = w1;
      Real f(0), least = f1;
      // Whether |p| at w0 + mu d is below least, with the point and |p| there left in w and f.
      auto better = [&](Real const& mu)
      {
         w = w0 + mu * d;
         if(!is_finite(w))
            return false;
         f = abs(steps.value(first, last, w));
         return f < least;
      };
      Real mu = (std::min)(m, n);
      while(mu >= 2 && !better(mu))
         mu /= 2;
      for(; mu >= 2; mu *= 2)
      {
         longest = w;
         least = f;
         if(!better(2 * mu))
            break;
      }
      return longest;
   }

   // Steps from x0 until a step is negligible, no step reduces |p|, or max_iterations steps have been taken.
   template <class RandomIt, class Steps = plain_polish, class Lengthen = lengthened_step>
   auto refine(RandomIt first, RandomIt last, complex_type x, Steps const& steps = Steps(),
               Lengthen lengthen = Lengthen()) const
   {
      using std::abs;
      unsigned i = 0;
      for(; i < max_iterations; ++i)
      {
         auto const r = step(first, last, x, steps, lengthen);
         if(r.outcome != step_outcome::moved)
            break;
         Real size = abs(r.x - x);
         x = r.x;
         if(size <= 4 * tools::epsilon<Real>() * abs(x))
         {
            ++i;
            break;
         }
      }
      iterations_ += i;
      return x;
   }

   // The number of steps refine has taken, in total.
   auto iterations() const { return iterations_; }

private:
   // The Newton step s and the series S, whose product is the correction.
   struct correction_terms
   {
      complex_type s, S;
   };

   // The terms at w0 for the polynomial with the ascending coefficients in [first, last): both NaN if b1 = 0 (or
   // b0 = 0, when w0 is a root), or either is not finite.
   template <class RandomIt, class Steps>
   correction_terms series(RandomIt first, RandomIt last, complex_type const& w0, Steps const& steps) const
   {
      complex_type const none{std::numeric_limits<Real>::quiet_NaN(), std::numeric_limits<Real>::quiet_NaN()};
      std::size_t n = last - first - 1;
      std::size_t K = (std::min)(std::size_t{table_.max_shape}, n);
      // b_0 ... b_K, and b2 where there is one, for quadratic_step and extend.
      b_.resize((std::min)((std::max)(K, std::size_t{2}), n) + 1);
      scratch_.resize(n + 1);
      steps.taylor_coefficients(first, last, w0, b_.begin(), b_.end(), scratch_.begin());
      if(b_[0] == complex_type{0} || b_[1] == complex_type{0} || !is_finite(b_[0]) || !is_finite(b_[1]))
         return {none, none};
      complex_type const s = -b_[0] / b_[1];
      t_.resize(K + 1);
      // t_k = -s^(k-1) b_k / b_1, for k = 2 ... K.
      auto term = [this, &s, b = b_.cbegin() + 2, power = s]() mutable
      {
         complex_type t{-power * *b++ / b_[1]};
         power *= s;
         return t;
      };
      std::generate_n(t_.begin() + 2, K - 1, term);
      complex_type const S = Evaluation::evaluate(table_, t_.begin(), K, monomial_.begin());
      if(!is_finite(s) || !is_finite(S))
         return {none, none};
      return {s, S};
   }

   // After series at w0, for a polynomial of degree n with Newton step s: the step to the nearer root of the local
   // quadratic b0 + b1 h + b2 h^2. Near a critical point b1 is small, so the Newton step is huge and points nowhere
   // useful, and halving it takes many evaluations; this step stays defined there. At a real point it keeps only its
   // real part, the step to the quadratic's real critical point, so that a real point stays real as it does under
   // Newton's and the series' steps, and polishing keeps the candidates closed under conjugation.
   auto quadratic_step(std::size_t n, complex_type const& w0, complex_type const& s) const
   {
      using std::abs;
      using std::sqrt;
      if(n < 2)
         return s;
      if(b_[2] == complex_type{0})
         return s;
      complex_type root{sqrt(b_[1] * b_[1] - Real{4} * b_[0] * b_[2])};
      complex_type plus{b_[1] + root}, minus{b_[1] - root};
      auto d = abs(plus) >= abs(minus) ? plus : minus;
      if(d == complex_type{0})
         return s;
      complex_type h{Real{-2} * b_[0] / d};
      return w0.imag() == 0 ? complex_type{h.real()} : h;
   }

   hyper_catalan_roots_detail::term_table<Real> table_;
   unsigned order_;
   mutable std::vector<complex_type> monomial_, scratch_, b_, t_;
   mutable std::uintmax_t iterations_ = 0;
};

// Writes the roots of the linear or quadratic polynomial with the ascending coefficients in [first, last) to out, by
// the stable formulas. They are polished against the input polynomial later.
template <class RandomIt, class OutputIt>
auto small_roots(RandomIt first, RandomIt last, OutputIt out)
{
   using std::sqrt;
   using Real = typename std::remove_cv<typename std::iterator_traits<RandomIt>::value_type>::type;
   using complex_type = detail::complex_from_real_t<Real>;
   if(last - first == 2)
   {
      *out++ = complex_type(Real(-first[0] / first[1]));
      return out;
   }
   Real a = first[2], b = first[1], c = first[0];
   Real discriminant = b * b - 4 * a * c;
   if(discriminant >= 0)
   {
      Real root = sqrt(discriminant);
      Real q = -(b + (b < 0 ? Real{-root} : root)) / 2;
      if(q == 0)
      {
         *out++ = complex_type(0);
         *out++ = complex_type(0);
         return out;
      }
      *out++ = complex_type(Real(q / a));
      *out++ = complex_type(Real(c / q));
      return out;
   }
   Real re = -b / (2 * a), im = sqrt(-discriminant) / (2 * a);
   *out++ = complex_type(re, im);
   *out++ = complex_type(re, Real(-im));
   return out;
}

// Writes the n coefficients of w / (x - r) to q, for the polynomial w with the n + 1 ascending coefficients in
// [first, last); both are random access. Forward deflation (from the leading coefficient) is stable for a root that is
// small among the roots of w, backward deflation (from the constant) for one that is large.
template <class RandomIt, class Real, class OutRandomIt>
auto deflate_linear(RandomIt first, RandomIt last, Real const& r, bool forward, OutRandomIt q)
{
   BOOST_MATH_ASSERT(first <= last);
   RandomIt w = first;
   std::size_t n = last - first - 1;
   if(forward)
   {
      // q_(k-1) = w_k + r q_k from the top: the running sums of Horner's scheme at r.
      auto horner_step = [&r](Real const& sum, Real const& c) { return Real{c + r * sum}; };
      std::partial_sum(std::make_reverse_iterator(last), std::make_reverse_iterator(first + 1),
                       std::make_reverse_iterator(q + n), horner_step);
   }
   else
   {
      q[0] = -w[0] / r;
      for(std::size_t k = 1; k < n; ++k)
         q[k] = (q[k - 1] - w[k]) / r;
   }
   return q + n;
}

// Writes the n - 1 coefficients of w / (x^2 + beta x + gamma) to q, forward or backward as above.
template <class RandomIt, class Real, class OutRandomIt>
auto deflate_quadratic(RandomIt first, RandomIt last, Real const& beta, Real const& gamma, bool forward, OutRandomIt q)
{
   BOOST_MATH_ASSERT(first <= last);
   RandomIt w = first;
   std::size_t n = last - first - 1;
   // w_k = q_(k-2) + beta q_(k-1) + gamma q_k, with q_i = 0 outside 0 ... n - 2.
   if(forward)
   {
      for(std::size_t k = n; k >= 2; --k)
      {
         Real value = w[k];
         if(k - 1 <= n - 2)
            value -= beta * q[k - 1];
         if(k <= n - 2)
            value -= gamma * q[k];
         q[k - 2] = value;
      }
   }
   else
   {
      for(std::size_t k = 0; k + 2 <= n; ++k)
      {
         Real value = w[k];
         if(k >= 1)
            value -= beta * q[k - 1];
         if(k >= 2)
            value -= q[k - 2];
         q[k] = value / gamma;
      }
   }
   return q + (n - 1);
}

// p(y) / sum |a_i| |y|^i for the polynomial p with the real ascending coefficients a_i in [first, last): its scaled
// residual at the real point y, with the sign of p(y). For |y| > 1 it is computed from the reversed coefficients at
// 1/y, so nothing overflows.
template <class RandomIt, class Real>
auto signed_scaled_value(RandomIt first, RandomIt last, Real const& y)
{
   using std::abs;
   bool reversed = abs(y) > 1;
   Real x = reversed ? Real{1 / y} : y;
   Real ax = abs(x);
   auto step = [&x, &ax](std::pair<Real, Real> const& sum, Real const& c) {
      return std::pair<Real, Real>(sum.first * x + c, sum.second * ax + abs(c));
   };
   std::pair<Real, Real> const zero{Real{0}, Real{0}};
   auto sum = reversed ? std::accumulate(first, last, zero, step)
                       : std::accumulate(std::make_reverse_iterator(last), std::make_reverse_iterator(first),
                                         zero, step);
   // The reversed polynomial at 1/y is y^-n p(y).
   if(reversed && y < 0 && (last - first) % 2 == 0)
      sum.first = -sum.first;
   return Real{sum.first / (std::max)(sum.second, tools::min_value<Real>())};
}

// Whether the polynomial with the real ascending coefficients in [first, last) changes sign around x, as it must at a
// real root of odd multiplicity. The signs are compared at x - d and x + d for the smallest d = 4^k * 4 eps |x| at
// which neither passes the acceptance test, so that rounding cannot have decided them. A real point around which it
// does not change sign is a minimum of its modulus on the real axis, below the rounding level, near non-real roots. If
// no such d is found within 64 steps, it returns true.
template <class RandomIt, class Real>
auto changes_sign_around(RandomIt first, RandomIt last, Real const& x)
{
   using std::abs;
   Real const acceptable = 16 * Real(last - first - 1) * tools::epsilon<Real>();
   Real d = 4 * tools::epsilon<Real>() * (std::max)(Real{abs(x)}, tools::min_value<Real>());
   for(unsigned k = 0; k < 64; ++k, d *= 4)
   {
      auto const below = signed_scaled_value(first, last, Real{x - d});
      auto const above = signed_scaled_value(first, last, Real{x + d});
      if(abs(below) > acceptable && abs(above) > acceptable)
         return (below < 0) != (above < 0);
   }
   return true;
}

// The radius 2^slope of the roots on the Newton-polygon edge from hull point i to hull point j, or 1 if that is not a
// usable number.
template <class Real, class Point>
auto edge_radius(Point const& from, Point const& to)
{
   using std::exp2;
   Real const r = exp2(polynomial_roots_detail::slope(from, to));
   return (r > 0 && (BOOST_MATH_NAMESPACE::isfinite)(r)) ? r : Real{1};
}

// The argument of -a_i / a_j, for real coefficients: 0 or pi.
template <class Real>
auto binomial_phase(Real const& ai, Real const& aj)
{
   return (ai < 0) != (aj < 0) ? Real{0} : BOOST_MATH_NAMESPACE::constants::pi<Real>();
}

template <class Real>
auto polar_point(Real const& r, Real const& angle)
{
   using std::cos;
   using std::sin;
   return detail::complex_from_real_t<Real>(Real{r * cos(angle)}, Real{r * sin(angle)});
}

} // namespace hyper_catalan_roots_detail

namespace hyper_catalan {

// Strategies: how all the roots are found. A strategy supplies
//    template <class RandomIt, class Stepper, class OutputIt>
//    static OutputIt candidates(RandomIt first, RandomIt last, Stepper const& stepper, OutputIt out);
// given the ascending coefficients a in [first, last), with a_0 != 0 and a_n != 0, writing approximations to the n
// roots to out and returning it. Its candidates are then polished against a with stepper.refine, evaluating p as the
// polish says, and accepted, merged or replaced by the same rules as polynomial_roots. When merging copies leaves too
// few roots (as it does for the distinct roots of an ill-conditioned cluster), the Aberth fallback starts from the
// Newton polygon's circles, unless the strategy supplies
//    template <class FromCandidates, class FromCircles>
//    static auto fallback(FromCandidates from_candidates, FromCircles from_circles);
// which returns from_candidates() to start it from the candidates instead, for candidates that are the whole multiset
// of roots, so that no root can appear twice by accident, or from_circles() (see finish_roots).

// The paper's bootstrapping (Section 8), applied root by root. Seed at the smallest roots: on the first edge (0, j) of
// the Newton polygon, at 0 when j = 1, which is the paper's series zero, and otherwise at the dominant binomial's root.
// Refine with series steps; if that fails, rotate the seed off the real axis and try again. Then divide the root out: a
// real root by x - r, a non-real one with its conjugate by a real quadratic, forward or backward as suits the root's
// size.
BOOST_MATH_EXPORT struct deflation
{
   static constexpr unsigned max_attempts = 8;

   // Each root found is divided out, so the candidates are the whole multiset of roots.
   template <class FromCandidates, class FromCircles>
   static auto fallback(FromCandidates from_candidates, FromCircles)
   {
      return from_candidates();
   }

   template <class RandomIt, class Stepper, class OutputIt>
   static auto candidates(RandomIt first, RandomIt last, Stepper const& stepper, OutputIt out)
   {
      using std::abs;
      using std::pow;
      using std::sqrt;
      using Real = typename std::remove_cv<typename std::iterator_traits<RandomIt>::value_type>::type;
      using complex_type = detail::complex_from_real_t<Real>;
      namespace prd = polynomial_roots_detail;
      namespace hcd = hyper_catalan_roots_detail;
      const Real eps = tools::epsilon<Real>();
      const Real golden = (3 - sqrt(Real{5})) / 2;
      // The working polynomial, deflated root by root.
      std::vector<Real> w(first, last), quotient;
      while(w.size() > 3)
      {
         std::size_t n = w.size() - 1;
         if(w[0] == 0)
         {
            // Rounding in the deflation left a root at zero.
            *out++ = complex_type(0);
            w.erase(w.begin());
            continue;
         }
         auto const hull = prd::lower_newton_hull(w);
         std::size_t j = hull.size() > 1 ? hull[1].index : n;
         Real r = hull.size() > 1 ? hcd::edge_radius<Real>(hull[0], hull[1]) : Real{1};
         Real angle = hcd::binomial_phase(w[0], w[j]) / Real(j);
         complex_type best;
         Real best_residual = std::numeric_limits<Real>::infinity();
         complex_type spurious;
         bool have_spurious = false;
         for(unsigned attempt = 0; attempt < max_attempts; ++attempt)
         {
            complex_type seed = attempt == 0 && j == 1
               ? complex_type{0}
               : hcd::polar_point(r, Real{angle + Real(attempt) * 2 * BOOST_MATH_NAMESPACE::constants::pi<Real>()
                                                  * golden / Real(j)});
            auto const z = stepper.refine(w.cbegin(), w.cend(), seed);
            if(!hcd::is_finite(z))
               continue;
            auto const residual = prd::scaled_residual(w, z);
            if(z.imag() == 0 && !hcd::changes_sign_around(w.cbegin(), w.cend(), Real{z.real()}))
            {
               // A real point around which w does not change sign: try another seed, and keep it only if nothing else
               // works.
               if(!have_spurious)
               {
                  spurious = z;
                  have_spurious = true;
               }
               continue;
            }
            if(residual < best_residual)
            {
               best = z;
               best_residual = residual;
            }
            if(residual <= 16 * Real(n) * eps)
               break;
         }
         if(!(best_residual < std::numeric_limits<Real>::infinity()) && have_spurious)
         {
            best = spurious;
            best_residual = prd::scaled_residual(w, spurious);
         }
         if(!(best_residual < std::numeric_limits<Real>::infinity()))
            break; // No usable root: leave the rest to the fallback.
         complex_type z = best;
         // A root is taken as real when its imaginary part is within its inclusion radius and dropping it does no harm.
         auto const radius = prd::inclusion_radius(w, z);
         bool real = z.imag() == 0 ||
            (abs(z.imag()) <= radius && hcd::changes_sign_around(w.cbegin(), w.cend(), Real{z.real()}) &&
             prd::scaled_residual(w, complex_type{z.real()}) <= (std::max)(best_residual, Real{16 * Real(n) * eps}));
         // Forward deflation for roots no larger than the geometric mean of the moduli, backward for larger ones.
         Real mean = pow(abs(w[0] / w[n]), Real{1} / Real(n));
         bool forward = abs(z) <= mean;
         if(real)
         {
            Real x = z.real();
            *out++ = complex_type(x);
            if(x == 0)
               w.erase(w.begin());
            else
            {
               quotient.resize(n);
               hcd::deflate_linear(w.begin(), w.end(), x, forward, quotient.begin());
               w.swap(quotient);
            }
         }
         else
         {
            *out++ = z;
            *out++ = complex_type(z.real(), Real(-z.imag()));
            quotient.resize(n - 1);
            hcd::deflate_quadratic(w.begin(), w.end(), Real{-2 * z.real()},
                                   Real{z.real() * z.real() + z.imag() * z.imag()}, forward, quotient.begin());
            w.swap(quotient);
         }
      }
      if(w.size() == 3)
      {
         // The last two roots, of the deflated quadratic. Two real roots at which the input changes sign at neither
         // come from deflating by inaccurate roots of a cluster; refine a conjugate pair on the input instead.
         complex_type two[2];
         hcd::small_roots(w.begin(), w.end(), two);
         auto spurious = [&](complex_type const& z) {
            return z.imag() == 0 && !hcd::changes_sign_around(first, last, Real{z.real()});
         };
         if(spurious(two[0]) && spurious(two[1]))
         {
            complex_type seed{(two[0].real() + two[1].real()) / 2, abs(two[0].real() - two[1].real())};
            auto const z = stepper.refine(first, last, seed);
            if(hcd::is_finite(z) && z.imag() != 0)
            {
               two[0] = z;
               two[1] = complex_type{z.real(), Real{-z.imag()}};
            }
         }
         return std::copy(two, two + 2, out);
      }
      if(w.size() > 1)
         out = hcd::small_roots(w.begin(), w.end(), out);
      return out;
   }
};

// One seed per root, on the circles of the Newton polygon: for an edge from a_i to a_j, j - i seeds at the edge's
// radius and at the angles of the roots of a_i + a_j x^(j - i), turned by rotation() of the spacing so that no seed of
// a real polynomial sits on the real axis unless the binomial puts it there exactly. Each seed is refined on the input
// polynomial; seeds that reach the same root are merged afterwards, and missing roots trigger the Aberth fallback.
BOOST_MATH_EXPORT struct newton_polygon_seeds
{
   static auto rotation() { return 0.1; }

   // Independent iterations can reach one root twice and miss another.
   template <class FromCandidates, class FromCircles>
   static auto fallback(FromCandidates, FromCircles from_circles)
   {
      return from_circles();
   }

   template <class RandomIt, class Stepper, class OutputIt>
   static auto candidates(RandomIt first, RandomIt last, Stepper const& stepper, OutputIt out)
   {
      using Real = typename std::remove_cv<typename std::iterator_traits<RandomIt>::value_type>::type;
      namespace prd = polynomial_roots_detail;
      namespace hcd = hyper_catalan_roots_detail;
      const Real two_pi = 2 * BOOST_MATH_NAMESPACE::constants::pi<Real>();
      // lower_newton_hull takes the coefficients as a vector.
      std::vector<Real> const a(first, last);
      auto const hull = prd::lower_newton_hull(a);
      for(std::size_t e = 1; e < hull.size(); ++e)
      {
         std::size_t i = hull[e - 1].index, j = hull[e].index, m = j - i;
         Real r = hcd::edge_radius<Real>(hull[e - 1], hull[e]);
         Real phase = hcd::binomial_phase(a[i], a[j]);
         auto refined_seed = [&, k = std::size_t{0}]() mutable
         {
            Real angle = (phase + two_pi * Real(k)) / Real(m) + Real(rotation()) * two_pi / Real(m);
            ++k;
            return stepper.refine(a.cbegin(), a.cend(), hcd::polar_point(r, angle));
         };
         out = std::generate_n(out, m, refined_seed);
      }
      return out;
   }
};

} // namespace hyper_catalan

namespace hyper_catalan_roots_detail {

// Whether Strategy has fallback (see deflation), for fallbacks that return Roots.
template <class Strategy, class Roots, class = void>
struct has_fallback : std::false_type {};
template <class Strategy, class Roots>
struct has_fallback<Strategy, Roots,
                    decltype(void(Strategy::fallback(std::declval<Roots (*)()>(), std::declval<Roots (*)()>())))>
   : std::true_type {};

// The fallback of finish_roots: Strategy::fallback, or from the Newton polygon's circles where it has none.
template <class Strategy, class Roots, std::enable_if_t<has_fallback<Strategy, Roots>::value, int> = 0>
auto fallback_of()
{
   auto fallback = [](auto from_candidates, auto from_circles)
   {
      return Strategy::fallback(from_candidates, from_circles);
   };
   return fallback;
}

template <class Strategy, class Roots, std::enable_if_t<!has_fallback<Strategy, Roots>::value, int> = 0>
auto fallback_of()
{
   return polynomial_roots_detail::fall_back_from_circles();
}

// Whether Polish has the callbacks for the series steps (see plain_polish).
template <class Polish, class Complex, class = void>
struct has_series_steps : std::false_type {};
template <class Polish, class Complex>
struct has_series_steps<Polish, Complex,
                        decltype(void(std::declval<Polish const&>().fallback_step(std::declval<Complex const&>(),
                                                                                  std::declval<Complex const&>())))>
   : std::true_type {};

// The series steps that polish the candidates: the polish's, or compensated_polish's where it has none.
template <class Complex, class Polish, std::enable_if_t<has_series_steps<Polish, Complex>::value, int> = 0>
auto const& series_steps(Polish const& polish)
{
   return polish;
}

template <class Complex, class Polish, std::enable_if_t<!has_series_steps<Polish, Complex>::value, int> = 0>
auto series_steps(Polish const&)
{
   return compensated_polish();
}

// The end of the roots that solve wrote, and what it did, for benchmarks: the series steps taken and whether the Aberth
// fallback ran.
template <class OutputIt>
struct solve_result
{
   OutputIt out;
   std::uintmax_t iterations;
   bool fell_back;
};

// The roots of the polynomial with the ascending coefficients in [first, last), polished by polish, written to out.
template <class Strategy, class Truncation, class Evaluation, class Polish, class InputIt, class OutputIt>
auto solve(InputIt first, InputIt last, OutputIt out, unsigned order, Polish const& polish)
{
   using Real = typename std::remove_cv<typename std::iterator_traits<InputIt>::value_type>::type;
   static_assert(!std::is_integral<Real>::value,
                 "polynomial_roots_hyper_catalan requires a floating-point coefficient type");
   using complex_type = detail::complex_from_real_t<Real>;
   auto const trimmed = polynomial_roots_detail::prepare_coefficients(std::vector<Real>(first, last),
                                                                      "polynomial_roots_hyper_catalan");
   std::size_t const zero_roots = trimmed.zero_roots;
   std::vector<Real> const& coefficients = trimmed.coefficients;
   std::size_t const degree = coefficients.size() - 1;
   if(degree == 0)
      return solve_result<OutputIt>{std::fill_n(out, zero_roots, complex_type{0}), 0, false};
   series_stepper<Real, Truncation, Evaluation> stepper(order, degree);
   std::vector<complex_type> candidates;
   candidates.reserve(degree);
   Strategy::candidates(coefficients.cbegin(), coefficients.cend(), stepper, std::back_inserter(candidates));
   // The search uses Horner's scheme whatever the polish.
   auto const& steps = series_steps<complex_type>(polish);
   auto refine = [&](complex_type const& z)
   {
      return stepper.refine(coefficients.cbegin(), coefficients.cend(), z, steps, unlengthened_step());
   };
   auto const finished = polynomial_roots_detail::finish_roots(coefficients, candidates, zero_roots, refine, polish,
                                                               fallback_of<Strategy, std::vector<complex_type> >());
   return solve_result<OutputIt>{std::copy(finished.roots.cbegin(), finished.roots.cend(), out), stepper.iterations(),
                                 finished.fell_back};
}

} // namespace hyper_catalan_roots_detail

// All the complex roots of a0 + a1 z + ... + an z^n, given the coefficients in ascending order in [first, last), by the
// hyper-Catalan series of Wildberger and Rubine. The roots are written to out, which is returned; each has the complex
// type of the coefficients' type (std::complex<Real>, or the Boost.Multiprecision complex type). The strategy,
// truncation, evaluation and polish are independent choices (see namespace hyper_catalan, and plain_polish for the
// polishes, which are polynomial_roots'); order is N, giving steps of convergence order N + 2. The coefficient types
// and acceptance rules are those of polynomial_roots. The defaults for the strategy, truncation and evaluation were the
// fastest overall in reporting/performance/polynomial_roots_performance.cpp, in double and in cpp_bin_float_50; the
// default polish is the more accurate.
BOOST_MATH_EXPORT template <class Strategy = hyper_catalan::deflation,
                            class Truncation = hyper_catalan::vertex_layers,
                            class Evaluation = hyper_catalan::direct_sum,
                            class Polish = compensated_polish,
                            class InputIt, class OutputIt>
auto polynomial_roots_hyper_catalan(InputIt first, InputIt last, OutputIt out, unsigned order = 1,
                                    Polish polish = Polish())
{
   return hyper_catalan_roots_detail::solve<Strategy, Truncation, Evaluation>(first, last, out, order, polish).out;
}

} BOOST_MATH_NAMESPACE_END

#endif // BOOST_MATH_TOOLS_POLYNOMIAL_ROOTS_HYPER_CATALAN_HPP
