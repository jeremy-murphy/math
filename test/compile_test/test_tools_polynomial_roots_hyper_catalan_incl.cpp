//  Copyright Jeremy W. Murphy 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/tools/polynomial_roots_hyper_catalan.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/tools/polynomial_roots_hyper_catalan.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   namespace hc = boost::math::tools::hyper_catalan;
   const double p[] = {-2, 0, 1};
   std::complex<double> roots[2];
   boost::math::tools::polynomial_roots_hyper_catalan(p, p + 3, roots);
   check_result<double>(roots[0].real());
   boost::math::tools::polynomial_roots_hyper_catalan<hc::newton_polygon_seeds, hc::vertex_layers, hc::geode_factorization>(p, p + 3, roots, 3);
   check_result<double>(roots[1].real());
   const float q[] = {-2, 0, 1};
   std::complex<float> float_roots[2];
   boost::math::tools::polynomial_roots_hyper_catalan(q, q + 3, float_roots);
   check_result<float>(float_roots[0].real());
}
