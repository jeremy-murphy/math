//  Copyright Jeremy W. Murphy 2026.
//  Distributed under the Boost Software License, Version 1.0.
//  (See accompanying file LICENSE_1_0.txt or copy at
//  https://www.boost.org/LICENSE_1_0.txt)
//
// Basic sanity check that header <boost/math/special_functions/hyper_catalan.hpp>
// #includes all the files that it needs to.
//
#include <boost/math/special_functions/hyper_catalan.hpp>
//
// Note this header includes no other headers, this is
// important if this test is to be meaningful:
//
#include "test_compile_result.hpp"

void compile_and_link_test()
{
   check_result<float>(boost::math::hyper_catalan<float>({1u, 1u}));
   check_result<double>(boost::math::hyper_catalan<double>({1u, 1u}));
   check_result<float>(boost::math::geode<float>({1u, 1u}));
   check_result<double>(boost::math::geode<double>({1u, 1u}));
#ifndef BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
   check_result<long double>(boost::math::hyper_catalan<long double>({1u, 1u}));
   check_result<long double>(boost::math::geode<long double>({1u, 1u}));
#endif
}
