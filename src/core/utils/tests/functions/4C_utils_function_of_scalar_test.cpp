// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include <gtest/gtest.h>

#include "4C_utils_function_of_scalar.hpp"

#include "4C_utils_exceptions.hpp"
#include "4C_utils_function_library.hpp"
#include "4C_utils_function_of_time.hpp"

#include <cmath>
#include <memory>
#include <string>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace
{
  TEST(SymbolicFunctionOfScalarTest, EvaluatesExpressionInArgumentS)
  {
    const Core::Utils::SymbolicFunctionOfScalar function({"s^2 + exp(s)"}, "s");

    constexpr double s = 0.5;
    EXPECT_NEAR(function.evaluate(s), s * s + std::exp(s), 1.0e-14);
  }

  TEST(SymbolicFunctionOfScalarTest, FirstDerivative)
  {
    const Core::Utils::SymbolicFunctionOfScalar function({"s^2 + exp(s)"}, "s");

    constexpr double s = 0.5;
    EXPECT_NEAR(function.evaluate_derivative(s, 1), 2.0 * s + std::exp(s), 1.0e-14);
  }

  TEST(SymbolicFunctionOfScalarTest, SecondDerivativeThrows)
  {
    const Core::Utils::SymbolicFunctionOfScalar function({"s^3"}, "s");

    EXPECT_THROW((void)function.evaluate_derivative(2.0, 2), Core::Exception);
  }

  TEST(SymbolicFunctionOfScalarTest, VectorValuedComponents)
  {
    const Core::Utils::SymbolicFunctionOfScalar function({"s", "2*s"}, "s");

    EXPECT_NEAR(function.evaluate(3.0, 0), 3.0, 1.0e-14);
    EXPECT_NEAR(function.evaluate(3.0, 1), 6.0, 1.0e-14);
    EXPECT_NEAR(function.evaluate_derivative(3.0, 1, 1), 2.0, 1.0e-14);
    EXPECT_THROW((void)function.evaluate(3.0, 2), Core::Exception);
  }

  TEST(SymbolicFunctionOfTimeTest, BindsArgumentToT)
  {
    const Core::Utils::SymbolicFunctionOfTime function({"2.0 * t"}, {});

    EXPECT_NEAR(function.evaluate(3.0), 6.0, 1.0e-14);
    EXPECT_NEAR(function.evaluate_derivative(3.0, 1), 2.0, 1.0e-14);
  }

  TEST(SymbolicFunctionOfTimeTest, TimeDependentVariableContributesToDerivative)
  {
    // f(t) = t + a(t) with a(t) = t^2, so f'(t) = 1 + 2t
    const auto variable = std::make_shared<Core::Utils::ParsedFunctionVariable>("a", "t*t");
    const Core::Utils::SymbolicFunctionOfTime function({"t + a"}, {variable});

    const double t = 2.0;
    EXPECT_NEAR(function.evaluate(t), t + t * t, 1.0e-14);
    EXPECT_NEAR(function.evaluate_derivative(t, 1), 1.0 + 2.0 * t, 1.0e-12);
  }

  TEST(SymbolicFunctionOfTimeTest, IsUsableAsFunctionOfScalar)
  {
    std::shared_ptr<Core::Utils::FunctionOfScalar> function =
        std::make_shared<Core::Utils::SymbolicFunctionOfTime>(std::vector<std::string>{"4.0 * t"},
            std::vector<std::shared_ptr<Core::Utils::FunctionVariable>>{});

    EXPECT_NEAR(function->evaluate(0.5), 2.0, 1.0e-14);
  }

  TEST(FastPolynomialFunctionTest, NonzeroComponentThrows)
  {
    // p(s) = 1 + 2 s
    const Core::Utils::FastPolynomialFunction function({1.0, 2.0});

    EXPECT_NEAR(function.evaluate(0.5), 2.0, 1.0e-14);
    EXPECT_NEAR(function.evaluate_derivative(0.5, 1), 2.0, 1.0e-14);
    EXPECT_THROW((void)function.evaluate(0.5, 1), Core::Exception);
    EXPECT_THROW((void)function.evaluate_derivative(0.5, 1, 1), Core::Exception);
  }
}  // namespace

FOUR_C_NAMESPACE_CLOSE
