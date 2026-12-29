// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#include "4C_utils_function_of_scalar.hpp"

#include "4C_io_input_parameter_container.hpp"
#include "4C_utils_exceptions.hpp"
#include "4C_utils_symbolic_expression.hpp"

#include <algorithm>
#include <map>
#include <string>
#include <utility>
#include <vector>

FOUR_C_NAMESPACE_OPEN


Core::Utils::SymbolicFunctionOfScalar::SymbolicFunctionOfScalar(
    const std::vector<std::string>& expressions, std::string argument_name,
    std::vector<std::shared_ptr<FunctionVariable>> variables)
    : argument_name_(std::move(argument_name)), variables_(std::move(variables))
{
  for (const auto& expression : expressions)
  {
    expr_.push_back(std::make_shared<Core::Utils::SymbolicExpression<double>>(expression));
  }
}

double Core::Utils::SymbolicFunctionOfScalar::evaluate(
    const double scalar, const std::size_t component) const
{
  FOUR_C_ASSERT_ALWAYS(component < expr_.size(),
      "Component {} requested, but the function only has {} component(s).", component,
      expr_.size());

  std::map<std::string, double> variable_values;

  variable_values.emplace(argument_name_, scalar);

  for (const auto& variable : variables_)
  {
    variable_values.emplace(variable->name(), variable->value(scalar));
  }

  return expr_[component]->value(variable_values);
}

double Core::Utils::SymbolicFunctionOfScalar::evaluate_derivative(
    const double scalar, const int deriv_order, const std::size_t component) const
{
  FOUR_C_ASSERT_ALWAYS(deriv_order == 1,
      "Symbolic functions only support first derivatives, but derivative order {} was requested.",
      deriv_order);

  FOUR_C_ASSERT_ALWAYS(component < expr_.size(),
      "Component {} requested, but the function only has {} component(s).", component,
      expr_.size());

  using FirstDerivativeType = SymbolicExpression<double>::FirstDerivativeType;
  std::map<std::string, FirstDerivativeType> variable_values;

  // define FAD variables
  // argument is only the scalar
  constexpr int number_of_arguments = 1;
  // we consider a function of the type F = F ( s, v1(s), ..., vn(s) )
  const int fad_size = number_of_arguments + static_cast<int>(variables_.size());
  FirstDerivativeType sfad(fad_size, 0, scalar);

  std::vector<FirstDerivativeType> fadvectvars(variables_.size());
  for (int i = 0; i < static_cast<int>(variables_.size()); ++i)
  {
    fadvectvars[i] =
        FirstDerivativeType(fad_size, number_of_arguments + i, variables_[i]->value(scalar));
    fadvectvars[i].val() = variables_[i]->value(scalar);
  }

  // set the argument
  variable_values.emplace(argument_name_, sfad);

  // set the values of the variables at the argument value
  for (unsigned int i = 0; i < variables_.size(); ++i)
  {
    variable_values.emplace(variables_[i]->name(), fadvectvars[i]);
  }

  const auto f_dfad = expr_[component]->first_derivative(variable_values);

  double f_ds = f_dfad.dx(0);
  for (int i = 0; i < static_cast<int>(variables_.size()); ++i)
  {
    f_ds += f_dfad.dx(number_of_arguments + i) * variables_[i]->time_derivative_value(scalar);
  }

  return f_ds;
}

std::shared_ptr<Core::Utils::FunctionOfScalar> Core::Utils::try_create_symbolic_function_of_scalar(
    const std::vector<Core::IO::InputParameterContainer>& parameters)
{
  const bool found_function_of_scalar =
      std::ranges::any_of(parameters, [](const Core::IO::InputParameterContainer& line)
          { return line.get_if<std::string>("SYMBOLIC_FUNCTION_OF_SCALAR") != nullptr; });

  if (!found_function_of_scalar) return nullptr;

  FOUR_C_ASSERT_ALWAYS(parameters.size() == 1,
      "SYMBOLIC_FUNCTION_OF_SCALAR must be defined by exactly one input line.");

  const auto& line = parameters.front();
  const int component = line.get_or<int>("COMPONENT", 0);
  FOUR_C_ASSERT_ALWAYS(
      component == 0, "SYMBOLIC_FUNCTION_OF_SCALAR does not support COMPONENT {}.", component);

  return std::make_shared<SymbolicFunctionOfScalar>(
      std::vector<std::string>{line.get<std::string>("SYMBOLIC_FUNCTION_OF_SCALAR")}, "s");
}

FOUR_C_NAMESPACE_CLOSE
