// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_UTILS_FUNCTION_OF_SCALAR_HPP
#define FOUR_C_UTILS_FUNCTION_OF_SCALAR_HPP

#include "4C_config.hpp"

#include "4C_io_input_parameter_container.hpp"
#include "4C_utils_functionvariables.hpp"
#include "4C_utils_symbolic_expression.fwd.hpp"

#include <memory>
#include <string>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::Utils
{
  /**
   * This interface encodes functions \f$ y = f(s) \f$ which take a single scalar \f$ s \f$ and
   * return a single scalar \f$ y \f$. Time-dependent curves are functions of the scalar time
   * \f$ t \f$ and are represented by the same interface.
   *
   * Vector-valued functions are represented by a set of components, selected by @p component.
   */
  class FunctionOfScalar
  {
   public:
    /**
     * Virtual destructor.
     */
    virtual ~FunctionOfScalar() = default;

    /**
     * Evaluate the @p component of the function for the given @p scalar.
     */
    [[nodiscard]] virtual double evaluate(double scalar, std::size_t component = 0) const = 0;

    /**
     * Evaluate the @p deriv_order derivative of the @p component of the function for the given
     * @p scalar. Implementations may throw for orders they do not support.
     */
    [[nodiscard]] virtual double evaluate_derivative(
        double scalar, int deriv_order, std::size_t component = 0) const = 0;
  };

  /**
   * @brief Function based on user-supplied expressions of a single scalar argument.
   *
   * The argument is bound to the name @p argument_name inside the expressions, e.g. `t` for
   * functions of time or `s` for general scalar functions. Constants are allowed. The function
   * can be vector-valued: each expression corresponds to one component.
   *
   * Only first derivatives are supported.
   *
   * @note Time-dependent FunctionVariable objects are evaluated at the argument value. They are
   * only meaningful for functions of time and are passed by the time-specific factory.
   */
  class SymbolicFunctionOfScalar : public FunctionOfScalar
  {
   public:
    /**
     * Create a SymbolicFunctionOfScalar from @p expressions, where each entry defines one
     * component. The argument of the function is named @p argument_name in the expressions.
     */
    SymbolicFunctionOfScalar(const std::vector<std::string>& expressions, std::string argument_name,
        std::vector<std::shared_ptr<FunctionVariable>> variables = {});

    [[nodiscard]] double evaluate(double scalar, std::size_t component = 0) const override;

    [[nodiscard]] double evaluate_derivative(
        double scalar, int deriv_order, std::size_t component = 0) const override;

   private:
    //! vector of parsed expressions
    std::vector<std::shared_ptr<Core::Utils::SymbolicExpression<double>>> expr_;

    //! name of the argument inside the expressions
    std::string argument_name_;

    //! vector of the function variables and all their definitions
    std::vector<std::shared_ptr<FunctionVariable>> variables_;
  };

  /**
   * Create a SymbolicFunctionOfScalar from input lines defining the keyword
   * SYMBOLIC_FUNCTION_OF_SCALAR. The argument is named `s`. Returns nullptr if the input does not
   * contain this keyword.
   */
  std::shared_ptr<FunctionOfScalar> try_create_symbolic_function_of_scalar(
      const std::vector<Core::IO::InputParameterContainer>& parameters);
}  // namespace Core::Utils

FOUR_C_NAMESPACE_CLOSE

#endif
