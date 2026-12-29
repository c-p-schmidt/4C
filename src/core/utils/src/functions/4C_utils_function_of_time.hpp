// This file is part of 4C multiphysics licensed under the
// GNU Lesser General Public License v3.0 or later.
//
// See the LICENSE.md file in the top-level for license information.
//
// SPDX-License-Identifier: LGPL-3.0-or-later

#ifndef FOUR_C_UTILS_FUNCTION_OF_TIME_HPP
#define FOUR_C_UTILS_FUNCTION_OF_TIME_HPP

#include "4C_config.hpp"

#include "4C_io_input_parameter_container.hpp"
#include "4C_utils_function_of_scalar.hpp"
#include "4C_utils_functionvariables.hpp"

#include <memory>
#include <string>
#include <utility>
#include <vector>

FOUR_C_NAMESPACE_OPEN

namespace Core::Utils
{
  /**
   * @brief Function of time based on user-supplied expressions
   *
   * This is a SymbolicFunctionOfScalar whose argument is the time `t`. Time-dependent
   * FunctionVariable objects are evaluated at the time value.
   */
  class SymbolicFunctionOfTime : public SymbolicFunctionOfScalar
  {
   public:
    /**
     * Create a SymbolicFunctionOfTime from a vector of @p expressions and a vector of @p variables.
     * Any time-dependent variables basing on the FunctionVariable must be passed in the @p
     * variables vector.
     */
    SymbolicFunctionOfTime(const std::vector<std::string>& expressions,
        std::vector<std::shared_ptr<FunctionVariable>> variables)
        : SymbolicFunctionOfScalar(expressions, "t", std::move(variables))
    {
    }
  };

  /**
   * Functions of time are functions of the scalar time. The alias allows to name them as such at
   * call sites. It is the same type as FunctionOfScalar, so both names can be used to query the
   * same function from the FunctionManager.
   */
  using FunctionOfTime = FunctionOfScalar;

  //! create a vector function of time from multiple expressions
  std::shared_ptr<FunctionOfTime> try_create_function_of_time(
      const std::vector<Core::IO::InputParameterContainer>& parameters);

}  // namespace Core::Utils

FOUR_C_NAMESPACE_CLOSE

#endif
