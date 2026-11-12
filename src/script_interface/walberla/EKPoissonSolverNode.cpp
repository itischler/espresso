/*
 * Copyright (C) 2025-2026 The ESPResSo project
 *
 * This file is part of ESPResSo.
 *
 * ESPResSo is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * ESPResSo is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include <config/config.hpp>

#ifdef ESPRESSO_WALBERLA

#include "EKPoissonSolverNode.hpp"

#include "LatticeIndices.hpp"

#include <walberla_bridge/electrokinetics/PoissonSolver.hpp>

#include <script_interface/Variant.hpp>

#include <utils/Vector.hpp>
#include <utils/mpi/reduce_optional.hpp>

#include <boost/mpi/collectives/all_reduce.hpp>

#include <functional>
#include <optional>
#include <stdexcept>
#include <string>

namespace ScriptInterface::walberla {

Variant EKPoissonSolverNode::do_call_method(std::string const &name,
                                            VariantMap const &params) {
  if (name == "override_index") {
    // this hidden feature is used to iterate an EK slice without
    // rebuilding an EKPoissonSolverNode for each node in the slice
    auto const index = get_value<Utils::Vector3i>(params, "index");
    if (not is_index_valid(index, m_grid_size)) {
      return 1;
    }
    m_index = index;
    return 0;
  }
  if (name == "get_potential") {
    auto const result = m_ek_poisson_solver->get_node_potential(m_index);
    return Utils::Mpi::reduce_optional(context()->get_comm(), result) /
           m_conv_potential;
  }
  if (name == "set_potential") {
    auto const potential = get_value<double>(params, "value");
    context()->parallel_try_catch([&]() {
      m_ek_poisson_solver->set_node_potential(m_index,
                                              potential * m_conv_potential);
    });
    return {};
  }

  if (name == "get_permittivity") {
    std::optional<double> result;
    context()->parallel_try_catch([&]() {
      result = m_ek_poisson_solver->get_node_permittivity(m_index);
    });
    return Utils::Mpi::reduce_optional(context()->get_comm(), result) /
           m_conv_permittivity;
  }
  if (name == "set_permittivity") {
    auto const value = get_value<double>(params, "value");
    context()->parallel_try_catch([&]() {
      if (not(value > 0.)) {
        throw std::domain_error("Parameter 'permittivity' must be > 0");
      }
      m_ek_poisson_solver->set_node_permittivity(m_index,
                                                 value * m_conv_permittivity);
    });
    return {};
  }
  if (name == "get_is_boundary") {
    std::optional<bool> result;
    context()->parallel_try_catch([&]() {
      result = m_ek_poisson_solver->get_node_is_boundary(m_index);
    });
    return Utils::Mpi::reduce_optional(context()->get_comm(), result);
  }
  if (name == "get_potential_at_boundary") {
    std::optional<bool> is_boundary;
    context()->parallel_try_catch([&]() {
      is_boundary = m_ek_poisson_solver->get_node_is_boundary(m_index);
    });
    auto const any_boundary = boost::mpi::all_reduce(
        context()->get_comm(), is_boundary ? *is_boundary : false,
        std::logical_or<>());
    if (any_boundary) {
      auto const result =
          m_ek_poisson_solver->get_node_potential_at_boundary(m_index);
      return Utils::Mpi::reduce_optional(context()->get_comm(), result) /
             m_conv_potential;
    }
    return Variant{None{}};
  }
  if (name == "set_potential_at_boundary") {
    context()->parallel_try_catch([&]() {
      if (is_none(params.at("value"))) {
        m_ek_poisson_solver->remove_node_from_potential_boundary(m_index);
      } else {
        auto const value = get_value<double>(params, "value");
        m_ek_poisson_solver->set_node_potential_boundary(
            m_index, value * m_conv_potential);
      }
    });
    return {};
  }

  return {};
}

} // namespace ScriptInterface::walberla

#endif // ESPRESSO_WALBERLA
