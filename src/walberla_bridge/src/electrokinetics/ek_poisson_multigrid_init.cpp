/*
 * Copyright (C) 2026 The ESPResSo project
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

#include "PoissonSolverMultigrid.hpp"

#include <walberla_bridge/Architecture.hpp>
#include <walberla_bridge/LatticeWalberla.hpp>
#include <walberla_bridge/electrokinetics/ek_walberla_init.hpp>

#include <utils/Vector.hpp>

#include <memory>

namespace walberla {

std::shared_ptr<PoissonSolverMultigridBase> new_ek_poisson_multigrid(
    std::shared_ptr<LatticeWalberla> const &lattice, double permittivity,
    Utils::Vector<bool, 3> const &periodicity, double tolerance,
    int max_iterations, bool single_precision) {
  if (single_precision) {
    return std::make_shared<PoissonSolverMultigrid<float, lbmpy::Arch::CPU>>(
        lattice, permittivity, periodicity, tolerance, max_iterations);
  }
  return std::make_shared<PoissonSolverMultigrid<double, lbmpy::Arch::CPU>>(
      lattice, permittivity, periodicity, tolerance, max_iterations);
}

} // namespace walberla
