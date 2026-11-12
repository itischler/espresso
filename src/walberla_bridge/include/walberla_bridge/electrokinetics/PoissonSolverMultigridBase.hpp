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

#pragma once

#include <walberla_bridge/electrokinetics/PoissonSolver.hpp>

#include <utils/Vector.hpp>

namespace walberla {

/** @brief Parameters and diagnostics of the iterative multigrid solver. */
class PoissonSolverMultigridBase : public PoissonSolver {
public:
  using PoissonSolver::PoissonSolver;

  [[nodiscard]] virtual Utils::Vector<bool, 3> const &
  get_periodicity() const noexcept = 0;
  [[nodiscard]] virtual double get_tolerance() const noexcept = 0;
  virtual void set_tolerance(double tolerance) = 0;
  [[nodiscard]] virtual int get_max_iterations() const noexcept = 0;
  virtual void set_max_iterations(int max_iterations) = 0;
  /** @brief Number of PCG iterations of the last solve. */
  [[nodiscard]] virtual int get_n_iterations() const noexcept = 0;
  /** @brief Final relative residual of the last solve. */
  [[nodiscard]] virtual double get_residual() const noexcept = 0;
  /**
   * @brief Number of matrix setups (assembly + PFMG setup) since the last
   * setup() call.
   */
  [[nodiscard]] virtual int get_n_setups() const noexcept = 0;
};

} // namespace walberla
