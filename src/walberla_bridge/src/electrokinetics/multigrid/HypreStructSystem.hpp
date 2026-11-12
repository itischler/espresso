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

#include "HypreEnvironment.hpp"
#include "StencilAssembly.hpp"

#include <HYPRE_struct_ls.h>
#include <HYPRE_struct_mv.h>
#include <HYPRE_utilities.h>

#include <mpi.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <memory>
#include <numeric>
#include <utility>

namespace walberla::multigrid {

/**
 * @brief PFMG smoother: 2 = symmetric red/black Gauss-Seidel.
 * Verified on host and device in the hypre spike (plan Task 2).
 */
inline constexpr int pfmg_relax_type = 2;

/**
 * @brief Iteration capacity reserved by PCG at setup time. With logging
 * enabled, hypre sizes its residual-history arrays by the maximum number of
 * iterations given at setup, so raising the limit later beyond that value
 * overflows them. The solver is rebuilt if a larger limit is requested.
 */
inline constexpr int pcg_iteration_capacity = 1000;

struct SolveResult {
  int iterations;
  double relative_residual;
  bool converged;
};

/**
 * @brief hypre Struct grid, 7-point matrix, vectors and PCG+PFMG solver for
 * one box per MPI rank.
 *
 * All arrays passed to this class must live in the memory space of the
 * environment's backend (host or device) and are ordered x fastest.
 */
class HypreStructSystem {
public:
  HypreStructSystem(std::shared_ptr<HypreEnvironment> env, MPI_Comm comm,
                    std::array<int, 3> const &ilower,
                    std::array<int, 3> const &iupper,
                    std::array<int, 3> const &periods)
      : m_env(std::move(env)), m_comm(comm), m_ilower(ilower),
        m_iupper(iupper) {
    m_env->activate();
    auto lo = m_ilower;
    auto hi = m_iupper;
    auto per = periods;
    check_hypre(HYPRE_StructGridCreate(m_comm, 3, &m_grid),
                "HYPRE_StructGridCreate");
    check_hypre(HYPRE_StructGridSetExtents(m_grid, lo.data(), hi.data()),
                "HYPRE_StructGridSetExtents");
    check_hypre(HYPRE_StructGridSetPeriodic(m_grid, per.data()),
                "HYPRE_StructGridSetPeriodic");
    check_hypre(HYPRE_StructGridAssemble(m_grid), "HYPRE_StructGridAssemble");
    check_hypre(HYPRE_StructStencilCreate(3, stencil_size, &m_stencil),
                "HYPRE_StructStencilCreate");
    for (int e = 0; e < stencil_size; ++e) {
      auto offset = stencil_offsets[static_cast<std::size_t>(e)];
      check_hypre(HYPRE_StructStencilSetElement(m_stencil, e, offset.data()),
                  "HYPRE_StructStencilSetElement");
    }
    for (auto *vector : {&m_rhs, &m_solution}) {
      check_hypre(HYPRE_StructVectorCreate(m_comm, m_grid, vector),
                  "HYPRE_StructVectorCreate");
      check_hypre(HYPRE_StructVectorInitialize(*vector),
                  "HYPRE_StructVectorInitialize");
      check_hypre(HYPRE_StructVectorSetConstantValues(*vector, 0.),
                  "HYPRE_StructVectorSetConstantValues");
      check_hypre(HYPRE_StructVectorAssemble(*vector),
                  "HYPRE_StructVectorAssemble");
    }
  }

  ~HypreStructSystem() {
    m_env->activate();
    destroy_solver();
    if (m_has_matrix) {
      HYPRE_StructMatrixDestroy(m_matrix);
    }
    HYPRE_StructVectorDestroy(m_rhs);
    HYPRE_StructVectorDestroy(m_solution);
    HYPRE_StructStencilDestroy(m_stencil);
    HYPRE_StructGridDestroy(m_grid);
  }

  HypreStructSystem(HypreStructSystem const &) = delete;
  HypreStructSystem &operator=(HypreStructSystem const &) = delete;

  /**
   * @brief Replace the matrix and rebuild the PCG+PFMG solver.
   * @param values  @ref stencil_size entries per local cell
   */
  void set_matrix(double *values, double tolerance, int max_iterations) {
    m_env->activate();
    destroy_solver();
    if (m_has_matrix) {
      HYPRE_StructMatrixDestroy(m_matrix);
      m_has_matrix = false;
    }
    check_hypre(HYPRE_StructMatrixCreate(m_comm, m_grid, m_stencil, &m_matrix),
                "HYPRE_StructMatrixCreate");
    m_has_matrix = true;
    check_hypre(HYPRE_StructMatrixInitialize(m_matrix),
                "HYPRE_StructMatrixInitialize");
    std::array<int, stencil_size> entries{};
    std::iota(entries.begin(), entries.end(), 0);
    auto lo = m_ilower;
    auto hi = m_iupper;
    check_hypre(HYPRE_StructMatrixSetBoxValues(m_matrix, lo.data(), hi.data(),
                                               stencil_size, entries.data(),
                                               values),
                "HYPRE_StructMatrixSetBoxValues");
    check_hypre(HYPRE_StructMatrixAssemble(m_matrix),
                "HYPRE_StructMatrixAssemble");
    m_tolerance = tolerance;
    m_max_iterations = max_iterations;
    setup_solver();
    ++m_n_setups;
  }

  void set_tolerance(double tolerance) {
    m_tolerance = tolerance;
    if (m_has_solver) {
      m_env->activate();
      check_hypre(HYPRE_StructPCGSetTol(m_pcg, tolerance),
                  "HYPRE_StructPCGSetTol");
    }
  }

  void set_max_iterations(int max_iterations) {
    m_max_iterations = max_iterations;
    if (m_has_solver) {
      m_env->activate();
      if (max_iterations > m_pcg_capacity) {
        destroy_solver();
        setup_solver();
      } else {
        check_hypre(HYPRE_StructPCGSetMaxIter(m_pcg, max_iterations),
                    "HYPRE_StructPCGSetMaxIter");
      }
    }
  }

  /**
   * @brief Solve A x = b.
   * @param rhs       right-hand side b
   * @param solution  initial guess on entry, solution on exit
   */
  SolveResult solve(double *rhs, double *solution) {
    m_env->activate();
    auto lo = m_ilower;
    auto hi = m_iupper;
    check_hypre(HYPRE_StructVectorSetBoxValues(m_rhs, lo.data(), hi.data(), rhs),
                "HYPRE_StructVectorSetBoxValues");
    check_hypre(HYPRE_StructVectorAssemble(m_rhs), "HYPRE_StructVectorAssemble");
    check_hypre(
        HYPRE_StructVectorSetBoxValues(m_solution, lo.data(), hi.data(), solution),
        "HYPRE_StructVectorSetBoxValues");
    check_hypre(HYPRE_StructVectorAssemble(m_solution),
                "HYPRE_StructVectorAssemble");
    auto const error = HYPRE_StructPCGSolve(m_pcg, m_matrix, m_rhs, m_solution);
    bool converged = true;
    if (error != 0) {
      if ((error & ~HYPRE_ERROR_CONV) == 0) {
        converged = false;
        HYPRE_ClearAllErrors();
      } else {
        check_hypre(error, "HYPRE_StructPCGSolve");
      }
    }
    SolveResult result{0, 0., converged};
    check_hypre(HYPRE_StructPCGGetNumIterations(m_pcg, &result.iterations),
                "HYPRE_StructPCGGetNumIterations");
    check_hypre(HYPRE_StructPCGGetFinalRelativeResidualNorm(
                    m_pcg, &result.relative_residual),
                "HYPRE_StructPCGGetFinalRelativeResidualNorm");
    check_hypre(
        HYPRE_StructVectorGetBoxValues(m_solution, lo.data(), hi.data(), solution),
        "HYPRE_StructVectorGetBoxValues");
    return result;
  }

  [[nodiscard]] std::size_t n_local_cells() const noexcept {
    std::size_t n = 1;
    for (std::size_t d = 0; d < 3; ++d) {
      n *= static_cast<std::size_t>(m_iupper[d] - m_ilower[d] + 1);
    }
    return n;
  }

  [[nodiscard]] int n_setups() const noexcept { return m_n_setups; }

private:
  void setup_solver() {
    m_pcg_capacity = std::max(m_max_iterations, pcg_iteration_capacity);
    create_solver();
    check_hypre(HYPRE_StructPCGSetup(m_pcg, m_matrix, m_rhs, m_solution),
                "HYPRE_StructPCGSetup");
    // the logging arrays are sized at setup, restore the requested limit
    check_hypre(HYPRE_StructPCGSetMaxIter(m_pcg, m_max_iterations),
                "HYPRE_StructPCGSetMaxIter");
  }

  void create_solver() {
    check_hypre(HYPRE_StructPCGCreate(m_comm, &m_pcg), "HYPRE_StructPCGCreate");
    check_hypre(HYPRE_StructPCGSetTol(m_pcg, m_tolerance),
                "HYPRE_StructPCGSetTol");
    check_hypre(HYPRE_StructPCGSetMaxIter(m_pcg, m_pcg_capacity),
                "HYPRE_StructPCGSetMaxIter");
    check_hypre(HYPRE_StructPCGSetTwoNorm(m_pcg, 1), "HYPRE_StructPCGSetTwoNorm");
    check_hypre(HYPRE_StructPCGSetRelChange(m_pcg, 0),
                "HYPRE_StructPCGSetRelChange");
    check_hypre(HYPRE_StructPCGSetPrintLevel(m_pcg, 0),
                "HYPRE_StructPCGSetPrintLevel");
    check_hypre(HYPRE_StructPCGSetLogging(m_pcg, 1), "HYPRE_StructPCGSetLogging");
    check_hypre(HYPRE_StructPFMGCreate(m_comm, &m_pfmg),
                "HYPRE_StructPFMGCreate");
    check_hypre(HYPRE_StructPFMGSetMaxIter(m_pfmg, 1),
                "HYPRE_StructPFMGSetMaxIter");
    check_hypre(HYPRE_StructPFMGSetTol(m_pfmg, 0.), "HYPRE_StructPFMGSetTol");
    check_hypre(HYPRE_StructPFMGSetZeroGuess(m_pfmg),
                "HYPRE_StructPFMGSetZeroGuess");
    check_hypre(HYPRE_StructPFMGSetRelaxType(m_pfmg, pfmg_relax_type),
                "HYPRE_StructPFMGSetRelaxType");
    check_hypre(HYPRE_StructPFMGSetNumPreRelax(m_pfmg, 1),
                "HYPRE_StructPFMGSetNumPreRelax");
    check_hypre(HYPRE_StructPFMGSetNumPostRelax(m_pfmg, 1),
                "HYPRE_StructPFMGSetNumPostRelax");
    check_hypre(HYPRE_StructPCGSetPrecond(m_pcg, HYPRE_StructPFMGSolve,
                                          HYPRE_StructPFMGSetup, m_pfmg),
                "HYPRE_StructPCGSetPrecond");
    m_has_solver = true;
  }

  void destroy_solver() {
    if (m_has_solver) {
      HYPRE_StructPFMGDestroy(m_pfmg);
      HYPRE_StructPCGDestroy(m_pcg);
      m_has_solver = false;
    }
  }

  std::shared_ptr<HypreEnvironment> m_env;
  MPI_Comm m_comm;
  std::array<int, 3> m_ilower;
  std::array<int, 3> m_iupper;
  HYPRE_StructGrid m_grid{};
  HYPRE_StructStencil m_stencil{};
  HYPRE_StructMatrix m_matrix{};
  HYPRE_StructVector m_rhs{};
  HYPRE_StructVector m_solution{};
  HYPRE_StructSolver m_pcg{};
  HYPRE_StructSolver m_pfmg{};
  bool m_has_matrix = false;
  bool m_has_solver = false;
  double m_tolerance = 1e-8;
  int m_max_iterations = 200;
  int m_pcg_capacity = 0;
  int m_n_setups = 0;
};

} // namespace walberla::multigrid
