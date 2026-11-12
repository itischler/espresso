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

#include <array>
#include <cstddef>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace walberla::multigrid {

static_assert(std::is_same_v<HYPRE_Int, int> and
                  std::is_same_v<HYPRE_Real, double>,
              "hypre must be built without HYPRE_BIGINT and HYPRE_SINGLE");

/**
 * @brief PFMG smoother: 1 = weighted Jacobi.
 * Red/black Gauss-Seidel (2, 3) is not a fixed symmetric operator on
 * coarse levels where PFMG has coarsened a periodic dimension to period 1
 * or to an odd period (it reads stale same-colour values), which stalls PCG
 * on thin periodic domains such as 4x4x16 periodic in x and y.
 */
inline constexpr int pfmg_relax_type = 1;

struct SolveResult {
  int iterations;
  double relative_residual;
  bool converged;
};

/**
 * @brief Deleter for a hypre handle. Activates the environment's backend
 * before calling the destroy function and never throws.
 */
template <auto Destroy> class HypreDeleter {
public:
  HypreDeleter() = default;
  explicit HypreDeleter(HypreEnvironment const *env) : m_env(env) {}

  template <typename T> void operator()(T *handle) const noexcept {
    if (m_env) {
      try {
        m_env->activate();
      } catch (...) { // NOLINT(bugprone-empty-catch)
      }
    }
    Destroy(handle);
    HYPRE_ClearAllErrors();
  }

private:
  HypreEnvironment const *m_env = nullptr;
};

/** @brief Owning hypre handle (hypre handles are pointers to structs). */
template <typename Handle, auto Destroy>
using HypreHandle =
    std::unique_ptr<std::remove_pointer_t<Handle>, HypreDeleter<Destroy>>;

/**
 * @brief hypre Struct grid, 7-point matrix, vectors and PCG+PFMG solver for
 * one box per MPI rank.
 *
 * All arrays passed to this class must live in the memory space of the
 * environment's backend (host or device) and are ordered x fastest.
 */
class HypreStructSystem {
  using Grid = HypreHandle<HYPRE_StructGrid, &HYPRE_StructGridDestroy>;
  using Stencil = HypreHandle<HYPRE_StructStencil, &HYPRE_StructStencilDestroy>;
  using Matrix = HypreHandle<HYPRE_StructMatrix, &HYPRE_StructMatrixDestroy>;
  using Vector = HypreHandle<HYPRE_StructVector, &HYPRE_StructVectorDestroy>;
  using PCGSolver = HypreHandle<HYPRE_StructSolver, &HYPRE_StructPCGDestroy>;
  using PFMGSolver = HypreHandle<HYPRE_StructSolver, &HYPRE_StructPFMGDestroy>;

public:
  HypreStructSystem(std::shared_ptr<HypreEnvironment> env, MPI_Comm comm,
                    std::array<int, 3> const &ilower,
                    std::array<int, 3> const &iupper,
                    std::array<int, 3> const &periods, double tolerance,
                    int max_iterations)
      : m_env(std::move(env)), m_comm(comm), m_ilower(ilower),
        m_iupper(iupper), m_tolerance(tolerance),
        m_max_iterations(max_iterations) {
    m_env->activate();
    auto lo = m_ilower;
    auto hi = m_iupper;
    auto per = periods;
    m_grid = create<Grid>(
        [this](auto *h) { return HYPRE_StructGridCreate(m_comm, 3, h); },
        "HYPRE_StructGridCreate");
    check_hypre(HYPRE_StructGridSetExtents(m_grid.get(), lo.data(), hi.data()),
                "HYPRE_StructGridSetExtents");
    check_hypre(HYPRE_StructGridSetPeriodic(m_grid.get(), per.data()),
                "HYPRE_StructGridSetPeriodic");
    check_hypre(HYPRE_StructGridAssemble(m_grid.get()),
                "HYPRE_StructGridAssemble");
    m_stencil = create<Stencil>(
        [](auto *h) { return HYPRE_StructStencilCreate(3, stencil_size, h); },
        "HYPRE_StructStencilCreate");
    for (int e = 0; e < stencil_size; ++e) {
      auto offset = stencil_offsets[static_cast<std::size_t>(e)];
      check_hypre(
          HYPRE_StructStencilSetElement(m_stencil.get(), e, offset.data()),
          "HYPRE_StructStencilSetElement");
    }
    for (auto *vector : {&m_rhs, &m_solution}) {
      *vector = create<Vector>(
          [this](auto *h) {
            return HYPRE_StructVectorCreate(m_comm, m_grid.get(), h);
          },
          "HYPRE_StructVectorCreate");
      check_hypre(HYPRE_StructVectorInitialize(vector->get()),
                  "HYPRE_StructVectorInitialize");
      check_hypre(HYPRE_StructVectorSetConstantValues(vector->get(), 0.),
                  "HYPRE_StructVectorSetConstantValues");
      check_hypre(HYPRE_StructVectorAssemble(vector->get()),
                  "HYPRE_StructVectorAssemble");
    }
  }

  HypreStructSystem(HypreStructSystem const &) = delete;
  HypreStructSystem &operator=(HypreStructSystem const &) = delete;

  /**
   * @brief Replace the matrix and rebuild the PCG+PFMG solver with the
   * current tolerance and iteration limit. If this throws, the previous
   * matrix and solver remain in place.
   * @param values  @ref stencil_size entries per local cell
   */
  void set_matrix(double *values) {
    m_env->activate();
    auto matrix = create<Matrix>(
        [this](auto *h) {
          return HYPRE_StructMatrixCreate(m_comm, m_grid.get(), m_stencil.get(),
                                          h);
        },
        "HYPRE_StructMatrixCreate");
    check_hypre(HYPRE_StructMatrixInitialize(matrix.get()),
                "HYPRE_StructMatrixInitialize");
    std::array<int, stencil_size> entries{};
    std::iota(entries.begin(), entries.end(), 0);
    auto lo = m_ilower;
    auto hi = m_iupper;
    check_hypre(HYPRE_StructMatrixSetBoxValues(matrix.get(), lo.data(),
                                               hi.data(), stencil_size,
                                               entries.data(), values),
                "HYPRE_StructMatrixSetBoxValues");
    check_hypre(HYPRE_StructMatrixAssemble(matrix.get()),
                "HYPRE_StructMatrixAssemble");
    auto pfmg = create_preconditioner();
    auto pcg = create_solver(pfmg.get());
    check_hypre(HYPRE_StructPCGSetup(pcg.get(), matrix.get(), m_rhs.get(),
                                     m_solution.get()),
                "HYPRE_StructPCGSetup");
    m_pcg.reset();
    m_pfmg.reset();
    m_matrix = std::move(matrix);
    m_pfmg = std::move(pfmg);
    m_pcg = std::move(pcg);
    ++m_n_setups;
  }

  void set_tolerance(double tolerance) {
    m_tolerance = tolerance;
    if (m_pcg) {
      m_env->activate();
      check_hypre(HYPRE_StructPCGSetTol(m_pcg.get(), tolerance),
                  "HYPRE_StructPCGSetTol");
    }
  }

  void set_max_iterations(int max_iterations) {
    m_max_iterations = max_iterations;
    if (m_pcg) {
      m_env->activate();
      check_hypre(HYPRE_StructPCGSetMaxIter(m_pcg.get(), max_iterations),
                  "HYPRE_StructPCGSetMaxIter");
    }
  }

  /**
   * @brief Solve A x = b.
   *
   * A zero right-hand side is handled without calling PCG (which would
   * return early without updating its iteration count and residual):
   * the solution is set to zero and reported as converged after
   * 0 iterations with a relative residual of 0.
   *
   * @param rhs       right-hand side b
   * @param solution  initial guess on entry, solution on exit
   */
  SolveResult solve(double *rhs, double *solution) {
    if (not m_pcg) {
      throw std::logic_error(
          "HypreStructSystem: set_matrix() must be called before solve()");
    }
    m_env->activate();
    auto lo = m_ilower;
    auto hi = m_iupper;
    check_hypre(
        HYPRE_StructVectorSetBoxValues(m_rhs.get(), lo.data(), hi.data(), rhs),
        "HYPRE_StructVectorSetBoxValues");
    check_hypre(HYPRE_StructVectorAssemble(m_rhs.get()),
                "HYPRE_StructVectorAssemble");
    double rhs_norm2 = 0.;
    check_hypre(
        HYPRE_StructVectorInnerProd(m_rhs.get(), m_rhs.get(), &rhs_norm2),
        "HYPRE_StructVectorInnerProd");
    if (rhs_norm2 == 0.) {
      check_hypre(HYPRE_StructVectorSetConstantValues(m_solution.get(), 0.),
                  "HYPRE_StructVectorSetConstantValues");
      check_hypre(HYPRE_StructVectorGetBoxValues(m_solution.get(), lo.data(),
                                                 hi.data(), solution),
                  "HYPRE_StructVectorGetBoxValues");
      return {0, 0., true};
    }
    check_hypre(HYPRE_StructVectorSetBoxValues(m_solution.get(), lo.data(),
                                               hi.data(), solution),
                "HYPRE_StructVectorSetBoxValues");
    check_hypre(HYPRE_StructVectorAssemble(m_solution.get()),
                "HYPRE_StructVectorAssemble");
    auto const error = HYPRE_StructPCGSolve(m_pcg.get(), m_matrix.get(),
                                            m_rhs.get(), m_solution.get());
    bool converged = true;
    if (error != 0) {
      // hypre also reports PCG breakdowns (indefinite matrix) with this
      // flag, which cannot happen for eps > 0
      if ((error & ~HYPRE_ERROR_CONV) == 0) {
        converged = false;
        HYPRE_ClearAllErrors();
      } else {
        check_hypre(error, "HYPRE_StructPCGSolve");
      }
    }
    SolveResult result{0, 0., converged};
    check_hypre(
        HYPRE_StructPCGGetNumIterations(m_pcg.get(), &result.iterations),
        "HYPRE_StructPCGGetNumIterations");
    check_hypre(HYPRE_StructPCGGetFinalRelativeResidualNorm(
                    m_pcg.get(), &result.relative_residual),
                "HYPRE_StructPCGGetFinalRelativeResidualNorm");
    check_hypre(HYPRE_StructVectorGetBoxValues(m_solution.get(), lo.data(),
                                               hi.data(), solution),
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
  /**
   * @brief Create a hypre object and take ownership of it, even if the
   * create function reports an error.
   */
  template <typename Owner, typename CreateFunction>
  Owner create(CreateFunction &&create_function, char const *name) const {
    typename Owner::pointer raw = nullptr;
    auto const error = create_function(&raw);
    Owner handle(raw, typename Owner::deleter_type(m_env.get()));
    check_hypre(error, name);
    return handle;
  }

  PFMGSolver create_preconditioner() const {
    auto pfmg = create<PFMGSolver>(
        [this](auto *h) { return HYPRE_StructPFMGCreate(m_comm, h); },
        "HYPRE_StructPFMGCreate");
    check_hypre(HYPRE_StructPFMGSetMaxIter(pfmg.get(), 1),
                "HYPRE_StructPFMGSetMaxIter");
    check_hypre(HYPRE_StructPFMGSetTol(pfmg.get(), 0.),
                "HYPRE_StructPFMGSetTol");
    check_hypre(HYPRE_StructPFMGSetZeroGuess(pfmg.get()),
                "HYPRE_StructPFMGSetZeroGuess");
    check_hypre(HYPRE_StructPFMGSetRelaxType(pfmg.get(), pfmg_relax_type),
                "HYPRE_StructPFMGSetRelaxType");
    check_hypre(HYPRE_StructPFMGSetNumPreRelax(pfmg.get(), 1),
                "HYPRE_StructPFMGSetNumPreRelax");
    check_hypre(HYPRE_StructPFMGSetNumPostRelax(pfmg.get(), 1),
                "HYPRE_StructPFMGSetNumPostRelax");
    return pfmg;
  }

  PCGSolver create_solver(HYPRE_StructSolver preconditioner) const {
    auto pcg = create<PCGSolver>(
        [this](auto *h) { return HYPRE_StructPCGCreate(m_comm, h); },
        "HYPRE_StructPCGCreate");
    check_hypre(HYPRE_StructPCGSetTol(pcg.get(), m_tolerance),
                "HYPRE_StructPCGSetTol");
    check_hypre(HYPRE_StructPCGSetMaxIter(pcg.get(), m_max_iterations),
                "HYPRE_StructPCGSetMaxIter");
    check_hypre(HYPRE_StructPCGSetTwoNorm(pcg.get(), 1),
                "HYPRE_StructPCGSetTwoNorm");
    check_hypre(HYPRE_StructPCGSetRelChange(pcg.get(), 0),
                "HYPRE_StructPCGSetRelChange");
    check_hypre(HYPRE_StructPCGSetPrintLevel(pcg.get(), 0),
                "HYPRE_StructPCGSetPrintLevel");
    // no residual history: its arrays are sized by the iteration limit at
    // setup time; iteration count and final residual are logged regardless
    check_hypre(HYPRE_StructPCGSetLogging(pcg.get(), 0),
                "HYPRE_StructPCGSetLogging");
    check_hypre(HYPRE_StructPCGSetPrecond(pcg.get(), HYPRE_StructPFMGSolve,
                                          HYPRE_StructPFMGSetup,
                                          preconditioner),
                "HYPRE_StructPCGSetPrecond");
    return pcg;
  }

  /** First member: hypre is finalized after all handles are destroyed. */
  std::shared_ptr<HypreEnvironment> m_env;
  MPI_Comm m_comm;
  std::array<int, 3> m_ilower;
  std::array<int, 3> m_iupper;
  double m_tolerance;
  int m_max_iterations;
  int m_n_setups = 0;
  // declaration order is the reverse of the destruction order
  Grid m_grid;
  Stencil m_stencil;
  Vector m_rhs;
  Vector m_solution;
  Matrix m_matrix;
  PFMGSolver m_pfmg;
  PCGSolver m_pcg;
};

} // namespace walberla::multigrid
