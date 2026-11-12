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

#define BOOST_TEST_MODULE "hypre Struct system"
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_NO_MAIN
#include <boost/test/unit_test.hpp>

#include "../src/electrokinetics/multigrid/HypreEnvironment.hpp"
#include "../src/electrokinetics/multigrid/HypreStructSystem.hpp"
#include "../src/electrokinetics/multigrid/StencilAssembly.hpp"
#include "multigrid_test_helpers.hpp"

#include <utils/Vector.hpp>

#include <mpi.h>

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

using namespace walberla::multigrid;

namespace {
struct Box {
  Utils::Vector3i offset;
  Utils::Vector3i dims;
  std::array<int, 3> ilower;
  std::array<int, 3> iupper;
};

/** Split the global grid along x between the MPI ranks. */
Box make_box(Utils::Vector3i const &grid) {
  int rank, size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  BOOST_REQUIRE_EQUAL(grid[0] % size, 0);
  auto const nx = grid[0] / size;
  return {Utils::Vector3i{rank * nx, 0, 0},
          Utils::Vector3i{nx, grid[1], grid[2]},
          {rank * nx, 0, 0},
          {rank * nx + nx - 1, grid[1] - 1, grid[2] - 1}};
}

std::array<int, 3> periods(Utils::Vector3i const &grid,
                           std::array<bool, 3> const &periodic) {
  return {periodic[0] ? grid[0] : 0, periodic[1] ? grid[1] : 0,
          periodic[2] ? grid[2] : 0};
}

/** Matrix for a permittivity that only depends on the global x index. */
std::vector<double> x_profile_matrix(Box const &box,
                                     Utils::Vector3i const &grid,
                                     std::array<bool, 3> const &periodic,
                                     std::vector<double> const &eps_x) {
  return assemble(
             box.dims, box.offset, grid, periodic,
             [&](int x, int, int) {
               auto const gx = (box.offset[0] + x + grid[0]) % grid[0];
               return eps_x[static_cast<std::size_t>(gx)];
             },
             [](int, int, int) { return false; },
             [](int, int, int) { return 0.; })
      .matrix;
}

std::vector<double> uniform_matrix(Box const &box, Utils::Vector3i const &grid,
                                   std::array<bool, 3> const &periodic,
                                   double eps = 1.) {
  return x_profile_matrix(
      box, grid, periodic,
      std::vector<double>(static_cast<std::size_t>(grid[0]), eps));
}

/** Solve a uniform-charge problem on a grid grounded along x. */
SolveResult solve_grounded_x(HypreStructSystem &system, Box const &box,
                             Utils::Vector3i const &grid,
                             std::vector<double> &solution,
                             std::vector<double> eps_x = {}) {
  if (eps_x.empty()) {
    eps_x.assign(static_cast<std::size_t>(grid[0]), 1.);
  }
  std::vector<double> rhs(system.n_local_cells(), 1.);
  solution.assign(system.n_local_cells(), 0.);
  auto const result = system.solve(rhs.data(), solution.data());
  auto const ref = multigrid_test::reference_1d(
      eps_x, std::vector<double>(static_cast<std::size_t>(grid[0]), 1.));
  for (int z = 0; z < box.dims[2]; ++z)
    for (int y = 0; y < box.dims[1]; ++y)
      for (int x = 0; x < box.dims[0]; ++x)
        BOOST_CHECK_SMALL(
            solution[linear_index(x, y, z, box.dims)] -
                ref[static_cast<std::size_t>(box.offset[0] + x)],
            1e-9);
  return result;
}
} // namespace

BOOST_AUTO_TEST_CASE(periodic_eigenmode_odd_sizes) {
  Utils::Vector3i const grid{8, 6, 5};
  std::array<bool, 3> const periodic{true, true, true};
  auto const box = make_box(grid);
  auto env = HypreEnvironment::acquire(HypreBackend::host);
  HypreStructSystem system(env, MPI_COMM_WORLD, box.ilower, box.iupper,
                           periods(grid, periodic), 1e-12, 200);
  auto matrix = uniform_matrix(box, grid, periodic);
  system.set_matrix(matrix.data());
  auto const n = system.n_local_cells();
  std::vector<double> rhs(n), solution(n, 0.), exact(n);
  auto const k = 2. * std::numbers::pi / grid[0];
  auto const eigenvalue = 2. - 2. * std::cos(k);
  for (int z = 0; z < box.dims[2]; ++z)
    for (int y = 0; y < box.dims[1]; ++y)
      for (int x = 0; x < box.dims[0]; ++x) {
        auto const i = linear_index(x, y, z, box.dims);
        rhs[i] = std::cos(k * (box.offset[0] + x));
        exact[i] = rhs[i] / eigenvalue;
      }
  auto const result = system.solve(rhs.data(), solution.data());
  BOOST_CHECK(result.converged);
  BOOST_CHECK_GT(result.iterations, 0);
  // the fully periodic operator is singular: PCG+PFMG returns the solution
  // up to an arbitrary constant (observed in the plan Task 2 spike), so
  // compare after removing the global mean
  double local_sum = 0.;
  for (auto const v : solution)
    local_sum += v;
  double global_sum = 0.;
  MPI_Allreduce(&local_sum, &global_sum, 1, MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD);
  auto const mean = global_sum / static_cast<double>(grid[0] * grid[1] * grid[2]);
  for (std::size_t i = 0; i < n; ++i)
    BOOST_CHECK_SMALL(solution[i] - mean - exact[i], 1e-9);
  BOOST_CHECK_EQUAL(system.n_setups(), 1);
}

BOOST_AUTO_TEST_CASE(thin_periodic_slab) {
  // PFMG coarsens periodic axes down to period 1 (or to an odd period);
  // the smoother must stay a fixed symmetric operator there for PCG to work
  std::array<bool, 3> const periodic{true, true, false};
  for (auto const &grid : {Utils::Vector3i{4, 4, 16}, Utils::Vector3i{2, 2, 16}}) {
    auto const box = make_box(grid);
    auto env = HypreEnvironment::acquire(HypreBackend::host);
    HypreStructSystem system(env, MPI_COMM_WORLD, box.ilower, box.iupper,
                             periods(grid, periodic), 1e-10, 100);
    auto matrix = uniform_matrix(box, grid, periodic);
    system.set_matrix(matrix.data());
    std::vector<double> rhs(system.n_local_cells()),
        solution(system.n_local_cells(), 0.);
    for (int z = 0; z < box.dims[2]; ++z)
      for (int y = 0; y < box.dims[1]; ++y)
        for (int x = 0; x < box.dims[0]; ++x) {
          auto const gx = box.offset[0] + x;
          auto const g = (gx * grid[1] + y) * grid[2] + z;
          rhs[linear_index(x, y, z, box.dims)] = std::sin(1.3 * g + 0.7);
        }
    auto const result = system.solve(rhs.data(), solution.data());
    BOOST_CHECK(result.converged);
    BOOST_CHECK_LT(result.iterations, 40);
  }
}

BOOST_AUTO_TEST_CASE(grounded_faces) {
  Utils::Vector3i const grid{8, 4, 4};
  std::array<bool, 3> const periodic{false, true, true};
  auto const box = make_box(grid);
  auto env = HypreEnvironment::acquire(HypreBackend::host);
  HypreStructSystem system(env, MPI_COMM_WORLD, box.ilower, box.iupper,
                           periods(grid, periodic), 1e-12, 200);
  auto matrix = uniform_matrix(box, grid, periodic);
  system.set_matrix(matrix.data());
  std::vector<double> solution;
  BOOST_CHECK(solve_grounded_x(system, box, grid, solution).converged);
}

BOOST_AUTO_TEST_CASE(reinitialization) {
  Utils::Vector3i const grid{8, 4, 4};
  std::array<bool, 3> const periodic{false, true, true};
  auto const box = make_box(grid);
  for (int round = 0; round < 2; ++round) {
    // the environment is released at the end of each round (HYPRE_Finalize)
    auto env = HypreEnvironment::acquire(HypreBackend::host);
    HypreStructSystem system(env, MPI_COMM_WORLD, box.ilower, box.iupper,
                             periods(grid, periodic), 1e-12, 200);
    auto matrix = uniform_matrix(box, grid, periodic);
    system.set_matrix(matrix.data());
    std::vector<double> solution;
    BOOST_CHECK(solve_grounded_x(system, box, grid, solution).converged);
  }
}

BOOST_AUTO_TEST_CASE(non_convergence_and_parameter_update) {
  Utils::Vector3i const grid{8, 4, 4};
  std::array<bool, 3> const periodic{false, true, true};
  auto const box = make_box(grid);
  auto env = HypreEnvironment::acquire(HypreBackend::host);
  HypreStructSystem system(env, MPI_COMM_WORLD, box.ilower, box.iupper,
                           periods(grid, periodic), 1e-14, 1);
  auto matrix = uniform_matrix(box, grid, periodic);
  system.set_matrix(matrix.data());
  std::vector<double> rhs(system.n_local_cells(), 1.);
  std::vector<double> solution(system.n_local_cells(), 0.);
  auto const result = system.solve(rhs.data(), solution.data());
  BOOST_CHECK(not result.converged);
  BOOST_CHECK_EQUAL(result.iterations, 1);
  BOOST_CHECK_GT(result.relative_residual, 1e-14);
  // raising the limits does not require a new setup
  system.set_tolerance(1e-12);
  system.set_max_iterations(200);
  std::vector<double> converged_solution;
  BOOST_CHECK(
      solve_grounded_x(system, box, grid, converged_solution).converged);
  // the iteration limit can exceed any value used before the setup
  system.set_max_iterations(5000);
  BOOST_CHECK(
      solve_grounded_x(system, box, grid, converged_solution).converged);
  BOOST_CHECK_EQUAL(system.n_setups(), 1);
}

BOOST_AUTO_TEST_CASE(variable_permittivity_across_ranks) {
  Utils::Vector3i const grid{8, 4, 4};
  std::array<bool, 3> const periodic{false, true, true};
  auto const box = make_box(grid);
  auto env = HypreEnvironment::acquire(HypreBackend::host);
  HypreStructSystem system(env, MPI_COMM_WORLD, box.ilower, box.iupper,
                           periods(grid, periodic), 1e-12, 200);
  // the jump sits on the rank boundary when running on 2 ranks
  std::vector<double> eps_x(static_cast<std::size_t>(grid[0]), 1.);
  for (std::size_t x = 4; x < eps_x.size(); ++x)
    eps_x[x] = 4.;
  auto matrix = x_profile_matrix(box, grid, periodic, eps_x);
  system.set_matrix(matrix.data());
  std::vector<double> solution;
  BOOST_CHECK(solve_grounded_x(system, box, grid, solution, eps_x).converged);
}

BOOST_AUTO_TEST_CASE(matrix_update) {
  Utils::Vector3i const grid{8, 4, 4};
  std::array<bool, 3> const periodic{false, true, true};
  auto const box = make_box(grid);
  auto env = HypreEnvironment::acquire(HypreBackend::host);
  HypreStructSystem system(env, MPI_COMM_WORLD, box.ilower, box.iupper,
                           periods(grid, periodic), 1e-12, 200);
  auto matrix = uniform_matrix(box, grid, periodic, 1.);
  system.set_matrix(matrix.data());
  std::vector<double> solution_1;
  BOOST_CHECK(solve_grounded_x(system, box, grid, solution_1).converged);
  matrix = uniform_matrix(box, grid, periodic, 2.);
  system.set_matrix(matrix.data());
  std::vector<double> solution_2;
  BOOST_CHECK(solve_grounded_x(
                  system, box, grid, solution_2,
                  std::vector<double>(static_cast<std::size_t>(grid[0]), 2.))
                  .converged);
  for (std::size_t i = 0; i < solution_1.size(); ++i)
    BOOST_CHECK_SMALL(solution_2[i] - solution_1[i] / 2., 1e-9);
  BOOST_CHECK_EQUAL(system.n_setups(), 2);
}

BOOST_AUTO_TEST_CASE(zero_rhs_and_missing_matrix) {
  Utils::Vector3i const grid{8, 4, 4};
  std::array<bool, 3> const periodic{false, true, true};
  auto const box = make_box(grid);
  auto env = HypreEnvironment::acquire(HypreBackend::host);
  HypreStructSystem system(env, MPI_COMM_WORLD, box.ilower, box.iupper,
                           periods(grid, periodic), 1e-12, 200);
  auto const n = system.n_local_cells();
  std::vector<double> rhs(n, 0.), solution(n, 1.);
  BOOST_CHECK_THROW(system.solve(rhs.data(), solution.data()),
                    std::logic_error);
  auto matrix = uniform_matrix(box, grid, periodic);
  system.set_matrix(matrix.data());
  // a previous solve must not leak its statistics into the zero-rhs case
  std::vector<double> previous;
  BOOST_CHECK_GT(solve_grounded_x(system, box, grid, previous).iterations, 0);
  auto const result = system.solve(rhs.data(), solution.data());
  BOOST_CHECK(result.converged);
  BOOST_CHECK_EQUAL(result.iterations, 0);
  BOOST_CHECK_EQUAL(result.relative_residual, 0.);
  for (auto const v : solution)
    BOOST_CHECK_EQUAL(v, 0.);
}

BOOST_AUTO_TEST_CASE(mixing_backends) {
  auto host = HypreEnvironment::acquire(HypreBackend::host);
  BOOST_CHECK_THROW(HypreEnvironment::acquire(HypreBackend::device),
                    std::runtime_error);
}

BOOST_AUTO_TEST_CASE(error_reporting) {
  BOOST_CHECK_THROW(check_hypre(1, "HYPRE_Dummy"), std::runtime_error);
  BOOST_CHECK_NO_THROW(check_hypre(0, "HYPRE_Dummy"));
}

int main(int argc, char **argv) {
  MPI_Init(&argc, &argv);
  auto const res = boost::unit_test::unit_test_main(init_unit_test, argc, argv);
  MPI_Finalize();
  return res;
}
