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
#define BOOST_TEST_MODULE "Poisson solver multigrid"
#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_NO_MAIN

#include <boost/test/unit_test.hpp>

#include "../src/electrokinetics/PoissonSolverMultigrid.hpp"
#include "multigrid_test_helpers.hpp"

#include <walberla_bridge/LatticeWalberla.hpp>
#include <walberla_bridge/electrokinetics/ek_walberla_init.hpp>

#include <utils/Vector.hpp>

#include <waLBerlaDefinitions.h>

#if defined(WALBERLA_BUILD_WITH_CUDA) and defined(ESPRESSO_TEST_BUILD_FOR_GPU)
#include <cuda_runtime_api.h>
#endif

#include <mpi.h>

#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

using Utils::Vector3d;
using Utils::Vector3i;
using Periodicity = Utils::Vector<bool, 3>;

static Vector3i mpi_shape;

boost::test_tools::assertion_result has_gpu(boost::unit_test::test_unit_id) {
  bool has_compatible_device = false;
#if defined(WALBERLA_BUILD_WITH_CUDA) and defined(ESPRESSO_TEST_BUILD_FOR_GPU)
  int n_devices = 0;
  cudaGetDeviceCount(&n_devices);
  if (n_devices > 0) {
    cudaDeviceProp prop;
    cudaGetDeviceProperties(&prop, 0);
    has_compatible_device = prop.major >= 3;
  }
#endif
  return has_compatible_device;
}

template <lbmpy::Arch Architecture = lbmpy::Arch::CPU> struct SpeciesFactory {
  static auto constexpr make = walberla::new_ek_walberla_cpu;
};
#if defined(WALBERLA_BUILD_WITH_CUDA) and defined(ESPRESSO_TEST_BUILD_FOR_GPU)
template <> struct SpeciesFactory<lbmpy::Arch::GPU> {
  static auto constexpr make = walberla::new_ek_walberla_gpu;
};
#endif

/** Default grid 4x4x10; with 2 ranks the domain is split along x only. */
template <lbmpy::Arch Architecture> struct Setup {
  using Solver = walberla::PoissonSolverMultigrid<double, Architecture>;
  Vector3i grid;
  std::shared_ptr<LatticeWalberla> lattice;
  std::shared_ptr<Solver> solver;
  Vector3i lc, uc;

  Setup(Periodicity const &periodicity, double permittivity,
        double tolerance = 1e-12, int max_iterations = 500,
        Vector3i const &grid_dimensions = Vector3i{4, 4, 10})
      : grid(grid_dimensions) {
    lattice = std::make_shared<LatticeWalberla>(grid, mpi_shape, mpi_shape, 1u);
    solver = std::make_shared<Solver>(lattice, permittivity, periodicity,
                                      tolerance, max_iterations);
    solver->setup(false);
    std::tie(lc, uc) = lattice->get_local_grid_range();
  }

  void add_uniform_charge(double density) {
    auto species = SpeciesFactory<Architecture>::make(
        lattice, 0., 0., 1., Vector3d{}, density, false, false, false, false,
        0u);
    solver->add_charge_to_field(species->get_density_id(), 1.);
  }

  /** Slice accessors take the rank-local part of a slice. */
  void pin_bottom_layer(double value) {
    auto const dims = uc - lc;
    std::vector<std::optional<double>> values(
        static_cast<std::size_t>(dims[0] * dims[1]), value);
    solver->set_slice_potential_boundary(Vector3i{lc[0], lc[1], 0},
                                         Vector3i{uc[0], uc[1], 1}, values);
  }

  /** Potential at (local x, local y, z); ghost layers are accessible. */
  double phi(int z) const { return phi_at(Vector3i{lc[0], lc[1], z}); }

  /** Potential at a global node; ghost layers are accessible. */
  double phi_at(Vector3i const &node) const {
    auto const value = solver->get_node_potential(node, true);
    BOOST_REQUIRE(value);
    return *value;
  }

  bool owns(Vector3i const &node) const {
    return node[0] >= lc[0] and node[0] < uc[0] and node[1] >= lc[1] and
           node[1] < uc[1] and node[2] >= lc[2] and node[2] < uc[2];
  }
};

template <lbmpy::Arch A> void test_plate_capacitor() {
  Setup<A> s(Periodicity{true, true, false}, 0.5);
  s.pin_bottom_layer(1.);
  s.solver->reset_charge_field();
  s.solver->solve();
  for (int z = 0; z < 10; ++z) {
    BOOST_CHECK_SMALL(s.phi(z) - (1. - z / 9.5), 1e-9);
  }
  // ghost layers beyond the grounded faces mirror the boundary cells
  BOOST_CHECK_SMALL(s.phi(-1) + s.phi(0), 1e-9);
  BOOST_CHECK_SMALL(s.phi(10) + s.phi(9), 1e-9);
  // a ghost update (e.g. from a slice setter) keeps the mirrored ghosts
  s.solver->ghost_communication();
  BOOST_CHECK_SMALL(s.phi(-1) + s.phi(0), 1e-9);
  BOOST_CHECK_SMALL(s.phi(10) + s.phi(9), 1e-9);
  BOOST_CHECK(s.solver->pop_solver_warning().empty());
  BOOST_CHECK(*s.solver->get_node_is_boundary(Vector3i{s.lc[0], s.lc[1], 0}));
  BOOST_CHECK(not *s.solver->get_node_is_boundary(Vector3i{s.lc[0], s.lc[1], 1}));
  BOOST_CHECK_CLOSE(
      *s.solver->get_node_potential_at_boundary(Vector3i{s.lc[0], s.lc[1], 0}),
      1., 1e-12);
}

template <lbmpy::Arch A> void test_dielectric_with_charge() {
  Setup<A> s(Periodicity{true, true, false}, 1.);
  auto const dims = s.uc - s.lc;
  std::vector<double> eps_top(static_cast<std::size_t>(dims[0] * dims[1] * 5),
                              3.);
  s.solver->set_slice_permittivity(Vector3i{s.lc[0], s.lc[1], 5},
                                   Vector3i{s.uc[0], s.uc[1], 10}, eps_top);
  s.solver->reset_charge_field();
  s.add_uniform_charge(0.2);
  s.solver->solve();
  std::vector<double> eps(10, 1.), rho(10, 0.2);
  for (std::size_t z = 5; z < 10; ++z) {
    eps[z] = 3.;
  }
  auto const ref = multigrid_test::reference_1d(eps, rho);
  for (int z = 0; z < 10; ++z) {
    BOOST_CHECK_SMALL(s.phi(z) - ref[static_cast<std::size_t>(z)], 1e-9);
  }
  BOOST_CHECK_CLOSE(
      *s.solver->get_node_permittivity(Vector3i{s.lc[0], s.lc[1], 7}), 3.,
      1e-12);
  BOOST_CHECK_CLOSE(
      *s.solver->get_node_permittivity(Vector3i{s.lc[0], s.lc[1], 2}), 1.,
      1e-12);
}

template <lbmpy::Arch A> void test_dirty_flags() {
  Setup<A> s(Periodicity{true, true, false}, 1.);
  s.pin_bottom_layer(1.);
  s.solver->reset_charge_field();
  s.solver->solve();
  BOOST_CHECK_EQUAL(s.solver->get_n_setups(), 1);
  // same pinned cells, new value: right-hand side only
  s.pin_bottom_layer(2.);
  s.solver->solve();
  BOOST_CHECK_EQUAL(s.solver->get_n_setups(), 1);
  BOOST_CHECK_SMALL(s.phi(1) - 2. * (1. - 1. / 9.5), 1e-9);
  // a permittivity change on one rank triggers a setup on all ranks
  int rank;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  if (rank == 0) {
    s.solver->set_node_permittivity(Vector3i{s.lc[0], s.lc[1], 4}, 2.);
  }
  s.solver->solve();
  BOOST_CHECK_EQUAL(s.solver->get_n_setups(), 2);
  s.solver->solve();
  BOOST_CHECK_EQUAL(s.solver->get_n_setups(), 2);
  s.solver->clear_potential_boundaries();
  s.solver->solve();
  BOOST_CHECK_EQUAL(s.solver->get_n_setups(), 3);
  // no charge, grounded faces, nothing pinned: phi = 0
  BOOST_CHECK_SMALL(s.phi(3), 1e-12);
}

template <lbmpy::Arch A> void test_non_convergence() {
  Setup<A> s(Periodicity{true, true, false}, 1., 1e-14, 1);
  s.solver->reset_charge_field();
  s.add_uniform_charge(0.2);
  s.solver->solve();
  BOOST_CHECK_EQUAL(s.solver->get_n_iterations(), 1);
  BOOST_CHECK_GT(s.solver->get_residual(), 1e-14);
  auto const warning = s.solver->pop_solver_warning();
  BOOST_CHECK(warning.find("did not converge") != std::string::npos);
  BOOST_CHECK(s.solver->pop_solver_warning().empty());
}

template <lbmpy::Arch A> void test_shape_and_unsupported() {
  Setup<A> s(Periodicity{true, true, false}, 1.);
  // raster in global (x, y, z) row-major order, z fastest
  std::vector<int> raster(4 * 4 * 10, 0);
  for (std::size_t i = 0; i < raster.size(); ++i) {
    raster[i] = (i % 10u == 9u) ? 1 : 0; // top layer z = 9
  }
  s.solver->update_potential_boundary_from_shape(raster, {1.5});
  BOOST_CHECK(*s.solver->get_node_is_boundary(Vector3i{s.lc[0], s.lc[1], 9}));
  BOOST_CHECK_CLOSE(
      *s.solver->get_node_potential_at_boundary(Vector3i{s.lc[0], s.lc[1], 9}),
      1.5, 1e-12);
  BOOST_CHECK_THROW(
      s.solver->set_node_potential(Vector3i{s.lc[0], s.lc[1], 0}, 1.),
      std::runtime_error);
  BOOST_CHECK_THROW(s.solver->set_slice_potential(Vector3i{0, 0, 0},
                                                  Vector3i{1, 1, 1}, {1.}),
                    std::runtime_error);
  s.solver->set_permittivity(4.);
  BOOST_CHECK_CLOSE(s.solver->get_permittivity(), 4., 1e-12);
  BOOST_CHECK_CLOSE(
      *s.solver->get_node_permittivity(Vector3i{s.lc[0], s.lc[1], 5}), 4.,
      1e-12);
}

/** Plate capacitor along the x axis, which is split across ranks. */
template <lbmpy::Arch A> void test_plate_capacitor_across_ranks() {
  Setup<A> s(Periodicity{false, true, true}, 0.5, 1e-12, 500,
             Vector3i{10, 4, 4});
  auto const nx = s.grid[0];
  if (s.lc[0] == 0) {
    auto const dims = s.uc - s.lc;
    std::vector<std::optional<double>> values(
        static_cast<std::size_t>(dims[1] * dims[2]), 1.);
    s.solver->set_slice_potential_boundary(Vector3i{0, s.lc[1], s.lc[2]},
                                           Vector3i{1, s.uc[1], s.uc[2]},
                                           values);
  }
  s.solver->reset_charge_field();
  s.solver->solve();
  BOOST_CHECK(s.solver->pop_solver_warning().empty());
  auto const check_ghosts = [&]() {
    if (s.lc[0] == 0) {
      BOOST_CHECK_SMALL(s.phi_at(Vector3i{-1, s.lc[1], s.lc[2]}) +
                            s.phi_at(Vector3i{0, s.lc[1], s.lc[2]}),
                        1e-9);
    }
    if (s.uc[0] == nx) {
      BOOST_CHECK_SMALL(s.phi_at(Vector3i{nx, s.lc[1], s.lc[2]}) +
                            s.phi_at(Vector3i{nx - 1, s.lc[1], s.lc[2]}),
                        1e-9);
    }
  };
  for (int x = s.lc[0]; x < s.uc[0]; ++x) {
    for (int y = s.lc[1]; y < s.uc[1]; ++y) {
      for (int z = s.lc[2]; z < s.uc[2]; ++z) {
        auto const ref = 1. - static_cast<double>(x) / (nx - 0.5);
        BOOST_CHECK_SMALL(s.phi_at(Vector3i{x, y, z}) - ref, 1e-9);
      }
    }
  }
  check_ghosts();
  s.solver->ghost_communication();
  check_ghosts();
}

/** Fully periodic, no pinned cells: the singular case. */
template <lbmpy::Arch A> void test_uniform_charge_periodic() {
  int constexpr max_iterations = 500;
  Setup<A> s(Periodicity{true, true, true}, 1., 1e-12, max_iterations);
  s.solver->reset_charge_field();
  s.add_uniform_charge(0.2);
  for (int i = 0; i < 2; ++i) {
    s.solver->solve();
    BOOST_CHECK(s.solver->pop_solver_warning().empty());
    BOOST_CHECK_LT(s.solver->get_n_iterations(), max_iterations);
    for (int x = s.lc[0]; x < s.uc[0]; ++x) {
      for (int y = s.lc[1]; y < s.uc[1]; ++y) {
        for (int z = s.lc[2]; z < s.uc[2]; ++z) {
          BOOST_CHECK_SMALL(s.phi_at(Vector3i{x, y, z}), 1e-10);
        }
      }
    }
  }
  // the internal gauge cell is not a user-visible boundary
  if (s.owns(Vector3i{0, 0, 0})) {
    BOOST_CHECK(not *s.solver->get_node_is_boundary(Vector3i{0, 0, 0}));
    BOOST_CHECK(
        not s.solver->get_node_potential_at_boundary(Vector3i{0, 0, 0}));
  }
}

/**
 * Fully periodic, point charges (one on the gauge cell): every cell, the
 * gauge cell included, satisfies the neutralized discrete Poisson equation
 * and phi has zero mean.
 */
template <lbmpy::Arch A> void test_point_charges_periodic() {
  double constexpr eps = 1.5;
  Setup<A> s(Periodicity{true, true, true}, eps);
  auto species = SpeciesFactory<A>::make(s.lattice, 0., 0., 1., Vector3d{},
                                         0., false, false, false, false, 0u);
  std::vector<std::pair<Vector3i, double>> const charges{
      {Vector3i{0, 0, 0}, 1.},
      {Vector3i{2, 1, 3}, -0.5},
      {Vector3i{3, 3, 7}, 0.3}};
  double total = 0.;
  for (auto const &[node, q] : charges) {
    species->set_node_density(node, q);
    total += q;
  }
  auto const n_cells = static_cast<double>(Utils::product(s.grid));
  auto const rho_mean = total / n_cells;
  s.solver->reset_charge_field();
  s.solver->add_charge_to_field(species->get_density_id(), 1.);
  s.solver->solve();
  BOOST_CHECK(s.solver->pop_solver_warning().empty());
  double local_sum = 0.;
  for (int x = s.lc[0]; x < s.uc[0]; ++x) {
    for (int y = s.lc[1]; y < s.uc[1]; ++y) {
      for (int z = s.lc[2]; z < s.uc[2]; ++z) {
        auto const node = Vector3i{x, y, z};
        auto const phi_c = s.phi_at(node);
        local_sum += phi_c;
        double lhs = 0.;
        for (std::size_t d = 0; d < 3; ++d) {
          for (int dir : {-1, 1}) {
            auto nb = node;
            nb[d] += dir;
            lhs += eps * (phi_c - s.phi_at(nb));
          }
        }
        double rho = 0.;
        for (auto const &[pos, q] : charges) {
          if (pos == node) {
            rho = q;
          }
        }
        BOOST_CHECK_SMALL(lhs - (rho - rho_mean), 1e-9);
      }
    }
  }
  double global_sum = 0.;
  MPI_Allreduce(&local_sum, &global_sum, 1, MPI_DOUBLE, MPI_SUM,
                MPI_COMM_WORLD);
  BOOST_CHECK_SMALL(global_sum / n_cells, 1e-12);
}

/** Shape raster that is non-uniform in x and z (x is split across ranks). */
template <lbmpy::Arch A> void test_shape_across_ranks() {
  Setup<A> s(Periodicity{true, true, false}, 1.);
  auto const n = s.grid;
  std::vector<int> raster(static_cast<std::size_t>(n[0] * n[1] * n[2]), 0);
  for (int x = 0; x < n[0]; ++x) {
    for (int y = 0; y < n[1]; ++y) {
      for (int z = 0; z < n[2]; ++z) {
        if (x == 2 and z == 9) {
          raster[static_cast<std::size_t>(x * n[1] * n[2] + y * n[2] + z)] = 1;
        }
      }
    }
  }
  s.solver->update_potential_boundary_from_shape(raster, {1.5});
  for (int x = s.lc[0]; x < s.uc[0]; ++x) {
    for (int y = s.lc[1]; y < s.uc[1]; ++y) {
      for (int z = s.lc[2]; z < s.uc[2]; ++z) {
        auto const node = Vector3i{x, y, z};
        auto const expected = x == 2 and z == 9;
        BOOST_CHECK_EQUAL(*s.solver->get_node_is_boundary(node), expected);
      }
    }
  }
  if (s.owns(Vector3i{2, 1, 9})) {
    BOOST_CHECK(*s.solver->get_node_is_boundary(Vector3i{2, 1, 9}));
    BOOST_CHECK_CLOSE(
        *s.solver->get_node_potential_at_boundary(Vector3i{2, 1, 9}), 1.5,
        1e-12);
    BOOST_CHECK(not *s.solver->get_node_is_boundary(Vector3i{2, 1, 8}));
  }
  if (s.owns(Vector3i{1, 1, 9})) {
    BOOST_CHECK(not *s.solver->get_node_is_boundary(Vector3i{1, 1, 9}));
    BOOST_CHECK(
        not s.solver->get_node_potential_at_boundary(Vector3i{1, 1, 9}));
  }
}

/** Slice getters and setters on the rank-local part of a slice. */
template <lbmpy::Arch A> void test_slice_accessors() {
  Setup<A> s(Periodicity{true, true, false}, 1.);
  auto const dims = s.uc - s.lc;
  auto const n_layer = static_cast<std::size_t>(dims[0] * dims[1]);
  // slice z in [0, 2): row-major (x, y, z) order, z fastest
  auto const lower = Vector3i{s.lc[0], s.lc[1], 0};
  auto const upper = Vector3i{s.uc[0], s.uc[1], 2};
  auto const index = [&](int x, int y, int z) {
    return static_cast<std::size_t>(((x - s.lc[0]) * dims[1] + (y - s.lc[1])) *
                                        2 +
                                    z);
  };
  s.pin_bottom_layer(1.);
  std::vector<double> eps(2u * n_layer, 2.);
  eps[index(s.lc[0], s.lc[1], 1)] = 3.;
  s.solver->set_slice_permittivity(lower, upper, eps);
  {
    auto const is_boundary = s.solver->get_slice_is_boundary(lower, upper);
    auto const values =
        s.solver->get_slice_potential_at_boundary(lower, upper);
    auto const permittivity = s.solver->get_slice_permittivity(lower, upper);
    BOOST_REQUIRE_EQUAL(is_boundary.size(), 2u * n_layer);
    BOOST_REQUIRE_EQUAL(values.size(), 2u * n_layer);
    BOOST_REQUIRE_EQUAL(permittivity.size(), 2u * n_layer);
    for (int x = s.lc[0]; x < s.uc[0]; ++x) {
      for (int y = s.lc[1]; y < s.uc[1]; ++y) {
        BOOST_CHECK(is_boundary[index(x, y, 0)]);
        BOOST_CHECK(not is_boundary[index(x, y, 1)]);
        BOOST_REQUIRE(values[index(x, y, 0)]);
        BOOST_CHECK_CLOSE(*values[index(x, y, 0)], 1., 1e-12);
        BOOST_CHECK(not values[index(x, y, 1)]);
        BOOST_CHECK_CLOSE(permittivity[index(x, y, 0)], 2., 1e-12);
        auto const eps_ref = (x == s.lc[0] and y == s.lc[1]) ? 3. : 2.;
        BOOST_CHECK_CLOSE(permittivity[index(x, y, 1)], eps_ref, 1e-12);
      }
    }
  }
  // unpin a single node
  auto const first = Vector3i{s.lc[0], s.lc[1], 0};
  BOOST_CHECK(s.solver->remove_node_from_potential_boundary(first));
  BOOST_CHECK(not *s.solver->get_node_is_boundary(first));
  BOOST_CHECK(not s.solver->get_node_potential_at_boundary(first));
  // std::nullopt entries unpin, values pin
  std::vector<std::optional<double>> slice_values(2u * n_layer, std::nullopt);
  slice_values[index(s.lc[0], s.lc[1], 1)] = 4.;
  s.solver->set_slice_potential_boundary(lower, upper, slice_values);
  {
    auto const is_boundary = s.solver->get_slice_is_boundary(lower, upper);
    auto const values =
        s.solver->get_slice_potential_at_boundary(lower, upper);
    for (int x = s.lc[0]; x < s.uc[0]; ++x) {
      for (int y = s.lc[1]; y < s.uc[1]; ++y) {
        BOOST_CHECK(not is_boundary[index(x, y, 0)]);
        BOOST_CHECK(not values[index(x, y, 0)]);
        auto const pinned = x == s.lc[0] and y == s.lc[1];
        BOOST_CHECK_EQUAL(is_boundary[index(x, y, 1)], pinned);
        BOOST_CHECK_EQUAL(values[index(x, y, 1)].has_value(), pinned);
      }
    }
    BOOST_CHECK_CLOSE(*values[index(s.lc[0], s.lc[1], 1)], 4., 1e-12);
  }
  // the solver sees the new boundary: phi = 4 at the pinned node
  s.solver->reset_charge_field();
  s.solver->solve();
  BOOST_CHECK(s.solver->pop_solver_warning().empty());
  BOOST_CHECK_CLOSE(s.phi_at(Vector3i{s.lc[0], s.lc[1], 1}), 4., 1e-9);
}

int main(int argc, char **argv) { // NOLINT(bugprone-exception-escape)
  int n_nodes;
  MPI_Init(&argc, &argv);
  MPI_Comm_size(MPI_COMM_WORLD, &n_nodes);
  MPI_Dims_create(n_nodes, 3, mpi_shape.data());
  walberla::mpi_init();
  auto const res = boost::unit_test::unit_test_main(init_unit_test, argc, argv);
  MPI_Finalize();
  return res;
}
