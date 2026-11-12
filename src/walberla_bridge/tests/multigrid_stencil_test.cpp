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

#define BOOST_TEST_MODULE "multigrid stencil assembly"
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "../src/electrokinetics/multigrid/StencilAssembly.hpp"

#include <utils/Vector.hpp>

using namespace walberla::multigrid;

namespace {
Utils::Vector3i const dims{3, 3, 3};
auto const one = [](int, int, int) { return 1.; };
auto const never = [](int, int, int) { return false; };
auto const zero = [](int, int, int) { return 0.; };

double entry(AssembledSystem const &s, int x, int y, int z, int e) {
  return s.matrix[stencil_size * linear_index(x, y, z, dims) +
                  static_cast<std::size_t>(e)];
}
} // namespace

BOOST_AUTO_TEST_CASE(uniform_periodic) {
  auto const s = assemble(dims, {0, 0, 0}, dims, {true, true, true}, one,
                          never, zero);
  BOOST_CHECK(not s.has_pinned_cells);
  for (int z = 0; z < 3; ++z) {
    for (int y = 0; y < 3; ++y) {
      for (int x = 0; x < 3; ++x) {
        BOOST_CHECK_CLOSE(entry(s, x, y, z, 0), 6., 1e-12);
        for (int e = 1; e < stencil_size; ++e) {
          BOOST_CHECK_CLOSE(entry(s, x, y, z, e), -1., 1e-12);
        }
        auto const i = linear_index(x, y, z, dims);
        BOOST_CHECK_EQUAL(s.boundary_rhs[i], 0.);
        BOOST_CHECK_EQUAL(s.rho_weight[i], 1.);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(grounded_faces) {
  auto const s = assemble(dims, {0, 0, 0}, dims, {true, true, false}, one,
                          never, zero);
  // bottom layer: the -z face is grounded half a cell away -> 2 * eps
  BOOST_CHECK_CLOSE(entry(s, 1, 1, 0, 0), 7., 1e-12);
  BOOST_CHECK_EQUAL(entry(s, 1, 1, 0, 5), 0.);
  BOOST_CHECK_CLOSE(entry(s, 1, 1, 0, 6), -1., 1e-12);
  // middle layer is unaffected
  BOOST_CHECK_CLOSE(entry(s, 1, 1, 1, 0), 6., 1e-12);
  // top layer: the +z face is grounded
  BOOST_CHECK_CLOSE(entry(s, 1, 1, 2, 0), 7., 1e-12);
  BOOST_CHECK_EQUAL(entry(s, 1, 1, 2, 6), 0.);
}

BOOST_AUTO_TEST_CASE(harmonic_mean_permittivity) {
  auto const eps = [](int x, int, int) { return x == 2 ? 3. : 1.; };
  auto const s = assemble(dims, {0, 0, 0}, dims, {false, true, true}, eps,
                          never, zero);
  // cell x=1: +x face between eps 1 and eps 3 -> 2*1*3/(1+3) = 1.5
  BOOST_CHECK_CLOSE(entry(s, 1, 1, 1, 2), -1.5, 1e-12);
  BOOST_CHECK_CLOSE(entry(s, 1, 1, 1, 1), -1., 1e-12);
  BOOST_CHECK_CLOSE(entry(s, 1, 1, 1, 0), 1.5 + 1. + 4., 1e-12);
  // cell x=2: 1.5 (to x=1) + 2*3 (grounded +x face) + 4*3 (y and z faces)
  BOOST_CHECK_CLOSE(entry(s, 2, 1, 1, 0), 19.5, 1e-12);
  BOOST_CHECK_EQUAL(entry(s, 2, 1, 1, 2), 0.);
}

BOOST_AUTO_TEST_CASE(pinned_cells) {
  auto const pinned = [](int x, int y, int z) {
    return x == 1 and y == 1 and z == 1;
  };
  auto const value = [](int, int, int) { return 2.; };
  auto const s = assemble(dims, {0, 0, 0}, dims, {true, true, true}, one,
                          pinned, value);
  BOOST_CHECK(s.has_pinned_cells);
  auto const center = linear_index(1, 1, 1, dims);
  BOOST_CHECK_EQUAL(entry(s, 1, 1, 1, 0), 1.);
  for (int e = 1; e < stencil_size; ++e) {
    BOOST_CHECK_EQUAL(entry(s, 1, 1, 1, e), 0.);
  }
  BOOST_CHECK_EQUAL(s.boundary_rhs[center], 2.);
  BOOST_CHECK_EQUAL(s.rho_weight[center], 0.);
  // free neighbor: coupling moved to the right-hand side (symmetric matrix)
  auto const left = linear_index(0, 1, 1, dims);
  BOOST_CHECK_EQUAL(entry(s, 0, 1, 1, 2), 0.);
  BOOST_CHECK_CLOSE(entry(s, 0, 1, 1, 0), 6., 1e-12);
  BOOST_CHECK_CLOSE(s.boundary_rhs[left], 2., 1e-12);
  BOOST_CHECK_EQUAL(s.rho_weight[left], 1.);
}

BOOST_AUTO_TEST_CASE(global_offset) {
  // local box covers global x in [3, 6) of a 6x3x3 grid, x non-periodic
  auto const s = assemble(dims, {3, 0, 0}, {6, 3, 3}, {false, true, true},
                          one, never, zero);
  // -x neighbor of local x=0 lives on another rank: regular coupling
  BOOST_CHECK_CLOSE(entry(s, 0, 1, 1, 1), -1., 1e-12);
  BOOST_CHECK_CLOSE(entry(s, 0, 1, 1, 0), 6., 1e-12);
  // local x=2 is global x=5: upper face is grounded
  BOOST_CHECK_CLOSE(entry(s, 2, 1, 1, 0), 7., 1e-12);
  BOOST_CHECK_EQUAL(entry(s, 2, 1, 1, 2), 0.);
}
