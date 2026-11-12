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

#include "PoissonSolverMultigrid_test.impl.hpp"

BOOST_AUTO_TEST_SUITE(suite_gpu, *boost::unit_test::precondition(has_gpu))
BOOST_AUTO_TEST_CASE(plate_capacitor) {
  test_plate_capacitor<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(dielectric_with_charge) {
  test_dielectric_with_charge<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(dirty_flags) { test_dirty_flags<lbmpy::Arch::GPU>(); }
BOOST_AUTO_TEST_CASE(non_convergence) {
  test_non_convergence<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(shape_and_unsupported) {
  test_shape_and_unsupported<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(plate_capacitor_across_ranks) {
  test_plate_capacitor_across_ranks<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(uniform_charge_periodic) {
  test_uniform_charge_periodic<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(point_charges_periodic) {
  test_point_charges_periodic<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(shape_across_ranks) {
  test_shape_across_ranks<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(slice_accessors) {
  test_slice_accessors<lbmpy::Arch::GPU>();
}
BOOST_AUTO_TEST_CASE(cannot_mix_backends) {
  auto lattice = std::make_shared<LatticeWalberla>(Vector3i{4, 4, 10},
                                                   mpi_shape, mpi_shape, 1u);
  [[maybe_unused]] auto gpu = walberla::new_ek_poisson_multigrid_cuda(
      lattice, 1., Periodicity{true, true, true}, 1e-8, 10, false);
  BOOST_CHECK_THROW(
      walberla::new_ek_poisson_multigrid(
          lattice, 1., Periodicity{true, true, true}, 1e-8, 10, false),
      std::runtime_error);
}
BOOST_AUTO_TEST_SUITE_END()
