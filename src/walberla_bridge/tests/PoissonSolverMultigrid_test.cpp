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

BOOST_AUTO_TEST_SUITE(suite_cpu)
BOOST_AUTO_TEST_CASE(plate_capacitor) {
  test_plate_capacitor<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_CASE(dielectric_with_charge) {
  test_dielectric_with_charge<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_CASE(dirty_flags) { test_dirty_flags<lbmpy::Arch::CPU>(); }
BOOST_AUTO_TEST_CASE(non_convergence) {
  test_non_convergence<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_CASE(shape_and_unsupported) {
  test_shape_and_unsupported<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_CASE(plate_capacitor_across_ranks) {
  test_plate_capacitor_across_ranks<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_CASE(uniform_charge_periodic) {
  test_uniform_charge_periodic<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_CASE(point_charges_periodic) {
  test_point_charges_periodic<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_CASE(shape_across_ranks) {
  test_shape_across_ranks<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_CASE(slice_accessors) {
  test_slice_accessors<lbmpy::Arch::CPU>();
}
BOOST_AUTO_TEST_SUITE_END()
