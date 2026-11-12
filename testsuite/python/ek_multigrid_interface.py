#
# Copyright (C) 2026 The ESPResSo project
#
# This file is part of ESPResSo.
#
# ESPResSo is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# ESPResSo is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.

import gc
import pickle
import unittest as ut
import unittest_decorators as utx
import numpy as np

import espressomd
import espressomd.electrokinetics
import espressomd.shapes


@utx.skipIfMissingFeatures(["WALBERLA_HYPRE"])
class EKMultigridInterface(ut.TestCase):
    system = espressomd.System(box_l=[6., 6., 8.])
    system.time_step = 0.1
    system.cell_system.skin = 0.4
    tau = 0.1

    def setUp(self):
        self.lattice = espressomd.electrokinetics.Lattice(
            agrid=1., n_ghost_layers=1)

    def tearDown(self):
        self.system.ekcontainer = None
        # release solvers promptly: hypre allows one backend per process
        gc.collect()

    def make_solver(self, **kwargs):
        params = {"lattice": self.lattice, "tau": self.tau,
                  "permittivity": 0.5}
        params.update(kwargs)
        return espressomd.electrokinetics.EKMultigrid(**params)

    def test_parameters(self):
        solver = self.make_solver(periodicity=(True, False, True),
                                  tolerance=1e-6, max_iterations=50)
        np.testing.assert_array_equal(solver.periodicity, [True, False, True])
        self.assertAlmostEqual(solver.permittivity, 0.5, delta=1e-12)
        self.assertAlmostEqual(solver.tolerance, 1e-6, delta=1e-18)
        self.assertEqual(solver.max_iterations, 50)
        self.assertEqual(solver.n_iterations, 0)
        self.assertAlmostEqual(solver.tau, self.tau, delta=1e-12)
        self.assertFalse(solver.gpu)
        self.assertFalse(solver.single_precision)
        np.testing.assert_array_equal(solver.shape, [6, 6, 8])
        solver.tolerance = 1e-9
        self.assertAlmostEqual(solver.tolerance, 1e-9, delta=1e-20)
        solver.max_iterations = 10
        self.assertEqual(solver.max_iterations, 10)
        solver.permittivity = 2.
        self.assertAlmostEqual(solver.permittivity, 2., delta=1e-12)
        default = self.make_solver()
        np.testing.assert_array_equal(default.periodicity, [True, True, True])
        self.assertAlmostEqual(default.tolerance, 1e-8, delta=1e-20)
        self.assertEqual(default.max_iterations, 200)
        for key in ("periodicity", "n_iterations", "residual", "gpu"):
            with self.assertRaisesRegex(RuntimeError, f"(Parameter|Property) '{key}' is read-only"):
                setattr(solver, key, getattr(solver, key))

    def test_invalid_parameters(self):
        with self.assertRaisesRegex(ValueError, "Parameter 'permittivity' must be > 0"):
            self.make_solver(permittivity=0.)
        with self.assertRaisesRegex(ValueError, "Parameter 'tolerance' must be > 0"):
            self.make_solver(tolerance=0.)
        with self.assertRaisesRegex(ValueError, "Parameter 'max_iterations' must be >= 1"):
            self.make_solver(max_iterations=0)
        solver = self.make_solver()
        with self.assertRaisesRegex(ValueError, "Parameter 'tolerance' must be > 0"):
            solver.tolerance = -1.
        with self.assertRaisesRegex(ValueError, "Parameter 'max_iterations' must be >= 1"):
            solver.max_iterations = 0
        with self.assertRaisesRegex(ValueError, "Parameter 'permittivity' must be > 0"):
            solver.permittivity = -2.

    def test_checkpointing_unsupported(self):
        solver = self.make_solver()
        with self.assertRaisesRegex(NotImplementedError, "Cannot serialize EKMultigrid"):
            pickle.dumps(solver)

    def test_precision_mismatch(self):
        solver = self.make_solver(single_precision=True)
        species = espressomd.electrokinetics.EKSpecies(
            lattice=self.lattice, density=0., kT=1., valency=1.,
            diffusion=0.1, advection=False, friction_coupling=False,
            ext_efield=[0., 0., 0.], tau=self.tau, single_precision=False)
        self.system.ekcontainer = espressomd.electrokinetics.EKContainer(
            tau=self.tau, solver=solver)
        with self.assertRaisesRegex(RuntimeError, "Cannot mix single and double precision kernels"):
            self.system.ekcontainer.add(species)

    def test_non_convergence(self):
        solver = self.make_solver(max_iterations=1, tolerance=1e-14,
                                  periodicity=(True, True, False))
        species = espressomd.electrokinetics.EKSpecies(
            lattice=self.lattice, density=0.2, kT=1., valency=1.,
            diffusion=0., advection=False, friction_coupling=False,
            ext_efield=[0., 0., 0.], tau=self.tau)
        self.system.ekcontainer = espressomd.electrokinetics.EKContainer(
            tau=self.tau, solver=solver)
        self.system.ekcontainer.add(species)
        self.system.integrator.run(1)
        self.assertEqual(solver.n_iterations, 1)
        self.assertGreater(solver.residual, 1e-14)

    def test_node_access(self):
        solver = self.make_solver()
        node = solver[1, 2, 3]
        self.assertIsNone(node.potential_boundary)
        self.assertFalse(node.is_boundary)
        node.potential_boundary = espressomd.electrokinetics.PotentialBoundary(0.25)
        self.assertTrue(node.is_boundary)
        self.assertAlmostEqual(node.potential_boundary.potential, 0.25, delta=1e-12)
        node.potential_boundary = None
        self.assertFalse(node.is_boundary)
        with self.assertRaisesRegex(TypeError, "must be an instance of PotentialBoundary or None"):
            node.potential_boundary = 1.
        with self.assertRaisesRegex(RuntimeError, "Property 'is_boundary' is read-only"):
            node.is_boundary = True
        node.permittivity = 1.5
        self.assertAlmostEqual(node.permittivity, 1.5, delta=1e-12)
        self.assertAlmostEqual(solver[1, 2, 4].permittivity, 0.5, delta=1e-12)
        with self.assertRaisesRegex(ValueError, "Parameter 'permittivity' must be > 0"):
            node.permittivity = -1.
        with self.assertRaisesRegex(RuntimeError, "Setting potential is not supported by EKMultigrid"):
            node.potential = 1.

    def test_slice_access(self):
        solver = self.make_solver()
        layer = solver[:, :, 0:1]
        layer.permittivity = 3.
        np.testing.assert_allclose(np.copy(layer.permittivity), 3., atol=1e-12)
        np.testing.assert_allclose(
            np.copy(solver[:, :, 1].permittivity), 0.5, atol=1e-12)
        with self.assertRaisesRegex(ValueError, "Parameter 'permittivity' must be > 0"):
            layer.permittivity = np.zeros((6, 6, 1))
        with self.assertRaisesRegex(ValueError, "Parameter 'permittivity' must be > 0"):
            layer.permittivity = np.full((6, 6, 1), np.nan)
        boundaries = np.full((6, 6, 1), None, dtype=object)
        for i in range(6):
            boundaries[i, 0, 0] = espressomd.electrokinetics.PotentialBoundary(float(i))
        layer.potential_boundary = boundaries
        is_boundary = np.copy(layer.is_boundary)
        self.assertTrue(np.all(is_boundary[:, 0, 0]))
        self.assertFalse(np.any(is_boundary[:, 1:, 0]))
        values = layer.potential_boundary
        for i in range(6):
            self.assertAlmostEqual(values[i, 0, 0].potential, float(i), delta=1e-12)
        self.assertIsNone(values[0, 1, 0])
        with self.assertRaisesRegex(TypeError, "array_like of PotentialBoundary or None"):
            layer.potential_boundary = np.full((6, 6, 1), 1.)
        with self.assertRaisesRegex(RuntimeError, "Setting potential is not supported by EKMultigrid"):
            layer.potential = np.zeros((6, 6, 1))
        solver.clear_boundaries()
        self.assertFalse(np.any(np.copy(solver[:, :, :].is_boundary)))

    def test_boundary_from_shape(self):
        solver = self.make_solver()
        wall = espressomd.shapes.Wall(normal=[0., 0., 1.], dist=1.)
        solver.add_boundary_from_shape(
            wall, espressomd.electrokinetics.PotentialBoundary(2.))
        self.assertTrue(np.all(np.copy(solver[:, :, 0].is_boundary)))
        self.assertFalse(np.any(np.copy(solver[:, :, 3].is_boundary)))
        self.assertAlmostEqual(
            solver[2, 2, 0].potential_boundary.potential, 2., delta=1e-12)
        with self.assertRaisesRegex(TypeError, "must be an instance of PotentialBoundary"):
            solver.add_boundary_from_shape(wall, 2.)

    @utx.skipIfMissingFeatures(["WALBERLA_FFT"])
    def test_fft_rejects_local_properties(self):
        solver = espressomd.electrokinetics.EKFFT(
            lattice=self.lattice, tau=self.tau, permittivity=0.5)
        with self.assertRaisesRegex(RuntimeError, "Local permittivity is not supported by this Poisson solver"):
            solver[0, 0, 0].permittivity
        with self.assertRaisesRegex(RuntimeError, "Fixed-potential boundary access is not supported by this Poisson solver"):
            solver[0, 0, 0].potential_boundary = espressomd.electrokinetics.PotentialBoundary(1.)


@utx.skipIfMissingGPU()
@utx.skipIfMissingFeatures(["WALBERLA_HYPRE", "CUDA"])
class EKMultigridInterfaceGPU(ut.TestCase):
    system = EKMultigridInterface.system

    def tearDown(self):
        self.system.ekcontainer = None
        gc.collect()

    def test_cannot_mix_backends(self):
        lattice = espressomd.electrokinetics.Lattice(agrid=1., n_ghost_layers=1)
        cpu = espressomd.electrokinetics.EKMultigrid(
            lattice=lattice, tau=0.1, permittivity=1.)
        with self.assertRaisesRegex(RuntimeError, "Cannot mix CPU and GPU hypre-based Poisson solvers"):
            espressomd.electrokinetics.EKMultigrid(
                lattice=lattice, tau=0.1, permittivity=1., gpu=True)
        del cpu
        gc.collect()
        gpu = espressomd.electrokinetics.EKMultigrid(
            lattice=lattice, tau=0.1, permittivity=1., gpu=True)
        self.assertTrue(gpu.gpu)
        self.assertTrue(gpu.single_precision)


if __name__ == "__main__":
    ut.main()
