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
#

import gc
import itertools
import unittest as ut
import unittest_decorators as utx
import numpy as np

import espressomd
import espressomd.electrokinetics

PB = espressomd.electrokinetics.PotentialBoundary


def reference_potential(eps, rho, periodicity, pinned):
    """Dense solve of -div(eps grad phi) = rho with the solver's 7-point
    finite-volume discretization; non-periodic box faces are grounded."""
    shape = eps.shape
    n = eps.size
    A = np.zeros((n, n))
    b = np.zeros(n)
    for c in itertools.product(*map(range, shape)):
        i = np.ravel_multi_index(c, shape)
        if c in pinned:
            A[i, i] = 1.
            b[i] = pinned[c]
            continue
        b[i] = rho[c]
        for axis in range(3):
            for step in (-1, 1):
                nb = list(c)
                nb[axis] += step
                if not 0 <= nb[axis] < shape[axis]:
                    if not periodicity[axis]:
                        A[i, i] += 2. * eps[c]
                        continue
                    nb[axis] %= shape[axis]
                nb = tuple(nb)
                eps_f = 2. * eps[c] * eps[nb] / (eps[c] + eps[nb])
                A[i, i] += eps_f
                if nb in pinned:
                    b[i] += eps_f * pinned[nb]
                else:
                    A[i, np.ravel_multi_index(nb, shape)] -= eps_f
    return np.linalg.solve(A, b).reshape(shape)


class MultigridBoundaries:
    BOX_L = [6., 6., 8.]
    TAU = 0.1
    system = espressomd.System(box_l=BOX_L)
    system.time_step = TAU
    system.cell_system.skin = 0.4

    def tearDown(self):
        self.system.ekcontainer = None
        gc.collect()

    def setup_solver(self, periodicity, permittivity=1.):
        self.lattice = espressomd.electrokinetics.Lattice(
            n_ghost_layers=1, agrid=1.)
        self.solver = espressomd.electrokinetics.EKMultigrid(
            lattice=self.lattice, permittivity=permittivity, tau=self.TAU,
            periodicity=periodicity, tolerance=1e-12, max_iterations=500,
            **self.lattice_params)
        self.species = espressomd.electrokinetics.EKSpecies(
            lattice=self.lattice, density=0., kT=1., valency=1.,
            diffusion=0., friction_coupling=False, advection=False,
            ext_efield=[0., 0., 0.], tau=self.TAU, **self.lattice_params)
        self.system.ekcontainer = espressomd.electrokinetics.EKContainer(
            tau=self.TAU, solver=self.solver)
        self.system.ekcontainer.add(self.species)

    def potential(self):
        self.system.integrator.run(1)
        return np.copy(self.solver[:, :, :].potential)

    def test_plate_capacitor(self):
        self.setup_solver(periodicity=(True, True, False))
        self.solver[:, :, 0].potential_boundary = np.full((6, 6, 1), PB(1.))
        phi = self.potential()
        z = np.arange(8)
        expected = 1. - z / 7.5
        for i, j in itertools.product(range(6), range(6)):
            np.testing.assert_allclose(phi[i, j, :], expected, rtol=0.,
                                       atol=self.atol)

    def test_charge_slab_between_grounded_faces(self):
        self.setup_solver(periodicity=(True, True, False), permittivity=0.8)
        density = np.zeros((6, 6, 8))
        density[:, :, 2:5] = 0.3
        self.species[:, :, :].density = density
        phi = self.potential()
        ref = reference_potential(np.full((6, 6, 8), 0.8), density,
                                  (True, True, False), {})
        np.testing.assert_allclose(phi, ref, rtol=0.,
                                   atol=self.atol * np.max(np.abs(ref)))

    def test_mixed_boundaries_and_permittivity(self):
        rng = np.random.default_rng(7)
        self.setup_solver(periodicity=(False, True, False))
        eps = 1. + 2. * rng.random((6, 6, 8))
        density = rng.random((6, 6, 8))
        self.solver[:, :, :].permittivity = eps
        self.species[:, :, :].density = density
        pinned = {(1, 2, 3): 0.5, (4, 4, 6): -0.25, (0, 0, 0): 1.}
        for node, value in pinned.items():
            self.solver[node].potential_boundary = PB(value)
        phi = self.potential()
        ref = reference_potential(eps, density, (False, True, False), pinned)
        np.testing.assert_allclose(phi, ref, rtol=0.,
                                   atol=self.atol * np.max(np.abs(ref)))
        for node, value in pinned.items():
            self.assertAlmostEqual(phi[node], value, delta=self.atol)

    def test_boundary_value_change_is_cheap(self):
        self.setup_solver(periodicity=(True, True, False))
        layer = self.solver[:, :, 0]
        layer.potential_boundary = np.full((6, 6, 1), PB(1.))
        phi1 = self.potential()
        layer.potential_boundary = np.full((6, 6, 1), PB(3.))
        phi3 = self.potential()
        np.testing.assert_allclose(phi3, 3. * phi1, rtol=0.,
                                   atol=3. * self.atol)


@utx.skipIfMissingFeatures(["WALBERLA_HYPRE"])
class CPU(MultigridBoundaries, ut.TestCase):
    lattice_params = {"single_precision": False, "gpu": False}
    atol = 1e-8


@utx.skipIfMissingFeatures(["WALBERLA_HYPRE"])
class CPUSinglePrecision(MultigridBoundaries, ut.TestCase):
    lattice_params = {"single_precision": True, "gpu": False}
    atol = 2e-5


@utx.skipIfMissingGPU()
@utx.skipIfMissingFeatures(["WALBERLA_HYPRE", "CUDA"])
class GPU(MultigridBoundaries, ut.TestCase):
    lattice_params = {"single_precision": False, "gpu": True}
    atol = 1e-8


@utx.skipIfMissingGPU()
@utx.skipIfMissingFeatures(["WALBERLA_HYPRE", "CUDA"])
class GPUSinglePrecision(MultigridBoundaries, ut.TestCase):
    lattice_params = {"single_precision": True, "gpu": True}
    atol = 2e-5


if __name__ == "__main__":
    ut.main()
