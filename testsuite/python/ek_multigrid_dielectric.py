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
import unittest as ut
import unittest_decorators as utx
import numpy as np

import espressomd
import espressomd.electrokinetics

PB = espressomd.electrokinetics.PotentialBoundary


class DielectricSlabs:
    BOX_L = [8., 8., 12.]
    TAU = 0.1
    system = espressomd.System(box_l=BOX_L)
    system.time_step = TAU
    system.cell_system.skin = 0.4

    def tearDown(self):
        self.system.ekcontainer = None
        gc.collect()

    def test_capacitors_in_series(self):
        eps1, eps2, voltage = 1., 4., 2.
        lattice = espressomd.electrokinetics.Lattice(
            n_ghost_layers=1, agrid=1.)
        solver = espressomd.electrokinetics.EKMultigrid(
            lattice=lattice, permittivity=eps1, tau=self.TAU,
            periodicity=(True, True, False), tolerance=1e-12,
            max_iterations=500, **self.lattice_params)
        self.system.ekcontainer = espressomd.electrokinetics.EKContainer(
            tau=self.TAU, solver=solver)
        # lateral size 8: PFMG stalls for 4x4xN, N>=12 (see solver notes)
        # the EK container only runs the Poisson solver if it has a species
        species = espressomd.electrokinetics.EKSpecies(
            lattice=lattice, density=0., kT=1., valency=1., diffusion=0.,
            friction_coupling=False, advection=False,
            ext_efield=[0., 0., 0.], tau=self.TAU, **self.lattice_params)
        self.system.ekcontainer.add(species)
        nz = 12
        solver[:, :, nz // 2:].permittivity = np.full((8, 8, nz // 2), eps2)
        solver[:, :, 0].potential_boundary = np.full((8, 8, 1), PB(voltage))
        solver[:, :, nz - 1].potential_boundary = np.full((8, 8, 1), PB(0.))
        self.system.integrator.run(1)
        phi = np.copy(solver[:, :, :].potential)

        eps = np.where(np.arange(nz) < nz // 2, eps1, eps2)
        eps_face = 2. * eps[:-1] * eps[1:] / (eps[:-1] + eps[1:])
        resistance = np.cumsum(np.concatenate(([0.], 1. / eps_face)))
        expected = voltage * (1. - resistance / resistance[-1])
        for i in range(8):
            for j in range(8):
                np.testing.assert_allclose(phi[i, j, :], expected, rtol=0.,
                                           atol=self.atol)
        # field ratio inside the slabs: E1 / E2 = eps2 / eps1
        e1 = phi[0, 0, 1] - phi[0, 0, 2]
        e2 = phi[0, 0, nz - 3] - phi[0, 0, nz - 2]
        self.assertAlmostEqual(e1 / e2, eps2 / eps1, delta=1e3 * self.atol)


@utx.skipIfMissingFeatures(["WALBERLA_HYPRE"])
class CPU(DielectricSlabs, ut.TestCase):
    lattice_params = {"single_precision": False, "gpu": False}
    atol = 1e-8


@utx.skipIfMissingFeatures(["WALBERLA_HYPRE"])
class CPUSinglePrecision(DielectricSlabs, ut.TestCase):
    lattice_params = {"single_precision": True, "gpu": False}
    atol = 2e-6


@utx.skipIfMissingGPU()
@utx.skipIfMissingFeatures(["WALBERLA_HYPRE", "CUDA"])
class GPU(DielectricSlabs, ut.TestCase):
    lattice_params = {"single_precision": False, "gpu": True}
    atol = 1e-8


@utx.skipIfMissingGPU()
@utx.skipIfMissingFeatures(["WALBERLA_HYPRE", "CUDA"])
class GPUSinglePrecision(DielectricSlabs, ut.TestCase):
    lattice_params = {"single_precision": True, "gpu": True}
    atol = 2e-6


if __name__ == "__main__":
    ut.main()
