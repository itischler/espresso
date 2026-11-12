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


class MultigridVsFFT:
    """With uniform permittivity on a periodic box, both solvers invert the
    same 7-point operator, so they agree to the solver tolerance."""
    BOX_L = [6., 8., 10.]
    TAU = 0.1
    system = espressomd.System(box_l=BOX_L)
    system.time_step = TAU
    system.cell_system.skin = 0.4

    def tearDown(self):
        self.system.ekcontainer = None
        gc.collect()

    def compute_potential(self, solver_class, density, **solver_kwargs):
        lattice = espressomd.electrokinetics.Lattice(
            n_ghost_layers=1, agrid=1.)
        species = espressomd.electrokinetics.EKSpecies(
            lattice=lattice, density=0., kT=1., valency=1., diffusion=0.,
            friction_coupling=False, advection=False,
            ext_efield=[0., 0., 0.], tau=self.TAU, **self.lattice_params)
        solver = solver_class(lattice=lattice, permittivity=0.7,
                              tau=self.TAU, **self.lattice_params,
                              **solver_kwargs)
        self.system.ekcontainer = espressomd.electrokinetics.EKContainer(
            tau=self.TAU, solver=solver)
        self.system.ekcontainer.add(species)
        species[:, :, :].density = density
        self.system.integrator.run(1)
        potential = np.copy(solver[:, :, :].potential)
        self.system.ekcontainer = None
        del solver, species
        gc.collect()
        return potential - np.mean(potential)

    def test_random_charge(self):
        rng = np.random.default_rng(42)
        density = rng.random((6, 8, 10))
        phi_fft = self.compute_potential(
            espressomd.electrokinetics.EKFFT, density)
        phi_mg = self.compute_potential(
            espressomd.electrokinetics.EKMultigrid, density,
            tolerance=1e-12, max_iterations=500)
        scale = np.max(np.abs(phi_fft))
        np.testing.assert_allclose(phi_mg, phi_fft, rtol=0.,
                                   atol=self.rel_tol * scale)


@utx.skipIfMissingFeatures(["WALBERLA_FFT", "WALBERLA_HYPRE"])
class CPU(MultigridVsFFT, ut.TestCase):
    lattice_params = {"single_precision": False, "gpu": False}
    rel_tol = 1e-8


@utx.skipIfMissingFeatures(["WALBERLA_FFT", "WALBERLA_HYPRE"])
class CPUSinglePrecision(MultigridVsFFT, ut.TestCase):
    lattice_params = {"single_precision": True, "gpu": False}
    rel_tol = 1e-4


@utx.skipIfMissingGPU()
@utx.skipIfMissingFeatures(["WALBERLA_FFT", "WALBERLA_HYPRE", "CUDA"])
class GPU(MultigridVsFFT, ut.TestCase):
    lattice_params = {"single_precision": False, "gpu": True}
    rel_tol = 1e-8


@utx.skipIfMissingGPU()
@utx.skipIfMissingFeatures(["WALBERLA_FFT", "WALBERLA_HYPRE", "CUDA"])
class GPUSinglePrecision(MultigridVsFFT, ut.TestCase):
    lattice_params = {"single_precision": True, "gpu": True}
    rel_tol = 1e-4


if __name__ == "__main__":
    ut.main()
