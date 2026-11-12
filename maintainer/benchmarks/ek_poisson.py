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

"""
Benchmark the EK Poisson solvers: wall time per EK time step of two
oppositely charged diffusing species, for strong or weak scaling studies.
"""

import argparse

import numpy as np

import benchmarks
import espressomd
import espressomd.electrokinetics

parser = argparse.ArgumentParser(description="Benchmark the EK Poisson solvers")
parser.add_argument("--solver", choices=["fft", "multigrid"], default="multigrid")
parser.add_argument("--grid", type=int, default=64,
                    help="lattice nodes per axis (per MPI rank and axis "
                         "with --weak_scaling)")
parser.add_argument("--weak_scaling", action="store_true")
parser.add_argument("--gpu", action="store_true")
parser.add_argument("--single_precision", action="store_true")
parser.add_argument("--tolerance", type=float, default=1e-8)
parser.add_argument("--steps", type=int, default=20,
                    help="EK steps per timing")
parser.add_argument("--n_iterations", type=int, default=5,
                    help="number of timings")
parser.add_argument("--output", type=str, default="benchmarks.csv")
args = parser.parse_args()

required_features = ["WALBERLA"]
required_features.append("WALBERLA_FFT" if args.solver == "fft" else "WALBERLA_HYPRE")
if args.gpu:
    required_features.append("CUDA")
espressomd.assert_features(required_features)

system = espressomd.System(box_l=[1., 1., 1.])
grid = np.array(3 * [args.grid])
if args.weak_scaling:
    grid *= np.array(system.cell_system.node_grid)
system.box_l = grid.astype(float)  # agrid = 1
system.time_step = 0.01
system.cell_system.skin = 0.4
print(f"EK grid: {list(grid)}, solver: {args.solver}")

precision = {"single_precision": args.single_precision, "gpu": args.gpu}
lattice = espressomd.electrokinetics.Lattice(agrid=1., n_ghost_layers=1)
if args.solver == "fft":
    solver = espressomd.electrokinetics.EKFFT(
        lattice=lattice, tau=system.time_step, permittivity=1., **precision)
else:
    solver = espressomd.electrokinetics.EKMultigrid(
        lattice=lattice, tau=system.time_step, permittivity=1.,
        tolerance=args.tolerance, **precision)
system.ekcontainer = espressomd.electrokinetics.EKContainer(
    tau=system.time_step, solver=solver)
species = []
for valency in (1., -1.):
    s = espressomd.electrokinetics.EKSpecies(
        lattice=lattice, density=1., kT=1., valency=valency, diffusion=0.1,
        advection=False, friction_coupling=False, ext_efield=[0., 0., 0.],
        tau=system.time_step, **precision)
    system.ekcontainer.add(s)
    species.append(s)
rng = np.random.default_rng(42)
species[0][:, :, :].density = 1. + 0.1 * rng.random(grid)

system.integrator.run(5)  # warm-up (multigrid setup, FFT plans)
if args.solver == "multigrid":
    print(f"PCG iterations of the last warm-up solve: {solver.n_iterations}")

timings = benchmarks.get_timings(system, args.steps, args.n_iterations)
avg, ci = benchmarks.get_average_time(timings)
print(f"average: {1000 * avg:.2f} +/- {1000 * ci:.2f} ms per {args.steps} steps (95% C.I.)")
n_proc = system.cell_system.get_state()["n_nodes"]
benchmarks.write_report(args.output, n_proc, timings, args.steps,
                        label=args.solver,
                        n_threads=benchmarks.get_omp_num_threads(system))
