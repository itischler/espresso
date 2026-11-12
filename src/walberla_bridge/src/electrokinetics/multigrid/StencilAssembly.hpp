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

#pragma once

#include <utils/Vector.hpp>

#include <array>
#include <cstddef>
#include <vector>

namespace walberla::multigrid {

/** @brief Number of entries of the 7-point stencil. */
inline constexpr int stencil_size = 7;

/**
 * @brief Stencil offsets in hypre entry order:
 * center, -x, +x, -y, +y, -z, +z.
 */
inline constexpr std::array<std::array<int, 3>, stencil_size> stencil_offsets{
    {{{0, 0, 0}},
     {{-1, 0, 0}},
     {{1, 0, 0}},
     {{0, -1, 0}},
     {{0, 1, 0}},
     {{0, 0, -1}},
     {{0, 0, 1}}}};

/** @brief Face permittivity: harmonic mean of the two cell values. */
inline double face_permittivity(double eps_a, double eps_b) {
  return 2. * eps_a * eps_b / (eps_a + eps_b);
}

/** @brief Linear index of a local cell, x fastest (hypre box order). */
inline std::size_t linear_index(int x, int y, int z,
                                Utils::Vector3i const &dims) {
  return static_cast<std::size_t>(x) +
         static_cast<std::size_t>(dims[0]) *
             (static_cast<std::size_t>(y) +
              static_cast<std::size_t>(dims[1]) * static_cast<std::size_t>(z));
}

struct AssembledSystem {
  /** @brief @ref stencil_size values per cell, cells in x-fastest order. */
  std::vector<double> matrix;
  /** @brief Right-hand side contribution of pinned cells. */
  std::vector<double> boundary_rhs;
  /** @brief 1 for free cells, 0 for pinned cells (charge is ignored). */
  std::vector<double> rho_weight;
  /** @brief Whether this rank owns at least one pinned cell. */
  bool has_pinned_cells = false;
};

/**
 * @brief Assemble the 7-point finite-volume operator of -div(eps grad phi).
 *
 * The callables take local cell coordinates and are also queried for the
 * six direct neighbors, i.e. one cell into the ghost layer.
 *
 * - Pinned cells get an identity row; their value goes into
 *   @ref AssembledSystem::boundary_rhs.
 * - Couplings from free cells to pinned cells are moved to the right-hand
 *   side, which keeps the matrix symmetric.
 * - Box faces of non-periodic axes are grounded (phi = 0 half a cell beyond
 *   the outermost cell), which yields a coefficient of 2 eps.
 *
 * @param local_dims     number of local cells per axis
 * @param global_offset  global coordinates of local cell (0, 0, 0)
 * @param global_dims    global number of cells per axis
 * @param periodic       per-axis periodicity
 * @param eps            callable (x, y, z) -> permittivity
 * @param is_pinned      callable (x, y, z) -> bool
 * @param pinned_value   callable (x, y, z) -> fixed potential
 */
template <typename Eps, typename IsPinned, typename PinnedValue>
AssembledSystem
assemble(Utils::Vector3i const &local_dims,
         Utils::Vector3i const &global_offset,
         Utils::Vector3i const &global_dims, std::array<bool, 3> const &periodic,
         Eps const &eps, IsPinned const &is_pinned,
         PinnedValue const &pinned_value) {
  auto const n_cells = static_cast<std::size_t>(local_dims[0]) *
                       static_cast<std::size_t>(local_dims[1]) *
                       static_cast<std::size_t>(local_dims[2]);
  AssembledSystem out;
  out.matrix.assign(stencil_size * n_cells, 0.);
  out.boundary_rhs.assign(n_cells, 0.);
  out.rho_weight.assign(n_cells, 1.);
  for (int z = 0; z < local_dims[2]; ++z) {
    for (int y = 0; y < local_dims[1]; ++y) {
      for (int x = 0; x < local_dims[0]; ++x) {
        auto const i = linear_index(x, y, z, local_dims);
        auto *row = out.matrix.data() + stencil_size * i;
        if (is_pinned(x, y, z)) {
          row[0] = 1.;
          out.boundary_rhs[i] = pinned_value(x, y, z);
          out.rho_weight[i] = 0.;
          out.has_pinned_cells = true;
          continue;
        }
        auto const eps_c = eps(x, y, z);
        auto const cell = Utils::Vector3i{x, y, z};
        double center = 0.;
        for (int e = 1; e < stencil_size; ++e) {
          auto const &off = stencil_offsets[static_cast<std::size_t>(e)];
          auto const axis = static_cast<std::size_t>((e - 1) / 2);
          auto const nb = cell + Utils::Vector3i{off[0], off[1], off[2]};
          auto const global_nb = global_offset[axis] + nb[axis];
          if (not periodic[axis] and
              (global_nb < 0 or global_nb >= global_dims[axis])) {
            center += 2. * eps_c;
            continue;
          }
          auto const eps_f = face_permittivity(eps_c, eps(nb[0], nb[1], nb[2]));
          center += eps_f;
          if (is_pinned(nb[0], nb[1], nb[2])) {
            out.boundary_rhs[i] += eps_f * pinned_value(nb[0], nb[1], nb[2]);
          } else {
            row[e] = -eps_f;
          }
        }
        row[0] = center;
      }
    }
  }
  return out;
}

} // namespace walberla::multigrid
