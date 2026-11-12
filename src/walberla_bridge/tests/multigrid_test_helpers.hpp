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

#include <cstddef>
#include <vector>

namespace multigrid_test {

/**
 * @brief Reference solution of the 1D problem
 * sum_f eps_f (phi_i - phi_nb) = rho_i with grounded ends (coefficient 2 eps),
 * solved with the Thomas algorithm.
 */
inline std::vector<double> reference_1d(std::vector<double> const &eps,
                                        std::vector<double> const &rho) {
  auto const n = eps.size();
  auto const face = [](double a, double b) { return 2. * a * b / (a + b); };
  std::vector<double> lower(n, 0.), diag(n, 0.), upper(n, 0.);
  for (std::size_t i = 0; i < n; ++i) {
    if (i == 0) {
      diag[i] += 2. * eps[i];
    } else {
      auto const f = face(eps[i], eps[i - 1]);
      diag[i] += f;
      lower[i] = -f;
    }
    if (i == n - 1) {
      diag[i] += 2. * eps[i];
    } else {
      auto const f = face(eps[i], eps[i + 1]);
      diag[i] += f;
      upper[i] = -f;
    }
  }
  std::vector<double> c(n), d(n), x(n);
  c[0] = upper[0] / diag[0];
  d[0] = rho[0] / diag[0];
  for (std::size_t i = 1; i < n; ++i) {
    auto const m = diag[i] - lower[i] * c[i - 1];
    c[i] = upper[i] / m;
    d[i] = (rho[i] - lower[i] * d[i - 1]) / m;
  }
  x[n - 1] = d[n - 1];
  for (std::size_t i = n - 1; i-- > 0;) {
    x[i] = d[i] - c[i] * x[i + 1];
  }
  return x;
}

} // namespace multigrid_test
