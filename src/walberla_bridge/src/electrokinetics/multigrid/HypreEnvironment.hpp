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

#include <memory>

namespace walberla::multigrid {

/** @brief Where hypre objects live and run. */
enum class HypreBackend { host, device };

/**
 * @brief Reference-counted hypre library state.
 *
 * The first @ref acquire call runs @c HYPRE_Initialize and the destruction
 * of the last handle runs @c HYPRE_Finalize. Only one backend can be active
 * at a time, because hypre's default memory location and execution policy
 * are process-global.
 */
class HypreEnvironment {
public:
  static std::shared_ptr<HypreEnvironment> acquire(HypreBackend backend);
  ~HypreEnvironment();
  HypreEnvironment(HypreEnvironment const &) = delete;
  HypreEnvironment &operator=(HypreEnvironment const &) = delete;

  [[nodiscard]] HypreBackend backend() const noexcept { return m_backend; }

  /** @brief Set hypre's default memory location and execution policy. */
  void activate() const;

private:
  explicit HypreEnvironment(HypreBackend backend);
  HypreBackend m_backend;
};

/** @brief Throw a @c std::runtime_error if a hypre call failed. */
void check_hypre(int error_code, char const *function_name);

} // namespace walberla::multigrid
