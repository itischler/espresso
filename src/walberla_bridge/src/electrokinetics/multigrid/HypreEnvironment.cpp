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

#include "HypreEnvironment.hpp"

#include <HYPRE_utilities.h>

#include <memory>
#include <stdexcept>
#include <string>

namespace walberla::multigrid {

namespace {
std::weak_ptr<HypreEnvironment> g_environment;
} // namespace

std::shared_ptr<HypreEnvironment>
HypreEnvironment::acquire(HypreBackend backend) {
  if (auto env = g_environment.lock()) {
    if (env->backend() != backend) {
      throw std::runtime_error("Cannot mix CPU and GPU hypre-based Poisson "
                               "solvers in the same simulation");
    }
    return env;
  }
  auto env = std::shared_ptr<HypreEnvironment>(new HypreEnvironment(backend));
  g_environment = env;
  return env;
}

HypreEnvironment::HypreEnvironment(HypreBackend backend) : m_backend(backend) {
#if not defined(HYPRE_USING_GPU)
  if (backend == HypreBackend::device) {
    throw std::runtime_error("hypre was compiled without GPU support");
  }
#endif
  check_hypre(HYPRE_Initialize(), "HYPRE_Initialize");
  activate();
}

HypreEnvironment::~HypreEnvironment() { HYPRE_Finalize(); }

void HypreEnvironment::activate() const {
  if (m_backend == HypreBackend::device) {
    check_hypre(HYPRE_SetMemoryLocation(HYPRE_MEMORY_DEVICE),
                "HYPRE_SetMemoryLocation");
    check_hypre(HYPRE_SetExecutionPolicy(HYPRE_EXEC_DEVICE),
                "HYPRE_SetExecutionPolicy");
  } else {
    check_hypre(HYPRE_SetMemoryLocation(HYPRE_MEMORY_HOST),
                "HYPRE_SetMemoryLocation");
    check_hypre(HYPRE_SetExecutionPolicy(HYPRE_EXEC_HOST),
                "HYPRE_SetExecutionPolicy");
  }
}

void check_hypre(int error_code, char const *function_name) {
  if (error_code != 0) {
    char description[1024] = {};
    HYPRE_DescribeError(error_code, description);
    HYPRE_ClearAllErrors();
    throw std::runtime_error(std::string(function_name) +
                             " failed: " + description);
  }
}

} // namespace walberla::multigrid
