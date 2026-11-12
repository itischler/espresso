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

#include <config/config.hpp>

#ifdef ESPRESSO_WALBERLA_HYPRE

#include "EKPoissonSolver.hpp"

#include "LatticeWalberla.hpp"

#include "core/MpiCallbacks.hpp"
#include "core/communication.hpp"

#include <walberla_bridge/electrokinetics/PoissonSolverMultigridBase.hpp>
#include <walberla_bridge/electrokinetics/ek_walberla_init.hpp>
#include <walberla_bridge/utils/ResourceManager.hpp>

#include <script_interface/ScriptInterface.hpp>
#include <script_interface/auto_parameters/AutoParameters.hpp>
#include <script_interface/code_info/CodeInfo.hpp>

#include <utils/Vector.hpp>

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace ScriptInterface::walberla {

class EKMultigrid : public EKPoissonSolver {
  std::unique_ptr<ResourceManager> m_resources_lock;
  std::shared_ptr<::walberla::PoissonSolverMultigridBase> m_multigrid;
  bool m_gpu;
  bool m_single_precision;

  static void check_permittivity(double value) {
    if (not(value > 0.)) {
      throw std::domain_error("Parameter 'permittivity' must be > 0");
    }
  }
  static void check_tolerance(double value) {
    if (not(value > 0.)) {
      throw std::domain_error("Parameter 'tolerance' must be > 0");
    }
  }
  static void check_max_iterations(int value) {
    if (value < 1) {
      throw std::domain_error("Parameter 'max_iterations' must be >= 1");
    }
  }

protected:
  void make_instance(VariantMap const &args) override {
    auto const agrid = get_value<double>(m_lattice->get_parameter("agrid"));
    m_tau = get_value<double>(args, "tau");
    set_potential_conversion(agrid, m_tau);
    set_permittivity_conversion(agrid, m_tau);
    auto const permittivity = get_value<double>(args, "permittivity");
    auto const periodicity = get_value_or<Utils::Vector<bool, 3>>(
        args, "periodicity", Utils::Vector<bool, 3>{true, true, true});
    auto const tolerance = get_value_or<double>(args, "tolerance", 1e-8);
    auto const max_iterations = get_value_or<int>(args, "max_iterations", 200);
    context()->parallel_try_catch([&]() {
      check_permittivity(permittivity);
      check_tolerance(tolerance);
      check_max_iterations(max_iterations);
      auto *make_new_instance = &::walberla::new_ek_poisson_multigrid;
      if (m_gpu) {
        std::vector<std::string> required_features;
        required_features.emplace_back("CUDA");
        CodeInfo::check_features(required_features);
#ifdef ESPRESSO_CUDA
        make_new_instance = &::walberla::new_ek_poisson_multigrid_cuda;
#endif
      }
      m_multigrid = make_new_instance(
          m_lattice->lattice(), permittivity * m_conv_permittivity,
          periodicity, tolerance, max_iterations, m_single_precision);
      m_instance = m_multigrid;
      m_instance->setup(m_gpu and
                        ::communication_environment->is_mpi_gpu_aware());
    });
  }

public:
  void do_construct(VariantMap const &args) override {
    m_gpu = get_value_or<bool>(args, "gpu", false);
    m_single_precision = get_value_or<bool>(args, "single_precision", m_gpu);
    m_lattice = get_value<decltype(m_lattice)>(args, "lattice");
    m_vtk_writers =
        get_value_or<decltype(m_vtk_writers)>(args, "vtk_writers", {});
    make_instance(args);
    m_resources_lock = std::make_unique<ResourceManager>();
    // MPI communicator is needed to destroy the hypre objects
    m_resources_lock->acquire_lock(::communication_environment->get_mpi_env());
    for (auto &vtk : m_vtk_writers) {
      vtk->attach_to_lattice(m_instance, get_lattice_to_md_units_conversion());
    }
  }

  EKMultigrid() {
    add_parameters({
        {"tau", AutoParameter::read_only, [this]() { return m_tau; }},
        {"permittivity",
         [this](Variant const &v) {
           auto const value = get_value<double>(v);
           context()->parallel_try_catch(
               [&]() { check_permittivity(value); });
           m_multigrid->set_permittivity(value * m_conv_permittivity);
         },
         [this]() {
           return m_multigrid->get_permittivity() / m_conv_permittivity;
         }},
        {"periodicity", AutoParameter::read_only,
         [this]() { return m_multigrid->get_periodicity(); }},
        {"tolerance",
         [this](Variant const &v) {
           auto const value = get_value<double>(v);
           context()->parallel_try_catch([&]() { check_tolerance(value); });
           m_multigrid->set_tolerance(value);
         },
         [this]() { return m_multigrid->get_tolerance(); }},
        {"max_iterations",
         [this](Variant const &v) {
           auto const value = get_value<int>(v);
           context()->parallel_try_catch(
               [&]() { check_max_iterations(value); });
           m_multigrid->set_max_iterations(value);
         },
         [this]() { return m_multigrid->get_max_iterations(); }},
        {"n_iterations", AutoParameter::read_only,
         [this]() { return m_multigrid->get_n_iterations(); }},
        {"residual", AutoParameter::read_only,
         [this]() { return m_multigrid->get_residual(); }},
        {"single_precision", AutoParameter::read_only,
         [this]() { return m_single_precision; }},
        {"gpu", AutoParameter::read_only, [this]() { return m_gpu; }},
        {"lattice", AutoParameter::read_only, [this]() { return m_lattice; }},
        {"shape", AutoParameter::read_only,
         [this]() { return m_instance->get_lattice().get_grid_dimensions(); }},
        {"vtk_writers", AutoParameter::read_only,
         [this]() { return serialize_vtk_writers(); }},
    });
  }

  ~EKMultigrid() override {
    m_lattice.reset();
    m_multigrid.reset();
    m_instance.reset();
    m_resources_lock.reset();
  }

  Variant do_call_method(std::string const &method,
                         VariantMap const &params) override {
    if (method == "update_potential_boundary_from_shape") {
      auto values = get_value<std::vector<double>>(params, "values");
      std::ranges::for_each(values,
                            [this](double &v) { v *= m_conv_potential; });
      m_multigrid->update_potential_boundary_from_shape(
          get_value<std::vector<int>>(params, "raster"), values);
      return {};
    }
    if (method == "clear_boundaries") {
      m_multigrid->clear_potential_boundaries();
      return {};
    }
    return EKPoissonSolver::do_call_method(method, params);
  }

  [[nodiscard]] std::shared_ptr<::walberla::PoissonSolver>
  get_instance() const noexcept override {
    return m_instance;
  }
};

} // namespace ScriptInterface::walberla

#endif // ESPRESSO_WALBERLA_HYPRE
