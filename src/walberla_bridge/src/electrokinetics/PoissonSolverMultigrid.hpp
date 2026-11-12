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

#include <walberla_bridge/Architecture.hpp>
#include <walberla_bridge/BlockAndCell.hpp>
#include <walberla_bridge/electrokinetics/PoissonSolverMultigridBase.hpp>

#include "PotentialVTKWriter.hpp"
#include "multigrid/HypreEnvironment.hpp"
#include "multigrid/HypreStructSystem.hpp"
#include "multigrid/StencilAssembly.hpp"
#if defined(__CUDACC__)
#include "multigrid/multigrid_kernels.cuh"
#endif

#include "../utils/boundary.hpp"

#include "generated_kernels/EK_FieldAccessors_double_precision.h"
#include "generated_kernels/EK_FieldAccessors_single_precision.h"
#if defined(__CUDACC__)
#include "generated_kernels/EK_FieldAccessors_double_precision_CUDA.cuh"
#include "generated_kernels/EK_FieldAccessors_single_precision_CUDA.cuh"
#endif

#include <utils/Vector.hpp>

#include <blockforest/communication/UniformBufferedScheme.h>
#include <domain_decomposition/BlockDataID.h>
#include <field/AddToStorage.h>
#include <field/GhostLayerField.h>
#include <field/communication/PackInfo.h>
#include <stencil/D3Q27.h>
#include <waLBerlaDefinitions.h>
#if defined(__CUDACC__)
#include <gpu/AddGPUFieldToStorage.h>
#include <gpu/FieldIndexing.h>
#include <gpu/GPUField.h>
#include <gpu/Kernel.h>
#include <gpu/communication/MemcpyPackInfo.h>
#include <gpu/communication/UniformGPUScheme.h>
#endif

#include <mpi.h>

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numeric>
#include <optional>
#include <ranges>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace walberla {

template <typename FloatType, lbmpy::Arch Architecture>
class PoissonSolverMultigrid : public PoissonSolverMultigridBase {
protected:
  template <typename FT, lbmpy::Arch AT = lbmpy::Arch::CPU> struct FieldTrait {
    using PotentialField = field::GhostLayerField<FT, 1u>;
    template <class Field>
    using PackInfo = field::communication::PackInfo<Field>;
    template <class Stencil>
    using FullCommunicator =
        blockforest::communication::UniformBufferedScheme<Stencil>;
    using Buffer = std::vector<double>;
  };
#if defined(__CUDACC__)
  template <typename FT> struct FieldTrait<FT, lbmpy::Arch::GPU> {
    using PotentialField = gpu::GPUField<FT>;
    template <class Field>
    using PackInfo = gpu::communication::MemcpyPackInfo<Field>;
    template <class Stencil>
    using FullCommunicator = gpu::communication::UniformGPUScheme<Stencil>;
    using Buffer = multigrid::DeviceBuffer<double>;
  };
#endif

public:
  using PotentialField = FieldTrait<FloatType, Architecture>::PotentialField;
  using FullCommunicator =
      FieldTrait<FloatType,
                 Architecture>::template FullCommunicator<stencil::D3Q27>;
  template <class Field>
  using PackInfo =
      FieldTrait<FloatType, Architecture>::template PackInfo<Field>;
  using Buffer = FieldTrait<FloatType, Architecture>::Buffer;
  /** Host-side fields used only to assemble the matrix (CPU and GPU). */
  using HostScalarField = field::GhostLayerField<double, 1u>;
  using HostMaskField = field::GhostLayerField<std::uint8_t, 1u>;
  using HostCommunicator =
      blockforest::communication::UniformBufferedScheme<stencil::D3Q27>;

private:
  static constexpr bool is_cpu = Architecture == lbmpy::Arch::CPU;

  /** The script interface keeps the MPI environment alive (ResourceManager
   *  lock), so hypre is finalized before MPI. */
  std::shared_ptr<multigrid::HypreEnvironment> m_env;
  Utils::Vector<bool, 3> m_periodicity;
  double m_tolerance;
  int m_max_iterations;
  int m_n_iterations = 0;
  double m_residual = 0.;
  std::string m_warning{};
  bool m_matrix_dirty = true;
  bool m_rhs_dirty = true;
  bool m_singular = false;
  /** Whether this rank owns the gauge cell of the singular system. */
  bool m_owns_gauge_cell = false;

  BlockDataID m_potential_field_id;
  BlockDataID m_charge_field_id;
  BlockDataID m_permittivity_field_id;
  BlockDataID m_pinned_mask_field_id;
  BlockDataID m_pinned_value_field_id;
  std::shared_ptr<FullCommunicator> m_potential_communication;
  std::shared_ptr<HostCommunicator> m_host_communication;

  std::unique_ptr<multigrid::HypreStructSystem> m_hypre;
  Buffer m_boundary_rhs{};
  Buffer m_rho_weight{};
  Buffer m_rhs{};
  Buffer m_solution{};

public:
  ~PoissonSolverMultigrid() override = default;

  PoissonSolverMultigrid(std::shared_ptr<LatticeWalberla> lattice,
                         double permittivity,
                         Utils::Vector<bool, 3> const &periodicity,
                         double tolerance, int max_iterations)
      : PoissonSolverMultigridBase(std::move(lattice), permittivity),
        m_env(multigrid::HypreEnvironment::acquire(
            is_cpu ? multigrid::HypreBackend::host
                   : multigrid::HypreBackend::device)),
        m_periodicity(periodicity), m_tolerance(tolerance),
        m_max_iterations(max_iterations) {
    auto blocks = get_lattice().get_blocks();
    std::size_t n_local_blocks = 0u;
    for ([[maybe_unused]] auto &block : *blocks) {
      ++n_local_blocks;
    }
    if (n_local_blocks != 1u) {
      throw std::runtime_error(
          "EKMultigrid requires exactly one block per MPI rank");
    }
    auto const gl = get_lattice().get_ghost_layers();
#if defined(__CUDACC__)
    if constexpr (not is_cpu) {
      m_potential_field_id = gpu::addGPUFieldToStorage<PotentialField>(
          blocks, "potential field", 1u, field::fzyx, gl);
      m_charge_field_id = gpu::addGPUFieldToStorage<PotentialField>(
          blocks, "charge field", 1u, field::fzyx, gl);
      for (auto &block : *blocks) {
        ek::accessor::Scalar::initialize(
            block.template getData<PotentialField>(m_potential_field_id),
            FloatType{0});
        ek::accessor::Scalar::initialize(
            block.template getData<PotentialField>(m_charge_field_id),
            FloatType{0});
      }
    }
#endif
    if constexpr (is_cpu) {
      m_potential_field_id = field::addToStorage<PotentialField>(
          blocks, "potential field", FloatType{0}, field::fzyx, gl);
      m_charge_field_id = field::addToStorage<PotentialField>(
          blocks, "charge field", FloatType{0}, field::fzyx, gl);
    }
    m_permittivity_field_id = field::addToStorage<HostScalarField>(
        blocks, "permittivity field", permittivity, field::fzyx, gl);
    m_pinned_mask_field_id = field::addToStorage<HostMaskField>(
        blocks, "pinned mask field", std::uint8_t{0}, field::fzyx, gl);
    m_pinned_value_field_id = field::addToStorage<HostScalarField>(
        blocks, "pinned value field", 0., field::fzyx, gl);

    m_potential_communication = std::make_shared<FullCommunicator>(blocks);
    m_potential_communication->addPackInfo(
        std::make_shared<PackInfo<PotentialField>>(m_potential_field_id));
    m_host_communication = std::make_shared<HostCommunicator>(blocks);
    m_host_communication->addPackInfo(
        std::make_shared<field::communication::PackInfo<HostScalarField>>(
            m_permittivity_field_id));
    m_host_communication->addPackInfo(
        std::make_shared<field::communication::PackInfo<HostMaskField>>(
            m_pinned_mask_field_id));
    m_host_communication->addPackInfo(
        std::make_shared<field::communication::PackInfo<HostScalarField>>(
            m_pinned_value_field_id));
  }

  // --- PoissonSolver interface ------------------------------------------

  [[nodiscard]] bool is_gpu() const noexcept override { return not is_cpu; }

  [[nodiscard]] bool is_double_precision() const noexcept override {
    return std::is_same_v<FloatType, double>;
  }

  [[nodiscard]] std::size_t get_potential_field_id() const noexcept override {
    return static_cast<std::size_t>(m_potential_field_id);
  }

  void setup(bool) override {
    auto const [lc, uc] = get_lattice().get_local_grid_range();
    auto const grid = get_lattice().get_grid_dimensions();
    std::array<int, 3> const ilower{lc[0], lc[1], lc[2]};
    std::array<int, 3> const iupper{uc[0] - 1, uc[1] - 1, uc[2] - 1};
    std::array<int, 3> periods{};
    for (std::size_t d = 0; d < 3; ++d) {
      periods[d] = m_periodicity[d] ? grid[d] : 0;
    }
    m_hypre = std::make_unique<multigrid::HypreStructSystem>(
        m_env, MPI_COMM_WORLD, ilower, iupper, periods, m_tolerance,
        m_max_iterations);
    auto const n = m_hypre->n_local_cells();
    m_boundary_rhs = make_buffer(n);
    m_rho_weight = make_buffer(n);
    m_rhs = make_buffer(n);
    m_solution = make_buffer(n);
    m_matrix_dirty = true;
    m_rhs_dirty = true;
  }

  void set_permittivity(double permittivity) noexcept override {
    PoissonSolver::set_permittivity(permittivity);
    for (auto &block : *get_lattice().get_blocks()) {
      permittivity_field(block)->setWithGhostLayer(permittivity);
    }
    m_matrix_dirty = true;
  }

  void reset_charge_field() override {
    for (auto &block : *get_lattice().get_blocks()) {
      ek::accessor::Scalar::initialize(
          block.template getData<PotentialField>(m_charge_field_id),
          FloatType{0});
    }
  }

  void add_charge_to_field(std::size_t id, double valency) override {
    auto const factor = numeric_cast<FloatType>(valency);
    auto const density_id = BlockDataID(id);
    for (auto &block : *get_lattice().get_blocks()) {
      auto *charge = block.template getData<PotentialField>(m_charge_field_id);
      auto *density = block.template getData<PotentialField>(density_id);
      if constexpr (is_cpu) {
        for (cell_idx_t z = 0; z < cell_idx_c(charge->zSize()); ++z) {
          for (cell_idx_t y = 0; y < cell_idx_c(charge->ySize()); ++y) {
            for (cell_idx_t x = 0; x < cell_idx_c(charge->xSize()); ++x) {
              charge->get(x, y, z) += factor * density->get(x, y, z);
            }
          }
        }
      } else {
#if defined(__CUDACC__)
        multigrid::add_scaled_field(*charge, *density, factor);
#endif
      }
    }
  }

  void solve() override {
    if (not m_hypre) {
      throw std::runtime_error("EKMultigrid: setup() must be called first");
    }
    synchronize_dirty_flags();
    if (m_matrix_dirty or m_rhs_dirty) {
      rebuild_system();
    }
    pack_rhs_and_initial_guess();
    if (m_singular) {
      /* keep the warm start consistent with the pinned gauge cell */
      subtract_gauge_value();
      subtract_mean(m_rhs);
      if (m_owns_gauge_cell) {
        zero_gauge_cell_rhs();
      }
    }
    auto const result = m_hypre->solve(m_rhs.data(), m_solution.data());
    if (m_singular) {
      subtract_mean(m_solution);
    }
    unpack_solution();
    m_n_iterations = result.iterations;
    m_residual = result.relative_residual;
    if (not result.converged) {
      std::ostringstream message;
      message << "EKMultigrid did not converge: relative residual "
              << m_residual << " > tolerance " << m_tolerance << " after "
              << m_n_iterations << " iterations";
      m_warning = message.str();
    }
    ghost_communication();
    integrate_vtk_writers();
  }

  [[nodiscard]] std::string pop_solver_warning() override {
    return std::exchange(m_warning, std::string{});
  }

  void ghost_communication() override {
    (*m_potential_communication)();
    apply_grounded_ghost_layers();
  }

  [[nodiscard]] std::optional<double>
  get_node_potential(Utils::Vector3i const &node,
                     bool consider_ghosts = false) override {
    auto bc = get_block_and_cell(get_lattice(), node, consider_ghosts);
    if (not bc) {
      return std::nullopt;
    }
    auto const *field =
        bc->block->template getData<PotentialField>(m_potential_field_id);
    return {double_c(ek::accessor::Scalar::get(field, bc->cell))};
  }

  bool set_node_potential(Utils::Vector3i const &, double) override {
    throw std::runtime_error(
        "Setting potential is not supported by EKMultigrid");
  }

  [[nodiscard]] std::vector<double>
  get_slice_potential(Utils::Vector3i const &lower_corner,
                      Utils::Vector3i const &upper_corner) const override {
    std::vector<double> out;
    auto const &lattice = get_lattice();
    if (auto const ci = get_interval(lattice, lower_corner, upper_corner)) {
      out = std::vector<double>(ci->numCells());
    }
    for_each_block_in_slice(
        lattice, lower_corner, upper_corner,
        [&](IBlock &block, CellInterval const &bci, CellInterval const &ci,
            Utils::Vector3i const &block_offset) {
          auto const *field =
              block.template getData<PotentialField>(m_potential_field_id);
          auto const values = ek::accessor::Scalar::get(field, bci);
          copy_block_buffer(bci, ci, block_offset, lower_corner,
                            [&](unsigned const block_index,
                                unsigned const local_index,
                                Utils::Vector3i const &) {
                              out[local_index] = double_c(values[block_index]);
                            });
        });
    return out;
  }

  void set_slice_potential(Utils::Vector3i const &, Utils::Vector3i const &,
                           std::vector<double> const &) override {
    throw std::runtime_error(
        "Setting potential is not supported by EKMultigrid");
  }

  // --- local permittivity -------------------------------------------------

  [[nodiscard]] std::optional<double>
  get_node_permittivity(Utils::Vector3i const &node,
                        bool consider_ghosts = false) const override {
    auto bc = get_block_and_cell(get_lattice(), node, consider_ghosts);
    if (not bc) {
      return std::nullopt;
    }
    return {permittivity_field(*bc->block)->get(bc->cell)};
  }

  bool set_node_permittivity(Utils::Vector3i const &node,
                             double permittivity) override {
    auto bc = get_block_and_cell(get_lattice(), node, false);
    if (not bc) {
      return false;
    }
    permittivity_field(*bc->block)->get(bc->cell) = permittivity;
    m_matrix_dirty = true;
    return true;
  }

  [[nodiscard]] std::vector<double>
  get_slice_permittivity(Utils::Vector3i const &lower_corner,
                         Utils::Vector3i const &upper_corner) const override {
    return gather_host_slice<double>(
        lower_corner, upper_corner, [this](IBlock &block, Cell const &cell) {
          return permittivity_field(block)->get(cell);
        });
  }

  void set_slice_permittivity(Utils::Vector3i const &lower_corner,
                              Utils::Vector3i const &upper_corner,
                              std::vector<double> const &values) override {
    scatter_host_slice(lower_corner, upper_corner, values,
                       [this](IBlock &block, Cell const &cell, double value) {
                         permittivity_field(block)->get(cell) = value;
                         m_matrix_dirty = true;
                       });
  }

  // --- fixed-potential cells ---------------------------------------------

  [[nodiscard]] std::optional<bool>
  get_node_is_boundary(Utils::Vector3i const &node,
                       bool consider_ghosts = false) const override {
    auto bc = get_block_and_cell(get_lattice(), node, consider_ghosts);
    if (not bc) {
      return std::nullopt;
    }
    return {mask_field(*bc->block)->get(bc->cell) != 0u};
  }

  [[nodiscard]] std::optional<double>
  get_node_potential_at_boundary(Utils::Vector3i const &node,
                                 bool consider_ghosts = false) const override {
    auto bc = get_block_and_cell(get_lattice(), node, consider_ghosts);
    if (not bc or mask_field(*bc->block)->get(bc->cell) == 0u) {
      return std::nullopt;
    }
    return {value_field(*bc->block)->get(bc->cell)};
  }

  bool set_node_potential_boundary(Utils::Vector3i const &node,
                                   double potential) override {
    auto bc = get_block_and_cell(get_lattice(), node, false);
    if (not bc) {
      return false;
    }
    pin_cell(*bc->block, bc->cell, potential);
    return true;
  }

  bool remove_node_from_potential_boundary(Utils::Vector3i const &node) override {
    auto bc = get_block_and_cell(get_lattice(), node, false);
    if (not bc) {
      return false;
    }
    unpin_cell(*bc->block, bc->cell);
    return true;
  }

  [[nodiscard]] std::vector<bool>
  get_slice_is_boundary(Utils::Vector3i const &lower_corner,
                        Utils::Vector3i const &upper_corner) const override {
    return gather_host_slice<bool>(
        lower_corner, upper_corner, [this](IBlock &block, Cell const &cell) {
          return mask_field(block)->get(cell) != 0u;
        });
  }

  [[nodiscard]] std::vector<std::optional<double>>
  get_slice_potential_at_boundary(
      Utils::Vector3i const &lower_corner,
      Utils::Vector3i const &upper_corner) const override {
    return gather_host_slice<std::optional<double>>(
        lower_corner, upper_corner,
        [this](IBlock &block, Cell const &cell) -> std::optional<double> {
          if (mask_field(block)->get(cell) == 0u) {
            return std::nullopt;
          }
          return {value_field(block)->get(cell)};
        });
  }

  void set_slice_potential_boundary(
      Utils::Vector3i const &lower_corner, Utils::Vector3i const &upper_corner,
      std::vector<std::optional<double>> const &values) override {
    scatter_host_slice(lower_corner, upper_corner, values,
                       [this](IBlock &block, Cell const &cell,
                              std::optional<double> const &value) {
                         if (value) {
                           pin_cell(block, cell, *value);
                         } else {
                           unpin_cell(block, cell);
                         }
                       });
  }

  void clear_potential_boundaries() override {
    for (auto &block : *get_lattice().get_blocks()) {
      mask_field(block)->setWithGhostLayer(std::uint8_t{0});
    }
    m_matrix_dirty = true;
  }

  void update_potential_boundary_from_shape(
      std::vector<int> const &raster_flat,
      std::vector<double> const &data_flat) override {
    auto const &lattice = get_lattice();
    auto const grid = lattice.get_grid_dimensions();
    assert(raster_flat.size() ==
           static_cast<std::size_t>(Utils::product(grid)));
    auto const data = fill_3D_scalar_array(data_flat, grid);
    auto const n_y = static_cast<std::size_t>(grid[1]);
    auto const n_z = static_cast<std::size_t>(grid[2]);
    auto const [lc, uc] = lattice.get_local_grid_range();
    auto const dims = uc - lc;
    for (auto &block : *lattice.get_blocks()) {
      auto const offset = lattice.get_block_corner(block, true);
      for (int i = 0; i < dims[0]; ++i) {
        for (int j = 0; j < dims[1]; ++j) {
          for (int k = 0; k < dims[2]; ++k) {
            auto const node = offset + Utils::Vector3i{{i, j, k}};
            auto const index = static_cast<std::size_t>(node[0]) * n_y * n_z +
                               static_cast<std::size_t>(node[1]) * n_z +
                               static_cast<std::size_t>(node[2]);
            if (raster_flat[index]) {
              pin_cell(block, Cell(i, j, k), data[index]);
            }
          }
        }
      }
    }
  }

  // --- PoissonSolverMultigridBase -------------------------------------------

  [[nodiscard]] Utils::Vector<bool, 3> const &
  get_periodicity() const noexcept override {
    return m_periodicity;
  }
  [[nodiscard]] double get_tolerance() const noexcept override {
    return m_tolerance;
  }
  void set_tolerance(double tolerance) override {
    m_tolerance = tolerance;
    if (m_hypre) {
      m_hypre->set_tolerance(tolerance);
    }
  }
  [[nodiscard]] int get_max_iterations() const noexcept override {
    return m_max_iterations;
  }
  void set_max_iterations(int max_iterations) override {
    m_max_iterations = max_iterations;
    if (m_hypre) {
      m_hypre->set_max_iterations(max_iterations);
    }
  }
  [[nodiscard]] int get_n_iterations() const noexcept override {
    return m_n_iterations;
  }
  [[nodiscard]] double get_residual() const noexcept override {
    return m_residual;
  }
  [[nodiscard]] int get_n_setups() const noexcept override {
    return m_hypre ? m_hypre->n_setups() : 0;
  }

  // --- VTK ----------------------------------------------------------------

  void register_vtk_field_writers(walberla::vtk::VTKOutput &vtk_obj,
                                  LatticeModel::units_map const &units,
                                  int flag_observables) override {
    register_potential_vtk_writer<FloatType, PotentialField>(
        get_lattice(), m_potential_field_id, vtk_obj, units, flag_observables);
  }

protected:
  void integrate_vtk_writers() override {
    for (auto const &vtk_handle : m_vtk_auto | std::views::values) {
      if (vtk_handle->enabled) {
        vtk::writeFiles(vtk_handle->ptr)();
        vtk_handle->execution_count++;
      }
    }
  }

private:
  // --- host field helpers -------------------------------------------------

  HostScalarField *permittivity_field(IBlock &block) const {
    return block.template getData<HostScalarField>(m_permittivity_field_id);
  }
  HostMaskField *mask_field(IBlock &block) const {
    return block.template getData<HostMaskField>(m_pinned_mask_field_id);
  }
  HostScalarField *value_field(IBlock &block) const {
    return block.template getData<HostScalarField>(m_pinned_value_field_id);
  }

  void pin_cell(IBlock &block, Cell const &cell, double value) {
    auto &mask = mask_field(block)->get(cell);
    if (mask == 0u) {
      mask = 1u;
      m_matrix_dirty = true;
    }
    value_field(block)->get(cell) = value;
    m_rhs_dirty = true;
  }

  void unpin_cell(IBlock &block, Cell const &cell) {
    auto &mask = mask_field(block)->get(cell);
    if (mask != 0u) {
      mask = 0u;
      m_matrix_dirty = true;
    }
  }

  template <typename T, typename Getter>
  std::vector<T> gather_host_slice(Utils::Vector3i const &lower_corner,
                                   Utils::Vector3i const &upper_corner,
                                   Getter const &getter) const {
    std::vector<T> out;
    auto const &lattice = get_lattice();
    if (auto const ci = get_interval(lattice, lower_corner, upper_corner)) {
      out.resize(ci->numCells());
    }
    for_each_block_in_slice(
        lattice, lower_corner, upper_corner,
        [&](IBlock &block, CellInterval const &bci, CellInterval const &ci,
            Utils::Vector3i const &block_offset) {
          copy_block_buffer(bci, ci, block_offset, lower_corner,
                            [&](unsigned const, unsigned const local_index,
                                Utils::Vector3i const &node) {
                              out[local_index] =
                                  getter(block, to_cell(node - block_offset));
                            });
        });
    return out;
  }

  template <typename T, typename Setter>
  void scatter_host_slice(Utils::Vector3i const &lower_corner,
                          Utils::Vector3i const &upper_corner,
                          std::vector<T> const &values, Setter const &setter) {
    for_each_block_in_slice(
        get_lattice(), lower_corner, upper_corner,
        [&](IBlock &block, CellInterval const &bci, CellInterval const &ci,
            Utils::Vector3i const &block_offset) {
          assert(values.size() == ci.numCells());
          copy_block_buffer(bci, ci, block_offset, lower_corner,
                            [&](unsigned const, unsigned const local_index,
                                Utils::Vector3i const &node) {
                              setter(block, to_cell(node - block_offset),
                                     values[local_index]);
                            });
        });
  }

  // --- solve helpers ------------------------------------------------------

  static Buffer make_buffer(std::size_t size) {
    if constexpr (is_cpu) {
      return Buffer(size, 0.);
    } else {
      return Buffer(size);
    }
  }

  /** All ranks must rebuild together, even if only one rank changed data. */
  void synchronize_dirty_flags() {
    std::array<int, 2> flags{static_cast<int>(m_matrix_dirty),
                             static_cast<int>(m_rhs_dirty)};
    MPI_Allreduce(MPI_IN_PLACE, flags.data(), 2, MPI_INT, MPI_LOR,
                  MPI_COMM_WORLD);
    m_matrix_dirty = flags[0] != 0;
    m_rhs_dirty = flags[1] != 0;
  }

  /** Whether any rank has a user-pinned cell. */
  bool has_pinned_cells_globally() {
    auto const *mask = mask_field(*get_lattice().get_blocks()->begin());
    auto const [lc, uc] = get_lattice().get_local_grid_range();
    auto const dims = uc - lc;
    int has_pinned = 0;
    for (int z = 0; z < dims[2] and not has_pinned; ++z) {
      for (int y = 0; y < dims[1] and not has_pinned; ++y) {
        for (int x = 0; x < dims[0] and not has_pinned; ++x) {
          has_pinned = mask->get(x, y, z) != 0u ? 1 : 0;
        }
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &has_pinned, 1, MPI_INT, MPI_LOR,
                  MPI_COMM_WORLD);
    return has_pinned != 0;
  }

  void rebuild_system() {
    (*m_host_communication)();
    m_singular = m_periodicity[0] and m_periodicity[1] and m_periodicity[2] and
                 not has_pinned_cells_globally();
    auto &block = *get_lattice().get_blocks()->begin();
    auto const *eps = permittivity_field(block);
    auto const *mask = mask_field(block);
    auto const *value = value_field(block);
    auto const [lc, uc] = get_lattice().get_local_grid_range();
    auto const grid = get_lattice().get_grid_dimensions();
    /* Gauge fixing: the fully periodic system without pinned cells is
     * singular (phi is defined up to a constant). The cell at global
     * (0, 0, 0) is then pinned to 0 internally (not stored in the mask). The
     * callables are also queried one cell into the ghost layer, hence the
     * periodic wrap of the global coordinates. */
    auto const is_gauge_cell = [singular = m_singular, lc, grid](int x, int y,
                                                                 int z) {
      if (not singular) {
        return false;
      }
      auto const local = Utils::Vector3i{x, y, z};
      for (std::size_t d = 0; d < 3; ++d) {
        if ((lc[d] + local[d] + grid[d]) % grid[d] != 0) {
          return false;
        }
      }
      return true;
    };
    auto system = multigrid::assemble(
        uc - lc, lc, grid,
        {m_periodicity[0], m_periodicity[1], m_periodicity[2]},
        [eps](int x, int y, int z) { return eps->get(x, y, z); },
        [mask, &is_gauge_cell](int x, int y, int z) {
          return mask->get(x, y, z) != 0u or is_gauge_cell(x, y, z);
        },
        [value, &is_gauge_cell](int x, int y, int z) {
          return is_gauge_cell(x, y, z) ? 0. : value->get(x, y, z);
        });
    /* The gauge equation is dropped, but the neutralizing background must
     * still include the charge of the gauge cell: its rhs entry takes part
     * in the mean subtraction and is zeroed afterwards. */
    m_owns_gauge_cell = m_singular and lc == Utils::Vector3i{0, 0, 0};
    if (m_owns_gauge_cell) {
      system.rho_weight[multigrid::linear_index(0, 0, 0, uc - lc)] = 1.;
    }
    if constexpr (is_cpu) {
      m_boundary_rhs = std::move(system.boundary_rhs);
      m_rho_weight = std::move(system.rho_weight);
      if (m_matrix_dirty) {
        m_hypre->set_matrix(system.matrix.data());
      }
    } else {
#if defined(__CUDACC__)
      m_boundary_rhs.upload(system.boundary_rhs);
      m_rho_weight.upload(system.rho_weight);
      if (m_matrix_dirty) {
        Buffer matrix(system.matrix.size());
        matrix.upload(system.matrix);
        m_hypre->set_matrix(matrix.data());
      }
#endif
    }
    m_matrix_dirty = false;
    m_rhs_dirty = false;
  }

  /** rhs = rho_weight * charge + boundary_rhs; solution = current phi. */
  void pack_rhs_and_initial_guess() {
    auto &block = *get_lattice().get_blocks()->begin();
    auto *charge = block.template getData<PotentialField>(m_charge_field_id);
    auto *potential =
        block.template getData<PotentialField>(m_potential_field_id);
    if constexpr (is_cpu) {
      auto const [lc, uc] = get_lattice().get_local_grid_range();
      auto const dims = uc - lc;
      for (int z = 0; z < dims[2]; ++z) {
        for (int y = 0; y < dims[1]; ++y) {
          for (int x = 0; x < dims[0]; ++x) {
            auto const i = multigrid::linear_index(x, y, z, dims);
            m_rhs[i] =
                m_rho_weight[i] * static_cast<double>(charge->get(x, y, z)) +
                m_boundary_rhs[i];
            m_solution[i] = static_cast<double>(potential->get(x, y, z));
          }
        }
      }
    } else {
#if defined(__CUDACC__)
      multigrid::pack_rhs(*charge, m_rho_weight, m_boundary_rhs, m_rhs);
      multigrid::pack_field(*potential, m_solution);
#endif
    }
  }

  void unpack_solution() {
    auto &block = *get_lattice().get_blocks()->begin();
    auto *potential =
        block.template getData<PotentialField>(m_potential_field_id);
    if constexpr (is_cpu) {
      auto const [lc, uc] = get_lattice().get_local_grid_range();
      auto const dims = uc - lc;
      for (int z = 0; z < dims[2]; ++z) {
        for (int y = 0; y < dims[1]; ++y) {
          for (int x = 0; x < dims[0]; ++x) {
            potential->get(x, y, z) = numeric_cast<FloatType>(
                m_solution[multigrid::linear_index(x, y, z, dims)]);
          }
        }
      }
    } else {
#if defined(__CUDACC__)
      multigrid::unpack_field(*potential, m_solution);
#endif
    }
  }

  double local_sum(Buffer const &buffer) const {
    if constexpr (is_cpu) {
      return std::accumulate(buffer.begin(), buffer.end(), 0.);
    } else {
#if defined(__CUDACC__)
      return multigrid::device_sum(buffer);
#endif
    }
  }

  /** Pin the rhs of the gauge cell, local cell (0, 0, 0), to 0. */
  void zero_gauge_cell_rhs() {
    if constexpr (is_cpu) {
      m_rhs[0] = 0.;
    } else {
#if defined(__CUDACC__)
      multigrid::check_cuda(cudaMemset(m_rhs.data(), 0, sizeof(double)),
                            "cudaMemset");
#endif
    }
  }

  /**
   * Shift the initial guess so that the gauge cell, which is pinned to 0,
   * is consistent with it; the previous potential has zero mean instead.
   */
  void subtract_gauge_value() {
    double local = 0.;
    if (m_owns_gauge_cell) {
      if constexpr (is_cpu) {
        local = m_solution[0];
      } else {
#if defined(__CUDACC__)
        multigrid::check_cuda(cudaMemcpy(&local, m_solution.data(),
                                         sizeof(double),
                                         cudaMemcpyDeviceToHost),
                              "cudaMemcpy");
#endif
      }
    }
    double global = 0.;
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    if constexpr (is_cpu) {
      for (auto &v : m_solution) {
        v -= global;
      }
    } else {
#if defined(__CUDACC__)
      multigrid::add_constant(m_solution, -global);
#endif
    }
  }

  /** Remove the global mean (neutralizing background / k=0 mode). */
  void subtract_mean(Buffer &buffer) {
    auto const local = local_sum(buffer);
    double global = 0.;
    MPI_Allreduce(&local, &global, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    auto const grid = get_lattice().get_grid_dimensions();
    auto const n_cells = static_cast<double>(grid[0]) *
                         static_cast<double>(grid[1]) *
                         static_cast<double>(grid[2]);
    auto const mean = global / n_cells;
    if constexpr (is_cpu) {
      for (auto &v : buffer) {
        v -= mean;
      }
    } else {
#if defined(__CUDACC__)
      multigrid::add_constant(buffer, -mean);
#endif
    }
  }

  /**
   * Ghost cells beyond a grounded box face hold -phi of the mirrored inner
   * cell, so that finite differences see phi = 0 on the face.
   */
  void apply_grounded_ghost_layers() {
    auto const &lattice = get_lattice();
    auto const gl = static_cast<int>(lattice.get_ghost_layers());
    auto const grid = lattice.get_grid_dimensions();
    auto const [lc, uc] = lattice.get_local_grid_range();
    auto const dims = uc - lc;
    for (auto &block : *lattice.get_blocks()) {
      auto *field = block.template getData<PotentialField>(m_potential_field_id);
      for (uint_t axis = 0u; axis < 3u; ++axis) {
        if (m_periodicity[axis]) {
          continue;
        }
        for (int side = 0; side < 2; ++side) {
          if ((side == 0 and lc[axis] != 0) or
              (side == 1 and uc[axis] != grid[axis])) {
            continue;
          }
          for (int layer = 1; layer <= gl; ++layer) {
            Cell lo(-gl, -gl, -gl);
            Cell hi(dims[0] - 1 + gl, dims[1] - 1 + gl, dims[2] - 1 + gl);
            auto inner_lo = lo, inner_hi = hi, ghost_lo = lo, ghost_hi = hi;
            auto const inner = side == 0 ? layer - 1 : dims[axis] - layer;
            auto const ghost = side == 0 ? -layer : dims[axis] - 1 + layer;
            inner_lo[axis] = inner_hi[axis] = cell_idx_c(inner);
            ghost_lo[axis] = ghost_hi[axis] = cell_idx_c(ghost);
            auto values = ek::accessor::Scalar::get(
                field, CellInterval(inner_lo, inner_hi));
            for (auto &v : values) {
              v = -v;
            }
            ek::accessor::Scalar::set(field, values,
                                      CellInterval(ghost_lo, ghost_hi));
          }
        }
      }
    }
  }
};

} // namespace walberla
