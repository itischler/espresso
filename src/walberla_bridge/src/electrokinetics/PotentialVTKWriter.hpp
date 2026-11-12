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

#include <walberla_bridge/LatticeModel.hpp>
#include <walberla_bridge/LatticeWalberla.hpp>
#include <walberla_bridge/VTKHandle.hpp>

#include "generated_kernels/EK_FieldAccessors_double_precision.h"
#include "generated_kernels/EK_FieldAccessors_single_precision.h"
#if defined(__CUDACC__)
#include "generated_kernels/EK_FieldAccessors_double_precision_CUDA.cuh"
#include "generated_kernels/EK_FieldAccessors_single_precision_CUDA.cuh"
#endif

#include <core/DataTypes.h>
#include <domain_decomposition/BlockDataID.h>
#include <vtk/BlockCellDataWriter.h>
#include <vtk/VTKOutput.h>

#include <cstddef>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace walberla {

/** @brief VTK cell writer for the electrostatic potential. */
template <typename FloatType, typename OutputType = float>
class PotentialVTKWriter : public vtk::BlockCellDataWriter<OutputType, 1u> {
public:
  using vtk::BlockCellDataWriter<OutputType, 1u>::evaluate;

  PotentialVTKWriter(std::string const &id, FloatType unit_conversion)
      : vtk::BlockCellDataWriter<OutputType, 1u>(id),
        m_conversion(unit_conversion) {}

  void set_content(std::vector<FloatType> content) {
    m_content = std::move(content);
  }
  void set_dims(Vector3<uint_t> dims) { m_dims = dims; }

protected:
  void configure() override { WALBERLA_ASSERT_NOT_NULLPTR(this->block_); }

  OutputType evaluate(cell_idx_t const x, cell_idx_t const y,
                      cell_idx_t const z, cell_idx_t const) override {
    WALBERLA_ASSERT(!m_content.empty());
    auto const index = static_cast<std::size_t>(x) * m_dims[2] * m_dims[1] +
                       static_cast<std::size_t>(y) * m_dims[2] +
                       static_cast<std::size_t>(z);
    return numeric_cast<OutputType>(m_conversion * m_content[index]);
  }

private:
  FloatType m_conversion;
  std::vector<FloatType> m_content{};
  Vector3<uint_t> m_dims{};
};

/** @brief Register the potential field writer if it was requested. */
template <typename FloatType, typename PotentialField>
void register_potential_vtk_writer(::LatticeWalberla const &lattice,
                                   BlockDataID const &field_id,
                                   vtk::VTKOutput &vtk_obj,
                                   ::LatticeModel::units_map const &units,
                                   int flag_observables) {
  if (flag_observables & static_cast<int>(EKPoissonOutputVTK::potential)) {
    auto const unit_conversion =
        numeric_cast<FloatType>(units.at("potential"));
    auto const blocks = lattice.get_blocks();
    WALBERLA_ASSERT_NOT_NULLPTR(blocks);
    auto writer = std::make_shared<PotentialVTKWriter<FloatType>>(
        "potential", unit_conversion);
    auto before_function = [blocks, writer, field_id]() {
      for (auto &block : *blocks) {
        auto *field = block.template getData<PotentialField>(field_id);
        auto const bci = field->xyzSize();
        writer->set_content(ek::accessor::Scalar::get(field, bci));
        writer->set_dims(Vector3<uint_t>(
            uint_c(bci.xSize()), uint_c(bci.ySize()), uint_c(bci.zSize())));
      }
    };
    vtk_obj.addBeforeFunction(std::move(before_function));
    vtk_obj.addCellDataWriter(writer);
  }
}

} // namespace walberla
