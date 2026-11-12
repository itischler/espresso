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

#if defined(__CUDACC__)

#include <gpu/FieldAccessor.h>
#include <gpu/FieldIndexing.h>
#include <gpu/GPUField.h>
#include <gpu/Kernel.h>

#include <cuda_runtime.h>
#include <thrust/execution_policy.h>
#include <thrust/reduce.h>

#include <cassert>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace walberla::multigrid {

inline void check_cuda(cudaError_t error, char const *what) {
  if (error != cudaSuccess) {
    throw std::runtime_error(std::string(what) + ": " +
                             cudaGetErrorString(error));
  }
}

/** @brief Move-only owning device array. */
template <typename T> class DeviceBuffer {
public:
  DeviceBuffer() = default;
  explicit DeviceBuffer(std::size_t size) : m_size(size) {
    if (size != 0u) {
      check_cuda(cudaMalloc(&m_ptr, size * sizeof(T)), "cudaMalloc");
    }
  }
  ~DeviceBuffer() {
    if (m_ptr) {
      cudaFree(m_ptr);
    }
  }
  DeviceBuffer(DeviceBuffer const &) = delete;
  DeviceBuffer &operator=(DeviceBuffer const &) = delete;
  DeviceBuffer(DeviceBuffer &&other) noexcept
      : m_ptr(std::exchange(other.m_ptr, nullptr)),
        m_size(std::exchange(other.m_size, 0u)) {}
  DeviceBuffer &operator=(DeviceBuffer &&other) noexcept {
    if (this != &other) {
      if (m_ptr) {
        cudaFree(m_ptr);
      }
      m_ptr = std::exchange(other.m_ptr, nullptr);
      m_size = std::exchange(other.m_size, 0u);
    }
    return *this;
  }
  T *data() noexcept { return m_ptr; }
  T const *data() const noexcept { return m_ptr; }
  std::size_t size() const noexcept { return m_size; }
  void upload(std::vector<T> const &host) {
    assert(host.size() == m_size);
    check_cuda(cudaMemcpy(m_ptr, host.data(), m_size * sizeof(T),
                          cudaMemcpyHostToDevice),
               "cudaMemcpy");
  }

private:
  T *m_ptr = nullptr;
  std::size_t m_size = 0u;
};

namespace cuda_kernels {
// LCOV_EXCL_START
// With FieldIndexing::xyz, getLinearIndex() is x + nx * (y + ny * z), which
// is the hypre box order.
template <typename FloatType>
__global__ void pack_rhs(gpu::FieldAccessor<FloatType> charge,
                         double const *rho_weight, double const *boundary_rhs,
                         double *rhs) {
  charge.set(blockIdx, threadIdx);
  auto const i = charge.getLinearIndex(blockIdx, threadIdx, gridDim, blockDim);
  rhs[i] = rho_weight[i] * static_cast<double>(charge.get()) + boundary_rhs[i];
}

template <typename FloatType>
__global__ void pack_field(gpu::FieldAccessor<FloatType> field, double *out) {
  field.set(blockIdx, threadIdx);
  auto const i = field.getLinearIndex(blockIdx, threadIdx, gridDim, blockDim);
  out[i] = static_cast<double>(field.get());
}

template <typename FloatType>
__global__ void unpack_field(gpu::FieldAccessor<FloatType> field,
                             double const *in) {
  field.set(blockIdx, threadIdx);
  auto const i = field.getLinearIndex(blockIdx, threadIdx, gridDim, blockDim);
  field.get() = static_cast<FloatType>(in[i]);
}

template <typename FloatType>
__global__ void add_scaled_field(gpu::FieldAccessor<FloatType> out,
                                 gpu::FieldAccessor<FloatType> in,
                                 FloatType factor) {
  out.set(blockIdx, threadIdx);
  in.set(blockIdx, threadIdx);
  out.get() += factor * in.get();
}

template <typename T>
__global__ void add_constant(T *buffer, std::size_t size, T value) {
  auto const i =
      static_cast<std::size_t>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (i < size) {
    buffer[i] += value;
  }
}
// LCOV_EXCL_STOP
} // namespace cuda_kernels

template <typename FloatType>
void pack_rhs(gpu::GPUField<FloatType> &charge,
              DeviceBuffer<double> const &rho_weight,
              DeviceBuffer<double> const &boundary_rhs,
              DeviceBuffer<double> &rhs) {
  auto kernel = gpu::make_kernel(cuda_kernels::pack_rhs<FloatType>);
  kernel.addFieldIndexingParam(gpu::FieldIndexing<FloatType>::xyz(charge));
  kernel.addParam(rho_weight.data());
  kernel.addParam(boundary_rhs.data());
  kernel.addParam(rhs.data());
  kernel();
  check_cuda(cudaDeviceSynchronize(), "pack_rhs");
}

template <typename FloatType>
void pack_field(gpu::GPUField<FloatType> &field, DeviceBuffer<double> &out) {
  auto kernel = gpu::make_kernel(cuda_kernels::pack_field<FloatType>);
  kernel.addFieldIndexingParam(gpu::FieldIndexing<FloatType>::xyz(field));
  kernel.addParam(out.data());
  kernel();
  check_cuda(cudaDeviceSynchronize(), "pack_field");
}

template <typename FloatType>
void unpack_field(gpu::GPUField<FloatType> &field,
                  DeviceBuffer<double> const &in) {
  check_cuda(cudaDeviceSynchronize(), "unpack_field (hypre sync)");
  auto kernel = gpu::make_kernel(cuda_kernels::unpack_field<FloatType>);
  kernel.addFieldIndexingParam(gpu::FieldIndexing<FloatType>::xyz(field));
  kernel.addParam(in.data());
  kernel();
  check_cuda(cudaDeviceSynchronize(), "unpack_field");
}

template <typename FloatType>
void add_scaled_field(gpu::GPUField<FloatType> &out,
                      gpu::GPUField<FloatType> &in, FloatType factor) {
  auto kernel = gpu::make_kernel(cuda_kernels::add_scaled_field<FloatType>);
  kernel.addFieldIndexingParam(gpu::FieldIndexing<FloatType>::xyz(out));
  kernel.addFieldIndexingParam(gpu::FieldIndexing<FloatType>::xyz(in));
  kernel.addParam(factor);
  kernel();
}

inline double device_sum(DeviceBuffer<double> const &buffer) {
  check_cuda(cudaDeviceSynchronize(), "device_sum");
  return thrust::reduce(thrust::device, buffer.data(),
                        buffer.data() + buffer.size(), 0.);
}

inline void add_constant(DeviceBuffer<double> &buffer, double value) {
  auto const threads = 256u;
  auto const blocks =
      static_cast<unsigned>((buffer.size() + threads - 1u) / threads);
  if (blocks != 0u) {
    cuda_kernels::add_constant<double>
        <<<blocks, threads>>>(buffer.data(), buffer.size(), value);
  }
  check_cuda(cudaDeviceSynchronize(), "add_constant");
}

} // namespace walberla::multigrid

#endif // __CUDACC__
