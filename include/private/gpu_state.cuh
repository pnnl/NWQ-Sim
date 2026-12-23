#pragma once

#include "state_io.hpp"
#include <algorithm>
#include <memory>
#if defined(__HIPCC__) || defined(__HIP__)
#include <hip/hip_runtime.h>
#else
#include <cuda_runtime.h>
#endif

namespace NWQSim::gpu_state
{
    // A failed transfer must not turn an old host buffer into a successful dump,
    // even in release builds with optional kernel diagnostics disabled.
#if defined(__HIPCC__) || defined(__HIP__)
    inline void check(hipError_t rc)
    {
        if (rc != hipSuccess)
            throw std::runtime_error(hipGetErrorString(rc));
    }
    inline void upload(void *dst, const void *src, IdxType bytes)
    {
        check(hipMemcpy(dst, src, bytes, hipMemcpyHostToDevice));
    }
    inline void download(void *dst, const void *src, IdxType bytes)
    {
        check(hipMemcpy(dst, src, bytes, hipMemcpyDeviceToHost));
    }
    inline void check_launch() { check(hipGetLastError()); }
    inline void release(void *ptr) { hipFree(ptr); }
    inline void allocate(void **ptr, size_t bytes) { check(hipMalloc(ptr, bytes)); }
#else
    inline void check(cudaError_t rc)
    {
        if (rc != cudaSuccess)
            throw std::runtime_error(cudaGetErrorString(rc));
    }
    inline void upload(void *dst, const void *src, IdxType bytes)
    {
        check(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
    }
    inline void download(void *dst, const void *src, IdxType bytes)
    {
        check(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost));
    }
    inline void check_launch() { check(cudaGetLastError()); }
    inline void release(void *ptr) { cudaFree(ptr); }
    inline void allocate(void **ptr, size_t bytes) { check(cudaMalloc(ptr, bytes)); }
#endif

    // The GPU receives a byte copy of the host simulator. Free only the
    // temporary device allocation, even if the copy or the launch fails.
    using DeviceBuffer = std::unique_ptr<void, decltype(&release)>;
    inline DeviceBuffer device_copy(const void *source, size_t bytes)
    {
        void *ptr = nullptr;
        allocate(&ptr, bytes);
        DeviceBuffer buffer(ptr, release);
        upload(ptr, source, bytes);
        return buffer;
    }
}
