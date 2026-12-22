#pragma once

#include "state_io.hpp"
#include <algorithm>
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
    inline void upload(ValType *dst, const ValType *src, IdxType bytes)
    {
        check(hipMemcpy(dst, src, bytes, hipMemcpyHostToDevice));
    }
    inline void download(ValType *dst, const ValType *src, IdxType bytes)
    {
        check(hipMemcpy(dst, src, bytes, hipMemcpyDeviceToHost));
    }
    inline void check_launch() { check(hipGetLastError()); }
#else
    inline void check(cudaError_t rc)
    {
        if (rc != cudaSuccess)
            throw std::runtime_error(cudaGetErrorString(rc));
    }
    inline void upload(ValType *dst, const ValType *src, IdxType bytes)
    {
        check(cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice));
    }
    inline void download(ValType *dst, const ValType *src, IdxType bytes)
    {
        check(cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost));
    }
    inline void check_launch() { check(cudaGetLastError()); }
#endif
}
