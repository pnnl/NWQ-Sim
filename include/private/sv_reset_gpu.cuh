#pragma once

#include "gpu_state.cuh"
#include "sv_reset.hpp"

namespace NWQSim::reset
{
    // RESET kernels are separate from the cooperative gate loop, so its
    // per-thread register allocation does not include the branch machinery.
    static __global__ void branch_sums(const ValType *real, const ValType *imag, IdxType n,
                                       IdxType offset, IdxType mask, IdxType bits, ValType *sums)
    {
        __shared__ ValType a[256], b[256];
        const int lane = threadIdx.x;
        double other = 0, selected = 0;
        for (IdxType i = blockIdx.x * blockDim.x + lane; i < n; i += gridDim.x * blockDim.x)
        {
            const double p = real[i] * real[i] + imag[i] * imag[i];
            if (((offset + i) & mask) == bits)
                selected += p;
            else
                other += p;
        }
        a[lane] = other;
        b[lane] = selected;
        for (int step = 128; step; step >>= 1)
        {
            __syncthreads();
            if (lane < step)
            {
                a[lane] += a[lane + step];
                b[lane] += b[lane + step];
            }
        }
        if (!lane)
        {
            sums[2 * blockIdx.x] = a[0];
            sums[2 * blockIdx.x + 1] = b[0];
        }
    }

    static __global__ void finish_sums(ValType *sums, int groups)
    {
        __shared__ ValType data[256];
        const int t = threadIdx.x;
        double value = 0;
        for (int i = t; i < 2 * groups; i += 256)
            value += sums[i];
        data[t] = value;
        for (int step = 128; step >= 2; step >>= 1)
        {
            __syncthreads();
            if (t < step)
                data[t] += data[t + step];
        }
        if (t < 2)
            sums[t] = data[t];
    }

    inline int reset_blocks(IdxType n)
    {
        return static_cast<int>(std::min<IdxType>(65535, (n + 255) / 256));
    }

    inline void gpu_weights(const ValType *real, const ValType *imag, IdxType n, IdxType offset,
                            IdxType mask, IdxType bits, ValType *scratch, double &a, double &b)
    {
        const int groups = reset_blocks(n);
        branch_sums<<<groups, 256>>>(real, imag, n, offset, mask, bits, scratch);
        gpu_state::check_launch();
        if (groups > 1)
        {
            finish_sums<<<1, 256>>>(scratch, groups);
            gpu_state::check_launch();
        }
        double mass[2];
        gpu_state::download(mass, scratch, sizeof(mass));
        a = mass[0];
        b = mass[1];
    }

    static __global__ void project_kernel(ValType *real, ValType *imag, IdxType n, IdxType mask,
                                          IdxType selected, double scale, bool keep)
    {
        for (IdxType i = blockIdx.x * blockDim.x + threadIdx.x; i < n; i += gridDim.x * blockDim.x)
        {
            if (keep && !(i & mask))
            {
                const IdxType src = i | selected;
                real[i] = real[src] * scale;
                imag[i] = imag[src] * scale;
                if (selected)
                    real[src] = imag[src] = 0;
            }
            else if (!keep || (i & mask) != selected)
                real[i] = imag[i] = 0;
        }
    }

    inline void gpu_project(ValType *real, ValType *imag, IdxType n, IdxType mask,
                            IdxType selected, double scale, bool keep)
    {
        project_kernel<<<reset_blocks(n), 256>>>(real, imag, n, mask, selected, scale, keep);
        gpu_state::check_launch();
    }

    static __global__ void sibling_kernel(ValType *real, ValType *imag, IdxType n, IdxType bit,
                                          IdxType selected, double scale, ValType *spare, bool restore)
    {
        for (IdxType j = blockIdx.x * blockDim.x + threadIdx.x; j < n / 2; j += gridDim.x * blockDim.x)
        {
            const IdxType i = j + (j & ~(bit - 1));
            if (restore)
            {
                real[i] = spare[j];
                imag[i] = spare[n / 2 + j];
                real[i | bit] = imag[i | bit] = 0;
            }
            else
            {
                spare[j] = real[i | selected] * scale;
                spare[n / 2 + j] = imag[i | selected] * scale;
            }
        }
    }

    inline void gpu_sibling(ValType *real, ValType *imag, IdxType n, IdxType bit,
                            IdxType selected, double scale, ValType *spare, bool restore)
    {
        sibling_kernel<<<reset_blocks(n / 2), 256>>>(real, imag, n, bit, selected, scale, spare, restore);
        gpu_state::check_launch();
    }

    inline const Device gpu{gpu_weights, gpu_project, gpu_sibling, gpu_state::download, gpu_state::upload};

    // A GPU sim() returns all measurement slots from this call. Segment
    // buffers are owned by the backend and may be replaced at every flush.
    template <class Simulator, class CircuitPtr>
    void gpu_trajectory(Simulator &state, const CircuitPtr &circuit, IdxType *&results)
    {
        std::vector<IdxType> values;
        state.sim_reset_trajectory(circuit, &values);
        if (results)
        {
#if defined(__HIPCC__) || defined(__HIP__)
            gpu_state::check(hipHostFree(results));
#else
            gpu_state::check(cudaFreeHost(results));
#endif
            results = nullptr;
        }
        if (values.empty())
            return;
        const size_t bytes = values.size() * sizeof(IdxType);
#if defined(__HIPCC__) || defined(__HIP__)
        gpu_state::check(hipHostMalloc(reinterpret_cast<void **>(&results), bytes));
#else
        gpu_state::check(cudaMallocHost(reinterpret_cast<void **>(&results), bytes));
#endif
        std::copy(values.begin(), values.end(), results);
    }
}
