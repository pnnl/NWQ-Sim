#pragma once

#include "gpu_state.cuh"

namespace NWQSim::gpu_state
{
    constexpr int threads = 256;
    inline int blocks(IdxType elements)
    {
        // Grid-stride loops cover the entire local slice, including large DMs.
        return static_cast<int>(std::min<IdxType>((elements + threads - 1) / threads, 65535));
    }

    // As in DM_CPU, row-major rho[r,c] = psi[r] * conj(psi[c]).
    // Only the lookup into psi uses global indices. The DM stays distributed.
    static __global__ void projector(ValType *real, ValType *imag, const ValType *vr,
                                     const ValType *vi, IdxType n, IdxType offset, IdxType count)
    {
        const IdxType mask = (IdxType{1} << n) - 1;
        for (IdxType i = blockIdx.x * blockDim.x + threadIdx.x; i < count; i += gridDim.x * blockDim.x)
        {
            const IdxType r = (offset + i) >> n, c = (offset + i) & mask;
            real[i] = vr[r] * vr[c] + vi[r] * vi[c];
            imag[i] = vi[r] * vr[c] - vr[r] * vi[c];
        }
    }

    inline void from_vector(ValType *real, ValType *imag, const ValType *vr, const ValType *vi,
                            IdxType n, IdxType offset, IdxType count)
    {
        projector<<<blocks(count), threads>>>(real, imag, vr, vi, n, offset, count);
        check_launch();
    }

    // Qobj prints only the diagonal. Pack the rows owned by this rank
    // into the existing measurement buffers before transferring to the host.
    static __global__ void diagonal(const ValType *real, const ValType *imag,
                                    ValType *out_real, ValType *out_imag,
                                    IdxType width, IdxType first_row, IdxType rows)
    {
        for (IdxType i = blockIdx.x * blockDim.x + threadIdx.x; i < rows; i += gridDim.x * blockDim.x)
        {
            const IdxType index = i * width + first_row + i;
            out_real[i] = real[index];
            out_imag[i] = imag[index];
        }
    }

    inline void download_diagonal(const ValType *real, const ValType *imag,
                                  ValType *tmp_real, ValType *tmp_imag,
                                  ValType *host_real, ValType *host_imag,
                                  IdxType width, IdxType first_row, IdxType rows)
    {
        diagonal<<<blocks(rows), threads>>>(real, imag, tmp_real, tmp_imag, width, first_row, rows);
        check_launch();
        download(host_real, tmp_real, rows * sizeof(ValType));
        download(host_imag, tmp_imag, rows * sizeof(ValType));
    }

    // A local row partition need not have a real overlap, even for a
    // Hermitian DM. Only check a completed, globally reduced result.
#ifdef NWQSIM_DEBUG_BUILD
    constexpr int fidelity_width = 2;
#else
    constexpr int fidelity_width = 1;
#endif

    struct FidelitySum
    {
        ValType values[fidelity_width];

        ValType checked() const
        {
            if constexpr (fidelity_width == 2)
                return state_checks::fidelity(values[0], values[1]);
            return state_checks::fidelity(values[0]);
        }
    };

    // Each block writes one interleaved partial. A second launch reduces
    // exactly those entries. Release uses one double throughout.
    static __device__ void reduce_block(FidelitySum sum, ValType *out)
    {
        __shared__ ValType part[fidelity_width][threads];
        const unsigned int t = threadIdx.x;
        for (int j = 0; j < fidelity_width; ++j)
            part[j][t] = sum.values[j];
        for (int step = threads / 2; step > 0; step /= 2)
        {
            __syncthreads();
            if (t < step)
                for (int j = 0; j < fidelity_width; ++j)
                    part[j][t] += part[j][t + step];
        }
        if (t == 0)
            for (int j = 0; j < fidelity_width; ++j)
                out[blockIdx.x * fidelity_width + j] = part[j][0];
    }

    static __global__ void fidelity_parts(const ValType *real, const ValType *imag,
                                          const ValType *vr, const ValType *vi, IdxType n,
                                          IdxType offset, IdxType count, ValType *out)
    {
        const IdxType mask = (IdxType{1} << n) - 1;
        FidelitySum sum{};
        for (IdxType i = blockIdx.x * blockDim.x + threadIdx.x; i < count; i += gridDim.x * blockDim.x)
        {
            // conj(psi[r]) * rho[r,c] * psi[c], summed over local entries.
            const IdxType r = (offset + i) >> n, c = (offset + i) & mask;
            const ValType x = real[i] * vr[c] - imag[i] * vi[c];
            const ValType y = imag[i] * vr[c] + real[i] * vi[c];
            sum.values[0] += vr[r] * x + vi[r] * y;
            if constexpr (fidelity_width == 2)
                sum.values[1] += vr[r] * y - vi[r] * x;
        }
        reduce_block(sum, out);
    }

    static __global__ void finish_fidelity(ValType *parts, int count)
    {
        FidelitySum sum{};
        for (int i = threadIdx.x; i < count; i += threads)
            for (int j = 0; j < fidelity_width; ++j)
                sum.values[j] += parts[i * fidelity_width + j];
        reduce_block(sum, parts);
    }

    inline FidelitySum local_fidelity(const ValType *real, const ValType *imag,
                                      const ValType *vr, const ValType *vi, IdxType n,
                                      IdxType offset, IdxType count, ValType *scratch)
    {
        const int groups = blocks(count);
        fidelity_parts<<<groups, threads>>>(real, imag, vr, vi, n, offset, count, scratch);
        check_launch();
        if (groups > 1)
        {
            finish_fidelity<<<1, threads>>>(scratch, groups);
            check_launch();
        }
        FidelitySum result;
        download(result.values, scratch, sizeof(result.values));
        return result;
    }
}
