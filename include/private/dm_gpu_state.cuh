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

    // Each block produces one partial sum, even for a short final block.
    // The second launch reads exactly these sums, never padded workspace.
    static __device__ void reduce_block(ValType sum, ValType *out)
    {
        __shared__ ValType part[threads];
        const unsigned int t = threadIdx.x;
        part[t] = sum;
        for (int step = threads / 2; step > 0; step /= 2)
        {
            __syncthreads();
            if (t < step)
                part[t] += part[t + step];
        }
        if (t == 0)
            out[blockIdx.x] = part[0];
    }

    static __global__ void fidelity_parts(const ValType *real, const ValType *imag,
                                         const ValType *vr, const ValType *vi, IdxType n,
                                         IdxType offset, IdxType count, ValType *out)
    {
        const IdxType mask = (IdxType{1} << n) - 1;
        ValType sum = 0;
        for (IdxType i = blockIdx.x * blockDim.x + threadIdx.x; i < count; i += gridDim.x * blockDim.x)
        {
            // Re(conj(psi[r]) * rho[r,c] * psi[c]), summed over local entries.
            const IdxType r = (offset + i) >> n, c = (offset + i) & mask;
            sum += vr[r] * (real[i] * vr[c] - imag[i] * vi[c])
                 + vi[r] * (imag[i] * vr[c] + real[i] * vi[c]);
        }
        reduce_block(sum, out);
    }

    static __global__ void finish_fidelity(ValType *parts, int count)
    {
        ValType sum = 0;
        for (int i = threadIdx.x; i < count; i += threads)
            sum += parts[i];
        reduce_block(sum, parts);
    }

    inline ValType fidelity(const ValType *real, const ValType *imag,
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
        ValType result;
        download(&result, scratch, sizeof(result));
        return result;
    }
}
