#pragma once

#include "../nwq_util.hpp"
#include <algorithm>
#include <cmath>

namespace NWQSim::measurement
{
    // Keep a small occupied branch even when the other mass rounds to one.
    struct Weights
    {
        double other = 0;
        double selected = 0;

        bool draw(double u) const
        {
            return selected > 0 && (other == 0 || u * (other + selected) < selected);
        }
    };

    struct Sum
    {
        double value = 0, correction = 0;
        void add(double block)
        {
            const double y = block - correction;
            const double next = value + y;
            correction = (next - value) - y;
            value = next;
        }
    };

    // Each partial sum contains at most 256 nonnegative terms. Compensate
    // between blocks, as for the input state norm. No extra state pass.
    inline Weights weights(const ValType *real, const ValType *imag, IdxType size,
                           IdxType offset, IdxType mask, IdxType selected)
    {
        Sum a, b;
        for (IdxType start = 0; start < size; start += 256)
        {
            const IdxType end = std::min(size, start + 256);
            double x = 0, y = 0;
            for (IdxType i = start; i < end; ++i)
            {
                const double p = real[i] * real[i] + imag[i] * imag[i];
                if (((offset + i) & mask) == selected)
                    y += p;
                else
                    x += p;
            }
            a.add(x);
            b.add(y);
        }
        return {a.value, b.value};
    }

    // A single measured bit alternates contiguous runs. Reduce independent
    // lanes so vectorization does not need fast-math or a second read.
    inline Weights bit_weights(const ValType *real, const ValType *imag, IdxType size,
                               IdxType offset, IdxType bit)
    {
        Sum zero, one;
        for (IdxType start = 0; start < size;)
        {
            const IdxType pos = offset + start;
            if (bit < 8 && !(pos & 15) && size - start >= 16)
            {
                const IdxType end = start + std::min<IdxType>(256, (size - start) & ~IdxType{15});
                double lane[16]{};
                for (; start < end; start += 16)
                    for (int j = 0; j < 16; ++j)
                    {
                        const double x = real[start + j], y = imag[start + j];
                        lane[j] += x * x + y * y;
                    }
                double a = 0, b = 0;
                for (int j = 0; j < 16; ++j)
                    ((j & bit) ? b : a) += lane[j];
                zero.add(a);
                one.add(b);
            }
            else
            {
                const IdxType end = start + std::min({bit - (pos & (bit - 1)), size - start, IdxType{256}});
                double lane[4]{};
                for (; start + 4 <= end; start += 4)
                    for (int j = 0; j < 4; ++j)
                    {
                        const double x = real[start + j], y = imag[start + j];
                        lane[j] += x * x + y * y;
                    }
                double total = (lane[0] + lane[1]) + (lane[2] + lane[3]);
                for (; start < end; ++start)
                    total += real[start] * real[start] + imag[start] * imag[start];
                ((pos & bit) ? one : zero).add(total);
            }
        }
        return {zero.value, one.value};
    }

    inline void collapse(ValType *real, ValType *imag, IdxType size, IdxType offset,
                         IdxType mask, bool one, double factor)
    {
        if (mask < 8)
        {
            const double a = one ? 0.0 : factor, b = one ? factor : 0.0;
            double scales[8];
            for (int j = 0; j < 8; ++j)
                scales[j] = ((offset + j) & mask) ? b : a;
            IdxType i = 0;
            for (; i + 8 <= size; i += 8)
                for (int j = 0; j < 8; ++j)
                {
                    real[i + j] *= scales[j];
                    imag[i + j] *= scales[j];
                }
            for (; i < size; ++i)
            {
                real[i] *= scales[i & 7];
                imag[i] *= scales[i & 7];
            }
            return;
        }
        for (IdxType i = 0; i < size;)
        {
            const IdxType end = std::min(size, i + mask - ((offset + i) & (mask - 1)));
            if (bool((offset + i) & mask) == one)
                for (; i < end; ++i)
                {
                    real[i] *= factor;
                    imag[i] *= factor;
                }
            else
            {
                std::fill(real + i, real + end, 0.0);
                std::fill(imag + i, imag + end, 0.0);
                i = end;
            }
        }
    }

#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
    // Both roots remain in the existing scratch plane at indices 0 and
    // mask. No second kernel or second pass over the state is needed.
    template <class Grid>
    __device__ inline void reduce_pair(Grid grid, ValType *mass, IdxType n,
                                        IdxType mask, IdxType tid, IdxType stride)
    {
        grid.sync();
        for (IdxType k = n / 2; k; k >>= 1)
        {
            if (k == mask)
                continue;
            const IdxType work = k < mask ? 2 * k : k;
            for (IdxType j = tid; j < work; j += stride)
            {
                const IdxType i = j < k ? j : mask + j - k;
                mass[i] += mass[i + k];
            }
            grid.sync();
        }
    }
#endif
}
