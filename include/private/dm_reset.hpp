#pragma once

#include "../nwq_util.hpp"

namespace NWQSim
{
    // Insert a zero at bit q, leaving the other bits in their original order.
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
    __host__ __device__
#endif
    inline IdxType insert_zero(IdxType index, IdxType q)
    {
        return index + (index & ~((IdxType{1} << q) - 1));
    }

    // K_b = |0><b| on q. Summing K_b rho K_b† over b=0,1 adds
    // the 11 block to 00. One worker owns all four entries, including
    // coherences between distinct basis states of the remaining wires.
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
    __host__ __device__
#endif
    inline void reset_block(ValType *real, ValType *imag, IdxType group, IdxType q, IdxType n)
    {
        const IdxType col = IdxType{1} << q, row = col << n;
        const IdxType base = insert_zero(insert_zero(group, q), q + n);
        const IdxType both = base | row | col;
        real[base] += real[both];
        imag[base] += imag[both];
        real[base | col] = real[base | row] = real[both] = 0;
        imag[base | col] = imag[base | row] = imag[both] = 0;
    }
}
