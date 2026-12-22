#pragma once

#include "../nwq_util.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <random>
#include <stdexcept>
#if defined(MPI_ENABLED) || defined(CUDA_MPI_ENABLED)
#include "mpi_state_io.hpp"
#endif
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
#include "sv_reset_gpu.cuh"
#endif

namespace NWQSim::reset
{
    struct Weights
    {
        double other = 0;
        double selected = 0;
    };

    // A borrowed view for RESET only. No state or workspace is added to a simulator.
    struct Slice
    {
        ValType *real, *imag;
        IdxType size, rank;
        std::mt19937 &rng;
        bool parallel = false, distributed = false, device = false;
        ValType *scratch = nullptr, *spare = nullptr;
        ValType *host_real = nullptr, *host_imag = nullptr;

        template <class Operation>
        void local(Operation op) const
        {
#if defined(MPI_ENABLED) || defined(CUDA_MPI_ENABLED)
            if (distributed)
                return state_io::collective(MPI_COMM_WORLD, op);
#endif
            op();
        }

        // Keep both sums. Subtraction from 1 loses a small but nonzero branch.
        Weights weights(IdxType mask, IdxType selected) const
        {
            double a = 0, b = 0;
            const IdxType offset = rank * size;
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
            if (device)
            {
                local([&] { gpu_weights(real, imag, size, offset, mask, selected, scratch, a, b); });
            }
            else
#endif
            {
#ifdef OMP_ENABLED
#pragma omp parallel for if(parallel) reduction(+ : a, b) schedule(static)
#endif
                for (IdxType i = 0; i < size; ++i)
                {
                    const double p = real[i] * real[i] + imag[i] * imag[i];
                    if (((offset + i) & mask) == selected)
                        b += p;
                    else
                        a += p;
                }
            }
#if defined(MPI_ENABLED) || defined(CUDA_MPI_ENABLED)
            if (distributed)
            {
                double p[] = {a, b};
                MPI_Allreduce(MPI_IN_PLACE, p, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
                a = p[0];
                b = p[1];
            }
#endif
            if (!(a + b > 0) || !std::isfinite(a + b))
                throw std::runtime_error("Invalid RESET probabilities");
            return {a, b};
        }

        struct Split
        {
            IdxType ones;
            bool last_one;
        };

        // Conditional on the count, all assignments of the last shot are
        // exchangeable. Visit its child last to leave its trajectory live.
        Split split(IdxType shots, Weights w) const
        {
            if (w.selected == 0)
                return {0, false};
            if (w.other == 0)
                return {shots, true};
            IdxType decision[2]{};
            // Every rank advances the same generator used by distributed MA.
            // Broadcast the decision as well so the traversal cannot diverge.
            {
                // Draw the smaller population to avoid rounding p to one.
                const double p = std::min(w.selected, w.other) / (w.other + w.selected);
                const IdxType small = std::binomial_distribution<IdxType>(shots, p)(rng);
                const IdxType ones = w.selected <= w.other ? small : shots - small;
                decision[0] = ones;
                decision[1] = ones == shots ||
                    (ones && std::uniform_int_distribution<IdxType>(0, shots - 1)(rng) < ones);
            }
#if defined(MPI_ENABLED) || defined(CUDA_MPI_ENABLED)
            if (distributed)
                MPI_Bcast(decision, 2, MPI_LONG_LONG, 0, MPI_COMM_WORLD);
#endif
            return {decision[0], decision[1] != 0};
        }

        // Move only selected remote ranks to their zero-bit partners. Local
        // projection follows the exchange. GPU staging needs no GPU-aware MPI.
        void move_ranks(IdxType mask, IdxType selected) const
        {
#if defined(MPI_ENABLED) || defined(CUDA_MPI_ENABLED)
            const IdxType high = mask / size, source = selected / size;
            if (!source)
                return;
            const bool sends = (rank & high) == source;
            const bool receives = (rank & high) == 0;
            ValType *planes[] = {real, imag};
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
            if (device)
            {
                planes[0] = host_real;
                planes[1] = host_imag;
                local([&] {
                    if (sends)
                    {
                        gpu_state::download(host_real, real, size * sizeof(ValType));
                        gpu_state::download(host_imag, imag, size * sizeof(ValType));
                    }
                });
            }
#endif
            const int peer = static_cast<int>(rank ^ source);
            for (auto plane : planes)
                for (IdxType pos = 0; pos < size; pos += IdxType{1} << 27)
                {
                    const int n = static_cast<int>(std::min(size - pos, IdxType{1} << 27));
                    if (sends)
                        MPI_Send(plane + pos, n, MPI_DOUBLE, peer, 0, MPI_COMM_WORLD);
                    if (receives)
                        MPI_Recv(plane + pos, n, MPI_DOUBLE, peer, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                }
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
            if (device)
                local([&] {
                    if (receives)
                    {
                        gpu_state::upload(real, host_real, size * sizeof(ValType));
                        gpu_state::upload(imag, host_imag, size * sizeof(ValType));
                    }
                });
#endif
#endif
        }

        // K_b = |0...0><b| on the masked wires, identity on all others.
        // A destination owns its source as well, so clearing cannot race a read.
        void project(IdxType mask, IdxType selected, double mass) const
        {
            if (!(mass > 0))
                throw std::runtime_error("Cannot project an empty RESET branch");
            if (distributed)
                move_ranks(mask, selected);
            const bool keep = ((rank * size) & mask) == 0;
            mask &= size - 1;
            selected &= mask;
            const double scale = 1.0 / std::sqrt(mass);
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
            if (device)
            {
                local([&] { gpu_project(real, imag, size, mask, selected, scale, keep); });
                return;
            }
#endif
#ifdef OMP_ENABLED
#pragma omp parallel for if(parallel) schedule(static)
#endif
            for (IdxType i = 0; i < size; ++i)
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

        // A single free plane holds both components of one half-vector.
        // Only used for local bits when the first suffix leaves spare untouched.
        void sibling(IdxType bit, IdxType selected, double mass, bool restore) const
        {
            const double scale = 1.0 / std::sqrt(mass);
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
            if (device)
            {
                local([&] { gpu_sibling(real, imag, size, bit, selected, scale, spare, restore); });
                return;
            }
#endif
            for (IdxType j = 0; j < size / 2; ++j)
            {
                const IdxType i = j + (j & ~(bit - 1));
                if (restore)
                {
                    real[i] = spare[j];
                    imag[i] = spare[size / 2 + j];
                    real[i | bit] = imag[i | bit] = 0;
                }
                else
                {
                    spare[j] = real[i | selected] * scale;
                    spare[size / 2 + j] = imag[i | selected] * scale;
                }
            }
        }

        // The ideal --fidelity reference is single-device. Across the
        // partition (erased, retained), a pure remainder requires rank one:
        // A[i,j] = A[i,c] A[r,j] / A[r,c]. Pivot at the largest amplitude.
        bool pure_after(IdxType mask) const
        {
            if (distributed)
                throw std::logic_error("RESET fidelity requires a single-device reference");
            const ValType *r = real, *im = imag;
#if defined(__CUDACC__) || defined(__HIPCC__) || defined(__HIP__)
            if (device)
            {
                gpu_state::download(host_real, real, size * sizeof(ValType));
                gpu_state::download(host_imag, imag, size * sizeof(ValType));
                r = host_real;
                im = host_imag;
            }
#endif
            IdxType pivot = 0;
            double peak = 0;
            for (IdxType i = 0; i < size; ++i)
            {
                const double p = r[i] * r[i] + im[i] * im[i];
                if (p > peak)
                {
                    peak = p;
                    pivot = i;
                }
            }
            using Complex = std::complex<double>;
            auto z = [&](IdxType i) { return Complex(r[i], im[i]); };
            if (!peak)
                return false;
            // Compare each amplitude at its own scale. Allow roundoff in
            // complex division and multiplication (a few operations per
            // component), without hiding small nonzero orthogonal branches.
            constexpr double tol = 32 * std::numeric_limits<double>::epsilon();
            for (IdxType i = 0; i < size; ++i)
            {
                const auto factor = z((i & mask) | (pivot & ~mask)) / z(pivot);
                const auto expected = factor * z((pivot & mask) | (i & ~mask));
                if (std::abs(z(i) - expected) > tol * std::max(std::abs(z(i)), std::abs(expected)))
                    return false;
            }
            return true;
        }
    };
}
