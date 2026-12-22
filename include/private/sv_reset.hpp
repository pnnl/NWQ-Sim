#pragma once

#include "../nwq_util.hpp"
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <random>
#include <stdexcept>
#include "measurement.hpp"
#include <functional>
#ifdef OMP_ENABLED
#include <omp.h>
#endif

namespace NWQSim::reset
{
    using measurement::Weights;
    struct Slice;

    // Backends supply their operations explicitly. In particular, the
    // caller's MPI_ENABLED setting cannot turn off a distributed reduction.
    struct Distribution
    {
        void (*local)(const std::function<void()> &);
        void (*sum)(Weights &);
        void (*decide)(IdxType *);
        void (*move)(const Slice &, IdxType, IdxType);
    };

    struct Device
    {
        void (*weights)(const ValType *, const ValType *, IdxType, IdxType, IdxType, IdxType, ValType *, double &, double &);
        void (*project)(ValType *, ValType *, IdxType, IdxType, IdxType, double, bool);
        void (*sibling)(ValType *, ValType *, IdxType, IdxType, IdxType, double, ValType *, bool);
        void (*download)(void *, const void *, IdxType);
        void (*upload)(void *, const void *, IdxType);
    };

    // A borrowed view for RESET only. No state or workspace is added to a simulator.
    struct Slice
    {
        ValType *real, *imag;
        IdxType size, rank;
        std::mt19937 &rng;
        bool parallel = false;
        const Distribution *distributed = nullptr;
        const Device *device = nullptr;
        ValType *scratch = nullptr, *spare = nullptr;
        ValType *host_real = nullptr, *host_imag = nullptr;

        template <class Operation>
        void local(Operation op) const
        {
            if (distributed)
                return distributed->local(op);
            op();
        }

        Weights weights(IdxType mask, IdxType selected) const
        {
            Weights w;
            const IdxType offset = rank * size;
            if (device)
                local([&] {
                    device->weights(real, imag, size, offset, mask, selected, scratch, w.other, w.selected);
                });
            else
            {
                double a = 0, b = 0;
#ifdef OMP_ENABLED
#pragma omp parallel if(parallel) reduction(+ : a, b)
#endif
                {
                    IdxType begin = 0, end = size;
#ifdef OMP_ENABLED
                    begin = size * omp_get_thread_num() / omp_get_num_threads();
                    end = size * (omp_get_thread_num() + 1) / omp_get_num_threads();
#endif
                    const auto part = measurement::weights(real + begin, imag + begin, end - begin,
                                                           offset + begin, mask, selected);
                    a += part.other;
                    b += part.selected;
                }
                w = {a, b};
            }
            if (distributed)
                distributed->sum(w);
            if (!(w.other + w.selected > 0) || !std::isfinite(w.other + w.selected))
                throw std::runtime_error("Invalid RESET probabilities");
            return w;
        }

        struct Split
        {
            IdxType ones;
            bool last_one;
        };

        // Conditional on the count, all assignments of the last shot are
        // exchangeable. Visit its child last to leave its trajectory live.
        Split split(IdxType shots, Weights w, std::mt19937 &stream) const
        {
            if (w.selected == 0)
                return {0, false};
            if (w.other == 0)
                return {shots, true};
            IdxType decision[2]{};
            // Every rank advances the same stream.
            // Broadcast the decision as well so the traversal cannot diverge.
            {
                // Draw the smaller population to avoid rounding p to one.
                const double p = std::min(w.selected, w.other) / (w.other + w.selected);
                const IdxType small = std::binomial_distribution<IdxType>(shots, p)(stream);
                const IdxType ones = w.selected <= w.other ? small : shots - small;
                decision[0] = ones;
                decision[1] = ones == shots ||
                    (ones && std::uniform_int_distribution<IdxType>(0, shots - 1)(stream) < ones);
            }
            if (distributed)
                distributed->decide(decision);
            return {decision[0], decision[1] != 0};
        }

        Split split(IdxType shots, Weights w) const { return split(shots, w, rng); }

        void reset_one(IdxType bit, std::mt19937 &stream, bool fidelity = false) const
        {
            const auto w = weights(bit, bit);
            if (!w.selected)
                return;
            if (fidelity && w.other && !pure_after(bit))
                throw std::invalid_argument("--fidelity has no unique pure reference after an entangled RESET");
            const bool one = split(1, w, stream).last_one;
            project(bit, one ? bit : 0, one ? w.selected : w.other);
        }

        // K_b = |0...0><b| on the masked wires, identity on all others.
        // A destination owns its source as well, so clearing cannot race a read.
        void project(IdxType mask, IdxType selected, double mass) const
        {
            if (!(mass > 0))
                throw std::runtime_error("Cannot project an empty RESET branch");
            if (distributed)
                distributed->move(*this, mask, selected);
            const bool keep = ((rank * size) & mask) == 0;
            mask &= size - 1;
            selected &= mask;
            const double scale = 1.0 / std::sqrt(mass);
            if (device)
            {
                local([&] { device->project(real, imag, size, mask, selected, scale, keep); });
                return;
            }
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
            if (device)
            {
                local([&] { device->sibling(real, imag, size, bit, selected, scale, spare, restore); });
                return;
            }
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
            if (device)
            {
                device->download(host_real, real, size * sizeof(ValType));
                device->download(host_imag, imag, size * sizeof(ValType));
                r = host_real;
                im = host_imag;
            }
            IdxType pivot = 0;
            double peak = 0, norm = 0;
            for (IdxType i = 0; i < size; ++i)
            {
                const double p = r[i] * r[i] + im[i] * im[i];
                norm += p;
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
            // Relative Frobenius residual, not a relative error at every
            // near-zero entry. Leave room for accumulated FP64 gate roundoff.
            constexpr double tol = 128 * std::numeric_limits<double>::epsilon();
            double residual = 0;
            for (IdxType i = 0; i < size; ++i)
            {
                const auto factor = z((i & mask) | (pivot & ~mask)) / z(pivot);
                const auto expected = factor * z((pivot & mask) | (i & ~mask));
                residual += std::norm(z(i) - expected);
            }
            return std::isfinite(norm) && residual <= tol * tol * norm;
        }
    };
}
