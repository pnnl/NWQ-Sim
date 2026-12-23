#pragma once

#include "sv_reset.hpp"
#include "mpi_state_io.hpp"

namespace NWQSim::reset
{
    inline void move_ranks(const Slice &s, IdxType mask, IdxType selected)
    {
        const IdxType high = mask / s.size, source = selected / s.size;
        if (!source)
            return;
        const bool sends = (s.rank & high) == source;
        const bool receives = (s.rank & high) == 0;
        const int peer = static_cast<int>(s.rank ^ source);
        // The persistent host planes belong to save_state(). Use one bounded
        // staging buffer, also independent of the sibling and device scratch.
        const IdxType chunk = std::min(s.size, s.device ? IdxType{1} << 19 : IdxType{1} << 27);
        std::vector<ValType> staging;
        if (s.device)
            s.local([&] {
                if (sends || receives)
                    staging.resize(chunk);
            });
        for (auto plane : {s.real, s.imag})
            for (IdxType pos = 0; pos < s.size; pos += chunk)
            {
                const int n = static_cast<int>(std::min(s.size - pos, chunk));
                auto *buffer = s.device ? staging.data() : plane + pos;
                if (s.device)
                    s.local([&] {
                        if (sends)
                            s.device->download(buffer, plane + pos, n * sizeof(ValType));
                    });
                if (sends)
                    MPI_Send(buffer, n, MPI_DOUBLE, peer, 0, MPI_COMM_WORLD);
                if (receives)
                    MPI_Recv(buffer, n, MPI_DOUBLE, peer, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                if (s.device)
                    s.local([&] {
                        if (receives)
                            s.device->upload(plane + pos, buffer, n * sizeof(ValType));
                    });
            }
    }

    inline const Distribution mpi{
        [](const std::function<void()> &op) { state_io::collective(MPI_COMM_WORLD, op); },
        [](Weights &w) {
            double p[] = {w.other, w.selected};
            MPI_Allreduce(MPI_IN_PLACE, p, 2, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            w = {p[0], p[1]};
        },
        [](IdxType *decision) { MPI_Bcast(decision, 2, MPI_LONG_LONG, 0, MPI_COMM_WORLD); },
        move_ranks};
}
