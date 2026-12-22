#pragma once

#include "state_io.hpp"
#include <algorithm>
#include <exception>
#include <mpi.h>

namespace NWQSim::state_io
{
    // A rank that failed its local read or device copy must not leave its peers
    // waiting in the next collective. Only the failure flag needs to travel.
    template <class Operation>
    inline void collective(MPI_Comm comm, Operation operation)
    {
        std::exception_ptr error;
        try
        {
            operation();
        }
        catch (...)
        {
            error = std::current_exception();
        }
        int failed = error != nullptr;
        MPI_Allreduce(MPI_IN_PLACE, &failed, 1, MPI_INT, MPI_LOR, comm);
        if (error)
            std::rethrow_exception(error);
        if (failed)
            throw std::runtime_error("State operation failed on another MPI rank");
    }

    inline void check_file(int status, const std::string &path)
    {
        if (status == MPI_SUCCESS)
            return;
        char message[MPI_MAX_ERROR_STRING];
        int length;
        MPI_Error_string(status, message, &length);
        throw std::runtime_error("MPI-IO failed for " + path + ": " + std::string(message, length));
    }

    inline void write_distributed(MPI_Comm comm, const std::string &path,
                                  const ValType *real, const ValType *imag,
                                  IdxType plane_bytes, IdxType local_bytes, IdxType rank)
    {
        MPI_File file;
        collective(comm, [&] {
            check_file(MPI_File_open(comm, path.c_str(), MPI_MODE_CREATE | MPI_MODE_WRONLY,
                                     MPI_INFO_NULL, &file), path);
        });
        try
        {
            collective(comm, [&] { check_file(MPI_File_set_size(file, 2 * plane_bytes), path); });
        }
        catch (...)
        {
            MPI_File_close(&file);
            throw;
        }

        // Default file view is MPI_BYTE. Keep chunks aligned and below the MPI-3
        // int count limit. Equal rank slices give every rank the same call count.
        constexpr IdxType chunk_bytes = IdxType{1} << 30;
        const MPI_Offset offset = rank * local_bytes;
        int error = MPI_SUCCESS;
        auto write_part = [&](const ValType *values, MPI_Offset base)
        {
            const char *bytes = reinterpret_cast<const char *>(values);
            for (IdxType pos = 0; pos < local_bytes; pos += chunk_bytes)
            {
                // Finish the collective sequence even after a local error. No
                // additional global synchronization is needed for each chunk.
                const int count = error == MPI_SUCCESS
                    ? static_cast<int>(std::min(chunk_bytes, local_bytes - pos)) : 0;
                MPI_Status status;
                int rc = MPI_File_write_at_all(file, base + pos, bytes + pos, count, MPI_BYTE, &status);
                if (error != MPI_SUCCESS)
                    continue;
                error = rc;
                if (error == MPI_SUCCESS)
                {
                    int written;
                    error = MPI_Get_count(&status, MPI_BYTE, &written);
                    if (error == MPI_SUCCESS && written != count)
                        error = MPI_ERR_IO;
                }
            }
        };
        write_part(real, offset);
        write_part(imag, plane_bytes + offset);
        int close_status = MPI_File_close(&file);
        collective(comm, [&] { check_file(error == MPI_SUCCESS ? close_status : error, path); });
    }
}
