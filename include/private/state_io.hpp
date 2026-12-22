#pragma once

#include "../nwq_util.hpp"
#include <fstream>
#include <stdexcept>
#include <string>

namespace NWQSim::state_io
{
    // The file holds two equal planes of native doubles, real then imaginary.
    // Validate the extent before filling either buffer, without scanning the data.
    inline void read_slice(const std::string &path, ValType *real, ValType *imag,
                           IdxType plane_bytes, IdxType offset, IdxType local_bytes)
    {
        std::ifstream in(path, std::ios::binary | std::ios::ate);
        if (!in)
            throw std::runtime_error("Cannot open initial state " + path);
        const std::streamoff size = in.tellg();
        if (size != 2 * plane_bytes)
            throw std::runtime_error("Invalid initial state " + path + ": expected " +
                                     std::to_string(2 * plane_bytes) + " bytes, got " + std::to_string(size));

        in.seekg(offset);
        in.read(reinterpret_cast<char *>(real), local_bytes);
        if (plane_bytes != local_bytes)
            in.seekg(plane_bytes + offset);
        in.read(reinterpret_cast<char *>(imag), local_bytes);
        if (!in)
            throw std::runtime_error("Failed to read initial state " + path);
    }

    inline void read(const std::string &path, ValType *real, ValType *imag, IdxType plane_bytes)
    {
        read_slice(path, real, imag, plane_bytes, 0, plane_bytes);
    }

    inline void write(const std::string &path, const ValType *real, const ValType *imag, IdxType plane_bytes)
    {
        std::ofstream out(path, std::ios::binary);
        if (!out)
            throw std::runtime_error("Cannot open state output " + path);
        out.write(reinterpret_cast<const char *>(real), plane_bytes);
        out.write(reinterpret_cast<const char *>(imag), plane_bytes);
        out.close(); // Includes errors flushing buffered data.
        if (!out)
            throw std::runtime_error("Failed to write state " + path);
    }
}
