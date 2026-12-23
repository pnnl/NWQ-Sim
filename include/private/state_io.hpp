#pragma once

#include "../nwq_util.hpp"
#include "state_checks.hpp"
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

namespace NWQSim::state_io
{
    // The input is two planes of native doubles. Check the byte arithmetic
    // before shifting or allocating, including the signed stream offset.
    inline IdxType plane_size(IdxType qubits, bool density_matrix)
    {
        constexpr int max_bits = std::numeric_limits<IdxType>::digits - 5;
        const int bits_per_qubit = density_matrix ? 2 : 1;
        if (qubits < 1 || qubits > max_bits / bits_per_qubit)
            throw std::invalid_argument("Qubit count outside the representable state size");
        return (IdxType{1} << (qubits * bits_per_qubit)) * sizeof(ValType);
    }

    inline std::ifstream open_input(const std::string &path, IdxType plane_bytes)
    {
        std::ifstream in(path, std::ios::binary | std::ios::ate);
        if (!in)
            throw std::runtime_error("Cannot open initial state " + path);
        const std::streamoff size = in.tellg();
        if (size != 2 * plane_bytes)
            throw std::runtime_error("Invalid initial state " + path + ": expected " +
                                     std::to_string(2 * plane_bytes) + " bytes, got " + std::to_string(size));

        return in;
    }

    inline void read_slice(const std::string &path, ValType *real, ValType *imag,
                           IdxType plane_bytes, IdxType offset, IdxType local_bytes)
    {
        auto in = open_input(path, plane_bytes);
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

    // Sum nonnegative |psi[k]|^2 in short blocks with compensated accumulation
    // between blocks. The 256-term inner sum incurs about 256 eps relative
    // roundoff for normal doubles, well below the input tolerance of 1e-10.
    inline double norm_squared(const ValType *real, const ValType *imag, IdxType bytes)
    {
        const IdxType n = bytes / sizeof(ValType);
        double sum = 0, correction = 0;
        for (IdxType start = 0; start < n; start += 256)
        {
            double block = 0;
            for (IdxType i = start; i < n && i < start + 256; ++i)
                block += real[i] * real[i] + imag[i] * imag[i];
            const double y = block - correction;
            const double next = sum + y;
            correction = (next - sum) - y;
            sum = next;
        }
        return sum;
    }

    inline void check_norm(const std::string &path, double norm)
    {
        if (!std::isfinite(norm) || std::abs(norm - 1.0) > state_checks::norm_tolerance)
            throw std::runtime_error("Invalid statevector " + path +
                                     ": expected finite squared norm 1 within 1e-10");
    }

    inline void read_vector(const std::string &path, ValType *real, ValType *imag, IdxType plane_bytes)
    {
        read(path, real, imag, plane_bytes);
        check_norm(path, norm_squared(real, imag, plane_bytes));
    }

    inline void print_amplitudes(const ValType *real, const ValType *imag, IdxType n)
    {
        for (IdxType i = 0; i < n; ++i)
            std::printf("%.17g+%.17gj, ", real[i], imag[i]);
    }

    inline void print_vector(const ValType *real, const ValType *imag, IdxType n)
    {
        std::printf("\nstate_vector=[");
        print_amplitudes(real, imag, n);
        std::printf("]\n");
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
