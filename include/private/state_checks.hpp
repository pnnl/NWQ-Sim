#pragma once

#include <cmath>
#include <stdexcept>

namespace NWQSim::state_checks
{
    // Absolute FP64 diagnostics on unit-scale quantities. These are not
    // forward error bounds for circuits of arbitrary depth.
    constexpr double norm_tolerance = 1e-10;

    inline void readout_probability(double probability)
    {
        if (!(probability >= 0.0 && probability <= 1.0))
            throw std::invalid_argument("Readout probability must be finite and in [0,1]");
    }

    inline void depolarizing_parameter(double lambda, bool two_qubit)
    {
        // Checking only lambda < 0 let NaN and oversized values reach
        // sqrt(1 - (1 - 1/d^2) * lambda) for the identity Pauli.
        if (!(lambda >= 0.0 && lambda <= (two_qubit ? 16.0 / 15.0 : 4.0 / 3.0)))
            throw std::invalid_argument(two_qubit ? "Two-qubit depolarizing parameter must be in [0,16/15]"
                                                  : "One-qubit depolarizing parameter must be in [0,4/3]");
    }

    inline void duration(double time)
    {
        if (!std::isfinite(time) || time < 0.0)
            throw std::invalid_argument("Gate and readout durations must be finite and nonnegative");
    }

    inline void relaxation_time(double time)
    {
        // Positive infinity represents a vanishing decay rate.
        if (!(time > 0.0))
            throw std::invalid_argument("T1 and T2 must be positive");
    }

    inline void reset_masses(double other, double selected)
    {
        // The two disjoint sets exhaust the state. Allow the input norm
        // tolerance once more for evolution and summation roundoff.
        const double total = other + selected;
        if (other < 0 || selected < 0 || !std::isfinite(total) ||
            std::abs(total - 1.0) > 2 * norm_tolerance)
            throw std::runtime_error("Invalid RESET probabilities: expected nonnegative masses with finite sum near one");
    }

    inline double fidelity(double real, double imaginary = 0)
    {
        // For positive rho, <psi|rho|psi> <= ||psi||^2 tr(rho).
        // File input can put both factors at 1 + e, giving 1 + 2e + e^2.
        // Use 4e for the range check to also allow FP64 accumulation error.
        constexpr double tolerance = 4 * norm_tolerance;
        if (!std::isfinite(real) || real < -tolerance || real > 1.0 + tolerance)
            throw std::runtime_error("Invalid fidelity: expected a finite real value in [0,1] within tolerance");
        // Hermiticity makes the global imaginary component zero. Keep
        // the original CPU absolute tolerance for this cancellation.
        if (!std::isfinite(imaginary) || std::abs(imaginary) > norm_tolerance)
            throw std::runtime_error("Invalid fidelity: nonfinite or excessive imaginary residual");
        return real;
    }
}
