#pragma once

#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "core/circuit.hpp"

namespace vqe::parameter_file {

inline constexpr std::string_view marker = "# NWQ-Sim Pauli rotation convention:";
inline constexpr std::string_view current = "current";

// The CSV writer places the marker after the last number. ADAPT stores it in
// the iteration it describes, so appending a new iteration preserves old ones.
inline bool take_current_marker(std::string& line) {
  const auto pos = line.find(marker);
  if (pos == std::string::npos) return false;
  const std::string value = line.substr(pos + marker.size());
  const auto first = value.find_first_not_of(" \t\r");
  const auto last = value.find_last_not_of(" \t\r");
  if (first == std::string::npos || value.substr(first, last - first + 1) != current) {
    throw std::invalid_argument("unknown NWQ-Sim Pauli rotation convention: " + value);
  }
  line.erase(pos);
  return true;
}

inline void convert_legacy(const circuit& circ, std::vector<double>& parameters) {
  // The old rotation used P* (entrywise complex conjugation) in place of P.
  // P* = (-1)^number_of_Y P. Each gate angle is a linear combination of
  // parameters. Negating each odd-Y coefficient's parameter once reproduces
  // the old angle if all gates using that parameter require the same sign.
  std::vector<int> signs(parameters.size());
  for (const auto& gate : circ.gates()) {
    if (!gate.parametrized || gate.qubits.empty() || gate.expression.scale == 0.) continue;
    const bool odd = gate.kind == gate_kind::pauli_rotation &&
                     __builtin_parityll(gate.pauli.x_mask & gate.pauli.z_mask);
    const int sign = odd ? -1 : 1;
    for (const auto& term : gate.expression.terms) {
      if (term.coefficient == 0. || parameters.at(term.parameter_index) == 0.) continue;
      int& previous = signs[term.parameter_index];
      if (previous != 0 && previous != sign) {
        throw std::invalid_argument("cannot convert legacy parameter " + std::to_string(term.parameter_index) +
          " by a sign change: it controls rotations with different Y parities");
      }
      previous = sign;
    }
  }
  for (std::size_t i = 0; i < parameters.size(); ++i) {
    if (signs[i] == -1) parameters[i] = -parameters[i];
  }
}

// Brings values read from a parameter file or checkpoint to the current convention.
// CUDA and HIP builds that include PR 43 but predate PR 49 applied exp(-i theta P)
// for each Pauli rotation on the GPU, where the CPU applies exp(-i theta P/2). Every
// gate angle is linear in the parameters with no offset, so doubling the values a
// GPU run of those builds saved reproduces its rotations. An unmarked file does not
// record its backend, so the caller states that origin with legacy_gpu_scale.
inline void convert_loaded(const circuit& circ, std::vector<double>& parameters, bool marked_current,
                           bool legacy_gpu_scale, bool warn_gpu_origin, const std::string& source) {
  if (marked_current) {
    if (legacy_gpu_scale) {
      throw std::invalid_argument("--legacy-gpu-scale applies only to unmarked values, but " + source +
                                  " is marked with the current rotation convention");
    }
    return;
  }
  if (legacy_gpu_scale) {
    for (const auto& gate : circ.gates()) {
      if (gate.parametrized && gate.kind != gate_kind::pauli_rotation) {
        throw std::invalid_argument("--legacy-gpu-scale requires parameters that control only Pauli rotations");
      }
    }
    for (double& value : parameters) value *= 2.;
  } else if (warn_gpu_origin) {
    std::cerr << "[warning] " << source << " has no NWQ-Sim Pauli rotation convention marker. If a GPU run of a "
              << "CUDA or HIP build that includes PR 43 but predates PR 49 saved it, rerun with "
              << "--legacy-gpu-scale to double its values." << std::endl;
  }
  convert_legacy(circ, parameters);
}

}  // namespace vqe::parameter_file
