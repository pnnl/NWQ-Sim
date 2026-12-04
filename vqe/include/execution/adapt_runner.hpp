#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "execution/vqe_runner.hpp"

namespace vqe
{

  struct adapt_result
  {
    double energy = 0.0;
    std::vector<double> parameters;
    std::vector<std::size_t> selected_indices;
    std::vector<std::string> selected_labels;
    std::size_t iterations = 0;
    std::size_t energy_evaluations = 0;
    bool converged = false;
    double initial_energy = 0.0;
  };

  // legacy_gpu_scale doubles the parameters of an unmarked checkpoint loaded with
  // options.adapt_load_state_file. Set it only for a checkpoint that a GPU run of a
  // CUDA or HIP build including PR 43 but predating PR 49 saved, because those GPU
  // kernels applied each Pauli rotation with twice the current angle.
  adapt_result run_adapt_vqe(const std::string &hamiltonian_path,
                             std::size_t n_particles,
                             const vqe_options &options = {},
                             bool legacy_gpu_scale = false);

} // namespace vqe
