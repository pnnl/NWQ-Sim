#include "execution/adapt_runner.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <optional>
#include <type_traits>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <nlopt.hpp>
#include <chrono>
#ifdef VQE_ENABLE_MPI
#include <mpi.h>
#endif

#include "ansatz/ansatz.hpp"
#include "backend/statevector_cpu.hpp"
#if defined(VQE_ENABLE_CUDA) || defined(VQE_ENABLE_HIP)
#include "backend/statevector_gpu.hpp"
#endif
#include "hamiltonian_parser.hpp"
#include "jw_transform.hpp"
#include <sys/resource.h>

namespace vqe
{
#ifdef VQE_ENABLE_MPI
// Safe if MPI is already initialized elsewhere
struct MpiGuard 
{
    bool owner = false;
    MpiGuard()
	{
        int init = 0; MPI_Initialized(&init);
        if (!init) { MPI_Init(nullptr, nullptr); owner = true; }
    }
    ~MpiGuard() 
	{
        int finalized = 0; MPI_Finalized(&finalized);
        if (owner && !finalized) MPI_Finalize();
    }
};
#endif

  namespace
  {

    constexpr double kCoeffCutoff = 1e-10;

    // Whether the inner optimization of an ADAPT iteration is a function of its starting
    // amplitudes. The listed NLopt local algorithms draw no random numbers (COBYLA uses a
    // fixed-seed generator for its simplex). SPSA draws new perturbations, but only the LD_
    // algorithms request gradients, so it matters only for them.
    bool inner_optimization_is_deterministic(const vqe_options &options)
    {
      switch (options.adapt_optimizer)
      {
      case nlopt::LD_LBFGS:
      case nlopt::LD_VAR1:
      case nlopt::LD_VAR2:
      case nlopt::LD_TNEWTON:
      case nlopt::LD_TNEWTON_RESTART:
      case nlopt::LD_TNEWTON_PRECOND:
      case nlopt::LD_TNEWTON_PRECOND_RESTART:
      case nlopt::LD_MMA:
      case nlopt::LD_SLSQP:
        return !options.use_spsa_gradient;
      case nlopt::LN_COBYLA:
      case nlopt::LN_BOBYQA:
      case nlopt::LN_NEWUOA:
      case nlopt::LN_NEWUOA_BOUND:
      case nlopt::LN_NELDERMEAD:
      case nlopt::LN_SBPLX:
        return true;
      default:
        return false;
      }
    }

    struct parameter_summary
    {
      std::size_t count = 0;
      double max_abs = 0.0;
      double l2_norm = 0.0;
    };

    struct gate_tally
    {
      int single_qubit = 0;
      int two_qubit = 0;
    };

    std::string trim_copy(const std::string &value)
    {
      auto begin = value.begin();
      auto end = value.end();
      while (begin != end && std::isspace(static_cast<unsigned char>(*begin)))
      {
        ++begin;
      }
      while (end != begin && std::isspace(static_cast<unsigned char>(*(end - 1))) )
      {
        --end;
      }
      return std::string(begin, end);
    }

    std::string format_operator_label(const std::string &label)
    {
      std::vector<std::string> pieces;
      std::stringstream ss(label);
      std::string token;
      while (std::getline(ss, token, ','))
      {
        const auto trimmed = trim_copy(token);
        if (!trimmed.empty())
        {
          pieces.emplace_back("(" + trimmed + ")");
        }
      }
      if (pieces.empty())
      {
        if (label.empty())
        {
          return "<none>";
        }
        return "(" + label + ")";
      }
      std::ostringstream out;
      for (std::size_t idx = 0; idx < pieces.size(); ++idx)
      {
        if (idx > 0)
        {
          out << ", ";
        }
        out << pieces[idx];
      }
      return out.str();
    }

    int pauli_basis_single_qubit_cost(bool has_x, bool has_z)
    {
      if (has_x && has_z)
      {
        return 4;
      }
      if (has_x)
      {
        return 2;
      }
      if (has_z)
      {
        return 0;
      }
      return 0;
    }

    gate_tally pauli_rotation_tally(const gate &g)
    {
      gate_tally tally;
      for (std::size_t idx = 0; idx < g.qubits.size(); ++idx)
      {
        const std::size_t qubit = g.qubits[idx];
        const bool has_x = (g.pauli.x_mask >> qubit) & 1ULL;
        const bool has_z = (g.pauli.z_mask >> qubit) & 1ULL;
        tally.single_qubit += pauli_basis_single_qubit_cost(has_x, has_z);
      }
      if (!g.qubits.empty())
      {
        tally.single_qubit += 1;
      }
      if (g.qubits.size() > 1)
      {
        tally.two_qubit += static_cast<int>(2 * (g.qubits.size() - 1));
      }
      return tally;
    }

    gate_tally accumulate_gate_tally(const circuit &circ)
    {
      gate_tally tally;
      for (const auto &g : circ.gates())
      {
        switch (g.kind)
        {
        case gate_kind::x:
        case gate_kind::h:
        case gate_kind::rz:
          ++tally.single_qubit;
          break;
        case gate_kind::cnot:
          ++tally.two_qubit;
          break;
        case gate_kind::pauli_rotation:
        {
          const auto contrib = pauli_rotation_tally(g);
          tally.single_qubit += contrib.single_qubit;
          tally.two_qubit += contrib.two_qubit;
          break;
        }
        }
      }
      return tally;
    }

    parameter_summary summarize_parameters(const std::vector<double> &params)
    {
      parameter_summary summary;
      summary.count = params.size();
      double sum_sq = 0.0;
      for (double value : params)
      {
        const double abs_value = std::abs(value);
        if (abs_value > summary.max_abs)
        {
          summary.max_abs = abs_value;
        }
        sum_sq += value * value;
      }
      summary.l2_norm = std::sqrt(sum_sq);
      return summary;
    }

    std::string format_double(double value, int precision = 12)
    {
      std::ostringstream oss;
      oss << std::setprecision(precision) << value;
      return oss.str();
    }

    double current_rss_mebibytes()
    {
      struct rusage usage{};
      if (getrusage(RUSAGE_SELF, &usage) != 0)
      {
        return 0.0;
      }
#ifdef __APPLE__
      const double bytes = static_cast<double>(usage.ru_maxrss);
#else
      const double bytes = static_cast<double>(usage.ru_maxrss) * 1024.0;
#endif
      return bytes / (1024.0 * 1024.0);
    }

    // MZ: formatting time string for each ADAPT iteration
    std::string format_duration(double seconds)
    {
      if (seconds < 60.0)
      {
        // Less than 1 minute: show as seconds with 2 decimal places
        char buffer[16];
        std::snprintf(buffer, sizeof(buffer), "%.2fs", seconds);
        return std::string(buffer);
      }
      else
      {
        // 1 minute or more: show as "XXXm YYs"
        int minutes = static_cast<int>(seconds / 60.0);
        int secs = static_cast<int>(seconds) % 60;
        char buffer[16];
        std::snprintf(buffer, sizeof(buffer), "%dm %02ds", minutes, secs);
        return std::string(buffer);
      }
    }

    void save_adapt_parameters(std::ofstream &out,
                               std::size_t iteration,
                               const std::vector<double> &parameters,
                               const std::vector<std::string> &selected_labels,
                               const std::vector<std::size_t> &selected_indices,
                               double energy)
    {
      out << std::setprecision(std::numeric_limits<double>::max_digits10);
      out << std::endl;
      out << "# Iteration " << iteration << std::endl;
      out << "# Energy: " << energy << std::endl;
      out << "# Number of parameters: " << parameters.size() << std::endl;
      out << "# Operator indices: ";
      for (std::size_t i = 0; i < selected_indices.size(); ++i)
      {
        if (i > 0) out << ", ";
        out << selected_indices[i];
      }
      out << std::endl;
      for (std::size_t i = 0; i < parameters.size(); ++i)
      {
        if (i < selected_labels.size())
        {
          out << "# " << selected_labels[i];
        }
        out << "::" << parameters[i] << std::endl;
      }
      out << std::endl;
      out.flush();
    }

    struct adapt_state
    {
      std::uintmax_t complete_bytes = 0;
      std::string pool_name;
      std::size_t symmetry_level = 0;
      std::size_t iteration = 0;
      double energy = 0.0;
      std::vector<std::size_t> operator_indices;
      std::vector<double> parameters;
    };

    struct incomplete_tail
    {
      std::uintmax_t valid_bytes;
      std::uintmax_t file_bytes;
    };

    template<class Number>
    Number checkpoint_number(const std::string &text, const char *field)
    {
      std::istringstream input(text);
      input >> std::ws;
      Number value;
      if ((std::is_unsigned_v<Number> && input.peek() == '-') || !(input >> value) ||
          !std::isfinite(value) || !(input >> std::ws).eof())
        throw std::runtime_error(std::string("Invalid ") + field + " in ADAPT checkpoint");
      return value;
    }

    adapt_state load_adapt_state(const std::string &filename, std::optional<incomplete_tail> &tail)
    {
      std::ifstream file(filename, std::ios::binary);
      if (!file) throw std::runtime_error("Could not open ADAPT checkpoint: " + filename);
      std::string pool;
      std::optional<std::size_t> symmetry, declared_count;
      bool has_energy = false, has_indices = false;
      std::optional<adapt_state> pending, completed;
      std::uintmax_t last_complete_end = 0, line_end = 0;
      auto complete = [&]() {
        return pending && has_energy && has_indices && declared_count &&
               pending->operator_indices.size() == *declared_count && pending->parameters.size() == *declared_count;
      };
      auto commit = [&](std::uintmax_t end) {
        if (!complete()) throw std::runtime_error("Incomplete delimited iteration in ADAPT checkpoint: " + filename);
        completed = std::move(*pending);
        pending.reset();
        last_complete_end = end;
      };

      bool unterminated_line = false;
      std::string line;
      while (std::getline(file, line))
      {
        const auto line_start = line_end;
        line_end += line.size();
        // A numeric prefix can itself be a valid number. Only consume a line
        // after its newline has reached disk, even if every declared value fits.
        if (file.eof()) { unterminated_line = true; break; }
        ++line_end;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty())
        {
          if (pending) commit(line_end);
          continue;
        }
        if (line.rfind("# Pool: ", 0) == 0 && !pending)
          pool = line.substr(8);
        else if (line.rfind("# Symmetry level: ", 0) == 0 && !pending)
          symmetry = checkpoint_number<std::size_t>(line.substr(18), "symmetry level");
        else if (line.rfind("# Iteration ", 0) == 0)
        {
          if (pending) commit(line_start);
          if (pool.empty() || !symmetry) throw std::runtime_error("Missing pool or symmetry level in ADAPT checkpoint");
          pending.emplace();
          pending->pool_name = pool;
          pending->symmetry_level = *symmetry;
          pending->iteration = checkpoint_number<std::size_t>(line.substr(12), "iteration number");
          if (pending->iteration == 0) throw std::runtime_error("ADAPT checkpoint iteration must be positive");
          declared_count.reset();
          has_energy = has_indices = false;
        }
        else if (pending && line.rfind("# Energy: ", 0) == 0 && !has_energy)
        {
          pending->energy = checkpoint_number<double>(line.substr(10), "energy");
          has_energy = true;
        }
        else if (pending && line.rfind("# Number of parameters: ", 0) == 0 && !declared_count)
          declared_count = checkpoint_number<std::size_t>(line.substr(24), "parameter count");
        else if (pending && line.rfind("# Operator indices: ", 0) == 0 && !has_indices)
        {
          std::string indices = line.substr(20);
          if (!indices.empty() && indices.back() == ',') throw std::runtime_error("Missing ADAPT operator index");
          std::istringstream stream(indices);
          std::string token;
          while (std::getline(stream, token, ','))
            pending->operator_indices.push_back(checkpoint_number<std::size_t>(token, "operator index"));
          has_indices = true;
        }
        else if (pending && line.find("::") != std::string::npos)
          pending->parameters.push_back(checkpoint_number<double>(line.substr(line.find("::") + 2), "parameter"));
        else if (pending || completed || line.front() != '#' || line.find("::") != std::string::npos ||
                 line.rfind("# Energy:", 0) == 0 || line.rfind("# Number of parameters:", 0) == 0 ||
                 line.rfind("# Operator indices:", 0) == 0)
          throw std::runtime_error("Unexpected line in ADAPT checkpoint: " + line);
        if (pending && declared_count &&
            (pending->parameters.size() > *declared_count ||
             (has_indices && pending->operator_indices.size() != *declared_count)))
          throw std::runtime_error("ADAPT checkpoint counts disagree with the declared parameter count");
      }
      if (!file.eof() || file.bad()) throw std::runtime_error("Could not read ADAPT checkpoint: " + filename);
      if (!unterminated_line && complete()) commit(line_end);
      if (!completed) throw std::runtime_error("No complete iteration in ADAPT checkpoint: " + filename);
      if (pending || unterminated_line)
        tail = incomplete_tail{last_complete_end, line_end};
      completed->complete_bytes = last_complete_end;
      return std::move(*completed);
    }

    bool matches_checkpoint_prefix(const std::string &source, const std::string &destination,
                                   std::uintmax_t bytes)
    {
      std::ifstream backup(source, std::ios::binary), output(destination, std::ios::binary);
      std::array<char, 8192> backup_chunk, output_chunk;
      while (bytes > 0)
      {
        const auto n = std::min<std::uintmax_t>(bytes, backup_chunk.size());
        if (!backup.read(backup_chunk.data(), n) || !output.read(output_chunk.data(), n) ||
            !std::equal(backup_chunk.begin(), backup_chunk.begin() + n, output_chunk.begin()))
          return false;
        bytes -= n;
      }
      return true;
    }

    void propagate_root_error(std::string error)
    {
#ifdef VQE_ENABLE_MPI
      int length = static_cast<int>(error.size());
      MPI_Bcast(&length, 1, MPI_INT, 0, MPI_COMM_WORLD);
      if (length > 0)
      {
        error.resize(length);
        MPI_Bcast(error.data(), length, MPI_CHAR, 0, MPI_COMM_WORLD);
      }
#endif
      if (!error.empty()) throw std::runtime_error(error);
    }

    template <typename Backend>
    struct objective_context
    {
      circuit *circ = nullptr;
      Backend *backend = nullptr;
      const std::vector<pauli_term> *terms = nullptr;
      std::size_t *eval_count = nullptr;
      bool use_spsa_gradient = false;  // Use SPSA-style gradient estimation
      std::mt19937 *rng = nullptr;     // Random number generator for SPSA
      double gradient_step = 1e-5;     // Finite-difference step h
      bool central_difference = true;  // x+-h (O(h^2) error) when true, x+h (O(h) error) when false
    };

    template <typename Backend>
    double objective_function_impl(const std::vector<double> &x,
                                   std::vector<double> &grad,
                                   void *data)
    {
      auto *ctx = static_cast<objective_context<Backend> *>(data);
      if (ctx == nullptr || ctx->circ == nullptr || ctx->backend == nullptr || ctx->terms == nullptr || ctx->eval_count == nullptr)
      {
        throw std::runtime_error("objective context not initialized");
      }

      auto &circuit_ref = *ctx->circ;
      for (std::size_t i = 0; i < x.size(); ++i)
      {
        circuit_ref.set_parameter(i, x[i]);
      }

      ctx->backend->reset();
      ctx->backend->apply(circuit_ref);
      const double energy = ctx->backend->expectation(*ctx->terms).real();
      ++(*ctx->eval_count);

      if (!std::isfinite(energy))
      {
        throw std::runtime_error("Non-finite energy value: " + std::to_string(energy));
      }

      // NLopt passes a non-empty `grad` only when the algorithm uses the gradient at
      // this point. Leave `grad` untouched otherwise: NLopt's C++ wrapper reuses that
      // empty vector, and filling it would make every later call compute an unused
      // finite-difference gradient.
      if (!grad.empty())
      {
        if (ctx->use_spsa_gradient && ctx->rng != nullptr)
        {
          // SPSA gradient estimation: only 2 function evaluations regardless of dimensionality
          const double epsilon = 1e-4;  // SPSA perturbation size
          std::uniform_int_distribution<int> dist(0, 1);
          std::vector<double> delta(x.size());

          // Generate random perturbation direction (±1 for each parameter)
          for (std::size_t i = 0; i < x.size(); ++i)
          {
            delta[i] = (dist(*ctx->rng) == 0) ? -1.0 : 1.0;
          }

          // Evaluate at x + ε*delta
          for (std::size_t i = 0; i < x.size(); ++i)
          {
            circuit_ref.set_parameter(i, x[i] + epsilon * delta[i]);
          }
          ctx->backend->reset();
          ctx->backend->apply(circuit_ref);
          const double energy_plus = ctx->backend->expectation(*ctx->terms).real();
          ++(*ctx->eval_count);

          // Evaluate at x - ε*delta
          for (std::size_t i = 0; i < x.size(); ++i)
          {
            circuit_ref.set_parameter(i, x[i] - epsilon * delta[i]);
          }
          ctx->backend->reset();
          ctx->backend->apply(circuit_ref);
          const double energy_minus = ctx->backend->expectation(*ctx->terms).real();
          ++(*ctx->eval_count);

          // Compute gradient approximation: grad[i] ≈ (E+ - E-) / (2ε * delta[i])
          for (std::size_t i = 0; i < x.size(); ++i)
          {
            grad[i] = (energy_plus - energy_minus) / (2.0 * epsilon * delta[i]);
          }

          // Restore parameters
          for (std::size_t i = 0; i < x.size(); ++i)
          {
            circuit_ref.set_parameter(i, x[i]);
          }
        }
        else
        {
          // Standard finite difference gradient
          const double epsilon = ctx->gradient_step;  // finite difference step size
          if (epsilon <= 0.0)
          {
            throw std::runtime_error("Finite-difference step must be positive");
          }

          for (std::size_t i = 0; i < x.size(); ++i)
          {
            const double x_original = x[i];

            circuit_ref.set_parameter(i, x_original + epsilon);
            ctx->backend->reset();
            ctx->backend->apply(circuit_ref);
            const double energy_plus = ctx->backend->expectation(*ctx->terms).real();
            ++(*ctx->eval_count);

            if (!std::isfinite(energy_plus))
            {
              throw std::runtime_error("Non-finite energy at displaced parameter " + std::to_string(i));
            }

            if (ctx->central_difference)
            {
              // [E(x + h) - E(x - h)] / 2h. Its O(h^2) error stays below the true gradient
              // near a minimum, where the O(h) forward error can stall LD_LBFGS's line search.
              circuit_ref.set_parameter(i, x_original - epsilon);
              ctx->backend->reset();
              ctx->backend->apply(circuit_ref);
              const double energy_minus = ctx->backend->expectation(*ctx->terms).real();
              ++(*ctx->eval_count);
              if (!std::isfinite(energy_minus))
              {
                throw std::runtime_error("Non-finite energy at displaced parameter " + std::to_string(i));
              }
              grad[i] = (energy_plus - energy_minus) / (2.0 * epsilon);
            }
            else
            {
              // [E(x + h) - E(x)] / h, one evaluation per parameter instead of two.
              grad[i] = (energy_plus - energy) / epsilon;
            }
            circuit_ref.set_parameter(i, x_original);
          }
        }
      }

      return energy;
    } // objective_function_impl() ends


    template <typename Backend>
    double compute_energy(Backend &backend,
                          const std::vector<pauli_term> &terms)
    {
      return backend.expectation(terms).real();
    }

    template <typename Backend>
    void apply_pool_operator(Backend &backend,
                             std::size_t num_qubits,
                             const std::vector<pauli_term> &pauli_terms,
                             double parameter)
    {
      if (std::abs(parameter) < 1e-12)
      {
        return;
      }
      circuit incremental(num_qubits);
      const std::size_t param_index = incremental.add_parameter(parameter);
      parameter_expression expr;
      expr.terms.push_back(parameter_term{param_index, 1.0});
      for (const auto &term : pauli_terms)
      {
        const double coeff = term.coefficient.real();
        if (std::abs(coeff) < kCoeffCutoff)
        {
          continue;
        }
        incremental.add_pauli_rotation(term, expr, 2.0 * coeff);
      }
      if (!incremental.gates().empty())
      {
        backend.apply(incremental);
      }
    }

  } // namespace

  template <typename Backend>
  adapt_result run_adapt_impl(const std::vector<pauli_term> &pauli_terms,
                              adapt_ansatz &ansatz,
                              const vqe_options &options,
                              const std::string &hamiltonian_path)
  {
    int world_rank = 0;
#ifdef VQE_ENABLE_MPI
	MpiGuard guard;
	int world_size = 1;
	MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
	MPI_Comm_size(MPI_COMM_WORLD, &world_size);
#endif

    Backend backend(ansatz.get_circuit().num_qubits());
    adapt_result result;
    backend.reset();
    backend.apply(ansatz.mutable_circuit());
    const double reference_energy = compute_energy(backend, pauli_terms);
    result.initial_energy = reference_energy;
    result.energy = reference_energy;

    // Honor --seed for reproducibility.
    const unsigned rng_seed = options.random_seed.has_value() ? *options.random_seed
                                                              : static_cast<unsigned>(std::random_device{}());
    std::mt19937 rng(rng_seed);

    // Load state from file if requested
    std::size_t start_iteration = 0;
    std::uintmax_t restart_end = 0;
    std::optional<incomplete_tail> tail;
    if (!options.adapt_load_state_file.empty())
    {
      auto loaded_state = load_adapt_state(options.adapt_load_state_file, tail);
      if (tail)
        std::cerr << "[adapt] Incomplete checkpoint tail. Resuming from complete iteration "
                  << loaded_state.iteration << " in " << options.adapt_load_state_file << '\n';

      // Validate loaded state matches current configuration
      if (loaded_state.symmetry_level != ansatz.symmetry_level())
      {
        throw std::runtime_error("Symmetry level mismatch: file has " +
                                std::to_string(loaded_state.symmetry_level) +
                                ", current is " + std::to_string(ansatz.symmetry_level()));
      }

      // Rebuild circuit with loaded operators
      if (loaded_state.pool_name != ansatz.pool_name())
        throw std::runtime_error("ADAPT checkpoint pool differs from the selected operator pool");
      ansatz.reset_circuit();
      for (std::size_t idx : loaded_state.operator_indices)
      {
        if (idx >= ansatz.pool_size())
        {
          throw std::runtime_error("Invalid operator index " + std::to_string(idx) +
                                  " in state file (pool size is " + std::to_string(ansatz.pool_size()) + ")");
        }
        ansatz.add_operator(idx, 0.0);  // Add with zero initial parameter
      }

      // Set loaded parameters
      auto &circ = ansatz.mutable_circuit();
      if (loaded_state.parameters.size() != circ.parameters().size())
      {
        throw std::runtime_error("Parameter count mismatch: file has " +
                                std::to_string(loaded_state.parameters.size()) +
                                ", circuit has " + std::to_string(circ.parameters().size()));
      }
      for (std::size_t i = 0; i < loaded_state.parameters.size(); ++i)
      {
        circ.set_parameter(i, loaded_state.parameters[i]);
      }

      start_iteration = loaded_state.iteration;
      result.iterations = start_iteration;
      restart_end = loaded_state.complete_bytes;
      result.initial_energy = loaded_state.energy;
      result.energy = loaded_state.energy;

      if (options.verbose)
      {
        std::cout << "[adapt] Loaded state from: " << options.adapt_load_state_file << std::endl;
        std::cout << "[adapt] Resuming from iteration " << start_iteration
                  << " with energy " << format_double(loaded_state.energy, 12) << std::endl;
        std::cout << "[adapt] Loaded " << loaded_state.operator_indices.size()
                  << " operators and " << loaded_state.parameters.size() << " parameters" << std::endl;
      }
    }

    std::ofstream param_file;
    const std::string output_filename = hamiltonian_path + "-adapt_params.txt";
    auto checkpoint_io = [&](auto write) {
      std::string error;
      if (world_rank == 0)
      {
        try
        {
          write();
        }
        catch (const std::exception &ex)
        {
          error = "Cannot save ADAPT checkpoint " + output_filename + ": " + ex.what();
        }
      }
      propagate_root_error(error);
    };
    if (options.adapt_save_params)
    {
      checkpoint_io([&] {
        param_file.exceptions(std::ios::failbit | std::ios::badbit);
        param_file.open(output_filename, start_iteration ? std::ios::app | std::ios::ate : std::ios::out);
        const auto output_size = static_cast<std::uintmax_t>(param_file.tellp());
        if (start_iteration && std::filesystem::equivalent(output_filename, options.adapt_load_state_file))
        {
          if (output_size < restart_end || (tail && output_size != tail->file_bytes))
            throw std::runtime_error("ADAPT checkpoint changed after recovery. Reopen it before saving");
        }
        else if (output_size == 0)
        {
          tail.reset();
          param_file << "# ADAPT-VQE Parameters for " << hamiltonian_path << std::endl;
          param_file << "# Pool: " << ansatz.pool_name() << std::endl;
          param_file << "# Symmetry level: " << ansatz.symmetry_level() << std::endl;
          param_file << std::endl;
        }
        else
        {
          if (output_size < restart_end ||
              !matches_checkpoint_prefix(options.adapt_load_state_file, output_filename, restart_end))
            throw std::runtime_error("Destination history differs from the backup. Move the destination aside before resuming.");
          tail.reset();
          if (output_size > restart_end)
            tail = incomplete_tail{restart_end, output_size};
        }
      });
    }

    if (options.verbose)
    {
      const auto stats = summarize_parameters(ansatz.mutable_circuit().parameters());
      std::cout << std::endl;
      std::cout << "[adapt] Initialization: pool_size=" << ansatz.pool_operator_components().size()
                << " # paulis=" << pauli_terms.size()
                << " gradient_step=" << format_double(options.adapt_gradient_step, 6)
                << " gradient_tol=" << format_double(options.adapt_gradient_tolerance, 6) << std::endl;
      std::cout << "[adapt] Reference energy: " << format_double(reference_energy, 12)
                << " parameters=" << stats.count
                << " max|θ|=" << format_double(stats.max_abs, 6)
                << " ||θ||₂=" << format_double(stats.l2_norm, 6) << std::endl;
      std::cout << "Running ADAPT-VQE..." << std::endl;
      std::cout << " Iter   Objective Value     # Evals  Grad Norm    Time   |  #1q Gates  #2q Gates  |  Selected Operator(s)\n" << std::endl;
      std::cout << " (Objective Value: after the inner optimization. Grad Norm: pool gradient norm at the start of the iteration, which selected its operators.)\n" << std::endl;
      std::cout << "-----------------------------------------------------------------------------------------------------------------------\n" << std::endl;
    }

    const auto &pool_components = ansatz.pool_operator_components();
    const auto pool_size = pool_components.size();
    const auto &pool_excitations = ansatz.pool_excitations();

    // Energy evaluations, each counted once: the reference energy above and the work of rank 0
    // here. Operator gradients are split across MPI ranks, so they are counted per rank in
    // gradient_energy_evals and summed over the ranks at the end.
    std::size_t total_energy_evals = 1; // MZ: I think what supposed to be printed is mistaken during the code re-organization
                                           // It was the number of optimizaton in each ADAPT round, not how many circuit evaluations
    std::size_t gradient_energy_evals = 0;
    bool converged = false;
    double previous_energy = (start_iteration > 0) ? result.energy : reference_energy;

    for (std::size_t iter = start_iteration; iter < start_iteration+options.adapt_max_iterations; ++iter)
    {
      auto iteration_start = std::chrono::steady_clock::now(); // MZ: timer start

      backend.reset();
      backend.apply(ansatz.mutable_circuit());
      double base_energy = compute_energy(backend, pauli_terms);
      ++total_energy_evals;

      if (options.adapt_log_memory)
      {
        std::cout << "[adapt] iteration " << iter << " RSS: " << current_rss_mebibytes() << " MiB" << std::endl;
      }

      double max_gradient = 0.0;
      Backend scratch_plus(backend.num_qubits());
      Backend scratch_minus(backend.num_qubits());
      std::vector<double> gradient_magnitudes(pool_size, 0.0);

      //=========================== MPI Parallelization =======================
#ifdef VQE_ENABLE_MPI
      for (std::size_t idx = world_rank; idx < pool_size; idx += world_size)
#else
      for (std::size_t idx = 0; idx < pool_size; ++idx)
#endif
      {
        // Every pool operator is a candidate in every iteration, including those already in
        // the ansatz, which ADAPT may append again (Grimsley et al., Nat. Commun. 10, 3007
        // (2019), doi:10.1038/s41467-019-10988-2, algorithm steps 5 and 7).
        scratch_plus.copy_state_from(backend);
        for (const auto &component : pool_components[idx])
        {
          apply_pool_operator(scratch_plus, backend.num_qubits(), component.terms,
                              options.adapt_gradient_step * component.parameter_scale);
        }
        const double energy_plus = compute_energy(scratch_plus, pauli_terms);
        ++gradient_energy_evals;


        scratch_minus.copy_state_from(backend);
        for (const auto &component : pool_components[idx])
        {
          apply_pool_operator(scratch_minus, backend.num_qubits(), component.terms,
                              -1.0 * options.adapt_gradient_step * component.parameter_scale);
        }
        const double energy_minus = compute_energy(scratch_minus, pauli_terms);
        ++gradient_energy_evals;

        const double gradient = (energy_plus - energy_minus) / (2.0 * options.adapt_gradient_step);
        const double magnitude = std::abs(gradient);
        gradient_magnitudes[idx] = magnitude;

        if (magnitude > max_gradient)
        {
          max_gradient = magnitude;
        }
      }

#ifdef VQE_ENABLE_MPI
      double global_max_gradient = 0.0;
      MPI_Allreduce(&max_gradient, &global_max_gradient, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
      max_gradient = global_max_gradient;

      // Aggregate gradient magnitudes from all ranks
      if (pool_size > static_cast<std::size_t>(std::numeric_limits<int>::max()))
      {
        throw std::runtime_error("ADAPT operator pool too large for MPI reduction");
      }
      const int gradient_count = static_cast<int>(pool_size);
      MPI_Allreduce(MPI_IN_PLACE, gradient_magnitudes.data(), gradient_count, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif

      // ADAPT stops when the L2 norm of the gradient vector over the whole pool falls below
      // the tolerance (Grimsley et al. 2019, algorithm step 6). A zero vector stops it for
      // any tolerance, because no operator would lower the energy.
      double gradient_norm = 0.0;
      for (const double magnitude : gradient_magnitudes)
      {
        gradient_norm += magnitude * magnitude;
      }
      gradient_norm = std::sqrt(gradient_norm);

      if (gradient_norm < options.adapt_gradient_tolerance || gradient_norm == 0.0)
      {
        auto iteration_end = std::chrono::steady_clock::now();  // MZ: timer end
        std::chrono::duration<double> iteration_duration = iteration_end - iteration_start;
        double elapsed_seconds = iteration_duration.count();
        std::string time_str = format_duration(elapsed_seconds);

        converged = true;
        result.energy = base_energy;
        if (options.verbose)
        {
          std::ostringstream oss;
          oss << std::setw(4) << iter+1 << "  "
              << std::setw(20) << std::fixed << std::setprecision(12) << base_energy << "  "
              << std::setw(7) << 0 << "  "
              << std::scientific << std::setprecision(3) << gradient_norm
              << std::setw(9) << time_str << "  |  converged\n";
          std::cout << oss.str();
        }
        break;
      }

      // Append the operators with the largest gradients, at most adapt_batch_max_operators
      // distinct ones per iteration, each with a gradient of at least tau times the largest.
      const double batch_threshold = options.adapt_batch_tau * max_gradient;
      std::vector<std::pair<std::size_t, double>> candidate_ops;
      candidate_ops.reserve(pool_size);
      for (std::size_t idx = 0; idx < pool_size; ++idx)
      {
        const double magnitude = gradient_magnitudes[idx];
        if (magnitude >= batch_threshold && magnitude > 0.0)
        {
          candidate_ops.emplace_back(idx, magnitude);
        }
      }

      std::sort(candidate_ops.begin(), candidate_ops.end(),
                [](const auto &a, const auto &b) { return a.second > b.second; });
      if (candidate_ops.size() > options.adapt_batch_max_operators)
      {
        candidate_ops.resize(options.adapt_batch_max_operators);
      }

      std::vector<std::size_t> selected_batch_indices;
      selected_batch_indices.reserve(candidate_ops.size());
      for (const auto &entry : candidate_ops)
      {
        const std::size_t idx = entry.first;
        ansatz.add_operator(idx, 0.0);
        selected_batch_indices.push_back(idx);
      }

      std::string selected_label = "<none>";
      if (!selected_batch_indices.empty())
      {
        std::ostringstream label_stream;
        for (std::size_t i = 0; i < selected_batch_indices.size(); ++i)
        {
          const auto idx = selected_batch_indices[i];
          if (idx < pool_excitations.size())
          {
            if (i > 0)
            {
              label_stream << ", ";
            }
            label_stream << pool_excitations[idx].label;
          }
        }
        selected_label = label_stream.str();
      }

      auto &circ = ansatz.mutable_circuit();
      auto current_params = circ.parameters();
      // Amplitudes carried over from the previous iteration, zero for the operators just
      // appended. They prepare the same state as the previous iteration did.
      const std::vector<double> carried_params = current_params;
      if (options.adapt_initial_parameters.size() == current_params.size())
      {
        current_params = options.adapt_initial_parameters;
        for (std::size_t i = 0; i < current_params.size(); ++i)
        {
          circ.set_parameter(i, current_params[i]);
        }
      }
      double min_value = 0.0;
      int num_evals = 0;
      nlopt::result status = nlopt::FAILURE;
#ifdef VQE_ENABLE_MPI
      std::string opt_error;
      auto sync_opt_result = [&]()
      {
        propagate_root_error(opt_error);

        int status_code = (world_rank == 0) ? static_cast<int>(status) : 0;
        MPI_Bcast(&status_code, 1, MPI_INT, 0, MPI_COMM_WORLD);
        status = static_cast<nlopt::result>(status_code);

        MPI_Bcast(&num_evals, 1, MPI_INT, 0, MPI_COMM_WORLD);
        MPI_Bcast(&min_value, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        if (!current_params.empty())
        {
          const int param_count = static_cast<int>(current_params.size());
          MPI_Bcast(current_params.data(), param_count, MPI_DOUBLE, 0, MPI_COMM_WORLD);
        }
      };

      if (world_rank == 0)
#endif
      {
        try
        {
          nlopt::opt opt(options.adapt_optimizer, current_params.size());
          const double lower = std::min(options.adapt_lower_bound, options.adapt_upper_bound);
          const double upper = std::max(options.adapt_lower_bound, options.adapt_upper_bound);
          opt.set_lower_bounds(std::vector<double>(current_params.size(), lower));
          opt.set_upper_bounds(std::vector<double>(current_params.size(), upper));
          if (options.adapt_max_evaluations > 0)
          {
            opt.set_maxeval(static_cast<int>(options.adapt_max_evaluations));
          }
          if (options.adapt_max_time > 0)
          {
            opt.set_maxtime(options.adapt_max_time);
          }
          if (options.adapt_relative_tolerance >= 0)
          {
            opt.set_ftol_rel(options.adapt_relative_tolerance);
          }
          if (options.adapt_absolute_tolerance >= 0)
          {
            opt.set_ftol_abs(options.adapt_absolute_tolerance);
          }
          if (std::isfinite(options.adapt_stop_value))
          {
            opt.set_stopval(options.adapt_stop_value);
          }

          for (const auto &param : options.adapt_algorithm_parameters)
          {
            opt.set_param(param.first.c_str(), param.second);
          }

          objective_context<Backend> ctx{&circ, &backend, &pauli_terms, &total_energy_evals,
                                          options.use_spsa_gradient, &rng,
                                          options.gradient_step, options.central_difference};
          opt.set_min_objective(objective_function_impl<Backend>, &ctx);

          try
          {
            status = opt.optimize(current_params, min_value);
            num_evals = opt.get_numevals(); //MZ: number of optimization iterations is the iterative info to return
          }
          catch (const nlopt::roundoff_limited &ex)
          {
            // Roundoff errors - optimization may have converged as much as possible
            if (options.verbose)
            {
              std::cout << "[adapt][warning] NLopt roundoff limited: " << ex.what() << std::endl;
            }
            num_evals = opt.get_numevals();
            status = nlopt::ROUNDOFF_LIMITED;
          }
          catch (const nlopt::forced_stop &ex)
          {
            throw std::runtime_error(std::string("NLopt forced stop: ") + ex.what());
          }
          catch (const std::runtime_error &ex)
          {
            // LD_LBFGS returns NLOPT_FAILURE without a message when its line search cannot
            // lower the energy along the finite-difference gradient, whose error (O(h) for
            // forward differences, O(h^2) for central) can exceed the true gradient near a
            // minimum. The parameters then hold the last iterate that the line search
            // accepted, and ADAPT continues from them.
            // Other algorithms can return the same status without a usable point (GD_STOGO
            // with a small evaluation budget leaves the new parameter at its start), so they
            // abort before the checkpoint is written. An exception from the objective arrives
            // as NLOPT_FORCED_STOP, and setup errors carry a message; both abort as well.
            if (options.adapt_optimizer != nlopt::LD_LBFGS ||
                opt.last_optimize_result() != nlopt::FAILURE || opt.get_errmsg() != nullptr)
            {
              throw;
            }
            if (options.verbose)
            {
              std::cout << "[adapt][warning] NLopt failure: " << ex.what() << std::endl;
            }
            num_evals = opt.get_numevals();
            status = nlopt::FAILURE;
          }
        }
        catch (const std::exception &ex)
        {
          const std::string message = std::string("NLopt optimization failed (iter=") + std::to_string(iter) +
                                      ", params=" + std::to_string(current_params.size()) + "): " + ex.what();
#ifdef VQE_ENABLE_MPI
          opt_error = message;
#else
          throw std::runtime_error(message);
#endif
        }
      }

#ifdef VQE_ENABLE_MPI
      sync_opt_result();
#endif

      for (std::size_t i = 0; i < current_params.size(); ++i)
      {
        circ.set_parameter(i, current_params[i]);
      }

      backend.reset();
      backend.apply(circ);
      const double expectation = backend.expectation(pauli_terms).real();
      double optimized_energy = expectation;
      ++total_energy_evals;

      result.energy = optimized_energy;

      auto iteration_end = std::chrono::steady_clock::now();  // MZ: timer end
      std::chrono::duration<double> iteration_duration = iteration_end - iteration_start;
      double elapsed_seconds = iteration_duration.count();
      std::string time_str = format_duration(elapsed_seconds);

      if (options.verbose)
      {
        const auto counts = accumulate_gate_tally(circ);
        const auto formatted_label = format_operator_label(selected_label);
        std::ostringstream row;
        row << std::setw(4) << iter+1 << "  ";
        row << std::fixed << std::setprecision(12) << std::setw(20) << optimized_energy << "  ";
        row << std::setw(7) << num_evals << "  ";
        row << std::scientific << std::setprecision(3) << std::setw(8) << gradient_norm << std::setw(9) << time_str << "  |  ";
        row << std::defaultfloat;
        row << std::setw(9) << counts.single_qubit << "  "
            << std::setw(9) << counts.two_qubit << "  |  "
            << formatted_label;
        std::cout << row.str() << std::endl;
      }

      if (options.adapt_save_params)
      {
        checkpoint_io([&] {
          std::vector<std::string> current_labels;
          for (auto idx : ansatz.selected_indices())
          {
            if (idx < pool_excitations.size())
            {
              current_labels.push_back(pool_excitations[idx].label);
            }
          }
          if (tail)
          {
            if (std::filesystem::file_size(output_filename) != tail->file_bytes)
              throw std::runtime_error("ADAPT checkpoint changed after recovery. Reopen it before saving");
            std::filesystem::resize_file(output_filename, tail->valid_bytes);
            tail.reset();
          }
          save_adapt_parameters(param_file, iter + 1, current_params, current_labels,
                              ansatz.selected_indices(), optimized_energy);
        });
      }
      result.iterations = iter + 1;

      // When the optimized amplitudes equal the carried ones, this iteration ends in the state
      // the previous one ended in. Every later iteration would then select the same operators
      // and stop at the same point, provided that nothing outside that state changes it: the
      // inner optimization is deterministic, it did not stop on its time limit, and no
      // adapt_initial_parameters remain for a later iteration with more amplitudes.
      const bool amplitudes_unchanged = current_params == carried_params;
      if (amplitudes_unchanged && inner_optimization_is_deterministic(options) &&
          status != nlopt::MAXTIME_REACHED &&
          options.adapt_initial_parameters.size() <= current_params.size())
      {
        if (world_rank == 0)
        {
          std::cerr << "[adapt] The inner optimizer left the amplitudes of iteration "
                    << iter + 1 << " where the previous iteration ended, so later iterations would repeat it. ADAPT stops without "
                    << "convergence. Raise the evaluation limit (--maxeval, adapt_max_evaluations) "
                    << "or use a gradient-based optimizer such as LD_LBFGS." << std::endl;
        }
        break;
      }

      // An iteration that left the amplitudes unchanged has a zero energy change by
      // construction, which says nothing about convergence.
      if (options.adapt_energy_tolerance > 0.0 && !amplitudes_unchanged &&
          std::abs(previous_energy - optimized_energy) < options.adapt_energy_tolerance)
      {
        if (options.verbose)
        {
          std::cout << "[adapt][iter " << (iter + 1)
                    << "] energy change " << format_double(std::abs(previous_energy - optimized_energy), 6)
                    << " < tol=" << format_double(options.adapt_energy_tolerance, 6) << std::endl;

        }
        converged = true;
        break;
      }
      previous_energy = optimized_energy;
    }

    // ADAPT has converged when its own stopping rule fired: the norm of the pool gradient
    // vector fell below adapt_gradient_tolerance or the energy change below adapt_energy_tolerance.
    // Reaching adapt_max_iterations is not convergence, whatever the inner solves returned.
    result.converged = converged;
    if (!converged)
    {
      backend.reset();
      backend.apply(ansatz.mutable_circuit());
      result.energy = compute_energy(backend, pauli_terms);
      ++total_energy_evals;
    }

    result.parameters = ansatz.mutable_circuit().parameters();
    result.selected_indices = ansatz.selected_indices();
    result.selected_labels.reserve(result.selected_indices.size());
    for (auto idx : result.selected_indices)
    {
      if (idx >= pool_excitations.size())
      {
        throw std::out_of_range("selected operator index exceeds pool size");
      }
      result.selected_labels.push_back(pool_excitations[idx].label);
    }
#ifdef VQE_ENABLE_MPI
    // Rank 0 ran the inner optimizations, so its count holds them. Every rank reports the total.
    unsigned long long counts[2] = {total_energy_evals, gradient_energy_evals};
    MPI_Bcast(&counts[0], 1, MPI_UNSIGNED_LONG_LONG, 0, MPI_COMM_WORLD);
    MPI_Allreduce(MPI_IN_PLACE, &counts[1], 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
    total_energy_evals = counts[0];
    gradient_energy_evals = counts[1];
#endif
    result.energy_evaluations = total_energy_evals + gradient_energy_evals;
    return result;
  }

  adapt_result run_adapt_vqe(const std::string &hamiltonian_path,
                             std::size_t n_particles,
                             const vqe_options &options)
  {
    const auto data = read_hamiltonian_file(hamiltonian_path);
    if (data.num_qubits() % 2 != 0)
    {
      throw std::runtime_error("Hamiltonian maps to an odd number of qubits; expected even for spin orbitals");
    }

    const auto pauli_terms = jordan_wigner_transform(data);
    const double constant_energy = data.constant.real();

    molecular_environment env;
    env.n_spatial = data.num_qubits() / 2;
    env.n_electrons = n_particles;
    env.xacc_indexing = options.use_xacc_indexing;
    env.constant_energy = constant_energy;

  adapt_ansatz ansatz(env, options.symmetry_level);
    ansatz.build_pool();

#if defined(VQE_ENABLE_CUDA) || defined(VQE_ENABLE_HIP)
    if (options.use_gpu)
    {
  return run_adapt_impl<backend::statevector_gpu>(pauli_terms, ansatz, options, hamiltonian_path);
    }
#else
    if (options.use_gpu)
    {
      throw std::runtime_error("vqe built without CUDA/HIP support; GPU backend unavailable");
    }
#endif

  return run_adapt_impl<backend::statevector_cpu>(pauli_terms, ansatz, options, hamiltonian_path);
  }

} // namespace vqe
