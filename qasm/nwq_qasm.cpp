#include <memory>
#include <string>
#include <algorithm>
#include <cctype>
#include <iomanip>

/********** LOAD THE SIMULATION BACKEND ************/
#include "config.hpp"
#include "backendManager.hpp"
#include "state.hpp"
#include "private/state_io.hpp"
#ifdef MPI_ENABLED
#include "private/mpi_state_io.hpp"
#endif
#include "nwq_util.hpp"
/**************************************************************************/

/********** UPDATE THE INCLUDE PATH FOR LOCAL HEADER FILE HERE ************/
#include "src/qasm_parser.hpp"
#include "src/parser_util.hpp"
/**************************************************************************/
/********** LOAD THE COMMAND LINE ARGUMENT PARSER ************/
#include "src/cl_parser.hpp"
/**************************************************************************/

using namespace NWQSim;
ValType pass_threshold = 0.98;
ValType run_brnchmark(std::string backend, IdxType index, IdxType total_shots, std::string simulation_method, bool is_basis);
void print_result(bool is_qobj, map<string, IdxType> *counts, std::shared_ptr<NWQSim::QuantumState> state, IdxType total_shots, std::string prefix = "");

// A failed local input must stop all ranks before any of them enters
// the backend constructor or the next simulation collective.
template <typename Operation>
static void load_inputs(const std::string &backend, Operation operation)
{
#ifdef MPI_ENABLED
    if (backend == "MPI" || backend == "NVGPU_MPI")
        return state_io::collective(MPI_COMM_WORLD, operation);
#endif
    operation();
}

static int run_qasm(int argc, char **argv)
{
    // Create a Config object to parse command-line arguments
    ConfigParser config_parser;
    config_parser.parse_arguments(argc, argv);

    if (config_parser.is_flag_set("help") || argc == 1)
    {
        config_parser.print_help();
        return 0;
    }

    // Fetch and set configuration values
    const std::string shots = config_parser.get_value("shots");
    size_t parsed = 0;
    IdxType total_shots = std::stoll(shots, &parsed);
    if (parsed != shots.size() || total_shots < 1)
        throw std::invalid_argument("--shots must be a positive integer");
    std::string backend = config_parser.get_value("backend");
    std::transform(backend.begin(), backend.end(), backend.begin(),
                       [](unsigned char c)
                       { return std::toupper(c); });
        
    std::string simulation_method = config_parser.get_value("sim");
    bool run_with_basis = config_parser.is_flag_set("basis");

    std::string init_file = config_parser.get_value("init_file");
    std::string dump_file = config_parser.get_value("dump_file");
    bool report_fidelity = config_parser.is_flag_set("fidelity");

    const auto qasm_file = config_parser.get_value("qasm_file");
    const auto qasm_string = config_parser.get_value("qasm_string");
    const auto json_file = config_parser.get_value("json_file");
    const auto json_string = config_parser.get_value("json_string");
    const bool has_circuit = !qasm_file.empty() || !qasm_string.empty() || !json_file.empty() || !json_string.empty();
    // Only an explicit circuit can use the metrics-only early return.
    const bool print_metrics = has_circuit && config_parser.is_flag_set("metrics");

    // Handle init_format, fallback to simulation_method if empty
    std::string init_format = config_parser.get_value("init_format").empty() ? simulation_method : config_parser.get_value("init_format");

    std::transform(init_format.begin(), init_format.end(), init_format.begin(),
                   [](unsigned char c) { return std::tolower(c); });

    // Enable specific features based on command-line options
    Config::ENABLE_TENSOR_CORE = config_parser.is_flag_set("hw_tensorcore");
    Config::ENABLE_MATRIX_CORE = config_parser.is_flag_set("hw_matrixcore");
    Config::ENABLE_AVX512 = config_parser.is_flag_set("hw_avx512");
    Config::OMP_NUM_THREADS = std::stoi(config_parser.get_value("hw_threads"));
    Config::ENABLE_FUSION = config_parser.is_flag_set("disable_fusion") ? false : true;
    Config::PRINT_SIM_TRACE = config_parser.is_flag_set("verbose");

    // Handle noise model related configurations
    Config::device_noise_file = config_parser.get_value("device");
    Config::ENABLE_NOISE = !Config::device_noise_file.empty();
    Config::device_layout_file = config_parser.get_value("layout");
    Config::device_layout_str = config_parser.get_value("layout_str");

    if (config_parser.is_flag_set("backend_list"))
    {
        BackendManager::print_available_backends();
        return 0;
    }

    if (config_parser.get_value("random_seed") != "")
    {
        Config::RANDOM_SEED = std::stoi(config_parser.get_value("random_seed"));
    }

    if (!print_metrics)
    {
        // An unknown method must not silently allocate a density matrix.
        std::transform(simulation_method.begin(), simulation_method.end(), simulation_method.begin(),
                       [](unsigned char c) { return std::tolower(c); });
        if (simulation_method != "sv" && simulation_method != "dm")
            throw std::invalid_argument("Invalid --sim value. Choose sv or dm.");
        if (Config::ENABLE_NOISE)
            simulation_method = "dm";
        BackendManager::checked_method(backend, report_fidelity ? "dm" : simulation_method);
        if (!init_file.empty() && report_fidelity && init_format != "sv")
            throw std::invalid_argument("--fidelity needs a pure reference. Use --init_format sv with a statevector file.");
    }

// If MPI or NVSHMEM backend, initialize MPI
#ifdef MPI_ENABLED
    if (backend == "MPI" || backend == "NVGPU_MPI")
    {
        MPI_Init(&argc, &argv);
    }
#endif

    if (Config::PRINT_SIM_TRACE)
    {
        config_parser.print_configurations();
    }

    if (!has_circuit)
    {
        if (config_parser.get_value("test") != "")
        {
            total_shots = 16384; // for verification
            int benchmark_index = stoi(config_parser.get_value("test"));
            ValType fidelity = run_brnchmark(backend, benchmark_index, total_shots, simulation_method, run_with_basis);
            safe_print("Fidelity between NWQSim and Qiskit Execution: %.4f\n", fidelity);
        }
        else if (config_parser.is_flag_set("all_tests"))
        {
            bool passed = true;
            total_shots = 16384; // for verification
            for (int benchmark_index = 12; benchmark_index < 36; benchmark_index++)
            {
                ValType fidelity = run_brnchmark(backend, benchmark_index, total_shots, simulation_method, run_with_basis);
                if (fidelity < pass_threshold)
                {
                    safe_print("Benchmark %d fidelity: %.4f Failed!\n", benchmark_index, fidelity);
                    passed = false;
                }
            }
            if (passed)
                safe_print("All benchmarks passed!\n");
            else
                safe_print("TESTING FAILED!\n");
        }

        return 0;
    }

    qasm_parser parser;
    const bool is_qobj = qasm_file.empty() && qasm_string.empty();
    load_inputs(backend, [&] {
        if (!qasm_file.empty())
            parser.load_qasm_file(qasm_file);
        else if (!qasm_string.empty())
            parser.load_qasm_string(qasm_string + ";\n");
        else if (!json_file.empty())
            parser.load_qobj_file(json_file);
        else
            parser.load_qobj_string(json_string);

        if (print_metrics)
            return;
        const bool dm = report_fidelity || simulation_method == "dm";
        state_io::plane_size(parser.num_qubits(), dm);
        if (!init_file.empty())
        {
            if (init_format != "sv" && !(dm && init_format == "dm"))
                throw std::invalid_argument(dm ? "--init_format must be sv or dm" : "Statevector simulation requires --init_format sv");
            // Reject a missing or mismatched file before allocating the state.
            // The actual read checks the extent again on its own open stream.
            state_io::open_input(init_file, state_io::plane_size(parser.num_qubits(), init_format == "dm"));
        }
    });

    if (print_metrics)
    {
        parser.print_metrics();
        return EXIT_SUCCESS;
    }

    qasm_parser::History sv_history, dm_history;
    auto execute = [&](const std::string &target, const std::string &method, const std::string &prefix)
    {
        auto state = BackendManager::create_state(target, parser.num_qubits(), method);
        if (!state)
            throw std::runtime_error("Failed to create backend " + target);
        state->print_config(method);
        const bool need_state = is_qobj || !dump_file.empty() || report_fidelity;
        std::unique_ptr<map<string, IdxType>> counts(
            parser.execute(state, init_file, init_format, total_shots, need_state, report_fidelity,
                           report_fidelity ? (method == "sv" ? &sv_history : &dm_history) : nullptr));
        print_result(is_qobj, counts.get(), state, total_shots, prefix);
        return state;
    };

    std::shared_ptr<QuantumState> reference;
    if (report_fidelity)
    {
        safe_print("Starting Statevector Simulation...");
#ifdef CUDA_MPI_ENABLED
        if (backend == "NVGPU_MPI")
        {
            // SV_CUDA is single-device, so its i_proc is always zero. Only the
            // actual root prepares the reference broadcast by DM_CUDA_MPI.
            int rank;
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
            state_io::collective(MPI_COMM_WORLD, [&] {
                if (rank == 0)
                    reference = execute("NVGPU", "sv", "sv_");
            });
        }
        else
#endif
            reference = execute(backend, "sv", "sv_");
        safe_print("Starting Density Matrix Simulation...");
    }

    auto state = execute(backend, report_fidelity ? "dm" : simulation_method, report_fidelity ? "dm_" : "");
    if (!dump_file.empty())
        state->dump_res_state(dump_file);
    if (report_fidelity)
    {
        // Only rank zero has the single-device SV reference for NVGPU_MPI.
        // Reject different final-shot histories together, before fidelity().
        if (parser.has_mid_measurements())
            load_inputs(backend, [&] {
                if (reference && sv_history != dm_history)
                    throw std::invalid_argument("--fidelity cannot compare different last-shot measurement histories");
            });
        if (!dm_history.empty())
            safe_print("Conditional on the last shot's mid-circuit measurement history.\n");
        safe_print("State Fidelity: %.16e\n", state->fidelity(reference));
    }
    return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
    int result;
    try
    {
        result = run_qasm(argc, argv);
    }
    catch (const std::exception &error)
    {
        std::cerr << error.what() << '\n';
        result = EXIT_FAILURE;
    }
#ifdef MPI_ENABLED
    int initialized;
    MPI_Initialized(&initialized);
    if (initialized)
        MPI_Finalize();
#endif
    return result;
}

void print_result(bool is_qobj, map<string, IdxType> *counts, std::shared_ptr<NWQSim::QuantumState> state, IdxType total_shots, std::string prefix)
{
    if (!is_qobj)
    {
        if (state->i_proc == 0)
            print_counts(counts, total_shots);
        return;
    }

    if (state->i_proc == 0)
    {
        json result_count_json;
        for (const auto &r : *counts)
            result_count_json[r.first] = r.second;
        cout << prefix << "nwq_sim_counts=" << result_count_json.dump() << endl;
        cout << "----------" << endl;
    }
    // Distributed backends gather the state here. All ranks must participate.
    state->print_res_state();
    if (state->i_proc == 0)
        cout << "----------" << endl;
}

ValType run_brnchmark(std::string backend, IdxType index, IdxType total_shots, std::string simulation_method, bool is_basis)
{
    stringstream ss_file, ss_result;
    if (is_basis)
    {
        ss_file << "../data/benchmarks_basis/circuits/" << index << ".qasm";
        ss_result << "../data/benchmarks_basis/results/" << index << "_result.txt";
    }
    else
    {
        ss_file << "../data/benchmarks/circuits/" << index << ".qasm";
        ss_result << "../data/benchmarks/results/" << index << "_result.txt";
    }
    ifstream resultFile;
    qasm_parser parser;
    load_inputs(backend, [&] {
        resultFile.open(ss_result.str());
        if (!resultFile)
            throw std::runtime_error("Cannot open benchmark results " + ss_result.str());
        parser.load_qasm_file(ss_file.str());
        state_io::plane_size(parser.num_qubits(), simulation_method == "dm");
    });
    std::shared_ptr<NWQSim::QuantumState> state = BackendManager::create_state(backend, parser.num_qubits(), simulation_method);
    if (!state)
    {
        std::cerr << "Failed to create backend\n";
        return 1;
    }
    state->print_config(simulation_method);
    std::unique_ptr<map<string, IdxType>> svsim_counts(parser.execute(state, "", "", total_shots, false));
    map<string, ValType> ref_probs;
    map<string, ValType> svsim_probs;
    string line;
    ValType ref_norm = 0, svsim_norm = 0;

    while (getline(resultFile, line))
    {
        vector<string> ref_result = split(line, ' ');
        string outcome = ref_result[0];
        ValType ref_prob = stod(ref_result[1]);
        ref_probs.insert({outcome, ref_prob});
        ref_norm += ref_prob * ref_prob;
    }
    for (auto it = svsim_counts->begin(); it != svsim_counts->end(); ++it)
    {
        const auto &key = it->first;
        const auto &val = it->second;

        ValType out_prob = val / static_cast<ValType>(total_shots);
        svsim_norm += out_prob * out_prob;
        svsim_probs.insert(std::make_pair(key, out_prob));
    }
    ref_norm = sqrt(ref_norm);
    svsim_norm = sqrt(svsim_norm);
    ValType fidelity = 0;
    for (auto it = svsim_probs.begin(); it != svsim_probs.end(); ++it)
    {
        const auto &key = it->first;
        const auto &val = it->second;

        if (ref_probs.count(key))
            fidelity += (val / svsim_norm) * (ref_probs.at(key) / ref_norm);
    }
    return fidelity;
}
