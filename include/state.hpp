#pragma once

#include "nwq_util.hpp"
#include "circuit.hpp"
#include "config.hpp"

#include "private/gate_factory/sv_gate.hpp"
#include "private/sv_reset.hpp"
#include <random>
#include <stdexcept> // For std::runtime_error
#include <vector>
#include <string>

namespace NWQSim
{
    struct ObservableList
    {
        IdxType *zmasks;
        ValType exp_output;
        ValType *coeffs;
        IdxType numterms;
    };

    class NoiseModel;
    struct ReadoutContext
    {
        const NoiseModel *noise;
        std::mt19937 &rng;
    };

    // Base class
    class QuantumState
    {
    public:
        QuantumState(SimType _sim_type) : sim_type(_sim_type)
        {
            registerGates();
        } // constructor
        virtual ~QuantumState() {} // virtual destructor

        virtual void print_config(std::string)
        {
            Config::printConfig(i_proc, sim_type == SimType::SV ? "sv" : "dm");
        };

        virtual void reset_state() = 0;
        virtual void set_seed(IdxType seed) = 0;

        virtual void sim(std::shared_ptr<NWQSim::Circuit> circuit) = 0;
        // Direct sim() evolves one trajectory. QASM batches independent shots
        // separately and uses the same projection on every occupied branch.
        virtual reset::Slice reset_slice()
        {
            throw std::logic_error("This backend has no statevector RESET view");
        }

        void sim_reset_trajectory(const std::shared_ptr<Circuit> &circuit,
                                  std::vector<IdxType> *measurements = nullptr)
        {
            auto slice = reset_slice();
            auto segment = std::make_shared<Circuit>(circuit->num_qubits());
            IdxType slots = 0;
            auto flush = [&] {
                if (segment->is_empty())
                    return;
                sim(segment);
                if (measurements && slots)
                {
                    auto *values = get_results();
                    measurements->insert(measurements->end(), values, values + slots);
                }
                slots = 0;
                segment->clear();
            };
            for (const auto &gate : *circuit->gates)
            {
                if (gate.op_name != OP::RESET)
                {
                    segment->gates->push_back(gate);
                    if (measurements && (gate.op_name == OP::M || gate.op_name == OP::MA))
                    {
                        slots += gate.op_name == OP::M ? 1 : gate.repetition;
                        // Host backends replace their result buffer at each measurement.
                        // GPU backends retain all slots for the entire segment.
                        if (!slice.device)
                            flush();
                    }
                    continue;
                }
                flush();
                if (gate.qubit < 0 || gate.qubit >= circuit->num_qubits())
                    throw std::invalid_argument("RESET qubit outside the circuit");
                const IdxType bit = IdxType{1} << gate.qubit;
                slice.reset_one(bit, slice.rng);
            }
            flush();
        }

        virtual IdxType *get_results() = 0;
        virtual IdxType measure(IdxType qubit) = 0;
        virtual IdxType *measure_all(IdxType repetition) = 0;
        virtual void set_initial(std::string fpath, std::string format) = 0;
        virtual ValType *get_real() const = 0;
        virtual ValType *get_imag() const = 0;

        virtual ValType get_exp_z() = 0;
        virtual ValType get_exp_z(const std::vector<size_t> &in_bits) = 0;
        virtual ValType fidelity(std::shared_ptr<QuantumState> other)
        {
            throw std::runtime_error("Fidelity computation not implemented");
        };
        virtual void print_res_state() = 0;
        virtual void dump_res_state(std::string outfile) = 0;

        virtual void save_state()
        {
            throw std::runtime_error("Save State Not implemented");
        }

        virtual void load_state()
        {
            throw std::runtime_error("Load State Not implemented");
        }

        virtual void clear_state()
        {
            throw std::runtime_error("Clear Buffer Not implemented");
        }

        // Borrow only after a calibrated DM run. No extra copy of state or RNG.
        virtual ReadoutContext readout_context()
        {
            throw std::logic_error("This backend has no calibrated readout");
        }

        IdxType i_proc = 0; // process id
        ValType *buffer_state = nullptr;
        SimType sim_type;
    };

} // namespace NWQSim
