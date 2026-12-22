#pragma once

#include "state.hpp"
#include <map>

namespace NWQSim::reset
{
    // Abstract interpretation only for reset-bearing circuits. Unknown means
    // that neither computational-basis value has been proved.
    inline void simplify(Circuit &circuit, bool from_file)
    {
        enum Bit { zero, one, unknown };
        std::vector<Bit> value(circuit.num_qubits(), from_file ? unknown : zero);
        auto flip = [](Bit x) { return x == zero ? one : x == one ? zero : unknown; };
        auto &gates = *circuit.gates;
        auto out = gates.begin();
        for (auto it = gates.begin(); it != gates.end(); ++it)
        {
            auto &g = *it;
            if (g.op_name == OP::MOD_NOISE)
                continue;
            Bit &target = value.at(g.qubit);
            switch (g.op_name)
            {
            case OP::RESET:
            {
                const auto before = target;
                target = zero;
                if (before == zero)
                    continue;
                if (before == one)
                    g.op_name = OP::X;
                break;
            }
            case OP::X: case OP::Y:
                target = flip(target);
                break;
            case OP::CX: case OP::CY:
                if (value.at(g.ctrl) == one)
                    target = flip(target);
                else if (value.at(g.ctrl) == unknown)
                    target = unknown;
                break;
            case OP::SWAP:
                std::swap(target, value.at(g.ctrl));
                break;
            case OP::ID: case OP::DELAY: case OP::Z: case OP::S: case OP::SDG:
            case OP::T: case OP::TDG: case OP::RI: case OP::P: case OP::RZ:
            case OP::CZ: case OP::CS: case OP::CSDG: case OP::CT: case OP::CTDG:
            case OP::CP: case OP::CRZ: case OP::RZZ:
                break;
            default:
                target = unknown;
                if (g.ctrl >= 0)
                    value.at(g.ctrl) = unknown;
            }
            if (out != it)
                *out = g;
            ++out;
        }
        gates.erase(out, gates.end());
    }

    struct ResetStep
    {
        std::shared_ptr<Circuit> prefix;
        IdxType bit;
        IdxType selected = 0;
        double mass = 0;
    };

    // Histories are traversed depth first. The step data is shared by siblings
    // and records the projection needed to replay an occupied path exactly.
    class ShotBranches
    {
        QuantumState &state;
        Slice slice;
        const std::string &path, &format;
        std::vector<ResetStep> steps;
        std::shared_ptr<Circuit> suffix;
        IdxType terminal = 0;
        bool local_suffix = true;
        bool need_state, fidelity;
        std::map<IdxType, IdxType> &counts;

        void initialize()
        {
            if (path.empty())
                state.reset_state();
            else
                state.set_initial(path, format);
        }

        void evolve(const std::shared_ptr<Circuit> &part)
        {
            if (!part->is_empty())
                state.sim(part);
        }

        void require_reference(IdxType mask) const
        {
            if (fidelity && !slice.pure_after(mask))
                throw std::invalid_argument("--fidelity has no unique pure reference after an entangled RESET");
        }

        void sample(IdxType shots, bool last)
        {
            suffix->MA(shots);
            state.sim(suffix);
            suffix->gates->pop_back();
            const auto *raw = state.get_results();
            const IdxType selected = raw[shots - 1] & terminal;
            for (IdxType i = 0; i < shots; ++i)
                ++counts[raw[i] & ~terminal];

            // Final readout samples every bit. Only the erased wires select
            // the trajectory: projecting any other bit would lose coherence.
            if (last && terminal && need_state)
            {
                require_reference(terminal);
                const auto w = slice.weights(terminal, selected);
                slice.project(terminal, selected, w.selected);
            }
        }

        void replay(size_t depth)
        {
            initialize();
            for (size_t i = 0; i < depth; ++i)
            {
                const auto &step = steps[i];
                evolve(step.prefix);
                slice.project(step.bit, step.selected, step.mass);
            }
            evolve(steps[depth].prefix);
        }

        void visit(size_t depth, IdxType shots, bool last)
        {
            if (depth == steps.size())
                return sample(shots, last);

            auto &step = steps[depth];
            evolve(step.prefix);
            const auto w = slice.weights(step.bit, step.bit);
            if (w.other && w.selected)
                require_reference(step.bit);
            const auto split = slice.split(shots, w);
            const IdxType last_count = split.last_one ? split.ones : shots - split.ones;
            const IdxType other_count = shots - last_count;
            const IdxType last_bits = split.last_one ? step.bit : 0;
            const double last_mass = split.last_one ? w.selected : w.other;

            // The CDF overwrites m_real. Only m_imag survives a local suffix,
            // and nested branches can reuse it or reinitialize the state.
            const bool save = other_count && slice.spare && step.bit < slice.size &&
                              depth + 1 == steps.size() && local_suffix;
            if (other_count)
            {
                if (save)
                    slice.sibling(step.bit, last_bits, last_mass, false);
                step.selected = step.bit ^ last_bits;
                step.mass = split.last_one ? w.other : w.selected;
                slice.project(step.bit, step.selected, step.mass);
                visit(depth + 1, other_count, false);
                if (!save)
                    replay(depth);
            }
            step.selected = last_bits;
            step.mass = last_mass;
            if (save)
                slice.sibling(step.bit, last_bits, last_mass, true);
            else
                slice.project(step.bit, last_bits, last_mass);
            visit(depth + 1, last_count, last);
        }

    public:
        ShotBranches(QuantumState &state, Circuit &circuit, const std::string &path,
                     const std::string &format, bool need_state, bool fidelity,
                     std::map<IdxType, IdxType> &counts)
            : state(state), slice(state.reset_slice()), path(path), format(format),
              suffix(std::make_shared<Circuit>(circuit.num_qubits())),
              need_state(need_state || fidelity), fidelity(fidelity), counts(counts)
        {
            simplify(circuit, !path.empty());
            // Build the segments backwards. Final measurements have already
            // been recorded in the parser's classical register map.
            auto part = suffix;
            IdxType used = 0;
            for (auto it = circuit.gates->rbegin(); it != circuit.gates->rend(); ++it)
            {
                const IdxType bit = IdxType{1} << it->qubit;
                if (it->op_name == OP::RESET)
                {
                    if (!(used & bit))
                        terminal |= bit;
                    else
                    {
                        std::reverse(part->gates->begin(), part->gates->end());
                        part = std::make_shared<Circuit>(circuit.num_qubits());
                        steps.push_back({part, bit});
                    }
                    used &= ~bit;
                    continue;
                }
                used |= bit;
                if (it->ctrl >= 0)
                    used |= IdxType{1} << it->ctrl;
                if (part == suffix && used >= slice.size)
                    local_suffix = false;
                part->gates->push_back(*it);
            }
            std::reverse(part->gates->begin(), part->gates->end());
            std::reverse(steps.begin(), steps.end());
        }

        void run(IdxType shots)
        {
            initialize();
            visit(0, shots, true);
        }
    };
}
