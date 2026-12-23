#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <iostream>
#include <memory>
#include <fstream>
#include <sstream>
#include <string>
#include <cstring>
#include <utility>
#include <vector>

#include "parser_util.hpp"
#include "lexer.hpp"
#include "private/nlohmann/json.hpp"

#include "nwq_util.hpp"
#include "state.hpp"
#include "private/gate_factory/dm_gate.hpp"
#include "circuit.hpp"
#include "reset_execution.hpp"

using namespace std;
using namespace NWQSim;
using namespace lexertk;
using namespace nlohmann;

// Counts include classical bits written by mid-circuit measurements, and
// classical registers are reset to 0 at the start of every shot.
#define NWQSIM_QASM_MIDCIRCUIT_COUNTS 1

class qasm_parser
{
public:
    qasm_parser() {}
    ~qasm_parser();

    void load_qasm_file(const std::string filename);
    void load_qasm_string(std::string qasm_string);
    void load_qobj_file(const std::string filename);
    void load_qobj_string(const std::string qobj_string);

    void print_metrics();
    IdxType num_qubits();
    bool has_mid_measurements() const { return multi_shot && !measure_all; }

    // Instruction addresses identify positions, including conditional bodies.
    // Both runs use the same immutable parsed instructions.
    using History = vector<pair<const qasm_gate *, IdxType>>;
    map<string, IdxType> *execute(shared_ptr<QuantumState> state, std::string initpath, std::string init_format,
                                  IdxType repetition, bool need_state = true, bool fidelity = false, History *history = nullptr);

private:
    /* data */
    map<string, qreg> list_qregs;
    map<string, creg> list_cregs;

    map<string, defined_gate> list_defined_gates;
    vector<qasm_gate> *list_gates = NULL;
    uint64_t terminal_readout = 0;

    IdxType global_qubit_offset = 0;

    vector<token> cur_inst;

    bool has_reset = false;
    std::unique_ptr<std::mt19937> reset_rng;
    History *record = nullptr;
    bool check_reset_reference = false;
    bool multi_shot = false;
    bool measure_all = true;
    bool skip_if = false;

    /* QASM Loading Util */
    std::unique_ptr<std::istream> qasmStreamPtr;
    std::unique_ptr<std::istream> qobjStreamPtr;

    /* Helper Functions */
    void parse_qasm();
    void parse_qobj();
    void parse_gate_defination();

    void parse_gate(vector<token> &inst, vector<qasm_gate> *gates);
    void parse_native_gate(vector<token> &inst, vector<qasm_gate> *gates);
    void parse_defined_gate(vector<token> &inst, vector<qasm_gate> *gates);

    void classify_measurements();
    map<string, IdxType> *sample_readouts(const shared_ptr<QuantumState> &state, const string &path,
                                          const string &format, IdxType shots);

    void execute_gate(shared_ptr<QuantumState> state, std::shared_ptr<NWQSim::Circuit> circuit, const qasm_gate &gate);
    IdxType *sub_execute(shared_ptr<QuantumState> state, std::string init_path, std::string init_format, IdxType repetition);

    void dump_defined_gates();
    void dump_cur_inst();
    void dump_gates();
};

void qasm_parser::parse_qasm()
{
    if ((*qasmStreamPtr).fail())
        throw runtime_error("qasm is not well configured (failed read or failed load)!\n");
    generator gen;
    helper::symbol_replacer sr;
    sr.add_replace("pi", "pi", token::e_pi);
    sr.add_replace("sin", "sin", token::e_func);
    sr.add_replace("cos", "cos", token::e_func);
    list_gates = new vector<qasm_gate>;
    string line;
    size_t line_number = 0;
    bool in_gate = false;
    while (getline(*qasmStreamPtr, line))
    {
        ++line_number;
        transform(line.begin(), line.end(), line.begin(), [](unsigned char c) { return std::toupper(c); });
        if (!gen.process(line))
            throw runtime_error("Invalid QASM token on line " + std::to_string(line_number));
        sr.process(gen);
        for (size_t i = 0; i < gen.size(); ++i)
        {
            // A semicolon (e_eof) ends a top-level instruction. Preserve
            // semicolons inside a gate body for parse_gate_defination().
            const auto type = gen[i].type;
            if (type == token::e_eof && cur_inst.empty())
                continue;
            cur_inst.push_back(std::move(gen[i]));
            if (type == token::e_lcrlbracket)
                in_gate = true;
            if (type == token::e_rcrlbracket)
                in_gate = false;
            else if (in_gate || type != token::e_eof)
                continue;

            if (cur_inst[INST_NAME].value == OPENQASM || cur_inst[INST_NAME].value == "INCLUDE")
            {
                // Standard gates are built in.
                cur_inst.clear();
                continue;
            }

            if (cur_inst[INST_NAME].value == QREG)
            // parse qubit registers
            {
                qreg qreg;
                qreg.name = cur_inst[INST_REG_NAME].value;
                qreg.width = stoi(cur_inst[INST_REG_WIDTH].value);
                qreg.offset = global_qubit_offset;

                global_qubit_offset += qreg.width;

                list_qregs.insert({qreg.name, qreg});

                if (global_qubit_offset > 63)
                    skip_if = true;
            }
            else if (cur_inst[INST_NAME].value == CREG)
            // parse classical registers
            {
                creg creg;
                creg.name = cur_inst[INST_REG_NAME].value;
                creg.width = stoi(cur_inst[INST_REG_WIDTH].value);
                creg.qubit_indices.insert(creg.qubit_indices.end(), creg.width, UN_DEF);
                list_cregs.insert({creg.name, creg});
            }
            else if (cur_inst[INST_NAME].value == GATE)
            // parse custom gate definations
            {
                parse_gate_defination();
            }
            else if (cur_inst[INST_NAME].value == IF)
            // parse if statement
            {
                if (!skip_if)
                {
                    qasm_gate cur_gate;
                    cur_gate.name = IF;
                    cur_gate.creg_name = cur_inst[INST_IF_CREG].value;
                    cur_gate.if_creg_val = stoll(cur_inst[INST_IF_VAL].value);
                    cur_gate.conditional_inst = new vector<qasm_gate>;
                    // Keep the trailing eof token: get_qubits checks for it, and
                    // reads one past the end of the slice without it
                    auto c_inst = slices(cur_inst, INST_IF_INST_START, cur_inst.size());
                    parse_gate(c_inst, cur_gate.conditional_inst);
                    list_gates->push_back(cur_gate);
                    multi_shot = true;
                }
            }
            else if (cur_inst[INST_NAME].value == MODIFY_NOISE)
            {
                size_t qubit_start_index = 3;
                ValType value = 0;
                if (cur_inst.size() < 5)
                    throw std::invalid_argument("MODIFY_NOISE requires an operation, parameter and target");
                if (cur_inst[1].value != "RESET")
                {
                    // The lexer emits a leading sign separately. A fixed target
                    // offset used to look up the number in -0.1 as a register.
                    if (cur_inst[3].type == token::e_sub)
                        throw std::invalid_argument("MODIFY_NOISE requires a nonnegative value for " + cur_inst[2].value);
                    if (cur_inst[3].type == token::e_add)
                        ++qubit_start_index;
                    if (qubit_start_index + 2 >= cur_inst.size())
                        throw std::invalid_argument("MODIFY_NOISE requires a value and a target");
                    const auto &literal = cur_inst[qubit_start_index++].value;
                    size_t used = 0;
                    try
                    {
                        value = stod(literal, &used);
                    }
                    catch (const std::logic_error &)
                    {
                        throw std::invalid_argument("Invalid MODIFY_NOISE value " + literal);
                    }
                    if (used != literal.size() || std::isnan(value))
                        throw std::invalid_argument("Invalid MODIFY_NOISE value " + literal);
                }

                auto qubits = get_qubits(cur_inst, qubit_start_index, cur_inst.size() - 1, list_qregs);

                for (IdxType i = 0; i < qubits.first; i++)
                {
                    qasm_gate cur_gate;
                    cur_gate.name = MODIFY_NOISE;
                    cur_gate.mod_type = cur_inst[1].value;
                    cur_gate.noise_name = cur_inst[2].value;
                    cur_gate.noise_value = value;

                    for (size_t j = 0; j < qubits.second.size(); j++)
                    {
                        if (qubits.second[j].size() == 1)
                            cur_gate.qubits.push_back(qubits.second[j][0]);
                        else
                            cur_gate.qubits.push_back(qubits.second[j][i]);
                    }
                    list_gates->push_back(cur_gate);
                }
            }
            else
            // parse quantum gates
            {
                parse_gate(cur_inst, list_gates);
            }
            cur_inst.clear();
        }
    }
    if (!cur_inst.empty())
        throw runtime_error(in_gate ? "Unterminated QASM gate definition" : "Missing semicolon in QASM input");
    classify_measurements();
    // dump_defined_gates();
    // dump_gates();
}

static void append_ccx_qubits(std::vector<std::vector<IdxType>> &qubits, IdxType qubit0, IdxType qubit1, IdxType qubit2)
{
    // H(qubit2);
    qubits.push_back({qubit2});
    // CX(qubit1, qubit2);
    qubits.push_back({qubit1, qubit2});
    // TDG(qubit2);
    qubits.push_back({qubit2});
    // CX(qubit0, qubit2);
    qubits.push_back({qubit0, qubit2});
    // T(qubit2);
    qubits.push_back({qubit2});
    // CX(qubit1, qubit2);
    qubits.push_back({qubit1, qubit2});
    // T(qubit1);
    qubits.push_back({qubit1});
    // TDG(qubit2);
    qubits.push_back({qubit2});
    // CX(qubit0, qubit2);
    qubits.push_back({qubit0, qubit2});
    // T(qubit2);
    qubits.push_back({qubit2});
    // CX(qubit0, qubit1);
    qubits.push_back({qubit0, qubit1});
    // T(qubit0);
    qubits.push_back({qubit0});
    // TDG(qubit1);
    qubits.push_back({qubit1});
    // H(qubit2);
    qubits.push_back({qubit2});
    // CX(qubit0, qubit1);
    qubits.push_back({qubit0, qubit1});
}

void qasm_parser::print_metrics()
{
    IdxType n_qubits = num_qubits();

    // Track the total number of single-qubit gates and two-qubit gates in the circuit
    IdxType n_measure = 0;

    std::vector<std::vector<IdxType>> target_qubits; // Store the target qubits of each gate
    for (IdxType i = 0; i < list_gates->size(); i++)
    {
        if (list_gates->at(i).name == MEASURE)
        {
            n_measure++;
            continue;
        }
        else if (list_gates->at(i).name == IF || list_gates->at(i).name == MODIFY_NOISE || list_gates->at(i).name == BARRIER)
        {
            continue;
        }
        else if (list_gates->at(i).name == "CCX")
        {
            append_ccx_qubits(target_qubits, list_gates->at(i).qubits[0], list_gates->at(i).qubits[1], list_gates->at(i).qubits[2]);
        }
        else if (list_gates->at(i).name == "CSWAP")
        {
            // CX(qubit2, qubit1);
            target_qubits.push_back({list_gates->at(i).qubits[2], list_gates->at(i).qubits[1]});
            // CCX(qubit0, qubit1, qubit2);
            append_ccx_qubits(target_qubits, list_gates->at(i).qubits[0], list_gates->at(i).qubits[1], list_gates->at(i).qubits[2]);
            // CX(qubit2, qubit1);
            target_qubits.push_back({list_gates->at(i).qubits[2], list_gates->at(i).qubits[1]});
        }
        else
        {
            target_qubits.push_back(list_gates->at(i).qubits);
        }
    }

    // Loop over each gate in the circuit and update the depth of the corresponding qubits
    // Initialize a vector to track the current depth of each qubit
    std::vector<IdxType> qubit_depth(n_qubits, 0);
    // Initialize a vector to track the number of two-qubit gates applied to each qubit
    std::vector<IdxType> qubit_g2_gates(n_qubits, 0);
    IdxType g1_gates = 0;
    IdxType g2_gates = 0;
    IdxType max_depth = 0;
    IdxType one_q_gates = 0;
    IdxType two_q_gates = 0;

    for (IdxType i = 0; i < target_qubits.size(); i++)
    {
        IdxType target = target_qubits[i][0];
        IdxType ctrl = target_qubits[i].size() == 1 ? -1 : target_qubits[i][1];

        // Calculate the depth of this gate based on the depths of the control and target qubits
        IdxType depth;
        if (ctrl == -1)
        {
            // Single-qubit gate
            depth = qubit_depth[target] + 1;
            g1_gates++;
        }
        else
        {
            // Two-qubit gate
            depth = std::max(qubit_depth[ctrl], qubit_depth[target]) + 1;
            g2_gates++;

            // Increment the number of two-qubit gates applied to each qubit
            qubit_g2_gates[ctrl]++;
            qubit_g2_gates[target]++;

            if (ctrl == target)
                printf("Exception: target==ctrl\n");
        }
        // Update the depth of the control and target qubits
        if (ctrl == -1)
        {
            one_q_gates++;
        }
        else
        {
            qubit_depth[ctrl] = depth;
            two_q_gates++;
        }
        qubit_depth[target] = depth;
        // Update the maximum depth if the current depth is greater than the previous maximum
        if (depth > max_depth)
        {
            max_depth = depth;
        }
    }

    n_measure = n_measure == 0 ? n_qubits : n_measure; // If no measurements are present, assume measure all qubits

    // Calculate the gate density, retention lifespan, and entanglement variance of the circuit
    ValType gate_density = (g1_gates + 2 * g2_gates) / (ValType)(max_depth * n_qubits);
    ValType retention_lifespan = log(max_depth);
    ValType measurement_density = log((ValType)max_depth * n_qubits) / (ValType)n_measure;

    IdxType sum_g2_gates = 0;
    for (auto val : qubit_g2_gates)
    {
        sum_g2_gates += val;
    }
    ValType average_g2_gates = sum_g2_gates / (ValType)n_qubits;

    ValType entanglement_var = 0;
    for (auto val : qubit_g2_gates)
    {
        entanglement_var += log(pow(val - average_g2_gates, 2) + 1);
    }
    entanglement_var /= n_qubits;

    // Print the results to the console
    safe_print("Circuit Depth: %lld; One-qubit Gates: %lld; Two-qubit Gates: %lld; Gate Density: %.4lf; Retention Lifespan: %.4lf; Measurement Density: %.4lf; Entanglement Variance: %.4lf\n\n",
               max_depth, one_q_gates, two_q_gates, gate_density, retention_lifespan, measurement_density, entanglement_var);
}

void qasm_parser::load_qasm_file(const std::string filename)
{
    qasmStreamPtr = std::make_unique<std::ifstream>(filename);
    if (!*qasmStreamPtr)
        throw runtime_error("Cannot open QASM file " + filename);
    parse_qasm();
}

void qasm_parser::load_qasm_string(std::string qasm_string)
{
    // The string entry point also accepts an omitted final semicolon.
    const auto last = qasm_string.find_last_not_of(" \t\r\n");
    if (last != string::npos && qasm_string[last] != ';' && qasm_string[last] != '}')
        qasm_string += "\n;";
    qasmStreamPtr = std::make_unique<std::istringstream>(qasm_string);
    parse_qasm();
}

void qasm_parser::parse_qobj()
{
    if ((*qobjStreamPtr).fail())
        throw runtime_error("qobj is not well configured (failed read or failed load)!\n");
    json qobj = json::parse(*qobjStreamPtr);
    list_gates = new vector<qasm_gate>;

    //================ QREG ==================
    for (auto qr : qobj["header"]["qreg_sizes"])
    {
        qreg qreg;
        qreg.name = qr[0];
        qreg.width = qr[1];
        qreg.offset = global_qubit_offset;
        global_qubit_offset += qreg.width;
        list_qregs.insert({qreg.name, qreg});
        if (global_qubit_offset > 63)
            skip_if = true;
    }
    //================ CREG ==================
    for (auto cr : qobj["header"]["creg_sizes"])
    {
        creg creg;
        creg.name = cr[0];
        creg.width = cr[1];
        creg.qubit_indices.insert(creg.qubit_indices.end(), creg.width, UN_DEF);
        list_cregs.insert({creg.name, creg});
    }

    //================ CREG ==================
    for (auto is : qobj["instructions"])
    {
        string op = is["name"];
        transform(op.begin(), op.end(), op.begin(), ::toupper);

        if (op == "MEASURE")
        {
            qasm_gate gate;
            gate.name = MEASURE;
            gate.measured_qubit_index = is["qubits"][0];
            IdxType idx = is["memory"][0];
            // cout << (qobj["header"]["clbit_labels"])[idx][0] << endl;
            gate.creg_name = (qobj["header"]["clbit_labels"])[idx][0];
            gate.creg_index = (qobj["header"]["clbit_labels"])[idx][1];
            list_gates->push_back(gate);
        }
        else if (op == "BARRIER")
        {
        }
        else
        {
            qasm_gate gate;
            gate.name = op;
            for (auto p : is["params"])
                gate.params.push_back(p);
            for (auto q : is["qubits"])
                gate.qubits.push_back(q);
            list_gates->push_back(gate);
        }
    }
    classify_measurements();
}

void qasm_parser::load_qobj_file(const std::string filename)
{
    qobjStreamPtr = std::make_unique<std::ifstream>(filename, ios::binary);
    if (!*qobjStreamPtr)
        throw runtime_error("Cannot open Qobj file " + filename);
    parse_qobj();
}

void qasm_parser::load_qobj_string(const std::string qobj_string)
{
    qobjStreamPtr = std::make_unique<std::istringstream>(std::istringstream(qobj_string));
    parse_qobj();
}

void qasm_parser::dump_cur_inst()
{
    for (size_t i = 0; i < cur_inst.size(); ++i)
    {
        printf("%s ", cur_inst[i].value.c_str());
    }
    cout << endl;
}

void qasm_parser::parse_gate_defination()
{
    defined_gate defined_gate;
    defined_gate.name = cur_inst[INST_GATE_NAME].value;

    IdxType lcurly_pos = -1;
    for (size_t i = 0; i < cur_inst.size(); i++)
        if (cur_inst[i].type == token::e_lcrlbracket)
        {
            lcurly_pos = i;
            break;
        }

    inst_indicies gate_indices = get_indices(cur_inst, 1, lcurly_pos);
    if (gate_indices.param_start != -1)
    {
        for (auto p : slices(cur_inst, gate_indices.param_start, gate_indices.param_end))
        {
            if (p.type == token::e_comma)
                continue;
            else if (p.type == token::e_symbol)
                defined_gate.params.push_back(p.value);
            else
                cout << "INVALID PARAM FOR GATE DEFINATION " << p.value << endl;
        }
    }

    for (auto q : slices(cur_inst, gate_indices.qubit_start, gate_indices.qubit_end))
    {
        if (q.type == token::e_comma)
            continue;
        else if (q.type == token::e_symbol)
            defined_gate.qubits.push_back(q.value);
        else
            cout << "INVALID PARAM FOR GATE DEFINATION " << q.value << endl;
    }

    IdxType cur_start = lcurly_pos + 1;

    for (size_t i = lcurly_pos + 1; i < cur_inst.size(); i++)
        if (cur_inst[i].type == token::e_eof)
        {
            defined_gate.instructions.push_back(slices(cur_inst, cur_start, i + 1));
            cur_start = i + 1;
        }
    list_defined_gates.insert({defined_gate.name, defined_gate});
}

void qasm_parser::parse_gate(vector<token> &inst, vector<qasm_gate> *gates)
{
    if (inst[INST_NAME].value == MEASURE)
    {
        if (inst.size() == 12)
        {
            qasm_gate cur_gate;
            cur_gate.name = MEASURE;
            cur_gate.measured_qubit_index = list_qregs.at(inst[INST_MEASURE_QREG_NAME].value).offset + stoll(inst[INST_MEASURE_QREG_BIT].value);
            cur_gate.creg_name = inst[INST_MEASURE_CREG_NAME].value;
            cur_gate.creg_index = stoll(inst[INST_MEASURE_CREG_BIT].value);
            gates->push_back(cur_gate);
        }
        else
        {
            qreg qreg = list_qregs.at(inst[INST_MEASURE_QREG_NAME].value);

            for (IdxType i = 0; i < qreg.width; i++)
            {
                qasm_gate cur_gate;
                cur_gate.name = MEASURE;
                cur_gate.measured_qubit_index = qreg.offset + i;
                cur_gate.creg_name = inst[4].value;
                cur_gate.creg_index = i;
                gates->push_back(cur_gate);
            }
        }
    }
    else
    {
        auto it = list_defined_gates.find(inst[INST_NAME].value);

        if (it != list_defined_gates.end())
            parse_defined_gate(inst, gates);
        else if (find(begin(DEFAULT_GATES), end(DEFAULT_GATES), inst[INST_NAME].value) != end(DEFAULT_GATES))
            parse_native_gate(inst, gates);
        else if (inst[INST_NAME].value != BARRIER)
        {
            cout << "Undefined instruction: ";
            for (auto t : inst)
                cout << t.value << " ";
            cout << endl;
        }
    }
}

void qasm_parser::parse_native_gate(vector<token> &inst, vector<qasm_gate> *gates)
{
    inst_indicies indices = get_indices(inst, 0, inst.size());

    auto params = get_params(inst, indices.param_start, indices.param_end);
    auto qubits = get_qubits(inst, indices.qubit_start, indices.qubit_end, list_qregs);

    for (IdxType i = 0; i < qubits.first; i++)
    {
        qasm_gate gate;
        gate.name = inst[INST_NAME].value;

        for (auto p : params)
            gate.params.push_back(p);

        for (size_t j = 0; j < qubits.second.size(); j++)
        {
            if (qubits.second[j].size() == 1)
                gate.qubits.push_back(qubits.second[j][0]);
            else
                gate.qubits.push_back(qubits.second[j][i]);
        }
        gates->push_back(gate);
    }
}

IdxType find_index(vector<string> &vec, string target)
{
    for (size_t i = 0; i < vec.size(); i++)
        if (vec[i] == target)
            return i;

    return -1;
}

void dump_inst(vector<token> &inst)
{
    for (size_t i = 0; i < inst.size(); ++i)
    {
        printf("%s ", inst[i].value.c_str());
    }
    cout << endl;
}

void qasm_parser::parse_defined_gate(vector<token> &inst, vector<qasm_gate> *gates)
{
    auto gate_def = list_defined_gates.at(inst[INST_NAME].value);

    auto indices = get_indices(inst, 0, inst.size());

    auto params = get_params(inst, indices.param_start, indices.param_end);
    auto qubits = get_qubits(inst, indices.qubit_start, indices.qubit_end, list_qregs);

    for (IdxType i = 0; i < qubits.first; i++)
    {
        vector<IdxType> cur_qubits;

        for (size_t j = 0; j < qubits.second.size(); j++)
            if (qubits.second[j].size() == 1)
                cur_qubits.push_back(qubits.second[j][0]);
            else
                cur_qubits.push_back(qubits.second[j][i]);

        for (auto sub_inst : gate_def.instructions)
        {
            vector<token> dup_inst(sub_inst);

            for (auto &t : dup_inst)
            {
                IdxType param_idx = find_index(gate_def.params, t.value);
                IdxType qubit_idx = find_index(gate_def.qubits, t.value);

                if (param_idx != -1 && qubit_idx != -1)
                    throw runtime_error("Can't use same symbol for both parameter and qubits");

                if (param_idx != -1)
                {
                    t.type = token::e_number;
                    t.value = to_string(params[param_idx]);
                }
                else if (qubit_idx != -1)
                {
                    t.type = token::e_number;
                    t.value = to_string(cur_qubits[qubit_idx]);
                }
            }
            parse_gate(dup_inst, gates);
        }
    }
}

void qasm_parser::dump_defined_gates()
{
    for (const auto &entry : list_defined_gates)
    {
        auto gatename = entry.first;
        auto gate = entry.second;
        cout << gatename << endl
             << "Params " << gate.params.size() << ":";

        for (auto p : gate.params)
            cout << p << " ";
        cout << endl
             << "Qubits " << gate.qubits.size() << ":";

        for (auto q : gate.qubits)
            cout << q << " ";
        cout << endl
             << "Insts:\n";

        for (auto vec : gate.instructions)
        {
            for (auto t : vec)
                cout << t.value << " ";
            cout << endl;
        }
        cout << endl;
    }
}

void print_gate(qasm_gate gate, bool indent = false)
{
    if (indent)
        cout << "\t";
    if (gate.name == MEASURE)
    {
        cout << "M " << gate.measured_qubit_index << " -> " << gate.creg_name << "[" << gate.creg_index << "];\n";
    }
    else
    {
        cout << gate.name << " ";

        if (gate.params.size() > 0)
        {
            cout << "\b(";
            for (auto p : gate.params)
                cout << p << ",";
            cout << "\b) ";
        }

        for (auto q : gate.qubits)
            cout << q << ",";

        cout << "\b;\n";
    }
}

void qasm_parser::dump_gates()
{
    for (const auto &gate : *list_gates)
    {
        if (gate.name == IF)
        {
            cout << gate.name << " " << gate.creg_name << " == " << gate.if_creg_val << ":\n";

            for (const auto &c_gate : *gate.conditional_inst)
            {
                print_gate(c_gate, true);
            }
        }
        else
        {
            print_gate(gate);
        }
    }
}

IdxType qasm_parser::num_qubits() { return global_qubit_offset; }

void qasm_parser::classify_measurements()
{
    bool final_measurements = true;

    for (auto it = list_gates->rbegin(); it != list_gates->rend(); ++it)
    {
        if (it->name == MEASURE)
        {
            // A second calibrated readout of the same wire is a new event.
            // Only the last can be folded into the terminal readout mask.
            const auto wire = it->measured_qubit_index;
            const bool repeated = Config::ENABLE_NOISE && wire >= 0 && wire < 64 &&
                                  (terminal_readout & (uint64_t{1} << wire));
            it->final_measurements = final_measurements && !repeated;

            // Measured classical registers are the output (don't measure all qubits)
            measure_all = false;
            if (it->final_measurements)
            {
                if (it->measured_qubit_index >= 0 && it->measured_qubit_index < 64)
                    terminal_readout |= uint64_t{1} << it->measured_qubit_index;
            }
            else
                multi_shot = true; // If there are intermediate measurements, we need to run the circuit multiple times
        }
        else
        {
            // A conditional measurement selects classical-register output
            // for every shot, including shots on which its branch is skipped.
            if (it->name == IF)
            {
                for (const auto &instruction : *it->conditional_inst)
                {
                    if (instruction.name == MEASURE)
                        measure_all = false;
                    if (instruction.name == "RESET")
                        has_reset = true;
                }
            }
            else if (it->name == "RESET")
                has_reset = true;
            final_measurements = false;
        }
    }
}

map<string, IdxType> *qasm_parser::execute(shared_ptr<QuantumState> state, std::string initpath, std::string init_format,
                                           IdxType repetition, bool need_state, bool fidelity, History *history)
{
    if (repetition < 1)
        throw std::invalid_argument("--shots must be positive");
    record = nullptr;
    check_reset_reference = false;
    if (history)
        history->clear();
    if (has_reset)
    {
        reset_rng.reset();
        if (multi_shot && state->sim_type == SimType::SV)
        {
            // Derive once from a copy of the backend's already synchronized
            // generator (including set_seed). Leave all explicit draws intact.
            auto source = state->reset_slice().rng;
            std::seed_seq seed{0x52455345u, static_cast<unsigned>(source()), static_cast<unsigned>(source())};
            reset_rng = std::make_unique<std::mt19937>(seed);
        }
        if (!multi_shot && state->sim_type == SimType::SV)
        {
            auto circuit = std::make_shared<Circuit>(num_qubits());
            for (auto &entry : list_cregs)
                entry.second.val = 0;
            for (const auto &gate : *list_gates)
                execute_gate(state, circuit, gate);
            map<IdxType, IdxType> counts;
            NWQSim::reset::ShotBranches(*state, *circuit, initpath, init_format, need_state, fidelity, counts).run(repetition);
            return measure_all ? to_binary_dictionary(num_qubits(), counts) : convert_dictionary(counts, list_cregs);
        }
    }
    if (multi_shot && !measure_all)
    {
        if (state->sim_type == SimType::DM && Config::ENABLE_NOISE && !need_state && !fidelity && !history)
            if (auto *counts = sample_readouts(state, initpath, init_format, repetition))
                return counts;

        // Mid-circuit measurements store their outcomes in the classical
        // registers, which change from shot to shot: convert every shot right
        // away (aggregating by final basis state first would lose them)
        auto counts = std::make_unique<map<string, IdxType>>();
        for (IdxType i = 0; i < repetition; i++)
        {
            if (fidelity && i == repetition - 1)
            {
                record = history;
                check_reset_reference = reset_rng != nullptr;
            }
            IdxType *sub_result = sub_execute(state, initpath, init_format, 1);
            string key = convert_outcome(sub_result[0], list_cregs);
            if (key.size() > 0)
                (*counts)[key] += 1;
        }
        return counts.release();
    }

    map<IdxType, IdxType> result_dict;
    if (multi_shot)
    {
        for (IdxType i = 0; i < repetition; i++)
        {
            check_reset_reference = fidelity && reset_rng && i == repetition - 1;
            ++result_dict[sub_execute(state, initpath, init_format, 1)[0]];
        }
    }
    else
    {
        const IdxType *results = sub_execute(state, initpath, init_format, repetition);
        for (IdxType i = 0; i < repetition; i++)
            ++result_dict[results[i]];
    }
    if (measure_all)
        return to_binary_dictionary(global_qubit_offset, result_dict);
    else
        return convert_dictionary(result_dict, list_cregs);
}

// Entered only for calibrated DM counts that would otherwise replay every shot.
map<string, IdxType> *qasm_parser::sample_readouts(const shared_ptr<QuantumState> &state, const string &path,
                                                   const string &format, IdxType shots)
{
    auto first = list_gates->cend();
    while (first != list_gates->cbegin() && (first - 1)->name == MEASURE)
        --first;
    if (first == list_gates->cend() ||
        any_of(list_gates->cbegin(), first, [](const qasm_gate &g) { return g.name == MEASURE || g.name == IF; }))
        return nullptr;

    // Precompute classical output positions in convert_outcome order, retaining
    // every event even if a later write will overwrite the same classical bit.
    string key;
    map<string, size_t> ends;
    for (const auto &[name, reg] : list_cregs)
    {
        if (!key.empty())
            key += ' ';
        key.append(reg.width, '0');
        ends[name] = key.size();
    }
    struct Flip
    {
        double from_zero, from_one;
    };
    struct Event
    {
        IdxType mask;
        size_t pos;
        const Flip *flip;
    };
    vector<Event> events;
    vector<Flip> flips(num_qubits());
    IdxType seen = 0, repeated = 0;
    for (auto it = first; it != list_gates->cend(); ++it)
    {
        const IdxType q = it->measured_qubit_index;
        if (q < 0 || q >= num_qubits() || it->creg_index < 0 || it->creg_index >= list_cregs.at(it->creg_name).width)
            throw invalid_argument("Invalid terminal measurement index");
        const IdxType mask = IdxType{1} << q;
        const size_t pos = ends.at(it->creg_name) - 1 - it->creg_index;
        events.push_back({mask, pos, (seen & mask) ? &flips[q] : nullptr});
        repeated |= seen & mask;
        seen |= mask;
    }
    if (!repeated)
        return nullptr;

    // MA gives the joint first read of each wire, including its local channel.
    // A subsequent read starts from the basis state projected by its predecessor.
    if (path.empty())
        state->reset_state();
    else
        state->set_initial(path, format);
    auto circuit = make_shared<Circuit>(num_qubits());
    for (auto it = list_gates->cbegin(); it != first; ++it)
        execute_gate(state, circuit, *it);
    circuit->MA(shots, terminal_readout);
    state->sim(circuit);
    const auto *samples = state->get_results();
    auto ctx = state->readout_context();
    if (!ctx.noise)
        throw logic_error("Missing readout calibration");

    // Columns |0><0| and |1><1| give P(1|0) and P(0|1) for this layout
    // after all MODIFY_NOISE instructions. Compute once per repeated wire.
    for (IdxType q = 0; q < num_qubits(); ++q)
        if (repeated & (IdxType{1} << q))
        {
            std::complex<double> sp[4][4]{};
            getMeasureSP(*ctx.noise, sp[0], q);
            flips[q] = {sp[3][0].real(), sp[0][3].real()};
        }

    auto counts = make_unique<map<string, IdxType>>();
    std::uniform_real_distribution<double> uniform;
    for (IdxType i = 0; i < shots; ++i)
    {
        IdxType bits = samples[i];
        for (const auto &event : events)
        {
            if (event.flip)
            {
                const auto &p = *event.flip;
                if (uniform(ctx.rng) < ((bits & event.mask) ? p.from_one : p.from_zero))
                    bits ^= event.mask;
            }
            key[event.pos] = (bits & event.mask) ? '1' : '0';
        }
        ++(*counts)[key];
    }
    return counts.release();
}

IdxType *qasm_parser::sub_execute(shared_ptr<QuantumState> state, std::string init_path, std::string init_format, IdxType repetition)
{
    // Classical registers start at 0 in every shot: otherwise an `if` (or the
    // reported counts) would see values left over from the previous shot
    for (auto &entry : list_cregs)
        entry.second.val = 0;

    if (init_path != "")
    {
        state->set_initial(init_path, init_format);
    }
    else
    {
        state->reset_state();
    }

    std::shared_ptr<NWQSim::Circuit> circuit = std::make_shared<Circuit>(num_qubits());
    for (const auto &gate : *list_gates)
    {
        if (gate.name == IF)
        {
            creg creg = list_cregs.at(gate.creg_name);

            if (creg.val == gate.if_creg_val)
            {
                for (const auto &c_gate : *gate.conditional_inst)
                    execute_gate(state, circuit, c_gate);
            }
        }
        else
        {
            execute_gate(state, circuit, gate);
        }
    }

    circuit->MA(repetition, measure_all ? ~uint64_t{0} : terminal_readout);
    state->sim(circuit);

    return state->get_results();
}

void qasm_parser::execute_gate(shared_ptr<QuantumState> state, std::shared_ptr<NWQSim::Circuit> circuit, const qasm_gate &gate)
{
    auto gate_name = gate.name;
    auto params = gate.params;
    auto qubits = gate.qubits;

    if (gate.name == MEASURE)
    {
        if (!gate.final_measurements)
        {
            // Let the same gate factory apply calibration to both mid-circuit
            // and final measurements, including changes earlier in this shot.
            circuit->M(gate.measured_qubit_index);
            state->sim(circuit);
            IdxType result = state->get_results()[0];
            if (record)
                record->emplace_back(&gate, result);
            circuit->clear();

            list_cregs.at(gate.creg_name).val = modifyBit(list_cregs.at(gate.creg_name).val, gate.creg_index, result);
            list_cregs.at(gate.creg_name).qubit_indices[gate.creg_index] = UN_DEF;
        }
        else
        {
            // Update creg qubit indices for final measurements
            list_cregs.at(gate.creg_name).qubit_indices[gate.creg_index] = gate.measured_qubit_index;
        }
    }
    else if (gate_name == MODIFY_NOISE)
        circuit->MOD_NOISE(gate.mod_type, gate.noise_name, gate.noise_value, gate.qubits);
    else if (gate_name == "U")
        circuit->U(params[0], params[1], params[2], qubits[0]);
    else if (gate_name == "U1")
        circuit->U1(params[0], qubits[0]); // circuit->U1(0, 0, params[0], qubits[0]);
    else if (gate_name == "U2")
        circuit->U2(params[0], params[1], qubits[0]); // circuit->U2(pi / 2, params[0], params[1], qubits[0]);
    else if (gate_name == "U3")
        circuit->U3(params[0], params[1], params[2], qubits[0]);
    else if (gate_name == "X")
        circuit->X(qubits[0]);
    else if (gate_name == "Y")
        circuit->Y(qubits[0]);
    else if (gate_name == "Z")
        circuit->Z(qubits[0]);
    else if (gate_name == "H")
        circuit->H(qubits[0]);
    else if (gate_name == "S")
        circuit->S(qubits[0]);
    else if (gate_name == "SDG")
        circuit->SDG(qubits[0]);
    else if (gate_name == "T")
        circuit->T(qubits[0]);
    else if (gate_name == "TDG")
        circuit->TDG(qubits[0]);
    else if (gate_name == "RX")
        circuit->RX(params[0], qubits[0]);
    else if (gate_name == "RY")
        circuit->RY(params[0], qubits[0]);
    else if (gate_name == "RZ")
        circuit->RZ(params[0], qubits[0]);
    else if (gate_name == "CX")
        circuit->CX(qubits[0], qubits[1]);
    else if (gate_name == "CY")
        circuit->CY(qubits[0], qubits[1]);
    else if (gate_name == "CZ")
        circuit->CZ(qubits[0], qubits[1]);
    else if (gate_name == "CH")
        circuit->CH(qubits[0], qubits[1]);
    else if (gate_name == "CCX")
        circuit->CCX(qubits[0], qubits[1], qubits[2]);
    else if (gate_name == "CRX")
        circuit->CRX(params[0], qubits[0], qubits[1]);
    else if (gate_name == "CRY")
        circuit->CRY(params[0], qubits[0], qubits[1]);
    else if (gate_name == "CRZ")
        circuit->CRZ(params[0], qubits[0], qubits[1]);
    else if (gate_name == "CU")
        circuit->CU(params[0], params[1], params[2], params[3], qubits[0], qubits[1]);
    else if (gate_name == "CU1")
        circuit->CU(0, 0, params[0], 0, qubits[0], qubits[1]);
    else if (gate_name == "CU3")
        circuit->CU(params[0], params[1], params[2], 0, qubits[0], qubits[1]);
    else if (gate_name == "RESET")
    {
        if (qubits.size() != 1 || qubits[0] < 0 || qubits[0] >= num_qubits())
            throw std::invalid_argument("RESET requires one valid qubit");
        if (reset_rng)
        {
            if (!circuit->is_empty())
            {
                state->sim(circuit);
                circuit->clear();
            }
            state->reset_slice().reset_one(IdxType{1} << qubits[0], *reset_rng, check_reset_reference);
        }
        else
            circuit->RESET(qubits[0]);
    }
    else if (gate_name == "SWAP")
        circuit->SWAP(qubits[0], qubits[1]);
    else if (gate_name == "SX")
        circuit->SX(qubits[0]);

    else if (gate_name == "RI")
        circuit->RI(params[0], qubits[0]);
    else if (gate_name == "P")
        circuit->P(params[0], qubits[0]);

    else if (gate_name == "CS")
        circuit->CS(qubits[0], qubits[1]);
    else if (gate_name == "CSDG")
        circuit->CSDG(qubits[0], qubits[1]);
    else if (gate_name == "CT")
        circuit->CT(qubits[0], qubits[1]);
    else if (gate_name == "ECR")
        circuit->ECR(qubits[0], qubits[1]);
    else if (gate_name == "CTDG")
        circuit->CTDG(qubits[0], qubits[1]);
    else if (gate_name == "CSX")
        circuit->CSX(qubits[0], qubits[1]);
    else if (gate_name == "CP")
        circuit->CP(params[0], qubits[0], qubits[1]);
    else if (gate_name == "CSWAP")
        circuit->CSWAP(qubits[0], qubits[1], qubits[2]);
    else if (gate_name == "ID")
        circuit->ID(qubits[0]);
    else if (gate_name == "DELAY")
        circuit->DELAY(params[0], qubits[0]);
    else if (gate_name == "RXX")
        circuit->RXX(params[0], qubits[0], qubits[1]);
    else if (gate_name == "RYY")
        circuit->RYY(params[0], qubits[0], qubits[1]);
    else if (gate_name == "RZZ")
        circuit->RZZ(params[0], qubits[0], qubits[1]);
    else
    {
        std::cerr << "Undefined gate is called: " << gate_name << std::endl;
        throw logic_error("Undefined gate is called!");
    }
}

qasm_parser::~qasm_parser()
{
    if (list_gates != NULL)
    {
        for (const auto &gate : *list_gates)
            if (gate.name == IF)
                delete gate.conditional_inst;
        delete list_gates;
    }
}
