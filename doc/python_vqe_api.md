# Python VQE API Reference

This page describes the functions and classes of the `nwqsim_vqe` Python package that run UCCSD VQE and ADAPT-VQE. The examples run in order in one Python session, from the repository root, and use the Hamiltonians in `vqe/example_hamiltonians`. UCCSD and ADAPT-VQE start from the closed-shell reference with n/2 doubly occupied spatial orbitals, so give an even electron count. SPSA gradients and ADAPT checkpoint files are available from the command line and the C++ library only.

## Installation

From the repository root:

```bash
pip install .
```

## Quick Start

```python
import nwqsim_vqe

# Create molecular system: H2 with 2 spatial orbitals and 2 electrons
system = nwqsim_vqe.system(n_spatial_orbitals=2, n_electrons=2)

# Build ansatz
ansatz = nwqsim_vqe.UCCSD(system, trotter_steps=1)
ansatz.build()

# Load Hamiltonian and transform
hamiltonian = nwqsim_vqe.load("vqe/example_hamiltonians/H2_2_1.2_xacc.hamil")
pauli_terms = nwqsim_vqe.transform(hamiltonian)

# Configure and run VQE
options = nwqsim_vqe.Options()
result = nwqsim_vqe.run(ansatz, pauli_terms, options)
```

---

## Core Functions

### `run(ansatz, hamiltonian, options=Options())`

Run VQE optimization with pre-built ansatz. The ansatz fixes the orbital ordering, symmetry level and Trotter steps, so `run()` does not use `Options.use_xacc_indexing`, `symmetry_level` or `trotter_steps`. Set the ordering with `system(..., xacc_indexing=...)`.

**Parameters:**
- `ansatz` : `UCCSD` - Prepared UCCSD ansatz
- `hamiltonian` : `list[PauliTerm]` - Qubit Hamiltonian as Pauli terms  
- `options` : `Options`, optional - VQE configuration options

**Returns:**
- `VQEResult` - Optimization results

**Example:**
```python
result = nwqsim_vqe.run(ansatz, pauli_terms)
print(f"Energy: {result.energy}")
```

### `adapt(hamiltonian_file, n_electrons, options=Options())`

Run ADAPT-VQE with adaptive circuit construction.

**Parameters:**
- `hamiltonian_file` : `str` - Path to Hamiltonian file
- `n_electrons` : `int` - Number of electrons in the system
- `options` : `Options`, optional - configuration (mode is forced to `"adapt"`). `use_xacc_indexing` selects the orbital ordering and `symmetry_level` the symmetry of the operator pool.

**Returns:**
- `AdaptResult` - ADAPT-VQE results with circuit evolution

**Example:**
```python
result = nwqsim_vqe.adapt("vqe/example_hamiltonians/H2_2_1.2_xacc.hamil", n_electrons=2)
print(f"Final energy: {result.energy}")
```

### `run_from_file(hamiltonian_file, n_electrons, options=Options())`

Run VQE directly from Hamiltonian file.

**Parameters:**
- `hamiltonian_file` : `str` - Path to Hamiltonian file
- `n_electrons` : `int` - Number of electrons
- `options` : `Options`, optional - VQE configuration options. `use_xacc_indexing`, `symmetry_level` and `trotter_steps` set up the UCCSD ansatz.

**Returns:**
- `VQEResult` - Optimization results

### `energy(ansatz, hamiltonian, parameters, use_gpu=False)`

Evaluate energy for given ansatz and parameters.

**Parameters:**
- `ansatz` : `UCCSD` - Prepared UCCSD ansatz
- `hamiltonian` : `list[PauliTerm]` - Qubit Hamiltonian as Pauli terms
- `parameters` : `list[float]` - Variational parameters, one per independent amplitude
- `use_gpu` : `bool`, optional - Run on the GPU (default: False). A build without CUDA or HIP raises `RuntimeError`.

**Returns:**
- `float` - Energy value

---

## Core Classes

### `System(n_spatial, n_electrons, xacc_indexing=True, constant_energy=0.0)`

Molecular system specification.

**Parameters:**
- `n_spatial` : `int` - Number of spatial orbitals
- `n_electrons` : `int` - Number of electrons, even for the closed-shell reference
- `xacc_indexing` : `bool`, optional - XACC/Qiskit spin-orbital ordering (default: True), or the DUCC ordering when `False`
- `constant_energy` : `float`, optional - Constant energy offset kept with the system for reference. Energies take the constant term from the Hamiltonian terms, not from this value.

**Properties and methods:**
- `n_spatial` : `int` - Number of spatial orbitals
- `n_electrons` : `int` - Number of electrons
- `occupied_orbitals()`, `virtual_orbitals()` : `int` - Numbers of doubly occupied (`n_electrons // 2`) and virtual spatial orbitals
- `total_qubits()` : `int` - Number of qubits (2 * n_spatial)

**Example:**
```python
system = nwqsim_vqe.System(2, 2)
print(system)  # System(orbitals=2, electrons=2, qubits=4)
```

### `UCCSD(environment, trotter_steps=1, symmetry_level=3)`

UCCSD ansatz for VQE calculations.

**Parameters:**
- `environment` : `System` - Molecular system specification
- `trotter_steps` : `int`, optional - Number of Trotter steps n (default: 1). Each step applies every excitation with amplitude $t/n$, so the parameters are the amplitudes $t$ and their number does not depend on n.
- `symmetry_level` : `int`, optional - Symmetry level from 0 to 3 (default: 3). At 1 and above, a single or same-spin double excitation shares its amplitude with its spin-flipped copy. Levels 2 and 3 build the same ansatz and also pair mixed-spin doubles, except those that are their own copy. At 0 every excitation has its own amplitude.

**Methods and properties:**
- `build()` - Build the UCCSD circuit
- `num_parameters` - Number of variational parameters, one per independent amplitude (excitations related by symmetry share one)
- `num_qubits` - Number of qubits
- `parameters`, `set_parameters(values)` - Read or set the parameter values

**Example:**
```python
ansatz = nwqsim_vqe.UCCSD(system, trotter_steps=1)
ansatz.build()
print(f"Parameters: {ansatz.num_parameters}")
```

### `Options()`

Unified configuration for both VQE and ADAPT-VQE workflows.

**Core fields:**
- `mode` : `str` - Solver mode (`"vqe"` or `"adapt"`)
- `use_gpu` : `bool` - Run on the GPU. This needs a CUDA or HIP build, and on other builds the run raises `RuntimeError`. `check_gpu_support()` tells which build is installed.
- `use_xacc_indexing` : `bool` - XACC/Qiskit spin-orbital ordering (default: True) for `run_from_file` and `adapt`
- `random_seed` : `Optional[int]` - Seed for the random perturbations of SPSA gradients in the C++ library and the command line. It does not seed NLopt, whose stochastic algorithms, such as `GN_CRS2_LM`, take their seed from the clock.
- `optimizer` : `str` - NLopt algorithm code (e.g., `"LN_COBYLA"`), as listed by `list_optimizers()`
- `max_evaluations`, `relative_tolerance`, `absolute_tolerance`, `stop_value`, `max_time` - Stopping controls. `max_evaluations` limits optimizer objective calls. A call that requests the gradient costs 2N+1 energy evaluations with central differences. `LD_LBFGS` requests the gradient in every call and checks this limit only between line searches, so it can make more calls, up to the end of the line search in progress. `max_time` is in seconds, has no limit by default and accepts only positive values.
- `gradient_step`, `central_difference` - Finite-difference gradients with step h, from x+h and x-h by default, or from x+h alone when `central_difference` is `False`. Only gradient-based optimizers, whose codes begin with `LD_` or `GD_`, use a gradient.
- `initial_parameters` - Starting amplitudes, one per independent amplitude, or empty to start from zero
- `lower_bound`, `upper_bound` - Global parameter bounds
- `trotter_steps`, `symmetry_level` - UCCSD ansatz configuration for `run_from_file`, and `symmetry_level` also for `adapt`

Setting `optimizer`, `algorithm_parameters`, `lower_bound`, `upper_bound` or one of the stopping controls also sets the `adapt_` field of the same name, so set the `adapt_` fields after these.

**ADAPT-specific fields (used when `mode="adapt"`):**
- `adapt_max_iterations` - Maximum ADAPT iterations
- `adapt_gradient_step` - Central-difference step for the operator gradients that select ADAPT operators
- `adapt_gradient_tolerance`, `adapt_energy_tolerance` - ADAPT stops when the L2 norm of the gradient vector over the whole pool is below `adapt_gradient_tolerance` (default 1e-3) or the energy change between iterations is below `adapt_energy_tolerance` (disabled by default). An iteration that leaves the amplitudes unchanged does not satisfy the energy-change rule.
- `adapt_batch_max_operators`, `adapt_batch_tau` - Append up to this many distinct operators per iteration (default 1), largest first, each with an absolute gradient of at least `adapt_batch_tau` times the largest one. The candidates are the whole pool, so an operator already in the ansatz can be appended again.
- `adapt_optimizer`, `adapt_algorithm_parameters` - NLopt optimizer (default `"LD_LBFGS"`) and its parameters for the ADAPT inner optimizations
- `adapt_max_evaluations`, `adapt_relative_tolerance`, `adapt_absolute_tolerance`, `adapt_stop_value`, `adapt_max_time` - Stopping controls of each ADAPT inner optimization
- `adapt_initial_parameters` - Starting amplitudes for the inner optimization of the iteration whose parameter count equals their length. They replace the amplitudes carried over from earlier iterations, and a list of any other length is not used.
- `adapt_log_memory` - Print the peak resident memory (RSS) of the process at the start of each ADAPT iteration

**Example:**
```python
options = nwqsim_vqe.Options()
options.mode = "adapt"
options.use_gpu = nwqsim_vqe.check_gpu_support()
options.adapt_optimizer = "LD_LBFGS"
options.adapt_max_iterations = 25
options.adapt_gradient_tolerance = 1e-4
```

---

## Result Classes

### `VQEResult`

VQE optimization results.

**Properties:**
- `energy` : `float` - Ground state energy
- `parameters` : `list[float]` - Optimal variational parameters
- `evaluations` : `int` - Number of energy evaluations
- `converged` : `bool` - Whether NLopt ended with a positive status, which includes reaching `max_evaluations`
- `success` : `bool` - Same as `converged`

### `AdaptResult`

ADAPT-VQE results with circuit evolution.

**Properties:**
- `energy` : `float` - Final ground state energy
- `parameters` : `list[float]` - Final variational parameters
- `iterations` : `int` - Number of completed ADAPT iterations
- `energy_evaluations` : `int` - Total number of energy evaluations. With MPI it includes the operator gradients of all ranks, and counts once the energies that every rank computes.
- `selected_indices`, `selected_labels` - Pool indices and excitation labels of the operators in the ansatz, in the order they were appended. An operator can appear more than once.
- `circuit_depth` : `int` - Number of selected operators
- `converged` : `bool` - Whether ADAPT stopped on its gradient-norm or energy-change tolerance. False when it stopped at the iteration limit, or because an inner optimization left the amplitudes where the previous iteration ended, so that later iterations would have repeated it.
- `success` : `bool` - Same as `converged`

---

## Utility Functions

### `load(filename)`

Load Hamiltonian from file.

**Parameters:**
- `filename` : `str` - Path to Hamiltonian file

**Returns:**
- `HamiltonianData` - Loaded Hamiltonian data

### `transform(hamiltonian)`

Transform fermionic Hamiltonian to qubit Hamiltonian using Jordan-Wigner transformation.

**Parameters:**
- `hamiltonian` : `HamiltonianData` - Fermionic Hamiltonian

**Returns:**
- `list[PauliTerm]` - Qubit Hamiltonian as Pauli terms

### `pauli_to_string(x_mask, z_mask, n_qubits)`

Convert the bit masks of a Pauli operator to a string such as `"XZY"`, with qubit 0 as the rightmost character.

**Parameters:**
- `x_mask`, `z_mask` : `int` - Bit masks of the X and Z components
- `n_qubits` : `int` - Number of qubits in the string

**Returns:**
- `str` - String representation

### `list_optimizers()`

Get list of available optimization algorithms.

**Returns:**
- `list[str]` - NLopt algorithm codes, such as `"LD_LBFGS"`, that `Options.optimizer` accepts

### `check_gpu_support()`

Check if GPU acceleration is available.

**Returns:**
- `bool` - True if GPU support is available

---

## Convenience Functions

### `system(n_spatial_orbitals, n_electrons, *, xacc_indexing=True, nuclear_repulsion=0.0)`

Create a molecular system.

**Parameters:**
- `n_spatial_orbitals` : `int` - Number of spatial orbitals
- `n_electrons` : `int` - Number of electrons, even for the closed-shell reference
- `xacc_indexing` : `bool`, optional - XACC/Qiskit spin-orbital ordering (default: True), or the DUCC ordering when `False`
- `nuclear_repulsion` : `float`, optional - Stored as `System.constant_energy` for reference. Energies take the constant term from the Hamiltonian terms, not from this value.

**Returns:**
- `System` - Molecular system object

**Raises:**
- `ValueError` - If parameters are invalid

### `load_hamiltonian(filename)`

Load Hamiltonian with error handling.

**Parameters:**
- `filename` : `str` - Path to Hamiltonian file

**Returns:**
- `HamiltonianData` - Loaded Hamiltonian

**Raises:**
- `FileNotFoundError` - If file does not exist
- `ValueError` - If file format is invalid

---

## Data Structures

### `HamiltonianData`

Container for Hamiltonian data.

**Properties and methods:**
- `terms` : `list[FermionTerm]` - Fermionic terms
- `constant` : `complex` - Constant energy offset
- `num_qubits` : `int` - Number of qubits the terms act on

### `PauliTerm`

Pauli term in qubit Hamiltonian.

**Properties and methods:**
- `coefficient` : `complex` - Complex coefficient
- `x_mask`, `z_mask` : `int` - Bit masks of the X and Z components
- `to_string(n_qubits=0)` : `str` - Pauli string (e.g., `"XXYY"`)
- `weight()` : `int` - Number of non-identity Pauli operators

### `FermionTerm`

Fermionic term in molecular Hamiltonian.

**Properties:**
- `coefficient` : `complex` - Complex coefficient
- `operators` : `list[BasicFermionOp]` - List of fermionic operators

---

## Enums

### `Spin`

Electron spin states.

**Values:**
- `Spin.UP` - Spin up
- `Spin.DOWN` - Spin down

### `OrbitalKind`

Orbital types.

**Values:**
- `OrbitalKind.OCCUPIED` - Occupied orbital
- `OrbitalKind.VIRTUAL` - Virtual orbital

### `FermionOpKind`

Fermionic operator types.

**Values:**
- `FermionOpKind.CREATION` - Creation operator
- `FermionOpKind.ANNIHILATION` - Annihilation operator

---

## Error Handling

The API provides error handling for common issues:

```python
try:
    # Invalid system specification
    system = nwqsim_vqe.system(n_spatial_orbitals=0, n_electrons=2)
except ValueError as e:
    print(f"Input error: {e}")

try:
    # Missing file
    hamiltonian = nwqsim_vqe.load_hamiltonian("nonexistent.txt")
except FileNotFoundError as e:
    print(f"File error: {e}")

try:
    # Invalid parameter
    options = nwqsim_vqe.Options()
    options.relative_tolerance = -1.0
except ValueError as e:
    print(f"Validation error: {e}")
```

---

## Examples

### Basic VQE Calculation

```python
import nwqsim_vqe

# 1) Create molecular system
system = nwqsim_vqe.system(n_spatial_orbitals=2, n_electrons=2)

# 2) Load and transform Hamiltonian
hamiltonian = nwqsim_vqe.load("vqe/example_hamiltonians/H2_2_1.2_xacc.hamil")
pauli_terms = nwqsim_vqe.transform(hamiltonian)

# 3) Build UCCSD ansatz  
ansatz = nwqsim_vqe.UCCSD(system, trotter_steps=1, symmetry_level=3)
ansatz.build()

# 4) Configure optimization
options = nwqsim_vqe.Options()
options.optimizer = "LD_LBFGS"
options.max_evaluations = 1000
options.use_gpu = nwqsim_vqe.check_gpu_support()

# 5) Run VQE
result = nwqsim_vqe.run(ansatz, pauli_terms, options)
print(f"Ground state energy: {result.energy:.8f}")
print(f"Converged: {result.success} ({result.evaluations} evaluations)")
```

### ADAPT-VQE Calculation

```python
import nwqsim_vqe

# Configure ADAPT-VQE
adapt_options = nwqsim_vqe.Options()
adapt_options.mode = "adapt"
adapt_options.adapt_max_iterations = 50
adapt_options.adapt_gradient_tolerance = 1e-3
adapt_options.use_xacc_indexing = True

# Run ADAPT-VQE
result = nwqsim_vqe.adapt(
    "vqe/example_hamiltonians/H2_2_1.2_xacc.hamil",
    n_electrons=2, 
    options=adapt_options
)

print(f"Final energy: {result.energy:.8f}")
print(f"Selected operator count: {result.circuit_depth}")
print(f"ADAPT iterations: {result.iterations}")
```

### Energy Evaluation

```python
import nwqsim_vqe
from scipy.optimize import minimize

# Create evaluator for external optimizers (use one evaluator per thread)
evaluator = nwqsim_vqe.EnergyEvaluator(ansatz, pauli_terms, use_gpu=nwqsim_vqe.check_gpu_support())

def objective_function(parameters):
    return evaluator.energy(list(parameters))

# Use with SciPy, starting from zero amplitudes
initial_params = [0.0] * evaluator.parameter_count
result = minimize(objective_function, initial_params, method='L-BFGS-B')
print(f"Minimum energy: {result.fun:.8f}")
```

---

## Version Information

```python
import nwqsim_vqe

print(f"Version: {nwqsim_vqe.__version__}")
print(f"Build info: {nwqsim_vqe.__build_info__}")
```
