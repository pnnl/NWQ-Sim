# NWQ-VQE

Production-ready Variational Quantum Eigensolver (VQE) module built on the NWQ-Sim platform.

## Features

- **High Performance**: GPU-accelerated quantum circuit simulation with MPI parallelization for ADAPT-VQE
- **Multiple Algorithms**: UCCSD and ADAPT-VQE implementations with adaptive operator selection
- **Checkpoint and Resumption**: Save and restore VQE/ADAPT-VQE state for long-running optimizations
- **Flexible Optimization**: Integration with NLopt optimizers including SPSA gradient estimation and numerical gradients
- **Parameter Management**: Custom initial parameters from files or values, parameter saving to disk
- **Python API**: Interface with error handling and convenience functions
- **Advanced Logging**: Iteration details, memory tracking, convergence monitoring, and performance profiling
- **Documentation**: API documentation with examples

## Building

The VQE module builds together with NWQ-Sim, because `-DNWQSIM_ENABLE_VQE=ON` is the default. Follow the project-wide instructions in `doc/user_manual.md` to configure and compile the tree. If you cloned without `--recursive`, fetch the bundled NLopt and pybind11 sources before running CMake:

```bash
git submodule update --init --recursive
```

For example, the following configures a build with MPI and the NVIDIA GPU backend for A100 GPUs, using the Cray compiler wrappers:

```bash
cmake .. -DCMAKE_C_COMPILER=cc -DCMAKE_CXX_COMPILER=CC \
  -DNWQSIM_ENABLE_VQE=ON \
  -DNWQSIM_ENABLE_CUDA=ON -DCUDA_ARCH=80 \
  -DVQE_ENABLE_MPI=ON \
  -DCMAKE_BUILD_TYPE=Release
```

`-DNWQSIM_ENABLE_CUDA=ON` builds the NVIDIA GPU backend and needs the GPU architecture in `-DCUDA_ARCH` (80 for A100). `-DNWQSIM_ENABLE_HIP=ON` builds the AMD backend instead and needs `-DHIP_ARCH`. `-DVQE_ENABLE_MPI=ON`, the default, lets ADAPT-VQE share the operator gradients across MPI ranks and needs an MPI installation. Set `-DVQE_ENABLE_MPI=OFF` on a machine without MPI.

The build system will take care of compiling NLopt during the normal configure/build step.

### Python Installation

The VQE module is packaged as an optimized Python package. Install with:

```bash
pip install .
```

pip installs the build requirements (`scikit-build-core`, `pybind11`, CMake and Ninja) and compiles the package with the C and C++ compilers on the system. The installed `nwqsim_vqe` package includes the libraries it loads. With the default CMake options, pip builds the CPU backend with MPI. Pass other options with `--config-settings`, for example `pip install . --config-settings=cmake.define.VQE_ENABLE_MPI=OFF` on a machine without MPI. An NVIDIA GPU build adds `--config-settings=cmake.define.NWQSIM_ENABLE_CUDA=ON --config-settings=cmake.define.CUDA_ARCH=80`, with the architecture of the GPU. `pip install ".[scipy]"` also installs SciPy and NumPy, which the SciPy example below uses.

**Installation Options:**

- Production: `pip install .` (recommended)
- Development: after a CMake build in `build`, copy `vqe/python/nwqsim_vqe` to a working directory, copy `build/vqe/_core*`, `build/vqe/libvqe.*` and `build/vqe/nlopt/libnlopt*` into that copy, and add its parent directory to `PYTHONPATH`
- C++ only: Set `-DVQE_BUILD_PYTHON=OFF` during CMake configuration

Running `cmake --build <build-dir>` produces:

- `build/vqe/nwq_vqe` – command-line VQE driver.
- `build/vqe/libvqe.{so,dylib}` – shared library exposing the solver primitives.
- `build/vqe/libnwqsim.{so,dylib}` – QFlow-facing wrapper compatible with third-party integrations.

## Command-Line Usage

Launch VQE via the `nwq_vqe` executable. The two mandatory arguments are the Hamiltonian file and electron count. UCCSD and ADAPT-VQE start from the closed-shell reference with n/2 doubly occupied spatial orbitals, so give an even electron count.

```
"INFORMATIONAL"
"  -h, --help            Show help menu."
"  -l, --list-backends   List available backends and exit."
"REQUIRED"
"  -f, --hamiltonian     Path to the input Hamiltonian file (sum of Fermionic operators)."
"  -p, -n, --nparticles  Number of electrons, even for the closed-shell UCCSD reference."
"OPTIONAL (Hamiltonian, Ansatz and Backend)"
"  --xacc                Enable XACC/Qiskit indexing scheme (default)."
"  --ducc                Enable DUCC indexing scheme."
"  --sym, --symm         UCCSD symmetry level. 1 pairs singles and same-spin doubles with their spin-flipped copies, 2 and 3 (identical) also mixed-spin doubles, 0 none. Default to 3."
"  -b, --backend         Simulation backend (CPU, NVGPU, AMDGPU). MPI parallelism is controlled by mpirun/srun. Default to CPU."
"  --seed                Seed for the random perturbations of SPSA gradients. It does not seed NLopt's stochastic algorithms."
"OPTIONAL (Global Minimizer)"
"  -v, --verbose         Print additional progress information."
"  -o, --optimizer       NLopt optimizer for VQE and ADAPT inner optimizations (defaults LN_COBYLA for VQE, LD_LBFGS for ADAPT)."
"  --opt-config          Path to JSON file with optimizer parameter overrides."
"  -lb, --lbound         Optimizer lower bound (default -π)."
"  -ub, --ubound         Optimizer upper bound (default π)."
"  --reltol              Relative tolerance termination criterion."
"  --abstol              Absolute tolerance termination criterion (default 1e-6 for VQE, none for ADAPT inner optimizations)."
"  --grad-step           Finite-difference step h for VQE and ADAPT optimizer gradients (default 1e-5)."
"  --forward-diff        Use forward differences at x+h (N+1 energy evaluations per gradient) instead of central differences at x+-h (2N+1)."
"  --stopval             Objective stop value."
"  --maxeval             Maximum optimizer objective calls per VQE optimization, and per ADAPT inner optimization (default 100)."
"  --maxtime             Maximum VQE optimizer time (seconds)."
"  --spsa                Estimate gradients by SPSA (3 energy evaluations per gradient) instead of finite differences."
"  --init-params         [For VQE only] Initial parameters: a single value (repeat for all) or a file with comma-separated values."
"  --save-params         [For VQE only] Save optimized parameters to {hamiltonian_path}-vqe_params.txt."
"OPTIONAL (ADAPT-VQE)"
"  --adapt               Enable ADAPT-VQE instead of standard VQE."
"  -ag, --adapt-gradtol  Stop ADAPT when the norm of the gradient vector over the operator pool is below this (default 1e-3)."
"  --adapt-grad-step     Central-difference step for ADAPT operator gradients (default 1e-4)."
"  -af, --adapt-fvaltol  Energy change tolerance (default disabled)."
"  -am, --adapt-maxeval  Maximum ADAPT iterations (default 50)."
"  -ak, --adapt-batch-k  Maximum operators appended per ADAPT iteration (default 1)."
"  -at, --adapt-tau      Gradient threshold fraction for batched selection (default 1.0)."
"  -as, --adapt-save     Save parameters every iteration to {hamiltonian_path}-adapt_params.txt."
"  --adapt-log-memory    Print the peak resident memory (RSS) at the start of each ADAPT iteration."
"  -al, --adapt-load     Load ADAPT-VQE state from file to resume optimization."
"SIMULATOR OPTIONS"
"  --num_threads         Specify number of threads (ignored in current backend)."
"  --disable_fusion      Disable gate fusion (ignored in current backend).";
```

Example – plain VQE run on the supplied `H4_4_0.9_xacc.hamil` benchmark:

```bash
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/H4_4_0.9_xacc.hamil -p 4 --maxeval 1000
```

Example – VQE with custom initial parameters and parameter saving:

```bash
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/H4_4_0.9_xacc.hamil -p 4 --init-params init_params.txt --maxeval 1000 --save-params
```

Example – Fermionic ADAPT-VQE with the same problem:

```bash
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/H4_4_0.9_xacc.hamil -p 4 --adapt --adapt-maxeval 50
```

Example – ADAPT-VQE with checkpointing (the parameter values are saved under the same parent folder as the Hamiltonian file):

```bash
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/H4_4_0.9_xacc.hamil -p 4 --adapt --adapt-save --adapt-log-memory
# To resume from checkpoint:
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/H4_4_0.9_xacc.hamil -p 4 --adapt --adapt-load vqe/example_hamiltonians/H4_4_0.9_xacc.hamil-adapt_params.txt
```

Example – ADAPT-VQE on a GPU, with the L-BFGS inner optimizer using SPSA gradients (see [Gradient Methods](#gradient-methods)):

```bash
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/H4_4_0.9_xacc.hamil -p 4 --adapt -b NVGPU -o LD_LBFGS --spsa --adapt-maxeval 50
```

Example - Batched-ADAPT-VQE: append up to `-ak` distinct operators in each ADAPT iteration, largest gradient first, choosing only operators whose absolute gradient is at least $\tau |g_{max}|$, where $g_{max}$ is the largest operator gradient and $\tau > 0$ is set by `-at`. As in single-operator ADAPT, the candidates are the whole pool, so an operator already in the ansatz can be appended again.

```bash
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/H4_4_0.9_xacc.hamil -p 4 --adapt -ak 10 -at 0.5
```

## Python API

The `nwqsim_vqe` package provides a Python interface with error handling and type hints. The examples below run from the repository root and use the Hamiltonians in `vqe/example_hamiltonians`. Each example continues from the one before it.

### Quick Start

This example finds the ground-state energy of H₂ (2 spatial orbitals, 2 electrons) with UCCSD VQE, starting from chosen amplitudes.

```python
import nwqsim_vqe as vqe

# Check system capabilities
print("Available optimizers:", vqe.list_optimizers())
print("GPU support:", vqe.check_gpu_support())
print("Version:", vqe.__version__)

# 1) Create molecular system (convenience function)
system = vqe.system(n_spatial_orbitals=2, n_electrons=2)

# 2) Load the fermionic Hamiltonian and map it to Pauli terms
hamiltonian = vqe.load_hamiltonian("vqe/example_hamiltonians/H2_2_1.2_xacc.hamil")
pauli_terms = vqe.transform(hamiltonian)

# 3) Build UCCSD ansatz
ansatz = vqe.UCCSD(system, trotter_steps=1, symmetry_level=3)
ansatz.build()

# 4) Configure optimization with custom initial parameters
options = vqe.Options()
options.optimizer = "LD_LBFGS"
options.max_evaluations = 1000
options.central_difference = True  # Gradients from x+h and x-h (the default)
options.use_gpu = vqe.check_gpu_support()  # The GPU backend needs a CUDA or HIP build
options.relative_tolerance = 1e-8
options.initial_parameters = [0.1, -0.2]  # One value per independent amplitude (ansatz.num_parameters, 2 here)

# 5) Run VQE
result = vqe.run(ansatz, pauli_terms, options)
print(f"Ground state energy: {result.energy:.8f}")
print(f"Converged: {result.success} ({result.evaluations} evaluations)")
print(f"Final parameters: {result.parameters}")
```

The run prints a ground-state energy of −1.05674075 Ha, converged after 35 energy evaluations. Setting `use_gpu = True` on a build without CUDA or HIP raises `RuntimeError` when the run starts.

### SciPy Integration

Use the `EnergyEvaluator` directly with SciPy optimizers for maximum flexibility:

```python
import numpy as np
from scipy.optimize import minimize

# Create energy evaluator
evaluator = vqe.EnergyEvaluator(ansatz, pauli_terms, use_gpu=vqe.check_gpu_support())

# Set up initial parameters
x0 = np.zeros(evaluator.parameter_count)

# Define objective function
def objective(params):
    return evaluator.energy(params.tolist())

# Use any SciPy optimizer
scipy_result = minimize(objective, x0, method="L-BFGS-B",
                        options={"maxiter": 1000})

print(f"Optimal energy: {scipy_result.fun:.8f}")
print(f"Converged: {scipy_result.success}")
print(f"Function evaluations: {scipy_result.nfev}")
```

### Usage Examples

#### Energy Evaluation

```python
# Create reusable energy evaluator for optimization loops
evaluator = vqe.EnergyEvaluator(ansatz, pauli_terms, use_gpu=vqe.check_gpu_support())

# Energy at chosen amplitudes, one value per independent amplitude
energy = evaluator.energy([0.1, -0.2])

# EnergyEvaluator is also callable
energy = evaluator([0.1, -0.2])
```

#### Data Structures

```python
# All classes have meaningful __repr__ and __str__
print(system)  # System(orbitals=2, electrons=2, qubits=4)
print(ansatz)  # UCCSD(qubits=4, parameters=2)
print(result)  # VQEResult(energy=-1.05674075, evaluations=35, converged=True)

# Pauli terms with readable output
for term in pauli_terms[:3]:
    print(term)  # -0.419602 I, then 0.116987 Z, then -0.083203 ZI
```

#### Configuration Classes

```python
options = vqe.Options()
try:
    options.gradient_step = 0.0  # The finite-difference step must be positive
except ValueError as e:
    print(f"Validation error: {e}")

# Configuration display
print(options)  # Options(mode='vqe', optimizer='LN_COBYLA', max_eval=100, gpu=False)
```

### ADAPT-VQE Configuration

ADAPT-VQE grows the circuit one operator at a time. This example runs it for H₄ (4 spatial orbitals, 4 electrons):

```python
import nwqsim_vqe as vqe

# Configure ADAPT with the unified options object
adapt_options = vqe.Options()
adapt_options.mode = "adapt"
adapt_options.use_xacc_indexing = True
adapt_options.adapt_max_iterations = 50
adapt_options.adapt_gradient_tolerance = 1e-4
adapt_options.adapt_energy_tolerance = 1e-8

# Configure the inner optimization of each ADAPT iteration
adapt_options.adapt_optimizer = "LD_LBFGS"
adapt_options.adapt_max_evaluations = 500
adapt_options.adapt_max_time = 600.0    # Time limit in seconds for each inner optimization
adapt_options.use_gpu = vqe.check_gpu_support()

# Run ADAPT-VQE
result = vqe.adapt(
  hamiltonian_file="vqe/example_hamiltonians/H4_4_0.9_xacc.hamil",
  n_electrons=4,
  options=adapt_options
)

# Result analysis
print(f"Final energy: {result.energy:.8f}")
print(f"ADAPT iterations: {result.iterations}")
print(f"Total evaluations: {result.energy_evaluations}")
print(f"Selected operators: {result.selected_labels}")
print(f"Converged: {result.success}")
```

The run prints a final energy of −2.18027942 Ha after 9 ADAPT iterations, together with the labels of the selected operators. Labels joined by a comma share one amplitude.

### Error Handling

The API provides error handling:

```python
try:
    # Invalid system configuration  
    system = vqe.system(n_spatial_orbitals=0, n_electrons=2)
except ValueError as e:
    print(f"Configuration error: {e}")

try:
    # File not found with context
    hamiltonian = vqe.load_hamiltonian("nonexistent.txt") 
except FileNotFoundError as e:
    print(f"File error: {e}")

try:
    # Parameter check
    options = vqe.Options()
    options.relative_tolerance = -1.0  # Invalid
except ValueError as e:
    print(f"Validation error: {e}")
```

## API Reference Summary

### Core Classes

- **`System`**: Molecular system specification
- **`UCCSD`**: UCCSD ansatz builder with parameter management
- **`Options`**: Unified configuration options
- **`VQEResult`** / **`AdaptResult`**: Results with metadata
- **`EnergyEvaluator`**: Energy evaluation
- **`HamiltonianData`** / **`PauliTerm`**: Data structures with string representations

### Key Functions

- **`system()`**: Convenience constructor
- **`load_hamiltonian()`**: File loading with error context
- **`run()` / `run_from_file()`**: VQE with a built ansatz, or directly from a Hamiltonian file
- **`adapt()`**: ADAPT-VQE with adaptive circuit construction
- **`EnergyEvaluator`**: Interface for external optimizers
- **`list_optimizers()` / `check_gpu_support()`**: System introspection

### Enumerations (Python-style)

- **`Spin.UP`** / **`Spin.DOWN`**: Electron spin states
- **`OrbitalKind.OCCUPIED`** / **`OrbitalKind.VIRTUAL`**: Orbital types
- **`OperatorKind.CREATION`** / **`OperatorKind.ANNIHILATION`**: Fermion operators

### Key Features

- **Error handling**
- **Input validation** for configuration parameters
- **String representations** (`__repr__`, `__str__`) for all classes
- **Property-based access** with getters/setters instead of raw attributes
- **GPU execution** on CUDA or HIP builds
- **Clean external optimizer interface** via `EnergyEvaluator`
- **Type hints and documentation** throughout the API

## C++ Library Usage

The shared library `libnwqsim` provides the QFlow interface declared in `vqe/include/nwqsim_qflow.hpp`. Programs that call it, such as ExaChem, pass a `vqe::vqe_options` by value, so recompile them whenever NWQ-Sim is updated.

- `parseHamiltonianFile(path)` reads a fermionic Hamiltonian in the format of the files in `vqe/example_hamiltonians` and returns its terms as (operator string, coefficient) pairs.
- `qflow_nwqsim(hamiltonian, n_electrons, backend, options)` runs UCCSD VQE from the closed-shell reference, so `n_electrons` must be even, and returns `(energy, converged, amplitudes)`. The backend is `"CPU"`, or `"NVGPU"` or `"AMDGPU"` on CUDA or HIP builds. Backend strings are case-insensitive, and `"GPU"`, `"NVGPU_MPI"`, `"HIP"` and `"HIP_MPI"` also select the GPU. Any other string runs on the CPU.

Without `options`, `qflow_nwqsim` uses the `vqe::vqe_options` defaults except for the optimizer, `LD_LBFGS`, and an absolute tolerance of 1e-8. A given `options` is used as it is, except that `qflow_nwqsim` always runs standard VQE and sets `use_gpu` from the backend. The defaults of `vqe::vqe_options` are `LN_COBYLA` and an absolute tolerance of 1e-6, so set every field the calculation depends on. When `initial_parameters` is not empty, it holds one value per entry of `amplitudes`, in the same order. Another length raises `std::invalid_argument`. `nwq_vqe` prints this number as `unique parameters` for the same Hamiltonian, electron count, `--sym` and orbital ordering.

`converged` is true when NLopt ended with a positive status, which includes reaching `max_evaluations`. `amplitudes` holds one entry per independent amplitude, singles first and then doubles. Each entry pairs the spin-orbital indices of one excitation, in the ordering that `use_xacc_indexing` selects (XACC by default), `[i, a]` for $T = a_a^\dagger a_i$ or `[i, j, a, b]` for $T = a_a^\dagger a_b^\dagger a_j a_i$, with its amplitude $t$, and the ansatz applies $\exp(t(T - T^\dagger))$ for that excitation, as described in [Default Orbital Ordering in the Output](#default-orbital-ordering-in-the-output).

At symmetry level 1 and above, a listed single or same-spin double excitation also sets the amplitude of its spin-flipped copy, in which every α spin orbital is replaced by its β partner and every β by its α partner. The copy has the same amplitude $t$ and is not listed. At levels 2 and 3 the same holds for mixed-spin doubles, except one whose spin-flipped copy is the excitation itself. At level 0 every excitation is listed with its own amplitude. With `trotter_steps` set to n, each of the n Trotter steps applies $\exp((t/n)(T - T^\dagger))$ for every excitation, listed or not, in the ansatz order, so the result depends on that order when the generators do not commute.

The following program runs QFlow on the H₄ example on the CPU:

```cpp
#include "nwqsim_qflow.hpp"

#include <cstdio>

int main()
{
  const auto hamiltonian = parseHamiltonianFile("vqe/example_hamiltonians/H415.hamil");

  vqe::vqe_options options;
  options.optimizer = nlopt::LD_LBFGS;
  options.max_evaluations = 100;
  options.absolute_tolerance = 1e-8;

  const auto [energy, converged, amplitudes] = qflow_nwqsim(hamiltonian, 4, "CPU", options);
  std::printf("energy %.10f, converged %d, %zu amplitudes\n", energy, converged, amplitudes.size());
  for (const auto &[indices, amplitude] : amplitudes)
  {
    for (int index : indices)
    {
      std::printf("%d ", index);
    }
    std::printf(": %.6f\n", amplitude);
  }
}
```

Save it as `qflow_example.cpp` in the repository root, and build and run it there after building NWQ-Sim in `build`:

```bash
c++ -std=c++17 qflow_example.cpp -Ivqe/include -Iinclude -Ivqe/nlopt/src/api -Ibuild/vqe/nlopt \
    -Lbuild/vqe -Lbuild/vqe/nlopt -lnwqsim -lvqe -lnlopt \
    -Wl,-rpath,$PWD/build/vqe -Wl,-rpath,$PWD/build/vqe/nlopt -o qflow_example
./qflow_example
```

It prints an energy of −1.9947639736 Ha, `converged 1` and the 15 amplitudes with their spin-orbital indices.

Link against `libvqe` for native access to the solver primitives (environment, ansatz builders, state-vector backends, and the `execution` runners).

## Advanced CLI Features

### Parameter Management

Initial parameters can be provided as a starting point for VQE optimization. This is useful when you have a good initial guess from prior optimization or another method.

**From file (CLI):**

```bash
./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 --init-params params.txt
```

The file should contain comma-separated values, one per parameter. If the file has fewer parameters than required, missing values are filled with zeros. If it has more, only the first N values are used.

**From single value (CLI):**

```bash
./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 --init-params 0.5
```

This repeats the value for all parameters in the ansatz.

**Saving optimized parameters (CLI):**

```bash
./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 --maxeval 1000 --save-params
```

After a successful optimizer run, the CLI writes the final parameters to `hamiltonian.txt-vqe_params.txt`.

### Gradient Methods

Only gradient-based NLopt optimizers, whose codes begin with `LD_` or `GD_` (for example `-o LD_LBFGS`), use a gradient. With `LN_COBYLA`, the VQE default, or another derivative-free optimizer, `--grad-step`, `--forward-diff` and `--spsa` have no effect. `--maxeval` counts optimizer objective calls. A call that requests the gradient costs 2N+1 energy evaluations with central differences, and some optimizers, such as `LD_SLSQP`, also make calls that request only the energy. `LD_LBFGS` requests the gradient in every call and checks the limit only between line searches, so a run can make more calls than `--maxeval`, up to the end of the line search in progress.

**Numerical gradients (default for gradient-based optimizers):**

- With `--grad-step h` (default `1e-5`), standard VQE and the ADAPT inner optimizer use central differences, evaluating each parameter at `x+h` and `x-h`. A gradient of N parameters takes 2N+1 energy evaluations, counting the one at `x`, and its error is of order h².
- `--forward-diff` (Python: `options.central_difference = False`) evaluates only `x+h`, which takes N+1 energy evaluations with an error of order h. Near a minimum that error can be as large as the gradient, and `LD_LBFGS` may then stop with an NLopt failure before it meets its tolerance.

**SPSA gradient (Simultaneous Perturbation Stochastic Approximation):**

```bash
./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 -o LD_LBFGS --spsa
```

- 3 energy evaluations per gradient regardless of the number of parameters, which helps when N is large or each energy evaluation is expensive
- The gradient is estimated from the energies at `x` plus and minus a random ±1e-4 perturbation of all parameters, so its error is much larger than that of a finite-difference gradient

### ADAPT-VQE Checkpointing

Long-running ADAPT-VQE optimizations can be saved and resumed:

**Saving parameters every iteration:**

```bash
./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 --adapt --adapt-save
```

Creates `hamiltonian.txt-adapt_params.txt` with full ADAPT state including:

- Selected operators and their indices
- Optimized parameters at each iteration
- Energy values
- Metadata (pool type, symmetry level, iteration number)

**Resuming from checkpoint:**

```bash
./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 --adapt --adapt-load hamiltonian.txt-adapt_params.txt
```

The optimizer checks the operator pool and symmetry settings, rebuilds the selected operators, and resumes from the last complete iteration. In a resumed run, `-am` limits the number of new iterations. New iterations continue the numbering in the checkpoint, and the reported number of ADAPT iterations includes the iterations loaded from it. The reported initial objective value of a resumed run is the energy of the loaded iteration.

The loader does not compare the Hamiltonian file named in the checkpoint header or the orbital ordering with the current run, so resume with the same Hamiltonian file, electron count and orbital ordering as the run that wrote the checkpoint. A different Hamiltonian with the same operator pool loads without an error and gives meaningless energies.

A complete iteration includes its energy, declared parameter count, operator indices and one value per parameter. Each line ends with a newline, including the last parameter. If a write stops partway through the final iteration, the loader reports the last complete iteration and resumes from it. A file with no complete iteration or with a malformed earlier iteration gives an error. Loading alone leaves the file intact. When `--adapt-save` writes the next iteration to that same file, it first removes the incomplete suffix.

When you resume from a separate backup file with `--adapt-load backup --adapt-save`, the solver writes to `{hamiltonian_path}-adapt_params.txt`. If the output file already contains data, its bytes through the selected iteration must match the backup. Saving the first new iteration replaces any later history in the output file. To keep that history, move the output file aside before resuming.

### Memory and Performance Monitoring

**Memory tracking:**

```bash
./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 --adapt --adapt-log-memory
```

Prints the peak resident memory (RSS) of the process at the start of each ADAPT iteration, counting iterations from 0.

**Verbose output:**

```bash
./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 --verbose
```

Provides detailed iteration information including:

- Parameter statistics (max absolute value, L2 norm)
- Energy changes between iterations
- Selected operators (for ADAPT)
- Gate count statistics
- Timing information

### Parallel ADAPT-VQE

Operator gradient computation in ADAPT-VQE can be parallelized using MPI:

```bash
mpirun -np 8 ./build/vqe/nwq_vqe -f hamiltonian.txt -p 4 -b NVGPU --adapt --adapt-maxeval 50
```

Each MPI rank evaluates the gradients of a subset of operators, which reduces the wall-clock time for large operator pools. Rank 0 runs the inner optimization of each iteration and prints the results. The reported number of energy evaluations includes the operator gradients of all ranks. The reference energy, the energy at the start of each iteration and the optimized energy, which every rank computes, count once. Standard VQE does not use MPI, so run it as a single process.
On multi-GPU nodes, launch one MPI rank per GPU (`--gpus-per-task=1` with scheduler-specific GPU binding).

## Configuration Reference

### CLI Defaults and Behavior

**Symmetry Level:** Values range from 0 to 3, with 3 as the default. At level 1 and above, a single or same-spin double excitation shares its amplitude with its spin-flipped copy. Levels 2 and 3 build the same ansatz, in which mixed-spin doubles also share an amplitude with their spin-flipped copies, except those that are their own copy. At level 0 every excitation has its own amplitude.

**Parameter Bounds:** Default bounds are -π to π. Narrower bounds, such as `-lb -0.9 -ub 0.9`, confine every amplitude to that range.

**ADAPT-VQE Iterations:** Default maximum is 50 iterations.

**Tolerances:**

- Gradient tolerance (ADAPT): 1e-3. In each iteration ADAPT computes the energy gradient of every pool operator, including those already in the ansatz, and stops when the L2 norm of this gradient vector is below the tolerance. Otherwise it appends the operator with the largest absolute gradient, which may already be in the ansatz, and reoptimizes all amplitudes. These are the rules of Grimsley et al., [Nat. Commun. 10, 3007 (2019)](https://doi.org/10.1038/s41467-019-10988-2).
- Energy tolerance (ADAPT): Disabled by default. When enabled, ADAPT stops when energy change between iterations drops below this threshold. An iteration that leaves the amplitudes unchanged has no energy change by construction and does not satisfy this rule.

**Time Limits:** `--maxtime` limits the wall-clock time in seconds of the VQE optimization, or of each ADAPT inner optimization. In the CLI, a value less than or equal to 0 means no limit, which is the default. The Python fields `max_time` and `adapt_max_time` have no limit by default and accept only positive values.

**ADAPT Inner Optimizer:** The inner optimizations of ADAPT-VQE use `LD_LBFGS` by default. The gradient-norm rule assumes that each inner optimization reaches a minimum. If one leaves the amplitudes where the previous iteration ended, with zero for the operators just appended, as `LN_COBYLA` can with a small `--maxeval` and many amplitudes, the state does not change and every later iteration would repeat it, so ADAPT stops and reports that it did not converge. This check applies only when the repetition is certain. The inner optimizer must be a local optimizer that draws no random numbers (`LD_LBFGS`, `LD_VAR1`, `LD_VAR2`, the `LD_TNEWTON` variants, `LD_MMA`, `LD_SLSQP`, `LN_COBYLA`, `LN_BOBYQA`, `LN_NEWUOA`, `LN_NEWUOA_BOUND`, `LN_NELDERMEAD`, `LN_SBPLX`), and SPSA must not supply its gradients, which happens only with `--spsa` and an `LD_` optimizer. The inner optimization must also have stopped for a reason other than `--maxtime`, and no `adapt_initial_parameters` may remain for a later iteration. Otherwise a later iteration can still lower the energy, so ADAPT continues.

**Exit Status:** `nwq_vqe` exits with status 0 when its summary reports `Converged: yes` and with status 1 otherwise, for example when ADAPT-VQE stops at the `-am` iteration limit or because an inner optimization did not change the amplitudes.

### VQE-specific vqe_options

- `initial_parameters`: Custom starting parameters for optimization
- `max_evaluations`: Limit on optimizer objective calls
- `max_time`: Wall-clock time limit
- `optimizer`: NLopt algorithm (LD_LBFGS, LN_COBYLA, etc.)
- `relative_tolerance` / `absolute_tolerance`: Convergence criteria
- `gradient_step`, `central_difference`, `use_spsa_gradient`: Optimizer gradient by finite differences with step h, central (default) or forward, or by SPSA. These apply also to the ADAPT inner optimizer, and only when the optimizer is gradient-based

### ADAPT-specific vqe_options

- `adapt_initial_parameters`: Starting amplitudes for the inner optimization of the ADAPT iteration whose parameter count equals their length. They replace the amplitudes carried over from earlier iterations, and a list of any other length is not used
- `adapt_optimizer`: NLopt optimizer for the ADAPT inner optimizations (default `LD_LBFGS`)
- `adapt_max_evaluations`: Limit on optimizer objective calls per ADAPT inner optimization
- `adapt_max_time`: Time limit per ADAPT inner optimization
- `adapt_gradient_step`: Central-difference step for ADAPT operator gradients (default 1e-4)
- `adapt_log_memory`: Enable memory tracking
- `adapt_save_params`: Auto-save state every iteration
- `adapt_load_state_file`: Resume from checkpoint


# Default Orbital Ordering in the Output

After successful execution of `nwq_vqe`, the output will contain a summary of the results at the end of the printout. For example, the command

```shell
./vqe/nwq_vqe -f ./H415.hamil -p 4 -v --abstol 1e-8 -lb -3.1 -ub 3.1 --maxeval 1000 -o LN_COBYLA --sym 2
```

gives

```
--------- Result Summary ---------
Method                 : VQE
Symmetry level         : 2
# Hamiltonian terms    : 185
# Evaluations          : 688
Converged              : yes
Final objective value  : -1.994763971465417
Initial objective value: -1.829137412352677
Objective delta        : -0.1656265591127404
Evaluation time        : 0.2691 seconds
Operator stats         : 26 operators, 15 unique parameters, 15 total parameters
Circuit stats          : 164 gates (4 1q, 0 2q, 160 Pauli rotations)
Final parameters:
    2^ 0 :: -0.004538353669976969
    3^ 0 :: 1.075865476657577e-05
    2^ 1 :: 5.899263122298629e-06
    3^ 1 :: -0.007195838728140535
    2^ 3^ 1 0 :: 0.05591734340087718
    2^ 6^ 4 0 :: -0.09530591278027951
    2^ 7^ 4 0 :: 5.138858650308338e-07
    2^ 6^ 5 0 :: 2.483383606385681e-06
    2^ 7^ 5 0 :: 0.1754014128790037
    3^ 7^ 4 0 :: -0.1782194895702381
    3^ 6^ 5 0 :: 0.1262214152984972
    3^ 7^ 5 0 :: -5.816806986159893e-06
    2^ 6^ 5 1 :: -0.3726057453674173
    2^ 7^ 5 1 :: -8.835917172875123e-06
    3^ 7^ 5 1 :: -0.081083201640505
```

Each line under `Final parameters` gives an excitation operator $T$ and its amplitude $t$, and the ansatz applies $\exp(t(T - T^\dagger))$ for that excitation. For example, `2^ 0 :: -0.004538353669976969` is the amplitude of $a_2^\dagger a_0$, and `2^ 3^ 1 0 :: 0.05591734340087718` is the amplitude of $a_2^\dagger a_3^\dagger a_1 a_0$. At symmetry levels above 0, excitations related by symmetry share one parameter, and the summary lists one excitation for each parameter.

The default orbital ordering is XACC/Qiskit. For H4 example, the spin orbital ordering is like

```
 3 ----- 7     <= Spatial 3
 2 ----- 6     <= Spatial 2
 1 ----- 5     <= Spatial 1
 0 ----- 4     <= Spatial 0
 α       β
```

That is, `2^ 0` represents $t^{2}_0$ or a single excitation from spin-orbital 0 (spatial 0, alpha) to spin-orbital 2 (spatial 2, alpha). And similarly, `2^ 3^ 1 0` represents $t^{2 3}_{0 1}$ or a double excitation from spin-orbitals 0 (spatial 0, alpha) and 1 (spatial 1, alpha) to 2 (spatial 2, alpha) and 3 (spatial 3, alpha).

With `--ducc` (Python: `use_xacc_indexing = False`), the spin orbitals are numbered occupied α, occupied β, virtual α, then virtual β. For H4 with 2 occupied spatial orbitals, the α spin orbitals are 0, 1 (occupied) and 4, 5 (virtual), and the β spin orbitals are 2, 3 and 6, 7.
