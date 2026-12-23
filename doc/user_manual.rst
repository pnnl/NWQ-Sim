User Manual
===========

NWQ-Sim in general only requires a C++ compiler. However, in order to
build for GPUs or scaling (up and out) or using other APIs (python, qir,
qiskit), we need the following libraries:

Dependencies
------------

NWQ-Sim has certain dependencies based on the features you want to
utilize. The core requirements are:

-  C++ Compiler (GCC 7.0 or later recommended)
-  CMake 3.20 or later (Project Build Tool)

Additional dependencies depend on the specific features you require:

-  OpenMP (for local single-node execution)
-  MPI (for multi-node execution)
-  CUDA 11.0 or later (for NVIDIA GPU Backend)
-  NVSHMEM 2.9.0 or later (for NVIDIA GPU Cluster Scale-out)
-  ROCM 3.1.0 (for AMD GPU Backend)
-  XACC (for Frontend VQE Algorithm)
-  Python 3.4 (for Python API)
-  Pybind11 2.5.0 (for Python API)
-  mpi4py 3.0.3 (for Python API on a cluster)
-  Qiskit 0.20.0 (for Qiskit interface)
-  Q# runtime (for Q#/QIR interface)

Build from Source
-----------------

NWQ-Sim uses CMake for building, which automatically detects the
execution environment, determines which backends to build, and includes
the appropriate libraries accordingly. To build NWQ-Sim from source,
follow these steps:

1. Clone the NWQ-Sim repository:

.. code:: bash

   git clone --recursive https://github.com/pnnl/NWQ-Sim.git
   cd NWQ-Sim

2. Create a build directory and navigate into it:

.. code:: bash

   mkdir build
   cd build

3. Configure the project using CMake and build

.. code:: bash

   cmake .. -DCMAKE_BUILD_TYPE=Release
   make -j4

Build on HPC Systems
--------------------

For multi-GPU execution on HPCs with NVIDIA GPUs, NWQ-Sim requires the
NVSHMEM library. However, the current version of NVSHMEM library has a
known issue that restricts each GPU to utilize no more than 2GB of GPU
memory. To overcome this limitation, we have incorporated a fix in our
source code.

OLCF Frontier HPC
~~~~~~~~~~~~~~~~~

Currently, for AMD CPU, single/OpenMP/MPI work, for AMD GPU, only single
AMD MI250X GPU works.

Follow these steps to build NWQ-Sim on the OLCF Frontier HPC:

1. Initialize the environment with provided script

.. code:: bash

   source ~/NWQ-Sim/environment/setup_frontier.sh

1. Clone the NWQ-Sim repository:

.. code:: bash

   git clone https://github.com/pnnl/NWQ-Sim.git
   cd NWQ-Sim

2. Create a build directory and navigate into it:

.. code:: bash

   mkdir build
   cd build

3. Configure the project using CMake

.. code:: bash

   CC=gcc CXX=g++ cmake .. -DCMAKE_BUILD_TYPE=Release

4. (ISSUE) Default clang++ compiler on Frontier HPC produces
   slow-running code. hipcc improves performance but can’t be set
   directly in CMake. A temporary fix is provided below to replace
   clang++ with hipcc in build scripts:

.. code:: bash

   sed -i 's|/opt/rocm-5.3.0/llvm/bin/clang++|hipcc|g' qasm/CMakeFiles/nwq_qasm.dir/build.make

5. Build

.. code:: bash

   make -j4

OLCF Summit HPC
~~~~~~~~~~~~~~~

Follow these steps to build NWQ-Sim on the OLCF Summit HPC:

1. Initialize the environment with provided script

.. code:: bash

   source ~/NWQ-Sim/environment/setup_summit.sh

2. Build NVSHMEM

-  Download and extract the NVSHMEM txz archive from
   `here <https://developer.download.nvidia.com/compute/redist/nvshmem/>`__.
   For example, to download and extract NVSHMEM 2.9.0:

.. code:: bash

   wget https://developer.download.nvidia.com/compute/redist/nvshmem/2.9.0/source/nvshmem_src_2.9.0-2.tar.xz

   tar -xf nvshmem_src_2.9.0-2.tar.xz

-  For NVSHMEM version older than 2.10, replace the mem.cpp file in
   nvshmem_src

.. code:: bash

   cp ~/NWQ-Sim/nvshmem_util/mem.cpp ~/nvshmem_src_2.9.0-2/src/mem/mem.cpp

-  Copy the provided NVSHMEM build script to nvshmem_src folder and then
   build it

.. code:: bash

   cp ~/NWQ-Sim/nvshmem_util/scripts/build_nvshmem_summit.sh ~/nvshmem_src_2.9.0-2/
   cd ~/nvshmem_src_2.9.0-2
   ./build_nvshmem_summit.sh

Note, the current bootstrape of nvshmem on Summit requires gcc 9 or 10.

Finally, build NWQ-Sim using the steps in `Build from
Source <#build_base>`__

NERSC Perlmutter HPC
~~~~~~~~~~~~~~~~~~~~

Follow these steps to build NWQ-Sim on the NERSC Perlmutter HPC:

1. Initialize the environment with provided script

.. code:: bash

   source ~/NWQ-Sim/environment/setup_perlmutter.sh

2. Build NVSHMEM

-  Download and extract the NVSHMEM txz archive from
   `here <https://developer.download.nvidia.com/compute/redist/nvshmem/>`__.
   For example, to download and extract NVSHMEM 2.11.0:

.. code:: bash

   wget https://developer.download.nvidia.com/compute/redist/nvshmem/2.11.0/source/nvshmem_src_2.11.0-5.txz

   tar -xf nvshmem_src_2.11.0-5.txz

-  Find the mem.cpp file in nvshmem_src in

.. code:: bash

   nvshmem_src_2.11.0-5/src/host/mem/mem.cpp

Comment out the line (line 41)

.. code:: c

   #include "common/nvshmem_common_ibgda.h"

-  Copy the provided NVSHMEM build script to nvshmem_src folder

.. code:: bash

   cp ~/NWQ-Sim/nvshmem_util/scripts/build_nvshmem_perlmutter.sh ~/nvshmem_src_2.11.0-5/
   cd ~/nvshmem_src_2.11.0-5

add the following configurations into the build file
“build_nvshmem_perlmutter.sh” before the cmake command.

.. code:: bash

   export NVSHMEM_IBGDA_SUPPORT=0
   export NVSHMEM_IBRC_SUPPORT=0
   export NVSHMEM_IBDEVX_SUPPORT=0

-  Compile and build NVSHMEM

.. code:: bash

   ./build_nvshmem_perlmutter.sh

Finally, build NWQ-Sim using the steps in `Build from
Source <#build_base>`__

ALCF Theta HPC
~~~~~~~~~~~~~~

Follow these steps to build NWQ-Sim on the Argonne ALCF Theta HPC:

Initialize the environment with provided script

.. code:: bash

   source ~/NWQ-Sim/environment/setup_theta.sh

Then build NWQ-Sim using the steps in `Build from
Source <#build_base>`__

Program Runtime Configuration Options
-------------------------------------

This guide provides detailed instructions on how to execute the compiled
program along with the available command-line arguments to configure the
program runtime.

**Location:** Navigate to the ``build`` directory in your local project
workspace.

**Execution:**

Run the executable program with the desired command-line arguments to
adjust program behaviors as needed. Below is a comprehensive list of the
command-line arguments:

-  ``-q, --qasm_file <FILE_PATH>``: Executes a simulation using the
   provided QASM file.

-  ``--qasm_string <STR>``: Executes a simulation using the provided
   QASM string.

-  ``-j, --json_file <FILE_PATH>``: Executes simulation using the
   provided JSON file (Qiskit Qobj format).

-  ``--json_string <STR>``: Executes simulation using the provided JSON
   string (Qiskit Qobj format).

   Qobj statevector output uses ``state_vector=[...]`` in basis index
   order on all backends. MPI streams the amplitudes to rank zero in
   bounded chunks.

-  ``-t, --test <INT>``: Runs the testing benchmarks for the specific
   index provided.

-  ``-a, --all_tests``: Runs all available testing benchmarks.

-  ``--backend_list``: Lists the available backends on the current
   platform. The complete list of available backends are:

   -  CPU
   -  OpenMP
   -  MPI
   -  NVGPU
   -  NVGPU_MPI
   -  AMDGPU

-  ``-b, --backend <BACKEND>``: Sets the backend for your program to the
   specified one. The backend name string is case-insensitive.

-  ``-s, --shots <SHOTS>`` sets the number of shots to a positive
   integer.

-  ``--disable_fusion``: Disables gate fusion during simulation.

-  ``--basis``: Activates the program to run benchmark circuits using
   only basis gates.

-  ``--sim <METHOD>``: Sets the simulation method. Available options:

   -  ``sv``: Statevector simulation.
   -  ``dm``: Density-matrix simulation. For ideal simulation on a CPU,
      use ``-b CPU --sim dm``. OpenMP and MPI support only ``sv``.
      When using ``--device``, use the basis gates and two-qubit
      connections supported by the calibration.

-  ``--random_seed <INT>``: Sets the random seed for the simulation.

-  ``-v, --verbose``: Enables verbose simulation trace.

-  ``--device <FILE_PATH>``: Sets the path to a device configuration
   JSON file for density matrix simulation. This automatically selects
   the Density Matrix simulator. With explicit measurements, readout
   noise acts on the measured qubits at each measurement. Without
   explicit measurements, the simulator samples all qubits. Changes made
   by ``MODIFY_NOISE`` persist across intermediate measurements in the
   same shot. Each shot starts with the original calibration.

-  ``--layout <FILE_PATH>``: Specifies the path to a JSON file mapping
   logical qubits to physical qubits.

-  ``--layout_str <STR>``: Specifies a string format mapping logical
   qubits to physical qubits.

-  ``-h, --help``: Prints the help message.

-  ``-f, --fidelity``: Calculates the fidelity resulting from quantum
   noise channels. **Notes**:

   -  The statevector simulator provides the ideal reference. Supply
      ``--device`` to compare it with the calibrated density-matrix
      simulation. Without calibration, both simulators evolve the ideal
      circuit, so a unitary circuit starting from the same pure state
      should give fidelity one up to numerical roundoff.
   -  The CLI and C++ API reject a nonfinite fidelity or a value outside
      [0, 1] by more than ``4e-10``. They return the computed value
      without clipping within this tolerance. CMake Debug builds also
      reject a nonfinite imaginary component or an absolute imaginary
      residual above ``1e-10``. For distributed runs, these checks apply
      to the global sum.
   -  With ``--backend NVGPU_MPI``, only rank 0 runs the reference. All
      ranks run the density-matrix simulation. Each GPU must hold at
      least one full row and at least 32 density-matrix elements. For
      ``n`` qubits, this requires ``n >= 3`` and a power-of-two GPU
      count no greater than ``min(2^n, 2^(2n-5))``.
   -  With ``--init_file``, both simulations start from the same pure
      state. Use ``--init_format sv``. With ``--dump_file``, the output
      is the density matrix.

-  ``--metrics`` prints circuit metrics and skips simulation for QASM or
   Qobj input. With ``--test`` or ``--all_tests``, the selected
   benchmarks still run with the requested simulation method and device
   profile.

-  ``--init_file <FILE_PATH>`` loads a binary state in the format
   described below. The file length must match the circuit and input
   format exactly. A statevector must have finite squared norm within
   ``1e-10`` of one. The loader rejects invalid vectors without
   rescaling them.

-  ``--init_format <sv|dm>`` defaults to the requested ``--sim`` value
   (``sv`` by default), even when ``--device`` enables density-matrix
   simulation. The statevector simulator accepts ``sv``. The
   density-matrix simulator accepts ``dm`` or constructs a pure-state
   density matrix from ``sv``.

-  ``--dump_file <FILE_PATH>`` writes the state once after execution.
   QASM runs return counts without a state dump by default. For circuits
   with mid-circuit measurements, the dump contains the state from the
   last shot.

   Input and output use native-endian 64-bit doubles with no header. All
   real parts come first, followed by all imaginary parts in the same
   order. An n-qubit statevector uses basis index order and occupies
   ``16 * 2^n`` bytes. A density matrix uses row-major order and
   occupies ``16 * 4^n`` bytes. All MPI ranks must access the same file.

-  ``--hw_tensorcore``: Enables the use of Tensor Cores on Nvidia GPUs.

-  ``--hw_matrixcore``: Enables the use of MatrixCore hardware on AMD
   GPUs.

-  ``--hw_threads <INT>``: Specifies the number of OpenMP threads to
   use.

-  ``--hw_avx512``: Enables the use of AVX512 hardware instructions.

**Example Usage:** To run the qasm frontend from the ``build`` directory
with a specific backend, a total number of shots, and a simulation
method, use the following command:

.. code:: bash

   ./qasm/nwq_qasm --backend <name> --shots <value> --sim <method> -q <path/to/qasm>

Replace ``<name>``, ``<value>``, ``<method>``, and ``<path/to/qasm>``
with your desired backend name, number of shots, and simulation method
respectively.

Please ensure that you replace ``/qasm/nwq_qasm`` with the actual name
of your compiled executable file if not using the qasm frontend.

To compute the fidelity, add the ``-fidelity`` flag (with an optional
device JSON path):

.. code:: bash

   ./qasm/nwq_qasm --backend <name> --shots <value> --sim <method> -q <path/to/qasm> --fidelity --device <path/to/device_json>

**Legacy Flag Options**

The following options were part of earlier versions of NWQ-Sim and are
still supported for backward compatibility. The primary changes include
switching from single dashes (``-``) to double dashes (``--``) for long
flags, and some argument names have been updated for better clarity. It
is recommended to use the updated flags where applicable, but these
legacy options will continue to function:

-  ``-qs``: Equivalent to ``--qasm_string``.

-  ``-js``: Equivalent to ``--json_string``.

-  ``-metrics``: Equivalent to ``--metrics``.

-  ``-initial``: Equivalent to ``--init_file``.

-  ``-initial-format``: Equivalent to ``--init_format``.

-  ``-dump``: Equivalent to ``--dump_file``.

-  ``-layout``: Equivalent to ``--layout``.

-  ``-layout-string``: Equivalent to ``--layout_str``.

-  ``-device``: Equivalent to ``--device``.

-  ``-backend``: Equivalent to ``--backend`` or ``-b``.

-  ``-backend_list``: Equivalent to ``--backend_list``.

-  ``-shots``: Equivalent to ``--shots`` or ``-s``.

-  ``-sim``: Equivalent to ``--sim``.

-  ``-basis``: Equivalent to ``--basis``.

-  ``-fidelity``: Equivalent to ``--fidelity`` or ``-f``.

Running on Frontier HPC
~~~~~~~~~~~~~~~~~~~~~~~

To run NWQ-Sim on the Frontier or Crusher Supercomputer, initilize the
environment first

.. code:: bash

   source ~/NWQ-Sim/environment/setup_frontier.sh

Launch multi-CPU execution for regular or interactive jobs:

.. code:: bash

   srun -N <nodes> -n <CPUS> ./qasm/nwq_qasm <NWQ-Sim Command> --backend MPI

For example:

.. code:: bash

   srun -N 4 -n 32 ./qasm/nwq_qasm --backend MPI -q ../data/openqasm/adder_n28.qasm

Running on Summit HPC
~~~~~~~~~~~~~~~~~~~~~

To run NWQ-Sim on the Summit Supercomputer, initilize the environment
first

.. code:: bash

   source ~/NWQ-Sim/environment/setup_summit.sh

Launch multi-GPU execution for regular or interactive jobs:

.. code:: bash

   jsrun -n<GPUS> -a1 -g1 -c1 -brs <NWQ-Sim Command> --backend NVGPU_MPI

When using multi-nodes, nvshmem requires the same number of PEs for all
nodes. Since each Summit node has 6 GPUs, we need to specify 4 per
nodes. An example is given in the following:

.. code:: bash

   jsrun -n 64 -a1 -g1 -c1 -r4 ./qasm/nwq_qasm -q ../data/openqasm/bv_n14.qasm --backend NVGPU_MPI

Replace with the total number of GPUs, and with the NWQ-Sim execution
command.

Running on Perlmutter HPC
~~~~~~~~~~~~~~~~~~~~~~~~~

To run NWQ-Sim on the Perlmutter Supercomputer, initialize the
environment first

.. code:: bash

   source ~/NWQ-Sim/environment/setup_perlmutter.sh

Launch multi-GPU execution for regular or interactive jobs:

.. code:: bash

   srun -C gpu -N <NODES> -n <GPUS> -c 1 --gpus-per-task=1 --gpu-bind=single:1 <NWQ-Sim Command> --backend NVGPU_MPI

Replace ``<NODES>`` with the number of compute nodes, ``<GPUS>`` with
the total number of GPUs, and ``<NWQ-Sim Command>`` with the NWQ-Sim
execution command.

Running on Theta HPC
~~~~~~~~~~~~~~~~~~~~

To run NWQ-Sim on the Theta Supercomputer, initilize the environment
first

.. code:: bash

   source ~/NWQ-Sim/environment/setup_theta.sh

Launch regular or interactive jobs and use the following command to
execute:

.. code:: bash

   aprun -n <NODES> -N 1 <NWQ-Sim Command> --backend MPI

Replace ``<NODES>`` with the number of compute nodes

RESET and shots
---------------

A statevector represents one trajectory. A direct C++ ``sim`` call
samples the RESET outcome according to its Born probability, normalizes
that branch and moves the selected qubit to zero. Repeated measurements
of that state sample the same trajectory.

Whenever RESET computes branch probabilities, the two masses must be
nonnegative and their sum must be finite and within 2e-10 of one.
The check uses the global sum and preserves tiny nonzero branches.
It does not add a probability pass to terminal counts-only sampling.

For QASM and Qobj, the frontend batches independent shots. When it can
prove a qubit is zero, it omits RESET. For a known one, it uses X. A
file input supplies no such guarantee. If the wire is only measured
after RESET, the frontend samples once in a batch and clears that bit
before mapping results to classical registers. A requested statevector
uses the last shot's original RESET bits to project only those wires.
Other wires retain their conditional coherence.

When a reset wire is reused, a group of S shots with a common history
splits into a binomial number of one outcomes with probability p(1)
and the remaining zero outcomes. Only nonempty branches run. The
frontend visits at most min(2^R, S) leaves for R binary splits along
a path. It saves a sibling in a spare half-vector when the suffix
leaves that storage intact. Otherwise it replays the prefix using the
recorded outcomes. Circuits with intermediate measurements already
run one trajectory per shot.

Density-matrix simulation adds the 11 block of the reset wire to its 00
block and clears the other three blocks. The resulting state can be
mixed. For example, preparing a Bell pair and resetting q[0] gives 00
and 10 with equal probability in q[1]q[0] order. Use ``--sim dm`` to
save the mixture. ``--fidelity`` rejects a RESET that leaves no unique
pure reference.

Noise Model Update API
----------------------

This API allows you to dynamically update the noise model in a quantum
circuit using special commands within your QASM file. The API supports
operations to scale, set, or reset various noise parameters for specific
qubits or gates.

Syntax
~~~~~~

``MODIFY_NOISE`` ``<OP_TYPE>`` ``<NOISE_TYPE>`` ``<VALUE>``
``<TARGET>``;

-  **``MODIFY_NOISE``**: The keyword that indicates a noise update
   operation.
-  **``<OP_TYPE>``**: The type of operation to perform on the noise
   parameter. Available operations:

   -  ``SCALE``: Scale the existing noise parameter by the provided
      value.
   -  ``SET``: Set the noise parameter to the provided value.
   -  ``RESET``: Reset the noise parameter to its default value (in this
      case, ``<VALUE>`` is omitted).

-  **``<NOISE_TYPE>``**: The type of noise to update. Supported noise
   types:

   -  ``T1``: Relaxation time for qubits.
   -  ``T2``: Dephasing time for qubits.
   -  ``<ACTUAL_GATE>_LEN``: Duration of a specific quantum gate
      operation (e.g., ``CX_LEN`` for a CX gate).
   -  ``<ACTUAL_GATE>_ERR``: Error rate of a specific quantum gate
      (e.g., ``CX_ERR`` for a CX gate).
   -  ``READOUT_LEN``: Duration of the qubit measurement process.
   -  ``READOUT_M0P1``: Probability of measurement error when preparing
      in state ``|1⟩`` and measuring ``|0⟩``.
   -  ``READOUT_M1P0``: Probability of measurement error when preparing
      in state ``|0⟩`` and measuring ``|1⟩``.

-  **``<VALUE>``**: The value to scale or set the noise parameter to.
   This is a floating-point number and is omitted for the ``RESET``
   operation.

   Durations are finite, nonnegative values in seconds. ``T1`` and
   ``T2`` must be positive and can be set to ``inf`` for zero decay
   rate. Readout probabilities must be in ``[0, 1]``. Gate errors are
   depolarizing parameters in ``[0, 4/3]`` for one qubit and
   ``[0, 16/15]`` for two qubits. ``SCALE`` takes a finite, nonnegative
   factor. It caps scaled gate errors at 1 and leaves scaled durations
   uncapped.

-  **``<TARGET>``**: The target qubits or gate for the operation:

   -  For single-qubit noise parameters (``T1``, ``T2``,
      ``READOUT_LEN``, etc.), you can specify multiple qubits, such as
      ``q[0], q[1], q[3]``, or a qubit register such as ``q``, to apply
      the operation to all associated qubits.
   -  For gate-related noise parameters (e.g., ``CX_LEN``, ``CX_ERR``),
      specify the target gate with two directional qubits (e.g.,
      ``q[0], q[1]``).

Examples
~~~~~~~~

1. **Scaling T1 Time for Qubits 0 and 1**
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This command scales the T1 relaxation time of qubits 0 and 1 by a factor
of 1.2:

::

   MODIFY_NOISE SCALE T1 1.2 q[0], q[1];

2. **Setting Gate Error for a CX Gate between Qubits 0 and 1**
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This command sets the error rate of the CX gate between qubit 0 and
qubit 1 to 0.01:

::

   MODIFY_NOISE SET CX_ERR 0.01 q[0], q[1];

3. **Resetting the Readout Length for Qubit 1**
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This command resets the readout length (measurement time) for qubit 1 to
the default value:

::

   MODIFY_NOISE RESET READOUT_LEN q[1];

4. **Scaling the CX Gate Length between Qubits 0 and 1**
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This command scales the CX gate duration between qubit 0 and qubit 1 by
a factor of 1.1:

::

   MODIFY_NOISE SCALE CX_LEN 1.1 q[0], q[1];

5. **Setting the Readout Error (M0P1) for Qubits 0, 1, and 3**
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

This command sets the readout error for qubits 0, 1, and 3 when
preparing in state ``|1⟩`` and measuring ``|0⟩`` to 0.02:

::

   MODIFY_NOISE SET READOUT_M0P1 0.02 q[0], q[1], q[3];

Error Handling
~~~~~~~~~~~~~~

-  **Invalid Noise Type**: If an unsupported ``<NOISE_TYPE>`` is
   specified, an error will be raised.
-  **Invalid Operation Type**: Only ``SCALE``, ``SET``, and ``RESET``
   operations are supported.

Notes
~~~~~

-  **Directional Gates**: For two-qubit gates, ensure that the qubits
   are specified in the correct order, as gates like ``CX q[0], q[1]``
   and ``CX q[1], q[0]`` represent different operations.
-  **Precision**: The ``<VALUE>`` for ``SCALE`` and ``SET`` operations
   is treated as a floating-point number and can represent very small or
   large adjustments.
-  **Multiple Qubits**: You can specify multiple qubits in one operation
   for single-qubit noise parameters (e.g., ``q[0], q[1], q[3]``). You
   can also use a qubit register to target all qubits associated with
   it.
-  **Case Insensitivity**: The API is case-insensitive, so both
   uppercase and lowercase commands are valid.

NWQ-Sim for Chemistry Simulations
---------------------------------

NWQ-Sim is also capable of conducting chemistry simulations using the
XACC frontend, such as Variational Quantum Eigensolver (VQE)
simulations. This allows for a range of complex quantum chemical
computations using NWQ-Sim.

Below is an example of how to use NWQ-Sim with the XACC frontend for a
VQE simulation:

1. Install XACC by following the steps outlined in the `XACC
   repository <https://github.com/eclipse/xacc#build-from-source>`__.

Note, to successfully install and run XACC on Summit, you need to:

.. code:: bash

   module load openblas

Also, do not use all threads to build (make -j$(nproc –all) install)
which draws error, use:

.. code:: bash

   make -j8 install

To successfully install XACC on Frontier, you need to load the two
modules (the default cray-python/3.9 won’t work)

.. code:: bash

   module load openblas/0.3.17
   module load cray-python/3.10.10

2. Navigate to /NWQSim/xacc folder and create a source file.
3. Include the NWQ-Sim backend implementation in your code:

.. code:: cpp

   #include "nwq_accelerator.hpp"

4. Create an NWQAccelerator object:

.. code:: cpp

   auto nwq_acc = std::make_shared<xacc::quantum::NWQAccelerator>();

5. Utilize the NWQAccelerator with XACC. For example, you can run
   XACC-VQE:

.. code:: cpp

    xacc::Initialize(argc, argv);

   // Get reference to the Accelerator
   auto nwq_acc = std::make_shared<xacc::quantum::NWQAccelerator>();

   nwq_acc->updateConfiguration(
     { std::make_pair("shots", 4096),
       std::make_pair("backend", "cpu"),
       std::make_pair("sim-method", "sv"),
     });

   // Create the N=2 deuteron Hamiltonian
   auto H_N_2 = xacc::quantum::getObservable(
       "pauli", std::string("5.907 - 2.1433 X0X1 "
                             "- 2.1433 Y0Y1"
                             "+ .21829 Z0 - 6.125 Z1"));

   auto optimizer = xacc::getOptimizer("mlpack");

   // JIT map Quil QASM Ansatz to IR
   xacc::qasm(R"(
   .compiler xasm
   .circuit deuteron_ansatz
   .parameters theta
   .qbit q
   X(q[0]);
   Ry(q[1], theta);
   CNOT(q[1],q[0]);
   )");

   auto ansatz = xacc::getCompiled("deuteron_ansatz");

   // Get the VQE Algorithm and initialize it
   auto vqe = xacc::getAlgorithm("vqe");
   vqe->initialize({std::make_pair("ansatz", ansatz),
                     std::make_pair("observable", H_N_2),
                     std::make_pair("accelerator", accelerator),
                     std::make_pair("optimizer", optimizer)});

   // Allocate some qubits and execute
   auto buffer = xacc::qalloc(2);
   vqe->execute(buffer);
   xacc::Finalize();

Replace the target source file in ``NWQ-Sim/xacc/CMakeList.txt`` and
build the project. The executable will be located at
``NWQ-Sim/build/xacc/nwq_xacc``.

Example Execution
~~~~~~~~~~~~~~~~~

Here, we illustrate an execution of the Adapt VQE simulation on a water
molecule using NWQ-Sim. The chart below depicts the variation in delta
energy per iteration of the algorithm. As observed, the desired chemical
accuracy is achieved around the 14th iteration, demonstrating the
effectiveness of the approach.

.. figure:: adapt_vqe.png
   :alt: Adapt VQE Delta Energy Chart

   Adapt VQE Delta Energy Chart

Please note, this is an example; actual results may vary based on the
specific quantum chemistry problem and the precision of your
Hamiltonian.

C++ Tutorial
------------

1. Essential Libraries
~~~~~~~~~~~~~~~~~~~~~~

Include the necessary libraries at the beginning of your program.

.. code:: cpp

   #include "include/backendManager.hpp"
   #include "include/state.hpp"
   #include "include/circuit.hpp"
   #include "include/nwq_util.hpp"

2. Building the Quantum Circuit
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Construct your quantum circuit with the provided functions. The gate

.. code:: cpp

   // Create a circuit with 2 qubits
   int n_qubits = 2;
   auto circuit = std::make_shared<Circuit>(n_qubits);

   // Add some gates to the circuit
   circuit->H(0);
   circuit->CX(0, 1);
   circuit->RZ(0.125, 0);

3. Preparing the Quantum State
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Set up the quantum state simulation backend.

.. code:: cpp

   std::string backend = "CPU";
   std::string sim_method = "sv";
   auto state = BackendManager::create_state(backend, n_qubits, sim_method);

4. Running The Simulation and Gathering Results
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Finally, you can run your quantum circuit with your prepared state and
gather the results. The measurement operation can be added in circuit or
can be directly called from state.

.. code:: cpp

   // Add measurement operation to circuit then simulate
   int shots = 1024;
   circuit->MA(shots);
   state->sim(circuit);
   long long int *result = state->get_results();

or

.. code:: cpp

   // Simulate and then directly sample from state
   int shots = 1024;
   state->sim(circuit);
   long long int *result = state->measure_all(shots);
