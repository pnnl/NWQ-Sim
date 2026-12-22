"""Run from the CMake build directory with python3 ../qasm/tests/test_mpi_state.py."""

import struct
import subprocess
import tempfile
import unittest
from pathlib import Path


class MPIStateTest(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory(dir=".")
        self.addCleanup(work.cleanup)
        self.directory = Path(work.name)

    def simulate(self, gates, *options):
        circuit = self.directory / "state.qasm"
        circuit.write_text(f"""OPENQASM 2.0;
include "qelib1.inc";
qreg q[4];
creg m[4];
{gates}
measure q -> m;
""")
        subprocess.run(
            ["mpiexec", "-n", "2", "qasm/nwq_qasm", "--backend", "MPI",
             "-q", circuit, "--shots", "1", *options],
            check=True, timeout=30, capture_output=True,
        )

    def test_dump(self):
        output = self.directory / "state.dump"
        output.write_bytes(b"x" * 512)  # An older, larger dump must be shortened.
        self.simulate("sx q[0];\ncx q[0],q[3];", "--dump_file", output)

        # SX gives (1+i)/2 and (1-i)/2. CX moves the latter to |1001>.
        real = [0.0] * 16
        imag = [0.0] * 16
        real[0] = real[9] = imag[0] = 0.5
        imag[9] = -0.5
        self.assertEqual(output.stat().st_size, 32 * 8)
        self.assertEqual(struct.unpack("32d", output.read_bytes()), (*real, *imag))

    def test_initial_state(self):
        # Supply -i|1000> independently. X on qubit 0 must produce -i|1001>.
        initial = self.directory / "input.dump"
        output = self.directory / "output.dump"
        values = [0.0] * 32
        values[16 + 8] = -1.0
        initial.write_bytes(struct.pack("32d", *values))
        self.simulate("x q[0];", "--init_file", initial, "--dump_file", output)

        values[16 + 8], values[16 + 9] = 0.0, -1.0
        self.assertEqual(struct.unpack("32d", output.read_bytes()), tuple(values))

    def test_unwritable_dump(self):
        output = self.directory / "missing" / "out.dump"
        with self.assertRaises(subprocess.CalledProcessError) as failure:
            self.simulate("x q[0];", "--dump_file", output)
        self.assertIn(bytes(output), failure.exception.stderr)


if __name__ == "__main__":
    unittest.main()
