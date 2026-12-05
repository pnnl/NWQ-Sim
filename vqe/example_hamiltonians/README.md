# Example Hamiltonians

Fermionic Hamiltonians in the input format of `nwq_vqe`. Energies are in Hartree.

* `H2_2_1.2_xacc.hamil`: H₂ (2 spatial orbitals, 2 electrons), used in the Python examples of `vqe/README.md`
* `H4_4_0.9_xacc.hamil`: H₄ (4 spatial orbitals, 4 electrons), used in the command-line and ADAPT-VQE examples of `vqe/README.md`
* `H415.hamil`: linear H₄ (4 spatial orbitals, 4 electrons), R(H-H) = 1.5 Å
* `LiH34.hamil`: LiH (6 spatial orbitals, 4 electrons), R(Li-H) = 3.4 Å
* `H618.hamil`: linear H₆ (6 spatial orbitals, 6 electrons), R(H-H) = 1.8 Å
* `H622.hamil`: linear H₆ (6 spatial orbitals, 6 electrons), R(H-H) = 2.2 Å

| Method | Ansatz | H₄ (1.5 Å) | LiH (3.4 Å) | H₆ (1.8 Å) | H₆ (2.2 Å) |
|:--|:--|--:|--:|--:|--:|
| Exact diagonalization | FCI | -1.99615032551880 | -7.78949878539877 | -2.88756937643578 | -2.82434165191321 |
| VQE | UCCSD, symmetry level 2 | -1.99476397298977 | -7.78936855567114 | | -2.80862389847276 |
| ADAPT-VQE | UCCSD pool | -1.99471374601481 | -7.78937306842057 | | -2.82352501284643 |
| Grimsley et al. | FCI | | -7.78949878516939 | -2.88756937438597 | -2.82434165111152 |
| Grimsley et al. | UCCSD | | -7.78938765433587 | -2.87774059976972 | -2.81118282792627 |

The FCI energies come from exact diagonalization of each Hamiltonian in the subspace with its number of electrons. The VQE and ADAPT-VQE energies come from the commands below. The H₆ (2.2 Å) ADAPT-VQE run used `-am 100` and was stopped after iteration 75, 0.82 mHa above the FCI energy, while the gradient norm at the start of that iteration (6.4e-3) was still above the tolerance. The last two rows are from H. R. Grimsley et al., "Is the Trotterized UCCSD Ansatz Chemically Well-Defined?", [J. Chem. Theory Comput. 16, 1 (2020)](https://doi.org/10.1021/acs.jctc.9b01083).

## Commands for the table

Run the commands from the repository root with `nwq_vqe` built in `build`. They are written for LiH. For another molecule, change the file and the electron count `-p`.

VQE with UCCSD at symmetry level 2:

```shell
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/LiH34.hamil -p 4 -b CPU -o LN_NEWUOA --abstol 1e-10 -lb -0.9 -ub 0.9 --maxeval 4000 --sym 2
```

ADAPT-VQE with the UCCSD operator pool:

```shell
./build/vqe/nwq_vqe -f vqe/example_hamiltonians/LiH34.hamil -p 4 -b CPU --abstol 1e-10 --maxeval 4000 -lb -0.9 -ub 0.9 --adapt --adapt-fvaltol -1
```
