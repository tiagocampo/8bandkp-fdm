# Wire Γ regressions

The rectangular GaAs and strained InAs/GaAs references from the recovered
snapshot had split doublets at zero field and zero wave vector. For example,
the two lowest GaAs conduction energies were 1.14981 and 1.15049 eV.
Time reversal requires a degenerate pair here.

The recovered solver in `7c374a9` differs from `52743b3` in two relevant ways.
In `src/physics/confinement_init.f90`, the FD2 wire first derivative now has a
zero diagonal at the walls. The earlier ghost closure left nonzero real
diagonal entries, incompatible with skew-adjointness. In
`src/physics/strain_solver.f90`, Bir–Pikus entries 29 and 30 have corrected
phases and the strain check includes all six components. The operator tests
`test_hamiltonian_2d` and `test_strain_solver` passed, including the all-row
bulk-polynomial check and six-component time-reversal check.

## Acquisition on 2026-12-12

Use `bandStructure` in separate empty directories with each listed TOML
from `tests/regression/configs` copied to `input.toml`. Keep the FEAST/ENERGY
input intact for one run. For the second, change only `method` to `"DENSE"`.
The two `output/eigenvalues.dat` files matched byte for byte in each case.
The two updated references use the DENSE rows with trailing blanks removed.

| Input | Energy interval (eV) | VB + CB | Lowest CB (eV) |
|---|---|---|---|
| wire_gaas_rectangle_k0.toml | [−1.08805, 2.45] | 16 + 8 | 1.14761 |
| wire_inas_gaas_strain_k0.toml | [−0.61, 0.602] | 8 + 4 | 0.287640 |
| wire_gaas_hexagon_interior_k0.toml | [−0.99, 1.706642406184272] | 8 + 4 | 1.14761 |

The hexagon case is an interior box. Its existing reference is unchanged.
The builds used RelWithDebInfo, sequential MKL and one OpenMP thread except
for the strained DENSE run, which used `MKL_THREADING=gnu_thread`,
`MKL_NUM_THREADS=6` and `OMP_NUM_THREADS=2`. The sequential strained DENSE
attempt reached the 600-second time limit. The checks establish discrete
solver agreement at printed precision. They do not establish continuum
convergence or experimental calibration.

## InSb rejection checks

A DENSE/ENERGY `bandStructure` run using `wire_insb_gfactor.toml` with
one Γ step, 8 VB + 6 CB, no `m0` and [−0.5, 4.7] eV found 14 states.
The second and third conduction doublets were 4.69015 and 4.69147 eV.
The upper cutoff of 4.69081 eV lies midway between them. It selects 12
states, permitting the separate incomplete Löwdin complement check.
The test also restores the original 4.7 eV cutoff to require the earlier
14-for-12 eigensolver rejection. Neither case may produce a g-factor.
