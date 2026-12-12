# Validate finite-`k_z` wire diagnostics and expected rejection

Type: task
Status: resolved
Parent: ../map.md
Blocked by: 04

## Question

Does the implementation satisfy the option-2 finite-`k_z` diagnostic and
expected-rejection contract in a real run?

Run the exact symmetric `k_z` diagnostic and artifact paths fixed by
[Decide the finite-`k_z` wire pairing, identity, and field-splitting contract](03-finite-k-wire-contract.md). Follow
the [real-simulation checklist](../../../../docs/reference/real-simulation-checklist.md):
stage a checked-in configuration outside the repository, run the direct wire
diagnostic and `gfactorCalculation` executables, inspect
`output/eigenvalues.dat`, `output/wire_kz_identity.dat`, and
`output/gfactor_certificate.dat`, and record confinement, backend, mode, grid,
`k_z` sweep, warnings, and intentional rejection. CTest is supporting
evidence, not the completion gate.

Recompute the `±k_z` pairing metric from the diagnostic artifact and verify
that unresolved identity is explicit and fail-closed. Verify that every
nonzero-`k_z` g-factor request is `expected-rejection`, produces no
`gfactor.dat`, and makes no field/tensor/oracle claim. Do not invent a
finite-`k_z` oracle or convergence result; leave the accepted `k_z=0`
evidence unchanged.

## Answer

Validation passed on 2026-08-29 at 11:07 BRT in `/data/8bandkp-fdm` on
Linux 6.18.44-1-MANJARO, with GNU Fortran 16.2.1, CMake 4.4.2, Ninja 1.13.2,
and `OMP_NUM_THREADS=1`. The checkout contained unrelated in-flight parent
changes; none were modified by this validation. The required targets and full
build were freshly checked with:

```text
cmake --build build --target bandStructure gfactorCalculation
cmake --build build
```

Both reported `ninja: no work to do.`. The focused batch

```text
ctest --test-dir build -R '^(test_gfactor_certification|test_simulation_setup|regression_wire_insb_gfactor|verification_wire_gfactor_certification|verification_wire_kz_diagnostic)$' --output-on-failure
```

passed 5/5 in 7.79 s. The verifier was also run directly:

```text
python3 tests/integration/verify_wire_kz_diagnostic.py build "$PWD"
```

and printed `PASS: symmetric wire kz identity diagnostic and finite-kz
g-factor rejection`. `git diff --check` was clean.

Primary direct run (temporary work directory
`/tmp/8bandkp-ticket05-primary.IYnJlD`) used the checked-in
`tests/regression/configs/wire_gaas_dense_sparse_dense.toml` fixture:

```text
install -m 0644 tests/regression/configs/wire_gaas_dense_sparse_dense.toml "$work/input.toml"
mkdir -p "$work/output"
(cd "$work" && OMP_NUM_THREADS=1 /data/8bandkp-fdm/build/src/bandStructure > bandStructure.stdout 2>&1)
```

This is a wire, DENSE/LAPACK `FULL` run on a 5x5 rectangular cross-section
(`dx=dy=3 A`, domain `12x12 A`, 25 grid points, 200x200 matrix) with the
9-point signed sweep `kz=-0.1,-0.075,-0.05,-0.025,0,0.025,0.05,0.075,0.1
1/A`. It returned 0 with no warning or solver rejection. The output
`eigenvalues.dat` has 9 data rows and 25 columns; its first column is the
existing `|k|` display column (`0.1,0.075,0.05,0.025,0,0.025,0.05,0.075,0.1`),
so the signed `kz` values in `wire_kz_identity.dat` are authoritative.

`output/wire_kz_identity.dat` has the required 12-column header and 216 data
rows (9 samples x 24 branches). Each signed `kz` group has all 24 source
branches and a one-to-one complete mirror permutation; the reciprocal mapping
check passed for every nonzero pair. Repeating the identical direct run in
`/tmp/8bandkp-ticket05-primary-repeat.pajqim` produced a byte-identical
identity artifact (`diff` exit 0), establishing deterministic serialization.
The six finite metrics stayed in `[0,1]` (observed min
`6.857668327036735e-31`, max `0.9996883785225923`); maximum
`tr_projection - tr_overlap**2` absolute error was `0.0`, and both CB+VB sums
were within `2.220446049250313e-16` of one. Status counts were
`identity_resolved=168` and `identity_unresolved=48`; reasons were
`none=168`, `ambiguous_assignment=46`, and `missing_partner=2`, all in the
allowed vocabulary. No positional fallback text was present.

The same finite-`kz` fixture staged at
`/tmp/8bandkp-ticket05-gfactor-finite.t8DP3a` was run as:

```text
(cd "$work" && OMP_NUM_THREADS=1 /data/8bandkp-fdm/build/src/gfactorCalculation > gfactor.stdout 2>&1)
```

It returned nonzero (1), wrote `output/gfactor_certificate.dat` with
`status=expected-rejection` and
`diagnostic=expected-rejection: finite-kz g-factor request has no field model for nondegenerate +/-kz response`,
and did not write `output/gfactor.dat`. The serialized zero `g_x/g_y/g_z`
values in this rejection certificate are placeholders only, not physical
components; no finite-`kz` field/tensor/oracle claim is made.

Gamma control used the checked-in
`tests/regression/configs/wire_gaas_k0_complete.toml` fixture in
`/tmp/8bandkp-ticket05-gamma.bFgH2O` with the same `gfactorCalculation`
command. It returned 0 and produced `status=certified`,
`complete_complement=true`, `solver_complete=true`, and
`complement_count=390`. The certificate identifies a CB-leading Gamma target,
DENSE/LAPACK `FULL`, 7x7 rectangular grid (`dx=dy=5 A`, domain `30x30 A`,
49 points, 392x392 matrix), with finite signed components
`g_x=1.6154333551066806`, `g_y=1.6154333551066735`, and
`g_z=5.4617868727505900`. The accepted Gamma route and its `gfactor.dat`
remain intact.

Negative temporary configurations all behaved as required:

- Derived `nsteps=8` returned 1 with explicit `wire kz diagnostic requires an
  odd wave_vector nsteps >= 3`; no identity artifact was produced.
- Derived `nsteps=1` returned 1 with explicit
  `validate_semantic: non-k0 one-point wave-vector sweep is invalid; use
  nsteps >= 2 or mode = k0`; no identity artifact was produced.
- Derived 3x3, `nsteps=3` returned 0 and emitted 72 rows (3x24), including
  50 explicit `identity_unresolved crossing` rows (22 resolved rows).
- Derived DENSE/ENERGY with `emin=-0.001`, `emax=0.001` returned 1. Its
  retained `# solver_failure sample=1` metadata names backend `dense LAPACK`,
  mode `ENERGY`, requested window `[-1.0000E-03,1.0000E-03]`, returned 0,
  status 5, and the `DENSE ENERGY window contains no eigenpairs` reason.
  The identity artifact has all 216 rows explicitly
  `identity_unresolved solver_quality_failed`.

All direct runs used separate `/tmp/8bandkp-ticket05-*` work/output
directories; no validation artifacts landed in the repository. The expected
finite-`kz` rejection and the unresolved solver-quality diagnostics are the
only intentional rejections/warnings observed. This closes ticket 05 without
adding a finite-`kz` oracle, convergence claim, or production code.
