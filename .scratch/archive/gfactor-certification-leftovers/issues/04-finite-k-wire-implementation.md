# Implement finite-`k_z` wire diagnostics and expected rejection

Type: task
Status: resolved
Parent: ../map.md
Blocked by: 02, 03

## Question

How should the option-2 diagnostic/rejection contract from
[Decide the finite-`k_z` wire pairing, identity, and field-splitting contract](03-finite-k-wire-contract.md) be
implemented at the existing wire g-factor seams?

Implement only the decided minimum:

- preserve the accepted `k_z=0` g-factor target, signed tensor, operator
  provenance, certificate, and legacy `gfactor.dat` output;
- make the wire `mode='kz'` diagnostic use the symmetric sample formula and
  mirror pairing in ticket 03, and emit `output/wire_kz_identity.dat` with
  overlap/projection fields and explicit `identity_unresolved` diagnostics;
- make every nonzero-`k_z` g-factor or field-slope request fail closed with
  `output/gfactor_certificate.dat` status `expected-rejection`, while leaving
  `output/gfactor.dat` absent;
- do not add a finite-`k_z` field model, tensor values, oracle, convergence
  gate, positional fallback, or bulk-limit analogy.

Add the smallest focused tests for symmetric pairing, diagnostic identity,
expected-rejection serialization, and preservation of the accepted Gamma
route. Keep finite-`k_z` optical certification out of scope.

## Answer

Implemented the ticket 03 option-2 contract at the existing application seams.

- `bandStructure` wire `mode = "kz"` now rejects even `nsteps` and values below
  3, samples `kz` symmetrically from `-max` through the zero center to `+max`,
  and preserves the existing sequential branch tracking and `eigenvalues.dat`.
- The sweep retains the certified vectors and writes
  `output/wire_kz_identity.dat`. Rows pair sample `j` with `nsteps+1-j` and
  contain signed `kz`, mirror `kz`, branch indices, time-reversal overlap and
  projection, CB/VB weights on both sides, and `identity_resolved` or
  `identity_unresolved` with a reason. Pair assignment is a deterministic
  one-to-one maximum-overlap assignment from the actual time-reversal
  projection; energies flag near-degeneracy and crossings, and no positional
  identity fallback is available. If a solver-quality check fails, the writer
  preserves the attempted sample diagnostic and emits unresolved rows before
  the application exits nonzero.
- `gfactorCalculation` detects nonzero wire `kz` requests before the existing
  `k0` semantic rejection, serializes `gfactor_certificate.dat` with
  `status=expected-rejection` and the missing finite-`kz` field-model reason,
  removes any stale `gfactor.dat`, and exits nonzero. The accepted Gamma route
  remains unchanged.
- Added `verify_wire_kz_diagnostic.py` and CTest registration
  `verification_wire_kz_diagnostic` using
  `wire_gaas_dense_sparse_dense.toml`. The verifier checks complete
  one-to-one permutations and reciprocal `+/-kz` rows, projection/weight
  consistency, explicit ambiguity/degeneracy evidence, invalid even and
  short sweeps, and a narrow-window solver-quality rejection. It uses
  `TemporaryDirectory` so staged runs leave no temporary tree behind.

Evidence:

- TDD red: the new verifier failed on the pre-change executable because
  `wire_kz_identity.dat` was absent.
- Review red: the extended verifier failed on the pre-rebuild executable
  because it exposed no degeneracy/assignment ambiguity; the rebuilt
  implementation passed and now reports `ambiguous_assignment` rows.
- Green: `ctest --test-dir build -R '^verification_wire_kz_diagnostic$' --output-on-failure`
  passed after building `bandStructure` and `gfactorCalculation`.
- Required focused batch passed 5/5:
  `test_gfactor_certification`, `test_simulation_setup`,
  `regression_wire_insb_gfactor`, `verification_wire_gfactor_certification`,
  and `verification_wire_kz_diagnostic`.
- Direct staged runs outside the repository produced 9 signed kz samples and
  216 diagnostic rows (9 × 24), an expected-rejection finite-kz certificate
  with no `gfactor.dat`, and a certified Gamma wire certificate with
  `g_x=1.6154333551`, `g_y=1.6154333551`, `g_z=5.4617868728`.
- A staged even-`nsteps=8` wire run failed closed with
  `wire kz diagnostic requires an odd wave_vector nsteps >= 3` and emitted no
  identity artifact.
- A staged narrow DENSE ENERGY window failed at solver certification with a
  nonzero exit, wrote 216 `identity_unresolved solver_quality_failed` rows,
  and retained the `# solver_failure sample=1` diagnostic metadata.
- The focused verifier also runs a temporary 3x3 square derived from the
  checked-in fixture and observes explicit `crossing` rows; the 5x5 run
  observes assignment ties and leaves the Gamma pair ambiguity unresolved.
- Final direct staging used the checked-in DENSE/FULL GaAs wire config
  (`nx=ny=5`, nine-point `kz=-0.1..0.1` sweep): `eigenvalues.dat` has 9 data
  rows and `wire_kz_identity.dat` has 216 data rows. The finite-`kz`
  `gfactorCalculation` run returned nonzero with
  `status=expected-rejection`, the explicit missing field-model diagnostic,
  and no `gfactor.dat`. The checked-in DENSE/FULL Gamma config still returned
  `status=certified`, `complete_complement=true`, and
  `g_x=1.6154333551`, `g_y=1.6154333551`, `g_z=5.4617868728`.
- The review regression now clears `output/wire_kz_identity.dat` at
  `bandStructure` startup. A direct same-directory run produced the identity
  artifact (`rc=0`), then rerunning with invalid even `nsteps=8` returned
  nonzero and left the artifact absent.
