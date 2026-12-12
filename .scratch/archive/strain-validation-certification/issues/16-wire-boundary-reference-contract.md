# 16 — Wire Strain Boundary and Reference Contract

**What to build:** A closed evidence boundary for the current 2D-confined wire
strain route that preserves useful operational checks, labels unsupported
physical claims correctly, and records the selected future reference fixture.

**Blocked by:** 12 — Evidence Ledger and Fail-Closed Publication Gate

**Status:** resolved

- [x] Publish current wire strain output only as benchmark-only or
      expected-rejection unless all required physical evidence is present.
- [x] Require finite complete spectra, Hermiticity, explicit physical target
      identity, and rejection of positional-only or ambiguous edge labels.
- [x] Record that the homogeneous [001] biaxial limit is not a valid physical
      oracle for the current free-sidewall wire route.
- [x] Record the De Caro–Tapfer [100] rectangular fixed-axial reference as the
      first future physical fixture, including geometry, interfaces, sidewall
      conditions, and the reference-to-repository axis permutation.
- [x] Define the minimum future artifact set: complete strain tensor,
      component-wise comparison, character-tracked Bir–Pikus edge shifts, and
      independently recomputable equilibrium/boundary-traction residual.
- [x] Do not repair or replace the wire Navier–Cauchy PDE in this ticket.

## Answer

The shared evidence matrix now carries a machine-readable `wire_boundary` for
both wire rows. It requires finite complete spectra, Hermiticity, explicit
target identity, and the `reject_positional_only_or_ambiguous` edge-label
policy. Wire physical promotion is rejected by the gate; the current route is
benchmark-only and the selected future fixture is expected-rejection until
its physical evidence exists.

The current row explicitly records that homogeneous `[001]` biaxial strain is
not an oracle for the free-sidewall wire route: its axial mapping, traction
condition, and cross-section treatment do not match the active route. The
future contract records the De Caro–Tapfer `[100]` rectangular finite
core-shell geometry, coherent interfaces, free transverse sidewalls, fixed
axial mismatch, and the right-handed permutation
`x_ref -> z_repo`, `y_ref -> x_repo`, `z_ref -> y_repo`.

The future artifact set is complete tensor data, component-wise comparison,
character-tracked Bir–Pikus shifts, and an independently recomputable
equilibrium/boundary-traction residual, with displacement/stress provenance
when needed. No wire PDE source was changed.

Focused verification:

- `python3 -m py_compile tests/integration/test_strain_evidence_matrix.py`
- `python3 tests/integration/test_strain_evidence_matrix.py`
- `ctest --test-dir build -R '^strain_validation_evidence_matrix$' --output-on-failure`

Pointer: `docs/lecture/evidence/strain-validation.json` and
`tests/integration/test_strain_evidence_matrix.py`.
