Type: task
Status: resolved
Parent: ../map.md
Blocked by: 02, 03, 04, 05, 11

## Question

How should accepted strain evidence be published to tests, coverage, and
lecture material?

Assemble a machine-readable cross-route matrix with provenance, fixture,
confinement, material system, mismatch sign, target identity, backend,
representation, reference, tolerance, convergence status, and evidence tier.
Register hard gates under the existing validation labels and update the
Chapter 04/08 strain claims only from accepted rows. Keep benchmark-only,
illustrative, and physically unresolved results explicit.

The handoff must also state the minimum SC gate required for a later optical
fixture that enables `[sc]`; it must not silently imply that strain evidence
certifies optical spectra or self-consistent electrostatics.

## Answer

The evidence handoff is published in
[`docs/lecture/evidence/strain-validation.json`](../../../../docs/lecture/evidence/strain-validation.json)
with 11 machine-readable rows. It records fixture provenance, confinement,
material system, mismatch sign, target identity, backend, representation,
reference, tolerance, convergence status, numerical status, physical status,
and evidence tier.

- Bulk has separate physically validated InAs/GaAs compressive and GaAs/InP
  tensile rows backed by the persisted analytical/kdotpy result ledger.
- QW has the accepted compressive row plus zero-mismatch, FD-refinement, and
  reduced dense/FEAST parity controls.
- Wire current output remains benchmark-only. The De Caro–Tapfer `[100]`
  rectangular fixed-axial fixture is recorded as the selected future physical
  target; no current wire row is promoted.
- SP records the charge-neutrality baseline, fixed-Fermi repeatability
  control, k_parallel/grid refinement, raw-potential/charge requirement, and
  independent Poisson residual gate. Combined strain+SP intake is explicitly
  expected-rejection until it has a matched reference and provenance path.

The publication gate is `tests/integration/test_strain_evidence_matrix.py`,
registered as `strain_validation_evidence_matrix` under the existing
`strain-validation` label. The foundational/applied lecture ledgers and
Chapters 04/08 now point at accepted rows and label current wire strain as
benchmark-only. The SP coverage vocabulary/cells were also aligned with the
actual GaAs/AlAs convergence fixture.

Verification: the matrix, foundational/applied ledger checks, fail-closed
evidence checks, the new CTest gate, and both `coverage` tests pass.
