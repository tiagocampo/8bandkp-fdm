# 17 — Strain/SP Downstream and Lecture Handoff

**What to build:** A final evidence handoff that makes accepted strain/SP
claims discoverable to tests and lecture material, while preventing
uncertified profiles, eigenpairs, or operators from being presented as valid
optical inputs.

**Blocked by:**

- 13 — Bulk Strain Two-Sign Certificate
- 14 — QW Strain Identity, Convergence, and Backend Certificate
- 15 — QW SP Fixed-Point Certificate
- 16 — Wire Strain Boundary and Reference Contract

**Status:** blocked — awaiting ticket 15 runtime verification

- [x] Publish the complete cross-route evidence matrix with provenance,
      references, tolerances, convergence status, and evidence tier.
- [x] Register the publication and coverage checks under the existing
      strain-validation/convergence test labels.
- [x] Update lecture evidence so quantitative claims point only to accepted
      rows and current wire claims remain benchmark-only.
- [x] Declare the strain/SP consumer boundary: matched strain-only QW is the
      first optical candidate; SP requires its complete provenance payload;
      combined strain+SP, strained wire, and bulk SP remain excluded.
- [x] Require final profiles, Fermi policy, state identity, eigenpair quality,
      and route-appropriate rebuilt velocity operators before any downstream
      physical claim.
- [x] Add explicit expected-rejection coverage for missing provenance,
      stale profiles/operators, incomplete eigenpairs, unsupported geometry,
      and unproven combined routes.
- [x] Do not claim optical absorption, gain, spontaneous emission, ISBT, or
      spin-resolved accumulation is certified by this handoff.

## Answer

The cross-route matrix now has a `strain-sp-downstream-v1` handoff contract.
It names the accepted bulk two-sign rows and matched strain-only QW row for
lecture use, keeps the current wire route benchmark-only, and marks the QW SP
rows expected-rejection because `sc-convergence.json` is not available as a
complete committed runtime payload. No SP values were invented. Ticket 17
remains blocked because ticket 15 has not completed its full runtime
verification and cannot yet publish a complete committed SP payload.

The downstream intake requires final profiles, Fermi policy, physical state
identity, complete finite normalized eigenpairs with quality evidence, and
route-appropriate velocity operators rebuilt from the final profile. Combined
strain+SP and bulk SP are excluded. Optical absorption, gain, spontaneous
emission, ISBT, and spin-resolved accumulation are explicitly not certified.

Added `test_strain_sp_handoff.py` with expected-rejection cases for missing
provenance, stale profiles/operators, incomplete eigenpairs, unsupported
geometry, and unproven combined routes. The test is registered under both
`strain-validation` and `convergence`; the existing matrix gate remains under
`strain-validation`. Lecture-facing handoff prose lists only accepted rows.

Focused verification:

- `python3 -m py_compile tests/integration/test_strain_sp_handoff.py`
- `python3 tests/integration/test_strain_sp_handoff.py`
- `python3 tests/integration/test_strain_evidence_matrix.py`
- `ctest --test-dir build -R 'strain_validation_(evidence_matrix|downstream_handoff)' --output-on-failure`
- `ctest --test-dir build -R 'coverage_(metadata_contract|matrix)' --output-on-failure`

Pointer: `docs/lecture/evidence/strain-validation.json`,
`docs/lecture/evidence/strain-sp-handoff.md`, and
`tests/integration/test_strain_sp_handoff.py`.
