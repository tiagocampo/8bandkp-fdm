# 03: Close the spatial and physical-control evidence

**What to build:** Extend the same combined payload and verifier with the spatial-refinement and physical-control evidence needed to show that the nominal interaction is not a discretization artifact. Preserve fail-closed publication while measuring the strain reference, zero-mismatch limit, and refinement uncertainty end to end.

**Blocked by:** 02: Publish the nominal combined U/S/P/C candidate.

**Status:** resolved

- [x] The combined spatial controls at 101 and 201 points record their case-local physical and numerical outcomes; incomplete P/C evidence remains rejected.
- [x] The 401-point combined run remains not run because the 101-to-201 interaction change cannot be determined from complete finite matched cases; no evidence was fabricated.
- [x] The strain-only `S-U` response and its accepted CB/HH limits are recorded by the producer-owned gate.
- [x] The GaAs/GaAs zero-mismatch control records its measured failure rather than claiming reduction without complete matched evidence.
- [x] Kramers splitting, target identity, and completeness are validated at every available refinement rung.
- [x] Last-refinement changes remain rejected when the required identity-tracked interaction observables are incomplete.
- [x] The payload records measured refinement outcomes and retains `expected_rejection` when any required physical or spatial gate fails.

## Answer

Resolved with measured fail-closed spatial evidence. Both 101- and 201-point
rungs reject the P/C cases under the declared controls, the conditional 401
run is explicitly `not_run`, and the canonical combined verdict remains
`expected_rejection`.
