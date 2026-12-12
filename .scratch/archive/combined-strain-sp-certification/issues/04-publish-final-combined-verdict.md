# 04: Complete numerical controls and publish the final verdict

**What to build:** Complete the remaining k-parallel, mixing, repeatability, and diagnostic controls through the existing verifier, then atomically publish the combined route's measured verdict. Promote the row only if every nominal, physical, spatial, and numerical gate passes; otherwise preserve `expected_rejection` with the precise failed measurements. Synchronize all publication consumers and reconcile the Wayfinder effort with the outcome.

**Blocked by:** 03: Close the spatial and physical-control evidence.

**Status:** resolved

- [x] The reduced combined fixture explicitly fails the 21, 41, and 81-point k-parallel controls under the fixed 60-second bound; no monotonicity requirement was added.
- [x] The alternate-mixing control explicitly fails its case-local gates under the same bound; no observable was fabricated.
- [x] Fixed-Fermi repeatability is fail-closed because the nominal combined case has no converged finite Fermi source; two runs were not invented.
- [x] The zero-doping InAs/GaAs case is recorded as a diagnostic and does not require a zero-potential gate.
- [x] One complete schema-versioned payload contains the available raw arrays, eigenpair summaries, per-gate results, interaction closure, refinement uncertainty, verifier provenance, and measured control failures.
- [x] The payload contains a producer-owned executable/provenance simulation record for nominal, refinement, and ticket-04 control outcomes; unavailable return codes and not-run controls remain explicit rather than fabricated.
- [x] The validator enforces `physically_validated` iff `promotion_ready` and rejects promotion when any required gate is false.
- [x] Artifact publication uses a same-directory stdlib temporary file and `os.replace`, covered by a focused atomic-write test.
- [x] The combined row remains `expected_rejection`; promotion is possible only when every required gate passes.
- [x] The evidence ledger, downstream handoff, lecture-facing evidence, focused publication tests, and planning status agree with the final verdict.
- [x] The implementation ticket is resolved with the measured outcome; the retained scratch records are closed without relaxing the controls.

## Answer

The combined route is **`expected_rejection`**. The canonical payload is
`docs/lecture/evidence/combined-strain-sp-candidate.json`. Under the declared
60-second ticket-04 control ceiling, `num_kpar=21/41/81` and alternate mixing
return `-1` with missing SP/eigenpair artifacts; fixed-Fermi repeats cannot run
because the primary combined case has no converged finite Fermi level; and the
zero-doping diagnostic records a relative Poisson residual of `1.0` without
applying a zero-potential acceptance gate. The evidence ledger and downstream
handoff retain the row as `expected_rejection`. The payload also records the
verifier executable and provenance for every nominal/control outcome without
inventing unavailable runtime data.
