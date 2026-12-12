# Combined QW strain and Schrödinger–Poisson certification

Status: resolved

## Problem Statement

Users can rely on separate physically validated certificates for the selected
compressive InAs/GaAs quantum-well (QW) strain route and for a bounded
charge-neutral QW self-consistent Schrödinger–Poisson (SP) fixed point. They
cannot infer that enabling strain and SP together produces a physically
supported result. The two effects interact through state character,
occupation, charge, electrostatic potential, and band-edge shifts, so composing
the two independent certificates would hide nonlinear coupling, identity
drift, non-convergence, or incomplete evidence.

The combined route therefore remains `expected_rejection` even when a run
finishes and produces plausible spectra or profiles. Users need one
reproducible, fail-closed certificate that demonstrates the coupled route with
matched controls, preserves physical state identity, exposes independently
recomputable electrostatic evidence, measures refinement uncertainty, and
publishes its provenance through the existing strain/SP evidence contract.

## Solution

Certify one combined strain+SP QW fixture anchored to the accepted 10 nm
compressive InAs/GaAs strain structure and the accepted SP conservation
policy. Run four otherwise matched cases: unstrained without SP (`U`),
strain-only (`S`), SP-only (`P`), and combined strain+SP (`C`). Use these cases
to publish character-tracked strain response with SP active (`C-P`), SP
response with strain active (`C-S`), and the nonlinear interaction closure
`C-S-P+U`.

The certificate will use the production `bandStructure` application as its
highest end-to-end seam. One dedicated verifier will stage the fixture and its
controls, run the required convergence and repeatability cases, validate every
physical and numerical gate, and emit one machine-readable combined payload.
The existing strain/SP evidence ledger and downstream handoff remain the only
publication seam. No parallel evidence framework or public configuration
feature will be introduced.

The combined row is promoted to `physically_validated` only when every required
case and control passes. If any gate fails, the row remains
`expected_rejection` and the payload records the measured reason; separate
strain-only and SP-only certificates never rescue the combined claim.

## User Stories

1. As a QW simulation user, I want a certified combined strain+SP route, so that I can distinguish a supported coupled result from two independently valid calculations.
2. As a QW simulation user, I want the combined fixture to reuse the accepted compressive InAs/GaAs structure, so that the strain reference remains physically meaningful.
3. As a QW simulation user, I want the combined fixture to reuse the accepted SP conservation policy, so that electrostatic acceptance does not depend on a weaker new contract.
4. As a validation maintainer, I want unstrained/no-SP, strain-only, SP-only, and combined cases, so that each effect and their interaction can be separated.
5. As a validation maintainer, I want all four cases to differ only in their strain and SP switches, so that matched differences have a clear interpretation.
6. As a physics user, I want `C-P` reported, so that I can measure the strain response while self-consistency is active.
7. As a physics user, I want `C-S` reported, so that I can measure the SP response while strain is active.
8. As a physics user, I want `C-S-P+U` reported, so that nonlinear strain–electrostatic interaction is visible rather than assumed negligible.
9. As a physics user, I want a finite nonzero interaction closure to be allowed, so that genuine coupling is not rejected merely for being nonlinear.
10. As a convergence maintainer, I want the interaction observables stable under refinement, so that the closure is not an unresolved discretization artifact.
11. As a band-structure user, I want the complete requested 18-state window retained, so that the required VB, SO, and CB targets are available together.
12. As a band-structure user, I want HH-leading, CB-leading, and LH/SO-mixed targets identified by normalized basis character, so that crossings do not silently relabel states.
13. As a band-structure user, I want target Kramers partners identified as subspaces, so that arbitrary eigenvector ordering is not treated as physical identity.
14. As a validation maintainer, I want missing states or Kramers partners to reject the certificate, so that an incomplete spectrum cannot support a combined claim.
15. As a validation maintainer, I want non-finite eigenvalues, eigenvectors, profiles, or observables to reject the certificate, so that invalid numerics fail closed.
16. As a validation maintainer, I want unresolved character clusters and identity drift to reject the certificate, so that sorted-position matching cannot masquerade as state tracking.
17. As an SP user, I want both SP-active cases to report an authoritative converged flag, so that best-available profiles are not called fixed points.
18. As an SP user, I want the final potential change below the configured tolerance, so that the converged flag is supported by a measured stopping quantity.
19. As an SP user, I want integrated charge neutrality checked independently, so that occupation and doping remain consistent in the coupled fixture.
20. As an SP user, I want an independently recomputed relative Poisson residual, so that acceptance does not rely only on the production solver's own summary.
21. As an SP user, I want exact zero Dirichlet boundaries checked from the raw profile, so that boundary conditions are verified rather than inferred.
22. As an evidence auditor, I want raw potential, charge, dielectric, and doping arrays preserved, so that the electrostatic gates can be recomputed.
23. As an evidence auditor, I want complete finite eigenpair summaries preserved, so that state identity and spectral completeness can be reviewed later.
24. As a strain user, I want the strain-only difference to retain the accepted Bir–Pikus CB and HH limits, so that the combined fixture remains anchored to the established physical reference.
25. As a strain user, I want Kramers splitting bounded in every matched run, so that time-reversal consistency remains explicit.
26. As a convergence maintainer, I want separate spatial and k-parallel controls instead of a Cartesian sweep, so that uncertainty is measured without unnecessary simulation cost.
27. As a convergence maintainer, I want every refinement rung to pass its own physical gates, so that a favorable final difference cannot hide an invalid intermediate result.
28. As a convergence maintainer, I want non-monotonic Fermi, charge, and potential values retained as uncertainty metadata, so that monotonicity is not invented as a universal acceptance law.
29. As a compute maintainer, I want the finest combined spatial run added only when the nominal spatial comparison is unresolved, so that expensive work is evidence-driven.
30. As a numerical maintainer, I want an alternate-mixing control, so that acceptance is not tied to one mixing parameter choice.
31. As a numerical maintainer, I want two independent fixed-Fermi repeats using the converged combined Fermi level, so that the configured value and resulting profiles are reproducible.
32. As a numerical maintainer, I want the combined certificate to use DENSE-LAPACK, so that it follows the selected deterministic route without duplicating backend certification.
33. As a numerical maintainer, I want existing strain dense/FEAST parity evidence reused, so that the combined certificate does not repeat an already accepted representation comparison.
34. As a control-case user, I want a zero-mismatch GaAs/GaAs case to reduce the combined result to the SP-only result, so that the strain-disabled physical limit is explicit.
35. As a control-case user, I want the zero-doping InAs/GaAs case treated as diagnostic, so that intrinsic carriers at finite temperature are not incorrectly required to produce a zero potential.
36. As a publication maintainer, I want one schema-versioned combined payload, so that measurements, gates, and provenance remain atomic.
37. As a publication maintainer, I want every per-case gate and comparison result recorded, so that promotion can be reproduced without rerunning the full suite.
38. As a publication maintainer, I want the combined payload referenced by the existing evidence ledger, so that users have one status vocabulary and one publication authority.
39. As a downstream maintainer, I want the existing handoff to reject the combined route until the payload passes, so that unsupported composition remains impossible.
40. As a downstream maintainer, I want the handoff synchronized when the combined row is accepted or rejected, so that documentation and machine-readable status cannot diverge.
41. As a lecture maintainer, I want any combined quantitative claim to link to the accepted payload, so that illustrative output is not presented as certified evidence.
42. As a user diagnosing failure, I want the payload to name the failed case, observable, threshold, and measured value, so that `expected_rejection` is actionable.
43. As a repository maintainer, I want existing fixtures, verifiers, schemas, and publication gates reused, so that certification does not create a parallel framework.
44. As a repository maintainer, I want the combined certificate to avoid public input-schema changes, so that a validation fixture does not become an unsupported product contract.
45. As a physics maintainer, I want the fixed basis ordering and Bir–Pikus conventions preserved, so that certification cannot redefine the production model.
46. As a physics maintainer, I want an unexpected need to alter Hamiltonian construction, the Poisson solver, or SP convergence logic to stop for explicit approval, so that certification work does not silently change high-risk physics.
47. As an optics user, I want optical-property claims explicitly excluded, so that a combined fixed-point certificate is not mistaken for absorption, gain, emission, or ISBT validation.
48. As a project maintainer, I want the Wayfinder map closed only after the combined row and publication gates are synchronized, so that planning state reflects the delivered evidence.

## Implementation Decisions

- The certified structure is a 10 nm InAs QW with GaAs barriers over the
  accepted 400 Angstrom domain, using GaAs as the strain reference,
  second-order finite differences, and a nominal 201-point spatial grid.
- The accepted SP policy is imported without importing the GaAs/AlAs material
  profile: donor doping is confined to the well layer at `5e18 cm^-3`, acceptor
  doping is zero, temperature is 300 K, charge-neutrality selects the Fermi
  level, the nominal k-parallel grid has 41 points through
  `0.2 Angstrom^-1`, and electrostatic boundaries are zero-valued Dirichlet.
- The primary SP controls use potential tolerance `1e-8`, mixing factor `0.3`,
  and DIIS history `7`.
- The certificate owns four matched production cases: `U`, `S`, `P`, and `C`.
  No result from a different structure or unmatched numerical policy may be
  substituted into their differences.
- Every case requests 12 VB/SO and 6 CB states. Physical targets are the
  HH-leading VB edge, CB-leading CB edge, and the LH/SO-mixed target, selected
  from normalized basis weights and Kramers-subspace identity rather than
  sorted eigenvalue positions.
- SP-active cases require convergence, final potential change below `1e-8`,
  charge-neutrality error below 1%, independently recomputed relative Poisson
  residual below `1e-4`, exact Dirichlet boundaries, and complete finite raw
  electrostatic and eigenpair evidence.
- All matched cases require stable target identities and Kramers splitting no
  greater than `1e-6 meV`.
- The `S-U` control retains the accepted strain limits: CB-shift deviation no
  greater than 10% and HH-shift error no greater than `5 meV`.
- The published combined observables are identity-tracked `C-P`, `C-S`, and
  `C-S-P+U`. Their last-refinement changes must not exceed `2 meV`.
- The spatial combined ladder is 101 and 201 points. A 401-point combined run
  is required only when the 101-to-201 interaction change exceeds the stated
  uncertainty.
- The k-parallel combined ladder is 21, 41, and 81 points on the reduced
  101-point spatial fixture. Spatial and k-parallel controls are not expanded
  into a Cartesian product.
- Existing strain-only 101/201/401 and SP-only refinement evidence is reused;
  accepted evidence is referenced rather than regenerated without need.
- DENSE-LAPACK is the combined certificate backend. Existing strain
  dense/FEAST parity evidence covers representation parity; combined backend
  duplication is excluded.
- The reduced alternate-mixing case uses mixing factor `0.2` and DIIS history
  `5`.
- Fixed-Fermi repeatability uses the converged primary combined Fermi value at
  full published precision in two independent runs. Both must recover the
  configured value exactly and reproduce the profiles and tracked
  observables within recorded precision.
- The GaAs/GaAs zero-mismatch control must reduce the combined result to its
  SP-only counterpart within numerical precision. The zero-doping InAs/GaAs
  case is diagnostic and is not a zero-potential acceptance gate.
- One dedicated verifier owns case staging, executable invocation, parsing,
  identity tracking, physical gates, refinement comparisons, fail-closed
  status, and payload emission.
- One dedicated machine-readable payload owns the exact fixture and solver
  provenance, raw arrays, case measurements, eigenpair summaries, per-gate
  results, interaction closure, refinement uncertainty, verifier pointer, and
  schema version.
- The existing strain/SP evidence ledger and downstream handoff remain the
  only publication interfaces. Their currently stale De Caro periodic-wire
  membership and current-wire rejection wording are synchronized as a small
  prerequisite closeout, not as a new evidence design.
- Promotion is atomic: the combined row becomes `physically_validated` only
  when every hard gate passes. Otherwise it remains `expected_rejection` with
  the measured failure preserved in the payload.
- No public TOML field, new evidence framework, new material parameter, or
  alternate production physics route is introduced.
- If certification exposes a need to change Hamiltonian construction, the
  Poisson solver, SP convergence logic, finite-difference coefficients, or
  another approval-bound contract, implementation stops and requests explicit
  approval rather than absorbing that change into this effort.

## Testing Decisions

- The highest test seam is the public `bandStructure` executable operating on
  staged, reproducible inputs and producing the same files a user consumes.
  Tests validate external physical and publication behavior, not private
  helper layout.
- One combined verifier is preferred over multiple route-specific verifier
  seams. It runs or consumes the `U/S/P/C` cases, recomputes the required
  quantities, and emits the single combined payload.
- The verifier must prove that each matched case is complete and finite before
  computing differences. It must reject missing artifacts, partial spectral
  windows, non-finite values, ambiguous targets, missing Kramers partners, and
  positional-only matching.
- SP-active tests parse the authoritative convergence summary and raw profiles,
  independently recompute charge balance and the Poisson residual, check exact
  Dirichlet boundaries, and retain the complete evidence required to reproduce
  those checks.
- Character tracking follows the existing QW strain prior art: normalized
  basis weights and Kramers-subspace identity select the HH-leading,
  CB-leading, and LH/SO-mixed targets.
- Strain acceptance follows the existing matched strained-minus-unstrained
  Bir–Pikus prior art. Production formulas are not duplicated in the verifier;
  the verifier compares externally observable shifts against the accepted
  reference contract.
- Convergence tests compare the defined spatial and k-parallel ladders, require
  every rung to pass its case-local gates, and report non-monotonic diagnostics
  without inventing a monotonicity requirement.
- Control tests cover zero mismatch, alternate mixing, fixed-Fermi
  repeatability, and the diagnostic zero-doping case.
- Publication tests validate schema, provenance, raw-array completeness,
  per-gate results, status transitions, unique row identity, artifact
  references, and synchronization between the combined payload, evidence
  ledger, downstream handoff, and lecture-facing evidence.
- Expected-rejection tests mutate or omit one required property at a time and
  prove that the combined row cannot be promoted by separate strain-only or
  SP-only evidence.
- The focused completion gate includes the combined verifier, evidence-matrix
  publication test, downstream-handoff test, relevant coverage metadata tests,
  and scoped formatting/JSON checks.
- Physical completion additionally requires the real-simulation record:
  executable, checked-in or verifier-owned reproducible fixture, confinement,
  backend, selection mode, grids, k-parallel sampling, output artifacts,
  convergence state, physical sanity checks, and any warning or rejection.

## Out of Scope

- Optical absorption, gain, spontaneous emission, ISBT, excitonic response,
  spin-resolved accumulation, and velocity-operator certification.
- Treating the combined certificate as an optical certificate or downstream
  optical readiness claim.
- Wire SP, bulk SP, additional QW material systems, additional wire
  structures, or a multi-confinement SP certification matrix.
- General periodic-wire support or further certification of the finite
  InAs/GaAs core-shell wire route.
- Dense/FEAST duplication of the combined certificate.
- A spatial-by-k-parallel Cartesian convergence sweep.
- Changes to the fixed basis ordering, material parameters, Bir–Pikus formulas
  or topology, k·p topology, Zeeman topology, finite-difference coefficients,
  Hamiltonian construction, Poisson solver, or SP convergence semantics.
- DIIS redesign, new charge-density physics, new Fermi policies, or silent
  correction of invalid/non-converged configurations.
- Public input-schema additions or a new evidence/publication framework.
- Promotion based on plots, logs, iteration counts, separate certificates, or
  plausible output without the complete combined payload.

## Further Notes

- The resolved combined-fixture decision is the design authority for this
  spec. This document consolidates it for implementation and does not reopen
  the fixture, thresholds, state identities, or publication architecture.
- The Wayfinder effort deliberately permits execution tickets. Its planning
  fog is cleared; ticket 04 resolved the combined certification task with a
  measured `expected_rejection` and synchronized publication state.
- The existing finite InAs/GaAs wire row remains `expected_rejection`; the
  physically validated De Caro–Tapfer periodic strip is a separate fixture and
  does not promote that row.
- The worktree already contains user changes and untracked Wayfinder artifacts.
  Implementers must preserve them and review the final diff before claiming
  completion.
