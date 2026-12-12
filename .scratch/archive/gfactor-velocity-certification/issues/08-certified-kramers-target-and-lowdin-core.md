# 08 — Certified Kramers Target and Shared Löwdin Core

Status: resolved
Blocked by: 07

**What to build:** A common g-factor core accepts only a certified physical
target and a complete complementary spectrum, then returns a signed,
basis-covariant g-factor response or a hard failure.

- [x] CB-leading and VB-leading targets are selected by strict physical character dominance, independent edge ranking, and one-based doublet ordinal.
- [x] The target is certified as a two-dimensional Kramers subspace, including time-reversal closure, pair spread, and rejection of larger unresolved clusters.
- [x] The Löwdin complement includes every certified state outside the target and rejects incomplete spectra without an explicit completeness certificate.
- [x] Hermitian symmetrized denominators are used; near-zero denominators, non-Hermitian responses, zero spin-projection norm, and covariance failures are hard errors.
- [x] The result is invariant under an orthonormal basis rotation inside the target pair and preserves signed laboratory-axis components.
- [x] Diagnostics identify the requested target, candidate weights and energies, completeness, operators, failed gate, and threshold.

## Answer

Implemented in the shared `gfactor_certification` module. The core now accepts
only a physically selected CB-leading or VB-leading target and a complementary
spectrum with an explicit completeness attestation.

- Target selection ranks CB-leading doublets upward from the CB edge and
  VB-leading doublets downward from the VB edge, independently. `band_idx` is
  a one-based physical doublet ordinal, and pair-level CB/VB projection weights
  enforce strict identity dominance without positional or gap fallbacks.
- A target is certified only when it is a two-state, orthonormal Kramers
  subspace closed under the shared fixed-basis time-reversal convention. Pair
  spread, per-state and pair weights, time-reversal residual, and target
  metadata are retained. Clusters larger than two are rejected, and a target
  ordinal is reconstructed during computation so public target relabelling
  cannot bypass the physical selector.
- Löwdin assembly includes every state outside the target. The accepted pair
  uses one common `E_P = (E_1 + E_2)/2` after the degeneracy gate, while the
  implementation retains the Hermitian symmetrized denominator form. Near-zero
  denominators, non-finite target/tensor metadata, non-Hermitian responses,
  zero spin projection, non-finite g-components, and covariance failures are
  hard errors. The signed laboratory-axis response is normalized with
  `hbar2O2m0` and includes the free-electron term.
- `complete_spectrum` is recorded as solver provenance; the nonempty
  `completeness_certificate` is the explicit external attestation required by
  the core when the solver return is partial. The core cannot independently
  inspect an external solver window or issuer, so it reports that attestation
  verbatim and never silently infers completeness.
- `gfactor_result` is self-contained: it records target identity, ordinal,
  indices, common energy, pair spread, CB/VB weights, complement count,
  completeness, tolerances, per-axis raw-operator provenance, context, and
  signed components. Rejection diagnostics enumerate available candidate
  indices, energies, spreads, weights, unresolved clusters, failed gates, and
  thresholds.
- `kramers_convention` is the single source of truth for the shared partner and
  phase tables; BdG aliases that table instead of duplicating it. The new
  pFUnit suite covers physical-edge ranking, Kramers and unresolved-cluster
  rejection, complete-complement accounting, explicit completeness evidence,
  signed g-components, metadata, adapter gates, denominator rejection, and
  basis covariance.

Verification completed:

- full CMake build after the final hardening: 60/60 build steps completed;
- `ctest -L unit`: 56/56 passed;
- existing g-factor regression set: 6/6 passed;
- focused velocity/g-factor/TRK/BdG contract set: 7/7 passed.

The new certified core is the seam for tickets 09–11. Their production-route
migrations remain intentionally blocked and the legacy Lowdin callers in
`gfactor_functions.f90` were not changed in this ticket.
