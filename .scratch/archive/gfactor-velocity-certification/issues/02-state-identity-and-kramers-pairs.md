Type: grilling
Status: resolved
Parent: ../map.md

## Question

How must a g-factor consumer identify its physical target states after
diagonalization?

Define one explicit CB/VB identity and Kramers-pair contract for bulk, QW, and
wire results, including mixed-character and broken-gap structures, target
`band_idx`, and the `which_band` choice. Decide how degeneracies are represented
and certified, and whether a target subspace is required when individual
eigenvectors are basis-dependent.

The decision must remove positional-prefix assumptions and silent fallback
selection. In particular, reconcile the current wire character/gap selection
and fallback behavior with the completed diagonalization contract, and specify
the context-rich diagnostic when the requested physical CB/VB doublet cannot be
identified. State the invariant that Chapter 05 and the quickstart should teach
about a zero-field Kramers pair.

## Answer

The canonical g-factor target is a physical Kramers doublet, represented as a
two-dimensional eigensubspace rather than as two individually identified
eigenvectors. This contract applies uniformly to bulk at Γ, QW at Γ, and wire
at kz=0 (the wire propagation direction).

`which_band = 0` selects CB-leading doublets and `which_band = 1` selects
VB-leading doublets. The identity is determined at the doublet level from the
invariant projection weights onto the basis CB manifold (bands 7–8) and the
VB/SO manifold (bands 1–6). A mixed doublet is valid when one weight strictly
dominates the other; the selected weights and mixedness must be retained in the
diagnostic. A tie or numerically ambiguous dominance is a hard identity
failure.

`band_idx` is a one-based doublet ordinal, not an eigenvector position. For a
CB target, ordinal 1 is the lowest-energy CB-leading doublet and later ordinals
are ranked upward. For a VB target, ordinal 1 is the highest-energy VB-leading
doublet and later ordinals are ranked downward. CB and VB edges are found
independently, so a broken-gap structure does not require a global spectral gap
and never uses the largest-gap heuristic.

Pair certification requires both energy degeneracy within the configured
numerical tolerance and closure of the two-dimensional subspace under the
fixed basis time-reversal/Kramers map (1↔4, 2↔3, 5↔6, 7↔8, with the established
phase convention). The individual eigenvectors need not be explicit
time-reversal partners; projector- and trace-based downstream quantities must
be invariant under any orthonormal basis rotation within the certified pair.
An unresolved degeneracy cluster larger than two dimensions is rejected rather
than split arbitrarily; generalized multiplet targets are outside this ticket.

The numerical eigensolver contract must be followed by a physical identity
selector. It accepts only complete, certified candidate pairs and validates
`band_idx` against the number of complete CB-leading or VB-leading pairs, not
against a raw positional prefix. Bulk/QW positional slicing and the wire
largest-gap/legacy-contiguous fallback are removed. Missing, ambiguous,
insufficient, or unresolved targets are hard failures.

The failure diagnostic must include confinement and k-point, solver/backend
and matrix format, requested `which_band` and `band_idx`, candidate/global
indices, energies and pair spread, CB/VB projection weights, available pair
count, and the failed identity or Kramers gate.

Chapter 05 and the quickstart should teach this invariant: at zero magnetic
field and a time-reversal-invariant k-point, a Kramers pair is a degenerate
two-dimensional eigensubspace closed under time reversal—not necessarily two
stable spin-up/spin-down eigenvectors.

## Comments

- Accepted by the user in the wayfinder decision round: all four recommended
  policies (pair-level identity, Kramers-subspace certification,
  strict-dominance mixed-character handling, and hard failure without
  positional fallbacks).
