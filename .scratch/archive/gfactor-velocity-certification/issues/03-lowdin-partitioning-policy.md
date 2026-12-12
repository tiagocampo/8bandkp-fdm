Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 01, 02

## Question

What is the certified second-order Löwdin policy, and where should its depth
live?

Set the required intermediate-state manifold, denominator convention, excluded
target states, Hermitian/symmetrized energy treatment, near-zero denominator
behavior, and degenerate-target-subspace handling for CB and VB g-factors. Decide
which numerical identities and basis-covariance checks prove that tensor
projection preserves the physical sign and anisotropy.

The current bulk/QW and wire routines duplicate the Löwdin algebra and the
lecture describes warning-and-skip behavior. Decide whether a single deep
module should own the shared sum/tensor assembly with geometry-specific operator
adapters, and what an explicit failure must contain when the certified policy
cannot be satisfied. Preserve the existing Zeeman table and fixed basis.

## Answer

The certified policy treats the physical target as a two-dimensional Kramers
projector `P` and the intermediate manifold as its complete orthogonal
complement `Q` at the same time-reversal-invariant k-point. For the finite
8-band FDM Hamiltonian, `Q` contains every certified eigenpair outside `P`,
including CB, VB, SO, and mixed-character states. A truncated solver window is
not a certified g-factor input unless it supplies an explicit completeness
certificate; otherwise the calculation fails before producing an observable.

The target doublet is represented by one common energy `E_P` after its pair
spread has passed the Kramers gate. The general Hermitian Löwdin denominator is

```text
D(n,m,l) = 0.5 * (1/(E_n - E_l) + 1/(E_m - E_l))
```

and reduces to `1/(E_P - E_l)` for the certified degenerate target. The complete
target projector is excluded from `Q`; excluding only matching positional
indices is insufficient. A degeneracy cluster larger than two states is a hard
identity failure and is never split arbitrarily. Degenerate intermediate
states away from the target remain in the complete complementary manifold.

The shared `lowdin_gfactor` depth owns the geometry-independent intermediate
sum, symmetrized denominator, antisymmetric cross-direction tensor assembly,
`hbar2O2m0` normalization, free-electron term, and target-subspace projection.
Bulk, QW, and wire code provide certified states and the shared raw
`M_alpha` operators through geometry-specific adapters; they do not duplicate
the Löwdin algebra. The existing Zeeman table and fixed eight-band basis are
unchanged.

Near-zero denominators are hard failures. The implementation must not warn and
skip, regularize, or silently omit a contribution. Each accepted response must
be Hermitian, and the signed `g_x`, `g_y`, and `g_z` values are obtained by the
existing Frobenius projection onto the projected spin operator in fixed
laboratory axes. No absolute-value or principal-axis repair is allowed.
Projection must be invariant under an arbitrary unitary basis rotation inside
the target Kramers subspace; the effective response and projected spin must
transform covariantly together. Hermiticity, nonzero projection norm, and the
basis-covariance residual are certification gates.

Any failure reports confinement, k-point, requested `which_band`/`band_idx`,
target energy and pair spread, CB/VB identity weights, solver backend and
matrix format, operator adapter/axis/units, intermediate count and completeness
status, the failed denominator or numerical identity, and the configured
tolerance. There is no warning fallback or positional substitution.
