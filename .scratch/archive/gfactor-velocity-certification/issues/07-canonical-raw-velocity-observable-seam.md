# 07 — Canonical Raw Velocity-Observable Seam

Status: resolved
Blocked by: None — can start immediately

**What to build:** The supported confinement routes expose one validated raw
velocity observable, `M_alpha = hbar v_alpha = dH/dk_alpha`, so downstream
g-factor code can consume bulk, QW, and wire operators without knowing how
they were constructed.

- [x] Bulk provides validated x, y, and z k-derivative operators in eV Angstrom.
- [x] QW g-factor provides k-derivatives on all three axes; optical ISBT
  requests the confined-direction CSR commutator through an explicit route.
- [x] Wire provides confined x/y commutators and free-z `g3` under the same contract; no `g1` or `g2` mode is introduced.
- [x] Operator results report axis, adapter, units, representation, dimensions, and validation diagnostics.
- [x] Hermiticity, finiteness, band-major indexing, unavailable-coordinate behavior, and duplicate-adapter equivalence are tested.
- [x] Missing or mismatched operators fail explicitly, and no consumer receives an implicitly pre-divided physical-velocity matrix.

## Answer

Implemented the canonical raw observable seam in `velocity_observables`.
`velocity_operator` owns a deep-copied dense or CSR payload and reports axis,
confinement, source adapter, raw units (`eV Angstrom`), representation,
dimensions, availability, finiteness, Hermiticity residual, and diagnostics.
It never divides by `hbar` or applies g-factor/optical prefactors. Strict
validation rejects missing or mismatched adapter provenance, invalid CSR
structure, non-finite entries, non-square/empty operators, and excessive
Hermiticity residuals. Dense/CSR application and normalized equivalence helpers
share the same contract.

`simulation_setup` now retains the legacy `vel(3)` CSR cache and additionally
exposes three validated `velocity_operator` values with this route mapping:

| Confinement | x | y | z |
| --- | --- | --- | --- |
| bulk | `k-derivative` | `k-derivative` | `k-derivative` |
| QW (g-factor) | `k-derivative` | `k-derivative` | `k-derivative` |
| wire | `commutator` | `commutator` | `k-derivative-g3` |

QW optical ISBT has an explicit alternate route: the caller passes
`optical_route=.true.` to `setup_build_velocity_matrices`, which preserves
the z CSR commutator for the optical observable only. It is not reused by
the QW g-factor consumer because the finite-difference position commutator
does not equal the canonical k-derivative.

The current g-factor, wire, QW-optics, and field-oracle verification set passes;
the cross-geometry matrix is the evidence report for the current numerical and
physical labels. Optical QW commutator coverage is kept separate from the QW
g-factor derivative coverage.

The existing `g`/`g3` builder routes remain the formula owners by design;
auditing or changing their exact `dH/dk` calculus is separate Hamiltonian work
and is not folded into this seam ticket.
