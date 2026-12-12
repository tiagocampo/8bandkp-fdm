# Canonical Raw Velocity-Observable Seam

Status: implemented — archived 2026-08-23

## Scope

Implement ticket 07 from the shared g-factor certification map. The seam is
responsible for representing and validating the raw operator

`M_alpha = hbar v_alpha = dH/dk_alpha`

in eV Angstrom. It does not select target states, perform Lowdin partitioning,
apply g-factor normalization, or certify optical spectra; those responsibilities
belong to downstream tickets.

## Architecture

Add a focused `velocity_observables` module. Its `velocity_operator` type owns
the operator payload in either dense or CSR form and records axis, confinement,
source adapter, units, dimensions, representation, availability, Hermiticity
residual, finiteness, and validation diagnostics. Constructors deep-copy input
matrices so the observable has independent lifetime and can be finalized safely.

The module exposes format-independent conversion and application helpers, a
validator, and a normalized equivalence comparison. It never divides by hbar
and does not apply `hbar^2/(2m0)`, a free-electron term, or optical prefactors.

The existing Hamiltonian builders remain the single source of the matrices:

- bulk uses `ZB8bandBulk(g='g')` for x, y, and z;
- QW uses `ZB8bandQW(g='g')` for free x/y and the existing 1D CSR commutator
  for confined z;
- wire uses the existing 2D CSR commutator for confined x/y and
  `ZB8bandGeneralized(g='g3')` for free z.

`simulation_setup` keeps its existing CSR cache for current consumers and
additionally exposes three validated `velocity_operator` values. This lets
the later g-factor core migrate without duplicating route-specific adapter
selection.

## Validation behavior

Validation checks square dimensions, finite entries, Hermiticity against the
structural tolerance, and the declared representation. CSR operators are
converted only for diagnostics/comparison; consumers can apply them directly
through CSR SpMV. Explicit unavailable-coordinate zero operators retain their
metadata and are distinguishable from a missing operator. A consumer requiring
an available operator uses the strict validator and receives an `error stop`
with axis, confinement, adapter, representation, units, dimensions, and the
failed residual or threshold.

Equivalent adapters must agree on axis, units, dimensions, availability, and a
normalized max-entry residual. A mismatched adapter, non-Hermitian matrix,
non-finite value, or unexpected absence is not repaired or silently replaced.

## Tests

`tests/unit/test_velocity_observables.pf` tests dense and CSR metadata,
unchanged raw units, dense/CSR application parity, Hermiticity and band-major
commutator values, explicit unavailable-coordinate metadata, invalid operator
diagnostics, and adapter equivalence/mismatch residuals. CMake registers the
test with the existing unit suite.

## Out of scope

Target identity, Kramers certification, shared Lowdin algebra, bulk/QW/wire
g-factor integration, certification reports, lecture edits, and changes to the
k.p, strain, Zeeman, material-parameter, or finite-difference SSOTs.
