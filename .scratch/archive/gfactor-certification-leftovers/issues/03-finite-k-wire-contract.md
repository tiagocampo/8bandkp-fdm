# Decide the finite-`k_z` wire pairing, identity, and field-splitting contract

Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 02

## Question

What exact finite-`k_z` response contract is physically defensible for the
existing 2D-confined wire route, including `±k_z` pairing, subband/orbital
identity tracking, and magnetic-field splitting?

Resolve the physics ambiguity before implementation. The decision must specify
the sampled `k_z` values and `±k_z` pairing rule; the state/subband identity
metric, threshold, and behavior under crossings or unresolved degeneracy; the
field perturbation and splitting/slope equation, field step/sample set, sign,
and units; all required signed tensor components (`g_x`, `g_y`, `g_z`) and
operator provenance; mesh/domain convergence dimensions and thresholds; and
the exact machine-readable artifact paths and status vocabulary. Select an
independent, geometry-matched oracle (finite-field splitting with explicit
orbital/spin separation or a matched external/reference calculation) and state
why it is independent of the production response. Do not promote a universal
wire golden number, a Gamma-point value, or an unmatched-width analogy.

Use the existing wire Kramers/target vocabulary and solver-quality policy. Do
not guess scientific values: the resolution must pin the sample sets, units,
identity metric, component coverage, convergence thresholds, oracle, and
artifact paths that later tickets will execute. If no defensible oracle exists,
the decision must define the reproducible expected-rejection contract instead.
Implementation is blocked on this decision in
[Implement finite-`k_z` wire diagnostics and expected rejection](04-finite-k-wire-implementation.md).

## Answer

The human-selected option 2 is adopted: the certified wire g-factor remains a
Gamma-point (`k_z=0`) observable. A nonzero-`k_z` wire state is not a
same-`k_z` Kramers doublet: time reversal relates the `+k_z` and `-k_z`
Hamiltonians. Therefore no finite-`k_z` signed g-factor, tensor, or magnetic
field splitting is emitted or physically promoted by this map.

The minimal finite-`k_z` diagnostic contract is:

- A wire `mode='kz'` dispersion diagnostic uses the existing `max` value in
  `1/Angstrom` and an odd `nsteps >= 3`, with
  `kz_j = -max + 2*max*(j-1)/(nsteps-1)`. The central sample is `k_z=0` and
  sample `j` pairs with `nsteps+1-j`; no universal `max` or golden wire value
  is prescribed.
- The diagnostic records the time-reversal pairing metric
  `|<T psi_i(+k_z) | psi_l(-k_z)>|^2`, the CB/VB projection weights, and the
  selected branch indices. Pairing is one-to-one and deterministic, but it
  is not a certification gate: no finite-`k_z` identity threshold is promoted
  as scientific evidence. A tie, crossing, missing partner, unresolved
  degeneracy, or failed solver-quality check records `identity_unresolved`
  and never falls back to positional ordering.
- The finite-`k_z` diagnostic has no field perturbation, splitting equation,
  field-step set, or signed `g_x/g_y/g_z` values. Any finite-`k_z` g-factor
  or field-slope request fails closed with `status=expected-rejection`.
  Consequently there is no finite-`k_z` oracle or convergence threshold to
  apply, and no finite-`k_z` physical claim can be labelled `certified` or
  `benchmark-only`.
- The accepted `k_z=0` route remains unchanged: all signed components are
  dimensionless; x/y use CSR-commutator raw operators and z uses the `g3`
  k-derivative, each with raw eV Angstrom operator units. The existing
  finite-field check remains a supporting Gamma-point, wire, axial-`B_z`
  check with its explicit orbital/spin split; it is not a finite-`k_z`
  oracle.
- `output/eigenvalues.dat` remains the dispersion surface. The finite-`k_z`
  branch diagnostic is written to `output/wire_kz_identity.dat` as
  machine-readable rows containing `k_z`, mirror partner, branch indices,
  overlap metric, CB/VB weights, and `identity_status`. A finite-`k_z`
  g-factor request writes the existing
  `output/gfactor_certificate.dat` with `status=expected-rejection` and a
  reason, and must not write `output/gfactor.dat`. The only evidence-status
  vocabulary is the existing `certified`, `benchmark-only`, and
  `expected-rejection`; diagnostic identity states are fields, not new
  evidence statuses.

The independent-oracle decision is therefore explicit expected rejection:
the current repository has no geometry-matched finite-`k_z` field model. A
future finite-`k_z` physical response would need a new decision ticket for
nondegenerate branch slopes and a gauge-complete field model, rather than
silently reusing the Gamma Kramers/Löwdin contract.
