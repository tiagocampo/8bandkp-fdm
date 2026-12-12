Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: none

## Question

What is the authoritative physical contract for deep Bir–Pikus strain
certification?

Define the reference hierarchy, the compressive/tensile fixtures, the
observable rows, the state-identity rule, and the tolerance policy for bulk,
QW, and wire. Resolve which comparisons are analytical, cross-code,
asymptotic, convergence, or merely benchmark evidence. The contract must
separate absolute energy-reference offsets from strain-induced shifts and must
name the expected-rejection cases for ambiguous HH/LH or incomplete spectra.

The answer must preserve the existing `compute_bp_scalar` and
`get_strain_table` single sources of truth and must not turn a convenient
sorted-eigenvalue comparison into a physical band identity claim.

## Starting evidence

- `validation/strain/test_strain_bandedge.py`
- `validation/strain/test_strain_qw.py`
- `tests/integration/verify_strain_rung5_bulk.py`
- `tests/integration/verify_strain_rung6_qw.py`
- `tests/integration/verify_strain_wire_quantitative.py`
- `src/physics/strain_solver.f90`

## Answer

The authoritative strain contract separates numerical certification from
physical validation. A result is **numerically certified** only when its
requested spectrum and metadata are complete, finite, reproducible, and pass
the applicable residual, Hermiticity, Kramers, state-identity, and
representation gates. It is **physically validated** only when that numerical
certificate also agrees with the applicable independent reference and/or
convergence evidence. Results without an independent physical oracle remain
**benchmark-only**; intentional failures are **expected-rejection** evidence.
No plot, log message, skipped run, or incomplete result row can promote a
claim to physical certification.

### Reference hierarchy and fixtures

1. The Bir–Pikus scalar contract and published material/elastic constants are
   the formula reference. `compute_bp_scalar` and `get_strain_table` remain
   the only implementation sources of the scalar shifts and insertion
   topology; verifiers must call or independently reproduce the reference
   algebra without creating a second Hamiltonian source of truth.
2. Homogeneous bulk is the primary cross-code route. It requires matched
   strained and unstrained k=0 runs for both InAs on GaAs (compressive) and
   GaAs on InP (tensile), compared against the analytical [001] Bir–Pikus
   eigenvalues and kdotpy. The rows cover CB, HH, the LH/SO-mixed branches,
   SO response where resolved, the HH/LH splitting, Kramers degeneracy, and
   the additive strained-minus-unstrained relation.
3. QW certification starts with the InAs/GaAs compressive fixture and a
   matched unstrained run, plus a zero-mismatch/flat control. The physical
   comparisons are analytical band-edge shifts, confined CB/VB subband
   response, HH/LH ordering or splitting where the target is identifiable,
   and convergence toward the homogeneous limit. A tensile QW row is not a
   required certificate until an independent reference exists; an analytical
   homogeneous-layer control may be used instead.
4. Wire certification uses the InAs/GaAs wide-core case as an asymptotic test
   of the existing Navier–Cauchy field and Bir–Pikus response, followed by a
   finite-core profile row. Interior strain statistics, PDE residuals,
   band-edge shifts, HH/LH splitting, gap shift, and grid/domain refinement
   are evidence rows. A finite-core result without an external reference is
   benchmark-only even if its signs look physically plausible.

Absolute strained energies are recorded for provenance, but strain-induced
shifts from matched unstrained fixtures are the primary comparison quantity.
A common energy-reference offset is reported separately and never counted as
a strain error.

### State identity and tolerance policy

Bulk identities use the analytical Kramers subspaces: HH and CB doublets plus
the LH/SO-mixed branches. QW and wire targets are identified by subspace
overlap and invariant basis-manifold character, then tracked across matched
strain state, grid refinement, and backend runs. A sorted eigenvalue position
is not a physical identity. A crossing, unresolved HH/LH or mixed-character
cluster, broken Kramers pair, insufficient cardinality, or incomplete
complement is rejected rather than assigned an arbitrary label.

Every observable row declares its own absolute and/or relative tolerance,
reference, units, fixture, and convergence status. The initial gates are
meV-level analytical/cross-code agreement for bulk, explicit convergence plus
reference deviation for QW, and refined asymptotic uncertainty for wire. The
existing 15% wire check is diagnostic/benchmark evidence only until grid and
domain refinement justify a tighter fixture-specific bound; no universal
wire percentage is accepted. Numerical exactness gates use the solver and
matrix tolerances appropriate to the representation rather than a physical
percentage.

The following are hard expected rejections: missing or skipped result rows,
non-finite values, incomplete spectra, missing matched unstrained fixtures,
ambiguous or positional-only state identity, unresolved degeneracy, failed
Kramers/Hermiticity/additivity gates, and a claimed physical comparison with
no named reference. A missing external oracle downgrades a complete numerical
result to benchmark-only; it does not silently fail open or become physically
validated.
