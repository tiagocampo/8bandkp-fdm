# 03: Implement the SC-local wire candidate contract

**What to build:** The user-approved SC-local wire eigensolver consumer contract that obtains a variable-cardinality certified ENERGY candidate set, classifies it deterministically by existing 8-band character weights, and preserves the fixed twelve-state SC storage and charge-density shape without changing generic consumers or physical equations.

**Blocked by:** None (can start immediately)

**Status:** resolved

- [x] The user explicitly granted approval in this conversation on 2026-08-30 for this SC/eigensolver consumer-contract change; implementation can proceed without another approval.
- [x] Preserve exactly twelve selected states per k for SC storage and charge density: eight highest-energy valence states and four lowest-energy conduction states. Use variable cardinality only in the SC-local broad certified ENERGY solve with a zero requested eigenpair count; leave the generic wire selector and all non-SC consumers rejecting inexact partial ENERGY results.
- [x] Use the [−1.75, 5.5] eV candidate window for the selected k_parallel sweep from 0 through 0.2 Å^-1. Bound every SC grid potential value to [−0.5, +0.5] eV as a bounded first certificate, not a general self-consistent range.
- [x] Preflight the 11², 21², and 31² grids at every k point and imposed potential, including bracketing uniform offsets −0.5, 0, and +0.5 eV; record the maximum returned count and establish checked-in subspace capacity as the upward-rounded one-and-a-quarter multiple with a minimum of 32.
- [x] Persist the validated production FEAST preflight evidence as `tests/regression/data/wire_sp_candidate_preflight_v2.json` with exact coverage and a versioned relevant-source manifest fingerprint; reject missing or stale records before canonical runtime work. The independent SciPy oracle keeps its separate `tests/regression/data/wire_sp_preflight_v2.json` record.
- [x] Fail contextually when a required manifold is missing, the solver saturates capacity, or a runtime SC profile leaves the potential bound; require preflight record and capacity regeneration before another certificate run and forbid silent runtime widening.
- [x] Classify candidates using conduction weight from bands 7–8 and valence weight from bands 1–6; require winning-manifold weight at least 0.5 and separation from the other manifold at least 0.1, rejecting ambiguous states.
- [x] Select four lowest-energy conduction-classified and eight highest-energy valence-classified states, store the selected twelve in ascending energy order, and never pad or truncate by returned position.
- [x] Resolve ties by energy, then descending winning-manifold weight, then stable returned ordinal. At exact or near degeneracy, compare the selected invariant subspace or projector and aggregate charge rather than individual vector identity; retain Kramers-pair language only at Γ.
- [x] Leave generic eigensolver certification, the Hamiltonian, Poisson behavior, and self-consistent convergence equations unchanged.

## Evidence

The production FEAST preflight completed all `3 × 41 × 3 = 369` logical cases using fixed bootstrap `m0=256`, with 33 persisted k-chunk fragments. Maximum returned count was `150`; checked-in capacity is `188 = ceil(1.25 × 150)`. The single full command took `3172.549 s` in the aggregator (`52:52.94` shell wall time), and the record validator passed exact window, grid, k, offset, coverage, fragment, and provenance-hash checks. The short FEAST gate passed 9/9 cases in `41.925 s` with maximum `141` and capacity `177`. Pure contract tests passed 3/3. Production record: `tests/regression/data/wire_sp_candidate_preflight_v2.json`; fragments: `tests/regression/data/wire_sp_candidate_preflight_v2.fragments/`; implementation commit: `a728a7f`.

## Answer

The canonical SC launch seam now revalidates that checked-in FEAST record before
staging `input.toml`: schema, exact `11²/21²/31² × 41 × {-0.5,0,+0.5}`
coverage, approved windows and k bound, a versioned relevant-source manifest
fingerprint, all fragment content/full hashes, the `ceil(1.25 × max)` capacity
formula, and unsaturated cases. It requires the recorded capacity `188` and
rejects a missing/stale record or any `[solver].m0` mismatch before invoking
`bandStructure`; the canonical fixture is therefore `m0=188`, while bootstrap
`m0=256` remains generator-only. The canonical CLI route is:

```text
python3 tests/integration/sc_wire_candidate_preflight.py --canonical-launch \
  --record tests/regression/data/wire_sp_candidate_preflight_v2.json \
  --config tests/regression/configs/sc_wire_gaas_certificate.toml \
  --driver build/tests/sc_wire_candidate_preflight \
  --bandstructure build/src/bandStructure --stage-dir <isolated-run-dir>
```

Wire SC k fallback uses only the exact zero sentinel and validates explicit
bounds strictly. FEAST SC rejects any retry that returns `m0_used` different
from its certified capacity; DENSE remains exempt. Resume fragments are
atomically published with content digests and validated against the completed
record before reuse.

Follow-up verification changed no physical preflight rows and did not rerun the
long FEAST/SC simulation: the refreshed record and 33 fragment headers carry
the current source-manifest fingerprint and content digests; the short launcher,
timeout, contract suite, build, and record-validator checks pass. The
fingerprint manifest now covers the complete driver/setup/wire Fortran import
closure (including geometry, confinement, finite differences, parameters,
utilities, linear algebra, strain, and magnetic-field modules); a focused test
walks that closure so an omitted dependency fails mechanically. The migration
verified byte-identical CSV data sections in all 33 fragments, and malformed
record mappings now produce contextual validation errors.
