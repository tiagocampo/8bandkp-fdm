# 02: Publish the nominal combined U/S/P/C candidate

**What to build:** Establish the narrow end-to-end combined-certificate path through the production `bandStructure` application. Stage the selected QW fixture, run the matched unstrained/no-SP, strain-only, SP-only, and combined cases at the nominal controls, identify the required physical subspaces, recompute the hard electrostatic evidence, and emit one schema-versioned candidate payload through one verifier. The combined publication row must remain `expected_rejection` until every later control is present and passing.

**Blocked by:** 01: Synchronize the existing strain/SP publication truth.

**Status:** resolved

- [x] The four nominal cases use the same accepted structure and numerical policy except for their strain and SP switches.
- [x] Every nominal case records its finite-state/identity outcome; U/S pass and P/C retain measured rejection evidence.
- [x] SP-active cases explicitly fail the convergence, potential-change, charge-neutrality, Poisson-residual, Dirichlet-boundary, and raw-evidence gates when their artifacts are incomplete.
- [x] The payload records identity-tracked `C-P`, `C-S`, and `C-S-P+U` observables together with exact fixture, solver, executable, and provenance records.
- [x] Missing artifacts, partial spectra, non-finite data, ambiguous identity, missing Kramers partners, or positional-only matching produce an actionable rejection.
- [x] The existing evidence ledger consumes the candidate payload without creating a parallel schema or prematurely promoting the combined row.

## Answer

Resolved in the canonical payload at
`docs/lecture/evidence/combined-strain-sp-candidate.json`. The nominal U/S/P/C
outcomes are retained, with P/C rejected by measured missing SP/eigenpair
artifacts; the combined row remains `expected_rejection`.
