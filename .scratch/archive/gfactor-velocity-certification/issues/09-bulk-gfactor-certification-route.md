# 09 — Bulk G-Factor Certification Route

Status: resolved
Blocked by: 08

**What to build:** The bulk g-factor executable route uses the shared operator
and certified Löwdin contracts, producing evidence-backed CB and valid VB
results at Gamma with all three signed components.

- [x] GaAs, InAsW, InSb, and GaSb bulk CB cases agree with the Roth reference within the accepted analytical tolerance on all axes.
- [x] Cubic isotropy is checked only for fixtures whose Hamiltonian and material symmetry justify it.
- [x] A strained GaAs VB case is certified, while the unresolved unstrained Gamma-point HH/LH target is rejected with the physical reason.
- [x] The route consumes certified full spectra and physical target metadata rather than positional prefixes.
- [x] Output and diagnostics expose operator provenance, target identity, complete-complement evidence, signed tensor components, and evidence status.

Implementation note: the shared core retains hard zero-spin rejection by
default. The bulk route explicitly permits a VB axis only when both the
projected spin and Löwdin response are symmetry-forced zero (the [001]
strained HH case); the certificate records those axes as `symmetry_zero_spin_axes`.

## Answer

The bulk branch of `gfactorCalculation` now builds the shared raw bulk
k-derivative operators, selects a certified physical Kramers target, and sends
the complete 8-state spectrum through the shared Löwdin core. It writes a
machine-readable `output/gfactor_certificate.dat` containing target identity,
context/material/reference, operator provenance and units, completeness,
tolerances/residuals, signed `g_x/g_y/g_z`, and evidence status. Rejected bulk
targets write the same report with `status=expected-rejection`; nonbulk runs
remove stale bulk reports.

Evidence:

- `verify_bulk_gfactor_certification.py` passes GaAs, InAsW, InSb, and GaSb CB
  Roth/isotropy rows, strained GaAs VB, and unstrained GaAs HH/LH rejection.
- Focused CTest passes the certification core, setup/velocity tests, expected
  rejection, and the new bulk verifier; the coverage matrix also passes.
- The final capped full suite completed 149/160 tests. The 11 failures are
  pre-existing wire topology/BdG FEAST and wire-strain/lecture acceptance
  cases (`105`, `107`–`113`, `117`, `119`, `140`); all bulk/QW g-factor tests,
  including the new certification test, passed.

The standards/spec review findings were addressed before resolution: the
symmetry-zero path is explicit opt-in and still hard-fails by default, the
response threshold uses an amplitude norm, rejection evidence is persisted,
the report verifier checks the contract fields, and coverage/reference
metadata is synchronized.
