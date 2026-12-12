# 13 — Bulk Strain Two-Sign Certificate

Status: resolved

**What to build:** A physically validated homogeneous bulk strain certificate
covering both mismatch signs, with matched energy shifts and independent
analytical and cross-code references published through the evidence contract.

**Blocked by:** 12 — Evidence Ledger and Fail-Closed Publication Gate

- [x] Certify matched InAs-on-GaAs compressive and GaAs-on-InP tensile
      fixtures at the Gamma point.
- [x] Compare CB, HH, LH/SO-mixed, and resolved SO responses against the
      analytical [001] Bir–Pikus reference and kdotpy.
- [x] Use strained-minus-unstrained shifts as the acceptance observable while
      retaining absolute spectra and common energy-reference offsets as
      provenance.
- [x] Verify Kramers degeneracy, mismatch sign, HH/LH ordering, finite
      complete spectra, and row-specific tolerances.
- [x] Persist both accepted rows and fail closed when either Fortran output,
      reference comparison, or required metadata is incomplete.

## Answer

Certified both Gamma-point bulk signs in
`validation/strain/test_strain_bandedge.py` and persisted the accepted rows
in `validation/strain/results/strain_bandedge.json`. The validator matches
each Fortran and kdotpy spectrum one-to-one against explicitly labelled
Bir–Pikus branches, compares matched strained-minus-unstrained shifts, and
records absolute spectra/common offsets as provenance. Exact finite-count,
Kramers, sign, ordering, and metadata gates fail closed.

Verification: `validation/kdotpy_env/bin/python validation/strain/test_strain_bandedge.py`.
