# 02: Ship the finite-kx optical certificate

**What to build:** A direct opticalProperties certificate for the canonical quantum well that produces a reproducible transition table and derived absorption evidence, compares the production result with the independent oracle and FEAST, and promotes only the bounded optical claim.

**Blocked by:** 01: Build the independent QW optics oracle

**Status:** resolved

- [x] Run the symmetric, unstrained, zero-field, non-self-consistent QW through the direct optical application with the agreed Vurgaftman material, geometry, fourth-order 201-point z grid, zero outer boundaries, and finite-kx sweep.
- [x] Select the two lowest conduction and two highest valence states independently at every kx, label Γ-HH-leading only at Γ, retain Kramers language only at Γ, and evaluate the current-k velocity operator for all four channels.
- [x] Produce exactly four six-column transition rows per sampled kx, with kx in Å^-1, one-based valence and conduction ordinals, ΔE in eV, and dimensionless f_TE and f_TM; reject missing, duplicate, extra, non-finite, or malformed rows.
- [x] Apply the exact raw-M formulas f_TE = (|M_x|² + |M_y|²) divided by (hbar2O2m0 times ΔE) and f_TM = |M_z|² divided by (hbar2O2m0 times ΔE), use ordinary dkx Simpson integration without 2πkx only for the new transition-table I_TE aggregate, and retain the established cylindrical 2πkx measure for derived QW absorption outputs.
- [x] Compare the DENSE-LAPACK result with ticket 01 at no more than 5 meV maximum transition-energy error and 5% aggregate TE-strength relative error with a dimensionless denominator floor of 1e-8; compare FEAST with DENSE at 1e-6 relative tolerance and 1e-12 absolute floor for the transition table and every enabled non-empty optical observable.
- [x] Pass the 51-versus-101 I_TE change within 1%, require the Γ TM-to-TE ratio to be at most 1e-8, require the complete-state Γ TRK residual to be at most 1e-6 relative, and require finite-k TM strengths to be finite and at least −1e-12; keep the selected four-channel result separate from a complete TRK claim.
- [x] Preserve and validate the derived absorption artifacts, independent-oracle provenance, warnings, expected rejections, and fail-closed evidence status; do not promote gain, ISBT, strain, field, self-consistency, or exciton claims.

## Answer

The canonical direct-run evidence and its complete dense/FEAST/oracle/rejection artifact snapshot are retained under `docs/lecture/evidence/qw-optical-certificate-artifacts/`, integrity-checked by `SHA256SUMS`, and summarized in `docs/lecture/evidence/qw-optical-certificate.json`. The recorded gates pass: maximum DENSE/oracle ΔE error `5.24e-9 eV`, aggregate TE error `2.44e-8`, DENSE/FEAST transition-table error `1.51e-7`, 51/101 `I_TE` change `1.10e-3`, Γ TM/TE `4.04e-30`, complete Γ TRK residual `1.32e-13`, and finite-k TM minimum `3.13e-15`. The certificate remains limited to the selected four-channel raw-M table and enabled TE/TM absorption outputs.
