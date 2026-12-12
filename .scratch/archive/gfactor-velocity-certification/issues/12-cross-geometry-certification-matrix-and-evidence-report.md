# 12 — Cross-Geometry Certification Matrix and Evidence Report

Status: resolved
Claimed: 2026-08-18 (sonnet session)
Closed: 2026-08-19

**What to build:** A reproducible certification matrix runs the accepted bulk,
QW, and wire routes, separates numerical certification from physical
validation, and emits machine-readable evidence that lectures and future
consumers can cite.

- [x] CTest covers operator invariants, Kramers/identity behavior, Löwdin completeness/covariance, backend parity, and intentional rejection cases.
- [x] Verification covers bulk Roth rows, valid strained-VB evidence, QW CB/VB rows, and wire standard-star rows with explicit coverage annotations.
- [x] Convergence evidence covers all three g-components and stable target identity across QW and equal-width wire grid changes; the wire physical-width ladder remains separate benchmark evidence, and its 200 Å endpoint is under-resolved rather than a bulk-limit claim.
- [x] Every row is labelled `certified`, `benchmark-only`, or `expected-rejection` and records configuration, confinement, target, k-point, backend, representation, adapter, units, residuals, completeness, g-components, reference, tolerance, and status.
- [x] Failure reports identify the failed gate, intermediate-state coverage, configured threshold, and the geometry/target/operator context.
- [x] The full matrix runs with the repository's OpenMP/MKL oversubscription safeguards and preserves existing standard-star evidence where it remains valid.

## Review evidence (2026-08-18)

- The matrix emits 24 rows: 7 numerical certifications, 2 expected
  rejections, and 15 benchmark-only rows (including resolved QW convergence,
  the homogeneous-QW bulk-limit sweep, the wire width ladder, and a
  fixed-width 140 Å resolution sweep).
- The direct finite-field `r×v` cross-check is retained only for wire GaAs
  `g_z`, where the independent result is within 2.40% of the certified route.
  The QW direct-field check was removed after demonstrating that a finite-
  difference `-i[z,H]` is not the canonical `dH/dkz` operator.
- The QW physical anchor uses a resolved 161-point 20 nm GaAs/AlGaAs row:
  `g_x = g_y = -0.2041`, `g_z = -0.2404`. It passes the Snelling-1991
  in-plane comparison and the Yugova-2006 growth-axis fit evaluated at the
  computed `E_opt = 1.540933 eV`; residuals are 0.236 (x/y) and 0.132 (z).
  The 41- and 81-point rows remain benchmark-only convergence evidence.
- A homogeneous GaAs QW with increasing width approaches the certified bulk
  row: the 161-point, 800 Å-domain result is `(-0.3042,-0.3042,-0.3084)`
  versus bulk `-0.3150` on all axes. This is an internal analytical-limit
  check, not an external material oracle.
- The wire width ladder contains 20, 30, and 55 Å resolved-spacing cases and
  a 200 Å case on an 11×11 grid with 20 Å spacing. The latter is a trend
  point, not a near-bulk claim. A resolved 21×21, 105 Å complete-spectrum
  attempt exceeded the 300 s runtime budget on both DENSE and FEAST, so the
  matrix does not claim a bulk limit for wires.
- The fixed-width 140 Å sweep completes full-spectrum FEAST solves from
  11×11 through 17×17. Its successive g-component changes decrease, which
  confirms a useful resolution trend, but the finest row remains a
  benchmark-only result and is not treated as bulk GaAs.
- QW VB remains `benchmark-only` because no independent valence-subband
  physical oracle has been accepted.
- The Löwdin intermediate-state accumulation now uses an OpenMP reduction and
  records `parallel_threads` in the certificate. The default sequential-MKL
  build remains numerically deterministic; a threaded-MKL build can use the
  requested OpenMP width without nested outer parallelism.

## Answer

The reproducible matrix is complete and emits both the key/value report and
JSON evidence. The final run produced 24 rows: 7 certified, 2 expected
rejections, and 15 benchmark-only rows. Matrix cases default to one OpenMP
worker for deterministic CTest behavior; `GFAC_MATRIX_OMP_THREADS` opts a
single matrix run into a wider worker pool, while non-zero g-factor subprocess
returns are now reported as failures unless the certificate is an intentional
expected rejection.

The shared `8bandkp_common` target now carries OpenMP compile/link usage, and
the standard atomic directives in the wire workspace compile under gfortran.
For standalone threaded MKL with this gfortran build, use
`-DMKL_THREADING=gnu_thread` so MKL shares `libgomp`; `intel_thread` was
verified to load a second OpenMP runtime and fail the OMP=4 determinism check.
The threaded build passed the OMP=1/4 determinism test, including certificate
thread-width reporting.

The accepted wire evidence remains at `k_z=0`. The equal-width sweep proves a
stable target and improving three-component resolution trend, but it does not
claim a resolved bulk limit; finite-`k_z` validation remains future work.
