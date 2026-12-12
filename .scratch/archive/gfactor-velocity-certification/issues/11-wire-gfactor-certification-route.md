# 11 — Wire G-Factor Certification Route

Status: resolved
Blocked by: 08
Claimed: 2026-08-17 (sonnet session)
Resolved: 2026-08-19

**Current state:** The wire g-factor cert seam consumes the shared velocity
adapters + certified Kramers target/Löwdin core (ticket 08) and produces a
verified report with full provenance. DENSE/FEAST parity is now covered on a
complete 5×5 GaAs fixture; a near-bulk physical benchmark remains open.

- Wire velocity adapters (`x`/`y` commutator CSR, `z` `g3` derivative)
  wired through `select_certified_wire_gfactor_target` /
  `compute_certified_lowdin_gfactor` with explicit `adapter=`
  provenance on the certificate.
- `main_gfactor.f90` wire branch migrated to the certified route; legacy
  `compute_pele_2d` positional fallback removed; FEAST requires explicit
  full-envelope window or applies auto-window (cfg-selected) so the
  shared core can identify the complement.
- New complete-spectrum fixture `wire_gaas_k0_complete.toml` (7×7 rectangle
  GaAs, DENSE+FULL) certifies the seam end-to-end. A separate dense/FEAST
  parity verifier now agrees on all three components to machine precision.
- InAs wire standard-star retained as `benchmark-only` (windowed FEAST),
  `verify_8band_rung7_gfactor.py` InSbW row unchanged.
- `verify_wire_gfactor_certification.py` integration verifier
  registered as ctest `verification_wire_gfactor_certification`
  (`verification` label, 1200s timeout) — green.
- Incomplete-window rejection covered by the same `solver_complete=false`
  guard used by QW/bulk; explicit
  `regression_wire_certified_consumers` row pin confirmed (see commit
  series).
- A direct finite-field `r×v` oracle for the complete 7×7 GaAs fixture
  agrees with the certified wire-axis result within 2.40% for `g_z` and
  reports the orbital and spin contributions separately. This is an
  independent implementation check, not a literature value.
- A width ladder now includes resolved 20, 30, and 55 Å wires plus a 200 Å
  exploratory case. The 200 Å case uses an 11×11 grid with 20 Å spacing, so
  it is deliberately labelled width-ladder-only rather than near-bulk
  evidence. A resolved 105 Å 21×21 full-spectrum attempt exceeded 300 s in
  both DENSE and FEAST on the current build, exposing the present scalability
  limit of the complete-complement certification route.
- The Lowdin intermediate-state accumulation is OpenMP-safe and records
  `parallel_threads` in `gfactor_certificate.dat`; the deterministic
  1-thread/4-thread verifier passes. The default sequential-MKL build remains
  intentionally conservative, while standalone threaded-MKL builds can use
  the requested core count.
- A fixed-width 140 Å FEAST sweep is now reproducible at 11×11, 13×13,
  15×15, and 17×17 (`FDorder=2`), with full-spectrum certification at every
  mesh. The target identity, square-wire isotropy, and refinement trend are
  stable, but the sequence is retained as resolution evidence rather than a
  bulk-limit claim: the finest row is `(g_x,g_y,g_z)=(0.1619,0.1619,7.1777)`.
- A trial `FDorder=8` wide-wire setup was rejected by the existing velocity
  invariant (`x` Hermiticity residual `0.275 > 1e-12`), so the wide sweep does
  not silently treat unsupported high-order wire stencils as physical
  evidence.

**First derived g-factor for 7×7 GaAs wire at Γ:**
`gx = gy = 1.61543`, `gz = 5.46179`, TR residual 9.1e-15.

**Known wire-specific selector invariants** (see memory
`project_wire_gfactor_certification_route.md`):
- `GF_WIRE_PARTNER_OVERLAP_FLOOR = 0.1_dp` (squared overlap, a conservative
  floor below the 8-band Haar `1/8 = 0.125` random expectation — the FD mesh at Γ spreads the
  partner across the `(nx*ny)`-fold near-degenerate manifold).
- Always-on orthogonalization fallback for the Kramers pair
  (`g_target%state_indices` allowed equal when `pair_vectors` is
  allocated).
- CB-leading strict floor (`cb_weight >= 0.5_dp`) — char_tol (`1e-12`)
  sweep lands on heavily-mixed VB states due to FD Breit-Pauli mixing.

**Caveat for downstream consumers:** This ticket certifies `k_z = 0` only.
Extending to a finite `k_z` propagation sweep needs the bulk g-factor
dispersion as the benchmark to validate the selector on wire k-points
(FD coupling creates energy spacing that maps onto a smooth dispersion
curve, so the selector's always-fallback invariants should hold but were
not exercised here).

## Implementation scope

Mirror the bulk/QW routes just landed in `feat/bdg-u13-bloch-pfaffian`:

1. **Wire velocity adapter wiring in `gfactor_certification`**: extend the
   shared core (or add a wire-specific helper) so that the x/y axes are
   applied via the CSR commutator adapter (`build_velocity_matrices_2d` in
   `hamiltonian_wire.f90`) and the z axis via the `g3` derivative adapter.
   The adapter metadata must be persisted on the result.
2. **Production route migration in `main_gfactor.f90`**: replace the legacy
   wire branch (lines 100-263) with a path that selects the certified
   Kramers target via `select_certified_gfactor_target`, calls
   `compute_certified_lowdin_gfactor` with the wire velocity triple, and
   writes `output/gfactor_certificate.dat`. Drop legacy
   `gfactorCalculation_wire` calls.
3. **Complete-spectrum wire fixture**: a small GaAs wire (or reuse existing
   `wire_gaas_hexagon_k0.toml`) at the time-reversal-invariant `k_z = 0`
   point that exposes dense-over-CSR and FEAST parity for all three
   components with target metadata.
4. **Standard-star labels**: re-evaluate the existing InAs and InSb wire
   standard-star cases (`test_wire_insb_gfactor.sh`,
   `verify_8band_rung7_gfactor.py`) as either `certified` (if complete
   spectrum is available) or `benchmark-only` (if windowing is required),
   per their completeness evidence.
5. **Wire verifier + ctest**: `verify_wire_gfactor_certification.py` with
   coverage annotations; registered ctest entry alongside the existing
   `verification_qw_gfactor_dense_feast` and
   `verification_bulk_gfactor_certification`.
6. **Incomplete-spectrum rejection**: a diagnostic-specific rejection path
   (mirror QW's incomplete-window rejection) that proves legacy
   largest-gap and positional fallback no longer reach the response.

TDD red → green per step, building on the certified seam landed in 07/08.

**What to build:** The wire g-factor route certifies the 2D-confined x/y
commutator operators and free propagation-direction z derivative, producing
all-axis results without legacy fallback selection.

- [x] Wire CB/VB targets at the time-reversal-invariant propagation point are selected by physical doublet identity and certified completeness.
- [x] x/y use the CSR commutator adapter and z uses the supported `g3` derivative, with explicit adapter metadata in the result.
- [x] A small complete-spectrum wire fixture demonstrates dense-over-CSR and FEAST parity for all three components and target metadata.
- [x] Existing InAs and InSb wire standard-star cases remain usable as benchmark or certified rows according to their completeness evidence.
- [x] Inexact energy windows, incomplete spectra, ambiguous identity, and unresolved degeneracy fail with context instead of using the largest-gap or positional fallback.
- [x] The direct wire-axis finite-field oracle and the physical-width ladder are recorded as separate evidence classes.

## Answer

- The complete 7x7 GaAs wire fixture certifies the CB-leading target with
  `g_x=g_y=1.61543`, `g_z=5.46179`, full 392-state complement, CSR
  commutators for x/y, and the `g3` derivative for z. The independent finite-
  field `r×v` oracle agrees within 2.40% on `g_z`.
- The same full-spectrum fixture now certifies the VB-leading target with
  `g_x=g_y=2.14493`, `g_z=2.56832`, CB/VB weights 0.00159/0.99841, and the
  same 390-state complement. The permanent verifier covers both targets.
- DENSE/FEAST parity passes on the complete 5x5 GaAs wire for all axes at
  machine precision. The InAs 12-state standard-star window remains
  benchmark-only and is now asserted as an expected incomplete-spectrum
  rejection; positional or largest-gap fallback is not restored.
- The route remains certified only at the time-reversal-invariant point
  `k_z=0`; finite-`k_z` dispersion validation remains future work.
