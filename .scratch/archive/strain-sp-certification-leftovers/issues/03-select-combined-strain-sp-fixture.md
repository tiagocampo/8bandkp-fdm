# Select the first combined strain+SP certificate

Type: grilling
Status: resolved
Parent: ../map.md
Blocked by:

## Question

Which existing QW material structure should become the first combined
strain+SP fixture, and what exact acceptance contract proves the combined
result rather than composing separate strain-only and SP-only certificates?

Prefer the smallest existing checked-in QW fixture that reuses the accepted
SP baseline and an already certified strain reference. Fix its material and
doping profile, strain reference, Fermi policy, grid and k-parallel controls,
physical state-identity rule, electrostatic invariants, strain observables,
matched combined-vs-control comparisons, convergence/refinement gates, and
published provenance payload. Keep optical-property certification outside the
contract.

## Answer

Select a new combined fixture anchored to the already accepted 10 nm
compressive InAs/GaAs QW strain structure: GaAs barriers over `z = -200..200`
Angstrom, an InAs well over `z = -50..50` Angstrom, GaAs strain reference,
`FDorder = 2`, and a nominal `fd_step = 201`. Do not substitute the checked-in
20 Angstrom InAs/GaAs regression configuration: it does not match the accepted
strain certificate. Import the accepted SP policy rather than the GaAs/AlAs
material profile: well-only `ND = 5e18 cm^-3`, `NA = 0`, 300 K,
charge-neutrality Fermi mode, 41 k-parallel points through `0.2 Angstrom^-1`,
zero Dirichlet boundaries, `tolerance = 1e-8`, `mixing_alpha = 0.3`, and
`diis_history = 7`.

The certificate proves a coupled run, not composition of separate certificates.
Use four otherwise matched runs: unstrained/no-SP `U`, strain-only `S`, SP-only
`P`, and combined `C`. Publish identity-tracked `C-P` (strain with SP active),
`C-S` (SP with strain active), and the nonlinear interaction closure
`C-S-P+U`. The closure need not vanish; it must be finite, converged, preserve
physical state identity, and remain stable under refinement.

Every run requests the complete 18-state strain window (12 VB/SO and 6 CB)
and identifies Kramers pairs from normalized basis weights: HH-leading VB edge,
CB-leading CB edge, and the LH/SO-mixed target. Missing or non-finite states,
identity drift, unresolved clusters, absent Kramers partners, or
sorted-position-only matching reject the certificate.

The hard gates reuse the accepted contracts:

- SP-active `P` and `C` require the converged flag, `delta_phi < 1e-8`, charge
  neutrality error below 1%, relative independently recomputed Poisson residual
  below `1e-4`, exact zero Dirichlet boundaries, and complete finite raw
  potential, charge, dielectric, doping, and eigenpair evidence.
- All matched runs require stable target identities and Kramers splitting no
  greater than `1e-6 meV`.
- `S-U` retains the accepted Bir-Pikus limits: CB shift deviation no greater
  than 10% and HH shift error no greater than `5 meV`.
- Identity-tracked combined interaction observables require last-refinement
  changes no greater than `2 meV`. Every rung must independently pass its
  physical gates; non-monotonic Fermi, charge, and potential values are
  recorded as uncertainty rather than rejected for non-monotonicity alone.
- A GaAs/GaAs zero-mismatch control requires the combined result to reduce to
  the SP-only result within numerical precision. A zero-doping InAs/GaAs run
  is diagnostic only because intrinsic carriers at 300 K can produce a
  legitimate potential without dopants.

Avoid a spatial-by-k-parallel Cartesian sweep. Around the nominal `201/41`
case, use combined spatial controls at `fd_step = 101, 201` and combined
k-parallel controls at `21, 41, 81` on the reduced `fd_step = 101` fixture.
Reuse the existing strain-only `101/201/401` and SP-only refinement evidence.
Add a combined `fd_step = 401` run only if the `101 -> 201` interaction change
exceeds the stated uncertainty.

Use DENSE-LAPACK for the combined certificate and inherit the accepted
strain dense/FEAST parity evidence. On the reduced `101/41` fixture, require an
alternate-mixing control with `mixing_alpha = 0.2` and `diis_history = 5`.
For fixed-Fermi repeatability, copy the converged primary combined-run Fermi
level at full published precision into two independent runs; both must recover
the configured value exactly and reproduce their profiles and tracked
observables.

Publish one dedicated checked-in combined payload through one verifier. It
owns the exact configuration and solver provenance, `U/S/P/C` measurements,
per-gate results, raw arrays needed to recompute electrostatic evidence,
character-tracked eigenpair summaries, refinement uncertainty, interaction
closure, verifier pointer, and schema version. Reference that artifact from
the existing strain/SP evidence matrix and downstream handoff; do not add a
parallel publication framework. Combined backend duplication, velocity
operators, and all optical-property claims remain outside this certificate.
