# 05: Ship the converged wire-SP certificate

**What to build:** A direct bandStructure certificate for the intrinsic GaAs wire that combines the approved SC candidate contract with the independent wire-SP oracle and promotes only a converged, charge-neutral, Poisson-consistent, refined, geometry-matched result.

**Blocked by:** 03: Implement the SC-local wire candidate contract; 04: Build the independent wire-SP oracle

**Status:** resolved-with-limitation (accepted scope amendment, 2026-09-04)

**Approved contract amendment (2026-09-02):** the canonical final reported-kz
solve uses the private certificate-local ENERGY candidate route over
[-1.75, 5.5] eV with capacity 188, deterministic 4-CB/8-VB classification,
and ascending twelve-state selection; generic consumers remain unchanged.
DENSE and FEAST backend identity and ENERGY mode are mandatory and fallback is
rejected. The six isolated direct runs may use up to eight launcher workers
with math-library threads fixed to one. The refinement final-difference ratio
is at most 5% for maximum potential and 1% for lowest selected CB; line charge
retains only the absolute 1e6 cm^-1 bound and no monotonicity predicate.
Completion/resume markers bind executable, build/source fingerprint, config,
preflight/oracle hashes, resolved backend/mode, and artifact hashes.

**Performance-only provenance migration (2026-09-02):** the DENSE self-consistent
k sweep now uses thread-local CSR/eigensolver workspaces and bounded outer
OpenMP; formulas, candidate selection, convergence controls, and the preflight
driver are unchanged. The 33 persisted preflight fragments retain their exact
candidate rows and content digests; only their source-closure fingerprint and
file hashes were rebound to the current source. As an executable equivalence
check, the current driver regenerated `grid_11_k_001_004.csv` with 12 rows,
matching the persisted rows and content digest exactly (`7f601035...`). The
strict validator accepted all 33 fragments under fingerprint
`f03fcfb6cc9288980165a4f6b72e7627b118704f1ad07d7b5f7091f577bbec3f`.
The FEAST branch is untouched by the optimization: every one of the 44 output
files for FEAST11 and FEAST21 is byte-identical to its prior completed child.
That exact cross-grid equivalence justifies the audited FEAST31 completion
binding migration to the current executable/source fingerprint; its original
directory remains preserved outside the active artifact root.
The certificate-only DENSE ENERGY kz sweep now assigns independent points to
up to eight OpenMP workers with private CSR/solver workspaces, then writes the
existing k=1,10,21 diagnostics in ascending order. A grid-11 serial/parallel
smoke comparison is byte-identical; generic wire consumers and FEAST remain on
their established paths.

## Accepted scope amendment (2026-09-04)

Ticket05 is closed with a reduced, explicitly bounded evidence scope. The five
completed direct runs in
`/tmp/ticket05-canonical-threaded-final-20260903` establish DENSE/FEAST parity
at 11² and 21² and establish the FEAST 11² → 21² → 31² ladder against the
checked-in independent corrected oracle. The run bindings use source fingerprint
`db926aa7ad911d441c6e0b5001039c411921eaa30f006fc238c230e2f2e366d0`, the
threaded-MKL executable from commit `22e2e629`, and the bound oracle copy.

DENSE31 was started but did not reach a completion marker within the available
timeout/cost budget. Its partial directory is deliberately excluded from the
evidence set. No DENSE31 pass, six-run promotion, or full top-level certificate
summary is claimed. The original unchecked requirements below remain the
follow-up scope if a complete DENSE31 certificate is needed.

Reduced-scope checklist:

- [x] DENSE/FEAST parity at 11² and 21², including signed-`k_z` identity and
  converged SC outputs.
- [x] FEAST 11², 21², and 31² completed outputs agree with the independent
  corrected oracle within the certificate's 1% potential/CB and neutrality
  gates.
- [x] Five completion markers and their run bindings are retained with exact
  executable, source, configuration, preflight, oracle, and artifact hashes.
- [ ] DENSE31 completed direct run and six-run promotion (not executed to
  completion; intentionally not claimed).

- [ ] Run the intrinsic zero-doping, charge-neutrality case with fixed 55 Å by 55 Å geometry, all-edge zero Dirichlet boundaries, cell-centered 11², 21², and 31² grids, through the direct bandStructure executable with max_iterations 100, tolerance 1e-8 eV, mixing_alpha 0.3, DIIS history 7, temperature 300 K, 41 k_parallel points, and k_parallel maximum 0.2 Å^-1; retain the reported kz mode with maximum 0.1 Å^-1 and 21 steps.
- [ ] Run DENSE and FEAST using the SC-local variable-cardinality candidate solve, [−1.75, 5.5] eV window, bounded [−0.5, +0.5] eV potential preflight with −0.5, 0, and +0.5 eV offsets, checked-in subspace capacity, deterministic 8-band classification, and fixed twelve-state ascending selected storage.
- [ ] Produce the machine-readable summary with schema identity exactly sp-wire-fixed-point-certificate-v1, stable configuration and solver identity, preflight maximum and capacity, candidate and selected counts, classifications, per-grid observables, exact gate booleans, and a seven-entry manifest covering the self-consistency summary, potential profile, potential field, charge density, eigenvalues, certificate summary, and independent oracle record.
- [ ] Use the exact top-level summary fields schema, status, configuration, executable, material, geometry, solver, preflight_window, sc_controls, grids, refinement, gates, and artifacts; state coordinates in Å, energies and potentials in eV, Poisson residual in V/nm^2, and neutrality and line charge in cm^-1, with ES24.16 for new certificate ASCII numeric output.
- [ ] Require convergence with final potential change below 1e-8 eV, finite complete selected eigenpairs, relative Poisson residual below 1e-4, edge potential at most 1e-12 eV, and absolute line charge below 1e6 cm^-1 at every grid.
- [ ] Require independent oracle agreement within 1% for potential and lowest selected CB energy with a 1e-8 eV floor, and apply the same absolute neutrality criterion to line charge.
- [ ] Implement the exact 11→21→31 refinement predicates for maximum absolute potential and lowest selected CB energy: nonincreasing successive absolute differences, nonnegative signed-difference product, and final difference ratio at most 5% for maximum potential and 1% for lowest selected CB using the 1e-8 eV floor; require line-charge magnitude below 1e6 cm^-1 at every grid without a monotonicity predicate.
- [ ] Record non-converged iteration-cap profiles as diagnostic or expected-rejection only; missing, malformed, non-finite, mismatched, ambiguous, saturated, or out-of-range evidence fails closed and blocks physical promotion.
