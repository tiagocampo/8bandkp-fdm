# Finite-chain sparse numerical engine implementation plan

> **For agentic workers:** Use subagent-driven-development with one Luna implementer, followed by one Luna reviewer. Preserve the recovered working tree.

**Goal:** Provide a tested sparse numerical primitive for the finite Majorana chain without altering the physical Hamiltonian or promoting an uncertified wire.
**Architecture:** A generic math module accepts the already-defined onsite and nearest-neighbour blocks. It builds the identical open-boundary block chain in CSR and delegates window solves to the existing FEAST factory. A Lorentzian tail bound quantifies the LDOS contribution omitted by a symmetric energy window. Application integration is a separate subsequent task.
**Tech Stack:** Fortran 2018, existing CSR/MKL FEAST interfaces, CMake, pFUnit.
**Spec:** `docs/recovery/2026-10-04-handoff.md`, latest verified phase and next work; `docs/recovery/2026-10-06-majorana-pilot.md`.

## Global constraints

- Preserve all Majorana physics thresholds, basis, units and original Hamiltonian routines.
- No changes to `src/core/defs.f90`, material parameters, FD, Poisson or SC.
- Only one Luna runs at a time. Check both quotas at phase boundaries; no new substantial work above 35% five-hour or 70% weekly in this phase.
- No stashes, broad historical rereads, pushes, or personal input.toml.
- This engine alone is not a physical Majorana certificate or proof of LDOS completeness.

## Review focus

- Boundary sites have no periodic hopping; a single site has onsite only.
- Complex hopping orientation matches its conjugate transpose on the reverse edge.
- Invalid/nonfinite blocks, sizes or tail-bound inputs fail explicitly.
- FEAST window results preserve the existing certified result/completeness contract.
- A truncated LDOS is a lower estimate; its omitted contribution must not be silently zero.

## Task 1: numerical primitive and focused parity tests

Files: new `src/math/finite_chain_sparse.f90`, new `tests/unit/test_finite_chain_sparse.pf`; source/test CMake registration.

Interfaces: `build_block_chain_csr(onsite, hopping, n_sites, matrix, err_stat)` consumes equal complex square blocks and produces a full Hermitian CSR matrix in site-major order. `lorentzian_omitted_tail_bound(eta, distance, missing_weight, bound, err_stat)` returns `missing_weight*eta/(pi*(distance**2+eta**2))` for eta>0, distance>0, missing_weight>=0. Existing FEAST/result certification interfaces are reused rather than duplicated.

- [x] RED: known analytical chain, complex hopping orientation, OBC/single-site, invalid inputs; omitted LDOS bound contains dense full-spectrum minus selected-window LDOS.
- [x] Implement CSR with O(n_sites*block_size**2) memory, without a full dense intermediate or duplicate physical formulas.
- [x] Verify independently assembled dense chain equals CSR; FEAST window eigenvalues match dense and satisfy native certification/residual gates.
- [x] Verify exact empty omitted weight gives zero bound and invalid/nonfinite inputs reject.
- [x] Build focused target and run its tests; record commands, failures and final results in the ledger.
- [x] Independent reviewer checks boundary orientation, window/completeness semantics and bounds; resolve blockers before application integration.

## Task 2: subsequent integration design

After Task 1 passes, specify how the unchanged physical builder supplies its small blocks, how finite-chain profiles/splitting/LDOS consume window results, and how omitted LDOS bounds enter the certificate. Do not integrate or alter physics interfaces until the selected-field invariant/global-gap and certificate completeness contracts are explicit.

## Task 2a: real-model sparse numerical probe before application integration

Files: new `tests/support/probe_controlled_wire_sparse.f90`, test registration/wrapper under `tests/integration/`, CMake support target. No edits to physics Hamiltonian builders or definitions.

The probe reads an existing staged controlled-wire input, builds its normal projection and pairing with the existing routines, and requests a TWO-site dense Hamiltonian from the unchanged builder. Its diagonal and upper hopping blocks supply `build_block_chain_csr`; assert both onsite blocks match before repetition. Accept explicit probe site count/pitch/window arguments, record them and the declared effective Zeeman convention. Never allocate a full dense chain for the larger probe.

- [x] Extend the window parity check to `nev=0` (all states in ENERGY window) using native FEAST and certification; do not assume a known eigenvalue count or alter the shared solver contract.
- [x] Registered short probe (e.g. 40 sites, 100 Å pitch, symmetric ±0.01 eV window): compare CSR with the full unchanged dense builder and compare FEAST window spectra/counts with dense. Assert numerical certification and PHS energy-pair closure; retain mode/window provenance.
- [x] For the small dense-reference case, evaluate the SAME full-Nambu/contact-averaged LDOS observable as the existing dense helper. Record selected-window lower estimates and omitted-weight upper bounds using trace completeness (trace per averaged site equals BdG block dimension). On the small probe, the dense full-spectrum LDOS must lie inside those intervals within explicitly stated numerical tolerances.
- [x] Bound metadata describes omitted spectral weight only; native eigenpair numerical errors are governed by existing certification tolerances. Reject invalid/unrepresentable bounds. Never label a lower LDOS estimate as a full-spectrum result.
- [x] Run ONE 400-site / 200 Å / mu=0 probe matching the previously timed-out dense pilot, with a symmetric window covering the ±0.0005 eV LDOS grid, native m0 growth and one BLAS thread. Use a 60-second hard stop, measure peak RSS, preserve input/executable hashes and outputs. Registered acceptance requires a completed successful run; a timeout must fail the test while preserving partial evidence. This large case is eigenpair-only and does not evaluate a complete LDOS grid. No seven-length/field sweeps in this numerical probe.
- [x] Report numerical-only status and explicit unverified selected-field invariant, global lattice gap, spacing convergence and Majorana end-mode criteria. No Stage 1 PASS certificate is emitted.
- [x] Independent scoped review checks unchanged-block reuse, variable-count ENERGY semantics, LDOS trace/probe normalization and dense containment. Record results in the ledger.

Task 2a is an acceptance harness for the new numerical primitive, not a replacement application interface. Subsequent application integration still requires the explicit physical/certificate contracts in Task 2 above. Quota cap remains unchanged; one active Luna and no new substantial phase after 35% five-hour usage.

## Task 2b: full-spectrum block-chain LDOS primitive

Ruling: use Schur-complement block resolvents for the LDOS of the same open chain, avoiding a larger FEAST window solely to approximate spectral completeness. This is a generic numerical primitive; the physical builder and application certificate remain unchanged.

Files: `src/math/finite_chain_sparse.f90`, its focused pFUnit test, and `src/math/linalg.f90` only if a missing LAPACK interface is needed. No new dependency or physics assumption.

Interface: `block_chain_ldos(onsite,hopping,n_sites,energies,eta,ldos,err_stat)`, with allocated diagonal orbital LDOS of shape `(block_size,n_sites,size(energies))`. The Hamiltonian has upper block T=hopping and lower T-dagger. For z=E+i*eta, the left cavity is `L_i=(zI-A-T†L_(i-1)T)^(-1)` and the right cavity is `R_i=(zI-A-TR_(i+1)T†)^(-1)`. The full diagonal resolvent includes both cavity self-energies; LDOS is `-Im(diagonal(G_ii))/pi`. Contact averaging belongs to callers. This includes the full spectrum, subject to floating-point solve quality, and does not certify Majoranas.

- [x] Focused test: nontrivial complex hopping/open boundaries, single site, multiple energies and narrow positive eta; compare every orbital/site value with independent full dense eigenvalue/eigenvector spectral sums. Invalid eta and non-Hermitian onsite blocks reject.
- [x] Implement using centralized zgetrf/zgetrs interfaces and O(n_sites*block_size**2) cavity workspace per energy, with no full-chain dense allocation. Execution remains serial.
- [x] Validate dimensions, finite inputs, positive eta, onsite Hermiticity and allocation/solver status. Check scaled inverse residuals; reject nonfinite or materially negative LDOS.
- [x] Record focused RED/GREEN and independent scoped Luna review. No repeat of the costly 400-site probe unless a new change affects its route.

After this primitive, application integration still needs certified near-zero window eigenpairs, selected-field lattice topology/global gap, pitch convergence, unchanged physical thresholds, and a measured complete-pipeline runtime/memory gate.

## Task 2c: physical-block full-spectrum LDOS integration probe

User authorized one further stage after the 35% conservative checkpoint. Quota is 37% five-hour / 6% weekly; this scoped extension uses one Luna at a time and starts no subsequent substantial task above 45% five-hour usage. No reset is authorized.

Reuse the existing test-only probe with an explicit optional `ldos` mode. Preserve its four-argument FEAST mode. In LDOS mode extract the same unchanged physical two-site blocks, call `block_chain_ldos` for 101 energies from -0.0005 to +0.0005 eV with eta=1e-6 eV, and sum/average full-Nambu orbital values over the exact historical contact regions. Skip FEAST entirely in this mode.

- [x] Small physical-chain parity against public `compute_finite_wire_ldos_from_eigensystem` using its full dense spectrum/eigenvectors, all 101 energies and three contacts; state numerical tolerance and rationale. Test before implementing the new route where practical. No pre-implementation RED run was captured.
- [x] Measure 400 sites at 200 Å using the eligible mu=0 fixture. No full-chain dense allocation for the large case. Report actual Bx, pitch, site count, eta, energy count, finite/nonnegative output and zero-energy contact values. Require successful exit and explicit LDOS success metadata.
- [x] Separate serial CTest wrapper/registration with per-process timeout and RSS/hash measurements. Fail closed on missing input/executable, malformed/absent success metadata or timeout. Retain existing FEAST acceptance test unchanged.
- [x] Build only the probe, run the new focused CTest and verify source diff. Record full numerical/performance evidence in a recovery note/ledger; independent scoped Luna review before acceptance.

This is test-harness integration of the numerical LDOS primitive only. The production application, near-zero window integration, topology/global gap and Majorana physical certificate remain pending. Numerical positivity or a center/end ratio is not a physical PASS.

## Task 3a: certified symmetric-window central-pair selection

The five-hour window has renewed; resume usage is 2% five-hour / 8% weekly.
Resume one Luna at a time, with a conservative 35% boundary for this new window.
Keep the same physical thresholds and do not consume a reset.

Add a generic numerical selector to the existing finite-chain math module,
consuming an existing native `eigensolver_result`. It returns negative/positive
central indices, maximum central absolute energy and isolation against the
next positive state, using the original denominator floor 1e-14 eV. No new
result framework. A complete certified FULL result or a complete certified
symmetric ENERGY window can establish these central indices from its returned
count; the full matrix dimension is not a partial-window eigenvalue index.

- [x] Require native numerical/completeness/provenance checks, finite quality
  metrics and arrays, consistent counts/shapes, sorted energies, even count
  of at least four, zero-containing symmetric ENERGY window (or full dimension
  for FULL), and particle-hole energy pairing within documented native
  numerical tolerance. Reject insufficient or malformed results explicitly.
- [x] Preserve the original near-zero and isolation formula. Exact zero pairs
  are valid spectral inputs; they do not establish unique Majorana profiles.
  Degenerate extra central states must not manufacture an isolation gap.
- [x] RED/GREEN focused tests include native dense-versus-FEAST window parity,
  dimensions differing from returned count, exact zeros/additional degeneracy,
  asymmetric/one-sided windows, missing/incomplete/uncertified data, nonfinite
  values/quality, wrong provenance, order/count and PHS violations.
- [x] Focused build/test and evidence recorded; independent scoped Luna review accepted.

Then integrate the selected pairs into the production finite-wire solver and
all spectral consumers, preserving default dense compatibility. Reuse the
unchanged physical two-site builder, the existing FEAST factory and full
recursive LDOS; never route partial eigenvectors to a full-spectrum LDOS sum.
Production integration is a subsequent task with its own explicit tests.

## Task 3b: production finite solver dispatch and complete LDOS

Scope: controlled-wire numerical solver/observable dispatch, with no change
to physical builders, formulas, core definitions, Zeeman convention or frozen
thresholds. Add `finite_solver = "DENSE" | "FEAST"` to the controlled table
(default DENSE for compatibility), with strict parser/preflight validation and
input-reference documentation. This is separate from the general `[solver]`.

- [x] Extract constant blocks through the unchanged two-site builder, use the
  existing CSR primitive and FEAST ENERGY factory. Adapt a symmetric zero
  window until native certified/completed results contain the required pairs.
  Only a documented empty window or insufficient valid count permits widening;
  numerical failure, wrong provenance or PHS rejection must fail explicitly.
  Bound widening by a valid whole-spectrum estimate and finite attempt count.
- [x] Route `solve_finite_wire_majorana` through the new selector for FEAST,
  preserving the same gamma construction/metrics. Returned FEAST arrays are
  N-by-M selected window eigenpairs, explicitly documented; dense outputs keep
  their existing full spectrum. Do not use N/2 as a selected-array index.
- [x] Update splitting and field-level sweeps together. Require the requested
  number of positive levels from every window and retain the exact splitting
  formula. Serial MKL per outer worker; initially bound FEAST outer workers to
  two to limit memory, recording worker counts without claiming a memory gate.
- [x] FEAST LDOS and artifact emission use the complete recursive resolvent
  with exactly the historical full-Nambu contact averages. Never sum a partial
  eigensystem as the full LDOS or allocate a full-chain dense matrix in FEAST.
- [x] New FEAST certificate route remains explicitly fail-closed at the physical
  Tier 2 gate until chosen-field lattice invariant/global-gap validation exists.
  Preserve dense default compatibility. Numerical parity is not a physical PASS.
- [x] Focused integration reference compares small-chain DENSE/FEAST energies,
  isolation, splitting, probability profiles, LDOS and field levels. Test parser
  default/valid/invalid controls and one-versus-two-worker sweep consistency.
  Build affected targets, run new focused checks and relevant existing controlled
  tests once. Then run one bounded 400-site production-route smoke with hashes,
  RSS/runtime and honest physical verdict. No broad unrelated test repetition.
- [x] Independent scoped Luna review accepted; root final verification and limitations recorded.

Task 3b verification details and production smoke results are recorded in
`docs/recovery/2026-10-07-finite-production.md`. The full controlled Majorana
suite passed after the insufficient-window fix. The later zero-field numerical
seed was covered by a focused DENSE/FEAST ten-level parity test and an exact
400-site timing probe. The final 400-site production route completed within the
60 s cap and emitted a correctly fail-closed certificate. Independent scoped
review is accepted. Root final targeted verification passed 11 tests in 36.809 s,
including the FEAST certificate metadata and pending physical-gate assertion.

### Task 3b root review ledger

- Accepted implementation corrections before final focused verification:
  native FEAST `info=1` plus its exact diagnostic is the only widening path for
  an empty window; valid too-small result counts widen before central-pair
  selection; requested positive level cardinality is `2*max(2,n_levels)`; and
  empty-window growth keeps `m0=32`, relying on native retry and successful
  workspace seeding. The shared two-site block extraction checks Hermiticity,
  PHS, and equal onsite blocks before both CSR and recursive LDOS use.
- No formula or physical threshold change. Separate lattice-certificate work
  remains required for FEAST Tier 2 acceptance.
- The initial full controlled-suite failure was addressed; full suite passed
  1/1 in 220.60 s. The pairing-scale zero-field search seed reduced the focused
  400-site positive-level sweep from 21.381 s over six windows to 6.731 s in one
  window, with dense parity covered at 40 sites.

Next physical task is the chosen-field lattice topology and global-gap witness;
it must remove the explicit pending gate only after tested evidence, then pitch
convergence and complete-pipeline resource/physical acceptance remain required.

### Task 3a independent review ledger

Task 3c1 checkpoint (2026-10-07): the generic numerical TRIM endpoint candidate
is implemented and independently accepted. It consumes A/T, validates canonical
PHS before projection, normalizes before endpoint arithmetic and returns a
candidate only; it is not yet integrated into the production physical gate.
Root new/legacy Pfaffian focused tests passed. Evidence and API limits are in
`docs/recovery/2026-10-07-lattice-trim-witness.md`. Task 3c2, the conservative
global-gap and eigenvalue-error bound, remains pending. FEAST Tier 2 stays closed.

**Result: accepted for the numerical selector; no blocking correctness findings.**
The selector gates on convergence, complete selection, native numerical certification,
converged quality status, zero backend error, recognized dense/FEAST provenance,
finite in-tolerance residual/normalization/orthogonality metrics, consistent
returned count and array shapes, and finite eigenvalues/eigenvectors. FULL results
must cover `[1,N]`; ENERGY results must have ENERGY provenance, a symmetric
zero-containing requested interval, a contiguous returned range, and every returned
energy inside that interval. The ENERGY path uses `M=nev_found` for central indices,
not `N=matrix_dimension`. Sorted energies and mirrored PHS energy closure are
checked before returning the central pair. The original `max(abs(Ecentral))` measure
and isolation ratio with the `1e-14 eV` denominator floor are preserved. The
`M=4` indexing remains in bounds, while `M=4` is the minimum accepted count.

Reviewed exact-zero behavior: when the central pair and next positive state are
zero, the selector returns zero central energy and zero isolation. Extra central
zero states therefore do not create an isolation gap. The sign tolerance only
admits roundoff-sized central sign excursions; it does not alter the reported
central energy. The selector makes no profile-uniqueness or physical-certificate
claim.

The focused dense-vs-FEAST selector parity test and invalid-result cases were
inspected. The registered focused test passed:
`ctest --test-dir build --output-on-failure -R '^test_finite_chain_sparse$'`
(1/1). No broad test suite or physics probe was run. One nonblocking coverage gap:
the tests exercise asymmetric bounds and rejection of incomplete/uncertified data,
but do not separately exercise a one-sided interval or each individual nonfinite
quality metric; the implementation has explicit checks for both interval signs and
all three quality metrics.
