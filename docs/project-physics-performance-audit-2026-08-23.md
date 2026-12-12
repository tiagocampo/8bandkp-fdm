# Physics and performance audit — 2026-08-23

> **Authority note (2026-08-24):** This is a historical synthesis snapshot
> retained for evidence and rationale. Current planning status is owned by
> `docs/plans/BACKLOG.md`, `docs/plans/REVIEW.md`, and the focused active
> trackers under `.scratch/`; do not infer closure from this audit alone.

## Executive conclusion

The project has a strong 8-band Hamiltonian foundation, a credible certified
diagonalization contract, broad structural testing, and unusually disciplined
single sources of truth. The next gains do not come from adding physics knobs
or another abstraction layer. They come from closing four scientific evidence
gaps and removing repeated representation/allocation work from the existing
hot paths.

The highest scientific risks in this snapshot are:

1. U13 is structurally implemented but is not yet a certified Bloch/Pfaffian
   invariant or a Brillouin-zone-minimum gap.
2. Wire strain axis/tensor implementation is complete, and the separate De
   Caro–Tapfer periodic-strip certificate is physically validated. The finite
   InAs/GaAs core-shell route remains `expected_rejection` and is not promoted
   by the periodic result.
3. Löwdin complement completeness is partly a caller attestation rather than a
   machine-derived solver fact.
4. The BdG spectral verifier can pass without checking LDOS, while the QW SP
   handoff is closed from the committed `sc-convergence.json` payload and
   downstream optical claims remain unvalidated.

The highest performance opportunities are:

1. retain and update the QW CSR structure across k-points;
2. route QW FEAST optics through the CSR builder instead of converting a dense
   Hamiltonian at every k-point;
3. eliminate allocatable CSR block copies in wire assembly;
4. consolidate dense-to-CSR conversion policy; and
5. reuse optical scratch and velocity matrix elements across observables.

No basis ordering, material parameters, k.p/Bir–Pikus/Zeeman tables, or FD
stencil coefficients should change as part of these improvements.

## Scope and evidence standard

This audit reconciled current source and tests with all named scratch trackers,
the BdG brainstorm and parent plans, BACKLOG/REVIEW, every active/archive file
under `docs/superpowers/{plans,specs}`, and the 2026-08-22 codebase-review
dossier. Checkboxes and historical prose were not accepted as proof; status was
cross-checked against current call sites, tests, generated evidence, commits,
and fresh builds.

The report uses four evidence states:

- **Implemented:** a production path exists.
- **Tested:** automated evidence exercises the path.
- **Numerically certified:** identity, cardinality, residual, normalization,
  orthogonality, representation, convergence, or fail-closed gates pass.
- **Physically validated:** an analytical, cross-code, published-reference, or
  independently reproduced physical contract also passes.

A passing plot, golden output, or solver exit code is not physical validation.

## Current strengths to preserve

- The fixed band basis and band-major spatial layout are consistently documented
  in [`src/physics/AGENTS.md`](../src/physics/AGENTS.md).
- k.p topology/formulas, Bir–Pikus formulas/topology, and Zeeman multipliers
  remain centralized in their existing single sources of truth.
- The requested-band result provenance and certified selector logic in
  [`eigensolver.f90`](../src/math/eigensolver.f90) is a deep module: one
  interface governs bulk/QW/wire consumer quality gates.
- Dense/CSR matrix format remains independent from DENSE-LAPACK/FEAST backend,
  consistent with the glossary and ADRs.
- Current-k optical velocity construction is now present for bulk, QW, and wire;
  the old dossier's finite-k reuse finding is superseded by current source and
  unit evidence.
- Bulk strain has compressive and tensile analytical/kdotpy evidence; accepted
  QW strain controls have character, refinement, and reduced backend parity.
  The De Caro–Tapfer periodic strip is physically validated as a separate
  fixture; the finite InAs/GaAs core-shell remains `expected_rejection` and is
  not covered by that certificate.
- Gamma-point bulk/QW/wire g-factor routes share raw eV-Angstrom operator,
  Kramers-target, and Löwdin machinery.
- OpenMP sweeps cap MKL local threading, avoiding the documented nested-thread
  oversubscription failure mode.

## Physics status and recommendations

### P0 — make U13 a physical invariant, not only a k-stack calculation

The stack builder and S1×S2 seam exist and have structural tests. The live gap
reducer minimizes `E_positive(k)` over every supplied k-stack slice, but the
supplied interval and endpoints are not a physically certified full Brillouin
zone. Validation requires only an ordered interval; it does not define a
translation period, particle-hole-invariant endpoints, endpoint closure, or
twisted inter-cell coupling. The committed `nk4` fixture samples
`[0.0,0.5557]` Angstrom^-1, not `[-0.001,0.001]`; S1 consumes the stack while
S2 consumes only the first slice, and the minimizing k is not recorded in
evidence.

The corrected canonical probes return `z2=0` with an S1/S2 sign split at both
B=0 and B=5 T. This is evidence of an unresolved convention/physics problem,
not permission to weaken the gate or manufacture a non-flat fixture.

Required work is captured in
[`remaining-work.md`](../.scratch/bdg-u13-strict-invariant/remaining-work.md).
The Pfaffian implementation itself follows Wimmer's Parlett–Reid approach
([arXiv:1102.3440](https://arxiv.org/abs/1102.3440)); the missing proof is the
physical k-space construction and common witness convention.

### P0 — repair wire strain axes and total-traction boundary physics [CLOSED: PERIODIC STRIP CERTIFIED]

The strain PDE axis convention and 6-component tensor recovery have been repaired
in `src/physics/strain_pde.f90`, `src/physics/strain_types.f90`, and
`src/physics/strain_solver.f90` per archived plan `docs/superpowers/plans/archive/2026-08-23-wire-strain-physics-repair.md`:
- Physical coordinates: $x\text{--}y$ cross section with $z$ axial propagation.
- Unknown displacements: $u_x$ (comp=1) and $u_y$ (comp=2).
- Prescribed axial mismatch: $\varepsilon_{zz}^{\text{fixed}} = (a_{0,\text{ref}} - a_0)/a_0$.
- Complete 6-component strain tensor recovery: $\varepsilon_{xx} = \partial_x u_x$, $\varepsilon_{yy} = \partial_y u_y$, $\varepsilon_{zz} = \varepsilon_{zz}^{\text{fixed}}$, $\varepsilon_{xy} = \frac{1}{2}(\partial_y u_x + \partial_x u_y)$, $\varepsilon_{xz} = 0$, $\varepsilon_{yz} = 0$.
- Unit test coverage: `test_strain_result_six_components_allocation_and_free`, `test_compute_strain_wire_tensor_assignment`, and `test_wire_heterostructure_bir_pikus_shifts` in `tests/unit/test_strain_solver.pf`.

The selected De Caro–Tapfer periodic-strip fixture is physically validated in
`docs/lecture/evidence/de-caro-periodic-eigenstrain.json`. The finite
InAs/GaAs core-shell route remains `expected_rejection` because it has no
boundary-matched physical oracle; an independent core-shell oracle is an
optional follow-up and does not block this completed route. The combined
strain+SP route remains `expected_rejection` under the fail-closed policy. See
[`remaining-work.md`](../.scratch/archive/strain-sp-certification-leftovers/remaining-work.md)
for the focused closure record.

### P1 — derive Löwdin complement completeness from solver provenance

The shared g-factor core currently accepts a nonempty free-form certificate
string and can mark the complement complete even when a boolean complete-
spectrum flag is false. Replace that attestation with typed eigensolver facts:
matrix dimension, returned count, global index/window coverage, convergence,
residuals, normalization, and orthogonality. Derive complement completeness;
do not accept arbitrary prose as mathematical proof.

The scoped follow-up subsequently closed with the accepted wire route at
`kz=0`, symmetric finite-`kz` diagnostics, and expected rejection for
finite-`kz` g-factor requests. The archived literature survey correctly finds
no universal wire g-factor number; retained fixed-width rows are
`benchmark-only`, and any future physical promotion still needs a
geometry-matched oracle plus mesh/domain convergence. See
[`remaining-work.md`](../.scratch/archive/gfactor-certification-leftovers/remaining-work.md).

### P1 — repair BdG LDOS evidence before closing U9

The spectral writer emits `r, E, LDOS`; the verifier parses only the first two
columns. Its purported zero-bias check can therefore filter site index/energy,
obtain an empty list, and skip the assertion. A second verifier computes a
Nambu symmetry residual without requiring a bound.

Parse and require finite, nonempty LDOS; assert a non-vacuous MZM or explicit
no-MZM expectation; and enforce the symmetry tolerance. Only then reconcile U9
as complete. This is a low-effort, high-leverage evidence fix.

### P1 — QW SP publication and combined strain+SP route [CLOSED: FAIL-CLOSED VERDICT]

The QW SP implementation now has charge-neutrality, raw-potential, independently
recomputed Poisson, boundary, zero-doping, fixed-Fermi, mixing, and refinement
controls. The committed machine-readable `docs/lecture/evidence/sc-convergence.json`
payload closes the bounded charge-neutral handoff; downstream optical claims
remain unvalidated.

The bounded run and canonical combined payload now record a fail-closed
`expected_rejection`; do not infer combined correctness by composing two
separate certificates.

### P1/P2 — complete optical physics certification

Current-k velocity construction and endpoint-preserving Simpson grids are
implemented and unit-tested, but absorption, gain, spontaneous emission, ISBT,
spin resolution, excitonic correction, and integrated selection rules remain
only partly physically validated.

Add finite-k oscillator-strength/TRK controls, polarization/selection-rule
fixtures, k-grid and energy-grid convergence, and an independent bulk angular
integration test. Bulk optics currently uses a radial `kz` sample with a
`4*pi*k^2` weight; for the anisotropic 8-band Hamiltonian, certify the spherical
reduction or label it as an isotropic approximation and sample angles. Make an
even requested sample count either a validation error or an explicitly reported
effective odd count—never a silent semantic change.

## Performance and architecture deepening opportunities

All candidates are in-process. They deepen existing modules at existing seams;
they do not justify a new public interface or adapter. In codebase-design terms,
the goal is more leverage and locality while preserving the interface as the
test surface.

### A1 — persistent QW CSR structure and value-only updates — Landed / focused-checked

**Pre-remediation problem.** Before A1, the QW cached path called CSR addition
for derived blocks and rebuilt sorted CSR metadata because the application freed
its Hamiltonian after each solve.

**Before:** `k -> derived csr_add allocations -> COO scatter -> CSR sort/build -> solve -> free`
**After:** `first k -> sentinel structure/map`; then
`k -> update base/derived values -> csr_set_values_from_coo -> solve`.

**Landed behavior.** The current focused-checked path keeps the QW CSR alive
across the sweep, reuses existing value-update primitives, preserves the
non-Gamma sentinel sparsity invariant, and has a structure-reuse assertion. The
wire workspace provided the implementation seam.

### A2 — CSR-native QW FEAST optics — Landed / focused-checked

**Pre-remediation problem.** Before A2, QW optics built dense H, called
`solve_dense`, and FEAST converted the entire matrix to CSR at every k-point
using two dense scans, COO allocation, sorting, and disposal.

**Before:** `k -> dense QW H -> dense-to-CSR -> FEAST`
**After:** `method=FEAST -> QW CSR workspace -> solve_sparse`; while
`method=DENSE -> dense QW H -> solve_dense`.

**Landed behavior.** The current focused-checked route uses the matrix format
held by the application and the builder naturally provides; backend policy stays
inside the eigensolver. Identical certified eigenpairs and spectra were checked
at fixed benchmark conditions.

### A3 — copy-free wire block-table selection — Strong

**Problem.** Private wire helpers assign 12 allocatable `csr_matrix` values into
a local array before table-driven insertion. Intrinsic derived-type assignment
copies allocatable `values`, `colind`, and `rowptr` on every assembly.

**Before:** `workspace blocks -> 12 deep copies -> 52-entry table -> COO`
**After:** `workspace blocks -> copy-free tag selection -> same table -> COO`.

Keep the k.p table and generic descriptor logic unchanged. Remove only the
shallow copy-producing adapter. Verify Hamiltonian identity and measure assembly
time/allocation traffic separately from eigensolve time.

### A4 — one dense-to-CSR conversion policy — Worth exploring

`utils::dnscsr_z_mkl` is a pure-Fortran insertion-sort converter despite its
name; the eigensolver owns a second merge-sort converter. Consolidate callers on
the existing sparse-matrix conversion policy after proving identical zero rules,
CSR structure, and values. Keep Landau sweep ownership in the application per
ADR 0003.

### A5 — shared optical scratch and matrix elements — Worth exploring

Absorption, spontaneous emission, gain, and ISBT each allocate scratch and
repeat velocity SpMV/dot-product work for the same eigenvectors and operators.
Reuse one dimensioned scratch vector per k-point and compute direction-resolved
matrix elements once per transition, while preserving separate occupation and
prefactor physics. Do this after A1/A2 because Hamiltonian representation work
has higher expected leverage.

### Candidates not recommended now

- Do not split `simulation_setup` merely because it is large. The deletion test
  shows it concentrates initialization, builder dispatch, solver construction,
  certification, and cleanup; deleting it would spread complexity across four
  applications.
- Do not force QW and wire SC loops behind a speculative shared interface. Their
  storage and geometry contracts differ, and current evidence does not establish
  a second real adapter at a stable seam.
- Do not redesign OpenMP/MKL policy before a controlled benchmark matrix. The
  current sequential-MKL plus explicit local cap is coherent and tested.

## Ordered roadmap

| Rank | Work | Risk addressed | Expected leverage | Effort |
|---:|---|---|---|---|
| 1 | U13 physical BZ/endpoints, common S1/S2, BZ-minimum gap | P0 scientific | Very high | High |
| 2 | Wire strain axis + traction repair and De Caro–Tapfer periodic-strip reference fixture (closed; finite core-shell remains expected-rejection) | P0 scientific | High | High |
| 3 | Persistent QW CSR + CSR-native FEAST optics | P1 performance | Very high | Medium |
| 4 | Machine-derived Löwdin completeness + finite-k wire route | P1 scientific | High | Medium |
| 5 | BdG LDOS verifier and registered non-vacuous evidence | P1 evidence | High | Low |
| 6 | QW SP publication + combined strain/SP fixture (closed; combined route expected-rejection) | P1 scientific | Medium-high | Medium |
| 7 | Copy-free wire assembly + one CSR conversion policy | P1/P2 performance | High | Low-medium |
| 8 | Full optical certification and shared accumulation work | P1/P2 mixed | High | Medium-high |

Performance changes should always be benchmarked after correctness gates on the
same build, hardware, thread count, geometry, grid, and k-point count. Record
assembly/conversion/allocation time separately from eigensolve time; otherwise
LAPACK/FEAST variance can hide the improvement.

## Lifecycle reconciliation and archive manifest

| Original artifact | Verdict | Action |
|---|---|---|
| `.scratch/core-diagonalization-architecture-review/` | Complete | Archived to `.scratch/archive/core-diagonalization-architecture-review/` |
| `.scratch/gfactor-velocity-certification/` | Complete for scoped Gamma-point destination | Archived; focused follow-ups created |
| `.scratch/research-wire-gfactor/` | Research complete, no universal oracle selected | Archived with limitation intact |
| `.scratch/bdg-u13-bloch-pfaffian/` | Substantially complete (5/6 tickets), T4 unresolved | Historical body archived; strict-invariant leftover created |
| `.scratch/strain-validation-certification/` | Substantially complete; De Caro–Tapfer periodic-strip certification and SP handoff closed; finite core-shell and combined route remain expected-rejection | Historical body archived; focused leftovers retained |
| BdG brainstorm and 2026-06-14 parent plan | Substantially delivered, monolithic status stale | Archived; one BdG-leftovers plan created |
| 2026-07-13 U2 actual-ship plan | Complete | Archived |
| Delivered g-factor and lecture superpowers plans/specs | Complete/substantially complete | Archived |
| 2026-08-22 dossier/remediation plan | Tasks 1–12 implemented/focused-checked; Task 13 remains | Dossier retained; plan/spec stay active for final integration, broad bounded verification, audit, and handoff sync |

The lecture Markdown, runner annotations, plotting-helper consolidation, and
regenerated PNGs in this worktree belong to the separately archived
foundational/applied lecture-evidence audits. They are intentionally committed
with this reconciliation, but no pixel-for-pixel parity claim is made for the
regenerated figures.

## Verification snapshot

Fresh evidence collected during this audit:

- normal build: success;
- fresh Debug/F2018 build with runtime checks: success;
- normal unit label: 59/59 passed;
- Debug/runtime-check unit label: 59/59 passed;
- coverage label: 2/2 passed;
- focused architecture agent run: 12/12 module tests and 7/7
  dense/CSR/FEAST/threading checks passed;
- configured inventory: 177 CTest tests.

During the first concurrent long-label run, `verification_rung3_qw` reached its
300-second timeout while competing with two self-consistent regressions. The two
SC cases also exposed one-output-digit golden mismatches (about `1e-6`) after an
intentional correction that keeps the exported potential, charge, and
eigenstates at the same solved fixed-point state. Isolated reproduction showed
the new values to be deterministic; the GaAs/AlAs golden was updated and its
full CTest case then passed in 299.21 seconds, and the InAs/AlSb case passed in
342.28 seconds. The no-contention QW verification rerun passed in 321.20
seconds. This clears the numerical failures but also demonstrates that a
300-second budget is too tight under contention. These incidents are recorded
as execution evidence, not hidden behind the green unit totals.

The broad 177-test bounded suite is not claimed complete here. A green unit
suite is not used to claim closure of long-running SP, convergence,
standard-star, or cross-code physical evidence.

## Domain-model conclusion

No glossary change or ADR is warranted by this audit. The existing domain terms
already distinguish certified eigenpairs, physical validation, Kramers
doublets, velocity-operator normalization, confinement direction, matrix format,
and eigensolver backend. The proposed work changes implementations and evidence,
not the domain model or a hard-to-reverse architectural decision.

## Supporting audit notes

Detailed source-trace notes are preserved under
`.scratch/archive/project-audit-2026-08-23/`:

- `physics-findings.md`
- `performance-architecture-findings.md`
- `reconciliation-findings.md`
