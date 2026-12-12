# 8-band physics audit — findings and certification boundaries

Date: 2026-08-23
Scope: source and test cross-check of the Hamiltonian/strain, SP, velocity/Löwdin,
optics, topology, and BdG paths.  This audit does not modify production code or
existing documentation.  Status words below mean:

* **implemented** — production path exists;
* **tested** — a unit/regression/integration check exercises it;
* **certified** — an independent physical or numerical contract is checked;
* **incomplete** — the path runs, but its scientific claim is not yet justified.

The current build inventory contains 177 registered CTest tests (`ctest -N`).
The conclusions below are based on the current working-tree source, not only on
`docs/codebase-review-dossier-2026-08-22.md`, whose F02/F03/F06/F07 claims
predate several fixes now visible in the tree.

## Executive status

| Area | Current status | Audit conclusion |
|---|---|---|
| 8-band k.p, Bir–Pikus table, Zeeman table | Implemented; broad unit/regression coverage | SSOT architecture is sound. Do not change basis, units, or tables. |
| Bulk strain | Implemented, tested, physically certified for compressive and tensile rows | Strongest strain result: the map records analytical and kdotpy agreement for InAs/GaAs and GaAs/InP (`.scratch/strain-validation-certification/map.md:84-86,137`). |
| QW strain | Implemented, tested, numerically certified for the accepted compressive/zero controls | The map explicitly limits the physical claim to character tracking, refinement, and reduced backend parity; the QW analytical comparison is not a general finite-barrier theorem (`map.md:86,138`). |
| Wire strain | Implemented and operationally tested; not physically certified | The active tensor axes and free-surface treatment are documented as wrong for this repository convention (`issues/11-wire-reference-fixture-selection.md:35-66`). Existing rows must remain benchmark-only/expected-rejection. |
| QW self-consistent SP | Implemented; most controls pass; publication blocked | `num_kpar=81` timed out, so no complete SP certificate was published (`issues/15-qw-sp-fixed-point-certificate.md:28-37`). Combined strain+SP and downstream optical claims remain excluded (`issues/17-strain-sp-downstream-lecture-handoff.md:35-49`). |
| g-factor velocity/Löwdin | Shared route implemented and tested; k=0 routes certified | Bulk/QW/wire certificates use the shared raw eV-Å velocity and complete-spectrum route. Wire certification is explicitly at `k_z=0`; finite-`k_z` validation is future work (`.scratch/gfactor-velocity-certification/map.md:64-72`). One provenance gate is still caller-attested (Finding G1). |
| Optics | Implemented and unit-tested; finite-k operator architecture fixed; full physics certification incomplete | Current-k derivative/commutator rebuilding is present and tested (`src/core/simulation_setup.f90:679-746`, `tests/unit/test_simulation_setup.pf:266-385`). Full absorption/gain/spontaneous/ISBT certification is explicitly downstream/out of scope of the strain and g-factor handoffs (`.scratch/gfactor-velocity-certification/map.md:88-97`; `.scratch/strain-validation-certification/map.md:26-32`). |
| QHE/QSHE topology | Implemented and tested on analytical/QW paths | Chern QWZ and QW Fu–Kane paths have dedicated code and tests; those are not the outstanding risk. |
| BdG U2/U8/U9/U10 | Matrix/PHS, gap, and spectral machinery implemented; evidence quality varies | U9 files and a registered verifier exist, but the verifier has a parsing/vacuous-assertion defect (Finding B4). The parent plan still labels U9 open (`docs/plans/2026-06-14-001-feat-bdg-majorana-validation-plan.md:33-38,439-461`), so documentation and evidence status need reconciliation. |
| BdG U13 | T1–T3 implemented; structural tests and smoke test pass; strict physical gate incomplete | Current canonical probes return `z2=0` with S1/S2 sign split; T4 remains open (`.scratch/bdg-u13-bloch-pfaffian/map.md:177-183`; parent plan `:62-70`). Do not call the current near-Γ output a certified Bloch invariant. |

## Highest-risk findings

### U13-1 — The present U13 stack is not yet a physical Bloch-periodic invariant

**Risk: P0 scientific / leverage high / effort medium-high.**

The builder is real and its structural contract is tested: it allocates a dense
stack and reuses the fixed wire builder at each scalar `k_par`
(`src/physics/bdg_hamiltonian.f90:433-454,473-543`), with n=1 parity and
Hermiticity tests (`tests/unit/test_bdg_hamiltonian_bloch.pf:97-262`). However:

1. The smoke fixture uses `k_par_min=-0.001`, `k_par_max=0.001` Å⁻¹
   (`tests/regression/configs/wire_inas_gaas_bdg_topological_2d_nk4_smoke.toml:50-58`),
   not a documented `[-pi/R,+pi/R]` Brillouin zone. Semantic validation checks
   only `k_par_max > k_par_min` (`src/core/defs.f90:1271-1285`). No period `R`,
   PHS-invariant endpoints, endpoint closure, or periodic-supercell phase
   convention is enforced.
2. Each slice is still the open transverse finite-difference wire builder with a
   scalar continuum `kz`; no inter-cell boundary coupling or twist is visible in
   T1 (`src/physics/bdg_hamiltonian.f90:442-445,520-541`). That can be a useful
   continuum dispersion stack, but it is not by itself a proof that the sampled
   interval is a lattice BZ on which a Kitaev invariant is defined.
3. The strict seam computes S1 from the full stack but computes S2 only from
   slice 1 (`src/physics/bdg_observables.f90:252-276,295-315`). The U13 map’s
   destination says S2 should be evaluated per point and reduced
   (`.scratch/bdg-u13-bloch-pfaffian/map.md:68-73`), so the implementation and
   the stated contract have diverged.
4. The canonical corrected probes return `z2=0`, reason 1 (S1/S2 sign split) at
   both B=0 and B=5 T. T4 explicitly remains open; the gate must not be relaxed
   or fed a synthetic witness (`docs/plans/2026-06-14-001-feat-bdg-majorana-validation-plan.md:62-70`).

The underlying invariant algorithm is the in-tree Wimmer/Parlett–Reid route
(`src/math/pfaffian.f90:116-168`; Wimmer, [arXiv:1102.3440](https://arxiv.org/abs/1102.3440)),
but a correct algorithm cannot repair an arbitrary k interval or an unverified
Bloch construction.

**Required closure:** define the wire translation period/supercell and endpoint
contract; build or explicitly justify the periodic/twisted Hamiltonian; evaluate
both S1 and S2 with the same endpoint/closure convention; add a native fixture
whose phase transition is independently known; then require nonzero S1=S2 away
from closure and a sign flip across it. Until this exists, classify U13 as
implemented/tested/incomplete, not certified.

### U13-2 — The U13 `gap` is not the Brillouin-zone minimum

**Risk: P1 scientific / leverage high / effort medium.**

`eval_wire_bdg_gap_bloch` builds the full stack but runs FEAST only on
`H_k_array(:,:,1)` and computes `gap` from that one slice
(`src/apps/main_topology.f90:1490-1512,1550-1606`). The phase sweep therefore
reports a reference-point minigap, not `min_k |E(k)|`. The older U10 plan already
identified this caveat: its `gap_map` was a windowed `kz=0` quantity and R9
requires a continuous-k minimum (`docs/plans/2026-06-14-001-feat-bdg-majorana-validation-plan.md:463-473`).

**Required closure:** solve or otherwise certify the lowest positive energy at
every k slice (with a bounded, branch-consistent window), report the minimum and
its k location, and test a case whose minimum is away from Γ. If that cost is
not accepted, rename/output the quantity as `gap_at_reference_k` and keep it out
of a BZ phase-diagram claim.

### STRAIN-1 — Wire strain feeds the wrong tensor components into Bir–Pikus

**Risk: P0 scientific / leverage high / effort high.**

The PDE documents a private convention with axial x and transverse y/z: its two
DOFs are `u_y,u_z`, and grid x/y map to PDE y/z
(`src/physics/strain_pde.f90:102-137,277-285`). Recovery stores
`eps_xx`, `eps_yy`, `eps_zz`, and `eps_yz` using that convention
(`src/physics/strain_pde.f90:505-570`). The active wire route is x–y
cross-section with z propagation, while `compute_bir_pikus_blocks` consumes
those fields as physical `eps_xx,eps_yy,eps_zz,eps_yz` and hard-sets
`eps_xy=eps_xz=0` (`src/physics/strain_solver.f90:370-384`). The documented
forensic result is therefore axial mismatch in `eps_xx` instead of `eps_zz`,
and transverse shear in `eps_yz` instead of `eps_xy`
(`.scratch/strain-validation-certification/issues/11-wire-reference-fixture-selection.md:35-43`).

**Required closure:** add an explicit physical-axis map and a complete six-
component tensor (or rotate from the PDE basis before Bir–Pikus); compare against
the selected De Caro–Tapfer `[100]` fixed-axial reference
([Phys. Rev. B 54, 10575 (1996)](https://doi.org/10.1103/PhysRevB.54.10575)).
Do not tighten existing wire energy tolerances before this is repaired.

### STRAIN-2 — Wire “no-flux” faces are not zero total traction for eigenstrain

**Risk: P1 scientific / leverage high / effort high.**

Outer stencil face coefficients are set to zero (`src/physics/strain_pde.f90:217-249`),
which removes displacement-flux terms but does not impose zero *total* traction
when the eigenstrain is nonzero. The forensic record notes that the homogeneous
fixed-axial limit should produce transverse strain
`-C12/(C11+C12)*eps_axial`, while the current treatment can leave surface stress
(`.scratch/strain-validation-certification/issues/11-wire-reference-fixture-selection.md:45-52`).

**Required closure:** implement the traction boundary in the same physical axis
convention, expose component-wise equilibrium/traction residuals, and preserve
the displacement/stress source needed to recompute them. Keep current wire rows
benchmark-only or expected-rejection until then
(`.scratch/strain-validation-certification/map.md:127-142`).

### G1 — “Complete complement” in Löwdin is a free-form caller attestation

**Risk: P1 scientific / leverage high / effort medium.**

The shared core requires a nonempty string but cannot validate its contents:
`src/physics/gfactor_certification.f90:799-806`. It then sets
`complement_count=n-2` and `complete_complement=.true.` even when the
`complete_spectrum` flag is false (`:875,1053-1061`). The unit test deliberately
accepts the arbitrary string `explicit-complete-complement-certificate`
(`tests/unit/test_gfactor_certification.pf:407-432`). This is a useful provenance
hook, but not a mathematical proof that a FEAST window contains every omitted
state.

**Required closure:** pass a typed solver certificate containing matrix size,
returned count, global index/window coverage, convergence, and orthonormality;
derive `complete_complement` from those fields and reject arbitrary strings.
Retain the current all-axis Hermiticity/covariance gates. Add a finite-k wire
certificate after this: the production g-factor executable is explicitly Γ-only
(`src/apps/main_gfactor.f90:126-130`) and the route map leaves finite-k validation
future (`.scratch/gfactor-velocity-certification/map.md:64-72`).

The external benchmark boundary is also correctly narrow: the local literature
survey says there is no universal wire g-factor and that the closest 8-band
finite-difference reference is a cylindrical `k_z=0` study
(`.scratch/research-wire-gfactor/literature-survey.md:5-19`). Its recommended
next oracle is the finite-field splitting slope plus orbital/tensor and mesh
convergence checks (`:47-63`), not a single local fixture value.

## Optics and integration findings

### O1 — Current-k velocity construction is fixed and has good unit evidence

The older dossier’s F02/F03 claims are stale in the current tree. Bulk/QW free
directions now use centered differences of the *full* Hamiltonian, confined QW
z uses a commutator from the current H, and wire uses current-H transverse
commutators plus a finite-k z derivative (`src/core/simulation_setup.f90:679-746,748-788`).
The nonzero-k bulk/QW/wire equivalence tests compare the generated operators to
independent finite differences/commutators (`tests/unit/test_simulation_setup.pf:266-385`).

This is **implemented and tested**, not yet an end-to-end optical physics
certificate. The g-factor and strain handoffs explicitly leave optical absorption,
gain, spontaneous emission, ISBT, and spin-resolved accumulation outside their
certification scope (`.scratch/gfactor-velocity-certification/map.md:88-97`; `.scratch/strain-validation-certification/issues/17-strain-sp-downstream-lecture-handoff.md:45-49`).

**Recommendation (P1/P2):** add finite-k oscillator-strength/TRK controls,
polarization/selection-rule fixtures, k-grid convergence, and an independent
bulk angular-integration check. Bulk optics currently samples only `kz` and
multiplies by a spherical `4*pi*k^2` Jacobian (`src/apps/main_optics.f90:98-127`);
for the full anisotropic 8-band Hamiltonian, either certify that reduction or
label it an isotropic approximation and add 3-D angular sampling.

`build_simpson_grid` now preserves the configured interval when it drops an even
sample count (`src/core/utils.f90:282-304`), and optics domain validation is
present (`src/core/defs.f90:1157-1203`). The remaining policy issue is silent
sample-count correction (`:297-303`): reject even `nsteps` or report the
effective odd count rather than silently changing a user-declared grid.

### B4 — BdG spectral verifier can pass without checking LDOS

**Risk: P1 evidence / leverage high / effort low.**

The writer emits three columns `r,E,LDOS` (`src/io/outputFunctions.f90:430-457`),
but `verify_bdg_spectral.py:49-61` parses only the first two columns. Its alleged
zero-bias check (`:125-138`) therefore filters on the site index and compares
energies, never LDOS values; with the writer’s fixed `r=1`, the zero-energy list
is empty and the assertion is skipped. The topological verifier also computes a
Nambu symmetry error but does not assert a bound (`tests/integration/verify_bdg_spectral_topological.py:197-220`).

**Required closure:** parse the documented columns, require finite/nonempty
LDOS, assert a non-vacuous zero-bias or explicitly “no-MZM” expected result, and
assert PHS/Nambu symmetry against a stated tolerance. This matters because U9 is
described as exposing a Majorana peak, while the current topological verifier
itself notes that its `kz=0` scenario may have no in-gap mode.

### B5 — U13 strict verifier is not a registered evidence gate

`tests/integration/verify_bdg_u13_strict_phase.py` checks only that a phase file
contains both `-1` and one of `{0,1}`, and accepts any disagreement reason
0–3 (`:21-71`). It has no coverage annotation and is not registered in
`tests/CMakeLists.txt`; only the n=1 byte-equivalence and n=4 exit/file smoke
tests are registered (`tests/CMakeLists.txt:1114-1143`). Thus the strongest U13
verifier is currently a standalone script, not CI evidence. Add it only after
the physical endpoint/S1/S2 contract is fixed, then make it fail closed on
endpoint, closure, agreement, gap-minimum, and provenance fields.

## SP and validation evidence boundaries

The SP implementation has substantially stronger contracts than the old broad
sanity checks: charge neutrality, raw potential, independently recomputed
Poisson residual, zero-doping, fixed-Fermi, mixing, and grid/k-par controls are
specified (`.scratch/strain-validation-certification/issues/07-sp-contract-and-reference-matrix.md:8-20`; `issues/08-sp-qw-conservation-electrostatics-convergence.md:24-48`).
The publication blocker is runtime evidence, not a documented physics formula:
the `num_kpar=81` control timed out and `docs/lecture/evidence/sc-convergence.json`
is intentionally absent (`issues/15-qw-sp-fixed-point-certificate.md:30-37`).

**Recommendation (P1 leverage medium):** optimize/cache the k_parallel refinement
or run it under a bounded, documented resource budget; publish only the complete
payload. Then add a separately certified strain+SP fixture—do not compose the
strain-only and SP-only certificates by assumption, exactly as the handoff says
(`issues/09-strain-sp-downstream-readiness.md:33-35`).

## Recommended work order

| Rank | Improvement | Scientific risk | Leverage | Effort |
|---|---|---:|---:|---:|
| 1 | Resolve U13 period/endpoints, true periodic/twist construction, S1/S2 agreement, and BZ-minimum gap | Very high | Very high | High |
| 2 | Repair wire strain axis mapping and zero-total-traction boundary; add complete tensor/residual and De Caro fixture | Very high | High | High |
| 3 | Replace g-factor completeness string with machine-checkable solver provenance; then certify finite-k wire response | High | High | Medium |
| 4 | Fix BdG spectral verifier parsing/assertions and register a physical U13 gate only after #1 | High evidence risk | High | Low-medium |
| 5 | Finish `num_kpar=81` SP certificate and separately certify strain+SP handoff | Medium-high | Medium-high | Medium |
| 6 | Certify full optics: finite-k sum rules/selection rules, 3-D bulk angular integration, convergence, and explicit even-grid policy | Medium-high | High | Medium-high |
| 7 | Before enabling Foreman renormalization, fix/test the dormant units issue recorded in `docs/plans/BACKLOG.md:731-742` | Low while disabled | Medium | Low-medium |

## Bottom line

The repository has a strong SSOT Hamiltonian architecture and unusually broad
structural testing. Bulk strain, QW strain controls, Γ-point g-factors, PHS
matrix structure, and the current-k velocity seam are credible implemented
foundations. The scientifically material blockers are narrower: U13 is not yet
a certified Bloch invariant or BZ-minimum gap; wire strain is not physically
valid for the active axis/boundary convention; SP publication is blocked by a
missing runtime control; and one BdG spectral verifier is currently vacuous.
These boundaries should be preserved in lecture/output claims until the ranked
closures above land.
