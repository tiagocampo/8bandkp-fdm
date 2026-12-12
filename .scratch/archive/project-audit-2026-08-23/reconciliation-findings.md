# Planning and tracker reconciliation

Audit snapshot: 2026-08-23, branch `feat/bdg-u13-bloch-pfaffian`, `HEAD=0be016f`
(`docs: close strain validation certification tracker`). This report is a new
artifact only. No existing tracker, plan, source, test, or archive file was
moved or edited.

## Verdict at a glance

| Artifact | Verdict | Evidence-based reason | Do not archive until |
|---|---|---|---|
| `.scratch/bdg-u13-bloch-pfaffian/` | **Active/incomplete** | Issues 01, 02, 03, 05, 06 have resolved answers and implementation commits; issue 04 is still `Status: claimed`, and the current strict verifier still requires a non-flat physical phase fixture that does not exist. | T4's endpoint/convention/sign reconciliation, valid non-flat fixture, strict verifier/docs update, and parent-plan update are complete. |
| `.scratch/core-diagonalization-architecture-review/` | **Substantially complete; bookkeeping stale** | Issues 01–11 are resolved; `HANDOFF.md` records closure on 2026-08-16; commits `19aa299` through `f92f944` and the dense/QW/wire certification tests provide implementation evidence. `spec.md` still says `ready-for-agent`. | A closeout bookkeeping change updates `spec.md`/links, then the directory can be archived. |
| `.scratch/gfactor-velocity-certification/` | **Substantially complete; bookkeeping stale** | Issues 01–15 are resolved in `map.md`; route/matrix/lecture verifiers and commits through `29dc2bb` provide evidence. `spec.md` still says `ready-for-agent`; plan checklists lag the implementation. | Archive after a closeout records the known limitations (finite-`k_z`, benchmark-only rows, empty convergence fixture lists). |
| `.scratch/research-wire-gfactor/` | **Research artifact complete; validation remains open** | `literature-survey.md` correctly concludes that no external wire-g-factor oracle is currently selected and that local values are regression/benchmark evidence, not physical golden data. | A finite-`k_z` benchmark/oracle is either added as a separate follow-up or explicitly accepted as deferred by the g-factor tracker. |
| `.scratch/strain-validation-certification/` | **Active/incomplete** | Issues 01–14 and 16 are resolved, but issue 15 is blocked on the `k_parallel=81` runtime and issue 17 is blocked on 15. The committed lecture ledger intentionally has no `sc-convergence.json`. | Ticket 15 publishes a valid certificate; ticket 17 consumes it and closes the downstream handoff. |
| `docs/plans/2026-06-14-001-feat-bdg-majorana-validation-plan.md` plus current BdG brainstorm | **Active/incomplete** | The parent status is still in progress: U1/U9 remain open, U11 is partial, and U13 is deferred/now represented by the active U13 scratch project. | U1/U9 and the applicable U13/T4 work are separately closed; do not mark the parent complete from subproject checkboxes. |
| `docs/superpowers/plans/2026-08-22-codebase-review-remediation.md` and its design spec | **Active/incomplete** | The plan has 13 task groups with unchecked implementation and final-audit steps. Current dirty code contains substantial remediation, and focused meta-tests pass, but there is no clean-diff review or bounded full-suite closeout. | Complete Tasks 1–13, rerun the required Debug/F2018 and full bounded suite, and append finding-by-finding evidence. |

## Scope and method

I read the root and `.scratch` instructions, every file in the five named
scratch projects (64 files total), every file under
`docs/superpowers/plans/` and `docs/superpowers/specs/` (17 and 14 files,
including their archives), the current brainstorm/plan/review/dossier files,
and the relevant source, test, output, and recent git history. The archived
superpowers and brainstorm directories were treated as historical artifacts,
not as proof by checkbox alone: their status was checked against implementation
commits, current CTest registrations, verifiers, and the review ledger.

Useful positive evidence in the current worktree:

* `python3 -m unittest tests.regression.test_compare_output -v`: 11/11 pass.
* `python3 tests/integration/test_build_metadata.py`: pass.
* `python3 tests/integration/test_coverage_metadata.py`: pass.
* `python3 tests/integration/test_required_evidence_fail_closed.py`: pass.
* `python3 tests/integration/test_shell_diagnostics.py`: pass.
* `python3 tests/integration/test_plotting_helper_reuse.py`: pass.
* `python3 tests/integration/test_strain_evidence_matrix.py`: 11 rows pass the
  publication contract; this is metadata evidence, not SP physics closure.
* Foundational and applied lecture ledger tests each pass 19 rows/assets.
* `7a476cc` makes the dense eigensolver allocatable-workspace guards standard
  conforming. The current dirty work also contains the Simpson-grid,
  pre-construction validation, current-`k` optical velocity, fail-closed
  comparator/verifier, metadata, and CMake changes described by the remediation
  plan. These changes are not yet a clean, owner-approved closeout.

Negative evidence that controls the verdict:

* The canonical `nk_par=4` U13 smoke path returns the documented S1/S2 sign
  split (`z2=0`, disagreement reason 1), while the strict phase gate still
  requires a non-flat native `{-1,0,+1}` physical fixture. Existing phase and
  witness output is flat/floor-like and cannot close T4.
* `tests/integration/convergence_results/sc_convergence.json` is diagnostic and
  ignored; its `k_parallel` comparison is `invalid`, `case_gates_passed=false`,
  and `SP-QW-KPAR-GRID` is `publishable=false`. The committed
  `docs/lecture/evidence/sc-convergence.json` does not exist.
* No complete remediation-suite result is present. `ctest -N` currently reports
  168 registered tests, while old planning text still quotes 115; a narrow
  green run cannot close this inventory drift.

## Scratch-project reconciliation

### U13 Bloch/Pfaffian

Files inspected: `issues/01-bloch-periodic-bdg-builder.md` through
`issues/06-grill-loose-fog.md`, `map.md`, and `tdd-plan.md`.

Issues 01/02/03/05/06 have resolved answers and corresponding implementation
history (`302e092`, `449c7fb`, `3db44cc`, `f6498e6`, and the follow-up
`d473c13` on the remote ancestor). Issue 04 is the frontier. Its exact
remaining work is:

1. reconcile the parent requirement for PHS-invariant/BZ endpoints with the T3
   near-Gamma uniform-stack contract;
2. settle the S1/S2 physical/convention/sign disagreement without manufacturing
   a closure state;
3. produce a valid non-flat full fixture and regenerate the strict phase
   diagram;
4. update `tests/integration/verify_bdg_u13_strict_phase.py`,
   `scripts/lecture_13_topological.py`, and
   `docs/lecture/13-topological-superconductivity.md`; remove their deferred
   wording only after the fixture passes; and
5. update the U13 row in the parent BdG plan and the `map.md` decision trail.

The T3 plan (`docs/superpowers/plans/2026-08-09-bdg-u13-t3-nk-par-knob.md`)
has stale unchecked closeout boxes despite T3 implementation. It should remain
with this active project, then move to
`docs/superpowers/plans/archive/2026-08-09-bdg-u13-t3-nk-par-knob.md` only in
the same closeout window as the scratch directory. Recommended final archive:
`.scratch/archive/bdg-u13-bloch-pfaffian/`. Do not archive the project now.

### Core diagonalization architecture review

All 17 files were inspected: `HANDOFF.md`, `map.md`, `spec.md`, research
reports 01–04, and issues 01–11. The implementation is substantially complete,
not merely checkbox-complete:

* the handoff records exact windows, residual/normalization/orthogonality and
  provenance contracts for bulk, QW, and wire paths;
* issues 06–11 record focused tests, exact fixtures, FEAST quality gates,
  wire selector/convergence checks, OpenMP/MKL determinism, and closure dates;
* commits include `19aa299` (certification matrix), `140dc28`/`30e67be`
  (wire convergence hardening), `987f53c` (exact k0 regressions),
  `99fc821`/`8e203f0` (benchmark/performance evidence), and `f92f944`
  (handoff closeout).

The exact leftover is documentation hygiene: `spec.md` says
`ready-for-agent`, while `HANDOFF.md` and all issue answers say closed. The
research reports are historical evidence; research/02's stale prose (“ticket
unstarted”) and research/04's old missing-test list must not be read as current
open work. Recommended closeout is to update the status/links in a deliberate
bookkeeping change, archive the whole directory at
`.scratch/archive/core-diagonalization-architecture-review/`, and update the
corresponding plan at
`docs/superpowers/plans/archive/2026-08-15-core-diagonalization-certification.md`.

### G-factor velocity certification

All 17 files were inspected. Issues 01–15 are resolved in the map and have
implementation evidence: the raw velocity seam, shared Kramers/Löwdin core,
bulk/QW/wire routes, matrix schema/aggregator, primary lecture handoff, and
the two lecture evidence audits. Relevant commits include `1adcb04`,
`bc82527`, `c534fcc`, `8f1adea`, `6a5918f`, `5d44282`, and `29dc2bb`.
The focused metadata/ledger tests pass in the current worktree.

The exact limitations are real and must remain visible in the closeout:

* wire certification is at `k_z=0`; finite-`k_z` invariants/dispersion were not
  exercised;
* several QW VB/matrix rows are benchmark-only rather than independent physical
  oracles;
* `CONVERGENCE_FIXTURES_QW` and `CONVERGENCE_FIXTURES_WIRE` remain empty by
  design; fixture graduation is a follow-up;
* Lecture 01/02/04 self-checks retain hard-stop limitations (2-band Kane mass,
  anticrossing threshold, and strained-bulk comparison).

`spec.md` still says `ready-for-agent`; the three current superpowers plans
(`2026-08-16-gfactor-velocity-observable-seam.md`,
`2026-08-16-qw-gfactor-certification-route.md`, and
`2026-08-18-cross-geometry-certification-matrix.md`) also contain stale
unchecked steps. Update their status/limitation footers, then archive them at
`docs/superpowers/plans/archive/` and archive the scratch project at
`.scratch/archive/gfactor-velocity-certification/`. Update the stale map rows
in `docs/plans/BACKLOG.md` and `docs/plans/REVIEW.md` at the same time.

### Wire g-factor literature research

`.scratch/research-wire-gfactor/literature-survey.md` is a complete research
note, but it deliberately does not certify a number. It identifies Winkler,
PRL 119 037701 (2017), as the closest primary reference and explicitly labels
the current 81x81 circle setup and local GaAs/InAs values as reproducibility or
regression evidence. The exact follow-up, if desired, should be a new
`.scratch/research-wire-gfactor/finite-kz-benchmark.md` containing: selected
external oracle/table, geometry and boundary correspondence, subband/orbital
identity rule, field-derivative definition, numerical tolerances, and a
reproducible 40-nm circle run. Until then, preserve the note and link it from
g-factor issues 11/12. If no oracle is pursued, archive this research-only
directory at `.scratch/archive/research-wire-gfactor/` with the limitation
explicitly retained.

### Strain validation and SP handoff

All 21 files were inspected. Issues 01–14 and 16 are supported by committed
bulk/QW certificates, dense/CSR gates, wire boundary/reference rejection
contracts, the 11-row evidence ledger, and recent commits through `0be016f`.
The current ledger correctly labels wire and SP rows benchmark-only or
expected-rejection rather than physically validated.

The active blockers are exact and narrow:

* `.scratch/strain-validation-certification/issues/15-qw-sp-fixed-point-certificate.md`:
  rerun/publish the 81-point `k_parallel` case, with finite observables and a
  committed `docs/lecture/evidence/sc-convergence.json` matching the stated
  fixed-point certificate schema. Keep the ignored
  `tests/integration/convergence_results/sc_convergence.json` diagnostic
  separate from the publishable artifact.
* `.scratch/strain-validation-certification/issues/17-strain-sp-downstream-lecture-handoff.md`:
  consume ticket 15's committed certificate, promote only supported SP rows,
  and close the lecture/downstream handoff and links.

Recommended archive after both blockers close:
`.scratch/archive/strain-validation-certification/`. The current
`spec.md` says `ready-for-agent` and should be reconciled before that move.

## Brainstorm, parent plans, and superpowers plans/specs

The current BdG brainstorm
`docs/brainstorms/2026-06-14-bdg-majorana-validation-requirements.md` and
parent plan remain active because the parent status explicitly retains U1/U9
and partial U11. The 12 brainstorms in `docs/brainstorms/archive/` are
historical. Two archived headers are stale but not active: the 2026-05-13
fit-tail brainstorm says `status: open` although commit `a2ea66a` and REVIEW
row 61 close it; archived status is therefore not being used as the sole proof.

Current superpowers plans/specs reconcile as follows:

* U13 T3 plan: implementation-complete but T4-dependent; keep active as above.
* G-factor seam, QW route, and cross-geometry matrix plans: implementation-
  complete with the limitations above; update closeout text, then archive the
  exact plan files under `docs/superpowers/plans/archive/`.
* Foundational and applied lecture-audit plans: substantially complete;
  tickets 14/15, ledgers, assets, and focused tests pass. Their plan checkboxes
  lag the answers. Archive
  `2026-08-20-foundational-bandstructure-lecture-evidence-audit.md` and
  `2026-08-21-applied-bandstructure-lecture-evidence-audit.md` after a
  status/footer update.
* The three current specs for g-factor seam, foundational audit, and codebase
  remediation: the first two are delivered but still say approved for
  implementation; archive them after status updates at
  `docs/superpowers/specs/archive/`. The 2026-08-22 remediation spec remains
  active.
* The 10 archived superpowers plans and 11 archived superpowers specs are
  historical. The 2026-06-26 archived U8 spec retains an old “awaiting
  approval” header, but REVIEW row 78 and its implementation commits prove it
  was delivered. It should be corrected only during a separate archive-hygiene
  pass, not treated as an active task.

### Codebase-review remediation

`docs/codebase-review-dossier-2026-08-22.md` is a complete audit baseline,
not a completion report. It records F01–F16 and seven simplification items;
the current worktree visibly implements much of that roadmap. `7a476cc`
closes F01 in committed code, and the focused tests listed above demonstrate
several dirty-worktree fixes. However, all 13 task groups in
`docs/superpowers/plans/2026-08-22-codebase-review-remediation.md` still have
unchecked implementation/verification steps, and there is no final audit
against the complete dirty diff.

Keep the plan/spec/dossier active. The exact remaining closeout content is:

1. preserve and review the owner’s existing dirty hunks;
2. finish or explicitly defer each F01–F16/ledger item, especially the
   endpoint-preserving optics/SC grid policy, current-`k` velocity derivative
   proof, parse-safe validation, fail-closed evidence, CTest metadata, and
   dead-code decisions;
3. run normal and Debug/F2018 builds, focused gates, and the broadest complete
   bounded CTest suite; and
4. append exact commands/results, remaining limitations, and the final
   simplification ledger to the existing plan. No new project archive is
   justified yet. Once closed, archive the plan/spec at their respective
   `docs/superpowers/{plans,specs}/archive/` paths; keep the dossier as the
   permanent audit record.

## BACKLOG/REVIEW link updates required

`docs/plans/BACKLOG.md` and `docs/plans/REVIEW.md` are dated 2026-08-17 and
still contradict current evidence. A single bookkeeping update should:

1. mark core diagonalization complete and link its `HANDOFF.md` and archive
   destination; keep only genuine future FEAST/architecture work active;
2. mark g-factor tickets 12–15 and Phases 28–29 complete, while retaining the
   finite-`k_z`, benchmark-only, and empty-convergence-fixture limitations;
3. add an active strain-certification row linking tickets 15/17 and the missing
   `sc-convergence.json` publication artifact;
4. add an active codebase-remediation row linking the 2026-08-22 dossier and
   plan; and
5. update the BdG row to say U13 T4 is the active frontier while U1/U9 remain
   open. Do not mark the parent BdG plan complete.

The corresponding plan/spec archive links should be changed only together with
the status updates above. Do not silently rewrite old historical review rows.

## Dirty-worktree and collision risks

`git status --short --branch` was captured before this report was created:
the branch is 72 commits ahead of origin and has a large pre-existing dirty
worktree. High-collision paths include `src/core/defs.f90`,
`src/core/utils.f90`, `src/core/simulation_setup.f90`,
`src/apps/main_optics.f90`, `src/physics/sc_loop.f90`, CMake/Make metadata,
many integration/unit tests, lecture docs/scripts/figures, and the g-factor map
and tickets 14/15. There are also untracked architecture issue/research files,
the codebase dossier, new superpowers plans, `input.toml`, `run.log`,
`src/physics/wire_selector.f90`, `src/physics/gfactor_certification.f90.add`,
new evidence tests, and a modified `subprojects/toml-f` submodule.

These changes are user work or shared-agent work of unknown ownership. They
must not be staged, reset, archived, or folded into a closeout without an owner
review. This report itself is the only intended new file from this audit.
