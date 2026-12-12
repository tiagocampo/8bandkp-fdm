# Codebase Review Remediation Design

## Goal

Resolve every actionable finding in `docs/codebase-review-dossier-2026-08-22.md`
without changing the fixed basis ordering or the k.p, Bir-Pikus, strain, and
Zeeman single sources of truth. Preserve unrelated work already present on
`feat/bdg-u13-bloch-pfaffian`.

## Scope

The remediation covers F01-F16 and the seven items in the dossier's Ponytail
simplification ledger. A finding may be closed without a code change only when
current source and executable evidence prove that the report is no longer true
or that the proposed change would violate an existing contract. Such a closure
must be recorded with the evidence and reviewed like an implementation change.

Protected physics edits remain narrow. In particular,
`hamiltonianConstructor.f90` may change only as needed to express the full
nonzero-k velocity derivative after tests prove that the current public seam is
insufficient. Material conventions may change only after checking the
renormalization formula against the repository's cited literature.

## Chosen approach

Use small shared seams where the dossier identified repeated correctness bugs,
then apply focused local fixes elsewhere.

1. A validated quadrature-grid API owns odd sample counts, endpoint coverage,
   spacing, and Simpson weights. Optics and self-consistent sampling consume the
   same policy instead of decrementing counts independently.
2. Parse-safe structural validation runs before any division, allocation, grid
   construction, or array section derived from user input. Full structural and
   application-semantic validation remain later defense-in-depth gates.
3. Optical velocity construction accepts the current integration point and
   Hamiltonian. Translationally free directions use the full Hamiltonian
   derivative at that point; confined directions use a commutator with the
   current Hamiltonian. Existing block tables and basis conventions remain
   untouched.
4. Registered verification gates fail closed for missing required inputs.
   Optional capability skips must be explicit in CTest metadata and must not be
   summarized as passes.
5. Local reliability and portability defects are corrected at their existing
   ownership seams: eigensolver workspaces, concurrent loops, CMake standard and
   unit-test requirements, regression labels, Foreman units, and shell status
   capture.
6. Confirmed dead code, artifacts, and configuration surfaces in the Ponytail
   ledger are deleted or collapsed. The large plotting helper migration is
   limited to replacing duplicated runner/parser behavior with existing
   `star_helpers.py` APIs; it does not redesign figures or lecture content.

## Work tranches

### 1. Runtime safety and numeric input contracts

- F01: replace non-short-circuit allocation guards and cover unallocated and
  undersized workspaces under runtime checks.
- F03/F06: introduce and migrate to the shared validated quadrature policy.
- F04/F07: reject unsafe geometry, SC, and optics values before construction.
- F10: make loop locality legal or use ordinary `do` where concurrency is not
  expressed safely.

### 2. Scientific correctness

- F02: add bulk, QW, and wire nonzero-k finite-difference derivative tests,
  then rebuild all optical velocity components at each integration point.
- F15: restore one consistent parameter-unit convention for Foreman
  renormalization and pin it with an enabled-path unit test.

### 3. Verification gates

- F05: make the golden comparator reject non-finite, empty, malformed, and
  shape-mismatched data with focused tests.
- F08/F09: fail required executable, config, output, and observable evidence.
- F11-F14: require or explicitly opt out of pFUnit, enforce F2018 portably,
  connect coverage annotations to runnable CTest registrations with a declared
  red/orphan policy, and label plus meta-test regression inventory.
- F16: retain contextual shell diagnostics without `set -e` preemption.

### 4. Confirmed simplification debt

- Remove unreachable legacy finite-difference routines.
- Remove tracked generated ELF files and the unregistered GPU proof of concept.
- Reuse `${COMMON_SOURCES}` in source-property metadata.
- Remove the unused `LINALG_BACKEND` option while MKL remains mandatory.
- Route plotting execution/parsing through existing shared helpers where APIs
  are equivalent.
- Count resulting source and binary reductions from the actual diff.

## Agent ownership and review

Terra agents own Fortran numerical/runtime changes and their pFUnit or
integration tests. Luna agents own Python, shell, CMake, coverage, and cleanup
changes. Tasks are dispatched sequentially on the shared branch to avoid
overlapping edits. Every task follows red-green-refactor, then receives a
separate specification-compliance review followed by a code-quality review.
Review findings return to the implementer until both gates pass.

## Error handling

Configuration errors use contextual `error stop` messages through centralized
validation. Test tools return nonzero for missing required evidence, invalid
numeric data, or inconsistent metadata. Runtime scientific routines assume
validated input but retain existing defense-in-depth checks where they protect
library-style callers.

## Verification

Each finding has a focused regression that fails before its production fix and
passes afterward. Final evidence must include:

- the normal 56-target unit label;
- a fresh Debug/F2018 runtime-check unit label with all 56 targets passing;
- focused optical derivative and quadrature tests across bulk, QW, and wire;
- invalid-config rejection tests for geometry, SC, and optics domains;
- comparator and missing-prerequisite negative tests;
- coverage and CTest metadata meta-tests;
- the complete regression label, including `regression_stark_shift`;
- a normal full build and the broadest complete CTest run feasible with bounded
  OpenMP threads, with any environment-limited test identified precisely.

Completion requires a final F01-F16 and simplification-ledger audit against the
current diff and fresh command output. Passing a narrower test cannot close a
broader finding.
