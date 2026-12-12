# Separate live architecture blockers from cleanup

Type: research
Status: resolved
Parent: ../map.md
Blocked by:

## Question

Which architecture-review findings must precede new scientific claims, and which should be deferred as cleanup or performance work?

## Answer

The live cross-cutting blocker is verification trust: `tests/integration/coverage_matrix.py` can mark runnable referenced cells green without requiring executed/passed CTest results, and CTest registers it without a results file. The smallest prerequisite is to fail closed on execution/pass evidence or rename the report as metadata-only.

QW FEAST workspace ownership duplication matters only before extending or tuning that path. Dense-to-CSR deduplication, shared optical scratch, and broader module decomposition are not scientific prerequisites and should wait for equivalence tests or profiles.

Evidence: `docs/architecture-review-20260823-1700.html`, `docs/codebase-review-dossier-2026-08-22.md`, `tests/integration/coverage_matrix.py`, `tests/CMakeLists.txt`, `src/core/simulation_setup.f90`, and `src/apps/main_optics.f90`.
