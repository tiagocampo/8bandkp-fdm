# Establish the live post-foundation baseline

Type: research
Status: resolved
Parent: ../map.md
Blocked by:

## Question

Which foundation claims are complete in the live checkout, which dated audit claims are stale, and which integration evidence is still missing?

## Answer

The live checkout has typed eigensolver provenance, bounded Gamma-point g-factor certification, periodic strain evidence, current-k velocity construction, QW dense/FEAST numerical optics parity, and a bounded QW charge-neutral self-consistency certificate. The dated audits undercount the current test inventory and overstate several now-fixed findings.

The remaining immediate uncertainty is operational: the worktree contains uncommitted g-factor and setup changes. Focused g-factor/setup diagnostics pass, but the codebase remediation closeout still calls for normal and Debug builds, bounded full CTest evidence, and a final finding audit. This baseline task must not promote finite-kz g-factor rows or other expected-rejection scopes.

Evidence: `docs/plans/REVIEW.md`, `docs/plans/BACKLOG.md`, `docs/reference/eigensolver-certification.md`, `.scratch/archive/gfactor-certification-leftovers/remaining-work.md`, and `docs/superpowers/plans/2026-08-22-codebase-review-remediation.md`.
