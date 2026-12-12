---
title: BdG/Majorana validation leftovers
type: follow-up
date: 2026-08-23
status: active
supersedes: archive/2026-06-14-001-feat-bdg-majorana-validation-plan.md
---

# BdG/Majorana validation leftovers

The original ground-up plan is substantially delivered and archived. This file
contains only the unresolved work.

## U13 — strict Bloch/Pfaffian invariant

Active tracker: `../../.scratch/bdg-u13-strict-invariant/remaining-work.md`.
Resolve the period/endpoints, periodic/twist construction, common S1/S2
convention, Brillouin-zone-minimum gap, independently known fixture, registered
strict gate, and Lecture 13 four-witness claim.

## U9 — BdG spectral and LDOS evidence

The production path exists, but the verifier parses the writer's three-column
`r,E,LDOS` output as two columns and can skip the alleged zero-bias assertion.
Parse and require finite/nonempty LDOS, make the zero-bias/MZM expectation
non-vacuous, and assert the computed Nambu/PHS symmetry residual.

## U1 — FEAST falsification and window audit

The broad diagnostic is historical. Retain only the narrowed falsification
matrix: window/completeness behavior, BdG matrix consistency, window-edge
sensitivity, and consistency with the certified diagonalization result
contract. Do not repeat the closed general FEAST quality-gate work.

## U11 — Lecture 13 completion

Keep current limitations explicit. Complete the lecture only after U9 and U13
provide registered, non-vacuous evidence; no figure or proxy row may promote an
uncertified physical claim.

## Exit criteria

- Each unit has a registered fail-closed test and named physical/numerical
  reference.
- The final acceptance gate distinguishes structural, numerical, and physical
  evidence.
- The archived parent plan and brainstorm remain historical records; status is
  maintained here only.
