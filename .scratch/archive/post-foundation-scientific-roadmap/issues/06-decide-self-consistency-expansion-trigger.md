# Decide when self-consistency expands beyond QW

Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 04

## Question

What concrete scientific use case justifies leaving the already-certified QW charge-neutral scope: converged wire self-consistency, finite core-shell strain, or combined strain+Poisson? Choose at most one target and require a geometry-matched oracle; otherwise keep the current expected rejections.

## Comments

- Human response: "Q1 a, b c / Yes yes" — selected A, B, and C; Q2 = yes; Q3 = yes.
- Human response: "Accept." — accepted A/B/C as candidate branches, at most one eventual promotion, the existing GaAs wire fixture and full gates for A, AFK oracle research pending for B, and the canonical 10 nm compressive InAs/GaAs QW plus coupled-oracle/U-S-P-C gates for C.
- Human response: "Ok" — accepted A as the single eventual promotion slot; B and C retain their expected-rejection boundaries.

## Answer

A, the converged wire Schrödinger–Poisson certificate using the existing GaAs
wire fixture, owns the single eventual promotion slot. Promotion requires an
explicit converged profile, independent charge-neutrality and Poisson checks,
grid/refinement evidence, and a geometry-matched oracle; the existing smoke
path and eigenvalue golden are insufficient.

B, the finite InAs/GaAs core-shell strain route, remains `expected_rejection`
pending dedicated AFK research for a boundary-matched oracle. The De
Caro–Tapfer periodic strip and homogeneous QW strain control do not qualify.

C, the canonical 10 nm compressive InAs/GaAs QW combined strain+SP route,
remains `expected_rejection` until coupled U/S/P/C convergence and an
independent matched oracle pass; separate strain-only and SP certificates do
not promote it. This ticket records the roadmap decision only and does not
implement scientific work.
