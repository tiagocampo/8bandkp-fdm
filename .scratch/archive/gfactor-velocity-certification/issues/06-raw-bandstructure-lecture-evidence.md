Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 05

## Question

Which raw band-structure lecture claims, tables, figures, and code anchors
should be reclassified or regenerated against the closed diagonalization
certification matrix for bulk, QW, and wire routes?

Define the complete lecture-file scope, the provenance required for a
“certified” versus “illustrative” result, and the triage boundary between a
numerical diagonalization failure and a physically incorrect Hamiltonian or
material result. This ticket covers the broader band-structure lecture audit
beyond the direct g-factor consumers; it must not silently weaken or rework the
diagonalization result contract.

## Answer

The raw band-structure audit covers the following lecture surfaces:

- Full audit: Chapters 00, 01, 02, 03, 04, 07, 08, 09, 10, 11, and 12,
  including their quantitative prose, tables, figures, computed examples,
  verification sections, and code-output anchors.
- Cross-reference consistency only: Chapters 05 and 06. Their g-factor and
  shared-operator evidence remains owned by the already-resolved
  `Lecture physics synchronization` ticket, so this audit does not duplicate
  or reopen that scope.
- Out of scope: Chapters 13 and 14, because topology/BdG and exciton/scattering
  observables are outside this destination.

The audit may reclassify raw band-structure evidence in Chapters 04, 07, and
10, but it does not rework their strain, self-consistent, or external-field
physics. It also does not weaken or alter the closed diagonalization result
contract.

### Evidence status

Lecture evidence uses two independent dimensions:

1. **Numerical status**
   - `numerically certified`: the current shared diagonalization result
     contract passes for the cited case.
   - `expected-rejection`: an intentional fixture demonstrates a required
     contract failure.
   - Anything else is not numerically certified.
2. **Physical provenance**
   - `physically validated`: the numerically certified result also passes the
     applicable analytical, published, standard-star, or cross-code reference
     and required convergence evidence.
   - `benchmark-only`: a physical comparison exists, but current numerical
     certification is not established.
   - `illustrative`: no current reproducible certification/validation supports
     the output as evidence.

A result may therefore be numerically certified while physically unresolved.
Any quantitative physical teaching claim requires both numerical certification
and applicable physical validation. A plot or copied output is not evidence by
itself.

### Required provenance

Each certified claim must identify a stable test or verification ID, the
configuration path, executable and runner, confinement/material and relevant
strain or field state, k-point or sweep, requested window/target, solver
backend and matrix representation, gate results, and the generated table or
figure artifact. Machine-readable certification output is the authoritative
record. Module or routine names may explain an implementation anchor, but
source line numbers are not certification evidence.

### Triage boundary

- Configuration, runner, or missing-artifact failures are lecture/test
  maintenance issues.
- Residual, normalization, orthogonality, cardinality, window/provenance,
  backend-parity, or convergence failures block the claim and route back to
  diagonalization certification/remediation.
- A numerically certified spectrum that disagrees with a physical reference
  is labelled **numerically certified, physically unresolved** and routes to
  the appropriate Hamiltonian, material, geometry, strain, or external-field
  validation effort.
- No positional fallback, zero fill, warning-and-skip, plot-based rescue, or
  weakening of the diagonalization contract is permitted.

### Figures, tables, and anchors

Regenerate a quantitative figure or table only from a case with the required
certification and physical-validation provenance. Retain unsupported material
only with an explicit `illustrative` label; remove it when it is stale or
contradictory. Lecture references should point to stable test/configuration
paths and evidence labels rather than line-specific implementation anchors.

## Comments

- Accepted by the user in the wayfinder decision round.
