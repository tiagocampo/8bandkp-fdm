# Strain and Schrödinger–Poisson certification — remaining work

Status: complete

Historical body: `../strain-validation-certification/`
Implementation plan: `../../../docs/superpowers/plans/archive/2026-08-23-wire-strain-physics-repair.md`

## QW SP publication closure

The committed `docs/lecture/evidence/sc-convergence.json` payload is accepted
under the verifier's 1,200-second per-case ceiling. The downstream handoff
validates its payload and provenance rather than file existence.

Closed gates:

1. The 81-point k-parallel payload passes under the documented resource budget.
2. Require finite observables, charge balance, exact Dirichlet boundaries,
   independently recomputed Poisson residuals, and stable state identity.
3. The complete certificate payload promotes the charge-neutral row physically;
   fixed-Fermi and k-parallel rows remain numerical controls.
4. The downstream lecture handoff closes from payload validation, not iteration
   count or a log message.

## Wire strain physics status

The wire strain physical axis mapping and 6-component strain tensor recovery have
been repaired in `src/physics/strain_pde.f90`, `src/physics/strain_types.f90`, and
`src/physics/strain_solver.f90`:
- Physical coordinates: $x\text{--}y$ cross section with $z$ axial propagation.
- Unknown displacements: $u_x$ (comp=1) and $u_y$ (comp=2).
- Prescribed axial mismatch: $\varepsilon_{zz}^{\text{fixed}} = (a_{0,\text{ref}} - a_0)/a_0$.
- Complete 6-component strain tensor recovery: $\varepsilon_{xx} = \partial_x u_x$, $\varepsilon_{yy} = \partial_y u_y$, $\varepsilon_{zz} = \varepsilon_{zz}^{\text{fixed}}$, $\varepsilon_{xy} = \frac{1}{2}(\partial_y u_x + \partial_x u_y)$, $\varepsilon_{xz} = 0$, $\varepsilon_{yz} = 0$.
- Unit test evidence: `test_strain_result_six_components_allocation_and_free`, `test_compute_strain_wire_tensor_assignment`, and `test_wire_heterostructure_bir_pikus_shifts` in `tests/unit/test_strain_solver.pf`.

The selected De Caro–Tapfer periodic GaAs/In0.2Ga0.8As strip is now physically
validated by `docs/lecture/evidence/de-caro-periodic-eigenstrain.json`, including
tensor, stress/traction, convergence, Bir–Pikus, eigenpair, character, and
publication gates. This is a separate fixture-only route. The finite InAs/GaAs
rectangular core-shell remains `expected-rejection`; an independent physical
oracle for that route is an optional follow-up only and does not block this
completed destination or inherit the periodic result.

## Combined strain + SP

The combined fixture was certified separately through the existing verifier.
Its canonical verdict is `expected_rejection` under the fixed 60-second
ticket-04 controls. Do not infer the combined result from the strain-only and
SP-only certificates. See
`docs/lecture/evidence/combined-strain-sp-candidate.json` for the complete
payload and measured failures.
