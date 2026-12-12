# Reach trustworthy Majorana zero modes from the 8-band foundation

Type: wayfinder:map

## Destination

Produce a dependency-ordered, evidence-gated route from the validated 8-band
foundation to two independently closable milestones: first, trustworthy bulk
BdG dispersions, a strict class-D invariant, and finite-length Majorana end
modes in a controlled projected wire; second, promotion to a realistic
InAs/GaAs device with defensible magnetic, orbital, gate, and strain physics.

## Notes

- Use Wayfinder for decisions, not implementation. The completed route should
  hand off to a spec and implementation plan.
- Use a transverse 8-band mode-space projection followed by a finite longitudinal
  discretization. A brute-force 3-D 8-band BdG grid is outside the first milestone.
- Stage 1 uses uniform chemical potential and pairing and an explicitly scoped
  Zeeman-only transverse field unless the magnetic-contract decision establishes
  a cheap, independently validated orbital alternative.
- Stage 2 adds physically correct orbital coupling, vector Zeeman behavior,
  gates/electrostatics, and calibrated strain without weakening Stage 1 evidence.
- Keep bulk phase, bulk zero-energy spectral weight, and finite-wire Majorana end
  modes as distinct observables. Existing cross-sectional profiles do not certify
  longitudinal end localization.
- Treat the active [BdG/Majorana leftovers](../../docs/plans/2026-08-23-bdg-majorana-leftovers.md)
  and [strict invariant tracker](../bdg-u13-strict-invariant/remaining-work.md) as
  constraints, and the [post-foundation milestone](../archive/post-foundation-scientific-milestone/spec.md)
  as the bounded foundation baseline.
- Prefer bounded analytical, synthetic, and small dense checks. Avoid large or
  slow calculations until a decision explicitly requires them.
- Delegated implementation uses Luna at the requested highest available reasoning;
  validation and review use Terra high.
- Obtain the approvals required by `AGENTS.md` before changing Hamiltonian
  construction, the Zeeman table, finite-difference coefficients, Poisson logic,
  or other protected physics contracts.

## Decisions so far

_(none; the destination and two-stage mode-space architecture were agreed while
charting, before child tickets were opened.)_

## Not yet specified

- The exact controlled Stage 1 material/geometry and transverse-mode count depend
  on the fixture and projection decisions.
- Exact convergence tolerances, reference datasets, and plot schemas depend on
  the observable and numerical-certificate decisions.
- The Stage 2 order among orbital coupling, vector Zeeman, static gates,
  electrostatic self-consistency, and finite core-shell strain depends on which
  effect materially changes the controlled certificate first.

## Out of scope

- A brute-force production-scale 3-D `16*Nx*Ny*Nz` BdG matrix for Stage 1.
- Calling the current cross-sectional `majorana_profile.dat`, polarization, or
  fixed-k LDOS a longitudinal Majorana end-mode certificate.
- Self-consistent superconducting pairing, microscopic superconductor Green
  functions, disorder ensembles, transport leads, or non-equilibrium dynamics.
- Supporting every magnetic-field orientation in Stage 1.
- Reopening completed optics, g-factor, strain, self-consistency, or A3-A5 work
  unless a topology ticket demonstrates that its bounded limitation is on the
  selected critical path.

