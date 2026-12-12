# 15 — QW SP Fixed-Point Certificate

Status: blocked — k_parallel=81 runtime verification pending

**What to build:** A reproducible GaAs/AlAs QW self-consistent
Schrödinger–Poisson certificate proving the electrostatic and occupation
fixed point rather than relying on iteration count alone.

**Blocked by:** 12 — Evidence Ledger and Fail-Closed Publication Gate

- [ ] Certify the bounded GaAs/AlAs baseline with specified well/barrier
      structure, donor profile, temperature, k_parallel sampling, grid, and
      zero-valued Dirichlet boundaries.
- [ ] Require an explicit converged flag, potential-update tolerance,
      finite complete eigenpairs, finite charge and potential profiles, and
      exact boundary values.
- [ ] Recompute the discrete Poisson residual independently from the raw
      potential, charge, dielectric, and doping data.
- [ ] Pass integrated charge neutrality for the charged case and an absolute
      zero-doping residual for the flat-band control.
- [ ] Pass fixed-Fermi repeatability, spatial-grid refinement,
      k_parallel refinement, and the alternate mixing control.
- [ ] Record non-monotonic observables as refinement uncertainty rather than
      treating monotonicity as an acceptance rule.
- [ ] Publish only complete, finite, converged SP rows through the shared
      ledger.

## Answer

The verifier implementation is complete and fail-closed. The charged spatial
ladder (51/81/101), zero-doping flat-band control, fixed-Fermi repeatability,
and alternate-mixing control pass with finite profiles, charge neutrality,
exact Dirichlet boundaries, and independently recomputed Poisson residuals.
The `num_kpar=81` refinement control timed out under the available runtime
ceiling, so the complete certificate was not published and no SP row was
promoted. `docs/lecture/evidence/sc-convergence.json` is intentionally absent;
the downstream handoff remains expected-rejection until this control finishes.

Pointer: `tests/integration/test_sc_convergence.py` and
`tests/integration/convergence_results/sc_convergence.json` (diagnostic only).
