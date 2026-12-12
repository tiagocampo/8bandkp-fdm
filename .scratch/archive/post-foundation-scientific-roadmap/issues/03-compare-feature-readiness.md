# Compare scientific feature readiness

Type: research
Status: resolved
Parent: ../map.md
Blocked by:

## Question

How ready are self-consistency, optical properties, topology, strain extensions, and performance work for the next milestone?

## Answer

QW charge-neutral self-consistency already has a bounded convergence and independent Poisson certificate; more “self-consistency” means a new geometry or coupled strain+SP scope, not finishing the existing QW feature. The smallest useful extension is a converged small-wire Schrödinger–Poisson certificate because the existing wire smoke case may return a profile without convergence. Optics has working infrastructure and numerical backend parity but lacks finite-k oscillator/TRK, polarization/angular, and convergence evidence, making physical optics certification the next larger scientific workstream.

Topology is a separate correctness stream: U9 reads a three-column LDOS output incorrectly and broadcasts one diagonalization across requested k values; U13 lacks a physical full-BZ period/twist/common-stack/minimum-gap contract. Performance candidates are real but follow correctness and profiling.

Evidence: `tests/integration/test_sc_convergence.py`, `tests/integration/test_sc_wire.sh`, `docs/reference/real-simulation-checklist.md`, `tests/integration/test_strain_sp_handoff.py`, `src/physics/spectral_bdg_wire.f90`, `tests/integration/verify_bdg_spectral.py`, `.scratch/bdg-u13-strict-invariant/remaining-work.md`, and `docs/project-physics-performance-audit-2026-08-23.md`.
