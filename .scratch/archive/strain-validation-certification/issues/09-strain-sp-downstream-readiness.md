Type: task
Status: resolved
Parent: ../map.md
Blocked by: 05, 08

## Question

What exactly may a downstream optical calculation consume after strain and SP
validation?

Define the provenance and failure contract for optical fixtures that use a
strained profile, a self-consistent profile, or both. Specify when
`opticalProperties` may enable `[sc]` directly, which certified eigenpairs,
profiles, Fermi levels, and velocity operators must be carried forward, and
which combinations remain unsupported or benchmark-only.

This ticket must not certify optical accumulation. It only prevents an
optical result from being presented as physically validated when its strain,
SP, diagonalization, or state-identity prerequisite failed.

## Answer

The downstream gate has two independent parts: an upstream physical
certificate for the input profile and state identity, and a fresh numerical
certificate for the eigenpairs and velocity operators used by
`opticalProperties`. A successful optical executable or a non-empty spectrum
is not physical validation.

### Consumption contract

| Input route | May feed a physically validated optical fixture? | Required boundary |
|---|---|---|
| Strained QW, no `[sc]` | Yes, first candidate | Exact match to the certified InAs/GaAs QW row or the GaAs/GaAs zero-mismatch control; same materials, layer bounds, strain reference, FD order/grid, band window, and solver representation. HH/CB/LH-SO identity comes from the matched `parts.dat` certificate, never from sorted position alone. |
| Unstrained GaAs/AlAs QW with `[sc]` | Only through a separate certified SP handoff | The source run must pass the ticket 08 contract and retain `sc_summary.dat`, `sc_potential_profile.dat`, `sc_phi.dat`, `sc_charge.dat`, the independently recomputed Poisson residual, and the `sc_convergence.json` ledger. Charge-neutrality carries the certified Fermi level; fixed-Fermi carries the configured value exactly. |
| `[strain]` + `[sc]` QW | No physical claim in this effort | The combined route has no certified strain-plus-SP reference row. It may be run as a benchmark, but cannot inherit the strain-only and SP-only certificates by composition. |
| Strained wire | No, pending ticket 11 | CSR eigenpair and Hermiticity gates are operational evidence only. Physical optical claims remain benchmark-only or expected-rejection until the boundary-matched wire elasticity fixture is selected. |
| Bulk with `[sc]` | No; configuration is rejected | The structural validator rejects self-consistency for bulk. Bulk strain optics has no optical physical certificate in this effort and remains benchmark-only. |

The current `opticalProperties` executable cannot load a separately staged
profile: its `[sc]` path reruns the loop inside `simulation_setup_init`, keeps
the mutated profile in memory, and only imports the resulting Fermi level.
That direct path does not receive `converged_out`, `delta_phi_out`, or the raw
potential/charge artifacts, and `simulation_setup_init` marks `sc_was_run`
true even when the loop only emitted its non-convergence warning. Therefore a
direct `[sc]` optical run is exploratory/benchmark-only, not an eligible
physical consumer, until a later optics effort adds an explicit staged-profile
or fail-closed SC provenance intake.

### Payload that must be carried forward

- **Fixture identity:** the full configuration provenance, including material
  layers/regions, strain reference, FD order and grid, band counts, solver
  backend/window, doping, Poisson boundaries, temperature, k_parallel
  sampling, and Fermi policy.
- **Strain:** the accepted strain ledger row and its matched strained-minus-
  unstrained edge shifts. A physical edge target must retain its character
  subspace and Kramers pairing; an ambiguous cluster rejects the fixture.
- **SP:** the final profile, Fermi level, convergence summary, raw potential,
  charge profile, and independently recomputed Poisson residual. The final
  optical Hamiltonian must be rebuilt from that same profile; an unstrained
  profile, stale potential, or stale eigenvectors is not interchangeable.
- **Eigenpairs:** `opticalProperties` recomputes eigenpairs on its optical
  k-grid; it does not literally reuse band-structure eigenvectors. Every
  returned set must still pass exact requested-count, finite-value, residual,
  normalization, orthogonality, and solver-window gates. Physical state
  identity is inherited only from an exact matched certificate.
- **Fermi level:** use the certified charge-neutrality result or the exact
  fixed-Fermi input. Gain quasi-Fermi levels are a separate optical
  occupation model and must not be presented as the SP Fermi level.
- **Velocity operators:** rebuild after the final profile and at each optical
  k-point. Require all three route-appropriate operators to pass the existing
  validity gate: QW uses finite-difference in-plane derivatives plus the
  commutator z operator; wire uses commutator transverse operators plus the
  free-axis derivative. No optical accumulation claim is implied by this
  operator gate.

### Failure policy

Missing or mismatched provenance, incomplete `parts.dat`, ambiguous state
identity, non-converged SP, missing raw electrostatic artifacts, inconsistent
Fermi policy, incomplete eigenpairs, stale profile/operator data, or an
unsupported geometry/combination must fail closed or be labelled
`benchmark-only`/`expected-rejection`. The optical spectrum itself remains out
of scope for this map; this ticket certifies only the boundary that prevents
an upstream failure from being promoted downstream.

No production-code change is required to record this decision. Runtime
fail-closed provenance intake belongs to a future optical-certification effort,
outside this map's destination.
