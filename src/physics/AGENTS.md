# Physics Engine

This directory owns Hamiltonian construction and derived observables: the
8-band k.p model, confinement, strain, magnetic fields, optics, g-factors,
self-consistency, excitons, scattering, Green functions, topology, and BdG
physics.

Apply the root instructions first. This file adds contracts for
`src/physics/`. Material data remains in `src/core/parameters.f90`; finite
differences, sparse containers, and eigensolver backends remain in
`src/math/`. Configuration parsing remains in
`src/io/input_parser.f90`. Some observable routines intentionally serialize
their results through the existing output helpers; that is different from
owning input parsing or configuration policy.

## Stable seams and routes

- `hamiltonianConstructor`: dense bulk, QW, and Landau builders
  (`ZB8bandBulk`, `ZB8bandQW`, `ZB8bandLandau`).
- `hamiltonian_wire`: sparse 2-D wire builder (`ZB8bandGeneralized`), wire
  workspace/cache, CSR velocity operators, and shared CSR derived-block
  helpers.
- `hamiltonian_qw`: sparse 1-D QW builder (`ZB8bandQW_csr`). It reuses the
  wire COO/CSR insertion and derived-block helpers, but its local
  `update_kp_term_values` still evaluates the base term IDs with a
  `select case`. Keep this route distinction explicit; do not describe all
  four builders as having one identical formula-dispatch implementation.
- `bdg_hamiltonian`: shared Nambu-space construction. Dense QW and sparse
  wire builders route their hole block through `build_bdg_hole_block`.
- `wire_setup_mod`: wire geometry/profile/strain/workspace lifecycle shared
  by topology, BdG, spectral, and related paths. Its `wire_setup_init` must
  perform the same strain step as the canonical wire setup when strain is
  enabled.
- `strain_types`, `strain_pde`, and `strain_solver`: the result container,
  wire Navier--Cauchy PDE, and Bir--Pikus/table dispatcher respectively.
  Keep these as separate concerns so the strain dependency direction stays
  acyclic. The archived seam rationale is
  `.scratch/archive/architecture-deepening/issues/06-block-formula-strain-split.md`;
  `docs/adr/0005-feast-parity-everywhere-except-bulk.md` is a FEAST-parity
  document, not the strain-split specification.
- `bdg_observables`: per-point minigap/near-zero evaluation and BdG invariant
  seams. Its CSR witness path deliberately delegates
  `wire_pfaffian_witness_sweep` to `topological_analysis`; current consumers
  are in `src/apps/main_topology.f90`. Preserve that one-way delegation or
  refactor both sides together rather than duplicating row extraction.
- `velocity_observables`: higher-level velocity contracts/adapters. The
  commutator matrix construction itself remains the generic
  `build_velocity_matrices` interface in `hamiltonian_wire`, dispatching to
  the 2-D wire or 1-D QW implementation.

## Physics invariants

### Basis and layout

The fixed basis is bands 1--4 = HH/LH/LH/HH valence, 5--6 = split-off, and
7--8 = conduction. Do not reorder it. Spatial matrices use band-major layout:
`idx = (band-1)*Ngrid + spatial_index`.

### Single sources of truth

- `get_kp_block_table()` in `hamiltonian_blocks.f90` owns the 52-entry k.p
  block topology.
- `resolve_kp_term()` owns the descriptor interpretation used by the dense
  and shared derived-block paths. The QW-CSR base-term `select case` is a
  route-local implementation and must remain numerically equivalent.
- `compute_bp_scalar()` and `get_strain_table()` in `strain_solver.f90` own
  Bir--Pikus formulas and strain block topology.
- `get_zeeman_table()` in `magnetic_field.f90` owns Zeeman multipliers.

Extend these sources of truth when adding a term or block. Keep the basis,
Bir--Pikus sign convention, and table-driven block topology unchanged unless
the task explicitly changes the physical model and its validation suite.

`kpterms(ii,jj,term_idx)` stores `-result(ii,jj)`. Consumers must account for
that storage convention. Wire strain PDE ordering is `comp=1: u_y` and
`comp=2: u_z`.

### BdG and velocity contracts

- BdG layout is electron `1..8N`, hole `8N+1..16N`, with
  `H_BdG = [[H0-mu I, Delta], [Delta^dagger, -conjg(H0(-k))+mu I]]`.
  Pairing and Kramers conventions come from the existing SSOTs in
  `bdg_hamiltonian.f90` and `kramers_convention.f90`; preserve their phases.
- CSR wire/QW velocity matrices use `v_alpha = -i [r_alpha, H]` element-wise;
  dense bulk/QW paths use canonical k-derivative builders, with the QW optical
  z-direction commutator path selected where required. Preserve the 1-D/2-D
  generic dispatch and the `g='g'`/`g='g3'` conventions documented by callers.
- Unit conventions remain Angstroms, eV, and eV*s. Charge-density and
  optical-output conversions are part of their existing observable APIs.

## Adding or changing physics

1. Put a formula or topology change in its existing SSOT first. Keep dense,
   wire, QW-CSR, and BdG routes numerically consistent while respecting their
   representation-specific helpers.
2. Keep configuration parsing in `src/io/input_parser.f90`; pass validated
   `simulation_config` data into physics routines. Use established output
   helpers for observable files rather than adding a second output convention.
3. For a new observable, give it a narrow module interface, wire it through
   the owning app or `simulation_setup.f90`, and add a test with a
   `# COVERAGE:` annotation. Choose regression, integration, or analytical
   coverage according to the observable rather than forcing every result
   into one test type.
4. For a strain, BdG, topology, or velocity change, read the relevant ADR or
   archived design document before editing and preserve the route-specific
   seam described above.
5. The change is complete when the affected target builds, the focused unit
   or integration test passes, and the corresponding observable has a
   checked reference or invariant. For Hamiltonian/table changes, also run
   the applicable dense-vs-sparse or standard-star comparison.

## Positive replacement rules

- Read block, strain, and Zeeman topology from their tables; do not recreate
  band-pair lists or formulas at call sites.
- Reuse `wire_workspace` and the QW workspace/cache on k-sweeps; update values
  in place through their existing helpers.
- Keep module boundaries narrow: split a new container, PDE, formula, or
  observable seam when combining them would introduce a dependency cycle.
- Keep diagnostics and result serialization on the established output path;
  never turn an observable module into a configuration parser.

## Context triggers

- When changing FD operators, sparse storage, or eigensolver calls, read
  `src/math/AGENTS.md` and the relevant source-level numerical tests.
- When changing parsing or validation assumptions, inspect
  `src/io/input_parser.f90`, `src/core/defs.f90`, and the root validation
  contract before editing physics code.
- When changing BdG hole blocks, Kramers phases, or topological invariants,
  read `docs/adr/0007-bdg-hole-block-canonical-convention.md`,
  `docs/adr/0008-bdg-p1-invariants.md`, and the current
  topology integration tests.
- When changing strain module boundaries, read the archived strain-split
  issue named above; when changing test ownership or coverage metadata, read
  `tests/integration/AGENTS.md`.
