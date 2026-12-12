# Certify the repaired wire strain route

Type: task
Status: resolved
Parent: ../map.md
Blocked by:

## Question

Does the repaired x–y-cross-section, fixed-z-axial wire route satisfy the full
De Caro–Tapfer `[100]` rectangular reference contract strongly enough to
promote its wire evidence rows from `benchmark-only`?

Run one reproducible checked-in fixture with the archived right-handed axis
permutation and exact reference geometry/material metadata. Preserve evidence
for all six tensor components, stress or displacement provenance sufficient
to recompute normalized equilibrium and free-sidewall total-traction
residuals, grid/domain refinement, complete finite eigenpairs, physical
band-character identity, Bir–Pikus shifts, and Hamiltonian Hermiticity. Derive
tolerances from reference and refinement uncertainty. Promote only if every
gate passes; otherwise retain the current evidence status and resolve with the
specific measured blocker.

## Answer

Do not promote the repaired wire route. The checked-in
`wire_inas_gaas_strain_k0.toml` direct run is operationally healthy, but it is
not the De Caro–Tapfer reference problem and therefore cannot supply the
required physical certificate.

The primary paper's worked example is a `[100]` periodic
GaAs/In0.2Ga0.8As superlattice with layer thicknesses `a=9 nm` and `b=2.3 nm`
(`T=11.3 nm`), one finite lateral width `t=10 or 50 nm`, and the other
transverse direction infinite. It applies zero total stress at the finite-width
free surfaces, uses averaged elastic stiffnesses in the worked example, and
imposes a plane-deformation condition along the infinite wire direction. This
does not match the repository's finite 150 Å × 150 Å InAs/GaAs rectangular
core-shell, its two finite transverse directions, or its pointwise fixed axial
mismatch. The previously recorded axis permutation was consequently also
wrong for the paper's coordinate system.

Direct-run evidence, staged outside the repository:

- executable/config: `build/src/bandStructure` with
  `tests/regression/configs/wire_inas_gaas_strain_k0.toml`;
- resources/selection: `OMP_NUM_THREADS=4`, FEAST ENERGY, 30×30 grid,
  900 grid points, one `k_z=0` point, 12 requested states;
- result: 12 certified finite eigenpairs in two FEAST iterations; all 12 have
  finite band-character decompositions; `strain.dat` contains 900 finite data
  rows and all six tensor columns, with `Tr(eps)` spanning
  `[-0.04138686, 0.0401474]`;
- artifacts: `strain.dat`, `potential_profile.dat`, `eigenvalues.dat`,
  `parts.dat`, and 12 eigenfunction files;
- blocker: those artifacts contain no like-for-like sampled De Caro tensor and
  no displacement/stress provenance from which to recompute normalized
  equilibrium and boundary-traction residuals.

The publication row remains `expected_rejection`. Its metadata and focused
test now record the actual paper fixture and the mismatch explicitly. All
three focused checks pass: `strain_validation_wire`,
`strain_validation_evidence_matrix`, and
`strain_validation_wire_quantitative`.

Primary reference: [De Caro, Tapfer, and Giuffrida, Phys. Rev. B 54, 10575
(1996)](https://doi.org/10.1103/PhysRevB.54.10575).
