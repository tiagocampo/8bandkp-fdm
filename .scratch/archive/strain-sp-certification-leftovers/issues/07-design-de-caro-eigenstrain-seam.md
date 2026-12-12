# Design the De Caro–Tapfer compositional-eigenstrain seam

Type: grilling
Status: resolved
Parent: ../map.md
Blocked by:

## Question

What exact fixture-internal production interface and weak-form contract should
represent De Caro–Tapfer Eq. A3,
`eps_total = eps_elastic - eps_composition I`, while leaving the existing
finite-wire fixed-axial route unchanged?

Fix the sign and axis conventions, displacement unknowns, volumetric source
and free-surface traction terms, rigid-translation gauge, meaning of every
reported strain/stress component, and the minimal test/oracle contract. Keep
the seam private to certification: no public TOML field, general periodic-wire
feature, material-database change, or silent geometry detection.

## Answer

Approve one fixture-only extension of `compute_strain_wire`: optional
`eps_composition(:)` and `periodic_x` arguments, which must be supplied
together. When they are absent, the existing finite-wire fixed-axial path and
result stay unchanged. No TOML field, configuration type, material-database
entry, geometry inference, or general periodic-wire interface is added.

The selected paper/repository axis map remains
`x_repo = x_ref`, `y_repo = z_ref`, `z_repo = -y_ref`. The unknowns are the
compatible in-plane total-displacement components `u_x_repo` and `u_y_repo`.
With `c = eps_composition`, the reported total strain is

```text
eps_total_xx = d(u_x)/dx
eps_total_yy = d(u_y)/dy
eps_total_zz = -c
eps_total_xy = 0.5 * (d(u_x)/dy + d(u_y)/dx)
eps_total_xz = eps_total_yz = 0
```

This implements De Caro–Tapfer Eq. A3 exactly:
`eps_total = eps_elastic - c I`, so
`eps_elastic = eps_total + c I`. Bir–Pikus continues to consume total strain;
stress and traction use elastic strain. In particular,
`eps_elastic_zz = 0`, matching the paper's plane-deformation condition along
its infinite reference-`y` direction.

The production equation is the conservative weak equilibrium contract
`integral eps(v):C:eps_elastic = 0` for periodic test functions. Equivalently,
the compositional part is the volumetric eigenstress load
`-integral eps(v):C:(c I)`. Assemble the complete elastic stress through the
same face fluxes as the stiffness operator; do not retain the current
center-gradient `C12*eps_zz_fixed` source and bolt on boundary corrections.
Wrap every x-neighbor used by stiffness, mixed derivatives, composition
loading, and strain recovery. The two y surfaces are natural zero-total-
traction boundaries (`sigma_xy = sigma_yy = 0`); solution and traction are
periodic across x.

Remove the two rigid-translation null modes by pinning both displacement
components at the deterministic central active cell. This is a gauge only:
certificate quantities are strain and stress, and a cyclic-shift test must
show that moving the physical pin location leaves them invariant within solver
tolerance.

Fail closed unless the optional profile length is exactly `grid%npoints()`,
`nx >= 3`, the grid is a fully active rectangular strip with no cut cells, and
the composition profile has zero cell-weighted mean within a scale-aware
floating-point tolerance. A nonzero mean needs affine-periodic displacement
and is outside this certificate.

The minimum production checks are: omitted optionals reproduce the finite-wire
result; a homogeneous periodic strip with a zero-mean sinusoidal composition
profile matches a manufactured strain/stress solution and zero free-y
traction; and a cyclic shift changes the physical gauge point without changing
the unshifted strain field. Add no broader periodic-wire test matrix.

Keep the Appendix-A oracle as an independent Python/NumPy certificate tool. It
may share documented fixture inputs only, never production stencil helpers. It
must emit all six total-strain components, reconstructed elastic stresses,
Fourier-truncation convergence, and exact paper/repository axis provenance.
Production tolerances come from Fourier-truncation and grid-refinement
uncertainty, not convenience thresholds. The verifier reconstructs elastic
strain and stress from the reported total strain, composition profile, and
elastic constants; no displacement or stress result type is added.

Primary reference: De Caro, Tapfer, and Giuffrida, “Finite-size effects in
one-dimensional strained semiconductor heterostructures,” Phys. Rev. B 54,
10575 (1996), DOI
[`10.1103/PhysRevB.54.10575`](https://doi.org/10.1103/PhysRevB.54.10575),
especially Eqs. 8 and A1–A4. A local reading copy is at
`docs/papers/de-caro-tapfer-giuffrida-1996.pdf` (the directory is gitignored).
