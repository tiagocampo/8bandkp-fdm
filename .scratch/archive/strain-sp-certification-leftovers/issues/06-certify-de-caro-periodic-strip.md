# Certify the De Caro–Tapfer periodic strip fixture

Type: task
Status: resolved
Parent: ../map.md
Blocked by: 05

## Question

Can the selected De Caro–Tapfer `[001]`, `t = 10 nm` periodic
GaAs/In0.2Ga0.8As strip satisfy the full physical-publication contract through
the production strain assembly and an independently recomputable Appendix-A
Fourier oracle?

Implement only the approved fixture-internal periodic-`x_repo`, free-`y_repo`,
plane-strain-`z_repo` seam; do not add a public TOML field or general
periodic-wire feature. Preserve the exact `9 nm`/`2.3 nm` layer profile,
`11.3 nm` period, paper-averaged fixture constants, and right-handed map
`x_repo = x_ref`, `y_repo = z_ref`, `z_repo = -y_ref`.

Check in the minimal Python/NumPy Appendix-A evaluator and generated payload.
Require converged Fourier truncation and production grid refinement, complete
strain/stress and provenance fields, independently recomputed normalized
equilibrium and free-surface total-traction residuals, component-wise tensor
agreement with absolute floors at reference zeroes, Hamiltonian Hermiticity,
finite complete eigenpairs, and overlap-plus-character tracking of the lowest
CB-leading and highest VB-leading Kramers doublets and their gap shift.

Publish a new physical evidence row only if every gate passes. Keep the
existing finite InAs/GaAs disk-in-square row `expected-rejection` regardless
of this fixture's result.

## Answer

No certificate can be published from the approved periodic-boundary seam
alone. The primary paper's Appendix defines the constitutive split
`eps_total = eps_elastic - eps_composition I` (Eq. A3) and imposes zero
elastic strain along the infinite reference-`y` direction. Under the approved
axis map this requires `eps_zz_repo_total = -eps_composition`, while stress
and traction must be assembled from `eps_elastic = eps_total +
eps_composition I`.

The current production wire PDE instead treats
`(a0_ref - a0) / a0` as a prescribed elastic `eps_zz` source and assembles
`-d(C12*eps_zz)/dx` / `-d(C12*eps_zz)/dy`. Periodic wrapping would therefore
leave the volumetric compositional eigenstress and its free-surface traction
terms absent. It could pass a periodicity test while disagreeing with the
paper's stress field, Eq. A1, and tensor field, Eq. A4. This is a model
semantics mismatch, not a tolerance or grid-refinement issue.

The finding was checked against De Caro, Tapfer, and Giuffrida, “Finite-size
effects in one-dimensional strained semiconductor heterostructures,” Phys.
Rev. B 54, 10575 (1996), DOI
[`10.1103/PhysRevB.54.10575`](https://doi.org/10.1103/PhysRevB.54.10575),
including the `[001]` specialization (`m` from Eq. 5 and `S=0`), the stated
`9 nm`/`2.3 nm`/`11.3 nm`/`10 nm` fixture, and the 40-term Lanczos treatment.

An exploratory optional-profile/periodic-wrap patch was removed after this
contradiction was identified. No production source, test, oracle payload, or
evidence row was retained or promoted. The finite InAs/GaAs row remains
`expected-rejection`. The route now continues through [Design the
De Caro–Tapfer compositional-eigenstrain seam](07-design-de-caro-eigenstrain-seam.md),
then [Certify the periodic strip with the approved eigenstrain
seam](08-certify-periodic-strip-eigenstrain.md).
