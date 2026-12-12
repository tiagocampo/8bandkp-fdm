Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 10

## Question

Which boundary-matched reference fixture should become the repository's first
physical wire certificate: the `[100]` rectangular Fourier-series model of
De Caro et al., or the restricted `[001]` circular/coaxial core-shell model of
Ferrand and Cibert? Decide the axial constraint, geometry/material profile,
and minimum displacement/stress or residual artifact needed to compare the
existing solver without changing the Bir–Pikus or elastic-constant SSOTs.

## Answer

Select the De Caro–Tapfer `[100]` rectangular Fourier-series reference as the
repository's first wire reference fixture. It is the closer match to the
existing rectangular finite-cross-section route and explicitly represents
lateral relaxation at free sidewalls. The Ferrand–Cibert `[001]`
circular/coaxial core-shell solution remains a later secondary fixture, not a
substitute for the selected rectangular route.

The fixture contract is:

- symmetric finite rectangular InAs/GaAs core-shell profile, with the exact
  published dimensions and material regions recorded in fixture metadata;
- prescribed coherent axial mismatch, not global free-wire axial-force
  minimization, so the comparison is explicitly a fixed-axial reference;
- free transverse sidewalls and coherent material interfaces;
- an explicit permutation from the reference's `[100]` axis to the
  repository's physical wire convention (x-y cross-section, z propagation).
  A reference run without that axis map is not comparable.

The independent forensic audit found that `strain_pde.f90` is **incorrect as
implemented for the repository**. Its interior two-DOF stencil is reasonable
only in a private convention with axial x and transverse y-z. The active wire
route uses axial z and transverse x-y, but the result is inserted into
Bir–Pikus without rotation. The current code therefore maps the prescribed
axial strain to `eps_xx` instead of `eps_zz`, maps transverse shear to
`eps_yz` instead of `eps_xy`, and feeds the wrong tensor orientation to the
wire Hamiltonian (`strain_pde.f90:115-137, 277-285, 505-570`,
`strain_solver.f90:370-384`, `hamiltonian_wire.f90:1216-1251`).

The audit also confirmed a separate physical defect: zeroing outer face
coefficients (`strain_pde.f90:217-249`) imposes a displacement-flux-like
condition, not zero total traction for nonzero eigenstrain. In the homogeneous
fixed-axial limit, the correct transverse strain is
`-C12/(C11+C12)*eps_axial`; the current boundary treatment can return zero
transverse strain and nonzero surface stress. Cut-cell rows/recovery and
cross-derivative face weighting are likewise insufficient for a physical
traction certificate (`strain_pde.f90:172-180, 251-275, 505-570`).

The minimum acceptable evidence artifact is therefore not the current
`strain.dat` alone. It must contain the axis map, coordinates and material
labels, all six strain components or an equivalent complete tensor, component-
wise reference errors, character-tracked Bir–Pikus edge shifts, and an
independently recomputed normalized equilibrium/boundary-traction residual.
The displacement or full-stress source used to obtain that residual must be
preserved when the residual cannot be recomputed from the published tensor.

Decision: select the De Caro fixture, but keep every current wire strain row
`benchmark-only` or `expected-rejection`. No existing wire result may be
promoted to physical certification until the axis mapping, total-traction
boundary condition, cut-cell treatment, and residual observability are
resolved. This ticket changes no source, Bir–Pikus formula, elastic constant,
or SSOT.
