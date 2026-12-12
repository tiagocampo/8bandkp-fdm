Type: research
Status: resolved
Parent: ../map.md
Blocked by: 04

## Question

Can a high-trust primary source or reproducible continuum/analytical model
provide the expected strain tensor and band-edge response for the repository's
2D-confined wire problem: axial lattice-mismatch strain, heterogeneous
zinc-blende elastic constants, the current material-interface treatment, and
the current free-boundary conditions?

The result must identify which tensor statistics and Bir–Pikus observables are
referenceable, the applicable geometry/asymptotic regime, and a defensible
fixture-specific tolerance. If no matching reference exists, record the
no-go conclusion and the exact boundary between numerical certification and
benchmark-only evidence.

## Answer

Primary references do exist, but none supports using the homogeneous `[001]`
biaxial tensor as the physical oracle for the current free-sidewall wire
route. De Caro–Tapfer's `[100]` quantum-wire Fourier model is the closest
boundary-matched analytical reference; Grönqvist et al. and Ferrand–Cibert
provide heterogeneous continuum/FEM and restricted `[001]` core-shell
references. The current solver fixes local axial mismatch, solves only two
transverse displacements, omits the eigenstress contribution from its
outer-face flux condition, and exports no displacement/stress residual.

The valid QW `[001]` control is distinct from the fixed-axial/free-transverse
homogeneous wire control. Referenceable observables are component-wise tensor
statistics, hydrostatic/biaxial/shear invariants, interface/free-surface
traction or an exported equilibrium residual, and character-tracked
Bir–Pikus edge shifts. Tolerances must come from the matched reference and
grid/refinement uncertainty; the existing broad percentage gates are not
physical tolerances. Keep the current finite-core wire result
`benchmark-only`/`expected-rejection` until a boundary-matched fixture is
selected. Detailed findings and citations: [10-wire-elasticity-reference.md](../research/10-wire-elasticity-reference.md).
