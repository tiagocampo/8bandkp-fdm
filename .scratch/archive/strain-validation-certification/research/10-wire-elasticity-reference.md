# Wire elasticity reference

Date: 2026-08-22  
Scope: wayfinder ticket [10-wire-elasticity-reference](../issues/10-wire-elasticity-reference.md), read with [04-wire-pde-asymptotic-limit](../issues/04-wire-pde-asymptotic-limit.md).

## Executive conclusion

There is a reproducible reference route for a 2D-confined zinc-blende wire,
but the homogeneous `[001]` biaxial tensor is not the correct physical oracle
for the current wire boundary-value problem.

The closest primary reference is De Caro, Tapfer, and Giuffrida's analytical
Fourier-series treatment of `[100]` zinc-blende quantum-wire
heterostructures. It treats finite lateral dimensions, coherent lattice
matching along the wire, and zero stress at free sidewalls; it explicitly
predicts lateral strain relaxation and nonuniform band-edge potentials
near those surfaces ([Phys. Rev. B 54, 10575 (1996)](https://doi.org/10.1103/PhysRevB.54.10575)).
Their earlier wire treatment likewise finds that a `[001]` interface can still
relax to a lower-symmetry, non-tetragonal strain state
([Phys. Rev. B 51, 4381 (1995)](https://doi.org/10.1103/PhysRevB.51.4381)).

Therefore:

* The homogeneous `[001]` limit is valid for the repository's algebraic QW
  control, where two directions are coherently clamped and the third is
  traction-free. It is not valid as the asymptotic reference for a finite
  cross-section wire with free sidewalls and only an imposed axial mismatch.
* A full wire certificate is possible, but only after matching a continuum
  reference's geometry, elastic constants, interface condition, axial
  constraint, and free-surface traction condition. A wide-core refinement
  ladder by itself is numerical evidence, not an independent physical
  reference.
* A no-go conclusion is warranted for promoting the current homogeneous
  `[001]` comparison to physical wire certification. It is not a no-go for
  wire elasticity certification in general: the cited analytical/FEM models
  provide a feasible follow-up fixture.

## What the repository actually solves

The implementation audit is based on
[`src/physics/strain_pde.f90`](../../../src/physics/strain_pde.f90) and
[`src/physics/strain_solver.f90`](../../../src/physics/strain_solver.f90).
The wire path:

1. fixes `eps_xx` pointwise to
   `(a0_ref - a0_material) / a0_material`;
2. solves only two in-plane displacements, `u_y` and `u_z`, on the cross
   section;
3. uses local cubic `C11`, `C12`, and `C44`, arithmetic face averages, and
   face-fraction weights at material boundaries;
4. drives the in-plane equations with gradients of `C12 * eps_xx`;
5. sets outside faces to zero flux in the stencil and recovers only
   `eps_yy`, `eps_zz`, and `eps_yz` from displacement derivatives; and
6. passes `eps_xy = eps_xz = 0` to the Bir--Pikus scalar even though those
   components are not part of the wire result type.

The source is a reasonable finite-difference plane-strain approximation, but
the physical boundary contract is narrower than the documentation implies.
Dropping the outside-face displacement flux is not, in general, equivalent to
the full traction condition `sigma . n = 0` when a prestrain/eigenstress
`C12 * eps_xx` is present. The implementation also does not export the
displacement, stress, or a Navier--Cauchy residual, so `strain.dat` alone
cannot certify interface traction, free-surface traction, or PDE equilibrium.

## The two homogeneous limits are different problems

For cubic elasticity aligned with the crystallographic axes, the strain energy
and the three independent stiffnesses `C11`, `C12`, and `C44` are given in the
continuum nanowire formulation of Grönqvist et al. ([J. Appl. Phys. 106,
053508 (2009)](https://doi.org/10.1063/1.3207838), [open manuscript](https://arxiv.org/abs/1006.0391)).
The following two uniform solutions follow directly from the corresponding
Hooke-law stress equations and are useful independent controls.

### Clamped `[001]` biaxial/QW control

With two in-plane directions coherently clamped to `f` and the normal surface
traction-free,

```text
eps_xx = eps_yy = f
eps_zz = -2*C12/C11 * f
eps_xy = eps_xz = eps_yz = 0.
```

This is exactly the algebraic relation implemented by `compute_strain_qw`.
It is the appropriate thin-film/QW control when the substrate or surrounding
structure imposes both in-plane lattice constants. It is not the free-wire
sidewall problem.

### Fixed-axial, free-transverse homogeneous wire control

For a homogeneous wire with prescribed axial strain `eps_xx = f`, no shear,
and traction-free transverse faces (`sigma_yy = sigma_zz = sigma_yz = 0`),
symmetry gives

```text
eps_yy = eps_zz = -C12/(C11 + C12) * f
eps_yz = 0.
```

If the wire is free also in the axial direction, `f` is not prescribed: the
unknown common axial lattice parameter must instead be selected by zero total
axial force. That global axial-force minimization is explicit in the
infinite-wire continuum model of Grönqvist et al. (their open manuscript,
Sec. II.3.2), and is also part of the free-wire modeling distinction in
De Caro et al. The repository currently fixes `eps_xx` locally and does not
solve this global axial degree of freedom.

The two controls are not interchangeable. For the repository's InAs/GaAs
parameters (`C11=832.9`, `C12=452.6`, `a0(InAs)=6.0583`,
`a0(GaAs)=5.65325`), the mismatch is `f=-0.0668587`. The analytic values are:

| control | `eps_xx` | `eps_yy` | `eps_zz` | `Tr(eps)` |
|---|---:|---:|---:|---:|
| fixed-axial/free-transverse wire | -0.0668587 | +0.0235397 | +0.0235397 | -0.0197794 |
| clamped `[001]` biaxial/QW | -0.0668587 | -0.0668587 | +0.0726624 | -0.0610550 |

These numbers are an analytical illustration, not a claim that the
heterogeneous finite-core route has a uniform solution. They show why a
wide-core run with free sidewalls cannot be judged against the QW tensor by
default. In the same local Bir--Pikus convention, the illustrative InAs
conduction shift is `+0.1005 eV` for the free-transverse control versus
`+0.3102 eV` for the QW control; the HH--LH splitting is `0.0814 eV` versus
`0.2511 eV`. A numerical pass against the wrong tensor would certify the wrong
physics.

## What external models can reference

| Reference | What it supplies | Fit to this repository |
|---|---|---|
| De Caro, Tapfer & Giuffrida, PRB 54 (1996) | Analytical Fourier-series strain/stress fields for `[100]` zinc-blende quantum-wire heterostructures with finite lateral size and zero stress at free surfaces; includes confinement-potential consequences. | Best starting point for a rectangular/symmetric `[100]` wire fixture. Must match the paper's lateral geometry, coherence rule, and axial constraint. |
| De Caro & Tapfer, PRB 51 (1995) | Energy-minimized wire strain with coherent matching only along the wire; finite lateral relaxation; lower-symmetry strain even for `[001]` interface orientation. | Directly supports rejecting a universal tetragonal/biaxial wire oracle. |
| Grönqvist et al., JAP 106 (2009) | Heterogeneous zinc-blende core-shell elasticity with distinct stiffnesses, infinite-wire 2D reduction, free-wire FEM, and VFF comparison. The published model retains full 3D strain components and determines the free axial state by total-force minimization. | Strong continuum/atomistic cross-check, but their worked orientation is `[111]`, not the repository's `[100]`-like axis. |
| Ferrand & Cibert, EPJ Appl. Phys. 67 (2014) | Analytical anisotropic core-shell solutions including different stiffness constants, with a specific `[001]` cubic-wire treatment. | Reproducible restricted fixture for a circular/coaxial core-shell; not a universal oracle for arbitrary cut-cell regions. ([paper](https://doi.org/10.1051/epjap/2014140156), [open manuscript](https://arxiv.org/abs/1403.3826)) |
| Garigapati & Lind, JAP 133 (2023) | `[100]` infinite-wire FEM with no external surface forces, free nanowire/substrate surfaces, inhomogeneous strain, width dependence, and 8-band band-edge/effective-mass consequences. | Strong orientation/observable precedent. It reports axial strain fixed by mismatch and transverse relaxation toward free surfaces, not QW biaxial strain. ([paper](https://doi.org/10.1063/5.0133229)) |
| Han, Pan & Albrecht, WIT 42 (2006) | Boundary-element InAs/GaAs quantum-wire fields with inhomogeneous elastic constants; reports material-model differences of order 10% in the test system. | Useful InAs/GaAs corroboration, but use as a secondary cross-check rather than the sole certification oracle. ([paper](https://doi.org/10.2495/BEM060131)) |

The two published `[100]` wire papers are enough to establish the physical
boundary distinction. The FEM/VFF and analytic core-shell papers show that a
heterogeneous reference is feasible, but they do not justify importing one
percentage tolerance into a different shape, interface, or axial constraint.

## Independently referenceable observables

### Elasticity observables

For a matched reference fixture, report these separately for the core,
barrier, and a whole-cross-section area weighting:

* component means, RMS values, and extrema/percentiles for every stored tensor
  component (`eps_xx`, `eps_yy`, `eps_zz`, `eps_yz`);
* `Tr(eps)`, the biaxial scalar
  `eps_zz - 0.5*(eps_xx + eps_yy)`, and the in-plane anisotropy
  `eps_xx - eps_yy`;
* the shear norm and the spatial profile along symmetry axes or center-to-
  surface lines;
* displacement continuity and traction continuity at each coherent material
  interface;
* the surface traction norm on the free boundary; and
* the total axial force, if the reference is a free infinite wire rather than
  an axially prescribed wire.

The last three are not recoverable as a defensible PDE certificate from the
current `strain_result` alone. They require exporting displacement or the full
stress tensor, including the prestrain convention. A normalized equilibrium
residual, for example

```text
rho = || div(sigma) ||_2 / (C_ref * |f| / L)
```

is an appropriate numerical gate only after `sigma`, the domain length scale
`L`, and the actual discrete residual are made observable. A finite tensor
file without `rho` is a field comparison, not a PDE residual check.

### Bir--Pikus observables

The primary Bir--Pikus theory and the repository's own single-source-of-truth
implementation agree on the useful local observables. Pikus and Bir introduced
the strain coupling in the original work ([Phys. Rev. Lett. 6, 103
(1961)](https://doi.org/10.1103/PhysRevLett.6.103)); the repository evaluates
the modern cubic form in `compute_bp_scalar`.

For each matched tensor field, compare:

* hydrostatic conduction shift `delta_Ec = ac * Tr(eps)`;
* `delta_EHH`, `delta_ELH`, and `delta_ESO`;
* `HH-LH = delta_EHH - delta_ELH = 2*Q` only when the off-diagonal
  couplings do not mix the edge subspace;
* `QT2_eps = 2*Q` in the repository's convention;
* `R_eps` from in-plane anisotropy/shear and `S_eps` from shear components;
* core- or mode-weighted band-edge shifts and the strain-induced gap shift,
  with HH/LH/CB identity obtained from band character, not sorted energy;
  and
* for a full 8-band comparison, the first CB/VB subband energies and their
  wavefunction localization/character, as done in the wire 8-band literature.

The cubic Bir--Pikus decomposition into hydrostatic (`P`), biaxial (`Q`),
in-plane anisotropy (`R`), and shear (`S`) terms is written explicitly in
the primary 2025 strain-tuning analysis ([Nature Communications article,
Eqs. 1--6](https://www.nature.com/articles/s41467-025-60403-2)). The external
reference is useful for observable meaning; comparisons must preserve the
repository's sign convention in `compute_bp_scalar`, not copy a different
`P/Q` sign convention from a paper.

The local paper by Garigapati and Lind is especially relevant for energy
observables: it solves an infinite `[100]` nanowire in 2D, reports transverse
strain relaxation toward free surfaces, and compares strained/unstrained
`E_c1`, `E_v1`, band gaps, effective masses, and width dependence. It also
shows that a wider wire can become quasi-2D while retaining a geometry- and
boundary-dependent strain profile; this is not evidence that every wide wire
converges to the QW tensor.

## Tolerance policy

No defensible universal `60%` or `15%` wire tolerance follows from the cited
literature. The published values describe particular geometries and models;
the roughly 10% inhomogeneous-versus-inclusion difference reported by Han et
al. is a model discrepancy, not an acceptance tolerance.

Use fixture-specific tolerances instead:

1. **Analytical homogeneous control:** compare the full tensor in absolute
   strain units. Set the pass tolerance from the solver residual and the last
   two grid refinements; use an absolute floor for components whose reference
   value is zero. Do not use a relative error against zero.
2. **Analytical core-shell or Fourier reference:** sample the same coordinates
   or the same area bins, and set each component's tolerance to the larger of
   the independent reference's stated/numerical uncertainty and a small
   multiple of the repository's own refinement difference. Record the actual
   values in the evidence ledger.
3. **Bir--Pikus fields:** once the tensor tolerance is fixed, propagate it
   through the local `compute_bp_scalar` formula; also compare the directly
   computed `delta_E*`, `R_eps`, `S_eps`, and `QT2_eps` rather than accepting
   only a sign. For edge energies, use an absolute eV/meV tolerance derived
   from matched unstrained/strained eigensolver convergence and the external
   continuum reference.
4. **Finite-core production profiles:** without a boundary-matched external
   field, retain `benchmark-only` or `expected-rejection`. A grid/domain ladder
   can certify numerical stability, but it cannot turn an unreferenced profile
   into a physical truth.

## Decision for ticket 10

The homogeneous `[001]` biaxial limit is a valid QW/film control and a valid
unit-level Bir--Pikus algebra control. It is not a valid physical asymptote for
the current free-boundary wire route. The wire physical-publicability claim
should remain blocked/benchmark-only unless a fixture is changed or a
boundary-matched reference is added.

The minimum future certification fixture is one of:

* a `[100]` rectangular wire matching De Caro et al.'s Fourier geometry,
  free-sidewall traction, coherent axial condition, and material profile; or
* a restricted `[001]` circular/coaxial core-shell case matching Ferrand &
  Cibert's analytical solution.

Either route must expose enough data for component-wise tensor comparison,
interface/free-surface traction or an equivalent continuum residual, and
character-tracked Bir--Pikus edge shifts. Until then, no source or test change
should promote the existing wide-core result to a physical certification.

## References

1. L. De Caro, L. Tapfer, and A. Giuffrida, “Finite-size effects in
   one-dimensional strained semiconductor heterostructures,” *Phys. Rev. B*
   **54**, 10575 (1996). [DOI](https://doi.org/10.1103/PhysRevB.54.10575)
2. L. De Caro and L. Tapfer, “Strain and piezoelectric fields in arbitrarily
   oriented semiconductor heterostructures. II. Quantum wires,” *Phys. Rev. B*
   **51**, 4381 (1995). [DOI](https://doi.org/10.1103/PhysRevB.51.4381)
3. J. Grönqvist et al., “Strain in semiconductor core-shell nanowires,”
   *J. Appl. Phys.* **106**, 053508 (2009). [DOI](https://doi.org/10.1063/1.3207838),
   [open manuscript](https://arxiv.org/abs/1006.0391)
4. D. Ferrand and J. Cibert, “Strain in crystalline core-shell nanowires,”
   *Eur. Phys. J. Appl. Phys.* **67**, 30403 (2014).
   [DOI](https://doi.org/10.1051/epjap/2014140156),
   [open manuscript](https://arxiv.org/abs/1403.3826)
5. N. S. Garigapati and E. Lind, “8-band k.p modeling of strained
   InxGa1-xAs/InP heterostructure nanowires,” *J. Appl. Phys.* **133**, 015701
   (2023). [DOI](https://doi.org/10.1063/5.0133229)
6. G. E. Pikus and G. L. Bir, “Cyclotron and paramagnetic resonance in
   strained crystals,” *Phys. Rev. Lett.* **6**, 103 (1961).
   [DOI](https://doi.org/10.1103/PhysRevLett.6.103)
7. I. Vurgaftman, J. R. Meyer, and L. R. Ram-Mohan, “Band parameters for III-V
   compound semiconductors and their alloys,” *J. Appl. Phys.* **89**, 5815
   (2001). [DOI](https://doi.org/10.1063/1.1368156)
8. F. Han, E. Pan, and J. D. Albrecht, “Boundary element analysis of strain
   fields in InAs/GaAs quantum wire structures,” *WIT Transactions on
   Modelling and Simulation* **42** (2006).
   [DOI](https://doi.org/10.2495/BEM060131)
