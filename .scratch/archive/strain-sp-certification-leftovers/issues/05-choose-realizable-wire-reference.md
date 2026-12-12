# Choose a realizable physical wire-strain reference

Type: grilling
Status: resolved
Parent: ../map.md
Blocked by:

## Question

Which like-for-like reference route should replace the rejected assumption
that the De Caro–Tapfer worked example is an InAs/GaAs finite rectangular
core-shell fixture?

Choose between reproducing the paper's periodic GaAs/In0.2Ga0.8As strip with
one infinite transverse direction, or selecting an independent elasticity
reference that matches the repository's finite two-dimensional InAs/GaAs
cross-section. Fix the exact material profile, dimensions, axial condition,
free-surface/interface conditions, reference-to-repository axis map,
machine-readable tensor/stress payload, uncertainty, and character-tracked
energy observables. The route must support independently recomputable
equilibrium and boundary-traction residuals; no current wire row may be
promoted by a geometry or boundary-condition analogy.

## Answer

Reproduce the De Caro–Tapfer analytical strip as a separate physical wire
fixture. This fixture does not validate the repository's existing finite
InAs/GaAs disk-in-square cross-section, whose evidence row remains
`expected-rejection`.

The selected published case is the `[001]` finite-width variant with
`t = 10 nm`: periodic `[100]` layers containing `9 nm` GaAs and `2.3 nm`
In0.2Ga0.8As per `11.3 nm` period, one finite transverse direction, and one
infinite wire direction. Use the paper's averaged elastic constants as
fixture-local reference data rather than adding or changing repository
material parameters. The right-handed reference map is
`x_repo = x_ref`, `y_repo = z_ref`, `z_repo = -y_ref`.

The production comparison must use periodic conditions along `x_repo`, zero
total traction on the two finite `y_repo` surfaces, coherent periodic layer
interfaces, and plane strain along `z_repo`. The approved implementation seam
is a narrowly internal boundary mode used by the checked-in certification
fixture; it must reuse the production strain assembly and must not add a
public TOML field or promise general periodic-wire support.

Independently evaluate the paper's Appendix-A Fourier formulas in a small
checked-in Python/NumPy oracle. Reproduce the stated 40-term Lanczos series
and estimate reference uncertainty with a higher-order truncation check. The
machine-readable payload must preserve coordinates, material labels, axis and
sign conventions, full strain and stress tensors, enough displacement or
stress provenance to recompute normalized equilibrium and free-surface
traction residuals, Fourier/truncation metadata, and the production grid
refinement ladder. Component tolerances are the larger of oracle truncation
uncertainty and production refinement uncertainty, with absolute floors for
zero-valued components.

For energy evidence, compare production-strain and analytical-reference
tensors through the same repository Hamiltonian and track, at minimum, the
lowest CB-leading Kramers doublet, highest VB-leading Kramers doublet, and
their gap shift using eigensubspace overlap plus band character. Expand the
state window only if either required identity is absent or ambiguous.

The user explicitly approved the narrowly scoped high-risk boundary-mode
change. `t = 50 nm`, the `[011]` variant, a general periodic-wire product
feature, repository material-database changes, and promotion of the current
InAs/GaAs row are not part of this first certificate.
