# Input Parameter Reference (`input.toml`)

Complete reference for every parameter accepted by the `input.toml` file, parsed by `src/io/input_parser.f90` using the `toml-f` library. Parameters are organized into TOML sections; sections are order-independent within the file.

**Config format:** Standard TOML (Tom's Obvious Minimal Language). Lines beginning with `#` are comments. Section presence enables optional physics blocks (no separate enable flags).

**Modes:** B = bulk (`confinement = "bulk"`), Q = quantum well (`confinement = "qw"`), W = wire (`confinement = "wire"`), L = Landau (`confinement = "landau"`), G = g-factor, S = self-consistent.

See `tests/regression/configs/` for canonical examples.

---

## 1. Top-Level Parameters

Required parameters that control the simulation mode and discretization.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `confinement` | string | (required) | `"bulk"`, `"qw"`, `"wire"`, `"landau"` | all | Simulation mode: `"bulk"` = 8x8 Hamiltonian, `"qw"` = 8NxN (1D confinement along z), `"wire"` = 2D confinement in x-y, `"landau"` = Landau levels with magnetic field. |
| `FDorder` | integer | `2` | 2, 4, 6, 8, 10 | Q W | Finite-difference stencil order. Higher orders give better accuracy but require more grid points. Grid must have >= `FDorder + 1` points. |
| `fd_step` | integer | `1` | >= 1 (bulk), >= 3 (QW) | B Q | Number of finite-difference grid points along the confinement direction. For bulk, set to any value (internally forced to 1). For wire/Landau, this key is not used; the grid is derived from the `[wire]` or `[landau]` section. |
| `which_band` | integer | `0` | 0, 1 | G | Band edge for g-factor calculation: 0 = conduction band, 1 = valence band. |
| `band_idx` | integer | `1` | >= 1 | G | Subband doublet index: 1 = ground state, 2 = first excited, etc. |

---

## 2. Wave Vector (`[wave_vector]`)

Controls the k-space sweep direction and range.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `mode` | string | `"k0"` | `"k0"`, `"kx"`, `"ky"`, `"kz"`, `"kxky"`, `"kpar"` | B Q W G S | Wave-vector direction for the k-sweep. `"k0"` means single-point calculation at Gamma. |
| `max` | float | `0.0` | >= 0 (1/A) | B Q W G S | Maximum wave-vector magnitude in inverse Angstroms. 0 for single-point. |
| `nsteps` | integer | `100` | >= 0; >= 3 for optical spectra | B Q W G S | Number of steps in the k-sweep. 0 or 1 is valid for a Gamma-point band calculation; `opticalProperties` requires at least 3 points. |
| `step` | float | `0.01` | > 0 (1/A) | B Q W G S | Wave-vector step size in inverse Angstroms. |

Example:
```toml
[wave_vector]
mode = "kx"
max = 0.1
nsteps = 21
```

---

## 3. Band Counts (`[bands]`)

Number of eigenvalues to compute in each band group.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `num_cb` | integer | `2` | >= 1 | B Q W G S | Number of conduction-band eigenvalues to compute. Must be even (each state is a spin doublet). Bulk: max 2. QW/wire: depends on system size. |
| `num_vb` | integer | `6` | >= 1 | B Q W G S | Number of valence-band eigenvalues to compute. Must be even. Bulk: max 6. QW/wire: depends on system size. |

The total eigenvalue count is `evnum = num_cb + num_vb`. For bulk, the Hamiltonian is 8x8 so the maximum is `num_cb=2`, `num_vb=6`.

Example:
```toml
[bands]
num_cb = 4
num_vb = 8
```

---

## 4. Material Layers (`[[material]]`) -- Bulk and QW

Material layers for bulk and QW simulations. Each layer is a TOML array-of-tables entry. The number of layers is inferred from the count of `[[material]]` entries (no explicit `numLayers` field).

For **bulk**, exactly one `[[material]]` entry is required (no `z_min`/`z_max`).

For **QW**, one or more entries define the layered structure. Every layer must
have `z_min < z_max`, and every later layer must lie within the first layer's
domain; this makes the first entry the complete simulation domain.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `name` | string | (required) | any valid material name | B Q | Material identifier from the parameter database (e.g. `GaAs`, `InAsW`, `Al30Ga70As`). |
| `z_min` | float | (required for QW) | any (A) | Q | Layer lower boundary in Angstroms. |
| `z_max` | float | (required for QW) | any (A) | Q | Layer upper boundary in Angstroms. |

**Last-layer-wins** convention: later material entries overwrite earlier ones at overlapping z-positions. Use the 2-layer pattern (barrier covers full domain, well overwrites center).

Example -- bulk:
```toml
[[material]]
name = "GaAs"
```

Example -- QW (GaAs well in AlGaAs barriers):
```toml
[[material]]
name = "Al30Ga70As"
z_min = -200
z_max = 200

[[material]]
name = "GaAs"
z_min = -50
z_max = 50
```

Example -- broken-gap InAs/GaSb (3-layer):
```toml
[[material]]
name = "AlSbW"
z_min = -250
z_max = 250

[[material]]
name = "GaSbW"
z_min = -135
z_max = 135

[[material]]
name = "InAsW"
z_min = -35
z_max = 35
```

---

## 5. Wire Geometry (`[wire]`) -- confinement = "wire"

Wire cross-section parameters. Only used when `confinement = "wire"`.

### `[wire]` grid parameters

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `nx` | integer | (required) | >= 3 | W | Number of grid points in the x direction. |
| `ny` | integer | (required) | >= 3 | W | Number of grid points in the y direction. |
| `dx` | float | (required) | > 0 (A) | W | Grid spacing in x (Angstroms). |
| `dy` | float | (required) | > 0 (A) | W | Grid spacing in y (Angstroms). |

### `[wire.geometry]` cross-section shape

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `shape` | string | (required) | `"rectangle"`, `"circle"`, `"hexagon"`, `"polygon"` | W | Cross-section shape. Determines which dimensional parameters are needed. |
| `width` | float | -- | > 0 (A) | W | Nominal width in x for `"rectangle"` shape. |
| `height` | float | -- | > 0 (A) | W | Nominal height in y for `"rectangle"` shape. |
| `radius` | float | -- | > 0 (A) | W | Radius for `"circle"` and `"hexagon"` shapes. |
| `vertices` | array of [x,y] pairs | -- | >= 3 vertices, nonzero signed area | W | Polygon vertices for `"polygon"` shape. Each vertex is `[x, y]` in Angstroms. |

For rectangular eight-band wires, all grid cells are active. The grid spans
`nx * dx` by `ny * dy`. Changing only `width` or `height` does not trim the grid.
To change the simulated cross section, adjust the grid counts or spacing
and keep the nominal dimensions consistent. The BHZ model uses `width`
directly for its thickness.

### `[[region]]` material regions

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `material` | string | (required) | any valid material name | W | Material for this region. |
| `inner` | float | (required) | >= 0 (A) | W | Inner radius/distance of the region in Angstroms. Regions may touch but must not overlap. |
| `outer` | float | (required) | > `inner` (A) | W | Outer radius/distance of the region in Angstroms. Regions may touch but must not overlap. At a shared boundary, the first-listed region owns the point because geometry assignment uses first-match semantics. |

Example -- rectangular wire with single region:
```toml
[wire]
nx = 21
ny = 21
dx = 3.0
dy = 3.0

[wire.geometry]
shape = "rectangle"
width = 63.0
height = 63.0

[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
```

Example -- circular core-shell wire:
```toml
[wire]
nx = 41
ny = 41
dx = 1.0
dy = 1.0

[wire.geometry]
shape = "circle"
radius = 20.0

[[region]]
material = "InAs"
inner = 0.0
outer = 10.0

[[region]]
material = "GaAs"
inner = 10.0
outer = 20.0
```

Example -- hexagonal wire:
```toml
[wire]
nx = 31
ny = 31
dx = 2.0
dy = 2.0

[wire.geometry]
shape = "hexagon"
radius = 30.0

[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0
```

---

## 6. Landau Levels (`[landau]`) -- confinement = "landau"

Landau level calculation parameters. Only used when `confinement = "landau"`.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `nx` | integer | `100` | >= 3 | L | Number of grid points in the confinement direction. |
| `width` | float | `2000.0` | > 0 (A) | L | Domain width in Angstroms. |
| `sweep` | string | `"ky"` | `"ky"`, `"kz"`, `"B"` | L | Sweep variable: `"ky"` = in-plane k, `"kz"` = out-of-plane k, `"B"` = magnetic field magnitude. |

Example:
```toml
[landau]
nx = 100
width = 2000.0
sweep = "B"
```

---

## 7. External Field (`[external_field]`)

Optional. Electric field applied to the structure. If the section is absent, no external field is applied.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `type` | string | `"EF"` | `"EF"` | B Q W G S | Field type. Currently only `"EF"` (electric field) is supported. |
| `value` | float | `0.0` | any (V/A) | B Q W G S | Electric field strength in V/Angstrom. |

Example:
```toml
[external_field]
type = "EF"
value = 0.070
```

---

## 8. Magnetic Field (`[b_field]`)

Optional. Magnetic field for Landau levels and Zeeman splitting. If the section is absent, B = 0.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `components` | 3 floats | `[0.0, 0.0, 0.0]` | any (T) | L W | Magnetic field components `[Bx, By, Bz]` in Tesla. |
| `g_factor` | float | `2.0` | > 0 | L | Lande g-factor for Landau level calculation. |

Example:
```toml
[b_field]
components = [0.0, 0.0, 5.0]
g_factor = 2.0
```

---

## 9. Strain (`[strain]`)

Optional. Enables strain calculation. If the section is absent, strain is not computed.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `reference` | string | -- | material name | Q W | Reference material for strain. Uses the lattice constant of this material as the unstrained reference. |
| `strain_substrate` | float | -- | > 0 (A) | B | Bulk strain: explicit substrate lattice constant in Angstroms. Must be specified inside the `[strain]` section. |
| `solver` | string | `"pardiso"` | `"pardiso"` | Q W | Strain solver backend. Currently only PARDISO direct solver is supported. |
| `piezoelectric` | boolean | `false` | `true`/`false` | Q W | Include piezoelectric polarization in the strain calculation. |

Example -- QW strain with substrate reference:
```toml
[strain]
reference = "GaAs"
```

Example -- bulk strain with explicit lattice constant:
```toml
[strain]
strain_substrate = 5.869
```

---

## 10. Self-Consistent Schrodinger-Poisson (`[sc]`)

Optional. Enables the self-consistent loop. If the section is absent, no SC calculation is performed.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `max_iterations` | integer | `100` | >= 1 | Q S | Maximum number of SC iterations. |
| `tolerance` | float | `1.0e-6` | > 0 (eV) | S | Convergence threshold: maximum absolute change in electrostatic potential (infinity norm) in eV. |
| `mixing_alpha` | float | `0.3` | (0, 1] | S | Linear mixing parameter for the initial warm-up phase before DIIS kicks in. Smaller values are more stable but slower. |
| `diis_history` | integer | `7` | >= 0 | S | Number of previous iterations stored for DIIS/Pulay acceleration. 0 or 1 uses linear mixing only. |
| `temperature` | float | `300.0` | >= 0 (K) | S | Temperature for Fermi-Dirac statistics. |
| `fermi_mode` | string | `"charge_neutrality"` | `"charge_neutrality"`, `"fixed"` | S | Fermi level determination: `"charge_neutrality"` finds the Fermi level automatically, `"fixed"` uses the `fermi_level` value. |
| `fermi_level` | float | `0.0` | any (eV) | S | Fixed Fermi level in eV. Only used when `fermi_mode = "fixed"`. |
| `num_kpar` | integer | `201` | >= 3 | S | Requested in-plane wave-vector sampling points for charge density integration. Even requests are reduced to the next lower odd count while retaining both endpoints for Simpson's rule. |
| `kpar_max` | float | `0.0` | >= 0 (1/A) | S | Maximum in-plane wave-vector. 0 = automatic determination. |
| `bc_type` | string | `"DD"` | `"DD"`, `"DN"`, `"ND"`, `"NN"` | S | Poisson boundary condition type: D = Dirichlet, N = Neumann. |
| `bc_left` | float | `0.0` | any (eV) | S | Left boundary potential in eV (Dirichlet). |
| `bc_right` | float | `0.0` | any (eV) | S | Right boundary potential in eV (Dirichlet for `"DD"`). |

Example:
```toml
[sc]
max_iterations = 50
tolerance = 1.0e-6
mixing_alpha = 0.3
diis_history = 7
temperature = 300.0
fermi_mode = "charge_neutrality"
num_kpar = 41
kpar_max = 0.2
bc_type = "DD"
bc_left = 0.0
bc_right = 0.0
```

---

## 11. Doping (`[[doping]]`)

Optional. Per-layer doping specifications for self-consistent calculations. Each entry is a TOML array-of-tables. Used with `[sc]`.

### Uniform doping

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `ND` | float | `0.0` | >= 0 (cm^-3) | S | Donor concentration (n-type). |
| `NA` | float | `0.0` | >= 0 (cm^-3) | S | Acceptor concentration (p-type). |

### Delta doping

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `type` | string | `"uniform"` | `"uniform"`, `"delta"` | S | Doping profile type. `"delta"` activates delta-function doping. |
| `NS` | float | -- | >= 0 (cm^-2) | S | Sheet doping density for delta doping. |
| `fwhm` | float | -- | > 0 (A) | S | Full width at half maximum of the Gaussian smearing for delta doping. |
| `pos` | float | -- | any (A) | S | Position of the delta doping peak in Angstroms. |

Example -- uniform per-layer doping:
```toml
[[doping]]
ND = 0.0
NA = 0.0

[[doping]]
ND = 5.0e18
NA = 0.0
```

Example -- delta doping:
```toml
[[doping]]
type = "delta"
NS = 5.0
fwhm = 10.0
pos = 0.0
```

---

## 12. Topological Analysis (`[topology]`)

Use distinct, nonempty filenames of at most 64 bytes without directory separators, control characters, or the special names `.` and `..`.

Optional. Enables topological invariant computation. If the section is absent, no topological analysis is performed.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `mode` | string | `"qhe"` | `"qhe"`, `"qshe"`, `"bdg"`, `"spectral"`, `"conductance"`, `"sweep"` | all | Topological mode: `"qhe"` = Chern number, `"qshe"` = Z2 invariant, `"bdg"` = Majorana modes, `"spectral"` = spectral function, `"conductance"` = conductance, `"sweep"` = phase diagram. |
| `phase_diagram_file` | string | `z2_phase_diagram.dat` | filename | BdG | Phase diagram under `output/`. |
| `slim_pfaffian_witness_file` | string | `wire_slim_pfaffian_witness.dat` | filename | BdG | Pfaffian witness under `output/`. |
| `compute_chern` | boolean | `false` | `true`/`false` | all | Compute Chern number via Berry curvature integration. |
| `compute_hall` | boolean | `false` | `true`/`false` | all | Compute Hall conductance. |
| `qwz_u` | float | `0.0` | any (eV) | QHE | QWZ model mass parameter for Chern number computation. |
| `bhz_M` | float | `10.0` | any (eV) | all | BHZ model mass parameter for Z2/gap sweep computation. |
| `compute_z2` | boolean | `false` | `true`/`false` | all | Compute Z2 invariant. |
| `z2_method` | string | `"auto"` | `"auto"`, `"gap"`, `"parity"` | all | Z2 computation method. `"auto"` selects based on geometry. |
| `extract_edge_states` | boolean | `false` | `true`/`false` | W | Extract edge state energies and localization length. |
| `edge_E_window` | float | `0.01` | > 0 (eV) | W | Energy window for edge state detection. |
| `compute_ldos` | boolean | `false` | `true`/`false` | W | Compute local density of states via complex PARDISO. |
| `ldos_eta` | float | `0.001` | > 0 (eV) | W | Lorentzian broadening for LDOS. |
| `ldos_E_range` | 2 floats | `[-0.1, 0.1]` | any (eV) | W | Energy range for LDOS computation. |
| `ldos_num_E` | integer | `200` | >= 1 | W | Number of energy points for LDOS. |

### Gap sweep sub-section

Nested under `[topology]` when `mode = "sweep"`:

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `compute_gap_sweep` | boolean | `false` | `true`/`false` | B/Q/W | Enable gap sweep phase diagram. |
| `gap_sweep_B_min` | float | `0.0` | >= 0 (T) | W/Q | Minimum magnetic field for gap sweep. |
| `gap_sweep_B_max` | float | `1.0` | >= `gap_sweep_B_min` (T) | W/Q | Maximum magnetic field for gap sweep. |
| `gap_sweep_nB` | integer | `20` | >= 1 | W/Q | Number of B-field points in gap sweep. |
| `gap_sweep_mu` | 3 values | `[0.0, 0.01, 20]` | `[min, max, npts]` (eV) | W/Q | Chemical-potential sweep grid. |
| `sweep_model` | string | `"bhz_analytic"` | `"bhz_analytic"`, `"wire_bdg"`, `"qw_fukane"` | B/Q/W | Gap sweep evaluator. |

### Spectral sub-section

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `compute_spectral` | boolean | `false` | `true`/`false` | B/Q/W | Compute spectral function. |
| `spectral_k_grid` | 3 values | `[-0.1, 0.1, 100]` | `[k_min, k_max, nk]` (1/A) | B/Q/W | Wave-vector grid for spectral function. |
| `spectral_E_grid` | 4 values | `[-0.05, 0.05, 200, 0.001]` | `[E_min, E_max, nE, eta]` (eV) | B/Q/W | Energy grid and Lorentzian width. |

For a QW spectral sweep, `wave_vector.mode = "ky"` uses `(kx,ky)=(0,k)`
and `"kxky"` uses `(k,k)`; other modes currently use `(k,0)`. The
confinement direction remains real space. This describes the spectral
function only, not angular optical integration.

### Conductance sub-section

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `compute_conductance` | boolean | `false` | `true`/`false` | B/Q/W | Compute conductance. |
| `conductance_method` | string | `"kubo_chern"` | `"kubo_chern"`, `"kubo_berry"`, `"landauer"` | B/Q/W | Conductance method. |
| `berry_nk` | integer | `50` | >= 2 | B/Q | Kubo Berry grid size. |
| `landauer_energy` | float | `0.0` | any (eV) | W | Energy for Landauer helper. |

### Output files

| File | Condition | Columns | Description |
|---|---|---|---|
| `topology_result.dat` | `[topology]` present | header + data | Topological invariants, conductance, min gap, Majorana count. |
| `spectral_function.dat` | `mode = "spectral"` | `k(1/AA) E(eV) A(k,E)` | Spectral function heatmap. |
| `z2_phase_diagram.dat` | `mode = "sweep"` | `B(T) mu(eV) z2 gap(eV)` | Z2/gap sweep results. |
| `z2_transitions.dat` | `mode = "sweep"` | `B(T) mu(eV)` | Detected transition midpoints. |

Example -- QHE Chern number:
```toml
[topology]
mode = "qhe"
compute_chern = true
compute_hall = true
```

Example -- BdG Majorana modes:
```toml
[topology]
mode = "bdg"
extract_edge_states = true
edge_E_window = 0.01
```

---

## 13. BdG Parameters (`[bdg]`)

Optional. Bogoliubov-de Gennes parameters for topological superconductor / Majorana analysis. Used with `topology.mode = "bdg"`.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `mu` | float | `0.0` | any (eV) | Q W | Chemical potential in eV. |
| `delta_0` | float | `0.0` | >= 0 (eV) | Q W | s-wave superconducting gap amplitude in eV. |
| `g_factor` | float | `2.0` | > 0 | Q W | Lande g-factor for Zeeman splitting. |
| `B_vec` | 3 floats | `[0.0, 0.0, 0.0]` | any (T) | Q W | Magnetic field `[Bx, By, Bz]` for Zeeman splitting in Tesla. |
| `gauge` | string | `"landau_x"` | `"landau_x"`, `"landau_z"`, `"zeeman"` | W | Gauge choice for magnetic field coupling. |
| `kz` | float | `0.0` | any (1/A) | Q W | Wire momentum along z. In the dense QW BdG calculation this sets in-plane kx, with ky = 0. The electron and hole blocks use opposite momenta. |
| `nk_par` | integer | `1` | >= 1 | W | Number of uniform free-direction Bloch wave-vector points used by the wire BdG Pfaffian sweep. `1` preserves the fixed-`kz` path; values > 1 enable the strict S1xS2 product. |
| `k_par_min` | float | `0.0` | any (1/A) | W | Lower endpoint of the uniform free-direction Bloch grid when `nk_par > 1`. |
| `k_par_max` | float | `0.0` | any (1/A) | W | Upper endpoint of the uniform free-direction Bloch grid when `nk_par > 1`; it must exceed `k_par_min`. |
| `self_consistent` | boolean | `false` | `true`/`false` | W | Enable self-consistent gap computation (future). |
| `B_sweep` | 3 floats | -- | `[min, max, step]` (T) | W | B-field sweep parameters for phase diagram. |

Example:
```toml
[bdg]
mu = 0.0
delta_0 = 0.001
g_factor = 2.0
B_vec = [0.0, 0.0, 0.0]
gauge = "landau_x"
B_sweep = [0.5, 10.0, 0.5]
```

---

## 14. Optical Spectra (`[optics]`)

Optional. Enables optical spectra calculation. If the section is absent, no optical calculation is performed.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `linewidth_lorentzian` | float | `0.030` | >= 0 (eV) | Q W | Lorentzian FWHM linewidth for homogeneous broadening. |
| `linewidth_gaussian` | float | `0.005` | >= 0 (eV) | Q W | Gaussian FWHM linewidth for inhomogeneous broadening. |
| `refractive_index` | float | `3.3` | > 0 | Q W | Background refractive index used in the prefactor. |
| `E_min` | float | `0.5` | < `E_max` (eV) | Q W | Minimum photon energy in the spectral grid. |
| `E_max` | float | `2.0` | > `E_min` (eV) | Q W | Maximum photon energy in the spectral grid. |
| `num_energy_points` | integer | `200` | >= 2 | Q W | Number of energy grid points. |
| `temperature` | float | `300.0` | >= 0 (K); > 0 for gain | Q W | Temperature for Fermi-Dirac occupation factors. Zero-temperature absorption is supported; gain requires a positive temperature. |
| `carrier_density` | float | `0.0` | >= 0 (cm^-2) | Q W | Legacy 2D density field; it currently does not set absorption occupations. Absorption uses `[sc].fermi_level`. |
| `gain_enabled` | boolean | `false` | `true`/`false` | Q W | Enable gain spectrum calculation. Requires `temperature > 0` and a positive geometry-specific injection density. |
| `gain_carrier_density` | float | `3.0e12` | >= 0 (cm^-2); > 0 for gain | Q W | QW sheet density solved from the retained radial k sweep, for each electron/hole manifold. Wire gain uses `gain_line_density` instead. Zero is valid while gain is disabled. |
| `gain_line_density` | float | `0.0` | >= 0 (cm^-1); explicit > 0 for wire gain | W | Electron and hole line density reconstructed from the retained full signed kz sweep. No conversion from QW sheet density. Nonzero values are rejected outside wire confinement. |
| `ISBT` | boolean | `false` | `true`/`false` | Q W | Enable intersubband transition (ISBT) absorption. |
| `spontaneous` | boolean | `false` | `true`/`false` | B Q W | Enable the emission occupation kernel and explicit reference photon-bath tables. With gain enabled it uses the same electron/hole quasi-Fermi levels; otherwise it uses the equilibrium Fermi level. |
| `spin_resolved` | boolean | `false` | `true`/`false` | Q W | Enable spin-up/down decomposition of absorption spectra. |

For QW gain, electron and hole populations are integrated from the complete
retained certified sweep with radial state-counting measure `dk*k/(2*pi)`.
Each explicit eigenstate, including both Kramers partners, is counted once.
The requested density must be below each retained manifold's finite k-space
capacity; insufficient k range/band count, zero integration measure or unresolved
chemical-potential resolution causes an explicit failure before spectra are
published. The raw population sweep can be checked independently. This is a
finite radial approximation, with angular isotropy assumed; it does not certify
angular or spatial/band/k-cutoff convergence.

Wire gain requires an explicit `gain_line_density` in cm^-1. The application
certifies the retained states on both signs of kz and integrates `dk/(2*pi)`
per explicit state, converting cm^-1 to angstrom^-1 by 1e-8. It initializes both
chemical potentials before accumulation. The same raw population file records
signed momenta, linear weights and `target_cm1`; capacity and resolution checks
apply before publication. The existing optical spectra retain their positive-k
integration domain; no implicit doubling or absolute-normalization certificate
is introduced by the population fix.

Bulk gain still uses the first-point free-electron-mass 2D DOS approximation;
its volumetric density model remains pending. The spontaneous files use the same optical prefactor as
absorption, without the photon mode-density factor required for an absolute
emission rate. They must not be interpreted as photons per second or used as an
absolute radiative-lifetime prediction. The carrier occupations and polarization
ratios are tested separately from these unresolved normalizations.

With `spontaneous = true`, additional `reference_photon_emission_*.dat`
tables use an explicit homogeneous isotropic electric-dipole photon bath with
the configured constant refractive index. The transverse, longitudinal and
total tables give photons s^-1 eV^-1 cm^-d (bulk d=3, QW d=2, wire d=1).
They share the electronic populations, evaluate the rate at each transition
energy before broadening, and declare false material/continuum certification.
Their dipole decomposition does not specify a far-field collection direction;
interfaces, local-field corrections and photon momentum are excluded. See the
[output reference](output-reference.md#outputreference_photon_emission_dat).

### Output files

| File | Condition | Columns | Description |
|---|---|---|---|
| `absorption_TE.dat` | `[optics]` present | E(eV), alpha(cm^-1) | Interband TE absorption |
| `absorption_TM.dat` | `[optics]` present | E(eV), alpha(cm^-1) | Interband TM absorption |
| `absorption_ISBT.dat` | `ISBT = true` | E(eV), alpha(cm^-1) | ISBT absorption |
| `gain_TE.dat` | `gain_enabled = true` | E(eV), signed alpha(cm^-1) | TE: negative values indicate gain |
| `gain_TM.dat` | `gain_enabled = true` | E(eV), signed alpha(cm^-1) | TM: negative values indicate gain |
| `gain_population_sweep.dat` | QW with `gain_enabled = true` | k ordinal, k(Angstrom^-1), weight(Angstrom^-2), retained VB/CB energies(eV) | Quasi-Fermi levels/density metadata and raw sweep for independent population reconstruction; finite radial scope |
| `spontaneous_TE.dat` | `spontaneous = true` | E(eV), kernel | TE emission occupation kernel, absorption-prefactor normalization |
| `spontaneous_TM.dat` | `spontaneous = true` | E(eV), kernel | TM emission occupation kernel, absorption-prefactor normalization |
| `absorption_TE_up.dat` | `spin_resolved = true` | E(eV), alpha(cm^-1) | Spin-up TE absorption |
| `absorption_TE_dw.dat` | `spin_resolved = true` | E(eV), alpha(cm^-1) | Spin-down TE absorption |
| `optical_transition_sweep.dat` | QW with `num_cb = 2`, `num_vb = 2` | `kx(Angstrom^-1)`, `vb_ordinal(1-based)`, `cb_ordinal(1-based)`, `DeltaE(eV)`, `f_TE(dimensionless)`, `f_TM(dimensionless)` | Finite-kx four-channel raw-M transition certificate table; the file begins with an exact `# columns:` header |
| `optical_certificate.dat` | QW with `num_cb = 2`, `num_vb = 2` | key=value | Transition-table quadrature, Gamma selection-rule, and complete-state TRK evidence |

Example:
```toml
[optics]
linewidth_lorentzian = 0.030
linewidth_gaussian = 0.005
refractive_index = 3.3
E_min = 1.3
E_max = 2.0
num_energy_points = 300
temperature = 300.0
carrier_density = 0.0
gain_enabled = false
ISBT = false
spontaneous = false
spin_resolved = false
```

---

## 15. Exciton (`[exciton]`)

Optional. Enables exciton binding energy calculation.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `method` | string | `"variational"` | `"variational"` | Q | Exciton solver method. |

Example:
```toml
[exciton]
method = "variational"
```

---

## 16. Scattering (`[scattering]`)

Optional. Phonon scattering parameters.

| Key | Type | Default | Valid range | Modes | Description |
|---|---|---|---|---|---|
| `phonon_energy` | float | -- | > 0 (eV) | Q | LO phonon energy in eV. |
| `eps_inf` | float | -- | > 0 | Q | High-frequency dielectric constant. |
| `eps_0` | float | -- | > 0 | Q | Static dielectric constant. |

Example:
```toml
[scattering]
phonon_energy = 0.036
eps_inf = 10.9
eps_0 = 12.9
```

---

## 17. Eigensolver (`[solver]`)

Optional. Configures the eigensolver method and parameters for all confinement
modes (bulk, QW, wire, Landau). When omitted, the solver uses smart defaults
based on the confinement mode.

| Key | Type | Default | Valid range | Description |
|---|---|---|---|---|
| `method` | string | `"AUTO"` | `AUTO`, `DENSE`, `FEAST` | Eigensolver algorithm. `AUTO` selects based on confinement mode and matrix size. |
| `mode` | string | `"AUTO"` | `AUTO`, `FULL`, `INDEX`, `ENERGY` | Eigenvalue selection mode. `FULL` = all eigenvalues, `INDEX` = range il:iu, `ENERGY` = range [emin, emax]. |
| `emin` | float | `0.0` | any (eV) | Lower bound of the energy search interval (ENERGY mode). 0 = automatic. |
| `emax` | float | `0.0` | any (eV) | Upper bound of the energy search interval (ENERGY mode). 0 = automatic. |
| `m0` | integer | `0` | >= 0 | Initial subspace dimension for FEAST. 0 = automatic. For `ENERGY`, size it above the largest expected number of states inside `[emin, emax]` over the whole sweep. |

### Smart defaults (AUTO)

When `method = "AUTO"` (the default), the code selects:

| Confinement | Matrix size | Method chosen |
|---|---|---|
| bulk | 8 x 8 | `DENSE` (zheevx) |
| QW | <= threshold | `DENSE` (zheevx) |
| QW | > threshold | `FEAST` (sparse CSR) |
| wire | any | `FEAST` (sparse CSR) |
| Landau | any | `DENSE` (zheevx) |

When `mode = "AUTO"` (the default), the code selects:

| Confinement | Mode chosen |
|---|---|
| bulk | `FULL` |
| QW | `INDEX` (eigenvalues il:iu, defaulting to requested band range) |
| wire | `ENERGY` (uses emin/emax or auto-computed window) |
| Landau | `FULL` |

An `ENERGY` window is a spectral selection, not a promise that every `k`-point
contains the same number of states. Consumers that need all states in the
window accept that variable cardinality. Consumers that select named wire
bands or optical transitions apply a stricter completeness/count check and
report the configured window and returned count when it fails.

Bulk optics requires all eight explicit states at every radial sweep point.
It honors the configured DENSE `FULL`, `INDEX` or `ENERGY` mode. Explicit
energy bounds are preserved; when both bounds are zero, a fixed automatic
envelope is derived from the sweep endpoint Hamiltonians. Every point is
checked for spectral completeness before accumulation, so an insufficient
window fails without publishing spectra. FEAST is rejected for bulk by
configuration validation. The bulk radial spherical approximation and
absolute optical normalization remain separate physical limitations.

### Valid combinations

| method | mode | Notes |
|---|---|---|
| `DENSE` | `FULL` | Bulk/Landau default; all eigenvalues via zheevx |
| `DENSE` | `ENERGY` | Dense solve with energy window filtering |
| `FEAST` | `ENERGY` | Sparse FEAST with contour [emin, emax]; requires emin < emax |
| `FEAST` | `FULL` | FEAST with auto-computed full energy window |
| `FEAST` | `INDEX` | **Rejected** by validation (FEAST does not support index-based selection) |

### Examples

FEAST with explicit subspace dimension:
```toml
[solver]
method = "FEAST"
mode = "ENERGY"
emin = -1.5
emax = 2.0
m0 = 128
```

Dense LAPACK with energy window:
```toml
[solver]
method = "DENSE"
mode = "ENERGY"
emin = -1.5
emax = 2.0
```

Minimal (uses smart defaults):
```toml
[solver]
emin = -1.5
emax = 2.0
```

### Migration from `[feast]`

The legacy `[feast]` section is no longer supported. Migrate as follows:

| Old `[feast]` | New `[solver]` |
|---|---|
| `m0 = -1` | `method = "DENSE"`, `mode = "ENERGY"` |
| `m0 = 0` or absent | `method = "FEAST"`, `mode = "ENERGY"` |
| `m0 > 0` | `method = "FEAST"`, `mode = "ENERGY"`, keep `m0` |

---

## Complete Examples

### Bulk GaAs, k along x

```toml
confinement = "bulk"
FDorder = 2
fd_step = 101

[wave_vector]
mode = "kx"
max = 0.1
nsteps = 11

[bands]
num_cb = 2
num_vb = 6

[[material]]
name = "GaAs"
```

### Quantum well (GaAs/AlGaAs), k-sweep

```toml
confinement = "qw"
FDorder = 2
fd_step = 201

[wave_vector]
mode = "kx"
max = 0.1
nsteps = 21

[bands]
num_cb = 4
num_vb = 8

[[material]]
name = "Al30Ga70As"
z_min = -200
z_max = 200

[[material]]
name = "GaAs"
z_min = -50
z_max = 50
```

### g-Factor (bulk GaAs conduction band)

```toml
confinement = "bulk"
FDorder = 2
fd_step = 1
which_band = 0
band_idx = 1

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 1

[bands]
num_cb = 2
num_vb = 6

[[material]]
name = "GaAs"
```

### Quantum wire (GaAs rectangular cross section)

```toml
confinement = "wire"
FDorder = 2
fd_step = 1

[wave_vector]
mode = "kz"
max = 0.1
nsteps = 3

[bands]
num_cb = 8
num_vb = 16

[wire]
nx = 21
ny = 21
dx = 3.0
dy = 3.0

[wire.geometry]
shape = "rectangle"
width = 63.0
height = 63.0

[[region]]
material = "GaAs"
inner = 0.0
outer = 100.0

[solver]
method = "FEAST"
mode = "ENERGY"
emin = -1.5
emax = 2.0
m0 = 128
```

### Landau levels (GaAs, B = 5 T)

```toml
confinement = "landau"
FDorder = 2
fd_step = 100

[wave_vector]
mode = "ky"
max = 0.05
nsteps = 10

[bands]
num_cb = 4
num_vb = 4

[[material]]
name = "GaAs"

[landau]
nx = 100
width = 2000.0

[b_field]
components = [0.0, 0.0, 5.0]
```

### Self-consistent SP (GaAs/AlAs QW, n-doped well)

```toml
confinement = "qw"
FDorder = 2
fd_step = 101
which_band = 0
band_idx = 1

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 1

[bands]
num_cb = 4
num_vb = 8

[[material]]
name = "AlAs"
z_min = -150
z_max = 150

[[material]]
name = "GaAs"
z_min = -50
z_max = 50

[sc]
max_iterations = 50
tolerance = 1.0e-6
mixing_alpha = 0.3
diis_history = 7
temperature = 300.0
fermi_mode = "charge_neutrality"
num_kpar = 41
kpar_max = 0.2
bc_type = "DD"
bc_left = 0.0
bc_right = 0.0

[[doping]]
ND = 0.0
NA = 0.0

[[doping]]
ND = 5.0e18
NA = 0.0
```

### Optical properties (GaAs/AlGaAs QW absorption)

```toml
confinement = "qw"
FDorder = 4
fd_step = 101
which_band = 0
band_idx = 1

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 0

[bands]
num_cb = 4
num_vb = 8

[[material]]
name = "Al30Ga70As"
z_min = -200
z_max = 200

[[material]]
name = "GaAs"
z_min = -50
z_max = 50

[optics]
linewidth_lorentzian = 0.030
linewidth_gaussian = 0.005
refractive_index = 3.3
E_min = 1.3
E_max = 2.0
num_energy_points = 300
temperature = 300.0
carrier_density = 0.0
gain_enabled = false
gain_carrier_density = 0.0
ISBT = false
spontaneous = false
spin_resolved = false
```

### Strained QW (InAs/GaAs)

```toml
confinement = "qw"
FDorder = 2
fd_step = 201

[wave_vector]
mode = "k0"
max = 0.1
nsteps = 1

[bands]
num_cb = 4
num_vb = 8

[[material]]
name = "GaAs"
z_min = -60
z_max = 60

[[material]]
name = "InAs"
z_min = -10
z_max = 10

[strain]
reference = "GaAs"
```

### Topological analysis (QHE Chern number)

```toml
confinement = "bulk"
FDorder = 2
fd_step = 1

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 1

[bands]
num_cb = 2
num_vb = 6

[[material]]
name = "GaAs"

[topology]
mode = "qhe"
compute_chern = true
compute_hall = true
```

### Controlled Majorana Stage 1 (finite wire)

The controlled-wire path is selected by `[topology] mode = "bdg"` together
with `[topology.controlled_wire]`. It is a dedicated projected 1D BdG model
for a rectangular wire: the transverse basis is built from the ordinary wire
configuration, then the controlled module adds the longitudinal dispersion,
Rashba term, transverse Zeeman term and Kramers pairing. The checked-in
acceptance fixture uses homogeneous InAs, no orbital coupling, and synthetic
Rashba/pairing parameters. This table does not configure the general-purpose
BdG solver.

```toml
[topology]
mode = "bdg"

[topology.controlled_wire]
length_z = 20000.0                 # Angstrom
a_z = 100.0                        # Angstrom longitudinal lattice pitch
num_modes = 2                      # transverse Kramers doublets
alpha_rashba = 0.20                # eV Angstrom
delta_zero = 0.20                  # meV
chemical_potential_offset = 0.50   # meV above lowest conduction mode
g_star = 15.0                      # Zeeman coefficient; see convention below
b_x_start = 0.0                   # Tesla
b_x_end = 1.5                     # Tesla
b_x_points = 151                   # integer; minimum 11
tolerance_purity = 0.90            # minimum conduction-band envelope purity
tolerance_zero_energy = 1.0e-6     # eV
orbital_enabled = false            # true is rejected by Stage 1
finite_solver = "DENSE"             # DENSE (compatibility default) or native FEAST energy windows
```

| Key | Type and unit | Default | Meaning and validation |
| --- | --- | ---: | --- |
| `length_z` | real, Å | 20000 | Positive finite physical wire length. |
| `a_z` | real, Å | 100 | Positive finite longitudinal discretization pitch. `length_z/a_z` sets the site count after grid resolution. |
| `num_modes` | integer, doublets | 2 | Number of transverse Kramers doublets; must be at least 1. |
| `alpha_rashba` | real, eV·Å | 0.20 | Nonnegative projected Rashba coefficient. |
| `delta_zero` | real, meV | 0.20 | Positive pairing amplitude. |
| `chemical_potential_offset` | real, meV | 0.50 | Offset above the lowest projected conduction mode. |
| `g_star` | real, dimensionless | 15 | Positive coefficient in `H_Z = g_star μ_B B_x σ_x`; the conventional physical Landé factor is therefore `g = 2*g_star`. No normalization change is made here. |
| `b_x_start` | real, T | 0 | Finite lower field bound. |
| `b_x_end` | real, T | 1.5 | Finite upper field bound, greater than the start. |
| `b_x_points` | integer, points | 31 | At least 11. |
| `tolerance_purity` | real, fraction | 0.90 | In `(0,1]`; lower bound for projected conduction-band purity. |
| `tolerance_zero_energy` | real, eV | 1e-6 | Positive finite near-zero-pair tolerance. |
| `orbital_enabled` | boolean | false | Must be false; Stage 1 fails closed when orbital coupling is requested. Legacy `orbital` is accepted as an alias and also fails closed when true. |
| `finite_solver` | string | `DENSE` | `DENSE` preserves the full-spectrum LAPACK route. `FEAST` selects certified symmetric energy-window eigenpairs for finite-wire solves; LDOS still uses the complete recursive resolvent. Other values and non-string values are rejected. FEAST certificates remain fail-closed at physical Tier 2 until a selected-field lattice topology and global-gap witness is implemented. |

Controlled Stage 1 rejects nonzero/nonfinite legacy `[bdg] B_vec`, non-x
controlled field directions, strain, Poisson self-consistency, and active
external electrostatic fields. It emits a deterministic seven-file artifact
bundle and a `controlled-majorana-stage1-v1` certificate. The 2 μm fixture is
an intentional physical FAIL control; it exercises artifact and gate behavior
without claiming topological end modes. Its currently measured failures are
left/right overlap, exponential-decay residual, and center-to-end LDOS ratio.
All physical tolerances remain as declared in the certificate.

The reference resource contract is at most 60 s wall time and 500 MiB peak RSS
on `broly` using 12 physical cores (one BLAS thread per worker). It is not a
general hardware-independent promise. The checked-in fixture selects
`B_cert = 0.631 T` whenever its field interval brackets that value; otherwise
it selects a clamped value near the analytical `B_c`. Current certification
checks opposite class-D invariants at the sweep endpoints, but does not yet
independently require that the selected `B_cert` itself has class-D invariant
−1 and a positive bulk minigap. Treat `B_cert` selection as an implementation
limitation when interpreting non-fixture parameter tables.

The canonical projected Nambu basis uses `Xi = τ_x K`. Local signed
polarization is evaluated from `2 Re(Σ_m u_m v_m)/ρ` with no separate spin or
pairing phase. The artifact verifier checks the reported polarization gate;
site-resolved `u/v` components are not currently included in the artifact
schema, so the independent Python verifier cannot recompute this overlap.

### BdG / Majorana modes

```toml
confinement = "qw"
FDorder = 2
fd_step = 7

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 1

[bands]
num_cb = 2
num_vb = 6

[[material]]
name = "GaAs"
z_min = -30
z_max = 30

[topology]
mode = "bdg"
extract_edge_states = true
edge_E_window = 0.01

[bdg]
mu = 0.0
delta_0 = 0.001
g_factor = 2.0
B_vec = [0.0, 0.0, 0.0]
gauge = "landau_x"
```

---

## Notes

- All TOML keys use `snake_case` convention.
- Sections are order-independent within the file.
- Optional sections are enabled by their presence in the file (no separate enable flags).
- Comments use `#` prefix (standard TOML).
- Material names are case-sensitive and must match the database in `src/core/parameters.f90` (e.g. `GaAs`, `InAsW`, `Al20Ga80As`).
- The internal Foreman renormalization path keeps `A` and the modified Luttinger parameters dimensionless; Hamiltonian builders apply `hbar^2/(2*m0)` once. This follows Foreman, *Phys. Rev. B* **56**, R12748 (1997): Eq. (6) for the conduction coefficient and Eqs. (9)--(10) for the modified Luttinger parameters and their kinetic scaling, [doi:10.1103/PhysRevB.56.R12748](https://doi.org/10.1103/PhysRevB.56.R12748).
- Alloy materials like `Al20Ga80As` use linear interpolation between endpoint binaries with the indicated composition fraction.
- The `fd_step` field is the user-specified grid size for bulk and QW modes. Internally, the grid system (`cfg%grid`) manages the actual point count, accessible via `cfg%grid%npoints()`: bulk returns 1, QW returns `fd_step`, wire returns `nx * ny`, Landau returns `landau.nx`.
- For bulk mode, the `[[material]]` entry does not need `z_min`/`z_max`.
- For wire mode, `fd_step` is not used; the grid is specified via the `[wire]` section (`nx`, `ny`, `dx`, `dy`).
- The `topologicalAnalysis` executable uses the same `input.toml` format with `[topology]` and `[bdg]` sections.
