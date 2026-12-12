# Chapter 08: Quantum Wire Band Structure (2D Confinement)

## 1. Theory

### 1.1 From quantum well to quantum wire: adding a second confinement direction

In Chapter 02 we studied the quantum well, where confinement along one direction ($z$) produces a 2D electron gas with free propagation in the $x$-$y$ plane. A quantum wire goes one step further: confinement in **two** spatial directions ($x$ and $y$), leaving only the wire axis $z$ as a free propagation direction. The wavevector along $z$, denoted $k_z$, remains a good quantum number.

The envelope function ansatz for the wire is:

$$\Psi(\mathbf{r}) = \sum_{n=1}^{8} F_n(x, y) \, e^{i k_z z} \, |u_n\rangle$$

where $F_n(x, y)$ are 2D envelope functions defined on the wire cross-section. Both $k_x$ and $k_y$ are replaced by spatial derivative operators:

$$k_x \longrightarrow -i \frac{\partial}{\partial x}, \qquad k_y \longrightarrow -i \frac{\partial}{\partial y}$$

while $k_z$ remains a scalar parameter that is swept to obtain the subband dispersion $E_n(k_z)$.

The physical consequences of 2D confinement are profound:
- The continuous 2D subband structure of a quantum well collapses into **1D subbands** (modes), each with its own $E_n(k_z)$ dispersion
- The density of states develops van Hove singularities at subband edges
- Valley degeneracies and symmetry properties depend on the wire cross-section geometry
- Spin-orbit coupling can be strongly enhanced relative to the quantum well case

### 1.2 The 2D finite difference grid

The wire cross-section is discretized on a Cartesian grid of $N_x \times N_y$ points with uniform spacings $\Delta x$ and $\Delta y$. The total number of spatial grid points is:

$$N_{\text{grid}} = N_x \times N_y$$

Grid coordinates are cell-centered:

$$x(i) = \left(i - \tfrac{1}{2}\right) \Delta x, \qquad y(j) = \left(j - \tfrac{1}{2}\right) \Delta y$$

Each grid point is assigned a material index (and hence a set of k.p parameters) based on which region of the wire cross-section it belongs to. For a simple rectangular wire of GaAs embedded in AlGaAs cladding, the interior points receive GaAs parameters while the exterior points receive AlGaAs parameters. For non-rectangular shapes (circles, hexagons, arbitrary polygons), a cut-cell immersed boundary method handles partial cells at the interface.

The 2D grid is stored in a flattened column-major ordering:

$$\text{flat\_idx}(i_x, i_y) = (i_y - 1) \cdot N_x + i_x$$

This convention is used throughout the code for indexing into the sparse matrix data structures.

### 1.3 Kronecker product structure of the 2D Hamiltonian

The key mathematical insight for building the wire Hamiltonian efficiently is that 2D finite difference operators factor into Kronecker products of 1D operators. Consider the 2D Laplacian:

$$\nabla^2_{2D} = \frac{\partial^2}{\partial x^2} + \frac{\partial^2}{\partial y^2}$$

Discretized on the $N_x \times N_y$ grid with column-major flattening, this becomes:

$$\mathbf{L}_{2D} = I_{N_y} \otimes D^{(2)}_x + D^{(2)}_y \otimes I_{N_x}$$

where $D^{(2)}_x$ is the $N_x \times N_x$ second-derivative matrix in the $x$-direction, $D^{(2)}_y$ is the $N_y \times N_y$ second-derivative matrix in the $y$-direction, and $I_{N}$ denotes the $N \times N$ identity matrix. Similarly, the 2D gradient operator:

$$\boldsymbol{\nabla}_{2D} = \frac{\partial}{\partial x} + \frac{\partial}{\partial y}$$

factors as:

$$\mathbf{G}_{2D} = I_{N_y} \otimes D^{(1)}_x + D^{(1)}_y \otimes I_{N_x}$$

and the cross-derivative $\partial^2/\partial x \partial y$ as:

$$\mathbf{X}_{2D} = D^{(1)}_y \otimes D^{(1)}_x$$

These Kronecker products are the building blocks from which all k.p terms in the wire Hamiltonian are constructed.

### 1.4 The kpterms_2d operators: 17 CSR matrices

Analogous to the 1D `kpterms(N, N, 10)` array used for quantum wells (Chapter 02), the wire mode precomputes 17 sparse CSR matrices `kpterms_2d(1:17)`, each of size $N_{\text{grid}} \times N_{\text{grid}}$. The position dependence of material parameters is baked into these operators during initialization.

| Index | Content | Derivative structure |
|-------|---------|---------------------|
| 1 | $\gamma_1(x,y)$ | Diagonal |
| 2 | $\gamma_2(x,y)$ | Diagonal |
| 3 | $\gamma_3(x,y)$ | Diagonal |
| 4 | $P(x,y)$ | Diagonal |
| 5 | $A(x,y) \cdot \nabla^2_{2D}$ | Laplacian |
| 6 | $P(x,y) \cdot \boldsymbol{\nabla}_{2D}$ | Gradient |
| 7 | $(\gamma_1 - 2\gamma_2)(x,y) \cdot \nabla^2_{2D}$ | Laplacian |
| 8 | $(\gamma_1 + 2\gamma_2)(x,y) \cdot \nabla^2_{2D}$ | Laplacian |
| 9 | $\gamma_3(x,y) \cdot \boldsymbol{\nabla}_{2D}$ | Gradient (legacy, unused in assembly) |
| 10 | $A(x,y)$ | Diagonal |
| 11 | $\gamma_3(x,y) \cdot \partial^2/\partial x \partial y$ | Cross-derivative |
| 12 | $P(x,y) \cdot \partial/\partial x$ | x-gradient only |
| 13 | $P(x,y) \cdot \partial/\partial y$ | y-gradient only |
| 14 | $\gamma_3(x,y) \cdot \partial/\partial x$ | x-gradient only |
| 15 | $\gamma_3(x,y) \cdot \partial/\partial y$ | y-gradient only |
| 16 | $\gamma_2(x,y) \cdot (\partial^2/\partial x^2 - \partial^2/\partial y^2)$ | Anisotropic Laplacian |
| 17 | (placeholder, unused) | -- |

Terms 1--4 and 10 are diagonal CSR matrices containing the spatially-varying material parameters. Terms 5--8 use the 2D Laplacian operators. Term 9 is a legacy combined gradient operator, no longer used directly in Hamiltonian assembly (the corrected S/SC terms use the separate directional operators 14--15 instead). Term 11 is the cross-derivative used in the R/RC terms. Terms 12--13 are separate $x$ and $y$ gradient operators for g-factor perturbation calculations. Terms 14--15 provide the separate $x$ and $y$ gradients of $\gamma_3$ used in the S/SC coupling terms and g-factor perturbation. Term 16 is the anisotropic Laplacian $\gamma_2(D^2_x - D^2_y)$ needed for the R term, which mixes second derivatives in $x$ and $y$ with opposite signs.

### 1.5 The wire Hamiltonian: $8 N_{\text{grid}} \times 8 N_{\text{grid}}$ sparse matrix

The full wire Hamiltonian has the same $8 \times 8$ block topology as the bulk and QW Hamiltonians, but now each block is an $N_{\text{grid}} \times N_{\text{grid}}$ sparse matrix:

$$H_{\text{wire}}(k_z) = \begin{pmatrix}
H_{11} & H_{12} & \cdots & H_{18} \\
H_{21} & H_{22} & \cdots & H_{28} \\
\vdots & & \ddots & \vdots \\
H_{81} & H_{82} & \cdots & H_{88}
\end{pmatrix}$$

The k.p blocks are built from the `kpterms_2d` operators combined with $k_z$-dependent scalar multipliers. For example, the Q term becomes:

$$Q = -\bigl[(\gamma_1 - 2\gamma_2)\, k_z^2\, I + \text{kpterms\_2d}(7)\bigr]$$

where `kpterms_2d(7)` already contains the 2D kinetic operator $-(\gamma_1 - 2\gamma_2) \cdot \nabla^2_{2D}$. The $k_z^2$ coefficient $(\gamma_1 - 2\gamma_2)$ matches the bulk Q-term's $k_z^2$ coefficient and differs from its in-plane coefficient $(\gamma_1 + \gamma_2)$, which has been absorbed into the spatial derivative operator. The factor $k_z^2$ is a scalar (the free propagation direction), while the spatial derivatives in $x$ and $y$ are encoded in the sparse operator.

The band-offset profile is stored as `profile_2d(Ngrid, 3)`:
- `profile_2d(:, 1)` = $E_V(x,y)$ applied to valence bands 1--4
- `profile_2d(:, 2)` = $E_V(x,y) - \Delta_{\text{SO}}(x,y)$ applied to split-off bands 5--6
- `profile_2d(:, 3)` = $E_C(x,y)$ applied to conduction bands 7--8

These diagonal potentials are added to the appropriate diagonal blocks of the Hamiltonian.

### 1.6 Cut-cell immersed boundary for non-rectangular wires

For wires with curved or non-axis-aligned boundaries (circles, hexagons, arbitrary polygons), the code uses a cut-cell immersed boundary method. Rather than snapping the boundary to the nearest grid point, the method computes fractional cell volumes and face areas for cells that are intersected by the wire boundary:

- **Cell volume** $\alpha_{ij} \in [0, 1]$: fraction of cell $(i_x, i_y)$ inside the wire
- **Face fractions** $\beta_{ij}^{x,\pm}, \beta_{ij}^{y,\pm} \in [0, 1]$: fraction of each cell face inside the wire

These fractions modify the box-integration stencil to correctly weight the kinetic energy operator at boundary cells. For fully interior cells, all fractions are 1 (no modification). For rectangular wires, every active cell has full volume and face fractions, so the cut-cell machinery reduces to the standard FD scheme.

The cut-cell approach is essential for circular and hexagonal wires, where the staircase approximation of a simple boundary snapping would introduce significant errors in the subband energies and wavefunction shapes, particularly for narrow wires.

### 1.7 Sparse storage: COO to CSR conversion

The wire Hamiltonian is extremely sparse. For a grid of $N_x = N_y = 50$ (2500 grid points) with second-order FD, the Hamiltonian dimension is $8 \times 2500 = 20{,}000$, but the number of nonzeros is only $O(8^2 \times N_{\text{grid}} \times \text{stencil width}) \approx 10^6$, giving a sparsity of about 99.75%.

The code builds the Hamiltonian in COO (Coordinate) format by iterating over all nonzero entries in the $8 \times 8$ block structure. Each block insertion adds entries as (row, column, value) triplets with appropriate global offsets:

$$\text{row}_{\text{global}} = (\alpha - 1) \cdot N_{\text{grid}} + \text{row}_{\text{local}}, \qquad \text{col}_{\text{global}} = (\beta - 1) \cdot N_{\text{grid}} + \text{col}_{\text{local}}$$

The COO triplets are then converted to CSR (Compressed Sparse Row) format via merge sort and duplicate merging. This conversion is done once for the first $k_z$ point, and a COO-to-CSR index mapping is cached so that subsequent $k_z$ points can update the values in $O(\text{NNZ})$ time without resorting.

### 1.8 G-factor for wire: certified Löwdin partitioning in 2D

The wire g-factor is computed using the shared second-order Löwdin contract from
Chapter 05. The target is a physical two-dimensional Kramers subspace at
$k_z=0$, and the sum uses the complete certified complement.

$$G_{ij}^{(d)} = -\frac{i}{\hbar^2/(2m_0)} \sum_{l \in Q}
\frac{M_1(n,l)M_2(l,m)-M_2(n,l)M_1(l,m)}{2}
\left[\frac{1}{E_n-E_l}+\frac{1}{E_m-E_l}\right]
-\frac{g_0}{2}\Sigma_{ij}^{(d)}$$

where $|0\rangle$ denotes the target subspace and the raw operators are
$M_\alpha=\hbar v_\alpha$ in eV Angstrom. For wire mode, matrix application is
performed over the 2D cross-section:

$$\langle n | \hat{O} | m \rangle = \sum_{i_x, i_y} F_n^*(i_x, i_y) \, \hat{O}[F_m](i_x, i_y)$$

where $\hat{O}$ is the raw operator in the appropriate direction. The CSR
commutator adapters provide x/y; the free propagation direction z uses the
existing `g3` k-derivative. The certificate records the representation and
`units=eV Angstrom`; it does not silently convert to physical velocity.

### 1.9 Optical transitions in wire geometry

Inter-subband optical transitions are computed from the momentum matrix elements between conduction and valence band states. For each CB-VB pair, the transition energy is:

$$\Delta E = E_{\text{CB}}^{(i)} - E_{\text{VB}}^{(j)}$$

and the oscillator strength along direction $\hat{d}$ is:

$$f_d = \frac{2}{m_0} \frac{|\langle \psi_{\text{CB}}^{(i)} | p_d | \psi_{\text{VB}}^{(j)} \rangle|^2}{\Delta E}$$

For the wire, the momentum matrix elements are computed using `compute_pele_2d`, which evaluates $\langle \text{state}_a | H_{\text{pert},d} | \text{state}_b \rangle$ over the 2D grid with the appropriate $\Delta x \cdot \Delta y$ integration weight. The three polarization directions ($x$, $y$, $z$) give distinct selection rules determined by the wire symmetry.

---

## 2. In the Code

### 2.1 Wire geometry types: `wire_geometry` and `region_spec`

The wire cross-section is specified by the `wire_geometry` type (defined in `src/core/defs.f90`):

```fortran
type wire_geometry
  character(len=16)  :: shape = 'rectangle'   ! rectangle, circle, hexagon, polygon
  real(kind=dp)      :: radius = 0.0_dp        ! for circle/hexagon
  real(kind=dp)      :: width  = 0.0_dp        ! for rectangle (x-extent)
  real(kind=dp)      :: height = 0.0_dp        ! for rectangle (y-extent)
  integer            :: nverts = 0             ! for polygon
  real(kind=dp), allocatable :: verts(:,:)     ! (2, nverts) vertices
end type wire_geometry
```

Material regions are specified by `region_spec`:

```fortran
type region_spec
  character(len=255) :: material = ''         ! material name
  real(kind=dp)      :: inner   = 0.0_dp      ! inner distance from center (AA)
  real(kind=dp)      :: outer   = 0.0_dp      ! outer distance from center (AA)
end type region_spec
```

Regions are concentric: a core-shell wire has region 1 (core, inner=0 to radius_core) and region 2 (shell, radius_core to radius_shell). The material assignment at each grid point is based on the distance from the grid center.

### 2.2 Spatial grid: `spatial_grid`

The unified `spatial_grid` type handles all confinement modes. For wire mode (`ndim=2`):

```fortran
type spatial_grid
  integer :: ndim = 2           ! 2 for wire
  integer :: nx                 ! grid points in x
  integer :: ny                 ! grid points in y
  real(kind=dp) :: dx, dy       ! grid spacings (AA)
  real(kind=dp), allocatable :: x(:)       ! (nx) cell-centered x-coords
  real(kind=dp), allocatable :: z(:)       ! (ny) cell-centered y-coords
  real(kind=dp), allocatable :: coords(:,:)    ! (2, nx*ny) flattened
  integer, allocatable  :: material_id(:)      ! (nx*ny) per-point material
  real(kind=dp), allocatable :: cell_volume(:)       ! (nx*ny) fractional volume
  real(kind=dp), allocatable :: face_fraction_x(:,:) ! (nx*ny, 2) left/right
  real(kind=dp), allocatable :: face_fraction_y(:,:) ! (nx*ny, 2) bottom/top
  integer, allocatable  :: ghost_map(:,:)            ! (nx*ny, 4) N S W E
end type spatial_grid
```

The accessor `grid%npoints()` returns `nx * ny`. The legacy function `grid_ngrid(grid)` is a wrapper. The `ghost_map` maps inactive cells (outside the wire) to their nearest active neighbor in each direction, enabling proper boundary treatment.

### 2.3 Geometry initialization: `geometry.f90`

The `geometry` module (`src/math/geometry.f90`) provides the cut-cell initialization routines:

- **`grid_init_rect`** -- rectangular wire, all fractions = 1 (trivial)
- **`grid_init_circle`** -- circular wire, analytical chord intersection for faces, marching-squares sub-sampling for volumes
- **`grid_init_hexagon`** -- regular hexagon, Sutherland-Hodgman polygon clipping
- **`grid_init_polygon`** -- arbitrary polygon, Sutherland-Hodgman clipping
- **`init_wire_from_config`** -- high-level dispatcher that reads the shape from `cfg%wire_geom`, builds the `material_id_2d` array from regions, and calls the appropriate `grid_init_*` routine

The Sutherland-Hodgman algorithm clips each Cartesian cell against the convex polygon boundary, computing the intersection area via the shoelace formula. For circles, an analytical chord-length formula gives the face fractions directly.

### 2.4 2D confinement initialization: `confinementInitialization_2d`

This subroutine in `src/physics/hamiltonianConstructor.f90` builds the 17 `kpterms_2d` CSR matrices. The algorithm proceeds in five stages:

1. **Build 1D FD operators:** `buildFD2ndDerivMatrix` and `buildFD1stDerivMatrix` from `src/math/finitedifferences.f90` produce real dense matrices $D^{(2)}_x$, $D^{(1)}_x$, $D^{(2)}_y$, $D^{(1)}_y$ of sizes $N_x \times N_x$ and $N_y \times N_y$.

2. **Build 2D operators via Kronecker products:** Using routines from `src/math/sparse_matrices.f90`:
   - `kron_eye_dense` computes $I_{N_y} \otimes D_x$ (places $D_x$ at each diagonal block)
   - `kron_dense_dense` computes $D_y \otimes I_{N_x}$ (scales identity by $D_y$)
   - `csr_add` sums the results to form the 2D Laplacian, gradient, and cross-derivative operators

3. **Build material profiles:** For each grid point, the material index `grid%material_id(ij)` selects the k.p parameters from the appropriate region. The profiles `prof_gamma1`, `prof_gamma2`, etc., are 1D arrays of length $N_{\text{grid}}$.

4. **Apply variable coefficients:** `csr_apply_variable_coeff` multiplies each row of the FD operator by the corresponding material parameter value (and optionally the cut-cell volume and face fractions). This produces the position-dependent k.p operators.

5. **Cleanup:** Intermediate Kronecker products are freed, leaving only the 17 `kpterms_2d` matrices.

### 2.5 Hamiltonian assembly: `ZB8bandGeneralized`

This is the central routine for wire mode, producing a sparse CSR Hamiltonian of dimension $8 N_{\text{grid}} \times 8 N_{\text{grid}}$. It accepts the current $k_z$ value, the `profile_2d` and `kpterms_2d` arrays, and an optional `wire_coo_cache` for accelerated $k_z$ sweeps.

The assembly algorithm:

1. **Build k.p term blocks:** Ten helper routines (`build_kp_term_Q`, `build_kp_term_T`, etc.) combine `kpterms_2d` with $k_z$-dependent scalars using `csr_add` and `csr_scale`. For example, `build_kp_term_A` computes $A = \text{kpterms\_2d}(5) + k_z^2 \cdot \text{kpterms\_2d}(10)$. The corrected S and SC terms use separate $x$/$y$ gradients: $S = 2\sqrt{3}\,k_z\,\gamma_3\,(\partial/\partial x - i\,\partial/\partial y)$ built from `kpterms_2d(14)` and `kpterms_2d(15)` with complex coefficients. The R term includes the anisotropic spatial derivative via `kpterms_2d(16)`: $R = -\sqrt{3}\,[\gamma_2(D^2_x - D^2_y) - 2i\gamma_3\,d^2/dx\,dy + \gamma_2 k_z^2]$. The PZ term is a pure diagonal: $PZ = -i\,k_z\,P(x,y)$ rather than a spatial gradient.

2. **Insert into COO arrays:** The 52 nonzero blocks in the $8 \times 8$ topology are inserted by iterating over the k.p block table from `hamiltonian_blocks.f90` (`get_kp_block_table()`). Each table entry specifies the band pair, k.p term index, and complex prefactor. The routine `insert_csr_block_scaled` handles the offset arithmetic. This table-driven approach replaced the previous hard-coded 50--60 individual `insert_csr_block_scaled` calls.

3. **Add band-offset profile:** The diagonal entries receive the band-edge potentials from `profile_2d`.

4. **Convert COO to CSR:** On the first call, `csr_build_from_coo_cached` sorts, merges duplicates, and saves the COO-to-CSR mapping. On subsequent calls, `csr_set_values_from_coo` reuses the cached mapping for $O(\text{NNZ})$ value updates.

The supported derivative names are deliberately narrow:
- `g` denotes the canonical k-derivative adapter used where the Hamiltonian
  exposes the requested direction.
- `g3` denotes the free propagation-direction z derivative for a wire.

Wire x/y g-factor operators are CSR commutators, not `g1` or `g2` modes;
neither `g1` nor `g2` is part of the public contract.

### 2.6 Eigensolver: `eigensolver.f90`

The eigenvalue problem is dispatched through `make_eigensolver(config)` in `src/math/eigensolver.f90`, which returns a polymorphic `eigensolver_base` pointer. The backend is selected by `cfg%solver%method` in the `[solver]` TOML section:

- **`method = "FEAST"`** (`feast_solver_t`): contour-integral eigensolver that finds all eigenvalues within a user-specified energy window $[E_{\min}, E_{\max}]$. This is the preferred solver for large wire Hamiltonians because it avoids computing the full spectrum.
- **`method = "DENSE"`** (`dense_lapack_solver_t`): converts the CSR matrix to dense and solves for the $n$ smallest eigenvalues via `zheevx`.

Both backends are invoked via `solver%solve(...)` or `solver%solve_sparse(...)`. When `emin = 0` and `emax = 0` in `[solver]`, the solver uses Gershgorin bounds internally (`auto_compute_energy_window`).

### 2.7 Sparse matrix infrastructure: `sparse_matrices.f90`

The `csr_matrix` type stores the Hamiltonian in compressed sparse row format:

```fortran
type :: csr_matrix
  integer :: nrows, ncols, nnz
  complex(kind=dp), allocatable :: values(:)   ! (nnz)
  integer, allocatable          :: colind(:)   ! (nnz)
  integer, allocatable          :: rowptr(:)   ! (nrows+1)
end type csr_matrix
```

Key routines in `src/math/sparse_matrices.f90`:
- `csr_build_from_coo` -- merge sort + duplicate merging, $O(\text{NNZ} \log \text{NNZ})$
- `csr_build_from_coo_cached` -- same, but saves the mapping for fast reuse
- `csr_set_values_from_coo` -- $O(\text{NNZ})$ value update using cached mapping
- `csr_add`, `csr_scale` -- CSR arithmetic
- `csr_apply_variable_coeff` -- row-wise scaling with optional cut-cell face fractions
- `kron_dense_dense`, `kron_dense_eye`, `kron_eye_dense` -- Kronecker products producing CSR output
- `csr_spmv` -- sparse matrix-vector multiply with OpenMP parallelization

### 2.8 Wire g-factor: `gfactorCalculation_wire`

The wire branch consumes the shared certified seam and retains the native CSR
representation:

- the physical target selector ranks CB-leading or VB-leading Kramers pairs;
- x/y commutators and the z `g3` derivative are validated as raw eV Angstrom
  operators;
- the Löwdin core includes every certified intermediate state and writes either
  a certified result or an expected rejection.

Optical transitions are a separate consumer and are documented in Chapter 06.

### 2.9 Input parsing for wire mode

When `confinement = "wire"`, the input parser (`src/io/input_parser.f90`) reads the following wire-specific TOML sections:

```toml
[wire]
nx = <integer>       # grid points in x (>= 3)
ny = <integer>       # grid points in y (>= 3)
dx = <real>          # grid spacing in x (AA)
dy = <real>          # grid spacing in y (AA)

[wire.geometry]
shape = <string>     # "rectangle", "circle", "hexagon", or "polygon"
width = <real>       # (rectangle) x-extent (AA)
height = <real>      # (rectangle) y-extent (AA)

[[region]]
material = <string>  # material name
inner = <real>       # inner radius/distance (AA)
outer = <real>       # outer radius/distance (AA)
```

For circle and hexagon shapes, `radius` replaces `width`/`height`. For polygon, `vertices` specifies the vertex coordinates as `[[x1, y1], [x2, y2], ...]`.

The parser validates that `wire.nx >= FDorder + 1` and `wire.ny >= FDorder + 1`, builds the `regions` array, and initializes the spatial grid via `init_grid_from_config()`.

---

## 3. Computed Example: Rectangular GaAs Wire

### 3.1 Input configuration

The following example is taken from the regression test config `tests/regression/configs/wire_gaas_rectangle.toml`:

```toml
confinement = "wire"
FDorder = 2

[wave_vector]
mode = "kz"
max = 0.1
nsteps = 21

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

[bands]
num_cb = 8
num_vb = 16

which_band = 0
band_idx = 1

[solver]
method = "DENSE"
mode = "ENERGY"
emin = -1.5
emax = 2.0
```

### 3.2 Structure walkthrough

This input defines a single-material GaAs rectangular wire with cross-section $63 \times 63$ A, discretized on a $21 \times 21$ grid with $\Delta x = \Delta y = 3$ A. The wire axis is along $z$ (set by `mode = "kz"`), and the dispersion is computed for 21 equally spaced $k_z$ points from 0 to 0.1 A$^{-1}$.

The single region `GaAs 0.0 100.0` means all grid points within distance 100 A from the grid center receive GaAs parameters. Since the grid extends only to $(10.5 \times 3) = 31.5$ A from center, all 441 points are GaAs. This is a homogeneous wire: there is no potential confinement from band offsets, only the hard-wall boundary at the grid edges. The confinement energy arises entirely from the Dirichlet boundary conditions at the wire perimeter.

The Hamiltonian dimension is $8 \times 441 = 3528$. The solver parameters (`[solver] emin = -1.5`, `emax = 2.0`) specify the energy search window, and `method = "DENSE"` selects the dense LAPACK path. With 8 CB and 16 VB states requested, the code returns 24 eigenvalues per $k_z$ point.

### 3.3 Running the example

```bash
cp tests/regression/configs/wire_gaas_rectangle.toml input.toml
./build/src/bandStructure
```

The program initializes the wire grid, builds `profile_2d` and `kpterms_2d`, then sweeps over 21 $k_z$ points. At each point the sparse Hamiltonian is assembled and the eigensolver computes 24 eigenvalues. Output is written to `output/eigenvalues.dat` and `output/eigenfunctions_k_*_ev_*.dat`.

### 3.4 Numerical results at $k_z = 0$

Running the config above produces eigenvalues at $k_z = 0$ within the energy
window $[-1.5, 2.0]$ eV. The eigenvalues come in two-state Kramers clusters.
For g-factor evidence, a windowed band plot is only benchmark output: the
certified route requires a complete complement and selects the physical edge by
CB/VB character, never by the largest spectral gap.

**Band gap:** approximately 2.035 eV in the current clean figure run, between the highest valence-like state ($E_V \approx -0.885$ eV) and the lowest conduction-like state ($E_C \approx 1.150$ eV) selected from the `parts.dat` band-character weights.

This is the effective wire gap within the solver's internal energy reference for this hard-wall GaAs cross-section. It is not directly comparable to a bulk band gap quoted on an absolute material reference because the zero of energy depends on the Hamiltonian convention used in the code. What matters for the wire physics is the separation between the valence-like and conduction-like manifolds and the ordering of the confined states.

Key observations from the corrected solver:

- Effective wire gap: ~2.035 eV
- Kramers degeneracy at $k_z = 0$: confirmed
- Lowest selected conduction edge: about 1.150 eV
- Highest selected valence edge: about -0.885 eV
- The subband spacing near the band edges is characteristic of a ~6.3 nm GaAs wire
- Near-parabolic dispersion around $k_z = 0$ for the lowest conduction-like branch

The main qualitative conclusion is unchanged: the square cross-section produces a ladder of confined 1D subbands, with a clear band-edge gap and approximately parabolic dispersion close to $k_z = 0$.

### 3.5 Subband classification and gap analysis

In a quantum wire, the band gap is not simply the bulk material gap but the energy difference between the highest occupied valence subband edge and the lowest unoccupied conduction subband edge. The gap depends on the wire geometry through the confinement energies:

$$E_{\text{gap}}^{\text{wire}} = E_{\text{CB,min}} - E_{\text{VB,max}} \approx 2.035 \text{ eV}$$

This is an effective gap defined entirely within the numerical spectrum of the wire calculation. For single-material hard-wall wires, that quantity is the robust observable to track across grids and parameter sweeps. Absolute comparisons to bulk reference energies need extra care because the solver output uses an internal Hamiltonian energy origin rather than a directly plotted vacuum-referenced band diagram.

The confinement reorganizes both valence-like and conduction-like states into a discrete 1D ladder. The GaAs rectangular wire gives an effective near-gap split of about 2.035 eV at $k_z = 0$ in the current figure run. This should be treated as a solver-internal confinement observable rather than a bulk-referenced band diagram. The key robust point is the appearance of a discrete near-gap ladder with Kramers-degenerate states at $k_z = 0$.

### 3.6 Wire vs. quantum well comparison

The following table compares the GaAs rectangular wire with the GaAs/Al$_{0.3}$Ga$_{0.7}$As quantum well studied in Chapter 02 (100 A well, 101 FD points):

| Property | QW (GaAs/Al$_{0.3}$Ga$_{0.7}$As, 100 A) | Wire (GaAs, $63 \times 63$ A) |
|----------|-------------------------------------------|-------------------------------|
| Confinement | 1D ($z$) | 2D ($x$, $y$) |
| Free directions | 2 ($x$, $y$) | 1 ($z$) |
| CB1 energy | 1.021 eV | 1.150 eV |
| VB1 energy | $-0.959$ eV | -0.885 eV |
| Effective gap | 1.980 eV | 2.035 eV |
| CB edge | 1.021 eV | 1.150 eV |
| Subband degeneracy | 2 (Kramers) | 2 (Kramers) |
| Dispersion | 2D sheets $E(k_\parallel)$ | 1D modes $E(k_z)$ |
| Matrix size | $808 \times 808$ | $3528 \times 3528$ |
| Storage | Dense | Sparse CSR |

The energy references differ because the QW uses the heterostructure band offset profile (GaAs well + AlGaAs barriers) while the wire is a single-material system with only hard-wall confinement. The wire's effective split of 2.035 eV is therefore best read as a confinement observable from the current sparse wire solve, not as a directly comparable heterostructure band gap.

### 3.7 Band structure and density plots

The wire figures below are computed from the current solver path. For the GaAs hard-wall wire, the gap scale and Kramers degeneracy are already on reasonably firm ground. The finite strained InAs/GaAs core-shell example remains `expected-rejection`: the separately published De Caro–Tapfer periodic-strip certificate is a distinct fixture and does not validate this route.

![Wire subband dispersion](../figures/wire_subbands.png)

*Figure 1: Subband dispersion $E(k_z)$ for the GaAs rectangular wire ($63 \times 63$ A cross-section, $21 \times 21$ grid). The corrected wire Hamiltonian produces a discrete near-gap ladder with an effective split of about 2.035 eV at $k_z = 0$. Points are plotted as sorted near-gap eigenvalues at each $k_z$ with zero-padding removed, so the figure does not imply branch continuity that the current output writer does not track robustly.*

![Wire charge density](../figures/wire_density_2d.png)

*Figure 2: Probability density $|F_n(x,y)|^2$ of selected wire subbands at $k_z = 0$, plotted over the wire cross-section. The lowest conduction-like state is center-peaked and $s$-like, while higher states develop nodal structure consistent with 2D box-like confinement in the square cross-section.*

---

## 4. The 2D Poisson Solver

### 4.1 Self-consistent Schrodinger-Poisson for wires

When the wire is doped or placed in an external electric field, the electrostatic potential $\phi(x,y)$ must be determined self-consistently with the quantum mechanical charge density. The wire SC loop follows the same iterative scheme as the QW case (Chapter 07), but the Poisson equation is now two-dimensional:

$$\frac{\partial}{\partial x}\left[\varepsilon(x,y)\frac{\partial \phi}{\partial x}\right] + \frac{\partial}{\partial y}\left[\varepsilon(x,y)\frac{\partial \phi}{\partial y}\right] = -\frac{\rho(x,y)}{\varepsilon_0}$$

where $\varepsilon(x,y)$ is the position-dependent dielectric constant and $\rho(x,y)$ is the charge density computed from the k.p eigenstates.

### 4.2 Box-integration discretization

The 2D Poisson equation is discretized using box integration on the $N_x \times N_y$ grid, the same approach as the 1D case (Chapter 07) extended to two dimensions. The divergence theorem converts the continuous equation to a flux balance over each grid cell:

$$\oint_{\partial \Omega_{ij}} \varepsilon \, \nabla\phi \cdot \hat{n} \, dl = -\frac{\rho_{ij} \, \Delta x \, \Delta y}{\varepsilon_0}$$

For interior cells, the line integral becomes a sum over the four cell faces. Each face flux is approximated as the product of the average dielectric constant, the face fraction (from the cut-cell geometry), and the finite difference approximation to $\partial\phi/\partial x$ or $\partial\phi/\partial y$. For cut cells at the wire boundary, the face fractions correctly weight the flux through partial faces.

The resulting sparse linear system is assembled in COO format, converted to CSR, and solved with the **MKL PARDISO** sparse direct solver (real unsymmetric, mtype=11). Dirichlet boundary conditions are imposed on all edges of the simulation domain.

### 4.3 Charge density and SC iteration

The charge density $\rho(x,y)$ is computed from the k.p eigenstates by integrating $|\psi(x,y)|^2$ weighted by the Fermi-Dirac occupation over all occupied subbands and $k_z$ values in the Brillouin zone:

$$\rho(x,y) = -e \sum_n \int \frac{dk_z}{2\pi} \, |\psi_n(x,y)|^2 \, f\!\left(\frac{E_n(k_z) - E_F}{k_B T}\right)$$

where the sum runs over all computed subbands and the integral over $k_z$ is discretized using a uniform grid with `SC_num_kpar` points up to `SC_kpar_max`. The `self_consistent_loop_wire` subroutine in `sc_loop.f90` orchestrates this iteration with optional DIIS (Pulay) acceleration for faster convergence, following the same mixing strategy as the QW case.

---

## 5. Published Example and Discussion

### 5.1 Reference: SOC effects in ZB InSb and WZ InAs nanowires

**P. E. Faria Junior, T. Campos, J. Fabian, G. M. Sipahi**, "Spin-orbit coupling effects in zinc-blende and wurtzite InSb and InAs nanowires," *Phys. Rev. B* **97**, 245402 (2018). [arXiv:1802.06734](https://arxiv.org/abs/1802.06734)

### 5.2 What the paper computes

This study calculates the electronic subband structure, g-factors, and spin-orbit coupling parameters for two families of semiconductor nanowires:

1. **Zinc-blende InSb nanowires** with cylindrical cross-section
2. **Wurtzite InAs nanowires** with cylindrical cross-section

Both are treated within the 8-band k.p framework, but with different Hamiltonian matrices reflecting the respective crystal symmetries. The key results include:

- **Subband dispersions** $E_n(k_z)$ showing the characteristic avoided crossings due to spin-orbit coupling. The zinc-blende [001] axis and wurtzite [0001] axis both align with the wire growth direction, producing quantized transverse modes with distinct spin textures.
- **Landé g-factors** for the lowest conduction subband as a function of wire radius. The paper demonstrates that narrow InSb wires exhibit g-factor values $|g| \gg 2$ (far from the free-electron value), with strong radius dependence. This enhancement arises from the band mixing between conduction and valence bands that is captured by the 8-band model but missed by simpler effective-mass approximations.
- **Rashba and Dresselhaus spin-orbit fields** extracted from the subband structure. In zinc-blende nanowires, the bulk inversion asymmetry (Dresselhaus effect) and structural inversion asymmetry from electric fields (Rashba effect) combine to produce a total spin-orbit field that depends on both the wire radius and the applied field.
- **Comparison between ZB and WZ crystal phases**, showing qualitatively different spin-orbit behavior: the wurtzite phase has an intrinsic Rashba-like spin splitting even without an external field, due to the built-in polar asymmetry along the c-axis.

### 5.3 g-factor vs. radius: qualitative physics

One of the central results of Faria Junior et al. is the radius dependence of the Landé g-factor in ZB InSb nanowires. The qualitative discussion uses the same Löwdin partitioning as the certified route. Literature often writes its schematic matrix elements as momentum, but this implementation uses the canonical raw operators $M_\alpha = dH/dk_\alpha$ in eV Å and applies the physical normalization in the g-factor consumer:

$$g = g_{\text{free}} - \frac{2}{\hbar^2/(2m_0)} \sum_{l} \frac{|\langle \text{CB1} | M | l \rangle|^2}{E_l - E_{\text{CB1}}}$$

where the certified implementation replaces this schematic expression with the
complete-complement, target-subspace response. As the wire radius decreases:

1. **The subband spacing changes** (often scaling roughly as $\sim 1/R^2$),
   but the target identity and matrix elements change with it. The direction of
   the g-factor change is not universal.

2. **The raw operator matrix elements** $\langle \text{CB1} | M | l \rangle$ are modified by the stronger confinement. In narrow wires, the wavefunctions are more localized and the overlap integrals can either increase or decrease depending on the symmetry of the subbands involved.

3. **Band mixing is enhanced** in narrow wires because the confinement mixes CB and VB character more strongly. The 8-band k.p model captures this self-consistently: the CB1 state acquires significant valence-band admixture, which amplifies the remote-band contribution to the g-factor.

The cited InSb radius dependence is a literature trend, not a certified claim
about every wire fixture. In this repository it remains benchmark-only until a
complete-spectrum, target-stable, independently validated radius ladder exists.

The anisotropy $g_{\perp} \neq g_{\parallel}$ (transverse vs. axial components) also depends on radius: in a cylindrical wire, $g_{xx} = g_{yy}$ by rotational symmetry, but $g_{zz}$ (along the wire axis) differs because the confinement geometry breaks the cubic symmetry of the bulk crystal. An applied transverse electric field further breaks the rotational symmetry, introducing a Rashba contribution that mixes the g-tensor components.

### 5.4 What this code currently supports

The zinc-blende InSb nanowire portion is supported by the current wire mode (`confinement = "wire"`) with the corrected Hamiltonian:

- **Subband structure:** Rectangular and circular wire geometries, sparse wire assembly, and confined 1D subbands are implemented and regression-tested. The corrected off-diagonal terms (S, SC, R, RC, PZ) produce qualitatively reasonable subband dispersions. The GaAs rectangular-wire gap scale and Kramers degeneracy are already supported by the current validation suite, while the InAs/GaAs core-shell example remains qualitative until the external wire benchmark suite is completed.
- **g-factor machinery:** The certified wire route uses physical CB/VB target
  selection, a complete spectrum, x/y CSR commutators, and the z `g3`
  derivative. The accepted GaAs 7x7 fixture is the numerical certification
  anchor. The InSb rectangular-wire result below remains benchmark-only because
  its windowed/coarse route is not a complete-spectrum certification.
- **Electric field effects:** External fields can be applied through the `[external_field]` section, so symmetry-breaking studies are possible in principle. At present these runs should be treated as exploratory until the field-dependent wire trends are benchmarked against the literature.

Example configuration for a circular InSb wire:

```toml
confinement = "wire"

[wave_vector]
mode = "kz"
max = 0.05
nsteps = 11

[wire]
nx = 41
ny = 41
dx = 1.0
dy = 1.0

[wire.geometry]
shape = "circle"
radius = 20.0

[[region]]
material = "InSb"
inner = 0.0
outer = 100.0

[bands]
num_cb = 2
num_vb = 4
```

### 5.5 What is missing for full reproduction

| Feature | Status | Notes |
|---------|--------|-------|
| Circular wire geometry | Implemented in `geometry.f90` | `grid_init_circle` with analytical chord intersection |
| InSb material parameters | Available in `parameters.f90` | Zinc-blende parameters from Vurgaftman 2001 |
| Wire g-factor calculation | Implemented | certified route in `gfactor_certification.f90` |
| Wurtzite 8-band Hamiltonian | **Not implemented** | Requires entirely new $8 \times 8$ Hamiltonian with wurtzite symmetry, different basis functions |
| Wurtzite material parameters | **Not in `parameters.f90`** | Need InAs WZ parameters from DFT/experiment (Winkler 2003) |
| Rashba parameter extraction | Not automated | Can be extracted manually from subband spin splittings at finite $k_z$ |

The current ZB InSb wire path now produces regression-backed subband structure and provisional g-factor outputs with the fixed Hamiltonian. The remaining gap to a full literature reproduction is quantitative: a systematic convergence study and radius-dependent benchmark against published data. The wurtzite InAs portion still requires a major new feature: a dedicated wurtzite Hamiltonian and parameter set.

### 5.6 Quantitative Benchmarks (Corrected Wire Solver)

The wire solver was corrected in two stages: first the off-diagonal 8-band terms were fixed, then the 2D boundary/operator initialization was audited against the regenerated figures. The relevant corrections are:

1. **S/SC terms**: Replaced the incorrect combined gradient $(d/dx + d/dy)$ with the correct complex directional operators $(d/dx \mp i\,d/dy)$, built from separate `kpterms_2d(14)` and `kpterms_2d(15)` with complex coefficients.
2. **PZ term**: Changed from spatial gradient $i\,P\,(d/dx + d/dy)$ to the correct diagonal $-i\,k_z\,P(x,y)$ (since $z$ is the free propagation direction).
3. **R/RC terms**: Added the missing 2D anisotropic spatial derivatives $\gamma_2(d^2/dx^2 - d^2/dy^2)$ and cross-derivative $2i\gamma_3\,d^2/dx\,dy$ alongside the existing $k_z^2$ diagonal term, via the new `kpterms_2d(16)` operator.
4. **2D boundary operators**: Rectangular all-one face fractions are no longer passed through the cut-cell row-sum path, first-derivative boundary signs are preserved, and inactive cells in non-rectangular grids are moved outside the physical eigenvalue window so they cannot appear as zero-energy modes.

**Table 5.1:** Wire benchmark values after Hamiltonian and boundary-operator correction.

| System | Quantity | Value | Notes |
|--------|----------|-------|-------|
| GaAs wire (63x63 A, 21x21) | Effective near-gap split | 2.035 eV | Current clean figure run; character-selected edges |
| GaAs wire (63x63 A, 21x21) | Kramers degeneracy at $k_z=0$ | Confirmed | Most robust near-gap validation point |
| InAs/GaAs core-shell (80 A core, 30x30) | Effective near-edge split | ~0.775 eV | Benchmark-only; current free-boundary strain route |
| InAs/GaAs core-shell (80 A core, 30x30) | Lowest CB-like state | 0.292 eV, ~94% CB | Benchmark-only; core-confined operational output |
| InAs/GaAs core-shell (80 A core, 30x30) | Wavefunction localization | Core-confined | Benchmark-only qualitative sanity check; no physical wire-strain claim |
| GaAs wire (30x30 A, 7x7) | $g_x=g_y$ | $1.615$ | Certified numerical route; square cross-section |
| GaAs wire (30x30 A, 7x7) | $g_z$ | $5.462$ | Certified numerical route; finite-field check |
| InSb wire (55x55 A, 11x11) | $g_x,g_y,g_z$ | $\approx -49.94,-50.05,-49.97$ | Benchmark-only; coarse/windowed route |

The InSb row is regression/benchmark evidence, not a complete-complement
certificate. The GaAs certified row is defined by
`tests/regression/configs/wire_gaas_k0_complete.toml`; its independent
finite-field oracle covers only $g_z$, while DENSE/FEAST parity covers the
complete route.

---

## 6. Discussion

### 6.1 Grid resolution and convergence

The wire mode introduces two independent grid resolution parameters, $N_x$ and $N_y$, with spacings $\Delta x$ and $\Delta y$. Convergence requires both to be fine enough to resolve the envelope function oscillations within the wire. The grid spacing should satisfy $\Delta x, \Delta y \ll \lambda_{\text{envelope}} / 2$, where $\lambda_{\text{envelope}}$ is the shortest characteristic length scale of the confined wavefunction.

For second-order FD, the energy error scales as $O(\Delta x^2 + \Delta y^2)$. Higher-order schemes (`FDorder = 4, 6, ...`) improve convergence but increase the stencil width, which increases the number of nonzeros per row in the sparse matrices. The memory and compute cost scales roughly as $O(N_{\text{grid}} \times \text{FDorder}^2 \times 64)$ for the full 8-band Hamiltonian.

A practical guideline: for typical III-V semiconductor wires with cross-section dimensions of 10--50 nm, $N_x = N_y = 40\text{--}80$ with `FDorder = 2` gives sub-meV convergence for the lowest subbands. For tight confinement or high-accuracy g-factors, `FDorder = 4` with finer grids is recommended.

### 6.2 Memory scaling

The wire Hamiltonian dimension is $8 N_{\text{grid}}$, where $N_{\text{grid}} = N_x \times N_y$. The number of nonzeros scales as $O(8^2 \times N_{\text{grid}} \times w)$ where $w$ is the stencil width (e.g., $w = 5$ for 2nd-order 2D Laplacian). For a $50 \times 50$ grid with second-order FD:

- $N_{\text{grid}} = 2500$, matrix dimension = 20,000
- NNZ per block $\approx 2500 \times 5 = 12{,}500$
- Total NNZ $\approx 64 \times 12{,}500 + \text{profile diagonal} \approx 800{,}000$
- Memory for CSR: about 25 MB (complex*16 values + integer indices)

This fits comfortably in RAM on any modern workstation. For grids up to $200 \times 200$ ($N_{\text{grid}} = 40{,}000$, dimension 320,000), the memory requirement is still manageable (about 4 GB), but the eigenvalue solve becomes the bottleneck. The FEAST solver with an appropriate energy window is essential for such sizes.

### 6.3 COO cache: accelerating $k_z$ sweeps

The COO-to-CSR mapping is cached in the `wire_coo_cache` type. On the first $k_z$ point, the full sort-merge-build pipeline runs once ($O(\text{NNZ} \log \text{NNZ})$). On all subsequent points, only the values are updated in $O(\text{NNZ})$ time, because the sparsity pattern (which entries exist) is independent of $k_z$ -- only the numerical values change.

This optimization reduces the Hamiltonian assembly cost for large $k_z$ sweeps by a factor of roughly $\log(\text{NNZ})$, which is significant for production calculations with hundreds of $k_z$ points.

### 6.4 Boundary conditions and wire shape

The FD discretization imposes hard-wall (Dirichlet) boundary conditions at the grid edges: the envelope function is zero at the boundary. For rectangular wires, this is physically correct when the barrier material has a large band offset. For non-rectangular shapes, the cut-cell immersed boundary handles the smooth boundary correctly, but the outer grid boundary still imposes hard walls. The simulation domain must be large enough that the wavefunction decays to negligible amplitude before reaching the outer boundary.

For core-shell wires (e.g., InAs core with GaAs shell), multiple regions with different band offsets create a more realistic confinement profile. The inner/outer distances in the `region_spec` type define concentric annular regions.

### 6.5 Limitations and tips

**Current limitations:**
- The free propagation direction is fixed to $z$ (the wire is 2D-confined in the $x$-$y$ plane; `conf_direction()` returns a `'w'` sentinel for wire mode, not an axis)
- The grid is uniform (no adaptive mesh refinement)
- Self-consistent Schrodinger-Poisson for wires uses the 2D Poisson solver `solve_poisson_2d` with box integration and cut-cell support
- Strain is integrated into the wire band-structure pipeline through the 2D
  strain solver and is written to `output/strain.dat`; the finite
  InAs/GaAs core-shell route remains `expected-rejection` because it lacks an
  external, boundary-matched physical reference
- FEAST convergence warnings (`info=3`, subspace too small) are failures for a
  g-factor certification because they can omit the Löwdin complement. Narrowing
  the window or increasing `m0` may repair a benchmark solve; certification
  still requires an explicit complete-spectrum attestation.
- Boundary treatment uses hard-wall (Dirichlet) conditions at the grid edges. For wires where the wavefunction decays slowly (e.g., shallow confinement), the domain must be large enough to prevent artifacts

**Tips for production calculations:**
- Start with a coarse grid ($N_x = N_y = 20$) to verify the geometry and subband ordering, then refine
- Use `FDorder = 2` for initial exploration; switch to `FDorder = 4` for final results
- For `method = "FEAST"`, set `emin`/`emax` in the `[solver]` section tightly around the expected subband energies. When `emin = 0` and `emax = 0` (auto), the solver uses Gershgorin bounds internally
- For g-factor calculations, use the accepted complete-spectrum fixture first,
  then run a target-stable resolution ladder. There is no universal
  `FDorder`/grid-size prescription: the current certified wire evidence is
  deliberately labelled a finite-resolution $k_z=0$ result.
- The COO cache is automatically enabled for $k_z$ sweeps; no user configuration is needed
- When using non-rectangular shapes, verify that `cell_volume` and `face_fraction` arrays are correct by checking that the total active area matches the analytical cross-section area

---

## 7. Computed Example: Strained InAs/GaAs Core-Shell Wire (expected-rejection)

> **WIRE_STRAIN_EVIDENCE_STATUS: expected_rejection_not_a_physical_certificate**
>
> This entire strained-wire section is operational benchmark material under an
> `expected_rejection` physical status. The current free-sidewall wire route
> has no boundary-matched physical reference: homogeneous [001] biaxial strain
> is not an oracle for this route. Therefore the HH/LH labels, edge energies,
> strain shifts, and any optical discussion below are not a physical
> certificate. The separate De Caro–Tapfer periodic-strip certificate does not
> promote this finite core-shell route; there is no physical HH/LH edge
> certificate and no optical certificate here.

### 7.1 Motivation

The GaAs rectangular wire studied in Section 3 was a single-material system with hard-wall confinement. A more realistic -- and technologically important -- structure is a heterostructure core-shell wire, where the confinement arises from the band offsets between two lattice-mismatched semiconductors. The InAs/GaAs system is a canonical example: InAs has a lattice constant 7.2% larger than GaAs ($a_{\text{InAs}} = 6.058$ A vs.\ $a_{\text{GaAs}} = 5.653$ A), so an InAs core embedded in a GaAs matrix is under compressive strain. This strain shifts the band edges via the Bir-Pikus Hamiltonian, modifying the confinement potential and subband structure in ways that a simple unstrained calculation cannot capture.

### 7.2 Input configuration

The following config defines a rectangular $150 \times 150$ A simulation domain with a $30 \times 30$ grid ($\Delta x = \Delta y = 5$ A). The inner region (0--40 A from center) is InAs; the outer region (40--150 A) is GaAs. Strain is computed using the continuum elasticity solver with GaAs as the reference substrate:

```toml
confinement = "wire"
FDorder = 2

[wave_vector]
mode = "kz"
max = 0.01
nsteps = 2

[wire]
nx = 30
ny = 30
dx = 5.0
dy = 5.0

[wire.geometry]
shape = "rectangle"
width = 150.0
height = 150.0

[[region]]
material = "GaAs"
inner = 40.0
outer = 150.0

[[region]]
material = "InAs"
inner = 0.0
outer = 40.0

[bands]
num_cb = 4
num_vb = 8

[strain]
reference = "GaAs"
solver = "pardiso"
```

The `[strain]` section activates the continuum elasticity solver, which computes the full strain tensor $\varepsilon_{ij}(x,y)$ on the wire cross-section. The Bir-Pikus deformation potentials then shift the band edges at each grid point before the Hamiltonian is assembled.

![Wire geometry and confinement potential for the rectangular InAs/GaAs core-shell wire. The InAs core forms a deep potential well for electrons within the GaAs barrier.](../figures/wire_geometry_potential.png){ width=80% }

### 7.3 Band-edge profile: strain-induced confinement

![InAs/GaAs wire band-edge profile](../figures/wire_inas_gaas_profile.png)

*Figure 3: Conduction band edge $E_C(x,y)$ for the strained InAs/GaAs core-shell wire. The InAs core (interior of the dashed white circle, radius 40 A) forms a deep potential well for electrons due to the large conduction band offset between strained InAs and GaAs.*

The band-edge profile reveals the physics of strained heterostructure confinement. The plotted profile is the **effective strained band-edge profile** used by the Hamiltonian, not the raw unstrained material offsets. In the current run summary, the InAs core center sits near:

- $E_C^{\rm strained} \approx -0.021$ eV
- $E_V^{\rm strained} \approx -0.578$ eV for the top valence edge
- Effective local core gap $\approx 0.557$ eV

At the GaAs shell (far from the core), the same run reports approximately:

- $E_C^{\rm strained} \approx 0.67$ eV away from the outer corners
- $E_V^{\rm strained} \approx -0.78$ eV
- Local shell gap $\approx 1.45$ eV

The resulting band offsets are:

- **Conduction band offset** $\Delta E_C \approx 0.69$ eV (Type I, electrons confined in InAs)
- **Valence band offset** $\Delta E_V \approx 0.20$ eV (Type I, holes confined in InAs)

The strain modifies the band edges through the Bir-Pikus mechanism. Under the compressive biaxial strain in the InAs core (the core is squeezed to match the GaAs lattice in the cross-section plane), the hydrostatic component shifts both $E_C$ and $E_V$, while the shear component splits the heavy-hole and light-hole valence bands. In the current run set this corresponds to a local strained-core gap near 0.557 eV, compared with the unstrained InAs value of 0.354 eV (Vurgaftman 2001). That shift is qualitatively consistent with the expected Bir-Pikus response, but the exact offsets should still be treated as run-derived rather than externally benchmarked values.

### 7.4 Subband dispersion

![InAs/GaAs wire subband dispersion](../figures/wire_inas_gaas_subbands.png)

*Figure 4: Subband dispersion $E(k_z)$ for the InAs/GaAs core-shell wire. The plot shows sorted near-edge eigenvalues at each $k_z$ with zero-padding removed; it should not be read as branch-continuous tracking. The dispersion uses only a small number of $k_z$ points (sufficient for a qualitative overview but not for tracking individual band branches). The $k_z = 0$ edge labels come from band-character weights in `parts.dat`.*

The subband structure differs markedly from the unstrained GaAs wire of Section 3. Key observations:

1. **Band gap**: The character-selected near-edge split in the current figure is approximately 0.775 eV, with the VB top near -0.483 eV and the CB bottom near 0.292 eV at $k_z=0$. This is a run-derived strained-wire gap on a coarse 30x30 grid, not yet a converged nextnano benchmark.

2. **CB-like manifold**: The lowest selected CB-like edge has about 94% CB character and is confined in the InAs core. This fixes the previous non-Hermitian interface artifact, where the nominal CB edge was an interface-weighted mixed state.

3. **VB subband spacing**: The near-gap valence states span a broad, non-uniform energy range, with pairs of nearly degenerate states reflecting the approximate square symmetry of the wire cross-section (analogous to the unstrained GaAs wire in Section 3).

4. **Non-parabolic dispersion**: Both CB1 and the VB top show significant non-parabolicity in their $E(k_z)$ dispersion. This is a hallmark of the 8-band k.p model, where band mixing between conduction and valence bands introduces $k^3$ and higher-order corrections to the parabolic approximation. The non-parabolicity is particularly strong in InAs due to its small band gap and large spin-orbit coupling.

### 7.5 Wavefunction cross-sections

![InAs/GaAs wire wavefunctions](../figures/wire_inas_gaas_wavefunctions.png)

*Figure 5: Probability density $|\psi(x,y)|^2$ for selected near-edge states at $k_z = 0$. The dashed white circle marks the InAs/GaAs material boundary. The lowest CB-like state is now centered and core-confined, as expected for a Type-I InAs/GaAs core-shell wire.*

The wavefunction plots now show the expected Type-I confinement pattern:

- **Near-edge VB-like states**: The plotted VB-like states are confined in and around the InAs core, with shapes affected by HH-LH-SO mixing and the approximate square grid symmetry. Individual states in near-degenerate manifolds can choose arbitrary orientations, so these panels should be interpreted as representative basis vectors, not unique angular-momentum eigenstates.

- **CB-like state**: The selected CB-like edge state has about 94% CB character and is centered in the core. This is an operational observation from the coarse run only; it is not a boundary-matched physical edge identity or an external-tool comparison.

This figure is now a qualitative sanity check for the strained heterostructure path. It is still not a quantitative nanowire benchmark: the grid is coarse, the $k_z$ sweep has only two points, and a full comparison requires convergence against grid spacing, energy window, and sparse subspace size.

### 7.6 Strain effects: HH-LH splitting

The strain tensor in the InAs core has a strong biaxial component (compressive in the $x$-$y$ plane) and a tensile component along the wire axis $z$ (via the Poisson effect). The resulting Bir-Pikus shifts split the heavy-hole (HH, $J_z = \pm 3/2$) and light-hole (LH, $J_z = \pm 1/2$) bands:

$$P_\varepsilon = -a_v \,\text{Tr}(\varepsilon), \qquad Q_\varepsilon = \tfrac{b}{2}\bigl(\varepsilon_{zz} - \tfrac{1}{2}(\varepsilon_{xx} + \varepsilon_{yy})\bigr)$$

$$\Delta E_{\text{HH}} = -P_\varepsilon + Q_\varepsilon, \qquad \Delta E_{\text{LH}} = -P_\varepsilon - Q_\varepsilon$$

where $a_v$ is the hydrostatic valence deformation potential and $b$ is the shear deformation potential. The code's convention (from `compute_bp_scalar` in `strain_solver.f90`) defines $P_\varepsilon = -a_v \,\text{Tr}(\varepsilon)$ with an explicit sign flip, so every consumer negates it. $Q_\varepsilon$ uses $b/2$ (not the full $b$) and the form $\varepsilon_{zz} - (\varepsilon_{xx}+\varepsilon_{yy})/2$ rather than $\varepsilon_{xx}+\varepsilon_{yy}-2\varepsilon_{zz}$. This formula is included to explain the implementation, not to certify the current wire tensor or assign a physical HH/LH edge. No optical selection-rule or polarization claim follows from this benchmark-only output.

### 7.7 Comparison with unstrained GaAs wire

| Property | GaAs wire (Section 3) | InAs/GaAs core-shell wire |
|----------|----------------------|---------------------------|
| Confinement | Hard-wall (Dirichlet) | Band offsets + strain |
| Cross-section | $63 \times 63$ A | 80 A diameter core |
| Grid | $21 \times 21$ | $30 \times 30$ |
| Band gap (wire) | 2.035 eV | 0.775 eV |
| CB-like states in plotted window | 6 | 26 |
| CB1 confinement shift | Character-selected edge at 1.150 eV | Core-confined edge at 0.292 eV |
| CB offset | None (hard wall) | ~0.69 eV |
| Strain | None | Compressive in core |
| Matrix size | $3528 \times 3528$ | $7200 \times 7200$ |

The InAs/GaAs wire has a smaller selected near-edge split (~0.775 eV vs.\ ~2.035 eV for the hard-wall GaAs wire in Section 3). This is a run-derived benchmark comparison only; it is not a physical strain-edge certificate. The next step is a dedicated boundary-matched reference with grid convergence and character tracking that remains reliable at every $k_z$ point.

---

## Verification

This lecture's derivations can be verified by running the executable lecture-test pair:

```bash
make lecture-08
```

or directly:

```bash
python3 scripts/lecture_08_wire.py
```

### Code-Output Anchors

Running `wire_gaas_rectangle.toml` produces:
- **Wire subbands**: computed for 21x21 grid; dense-sparse eigenvalue agreement
- **Near-edge spectrum**: a discrete wire ladder with backend-parity evidence;
  the effective wire gap is run-derived and is not a bulk-gap certification.

![Overlay plot](figures/lecture_08_wire_subbands.png)

### Evidence status

`A08-GAAS` and `A08-PARITY` are numerically certified by the wire verification
ladder and the dense/FEAST consistency gate. `A08-CORE-SHELL` remains
`expected-rejection`: its reproducible profile and output are operational
evidence, not a physical strain certificate. The separate De Caro–Tapfer
periodic-strip certificate is recorded in the strain/SP matrix, but it is not a
certificate for the finite core-shell route. The HH/LH discussion, edge
energies, and optical discussion in Section 7 are benchmark-only and do not
constitute a physical certificate or optical certificate. The wire g-factor discussion is `A08-GFACTOR`
benchmark-only and owned by the Chapter 05 certification route; this chapter
does not duplicate that evidence. The effective gap is an internal
confinement observable, not a bulk-referenced material gap.

See the [applied evidence ledger](evidence/applied-bandstructure.md) for
configuration, backend, representation, and artifact provenance. See the
[strain/SP evidence matrix](evidence/strain-validation.json) for the physical
boundary and explicit wire rejection policy.
