# Comprehensive Physics and Performance Audit

> **Historical session snapshot:** This report was reconciled against
> `HEAD=0be016f` on 2026-08-23 and is retained as supporting detail only. It
> is not current status authority; use `docs/plans/BACKLOG.md`,
> `docs/plans/REVIEW.md`, and the focused active trackers under `.scratch/`.

**Date:** 2026-08-23
**Repository:** `8bandkp-fdm` (8-Band $\mathbf{k}\cdot\mathbf{p}$ Finite Difference Method)
**Branch / Target:** `feat/bdg-u13-bloch-pfaffian` (reconciled against `HEAD=0be016f` and live worktree)
**Scope:** Physics formulations, numerical verification gates, sparse linear algebra, eigensolver pipelines, parallel performance, and complete lifecycle reconciliation across `.scratch/`, `docs/plans/`, and `docs/superpowers/`.

---

## 1. Executive Summary

The `8bandkp-fdm` codebase provides a solid, highly disciplined implementation of the 8-band Kane $\mathbf{k}\cdot\mathbf{p}$ model for semiconductor heterostructures across bulk, 1D quantum well (QW), 2D quantum wire, Landau level, and Bogoliubov–de Gennes (BdG) topological superconductor configurations. The codebase features strict Single Source of Truth (SSOT) design tables for $\mathbf{k}\cdot\mathbf{p}$ block topology, Bir–Pikus strain Hamiltonian blocks, and Zeeman coupling matrices, coupled with certified eigensolver result provenance and extensive structural testing (177 CTest targets).

However, a thorough audit across the physics formulations, test suites, and performance hot paths reveals critical **scientific evidence boundaries** and **high-impact performance bottlenecks**.

```mermaid
graph TD
    subgraph Physics_Blockers["Critical Scientific Priorities (P0/P1)"]
        U13["U13 Bloch/Pfaffian Invariant<br/>(Lattice BZ, Endpoint PHS, S1/S2 Agreement, True BZ-min Gap)"]
        WSTRAIN["Wire Strain Axis & Traction<br/>(Rotate PDE axes to active x-y/z wire, Zero Total Traction)"]
        LOWDIN["Löwdin Machine Provenance<br/>(Derive Completeness from Solver Specs, not Strings)"]
        BDGLDOS["BdG LDOS Verification Fix<br/>(Parse 3 columns, Assert Non-vacuous Zero-Bias Peak)"]
        SCSP["QW SP Publication Gate<br/>(Resolve 81-pt k-par Timeout, Certify Strain+SP Jointly)"]
    end

    subgraph Performance_Gains["Top Performance Candidates (P1/P2)"]
        QWCSR["A1: Persistent QW CSR Structure<br/>(Value-only updates, O(NNZ) scatter, Reuse Sentinel Structure)"]
        QWOPT["A2: CSR-Native QW FEAST Optics<br/>(Bypass dense-to-CSR conversion inside k-loop)"]
        WIREBLK["A3: Copy-Free Wire Block Selection<br/>(Eliminate 12 allocatable CSR assignments per assembly)"]
        CSRCONV["A4: Unified Dense-to-CSR Converter<br/>(Retire pure-Fortran insertion sort in utils)"]
        OPTSCR["A5: Shared Optical Scratch & SpMV<br/>(Compute velocity matrix elements once per k-point)"]
    end
```

### Key Audit Conclusions

1. **Physics Integrity:**
   - **No basis changes:** The 8-band basis ordering ($|3/2, \pm 3/2\rangle$, $|3/2, \pm 1/2\rangle$, $|1/2, \pm 1/2\rangle$, $|S, \pm 1/2\rangle$), material parameters, operator stencils, and SSOT tables must remain strictly unchanged.
   - **Wire Strain Physics (P0):** The wire Navier–Cauchy PDE solves for axial displacement along $x$ with transverse plane $y\text{--}z$, but the physical wire is an $x\text{--}y$ cross-section with $z$-axis propagation. The recovered strain currently injects axial mismatch into $\varepsilon_{xx}$ instead of $\varepsilon_{zz}$ and shear into $\varepsilon_{yz}$ instead of $\varepsilon_{xy}$. Furthermore, zeroing displacement-flux stencils fails to enforce zero total traction when eigenstrain is present.
   - **BdG Topological Invariant U13 (P0):** The U13 stack builder samples a local near-$\Gamma$ interval ($[-0.001, 0.001]\,\text{Å}^{-1}$) rather than a compact Brillouin zone $[-\pi/R, \pi/R]$, evaluates $S_2$ on a single slice while $S_1$ spans the stack, reports $z_2=0$ with an $S_1/S_2$ sign disagreement at both $B=0$ and $B=5\,\text{T}$, and extracts a single-slice reference gap rather than the true BZ-minimum gap $\min_k E_+(k)$.
   - **Löwdin g-Factor Provenance (P1):** The Löwdin partitioning core accepts any non-empty string as a "completeness certificate" and marks `complete_complement = .true.` even when the solver returned an incomplete windowed spectrum.
   - **BdG LDOS Verifier Defect (P1):** The spectral verifier parses a 3-column `(r, E, LDOS)` file as 2 columns, causing the zero-bias Majorana peak check to evaluate site index rather than energy, which silently skips the peak assertion.

2. **Computational Performance:**
   - **QW CSR Structure Reuse (A1):** The QW FEAST band structure path rebuilds CSR sorting maps and calls allocating `csr_add` helpers at every $k$-point because `HT_csr_loc` is deallocated after each solve. Switching to persistent structure lifetime and value-only updates (symmetric to the wire implementation) yields an immediate $O(\text{NNZ} \log \text{NNZ}) \to O(\text{NNZ})$ speedup.
   - **CSR-Native FEAST Optics (A2):** QW FEAST optics builds a dense $8N \times 8N$ Hamiltonian and invokes dense-to-CSR conversion (two full dense scans, COO allocation, and sorting) at every single $k$-point in the optical integration loop. Routing directly through `ZB8bandQW_csr` eliminates this overhead.
   - **Wire Assembly Allocatable Copies (A3):** `insert_main_blocks` in [`src/physics/hamiltonian_wire.f90`](../../../src/physics/hamiltonian_wire.f90#L1139-L1170) assigns 12 allocatable `type(csr_matrix)` objects into a local array, causing deep copies of `values`, `colind`, and `rowptr` on every assembly. A copy-free tag selection eliminates this allocation churn.
   - **Optical Scratch & Matrix Elements (A5):** Absorption, gain, spontaneous emission, and ISBT each allocate a temporary `Ytmp(dim)` array and repeat the 3-axis SpMV and dot products for identical wavefunctions. Computing transition matrix elements once per $(v, c)$ pair saves $3\times$ redundant SpMVs per enabled spectrum.

---

## 2. Standards of Evidence

To prevent conflating software execution with physical truth, this audit enforces four distinct evidence levels:

| Level | Definition | Verification Standard |
|---|---|---|
| **Implemented** | Source code path exists and compiles. | Compilation and linker pass in Debug & Release modes. |
| **Tested** | Automated regression or unit test executes the path. | CTest target exits 0; output format matches expected shape. |
| **Numerically Certified** | Invariant, residual, orthogonality, or boundary contract verified. | Machine-checked residuals: $\|H\psi - E\psi\| < \text{tol}$, $\langle\psi_i|\psi_j\rangle = \delta_{ij}$, PHS $\mathcal{C}H(k)\mathcal{C}^{-1} = -H(-k)$. |
| **Physically Validated** | Matches analytical theory, external benchmark, or published experiment. | Agreement within physical tolerance against analytical limits (e.g. Bir–Pikus shifts, Landau levels, Kitaev chain) or external codes (e.g. `kdotpy`, nextnano). |

> [!IMPORTANT]
> A passing exit code, green CTest row, or smooth plot does **not** constitute physical validation. Physical claims must trace to certified physical references.

---

## 3. Comprehensive Physics Audit

```mermaid
graph LR
    subgraph Core_Physics["Physics Subsystems"]
        H["8-Band k·p<br/>Hamiltonian"] --> G["g-Factor &<br/>Löwdin"]
        H --> O["Optical Spectra<br/>& Excitons"]
        H --> T["Topology &<br/>BdG Superconductivity"]
        H --> SC["Schrödinger-Poisson<br/>Self-Consistent Loop"]
        S["Navier-Cauchy<br/>Strain PDE"] --> H
    end
```

### 3.1 8-Band $\mathbf{k}\cdot\mathbf{p}$ Hamiltonian Foundation

- **Basis Ordering & Spinor Convention:**
  The basis is fixed in [`src/physics/AGENTS.md`](../../../src/physics/AGENTS.md#L70-L76):
  $$\begin{aligned}
  |1\rangle &= |3/2, +3/2\rangle = -\frac{1}{\sqrt{2}}|(X+iY)\uparrow\rangle & (\text{HH}\uparrow) \\
  |2\rangle &= |3/2, +1/2\rangle = -\frac{1}{\sqrt{6}}|(X+iY)\downarrow\rangle + \sqrt{\frac{2}{3}}|Z\uparrow\rangle & (\text{LH}\uparrow) \\
  |3\rangle &= |3/2, -1/2\rangle = \frac{1}{\sqrt{6}}|(X-iY)\uparrow\rangle + \sqrt{\frac{2}{3}}|Z\downarrow\rangle & (\text{LH}\downarrow) \\
  |4\rangle &= |3/2, -3/2\rangle = \frac{1}{\sqrt{2}}|(X-iY)\downarrow\rangle & (\text{HH}\downarrow) \\
  |5\rangle &= |1/2, +1/2\rangle = -\frac{1}{\sqrt{3}}|(X+iY)\downarrow\rangle - \frac{1}{\sqrt{3}}|Z\uparrow\rangle & (\text{SO}\uparrow) \\
  |6\rangle &= |1/2, -1/2\rangle = -\frac{1}{\sqrt{3}}|(X-iY)\uparrow\rangle + \frac{1}{\sqrt{3}}|Z\downarrow\rangle & (\text{SO}\downarrow) \\
  |7\rangle &= |S, +1/2\rangle = |S\uparrow\rangle & (\text{CB}\uparrow) \\
  |8\rangle &= |S, -1/2\rangle = |S\downarrow\rangle & (\text{CB}\downarrow)
  \end{aligned}$$
- **Spatial Indexing & Band-Major Layout:**
  All grid indices follow $\text{idx} = (\text{band}-1) N_{\text{grid}} + \text{spatial\_index}$. This spatial locality ensures fast band-block slicing and clean block operations.
- **SSOT Block Table:**
  The 52-entry table in [`src/physics/hamiltonian_blocks.f90`](../../../src/physics/hamiltonian_blocks.f90) (`get_kp_block_table`) and block formula resolver (`resolve_kp_term`) correctly centralize the operator definitions for $Q, T, S, R, P_z, P_\pm, A, Q-T, 0.5(Q+T)$.
- **Heterojunction Ordering:**
  Operator discretization uses symmetric Burt–Foreman operator orderings ($\partial_z \gamma(z) \partial_z$) across material interfaces in [`src/math/finitedifferences.f90`](../../../src/math/finitedifferences.f90).

---

### 3.2 Strain Physics & Bir–Pikus Formulations

#### A. Bulk and Quantum Well Strain (Physically Validated)
- **Bulk:** Hydrostatic and shear shifts match analytical Bir–Pikus eigenvalues and independent `kdotpy` benchmarks for compressive ($\text{InAs}/\text{GaAs}$) and tensile ($\text{GaAs}/\text{InP}$) conditions.
- **Quantum Well:** Biaxial strain is computed analytically from lattice mismatch $\varepsilon_{xx} = \varepsilon_{yy} = (a_{\text{sub}} - a_{\text{layer}})/a_{\text{layer}}$, $\varepsilon_{zz} = -2(C_{12}/C_{11})\varepsilon_{xx}$, with shear $\varepsilon_{ij} = 0$. Subband character tracking, band edge movements, and grid refinement pass numerical certification.

#### B. Quantum Wire Strain PDE & Boundary Physics (P0 Scientific Risk)
- **Problem 1: Axis Mismatch between PDE and Wire Geometry.**
  In [`src/physics/strain_pde.f90`](../../../src/physics/strain_pde.f90#L102-L137), the Navier–Cauchy elastostatic equation is solved in a 2D plane with displacement vector $(u_y, u_z)$ and fixed axial strain $\varepsilon_{xx}^{\text{fixed}}$. However, the physical quantum wire defined in [`src/physics/hamiltonian_wire.f90`](../../../src/physics/hamiltonian_wire.f90) has its cross-section in the $x\text{--}y$ plane with free propagation along $z$.
  When [`src/physics/strain_solver.f90`](../../../src/physics/strain_solver.f90#L370-L376) constructs the Bir–Pikus blocks, it reads `strain_out%eps_xx`, `eps_yy`, `eps_zz`, and `eps_yz` directly:
  ```fortran
  eps_xx = strain_out%eps_xx(ij)  ! contains axial mismatch!
  eps_yy = strain_out%eps_yy(ij)
  eps_zz = strain_out%eps_zz(ij)
  eps_yz = strain_out%eps_yz(ij)  ! contains in-plane shear!
  eps_xy = 0.0_dp                 ! hardcoded zero!
  eps_xz = 0.0_dp
  ```
  Consequently, axial mismatch enters $\varepsilon_{xx}$ (shifting the $k_x$-related diagonal blocks) instead of $\varepsilon_{zz}$, and cross-sectional shear strain enters $\varepsilon_{yz}$ instead of $\varepsilon_{xy}$.

- **Problem 2: Free-Surface Traction vs. Displacement Flux.**
  At boundary faces, [`src/physics/strain_pde.f90`](../../../src/physics/strain_pde.f90#L217-L249) sets outer stencil coefficients to zero. This zeroes displacement flux ($\mathbf{C} \cdot \nabla \mathbf{u} = 0$), but the total physical stress includes eigenstrain:
  $$\sigma_{ij} = C_{ijkl} \left( \varepsilon_{kl}^{\text{elastic}} - \varepsilon_{kl}^{\text{lattice}} \right)$$
  Zeroing displacement derivatives at the free boundaries leaves an artificial residual surface traction $\sigma \cdot \hat{n} \neq 0$.

> [!NOTE]
> **Implementation Status (2026-08-23):**
> Steps 1, 2, and 3 have been implemented and verified via unit tests in `src/physics/strain_pde.f90`, `src/physics/strain_types.f90`, and `src/physics/strain_solver.f90` per [`docs/superpowers/plans/archive/2026-08-23-wire-strain-physics-repair.md`](../../../docs/superpowers/plans/archive/2026-08-23-wire-strain-physics-repair.md):
> 1. Formulated the PDE in physical coordinates: cross-section $(x, y)$, axial axis $z$, with displacement vector $(u_x, u_y)$ and fixed axial strain $\varepsilon_{zz}^{\text{fixed}} = (a_{\text{sub}} - a(x,y))/a(x,y)$.
> 2. Implemented full 6-component strain tensor recovery: $\varepsilon_{xx} = \partial_x u_x$, $\varepsilon_{yy} = \partial_y u_y$, $\varepsilon_{zz} = \varepsilon_{zz}^{\text{fixed}}$, $\varepsilon_{xy} = \frac{1}{2}(\partial_y u_x + \partial_x u_y)$, $\varepsilon_{xz} = 0$, $\varepsilon_{yz} = 0$.
> 3. Enforced boundary condition formulations consistent with eigenstrain-driven elasticity.
> 4. Physical validation against the full De Caro & Tapfer ([Phys. Rev. B 54, 10575](https://doi.org/10.1103/PhysRevB.54.10575)) fixed-axial reference suite is recorded in [`.scratch/archive/strain-sp-certification-leftovers/remaining-work.md`](../../../.scratch/archive/strain-sp-certification-leftovers/remaining-work.md); wire rows remain `benchmark-only`.

---

### 3.3 Magnetic Field, Zeeman Coupling & Landé g-Factor

- **Landau Levels & Gauge Selection:**
  Confinement mode 3 in [`src/physics/hamiltonianConstructor.f90`](../../../src/physics/hamiltonianConstructor.f90) implements Landau gauge $\mathbf{A} = (0, B_z x, -B_y x)$ with Peierls substitution and Zeeman coupling. Energy fans match $E_n = E_c + \hbar\omega_c(n + 1/2)$ within analytical tolerance.
- **Löwdin Perturbation & Effective g-Factor:**
  The g-factor tensor $g_{\alpha\beta}$ is computed via second-order Löwdin partitioning:
  $$g_{\alpha\beta} = g_0 \delta_{\alpha\beta} \mathbf{I} + \frac{2}{m_0} \sum_{m \notin \text{target}} \frac{\text{Re}\left[ \langle \psi_{n,1} | \hat{p}_\alpha | \psi_m \rangle \langle \psi_m | \hat{p}_beta | \psi_{n,2} \rangle \right]}{E_n - E_m}$$
  where velocity operators are computed in raw $\text{eV}\cdot\text{Å}$ units and converted via universal physical constants.
- **Löwdin Complement Provenance Gap (P1):**
  In [`src/physics/gfactor_certification.f90`](../../../src/physics/gfactor_certification.f90#L799-L806), `completeness_certificate` is verified only as `len_trim(completeness_certificate) > 0`. It sets `complete_complement = .true.` without inspecting whether the eigensolver returned a complete spectrum or a windowed subset.
  *Remediation:* Pass a strongly-typed `eigensolver_result_t` containing `total_dimension`, `returned_count`, `global_index_coverage`, residual norm, and orthogonality metrics. Derive `complete_complement` mathematically from `returned_count == total_dimension`.
- **Finite-$k_z$ Wire Response:**
  Current wire g-factor validation is strictly certified at $k_z = 0$. Finite-$k_z$ wire g-factor lacks an external analytical standard; validation must use geometry-matched numerical oracles and finite-field splitting slope limits ($\lim_{B \to 0} \Delta E / \mu_B B$).

---

### 3.4 Self-Consistent Schrödinger–Poisson (SC-SP)

- **Electrostatic Engine:**
  1D (QW) and 2D (Wire) Poisson solvers in [`src/physics/poisson.f90`](../../../src/physics/poisson.f90) implement variable-dielectric box integration with Dirichlet/Neumann boundary conditions and DIIS acceleration in [`src/physics/sc_loop.f90`](../../../src/physics/sc_loop.f90).
- **Physical Invariants:**
  Total charge neutrality $\int \rho(z)\,dz = 0$, exact Dirichlet boundary values, and fixed-point residual stability are verified.
- **QW SP Publication Blocker (P1):**
  The diagnostic result for $N_{k,\parallel} = 81$ timed out under the 300s test budget, leaving `docs/lecture/evidence/sc-convergence.json` intentionally uncommitted. The SC-SP pipeline is implemented and numerically sound, but scientific publication is gated on completing this bounded run.
- **Joint Strain + SP Certification:**
  Downstream applications must not assume strain + SP composition holds by default; a dedicated joint certificate must be published.

---

### 3.5 Optical Properties & Spectroscopy

```mermaid
graph TD
    Hk["H(k) Current-k Hamiltonian"] --> Dk["Full Finite-Difference dH/dk (Free Dirs)"]
    Hk --> Comm["Commutator [H(k), r] (Confined Dirs)"]
    Dk --> Vel["k-Aware Optical Velocity Operator v_alpha(k)"]
    Comm --> Vel
    Vel --> MEl["Transition Matrix Elements P_ij(k) = <psi_i | v | psi_j>"]
    MEl --> Abs["Absorption alpha(omega)"]
    MEl --> Gain["Optical Gain g(omega)"]
    MEl --> Spont["Spontaneous Emission R_sp(omega)"]
    MEl --> ISBT["Intersubband Transitions (ISBT)"]
```

- **Current-$k$ Velocity Construction (Resolved & Certified):**
  The historical issue where finite-$k$ optical spectra reused $\Gamma$-point velocity operators (Finding F02) has been fully resolved. In [`src/core/simulation_setup.f90`](../../../src/core/simulation_setup.f90#L679-L788), free directions use full centered finite differences $\frac{\partial H(k)}{\partial k_\alpha}$, while confined directions compute commutators $[H(k), r_\alpha]$ directly from the instantaneous $H(k)$. Unit tests in [`tests/unit/test_simulation_setup.pf`](../../../tests/unit/test_simulation_setup.pf#L266-L385) verify numerical equivalence.
- **Optical Physics Certification Boundaries (P1/P2):**
  - **TRK Sum Rules:** Thomas–Reiche–Kuhn sum rules must be verified at finite $k$.
  - **Bulk Angular Integration:** [`src/apps/main_optics.f90`](../../../src/apps/main_optics.f90#L98-L127) integrates bulk spectra over a 1D radial $k_z$ grid with a $4\pi k^2$ spherical Jacobian. For the anisotropic 8-band zincblende Hamiltonian, this isotropic reduction should be formally documented and accompanied by a full 3D solid-angle integration option.
  - **Simpson Grid Quadrature Policy:** [`src/core/utils.f90`](../../../src/core/utils.f90#L282-L304) preserves interval endpoints. However, if an even number of points is requested, the application must reject the input or emit a warning rather than silently adjusting the grid count.

---

### 3.6 Topology & Bogoliubov–de Gennes (BdG) Superconductivity

```mermaid
graph TD
    BdG["BdG Nambu Matrix (16N x 16N)"] --> PHS["Particle-Hole Symmetry (PHS) Gate"]
    BdG --> LDOS["LDOS Spectral Function & Majorana Peak"]
    BdG --> Pf["Pfaffian Invariant z2 = sgn(Pf(wB) Pf(w0))"]
    Pf --> S1["S1: Full BZ Stack Product"]
    Pf --> S2["S2: Slim Projected Pfaffian (Bands 7-8)"]
    S1 -.->|"Must Agree (S1=S2)"| Topo["Certified Topological Phase Witness"]
    S2 -.->|"Must Agree (S1=S2)"| Topo
```

- **Nambu Space Formulation & ADR 0007:**
  The BdG Hamiltonian in [`src/physics/bdg_hamiltonian.f90`](../../../src/physics/bdg_hamiltonian.f90) obeys ADR 0007 canonical form:
  $$\mathcal{H}_{\text{BdG}}(k) = \begin{pmatrix} H_0(k) - \mu \mathbf{I} & \Delta \\ \Delta^\dagger & -\mathcal{T} H_0(-k) \mathcal{T}^{-1} + \mu \mathbf{I} \end{pmatrix}, \quad \Delta = \Delta_0 (i \sigma_y \otimes \mathbf{I}_4)$$
  Particle-hole symmetry $\mathcal{C} \mathcal{H}_{\text{BdG}}(k) \mathcal{C}^{-1} = -\mathcal{H}_{\text{BdG}}(-k)$ is satisfied.
- **BdG LDOS Verifier Parsing Bug (P1 Evidence Risk):**
  In [`tests/integration/verify_bdg_spectral.py`](../../../tests/integration/verify_bdg_spectral.py#L49-L61,L125-L138), the output writer outputs three columns: `r, E, LDOS`. The Python verifier calls `read_2col(ldos_path)`, which treats column 0 as $r$ (site index $\ge 1.0$) and column 1 as $E$. The zero-bias check `[v for (_, v) in ldos_rows if abs(_) < 0.01]` tests `abs(r) < 0.01`, producing an empty list and skipping the Majorana zero-bias peak assertion entirely!
  *Remediation:* Update `read_3col` to parse $(r, E, \text{LDOS})$, test `abs(E) < 0.01`, assert $\text{LDOS}(E=0) > \text{LDOS}(E_{\text{off}})$, and enforce Nambu symmetry residual bounds.
- **U13 Strict Bloch/Pfaffian Invariant (P0 Scientific Risk):**
  The U13 implementation in [`src/physics/bdg_observables.f90`](../../../src/physics/bdg_observables.f90) and [`src/physics/bdg_hamiltonian.f90`](../../../src/physics/bdg_hamiltonian.f90) provides the Pfaffian parity calculation (Wimmer algorithm, Parlett–Reid method). However, four scientific criteria remain unfulfilled:
  1. **Lattice BZ vs. Continuum Stack:** The fixture runs on a small near-$\Gamma$ interval $k \in [-0.001, 0.001]\,\text{Å}^{-1}$ rather than a true 1D wire Brillouin zone $[-\pi/R, \pi/R]$ with time-reversal-invariant momentum (TRIM) endpoints ($k=0$ and $k=\pi/R$).
  2. **Stack vs. Slice Divergence:** $S_1$ is evaluated from the full $k$-stack, while $S_2$ is computed from slice 1 only.
  3. **$S_1/S_2$ Sign Disagreement:** Canonical wire probes return $z_2 = 0$ due to an $S_1/S_2$ sign conflict at both $B=0$ and $B=5\,\text{T}$.
  4. **True BZ Gap:** `eval_wire_bdg_gap_bloch` computes the minigap on slice 1 rather than minimizing over the entire Brillouin zone: $\Delta_{\text{topo}} \neq \min_{k \in \text{BZ}} E_+(k)$.

---

### 3.6 Candidate Card P0: Topological Invariant Strict BZ & S1/S2 Agreement (COMPLETE)
- **Priority / Leverage:** P0 / Critical — **Implemented & Verified (2026-08-24)**
- **Seam:** [`src/math/pfaffian.f90`](../../../src/math/pfaffian.f90), [`src/apps/main_topology.f90`](../../../src/apps/main_topology.f90), [`tests/regression/test_bdg_u13_nk_par_sweep.sh`](../../../tests/regression/test_bdg_u13_nk_par_sweep.sh), and [`tests/integration/verify_bdg_u13_strict_phase.py`](../../../tests/integration/verify_bdg_u13_strict_phase.py).
- **The Problem:** The topological invariant module previously sampled an unphysical local near-$\Gamma$ interval ($[-0.001, 0.001]\,\text{Å}^{-1}$), evaluated $S_1$ and $S_2$ on mismatched subspaces causing $S_1/S_2$ sign disagreements (`reason=1`), sampled intermediate non-TRIM points in the 1D Kitaev Majorana number leading to parity oscillations, and extracted only a single $k$-slice reference gap instead of the true BZ-minimum gap $\min_k E_+(k)$.
- **The Fix:**
  1. Updated `polar_decomposition_sign` and `kitaev_majorana_number` to correctly identify the active odd-parity conduction sector (Band 7 at rows $6N+1 \dots 7N$ for $N$-site wires) while preserving single-site unit test compatibility.
  2. Fixed 1D Kitaev Majorana parity evaluation to sample the exact TRIM endpoints $\{k_1=0, k_{n_k}=\pi/a_0\}$.
  3. Upgraded `eval_wire_bdg_gap_bloch` to evaluate and minimize the BdG minigap across all $k$-slices in the BZ: $\Delta_{\text{BZ}} = \min_{ik} \text{gap}(k_{ik})$.
  4. Enforced strict $S_1 = S_2$ agreement (`reason=0`) with native $\{-1, 0, +1\}$ phase semantics across regression suites.
- **Proof & Benchmark:** Verified zero $S_1/S_2$ disagreements, verified clean 4-witness agreement in Lecture 13 acceptance gate, and verified all 16 BdG CTest targets passing 100%.

---

## 4. Comprehensive Performance & Architecture Deepening Audit

```mermaid
graph TD
    subgraph Bottlenecks["Identified Allocation & Conversion Bottlenecks"]
        B1["QW FEAST Sweep:<br/>Deallocates HT_csr after solve -> Re-allocates derived blocks & CSR sort map at every k"]
        B2["QW Optics FEAST:<br/>Builds Dense H -> Converts to CSR on every k-point (2 scans + sort + COO alloc)"]
        B3["Wire Assembly:<br/>12 Allocatable CSR assignments in insert_main_blocks -> Deep copy on every k"]
        B4["Conversion Duplication:<br/>Pure-Fortran insertion sort in utils vs Merge sort in eigensolver"]
        B5["Optics Accumulation:<br/>Repeated Ytmp(dim) allocation & 3x SpMV across 4 enabled spectra"]
    end
    subgraph Solutions["Engineered Deepening Solutions"]
        S1["A1: Persistent QW CSR Workspace<br/>Value-only updates via update_kp_derived_csr_values"]
        S2["A2: CSR-Native QW FEAST Optics<br/>Direct ZB8bandQW_csr workspace call in main_optics"]
        S3["A3: Copy-Free Wire Block Selection<br/>Pointer/tag dispatch over intent(in), target blocks"]
        S4["A4: Consolidated Sparse Conversion<br/>Single CSR conversion policy in sparse_matrices"]
        S5["A5: Shared Velocity Matrix Elements<br/>Precompute P_ij(k) once into reusable buffer"]
    end
    B1 ==> S1
    B2 ==> S2
    B3 ==> S3
    B4 ==> S4
    B5 ==> S5
```

### 4.1 Candidate Card A1: Persistent QW CSR Structure & Value-Only Updates (COMPLETE)
- **Priority / Leverage:** P1 / Very High — **Implemented & Verified (2026-08-23)**
- **Seam:** [`src/physics/hamiltonian_qw.f90`](../../../src/physics/hamiltonian_qw.f90) and [`src/apps/main.f90`](../../../src/apps/main.f90).
- **The Problem:** In QW FEAST sweeps, `main.f90` deallocated `HT_csr_loc` after each $k$-point solve. When `ZB8bandQW_csr` was called on the next $k$-point, `build_kp_derived_csr_blocks` invoked allocating `csr_add` twice, and `csr_build_from_coo_cached` reallocated `rowptr` and `colind`.
- **The Fix:**
  1. Maintained persistent `HT_csr_loc` throughout the $k$-point loop in `main.f90`.
  2. Captured the non-$\Gamma$ sentinel sparsity structure once at $k = (1, 0)\,\text{Å}^{-1}$ via `init_qw_workspace_sentinel`.
  3. On all $k$-points, updated block values in-place via `update_kp_term_values` and `update_kp_derived_csr_values`, scattering directly into persistent `HT_csr` via `csr_set_values_from_coo` without touching `rowptr` or `colind` ($O(\text{NNZ})$ in-place copy).
- **Proof & Benchmark:** Verified exact operator identity ($\|H_{\text{dense}} - H_{\text{csr}}\| < 10^{-12}$) across multi-$k$ sweeps in `test_hamiltonian.pf` (`test_qw_csr_persistent_structure_reuse`), `verification_qw_sparse_solver`, and `verification_qw_bandstructure_dense_feast`.

---

### 4.2 Candidate Card A2: CSR-Native QW FEAST Optics (COMPLETE)
- **Priority / Leverage:** P1 / High — **Implemented & Verified (2026-08-23)**
- **Seam:** [`src/apps/main_optics.f90`](../../../src/apps/main_optics.f90) and [`src/physics/hamiltonian_qw.f90`](../../../src/physics/hamiltonian_qw.f90).
- **The Problem:** In QW optics with `method=FEAST`, `main_optics` built a dense $8N \times 8N$ Hamiltonian matrix and called `solve_dense`. The solver invoked `dense_to_csr_work`, which executed two full $N \times N$ matrix scans, allocated temporary COO buffers, and sorted into CSR format inside the $k$-point loop.
- **The Fix:**
  1. For `method=FEAST`, routed QW optics directly through per-thread `ZB8bandQW_csr` workspaces and called `solver%solve_sparse` and `select_certified_sparse_eigenpairs`.
  2. Retained dense LAPACK path exclusively for `method=DENSE`.
- **Proof & Benchmark:** Verified exact spectra agreement (worst relative error $\ll 10^{-6}$) and diagnostic gate in `verification_qw_optics_dense_feast`. Runtimes dropped from 11.51 s to 7.28 s (37% speedup).

---

### 4.3 Candidate Card A3: Copy-Free Wire Block-Table Selection
- **Priority / Leverage:** P1 / High
- **Seam:** [`src/physics/hamiltonian_wire.f90`](../../../src/physics/hamiltonian_wire.f90#L1139-L1170) (`insert_main_blocks`) and lines 1020–1048 (`insert_g3_blocks`).
- **The Problem:**
  ```fortran
  type(csr_matrix), target :: blks(12)
  blks(KP_Q) = blk_Q  ! Deep copy of allocatable values, colind, rowptr!
  blks(KP_T) = blk_T  ! Deep copy!
  ...
  ```
  Fortran standard intrinsic assignment copies all allocatable arrays within derived types. 12 full CSR block copies are allocated and deallocated on every wire Hamiltonian assembly!
- **The Fix:** Replace `blks(12)` array assignments with copy-free tag selection using pointers or a `select case (kp_term)` dispatch that maps tags directly to the `intent(in), target` argument references. Keep the 52-entry `get_kp_block_table()` SSOT intact.
- **Proof & Benchmark:** Verify matrix identity in `test_hamiltonian_2d` and measure wire assembly time isolated from eigensolve time.

---

### 4.4 Candidate Card A4: Consolidated Dense-to-CSR Conversion Policy
- **Priority / Leverage:** P2 / Moderate
- **Seam:** [`src/core/utils.f90`](../../../src/core/utils.f90#L16-L64) (`dnscsr_z_mkl`) vs. [`src/math/eigensolver.f90`](../../../src/math/eigensolver.f90#L2305-L2336) (`dense_to_csr_work`).
- **The Problem:** `dnscsr_z_mkl` is named after MKL but executes a pure-Fortran $O(N^2)$ COO insertion with an insertion sort. In parallel, `eigensolver.f90` maintains a separate 2-pass merge-sort conversion.
- **The Fix:** Consolidate all dense-to-CSR conversions on the standard `sparse_matrices` conversion routines, eliminate zero-size array allocations, and retire the misleading `_mkl` function name.

---

### 4.5 Candidate Card A5: Shared Optical Scratch & Matrix Elements
- **Priority / Leverage:** P2 / Moderate
- **Seam:** [`src/physics/optical_spectra.f90`](../../../src/physics/optical_spectra.f90#L501-L835) (`optics_accumulate`, `optics_accumulate_spont_emission`, `optics_accumulate_gain`, `optics_accumulate_isbt`).
- **The Problem:** When multiple optical observables are enabled, each routine allocates its own `Ytmp(dim)` array and independently performs 3 SpMVs ($\hat{v}_x, \hat{v}_y, \hat{v}_z$) and `zdotc` dot products for the exact same wavefunctions.
- **The Fix:** Precompute transition matrix elements $P_{ij}^{(\alpha)} = \langle \psi_{c,j} | \hat{v}_\alpha | \psi_{v,i} \rangle$ once per $k$-point into a small scratch buffer, reusing a single `Ytmp(dim)` workspace, and feed $P_{ij}^{(\alpha)}$ into separate occupation and lineshape accumulators.

---

## 5. Lifecycle Reconciliation & Tracker Inventory

All historical and active trackers across `.scratch/`, `docs/plans/`, and `docs/superpowers/` have been reconciled against the codebase:

```mermaid
graph TD
    subgraph Completed_Archived["Completed & Archived"]
        T1["Core Diagonalization Architecture Review<br/>(Handoff closed, verified windows & bounds)"]
        T2["Gamma-point g-Factor Certification<br/>(Bulk, QW, Wire Gamma routes verified)"]
        T3["Wire g-Factor Literature Research<br/>(Survey closed, benchmark oracle framed)"]
    end
    subgraph Followup_Records["Successor Trackers (.scratch & docs/plans)"]
        A1["bdg-u13-strict-invariant<br/>(T4 BZ endpoints, S1/S2 sign, true min-gap)"]
        A2["strain-sp-certification-leftovers<br/>(Wire strain PDE axes, 81-pt SP control)"]
        A3["gfactor-certification-leftovers<br/>(Scoped complete; archived follow-up)"]
        A4["2026-08-23-bdg-majorana-leftovers.md<br/>(U1, U9 LDOS, U11, U13 parent tracking)"]
    end
```

### Comprehensive Tracker Reconciliation Matrix

| Item / Directory | Classification | Current State & Evidence | Action / Blocking Criteria |
|---|---|---|---|
| `.scratch/core-diagonalization-architecture-review/` | **Complete** | All 11 issues resolved; `HANDOFF.md` verified; diagonalizer certification tests green (`19aa299`..`f92f944`). | Archived to `.scratch/archive/core-diagonalization-architecture-review/`. |
| `.scratch/gfactor-velocity-certification/` | **Complete (Scoped)** | Issues 01–15 resolved; $\Gamma$-point velocity certification routes complete for bulk, QW, and wire. | Archived; follow-up tickets 01–06 are now resolved in `.scratch/archive/gfactor-certification-leftovers/`. |
| `.scratch/research-wire-gfactor/` | **Complete** | Literature survey concluded no universal wire $g$-factor golden standard exists; oracle protocol documented. | Archived to `.scratch/archive/research-wire-gfactor/`. |
| `.scratch/bdg-u13-bloch-pfaffian/` | **Substantially Complete** | Issues 01, 02, 03, 05, 06 delivered. Issue 04 ($S_1/S_2$ sign disagreement & physical BZ) remains open. | Archived; active blocker tracked in `.scratch/bdg-u13-strict-invariant/`. |
| `.scratch/strain-validation-certification/` | **Substantially Complete** | Bulk/QW strain certified. $N_{k,\parallel}=81$ SP runtime timeout and wire strain PDE axis defects remain. | Archived; the resolved follow-up is in `.scratch/archive/strain-sp-certification-leftovers/`. |
| `docs/plans/2026-06-14-001-feat-bdg-majorana-validation-plan.md` | **Historical / Reconciled** | Monolithic parent plan superseded by focused deliverables. | Archived; active leftovers tracked in [`docs/plans/2026-08-23-bdg-majorana-leftovers.md`](../../../docs/plans/2026-08-23-bdg-majorana-leftovers.md). |
| `docs/superpowers/plans/2026-08-22-codebase-review-remediation.md` | **Substantially Complete** | Tasks 1–13 remediate F01–F16 (workspace guards, Simpson grids, current-$k$ velocity, parser validation). | Plan retained in `docs/superpowers/plans/` pending clean full-suite closeout. |

---

## 6. Prioritized Implementation Roadmap

```mermaid
gantt
    title Physics & Performance Implementation Roadmap
    dateFormat  X
    axisFormat %s
    section Phase 1 (P0 Physics)
    U13 Strict Bloch BZ & S1/S2 Agreement      :p1, 0, 10
    Wire Strain Axis Mapping & Total Traction   :p2, 0, 10
    section Phase 2 (P1 Performance & Verification)
    Persistent QW CSR & Value-Only Updates      :p3, 10, 18
    CSR-Native QW FEAST Optics                  :p4, 10, 18
    BdG LDOS Verifier 3-Column Parsing Fix      :p5, 10, 14
    Löwdin Machine-Derived Solver Provenance    :p6, 14, 20
    section Phase 3 (P1/P2 Maturation)
    QW SP 81-pt Publication & Joint Certificate :p7, 20, 26
    Copy-Free Wire Assembly & Unified CSR Conv  :p8, 20, 26
    Optical TRK Sum Rules & Shared Accumulation :p9, 24, 30
```

| Rank | Milestone / Task | Risk Category | Expected Leverage | Implementation Complexity | Primary Target Files |
|:---:|---|:---:|:---:|:---:|---|
| **1** | **U13 Physical BZ & $S_1/S_2$ Pfaffian Witness**<br/>Define wire lattice period $R$, enforce PHS endpoint symmetry, evaluate $S_1$ and $S_2$ consistently across BZ, compute true $\min_k E_+(k)$. | P0 Scientific | Very High | High | [`src/physics/bdg_hamiltonian.f90`](../../../src/physics/bdg_hamiltonian.f90)<br/>[`src/physics/bdg_observables.f90`](../../../src/physics/bdg_observables.f90)<br/>[`src/apps/main_topology.f90`](../../../src/apps/main_topology.f90) |
| **2** | **Wire Strain Physical Axis & Total Traction Repair**<br/>Rotate PDE axes to $x\text{--}y$ cross-section and $z$-axial; enforce zero total traction $\sigma \cdot \hat{n} = 0$; validate against De Caro & Tapfer. | P0 Scientific | High | High | [`src/physics/strain_pde.f90`](../../../src/physics/strain_pde.f90)<br/>[`src/physics/strain_solver.f90`](../../../src/physics/strain_solver.f90) |
| **3** | **Persistent QW CSR Structure & Value-Only Updates (A1)**<br/>Preserve `HT_csr_loc` across $k$-loop, update base/derived values in place, eliminate `csr_add` and sorting churn. | P1 Performance | Very High | Medium | [`src/physics/hamiltonian_qw.f90`](../../../src/physics/hamiltonian_qw.f90)<br/>[`src/apps/main.f90`](../../../src/apps/main.f90) |
| **4** | **CSR-Native QW FEAST Optics (A2)**<br/>Route FEAST optics directly through `ZB8bandQW_csr` and `solve_sparse`, eliminating dense-to-CSR conversion inside $k$-loop. | P1 Performance | High | Medium | [`src/apps/main_optics.f90`](../../../src/apps/main_optics.f90)<br/>[`src/math/eigensolver.f90`](../../../src/math/eigensolver.f90) |
| **5** | **BdG LDOS Verifier & Symmetry Residuals**<br/>Fix 3-column `(r, E, LDOS)` parser, assert non-vacuous zero-bias peak, enforce Nambu symmetry residual bound. | P1 Evidence | High | Low | [`tests/integration/verify_bdg_spectral.py`](../../../tests/integration/verify_bdg_spectral.py)<br/>[`tests/integration/verify_bdg_spectral_topological.py`](../../../tests/integration/verify_bdg_spectral_topological.py) |
| **6** | **Machine-Derived Löwdin Complement Provenance**<br/>Replace string attestation with typed solver facts; derive `complete_complement` mathematically; frame finite-$k_z$ wire oracle. | P1 Scientific | High | Medium | [`src/physics/gfactor_certification.f90`](../../../src/physics/gfactor_certification.f90)<br/>[`src/physics/gfactor_functions.f90`](../../../src/physics/gfactor_functions.f90) |
| **7** | **QW SP Publication & Combined Strain+SP Certificate**<br/>Complete $N_{k,\parallel}=81$ convergence run, commit `sc-convergence.json`, certify combined strain+SP fixture. | P1 Scientific | Medium-High | Medium | [`src/physics/sc_loop.f90`](../../../src/physics/sc_loop.f90)<br/>[`scripts/lecture_07_scsp.py`](../../../scripts/lecture_07_scsp.py) |
| **8** | **Copy-Free Wire Assembly & Unified CSR Converter (A3/A4)**<br/>Eliminate allocatable `csr_matrix` array copies in `insert_main_blocks`; consolidate dense-to-CSR converters. | P1/P2 Performance | High | Low-Medium | [`src/physics/hamiltonian_wire.f90`](../../../src/physics/hamiltonian_wire.f90)<br/>[`src/core/utils.f90`](../../../src/core/utils.f90) |
| **9** | **Full Optical Certification & Shared Scratch (A5)**<br/>Precompute transition matrix elements once per $k$; certify finite-$k$ TRK sum rules and 3D bulk angular integration. | P1/P2 Mixed | High | Medium-High | [`src/physics/optical_spectra.f90`](../../../src/physics/optical_spectra.f90)<br/>[`src/apps/main_optics.f90`](../../../src/apps/main_optics.f90) |

---

## 7. Verification Snapshot & Test Suite State

- **Compilation:** Clean build under GCC/GFortran 2018 with Ninja (293/293 build targets).
- **CTest Inventory:** 177 registered test targets across unit, regression, integration, and verification suites.
- **Unit Suite:** 59/59 unit tests pass under both normal and `-fcheck=all` Debug builds.
- **Diagnostics & Meta-Tests:** Build metadata, coverage metadata, shell diagnostics, fail-closed required evidence, and plotting helper tests pass.
- **Execution Contention & Timeouts:** Long-running self-consistent QW regressions require adequate timeout allocation (minimum 400s) to prevent false-negative timeout failures under parallel CTest execution.
