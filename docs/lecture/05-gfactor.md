# Chapter 05: Landau g-Factor from Löwdin Partitioning

## 5.1 Theory

### 5.1.1 The Zeeman effect in semiconductors

When a magnetic field $\mathbf{B}$ is applied to a semiconductor, the electron states split according to their spin and orbital angular momentum. For a free electron, the Zeeman Hamiltonian is

$$
H_Z = \frac{\mu_B}{2} \, \mathbf{B} \cdot \left( g_0 \, \boldsymbol{\sigma} + 2\mathbf{L} \right),
$$

where $\mu_B = e\hbar/(2m_0)$ is the Bohr magneton, $g_0 \approx 2.00231$ is the free-electron g-factor (the code uses the CODATA value `g_free` from `defs.f90`), $\boldsymbol{\sigma} = (\sigma_x, \sigma_y, \sigma_z)$ are the Pauli matrices, and $\mathbf{L}$ is the orbital angular momentum operator. The first term describes the coupling of $\mathbf{B}$ to the electron spin; the second describes the coupling to orbital angular momentum.

In a crystal, the orbital angular momentum is no longer a good quantum number. The spin-orbit coupling inherited from the atomic $p$-like valence band states mixes spin and orbital character, producing an **effective g-factor** that deviates significantly from $g_0$. For conduction-band electrons in narrow-gap semiconductors like InSb or InAs, the g-factor can be $|g^*| \gg g_0$ and even change sign. The deviation $\Delta g = g^* - g_0$ is almost entirely due to inter-band coupling, which we compute via second-order perturbation theory.

The Zeeman fan used in the lecture is a **derived visualization**, not a direct
finite-field spectrum. It takes a certified bulk $g_z$ value and plots the
linear Zeeman energy shift

$$
\Delta E_\pm(B) = \pm \frac{\mu_B g_z B}{2},
$$

so the line slope is reported in physical units of meV/T. For bulk GaAs with
$g_z \approx -0.315$, the expected slope magnitude is
$\mu_B |g_z|/2 \approx 0.0091\;\mathrm{meV/T}$, which is the scale shown in the
plot.

### Evidence and operator contract

The authoritative evidence is the machine-readable certificate produced by the
g-factor executable and checked by the bulk, QW, and wire verification cases.
The lecture companion is a hard-stop consumer of that certificate: a failed
diagonalization, incomplete spectrum, unresolved target, or failed operator
gate prevents figure generation.

The canonical raw observable is

$$M_\alpha = \hbar v_\alpha = \frac{\partial H}{\partial k_\alpha},
\qquad [M_\alpha] = \mathrm{eV\,\AA}.$$

The shared seam does not divide by $\hbar$ or apply a g-factor prefactor.
Physical velocity means the explicit conversion $v_\alpha=M_\alpha/\hbar$;
“momentum matrix” is reserved for an explicit $m_0v_\alpha$ rescaling.

### 5.1.2 The 8-band spin matrices

The code defines $8 \times 8$ spin matrices $\Sigma_x$, $\Sigma_y$, $\Sigma_z$ in the zincblende Kane basis. Their explicit form is initialized in `init_spin_matrices()` within `gfactor_functions.f90`. The basis ordering is:

| Index | State | Band |
|---|---|---|
| 1 | $\|3/2, +3/2\rangle$ | HH |
| 2 | $\|3/2, +1/2\rangle$ | LH |
| 3 | $\|3/2, -1/2\rangle$ | LH |
| 4 | $\|3/2, -3/2\rangle$ | HH |
| 5 | $\|1/2, +1/2\rangle$ | SO |
| 6 | $\|1/2, -1/2\rangle$ | SO |
| 7 | $\|S, +1/2\rangle$ | CB |
| 8 | $\|S, -1/2\rangle$ | CB |

The conduction-band block (rows/columns 7--8) yields the standard Pauli matrices:

$$
\Sigma_z^{(CB)} = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix}, \quad
\Sigma_x^{(CB)} = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}, \quad
\Sigma_y^{(CB)} = \begin{pmatrix} 0 & i \\ -i & 0 \end{pmatrix}.
$$

The valence-band and cross-band blocks contain Clebsch--Gordan coefficients arising from the total angular momentum $J = 3/2$ (HH, LH) and $J = 1/2$ (SO) representations. For example,

$$
(\Sigma_z)_{11} = 1, \quad (\Sigma_z)_{22} = \tfrac{1}{3}, \quad
(\Sigma_z)_{33} = -\tfrac{1}{3}, \quad (\Sigma_z)_{44} = -1.
$$

The off-diagonal VB--SO elements such as $(\Sigma_z)_{25} = -\frac{2i\sqrt{2}}{3}$ arise from the coupling between the $J=3/2$ and $J=1/2$ manifolds. These off-diagonal elements are essential: they generate the inter-band contributions to $\Delta g$ when the VB and SO states act as intermediate states in the Löwdin partitioning.

### 5.1.3 Second-order Löwdin partitioning

#### Motivation

The 8-band k.p Hamiltonian at a given $\mathbf{k}$ point produces eigenstates
that are linear combinations of all 8 basis states. At a time-reversal-invariant
point, the target is a **two-dimensional Kramers eigensubspace**, not a stable
spin-up/spin-down pair of vectors. We project onto that pair using **Löwdin
partitioning**, while retaining the complete certified spectrum needed for its
orthogonal complement.

#### P and Q subspaces

We partition the Hilbert space into:

- **P subspace** (primary): the certified Kramers doublet of interest. `which_band = 0`
  selects CB-leading pairs and `which_band = 1` selects VB-leading pairs.
  `band_idx` is a one-based physical doublet ordinal: CB pairs are ranked up
  from the CB edge and VB pairs down from the VB edge.

- **Q subspace** (complement): every certified eigenpair outside P, including
  CB, VB, SO, and mixed-character states. A partial energy window is not a
  complete complement unless an explicit completeness certificate says so.

The effective spin Hamiltonian in the P subspace, to second order in the magnetic perturbation, takes the form

$$
(H_{\mathrm{eff}})_{nm} = E_n \, \delta_{nm} + \sum_{l \in Q}
\frac{\langle n | V_\alpha | l \rangle \langle l | V_\beta | m \rangle
      - \langle n | V_\beta | l \rangle \langle l | V_\alpha | m \rangle}
     {E_n - E_l + E_m - E_l},
$$

where $M_\alpha$ and $M_\beta$ are the canonical raw operators for the two
directions transverse to the magnetic-field component being computed. The sum
runs over the complete Q complement.

#### The effective 2x2 Hamiltonian

After Löwdin partitioning, the problem reduces to a $2 \times 2$ effective Hamiltonian in the P subspace. For each spatial direction $d$, this Hamiltonian encodes the g-factor:

$$
H_{\mathrm{eff}}^{(d)} = \frac{\mu_B B_d}{2}\, g_d \, \sigma_d,
$$

where $g_d$ is extracted from the $2 \times 2$ tensor $G^{(d)}$ (defined in
Section 5.1.4). The $2 \times 2$ structure is the target eigensubspace; its
individual basis vectors may rotate without changing the projected observable.

#### Direction mapping

The cross-product structure of the angular momentum leads to a specific mapping between the tensor component $d$ (corresponding to $g_x$, $g_y$, $g_z$) and the pair of perturbation directions:

| Tensor component $d$ | Magnetic field direction | $\mathrm{mod}_1$ | $\mathrm{mod}_2$ |
|---|---|---|---|
| 1 ($g_x$) | $x$ | $y$ (2) | $z$ (3) |
| 2 ($g_y$) | $y$ | $z$ (3) | $x$ (1) |
| 3 ($g_z$) | $z$ | $x$ (1) | $y$ (2) |

This implements the relation $\mathbf{L} = \mathbf{r} \times \mathbf{p}$. For the $z$-component, $L_z = x p_y - y p_x$, so the perturbation operators are along $x$ (mod1=1) and $y$ (mod2=2). The antisymmetric combination $P_{\alpha\beta} = P_1 P_2 - P_2 P_1$ in the numerator captures the commutator structure of the angular momentum.

### 5.1.4 The g-tensor formula

The code computes the $2 \times 2$ g-tensor for each spatial direction $d$ as

$$
G_{ij}^{(d)} = -\frac{i}{\hbar^2/(2m_0)} \sum_{l \in Q}
    \frac{M_1(n,l) \, M_2(l,m) - M_2(n,l) \, M_1(l,m)}{2}
    \left[\frac{1}{E_n-E_l}+\frac{1}{E_m-E_l}\right]
\;-\; \frac{g_0}{2}\, \Sigma^{(d)}_{ij},
$$

where:

- $n,m$ label vectors in the certified target projector and $l$ runs over its
  complete orthogonal complement,
- $M_1(n,l) = \langle \psi_n | M_{\mathrm{mod}_1} | \psi_l \rangle$ and
  $M_2(l,m) = \langle \psi_l | M_{\mathrm{mod}_2} | \psi_m \rangle$ are raw
  eV Angstrom matrix elements,
- $\Sigma^{(d)}_{ij} = \langle \psi_{n_0+i-1} | \Sigma_d | \psi_{n_0+j-1} \rangle$ is the spin matrix element between the doublet states,
- $\hbar^2/(2m_0) \approx 3.81\;\mathrm{eV\,\AA^2}$ (the constant `hbar2O2m0` in `defs.f90`).

For a degenerate target pair the symmetrized denominator reduces to the common
target-energy denominator. A near-zero denominator, non-Hermitian response,
incomplete spectrum, or failed covariance check is a hard error; the code does
not warn and skip the term.

The effective tensor $G^{(d)}$ is defined such that $G^{(d)} = -\frac{1}{2} g_d \Sigma_d$. To robustly extract the g-factor while mathematically preserving its sign, the code projects the full tensor onto the spin matrix of the doublet using the trace formula:

$$
g_d = -2 \frac{\mathrm{Re}[\mathrm{Tr}(G^{(d)} \cdot \Sigma^{(d)})]}{\mathrm{Tr}(\Sigma^{(d)} \cdot \Sigma^{(d)})}
$$

This preserves the signed component and is covariant under unitary rotations
inside the target pair. The g-factor consumer, not the raw-operator seam, owns
the $\hbar^2/(2m_0)$ normalization and the free-electron term.

### 5.1.5 The Roth formula: analytical estimate for bulk g-factors

For a bulk semiconductor, the dominant contribution to $\Delta g$ comes from the inter-band coupling between the CB ($s$-like) and the VB ($p$-like) states mediated by the Kane momentum parameter $P$. By keeping only the leading-order terms in the Löwdin partitioning, Roth (1960) derived a compact analytical expression for the conduction-band g-factor:

$$
g^* = g_0 - \frac{2E_P \, \Delta_{\mathrm{SO}}}{3\,E_g(E_g + \Delta_{\mathrm{SO}})},
$$

where $E_P = 2m_0 P^2/\hbar^2$ is the Kane energy, $E_g$ is the band gap, and $\Delta_{\mathrm{SO}}$ is the spin-orbit splitting. This formula captures the essential physics:

1. **Narrow-gap enhancement.** As $E_g \to 0$, the denominator shrinks and $|\Delta g|$ grows without bound. This explains why narrow-gap materials like InSb ($E_g \approx 0.17$ eV at 300 K) have $|g^*| \approx 50$.

2. **Spin-orbit coupling dependence.** The factor $\Delta_{\mathrm{SO}}/(E_g + \Delta_{\mathrm{SO}})$ ranges from 0 (no SO coupling) to 1 (extreme SO limit). In the InSb limit where $\Delta_{\mathrm{SO}} \gg E_g$, the formula reduces to $g^* \approx g_0 - 2E_P/(3E_g)$.

3. **Wide-gap limit.** For large $E_g$ (e.g., GaN, ZnO), $\Delta g \to 0$ and $g^* \to g_0 \approx 2$.

The Roth formula is an analytical **bulk reference**, not an exact statement
about every full 8-band route. It retains the leading CB-VB coupling and omits
contributions from the complete confined spectrum, remote bands beyond the
8-band model, and the full Luttinger structure. The certified bulk rows agree
with this reference within the accepted analytical tolerance; confined values
need their own operator, target, completeness, and physical evidence.

**Verification for GaAs.** Using Vurgaftman parameters ($E_P = 28.8$ eV, $E_g = 1.519$ eV, $\Delta_{\mathrm{SO}} = 0.341$ eV):

$$
\Delta g = -\frac{2 \times 28.8 \times 0.341}{3 \times 1.519 \times 1.860} = -\frac{19.64}{8.476} = -2.317,
$$

$$
g^* = 2.002 - 2.317 = -0.315.
$$

The certified full 8-band GaAs row is $g_z \approx -0.315$ (Section 5.3.1),
consistent with the Roth reference within the accepted tolerance.

**Verification for InAs (Winkler parameters).** With $E_P = 22.2$ eV, $E_g = 0.418$ eV, $\Delta_{\mathrm{SO}} = 0.380$ eV:

$$
\Delta g = -\frac{2 \times 22.2 \times 0.380}{3 \times 0.418 \times 0.798} = -\frac{16.87}{1.001} = -16.86,
$$

$$
g^* = 2.002 - 16.86 = -14.86.
$$

The certified InAsW row is $g^* \approx -14.858$, again agreeing with Roth
within the accepted bulk tolerance.

### 5.1.6 Inter-band and intra-band contributions

The sum over intermediate states $l \in Q$ naturally separates into two physically distinct parts:

**Inter-band contributions** (CB $\leftrightarrow$ VB or VB $\leftrightarrow$ CB). For the CB g-factor, the intermediate states $|l\rangle$ run over all valence subbands. The energy denominator is

$$
E_{\mathrm{CB}}(n) + E_{\mathrm{CB}}(m) - 2E_{\mathrm{VB}}(l),
$$

which is dominated by the band gap $E_g$. For narrow-gap materials (small $E_g$), this denominator is small and the inter-band contribution is large. This is why InSb ($E_g \approx 0.17\;\mathrm{eV}$ at 300 K) has $|g^*| \approx 50$ while GaAs ($E_g \approx 1.52\;\mathrm{eV}$) has $g^* \approx -0.32$.

**Intra-band contributions** (CB $\leftrightarrow$ CB or VB $\leftrightarrow$ VB). The intermediate states run over the other conduction subbands (excluding the doublet states themselves, i.e., $l \neq n, m$). The energy denominator is now

$$
E_{\mathrm{CB}}(n) + E_{\mathrm{CB}}(m) - 2E_{\mathrm{CB}}(l),
$$

which involves subband spacings rather than the band gap. In quantum wells and wires with strong confinement, these spacings can be comparable to $E_g$ for narrow structures, making intra-band corrections significant.

The certified route includes both contributions through the single complete
complement, computing four raw matrix elements per intermediate state:

$$
M_1(n,l),\; M_2(l,m),\; M_2(n,l),\; M_1(l,m).
$$

The antisymmetric combination $M_1 M_2 - M_2 M_1$ ensures that only the
angular-momentum-like part of the coupling contributes. Contributions with
near-zero energy denominators are rejected with a diagnostic; they are never
skipped or regularized into a result that could be mistaken for certified
evidence.

### 5.1.7 Bulk vs QW vs wire g-factor: conceptual comparison

The effective g-factor depends strongly on the dimensionality of confinement:

| Property | Bulk | Quantum Well | Quantum Wire |
|---|---|---|---|
| Confinement | None | 1D ($z$) | 2D ($x$-$y$) |
| Symmetry | Cubic ($T_d$) | Uniaxial ($C_{\infty v}$) | Reduced |
| g-tensor | Isotropic for the certified cubic bulk limit | $g_x = g_y$ only when the [001] fixture has the required symmetry | Geometry- and target-dependent; all three components are reported |
| Roth formula | Analytical bulk reference | Not a universal confined approximation | Not a wire certification oracle |
| Evidence | Roth plus full-spectrum certification | Complete-spectrum/operator certification plus fixture-specific physics reference | Complete-spectrum/operator certification; finite-field or literature evidence is separate |

There is no universal confinement direction for $g^*$. Confinement changes the
target identity, subband spacings, matrix elements, and band alignment together;
the sign, monotonicity, and anisotropy must be established for the named
fixture and target. A width sweep without stable target identity and complete
complement evidence is benchmark-only, not a bulk-limit proof.

---

## 5.2 In the Code

### 5.2.1 Module structure

The g-factor computation is implemented by the shared certification seam and
the executable entry point in `src/apps/main_gfactor.f90`.

| File | Role |
|---|---|
| `src/physics/velocity_observables.f90` | Canonical raw $M_\alpha$ operators, units, adapter provenance, Hermiticity, and representation checks. |
| `src/physics/gfactor_certification.f90` | Physical Kramers target selection, complete-complement Löwdin response, covariance, and evidence status. |
| `src/physics/gfactor_functions.f90` | Spin-operator construction and geometry adapters used by the shared route. |
| `src/apps/main_gfactor.f90` | Reads input, builds/diagonalizes Hamiltonian, calls g-factor routines, writes output. |

Key subroutines:

| Subroutine | Purpose |
|---|---|
| `init_spin_matrices()` | Initializes $8 \times 8$ $\Sigma_x, \Sigma_y, \Sigma_z$ on first call (cached). |
| `select_certified_*_gfactor_target(...)` | Selects a physical CB-leading or VB-leading Kramers doublet by character and ordinal. |
| `compute_certified_lowdin_gfactor(...)` | Consumes the target projector and complete complement, then assembles the signed tensor. |
| `build_velocity_matrices_2d(...)` | Wire: validated x/y CSR commutators plus the free-z `g3` derivative. |
| `compute_optical_matrix_wire(...)` | Wire: optical transition matrix elements for all CB-VB pairs. |

### 5.2.2 Program flow

The g-factor calculation is driven by program `gfactor`. The workflow is:

1. **Parse input** via `input_parser` module (TOML → `simulation_config`), then initialize simulation setup (`simulation_setup_init`).
2. **Validate**: g-factor requires $k=0$ only (`[wave_vector] mode = "k0"`, `nsteps = 0`).
3. **Build Hamiltonian** at $\mathbf{k} = 0$ and diagonalize fully:
   - Bulk/QW: dense LAPACK (`zheev`/`zheevd`)
   - Wire: sparse eigensolver via `make_eigensolver(config)` with `method = "FEAST"`
4. **Certify the spectrum**: verify cardinality, Hermiticity, normalization, and
   complete-complement provenance.
5. **Select the target**: rank physical CB-leading or VB-leading doublets by
   `which_band` and the one-based `band_idx` ordinal; reject ambiguous clusters.
6. **Validate the Kramers subspace** and build the three spin projections.
7. **Build canonical raw operators** with the geometry-specific adapter and
   verify dimensions, units, Hermiticity, and provenance.
8. **Accumulate the complete Löwdin complement**, project the signed response,
   and write either `status=certified` or `status=expected-rejection`.

### 5.2.3 Walkthrough of the canonical raw operators

The shared route evaluates matrix elements of the canonical raw observable
$M_\alpha = dH/dk_\alpha$, not a pre-divided physical velocity and not an
unqualified momentum matrix. The consumer performs the explicit
$\hbar^2/(2m_0)$ normalization when assembling $g$.

For bulk and QW g-factors, the x, y, and z adapters use the k-derivative
construction. Bulk stores an $8\times8$ dense operator; QW may retain its CSR
representation. Both carry `units=eV Angstrom` and are checked against the
same Hermitian contract.

#### Wire mode: geometry-specific raw operators

For quantum wires (`confinement = "wire"`), the confined-coordinate adapter
uses the Heisenberg equation of motion:

$$
M_\alpha = \hbar v_\alpha = -i [r_\alpha, H]
$$

In the CSR representation, this is an element-wise scaling of the wire Hamiltonian:

$$
\left(\frac{dH}{dk_\alpha}\right)_{ij} = -i (r_{\alpha,i} - r_{\alpha,j}) H_{ij}
$$

The x/y commutator route captures the nonzero confined k.p contributions. The
free propagation direction z uses the existing `g3` k-derivative; the
supported perturbation names are `g` and `g3`, with no `g1` or `g2` modes. The
production path requires a complete spectrum for the Löwdin complement and
records operator provenance in `output/gfactor_certificate.dat`.

### 5.2.4 CB vs VB g-factor

The `which_band` flag selects which physical edge to compute:

- `which_band = 0` (CB): select the CB-leading Kramers doublet.

- `which_band = 1` (VB): select the VB-leading Kramers doublet.

`band_idx` is a one-based physical doublet ordinal, ranked independently from
the CB and VB edges. It is never an eigenvector position, a global-gap guess,
or a largest-gap fallback. Mixed character is recorded; ambiguous identity or
a cluster larger than two states is rejected.

### 5.2.5 Sparse mode for quantum wells

For multi-layer QW structures, the Hamiltonian is large ($8N \times 8N$ with
$N = \mathtt{grid\%npoints()}$). The route may retain the raw k-derivative
operators in CSR and apply them with `csr_spmv`; matrix representation and
eigensolver backend remain independent of the physical contract.

### 5.2.6 Wire mode g-factor

For wire mode (`confinement = "wire"`), the program follows a certified branch in `main_gfactor.f90`:

1. Build the 2D sparse k.p terms via `confinementInitialization_2d`.
2. Optionally compute and apply strain via `compute_strain` + `compute_bir_pikus_blocks`.
3. Build the full wire Hamiltonian at $k_z = 0$ with `ZB8bandGeneralized`.
4. Solve via the unified eigensolver with a complete spectrum or a certified
   full-envelope FEAST window.
5. Select the physical CB/VB target from the sorted eigenvalues and verify
   the complete complement.
6. Select the physical Kramers doublet and verify the complete Löwdin
   complement, then apply the shared certified core to the validated CSR
   x/y commutators and `g3` z derivative; no positional or largest-gap
   fallback is permitted.

The wire g-factor computes all three spatial directions ($g_x$, $g_y$, $g_z$)
in a single run, reflecting the anisotropy of the cross-section. For a
symmetric cross-section, $g_x = g_y$; for a rectangular wire, the transverse
components can differ. The current cross-geometry evidence validates the
7×7 GaAs wire-axis result with an independent finite-field oracle and checks
DENSE/FEAST parity. Its width ladder is a confinement trend only; the 200 Å
point is under-resolved and is not claimed as a bulk limit.

### 5.2.7 Tensor assembly

After the raw-operator sums and spin terms are computed, the consumer applies
the g-factor normalization and free-electron contribution:

```fortran
tensor(:,:,:) = -cmplx(0, 1, dp) * tensor(:,:,:) / hbar2O2m0
tensor(:,:,:) = tensor(:,:,:) - (g_free / 2) * sigma(:,:,:)
```

The first line multiplies the accumulated $\sum_l (P_1 P_2 - P_3 P_4)/\mathrm{denom}$ by $-i/(\hbar^2/2m_0)$, converting from the code's natural units to the physical g-tensor convention. The second line subtracts the free-electron spin contribution $(g_0/2)\Sigma$.

The final g-factor values are extracted by projecting the $2 \times 2$ slice of the tensor onto the subspace spin matrix:

```fortran
g_eff(d) = -2.0_dp * sum(real(tensor(:,:,d) * conjg(sigma(:,:,d)))) / sum(abs(sigma(:,:,d))**2)
```

This trace projection mathematically preserves the sign of the g-factor and avoids issues with arbitrary basis rotations from the eigensolver. The three components are written to `output/gfactor.dat`.

### 5.2.8 Memory layout for eigenstates

Understanding the memory layout is essential for following the code:

**QW** (dense, column-major): The eigenstate vector for band $n$ has components $\psi_n(i + (j-1) \cdot N_\mathrm{fd})$ where $i = 1,\ldots,N_\mathrm{fd}$ is the spatial grid index and $j = 1,\ldots,8$ is the band index. This is the **band-interleaved** layout: all spatial points for band 1 come first, then all points for band 2, etc.

**Wire** (flat 2D, column-major): The eigenstate has components $\psi_n((j-1) \cdot N_\mathrm{grid} + f)$ where $f = (i_y - 1) n_x + i_x$ is the flat grid index and $j = 1,\ldots,8$ is the band index. The grid traverses $x$ fastest (inner loop), $y$ slowest.

---

## 5.3 Computed Examples

### 5.3.1 Bulk GaAs conduction band g-factor

The simplest case is a bulk semiconductor. The input configuration (`gfactor_bulk_gaas_cb.toml`) is:

```toml
confinement = "bulk"
FDorder = 2
fd_step = 1
which_band = 0
band_idx = 1

[wave_vector]
mode = "k0"
max = 0.0
nsteps = 0

[bands]
num_cb = 2
num_vb = 6

[[material]]
name = "GaAs"
```

Key observations:
- `confinement = "bulk"` selects bulk mode (8x8 Hamiltonian).
- `fd_step = 1` gives a single spatial point.
- `num_cb = 2` and `num_vb = 6` give the full 8-band basis.
- `which_band = 0` selects the conduction band.
- `band_idx = 1` selects the ground-state Kramers doublet (CB bands 7--8).

Run the calculation:

```bash
cp tests/regression/configs/gfactor_bulk_gaas_cb.toml input.toml
./build/src/gfactorCalculation
```

The output to `output/gfactor.dat` reads:

```
 -0.31500390136823286      -0.31500390136823286      -0.31500390136822709
```

All three components are equal ($g_x = g_y = g_z \approx -0.315$), as expected
for the certified cubic bulk limit. The Roth value is the analytical reference,
not the definition of the full 8-band result.

The breakdown into contributions is:

| Contribution | Value |
|---|---|
| Free-electron $g_0$ | +2.002 |
| Inter-band $\Delta g$ (VB intermediates) | -2.317 |
| Intra-band (CB-CB, skipped for degenerate pair) | ~0 |
| **Total** | **-0.315** |

The inter-band contribution dominates and is negative, reflecting the strong coupling to the valence band through the Kane parameter $P$.

**Bulk InAsW for comparison.** Using the InAsW config:

```bash
cp tests/regression/configs/gfactor_bulk_inasw_cb.toml input.toml
./build/src/gfactorCalculation
```

The result is $g_x = g_y = g_z = -14.858$, a dramatically larger value due to the narrow band gap ($E_g = 0.418$ eV). The Roth formula gives $-14.86$, again in excellent agreement.

### 5.3.2 Certified QW conduction-band g-factor: GaAs/AlGaAs

The accepted physical QW anchor is the complete-spectrum fixture
`tests/regression/configs/gfactor_qw_gaas_algaas_20nm_161.toml`: a 20 nm
GaAs well in Al$_{0.3}$Ga$_{0.7}$As, 161 grid points, `band_idx = 1`, and a
CB-leading target. The g-factor route uses the canonical k-derivative on all
three axes; the QW optical z-commutator is a separate ISBT route.

The certified result is

| Status | $g_x$ | $g_y$ | $g_z$ |
|---|---:|---:|---:|
| numerically certified, physically validated | -0.2041 | -0.2041 | -0.2404 |

The in-plane value is compared with the Snelling et al. GaAs/AlGaAs result and
the growth-axis value with the published fit evaluated at the independently
computed optical transition energy. These are fixture-specific references;
they do not establish a universal confinement trend.

The broken-gap `gfactor_qw_cb.toml` case remains a useful repository
**benchmark-only** example. Its values must not be presented as a literature
oracle or used to infer the sign or monotonicity of another QW stack.

The terminal output also shows the intermediate quantities:

1. **Spin projection** -- the spin Zeeman contribution in the target
   subspace. Its norm records mixed CB/VB character and is part of the
   certificate; a zero or unresolved projection is rejected.
2. **Tensor** -- the full orbital contribution before normalization ($2 \times 2$ complex for each direction).
3. **g-factor** extracted via $g_d = -2\,\mathrm{Re}[\mathrm{Tr}(G^{(d)}\Sigma^{(d)\dagger})] / \mathrm{Tr}(\Sigma^{(d)}\Sigma^{(d)\dagger})$ for each direction.

### 5.3.3 QW g-factor vs well width

Width sweeps are convergence evidence only when the physical target remains
stable and every run has a complete Löwdin complement. The historical
InAsW/GaSbW/AlSbW width plot is not embedded here: its source/configuration
provenance is not part of the accepted matrix, so it cannot serve as a physical
oracle.

The figure reveals several important physical trends:

1. **Narrow-well limit ($L_w \to 0$).** Confinement changes the subband
energies, wave-function mixing, and Löwdin denominators. The sign and
monotonicity of the resulting tensor are stack-dependent; this historical
plot is not sufficient evidence for a universal direction of change.

2. **Wide-well limit ($L_w \to \infty$).** A bulk limit is a hypothesis that
requires a resolved fixed-spacing convergence ladder and a stable target
doublet. It is not established by the historical figure or by a single wide
grid.

3. **In-plane vs growth-direction anisotropy.** The [001] symmetry enforces
   $g_x = g_y$ on the symmetric fixture, but it does not determine the sign
   or relative magnitude of that pair versus $g_z$. Those values depend on
   the subband spectrum and matrix elements and must be benchmarked for the
   specific layer stack.

These results are useful as a repository benchmark for this exact stack. They
do not by themselves confirm a bulk-to-confinement crossover; that claim needs
the resolved, fixed-spacing convergence evidence described in Issue 12.

### 5.3.4 Wire g-factor: all three spatial directions

For a quantum wire with confinement in the $x$-$y$ plane and free propagation
along $z$, the g-factor is generally anisotropic in all three directions. The
certified wire computation:

1. Solves the wire Hamiltonian at $k_z = 0$ and certifies the complete
   complement required by Löwdin partitioning.
2. Builds the x/y CSR commutators element-wise,
   $(dH/dk_\alpha)_{ij} = -i(r_{\alpha,i}-r_{\alpha,j})H_{ij}$.
3. Uses the existing `g3` k-derivative for z because all wire points share
   the same propagation coordinate.
4. Applies the shared certified Kramers/Löwdin core and records provenance.

The three g-factor components $g_x$, $g_y$, $g_z$ reflect the broken
rotational symmetry: $g_x \neq g_y$ for a rectangular wire, while
$g_x = g_y$ is recovered for a symmetric cross-section. The current matrix
has an independent finite-field check for the 7×7 GaAs wire-axis result and
DENSE/FEAST parity. It also includes a fixed-width 140 Å resolution sweep
(11×11 through 17×17, all full-spectrum FEAST). The refinement trend is
stable, but the finest result remains benchmark-only; the 200 Å point in the
separate width ladder is under-resolved and neither is claimed as a bulk
limit.

The detailed wire g-factor calculation is presented in Chapter 8 (Quantum Wires), which includes full config files, convergence analysis, and cross-section geometry effects.

The historical wire-size and cross-geometry plots are omitted because their
source/configuration provenance is not part of the accepted matrix. The
certified replacement is the generated
`figures/lecture_05_wire_gfactor.png`, tied to the complete 7x7 GaAs fixture;
the finite-field check covers only its $g_z$ component.

---

## 5.4 Discussion

### 5.4.1 Physical interpretation

The effective g-factor is a probe of the **band mixing** in the target doublet. Several physical trends emerge from the Löwdin formula:

1. **Band gap dependence.** The dominant inter-band contribution scales as $\Delta g \propto -E_P / E_g$. Narrow-gap semiconductors (InSb, InAs) have large negative g-factors; wide-gap materials (GaN, ZnO) have g-factors close to $g_0 \approx 2$.

2. **Confinement effects.** Quantized subband energies change the denominators,
   target character, and matrix elements together. The sign and magnitude of
   the change are stack- and target-dependent: the certified GaAs/AlGaAs anchor
   is one result, while the broken-gap InAs/GaSb case remains benchmark-only.

3. **Spin-orbit coupling.** The SO band (bands 5--6) contributes to $\Delta g$ through the split-off energy $\Delta_{\mathrm{SO}}$ in the denominator. Materials with small $\Delta_{\mathrm{SO}}$ (InSb) have enhanced SO contributions.

4. **Anisotropy.** Cubic bulk symmetry gives equal components in the certified
   bulk limit. A symmetric [001] QW enforces $g_x=g_y$, while a wire reports
   all three laboratory components; equality or inequality follows from the
   named cross-section and target, not from geometry labels alone.

### 5.4.2 8-band vs 14-band g-factor accuracy

The 8-band model includes only the CB, HH, LH, and SO bands. Remote bands (higher conduction bands, deeper valence bands) are absent. Their contribution to $\Delta g$ is estimated to be of order 0.1--0.5, which is significant for materials with $|g|$ near zero (e.g., GaAs).

A 14-band model (adding the $p$-like conduction bands and $s$-like valence bands) would capture these remote-band contributions. For GaAs, the 14-band correction shifts $g^*$ by approximately +0.1 to +0.2, bringing the 8-band value of $-0.32$ closer to the experimental $-0.44$. For narrow-gap materials where the inter-band contribution dominates, the 8-band model is already quite accurate (the Roth formula works well because remote-band effects are small relative to the dominant CB-VB coupling).

### 5.4.3 g-factor vs well width trend

Width sweeps are evidence about a specified stack only after the target ordinal,
Kramers closure, complete complement, and operator provenance remain stable.
The accepted matrix includes a homogeneous-QW bulk-limit check and a resolved
20 nm GaAs/AlGaAs anchor; it does not justify a universal monotonic trend or a
claim that every confined value moves toward $g_0$.

### 5.4.4 Parameter sensitivity

The g-factor is sensitive to the material parameters in a well-defined hierarchy:

1. **Kane energy $E_P$** enters linearly in the Roth formula. A 5% change in $E_P$ produces a 5% change in $\Delta g$. This is the dominant sensitivity.

2. **Band gap $E_g$** enters quadratically in the denominator. A 5% change in $E_g$ produces approximately a 10% change in $\Delta g$ for materials where $\Delta_{\mathrm{SO}} \ll E_g$.

3. **Spin-orbit splitting $\Delta_{\mathrm{SO}}$** enters linearly in the numerator. For materials where $\Delta_{\mathrm{SO}} \ll E_g$ (GaAs, InP), this is a secondary parameter.

4. **Luttinger parameters** $\gamma_1, \gamma_2, \gamma_3$ affect the intra-band contributions and the wave function shape in QW/wire structures, but have minor influence on the bulk CB g-factor.

The Vurgaftman and Winkler parameter sets can give slightly different g-factors for the same material. For example, bulk GaAs gives $g^* = -0.315$ with Vurgaftman parameters and $g^* = -0.322$ with Winkler parameters (a 2% difference). The discrepancy arises from the different values of $E_P$ (28.8 vs 28.89 eV) and $\gamma$ parameters.

### 5.4.5 Tips for accurate g-factor calculations

- **Always start from bulk.** Verify that your bulk g-factor matches the Roth formula prediction before moving to confined structures. This validates the material parameters.
- **Use enough grid points.** The g-factor is sensitive to the wave function shape. For QW calculations, at least 80--100 FD points across the well is recommended; the resolved 20 nm GaAs/AlGaAs anchor uses approximately 80 points across the well and is checked against both literature and a homogeneous-QW bulk limit.
- **Require completeness.** Use a full-spectrum solve or an explicit accepted
  completeness certificate; a truncated window is rejected before Löwdin
  evaluation.
- **Treat near-zero denominators as failures.** The certified route does not
  warn and skip them, regularize them, or emit a plausible tensor.
- **For wires, use sufficient grid resolution** in both $x$ and $y$. The g-factor anisotropy $g_x - g_y$ is sensitive to the wire cross-section shape, which is resolved by the 2D grid.
- **The `g_free` constant** in `defs.f90` is set to the CODATA value 2.00231. If comparing with older literature that uses $g_0 = 2.0$, the difference of 0.0023 may be significant for materials with $|g| \approx 0$.

### 5.4.6 Connection to other chapters

- The raw operator contract is shared conceptually with optics, but the routes
  are explicit: QW g-factors use k-derivatives on all axes, while QW ISBT may
  request a separately labelled z commutator. No optical prefactor is hidden in
  the g-factor operator.
- The self-consistent Schrodinger-Poisson solver (Chapter 7) modifies the band profiles and thus the wave functions, which in turn affect the g-factor. For doped structures, running the SP loop before the g-factor calculation is essential.
- Strain (Chapter 4) changes the band offsets and mixes the VB states, modifying the inter-band contributions to $\Delta g$.
- The quantum wire g-factor calculation (this chapter, Section 5.3.4) is treated in full detail in Chapter 8, including convergence studies and cross-section geometry effects.

### 5.4.7 Validation

The evidence matrix separates numerical certification from physical validation:
bulk CB rows have Roth references, the QW CB anchor has fixture-specific
literature checks, and the wire has an independent finite-field check only for
$g_z$. A benchmark or illustrative output is not promoted by a passing plot.

**Table 5.1:** g-factor validation summary.

| System | Evidence status | g-factor (computed) | Reference |
|--------|-----------------|---------------------|-----------|
| Bulk GaAs (CB) | certified + physically validated | $g_x=g_y=g_z=-0.315$ | Roth reference |
| Bulk InAsW (CB) | certified + physically validated | $g_x=g_y=g_z=-14.858$ | Roth reference |
| GaAs/AlGaAs 20 nm QW (CB1, 161-point mesh) | certified + physically validated | $g_x=g_y=-0.204$, $g_z=-0.240$ | Snelling et al. (1991) + Yugova et al. (2006) |
| GaAs wire (7×7, 30 Å sq.) | certified + benchmark-only physical evidence | $g_x=g_y=1.615$, $g_z=5.462$ | DENSE/FEAST parity; finite-field check for $g_z$ |

**Notes:**

1. The bulk GaAs discrepancy between the 8-band value (-0.315) and experiment (-0.44) is well understood: the 14-band correction (adding $p$-like CB states) shifts $g^*$ by approximately +0.1 to +0.2, bringing the total close to the experimental value. For narrow-gap materials where $|\Delta g| \gg 0.1$, the 8-band model is already highly accurate.

2. The current physical QW anchor is the resolved 161-point 20 nm
   GaAs/AlGaAs fixture. Its independently computed optical transition energy
   evaluates the published growth-axis fit; the broken-gap InAs/GaSb values
   remain a repository benchmark because no same-stack tensor oracle is accepted.

3. The wire values are numerical certification results for the stated GaAs
   mesh and are not bulk or literature values. A direct finite-field calculation
   checks only $g_z$ on that fixture; the fixed-width sweep demonstrates a
   refinement trend, while the resolved bulk limit remains a scalability work
   item.

---

## Verification

This lecture's companion is a reproducible teaching runner. It hard-stops on a
nonzero executable result or a missing/non-certified g-factor certificate, and
it writes figures only after the required checks pass:

```bash
make lecture-05
```

or directly:

```bash
python3 scripts/lecture_05_gfactor.py
```

### Code-Output Anchors

The primary evidence commands are:

```bash
ctest --test-dir build -R 'verification_(bulk_gfactor_certification|qw_gfactor_dense_feast|wire_gfactor_certification|cross_geometry_certification_matrix)$' --output-on-failure
python3 tests/integration/test_lecture_05_certification_gate.py
```

The companion consumes these stable fixtures and records the following
provenance in its output: bulk CB Roth rows from
`verify_bulk_gfactor_certification.py`, the 161-point GaAs/AlGaAs QW anchor
from `gfactor_qw_gaas_algaas_20nm_161.toml`, and the complete 7x7 GaAs wire
fixture from `wire_gaas_k0_complete.toml`. The plotted values are regenerated
by the script; an upstream failure prevents plot generation.

![Overlay plot](figures/lecture_05_gfactor_comparison.png)

![QW g-factor](figures/lecture_05_qw_gfactor.png)

![Certified wire g-factor](figures/lecture_05_wire_gfactor.png)
