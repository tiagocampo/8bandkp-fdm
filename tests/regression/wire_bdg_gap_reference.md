# Reproducing the strained-wire gap references

Both regressions use the same 13 × 13 InAs/GaAs cross section, strain
configuration and eight-band Hamiltonian. Each BdG matrix has dimension
2704. The reference checks the numerical spectrum of that model. It cannot
independently validate material parameters, boundary conditions, or the
choice of physical model.

## Method

The reference driver builds one CSR slice directly for each field, chemical
potential and momentum. It converts the matrix to dense form and solves the
entire **lower** triangle with LAPACK ZHEEV in eigenvalue-only mode. It checks
finite eigenvalues and symmetry of the central pair to 1e-10 eV for these
specific fixtures. It reports twice the smallest absolute eigenvalue, plus
the number of levels in the inclusive ±5 meV window. It does not call the
sweep driver, gap reducer, eigensolver factory or Pfaffian functions.

The fixed-kz application uses FEAST. The four-point comparison requires the
full dense **upper** triangle with eigenvectors and the solver's residual,
normalization and orthogonality checks. These are different numerical
paths with shared Hamiltonian construction.

From the repository root, use a CMake build with BUILD_TESTING=ON and pFUnit available.

```bash
cmake --build build --target wire_bdg_gap_reference
repo=$PWD
for suffix in 2d 2d_nk4_smoke; do
  work=$(mktemp -d)
  cp "tests/regression/configs/wire_inas_gaas_bdg_topological_${suffix}.toml" "$work/input.toml"
  (cd "$work" && OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 "$repo/build/tests/wire_bdg_gap_reference")
done
```

Read the lines beginning with `REFERENCE`. The columns are Bx (T), μ (eV),
kz (Å⁻¹), eigenvalue count, gap (eV) and levels within ±5 meV.

## Interpretation

The earlier ten-point reference predates the vector Zeeman operator in
`src/physics/magnetic_field.f90`. The present operator uses
−g μB **B**·**σ** / 2. At B = 0 both versions agree. The current 0–5 T
sample shows suppression at both chemical potentials. It ends before any
observed reopening. Retain the separate transition test for that question.
The fixed-kz reference's third column is the application's projected sign,
excluded from the numerical gap comparison under ADR 0008 §4.

### Field response at fixed chemical potential

Compare `tests/regression/data/wire_inas_gaas_bdg_topological_2d_phase.dat`
at `9410bbe^` and `9410bbe`. At each μ (0.6491 and 0.6493 eV), subtract
successive gaps in meV and divide by the field step of 1.25 T. Both
chemical potentials give the following slopes to five decimal places.

| Bx interval (T) | Earlier gap slope (meV/T) | Current gap slope (meV/T) |
| --- | ---: | ---: |
| 0–1.25 | −1.72167 | −0.86772 |
| 1.25–2.50 | −1.72174 | −0.86772 |

The zero-field gaps agree at the precision of the files. The current
slope magnitude is 50.4% of the earlier value at matched μ. This is
consistent with the changed Zeeman scale. Comparing two revisions
cannot isolate that term from other changes or locate a critical field
for the separate μ = 0.6492 eV regression.

### Extended field control at kz = 0

In a temporary copy of the 2D fixture set `gap_sweep_B_min = 5.0`,
`gap_sweep_B_max = 6.0`, both chemical potential bounds to 0.6492 eV
and `gap_sweep_nMu = 1`. Keep five field points. The reference driver
returns 2704 eigenvalues per point. At Bx = 5, 5.25, 5.5, 5.75 and 6 T
the gaps in meV are 0.423341, 0.206411, 0.010520, 0.227450, 0.444381.
The 5 T value agrees with the historical test run at its printed precision.
The sampled gap increases beyond 5.5 T. All five values are positive,
so this control establishes neither a zero crossing nor a change in
topological invariant. The 1D regression retains 0, 2.8 and 5 T, then checks 5.5 and 6 T
against this independent control. The separate 2D regression retains its
original ten points. Lecture 13 samples both chemical potentials again
at 5, 5.5 and 6 T to locate the shared minimum on that coarse grid.

Run `topologicalAnalysis` with the same staged input (FEAST ENERGY,
±5 meV, two OpenMP threads and one MKL thread). Compare column 4 of
`output/z2_phase_diagram.dat` to the reference gap at each matching
field and μ. The largest absolute difference across the five points
was 4.32 × 10⁻¹³ eV, below the 10⁻⁸ eV tolerance. The run completed
without logged warnings or fallback. The projected sign stayed at −1 across
all five points. The reported |Pf| stayed at 4 × 10⁻⁸ throughout.
The application reported no phase transition.

### Why the fixed-kz projected sign stays constant

At kz = 0 the local conduction pair and its holes have the block form
`H = [[h, D], [-D, -h*]]`, where h is Hermitian, * denotes complex
conjugation and D is real antisymmetric with off-diagonal magnitude Δ.
`wire_pfaffian_witness_sweep` multiplies H on the right by τy ⊗ I.
The result has diagonal blocks iD and off-diagonal blocks −ih and −ih*.
Since (h*)ᵀ = h, the off-diagonal blocks cancel in the operation
`(A - transpose(A))/2` performed by `complex_pfaffian`.

The remaining 4 × 4 Pfaffian is (iΔ)² = −Δ² at every site. For uniform
Δ = 0.0002 eV this gives the observed −4 × 10⁻⁸ eV². The projected
witness therefore discards the normal block, including the Zeeman term.
Its constant sign cannot rule out a transition. This calculation concerns
the local projection only and leaves the independently computed gaps intact.

### Four momentum samples

For the four momentum samples at B = 0, μ = 0.6492 eV, the half-gaps are
approximately 0.002381, 1.428951, 2.221419 and 3.868442 eV. The original
FEAST window contains four states at Γ and zero at the other three points.
The expected behavior is rejection at slice 2 for that window.
The positive path requires all 2704 states at every point. The minimum
occurs at Γ on this grid. High-k samples exercise solver dispatch only.
These four samples establish neither a continuous Brillouin-zone bound nor
a topological phase transition.
