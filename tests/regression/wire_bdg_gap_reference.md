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

For the four momentum samples at B = 0, μ = 0.6492 eV, the half-gaps are
approximately 0.002381, 1.428951, 2.221419 and 3.868442 eV. The original
FEAST window contains four states at Γ and zero at the other three points.
The expected behavior is rejection at slice 2 for that window.
The positive path requires all 2704 states at every point. The minimum
occurs at Γ on this grid. High-k samples exercise solver dispatch only.
These four samples establish neither a continuous Brillouin-zone bound nor
a topological phase transition.
