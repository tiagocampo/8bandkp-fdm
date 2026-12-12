# Assess Gamma-point wire convergence fixtures

Type: task
Status: resolved
Parent: ../map.md
Blocked by: 02, 03

## Question

Which existing wire convergence cases, if any, can graduate from exploratory
rows to eligible Gamma-point g-factor evidence under the accepted
`k_z=0` route?

Use only cases with machine-derived complete provenance, a certified Gamma
target, the required signed components, and justified transverse
mesh/domain convergence. The finite-`k_z` pairing, field tensor, and oracle
gates are not applicable because ticket 03 deliberately keeps that response
out of scope. Publish the smallest reproducible fixture set and
ledger/verifier/CTest coverage needed to recompute each status from its
artifact paths. Keep rows that show only a numerical trend labelled
`benchmark-only`; if none qualifies, leave the wire convergence list empty
and record an explicit `expected-rejection`. Do not call the under-resolved
200 Angstrom width-ladder point a bulk-limit certificate or promote a row
because the Gamma-point focused test is green. Preserve existing QW
fixtures, accepted `k_z=0` evidence, and all measured failure reasons.

## Answer

No wire row graduates to eligible Gamma-point g-factor evidence. The
reproducible wire convergence list remains empty. The fixed-width series is
retained as `benchmark-only` resolution evidence, and the partial-window
fixtures are explicit `expected-rejection` cases.

Fresh evidence was run on 2026-08-29 with GNU Fortran 16.2.1, CMake 4.4.2,
Ninja 1.13.2, Linux 6.18.44-1-MANJARO, and `OMP_NUM_THREADS=1`:

```text
cmake --build build --target bandStructure gfactorCalculation
cmake --build build
```

Both builds exited 0 (`ninja: no work to do`). The existing matrix was run
through CTest:

```text
GFAC_MATRIX_OMP_THREADS=1 ctest --test-dir build \
  -R '^verification_cross_geometry_certification_matrix$' --output-on-failure
```

It passed 1/1 in 629.91 s. The fresh
`output/cross_geometry_cert_matrix.{dat,json}` contains 24 rows: 7
`certified` numerical rows, 2 `expected-rejection` rows, and 15
`benchmark-only` rows. The matrix uses the existing
`tests/integration/verify_cross_geometry_gfactor_matrix.py` and
`cross_geometry_cert_schema.py`; the schema smoke also passed. No source,
configuration, CTest, verifier, or production files were changed.

The direct partial-window controls were staged outside the repository and
returned the required nonzero status with a certificate and no g-factor
response:

| Fixture | Backend/mode; grid and matrix dimension | Returned; complement | Result and artifact |
| --- | --- | --- | --- |
| `wire_gaas_convergence_5x5.toml` | GaAs wire, FEAST/ENERGY, 5x5, `D=200` | 23; `0` | `rc=1`, `status=expected-rejection`, `solver_complete=false`, `complete_complement=false`; certificate at `/tmp/8bandkp-ticket06-partial5.oWe1MS/output/gfactor_certificate.dat`; elapsed 1 s |
| `wire_gaas_convergence_11x11.toml` | GaAs wire, FEAST/ENERGY, 11x11, `D=968` | 23; `0` | `rc=1`, same complete-complement diagnostic; certificate at `/tmp/8bandkp-ticket06-partial11.7xHXoU/output/gfactor_certificate.dat`; elapsed 5 s |
| `wire_inas_gfactor.toml` | InAs wire, FEAST/ENERGY, 11x11, `D=968` | 12; `0` | `rc=1`, `status=expected-rejection`, `solver_complete=false`; certificate at `/tmp/8bandkp-ticket06-partial-inas.y9Hoc3/output/gfactor_certificate.dat`; elapsed 3 s |

The direct certificates preserve the target identity/ordinal, signed-operator
provenance, tolerances, and rejection reason. The zero `g_x/g_y/g_z` fields on
these rejection rows are placeholders and are not physical results.

Direct accepted controls were also staged outside the repository. They
produced `gfactor.dat` and certified full complements:

| Fixture | Backend/mode; `D` / complement | Target; signed `(g_x,g_y,g_z)` | Residuals; elapsed |
| --- | --- | --- | --- |
| `wire_gaas_full_5x5.toml` | DENSE/LAPACK FULL; `200 / 198` | CB-leading ordinal 1; `(1.8163379930, 1.8163379930, 4.4903069781)` | TR `3.72e-15`, covariance `1.03e-15`; `<1 s`; `/tmp/8bandkp-ticket06-complete-case.Pxt9zL/output/` |
| `wire_gaas_k0_complete.toml` | DENSE/LAPACK FULL; `392 / 390` | CB-leading ordinal 1; `(1.6154333551, 1.6154333551, 5.4617868728)` | TR `9.10e-15`, covariance `3.13e-15`; 1 s; `/tmp/8bandkp-ticket06-complete.9cFrnB/output/` |
| `wire_gaas_full_11x11.toml` | DENSE/LAPACK FULL; `968 / 966` | CB-leading ordinal 1; `(1.1899869276, 1.1899869276, 6.3543043760)` | TR `1.10e-15`, covariance `4.14e-15`; 10 s; `/tmp/8bandkp-ticket06-complete-case.JVdFCE/output/` |

The four checked-in fixed-width 140 Angstrom rows were all freshly exercised
by the matrix and each returned `rc=0`, `status=certified`,
`solver_complete=true`, and `complete_complement=true`:

```text
wire_gaas_width140A_11x11.toml: D=968,  complement=966, (gx,gy,gz)=(0.1225378558, 0.1225378558, 7.9279526718)
wire_gaas_width140A_13x13.toml: D=1352, complement=1350, (gx,gy,gz)=(0.1390847487, 0.1390847487, 7.5869305250)
wire_gaas_width140A_15x15.toml: D=1800, complement=1798, (gx,gy,gz)=(0.1518230510, 0.1518230510, 7.3506087890)
wire_gaas_width140A_17x17.toml: D=2312, complement=2310, (gx,gy,gz)=(0.1619090612, 0.1619090612, 7.1776614458)
```

Across those rows, the target stayed `CB-leading`, `band_idx=1`, and
`pair_spread=0`; CB/VB weights moved only from `0.981040/0.018960` to
`0.979384/0.020616`; the maximum TR residual was `1.59e-13` and maximum
covariance residual `1.54e-14`. Every row recorded x/y CSR commutator and z
`g3` k-derivative operators in eV Angstrom, dimensions, and the existing
denominator/Hermiticity/spin/covariance tolerances. These are machine and
operator checks, not physical validation.

Using `tests/integration/convergence_helpers.py` on the four fixed-width rows
with `h=14, 11.6666666667, 10, 8.75 Angstrom` gives monotone sequences and
Richardson/GCI diagnostics for every signed component:

```text
g_x: Richardson=0.1948566947, 3-grid=0.2058465393, GCI=25.4368%, rates=1.7484,1.6969
g_y: Richardson=0.1948566947, 3-grid=0.2058465393, GCI=25.4368%, rates=1.7484,1.6969
g_z: Richardson=6.6127001247, 3-grid=6.4944501784, GCI=9.8389%, rates=2.3381,2.3792
```

The existing 20% wire GCI diagnostic therefore does not pass for x/y. More
importantly, no checked-in or emitted artifact records the required boundary
decay (`<1e-3`, preferably 3--5 decay lengths), and the only independent
finite-field r-times-v oracle is wired to the separate 7x7 GaAs control, not
the 140 Angstrom ladder. The fixed-width rows are therefore benchmark-only,
not physically validated convergence evidence. The 20/30/55/200 Angstrom
rows are a width ladder, not a mesh ladder; the 200 Angstrom 11x11 point is
under-resolved and is not a bulk-limit certificate.

The only honest resolution is thus: keep `CONVERGENCE_FIXTURES_WIRE=()`;
retain `WIRE_FIXED_WIDTH_FIXTURES` as benchmark-only resolution evidence;
retain the three partial-window cases as expected rejection; add no new
fixture, oracle, ledger, schema, verifier, or CTest surface. No follow-up
ticket is needed for this answer. A future physical promotion would need a
geometry-matched independent oracle, explicit boundary-decay artifact, and
passing all-component Richardson/GCI evidence.
