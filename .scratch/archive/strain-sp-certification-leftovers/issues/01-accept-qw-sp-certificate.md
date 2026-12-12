# Accept the QW SP fixed-point certificate

Type: task
Status: resolved
Parent: ../map.md
Blocked by:

## Question

Does the existing 81-point k-parallel candidate payload satisfy the archived
QW SP fixed-point contract under a documented resource budget, and can the
supported QW SP rows and downstream lecture handoff therefore be promoted?

Reconcile or rerun the candidate as needed. Acceptance requires a converged
flag and final potential change below tolerance, finite observables and
complete certified eigenpairs, integrated charge balance, exact Dirichlet
boundaries, an independently recomputed Poisson residual, stable state
identity, and complete fixture/artifact provenance. Update the existing
ledger and handoff tests from payload validation, never file existence or an
iteration/log surrogate. If any gate fails, preserve expected-rejection and
record the measured reason instead of weakening the contract.

## Answer

Yes. The committed candidate satisfies the bounded QW SP fixed-point contract,
so `SP-QW-CHARGE-NEUTRAL` is physically validated. `SP-QW-FIXED-FERMI` and
`SP-QW-KPAR-GRID` are published as numerical controls and remain
`benchmark_only` physically. Combined strain+SP and every optical observable
remain excluded.

The tracked verifier stages ten generated QW cases for `bandStructure` in
temporary directories. QW defaults resolve to DENSE-LAPACK with INDEX
selection; the certificate covers fd grids 51/81/101, k-parallel counts
21/41/81, zero-doping, two fixed-Fermi runs, and alternate mixing. Each direct
case has a 1,200-second ceiling, for a maximum solver budget of 12,000 seconds.
The artifact-introducing commit and the pre-reconciliation working tree used
the same verifier blob (`1675e529a9e5f278629f69cc079681d885916918`). No
simulation rerun was needed because the committed raw profiles and checks were
complete.

Measured 81-point control: converged in 84 iterations with
`|dPhi| = 5.678171e-9 < 1e-8`, neutrality error `6.0378e-8 < 1%`, independent
relative Poisson residual `2.0496e-6 < 1e-4`, finite observables, exact zero
Dirichlet boundaries, and 12 complete finite k=0 eigenpairs with CB1 identity.
The 101-point physical baseline converged in 39 iterations with
`|dPhi| = 7.123054e-9`, neutrality error `2.0942e-9`, and relative Poisson
residual `1.2554e-6`; the zero-doping, spatial-grid, fixed-Fermi repeatability,
and alternate-mixing gates all pass. Fixed-Fermi reruns agree exactly at the
recorded precision.

The handoff now validates the committed JSON payload and its raw `sc_phi` /
`sc_charge` final profiles rather than file existence. While reconciling it,
the shared serializer's table-shape comparison was corrected to compare row
counts, because potential and charge tables intentionally have four and three
columns. The publication ledger, lecture handoff, SP lecture, remaining-work
brief, and focused fail-closed tests are synchronized.

Verification:

- `python3 tests/integration/test_strain_sp_handoff.py`
- `python3 tests/integration/test_strain_evidence_matrix.py`
- `ctest --test-dir build -R 'strain_validation_(evidence_matrix|downstream_handoff)' --output-on-failure`
- `ctest --test-dir build -R 'coverage_(metadata_contract|matrix)' --output-on-failure`
- JSON parsing, Python byte-compilation, and scoped `git diff --check`
