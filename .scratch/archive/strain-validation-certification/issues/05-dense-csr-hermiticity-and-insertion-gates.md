Type: task
Status: resolved
Parent: ../map.md
Blocked by: 02, 03, 04

## Question

Which shared insertion and representation gates are needed before a strain
route can feed downstream observables?

Prove that strain insertion preserves Hermiticity and finite values in the
dense and CSR constructions, that the unstrained limit is additive and
reproducible, and that a missing/ambiguous strain result fails explicitly.
Where dense and CSR represent the same strained QW or wire fixture, compare
the certified energy subspaces and shifts with a physics-based tolerance.

Keep the strain table and Bir–Pikus formula as the only sources of topology
and scalar shifts. Do not duplicate formulas in verifiers or add a generic
abstraction without a concrete second consumer.

## Answer

The shared insertion gates are already satisfied by the existing production
and validation tests; no production-code change is needed for this ticket.

- Dense QW strain insertion passes the `test_qw_strain_hermitian` gate with a
  `1e-12` residual threshold. CSR wire strain insertion passes
  `test_wire_strain_hermitian` with a `1e-10` threshold. Non-finite entries
  cannot pass these residual/max-error assertions.
- The strained QW dense/CSR route uses the production
  `compute_strain` → `compute_bir_pikus_blocks` path, then compares the
  complete dense and CSR operators element-wise at Γ, finite in-plane k, and
  Γ again after cache reuse. The gate is `max |H_dense-H_CSR| < 1e-12`; the
  selected edge subspaces also pass eigenpair residual, norm, orthogonality,
  and projector checks. Wire has no independent dense Hamiltonian builder,
  so no false dense/CSR wire-parity claim is made.
- The unstrained limit is additive: the production QW certificate compares
  matched strained/unstrained runs, and the GaAs/GaAs zero-mismatch control
  reports a maximum strain-induced shift of `0.0 meV`. The same certificate
  records `0.0 eV` maximum dense-vs-FEAST/CSR difference for its reduced
  strained fixture.
- Evidence fails closed. Missing eigenvalue/character output, mismatched
  energy/character cardinality, incomplete Kramers pairs, or a missing
  CB-leading pair raises an explicit rejection in
  `validation/strain/test_strain_qw.py`; an unresolved/mixed physical
  identity cannot become a passed HH/CB row. The required-evidence
  meta-test also passes its missing-output checks.

Fresh verification:

```text
OMP_NUM_THREADS=1 ctest --test-dir build -R 'test_hamiltonian$|test_hamiltonian_2d$|test_strain_solver$' --output-on-failure
100% tests passed out of 3

OMP_NUM_THREADS=1 python3 validation/strain/test_strain_qw.py
Summary: 4/4 evidence rows passed

python3 tests/integration/test_required_evidence_fail_closed.py
PASS: required verification evidence fails closed
```

The resulting certification boundary is: QW dense/CSR insertion and edge
parity are numerically certified; wire strain insertion is Hermitian and
finite as an operational gate but remains benchmark-only/physically
unresolved until the boundary-matched reference fixture is selected.
