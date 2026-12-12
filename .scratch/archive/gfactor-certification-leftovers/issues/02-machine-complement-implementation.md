# Implement typed machine-derived Löwdin complement provenance

Type: task
Status: resolved
Parent: ../map.md
Blocked by: 01

## Question

How should the accepted contract from
[Decide typed Löwdin complement provenance and completeness predicate](01-machine-complement-provenance.md) be
implemented at the existing eigensolver-result and g-factor seams without
weakening the certified target or Löwdin contracts?

Implement only the decided typed fields and derived predicate. Remove the
free-form completeness attestation and any contradictory caller override;
missing, partial, non-finite, or non-converged provenance must fail with the
existing context-rich diagnostic style before a g-factor response is emitted.
Reuse existing result types, serialization, rejection fixtures, and test
seams. Add focused positive and fail-closed unit/integration evidence for the
predicate, including the relevant dense/CSR or backend path already supported
by the contract. Preserve the fixed basis, certified Kramers doublet identity,
signed tensor, matrix-format independence, and accepted `k_z=0` behavior. Do
not add finite-`k_z` wire behavior or choose its physics contract here.

## Answer

Implemented the accepted seam: `eigensolver_result` now carries
`matrix_dimension` alongside typed selection/provenance, global-index coverage,
convergence, numerical-certification, and quality metrics. `setup_solve_gamma_point`
preserves that result for the g-factor app, and
`compute_certified_lowdin_gfactor` consumes only the intact typed result; the
caller-supplied completeness Boolean/string attestation is gone.

`complete_complement_provenance` derives completeness only for a finite,
complete `D`-state payload with exact `[1,D]` global coverage, accepted solver
status/quality metrics, and internally consistent FULL, INDEX, or ENERGY
requested coverage. Missing, contradictory, partial, non-finite, warning, or
non-converged provenance fails closed before Löwdin response assembly. The
legacy certificate aliases remain derived serializer fields and reset to
`complete_complement=false`, `solver_complete=false`, `complement_count=0`,
and an empty completeness certificate on rejection; `gfactor.dat` remains the
three-number signed-component surface.

Evidence run freshly:

- `cmake --build build --target gfactorCalculation test_gfactor_certification test_simulation_setup` (targets current; Ninja: no work to do)
- `ctest --test-dir build --output-on-failure -R '^(test_eigensolver|test_wire_solver_contract|test_gfactor_certification|test_simulation_setup)$' -j 1` (4/4 passed)
- `ctest --test-dir build --output-on-failure -R '^(verification_bulk_gfactor_certification|verification_wire_gfactor_certification|verification_wire_gfactor_dense_feast|verification_qw_gfactor_dense_feast)$' -j 1` (4/4 passed)
- `ctest --test-dir build --output-on-failure -R '^verification_diagonalization_certification$'` (1/1 passed)
- `ctest --test-dir build --output-on-failure -R '^(regression_gfactor_bulk_gaas_vb|regression_wire_insb_gfactor)$' -j 1` (2/2 passed; expected rejections serialized and `gfactor.dat` stayed absent on early wire rejection)
- Python AST parse, `bash -n tests/integration/test_gfactor_expected_rejection.sh tests/integration/test_wire_insb_gfactor.sh`, and `git diff --check` (all passed)

The accepted Gamma-point bulk/QW/wire route is covered, including dense and
FEAST positive certification where configured. Finite-`k_z` wire pairing,
identity, field splitting, and convergence remain for
[Decide the finite-`k_z` wire pairing, identity, and field-splitting contract](03-finite-k-wire-contract.md); no finite-`k_z` behavior or physical
promotion was added here.
