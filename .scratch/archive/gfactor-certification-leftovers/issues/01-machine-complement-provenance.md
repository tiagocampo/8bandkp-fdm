# Decide typed Löwdin complement provenance and completeness predicate

Type: grilling
Status: resolved
Parent: ../map.md
Blocked by:

## Question

Which typed eigensolver facts and exact derived predicate should replace the
free-form complete-complement attestation in the shared g-factor path?

Resolve the contract before implementation. It must name the owning result
fields and representations for, at minimum, matrix dimension, returned count,
global-index or energy-window coverage, convergence, residual, normalization,
and orthogonality. It must state the Boolean/quantitative predicate that makes
the complementary manifold complete, including consistency between requested
and returned coverage, and the handling of missing, partial, non-finite,
non-converged, contradictory, or FEAST-windowed results. Do not invent new
scientific thresholds: reuse existing solver-quality policy or record a
separate justified decision.

The resolution must also identify the serializer and diagnostic fields, the
smallest positive and fail-closed rejection cases, and the unit/integration
evidence that will prove them. Preserve the certified Kramers doublet, signed
tensor, matrix-format independence, and accepted Gamma-point behavior. This is
a contract decision only; implementation belongs to
[Implement typed machine-derived Löwdin complement provenance](02-machine-complement-implementation.md).

## Answer

The `eigensolver_result` is the sole provenance carrier for the shared
Löwdin path. The future implementation adds `matrix_dimension`; let
`D = result%matrix_dimension`. It passes the intact typed result into the
shared routine and removes the caller-supplied completeness Boolean and
free-form certificate argument. `gfactor_result` is only the serialization
snapshot of the derived outcome.

The exact complement predicate is true only when all of the following hold:

- `D > 0`; `nev_found = returned_count = D`; `eigenvalues` has `D` finite
  entries; and `eigenvectors` is a finite `D x D` matrix.
- `global_indices` has exactly `1, 2, ..., D`, with `returned_il = 1` and
  `returned_iu = D`.
- `converged`, `selection_complete`, and `numerically_certified` are true,
  and `status_quality = EIGEN_STATUS_CONVERGED`.
- `max_scaled_residual` is finite and no greater than the existing
  `EIGEN_RESIDUAL_TOL`; `max_normalization_error` and
  `max_orthogonality_error` are finite and no greater than the existing
  `EIGEN_NUMERICAL_TOL`.

The result provenance must also agree with its requested selection. `FULL`
requires `requested_il = 1`, `requested_iu = D`, and `requested_count = D`.
`INDEX` requires the same exact requested range/count (even though FEAST
cannot produce this mode). `ENERGY` requires finite ordered inclusive bounds
`[requested_emin, requested_emax]`, `requested_count = D`, every returned
energy in that inclusive window, and complete global coverage
(`global_indices = 1:D`, not merely a contiguous local subset). Partial or
variable FEAST results are therefore not complete complements. Any missing,
contradictory, non-finite, non-converged, warning-quality, or otherwise
partial provenance fails closed. Only a passing result may derive
`complete_complement = true` and `complement_count = D - 2`.

The existing `completeness_certificate` path and legacy keys
(`complete_complement`, `solver_complete`, and `complement_count`) remain as
derived serialization aliases. The compatibility certificate is a
deterministic full-spectrum label derived from the typed result, never caller
input or prose attestation. Add typed provenance/quality fields and
gate-specific diagnostics identifying the failed dimension, storage,
requested/returned range or window, global-index coverage, quality status, or
numerical metric. `gfactor.dat` remains unchanged.

The stable field contract is deliberately split between the authoritative
solver result and the output snapshot. On `eigensolver_result`, the typed
fields are: positive integer `matrix_dimension` (`D`, added by the future
implementation); integer `nev_found`, `returned_count`, `requested_il`,
`requested_iu`, `requested_count`, `returned_il`, and `returned_iu`; enum
`provenance`/`requested_mode` and `status_quality`; real `requested_emin` and
`requested_emax`; real array `eigenvalues(:)`; complex matrix
`eigenvectors(:,:)`; integer array `global_indices(:)`; logical
`converged`, `selection_complete`, and `numerically_certified`; and finite
quality metrics `max_scaled_residual`, `max_normalization_error`, and
`max_orthogonality_error`. Existing `backend_name` and `diagnostic` provide
solver context; no TOML/config field is added. Missing or malformed fields
are a failed provenance gate, not defaults.

The `gfactor_result` snapshot and existing `output/gfactor_certificate.dat`
key/value serializer retain the minimal compatibility surface: `status`
(from `evidence_status`), `context`, `complement_count` (decimal integer),
`complete_complement` and `solver_complete` (`true`/`false`),
`completeness_certificate` (deterministic string), and `diagnostic` (nonempty
gate-specific string on rejection). A passing result alone may emit the
`D-2` complement count and full-spectrum label. On failure the snapshot is
uncertified with `status=expected-rejection`, never claims
`complete_complement=true`, and retains the rejection diagnostic; any
non-passing count is non-authoritative. `output/gfactor.dat` remains its
existing three-number signed-component surface.

Evidence is required for one positive full-result unit case; fail-closed unit
cases for missing/contradictory/non-finite/partial/non-converged provenance;
dense `FULL` and FEAST full-spectrum Gamma-point integrations; partial-wire
expected rejection; and serializer-parser checks that parse the existing
`output/gfactor_certificate.dat` key/value format, verify those alias types and
failure values, and verify the unchanged three-number `gfactor.dat` output.
The accepted contract adds no TOML/config parser evidence because it adds no
input field and does not govern non-g-factor `ENERGY` policy. The certified
Kramers doublet, signed tensor, matrix-format independence, and accepted
`k_z=0` behavior are unchanged.

This resolves the machine-complement fog and makes ticket 02 implementation-
ready. It invalidates no existing ticket: ticket 03 remains blocked by 02,
and the finite-`k_z` and publication fog stays untouched. No glossary or ADR
change is needed. Non-goals are new thresholds or configuration, prose
attestation, non-g-factor ENERGY policy, finite-`k_z` behavior, target
selection, and Hamiltonian/finite-difference changes.
