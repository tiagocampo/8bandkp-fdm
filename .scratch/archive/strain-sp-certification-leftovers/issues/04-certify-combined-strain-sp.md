# Certify the selected combined strain+SP fixture

Type: task
Status: resolved
Parent: ../map.md
Blocked by: 01, 03

## Question

Can the selected combined strain+SP fixture satisfy its accepted contract and
be published as a physically supported combined route?

Implement only the missing fixture/verifier/publication work, run the complete
combined case and controls, commit the machine-readable certificate payload,
update the existing evidence ledger and downstream handoff, and run the
focused publication tests. Preserve expected-rejection with measured evidence
if the combined route fails any contract gate; do not infer acceptance from
the separate QW strain and QW SP rows.

## Answer

Resolved by the final combined-certification ticket. The existing verifier now
runs the ticket-04 controls under the fixed 60-second ceiling and publishes the
canonical `docs/lecture/evidence/combined-strain-sp-candidate.json` payload.
The combined route remains `expected_rejection`: the reduced `num_kpar=21/41/81`
and alternate-mixing controls time out with return code `-1` and missing
artifacts, fixed-Fermi repeatability has no converged primary Fermi source, and
the zero-doping diagnostic records a relative Poisson residual of `1.0` without
requiring a zero-potential gate. The ledger and downstream handoff are
synchronized to this measured rejection.
