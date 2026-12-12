# Strain/SP downstream handoff

The machine-readable [strain/SP matrix](strain-validation.json) is the
publication authority. This handoff lists only rows that are accepted for
lecture claims; a plot, iteration count, or executable success cannot promote
another row.

| row | accepted claim | evidence tier | reference/artifact |
|---|---|---|---|
| `STRAIN-BULK-INAS-GAAS` | Matched InAs/GaAs compressive bulk shifts with Kramers, sign/order, analytical Bir–Pikus, and kdotpy gates | `physically_validated` | `validation/strain/results/strain_bandedge.json` |
| `STRAIN-BULK-GAAS-INP` | Matched GaAs/InP tensile bulk shifts with the independent opposite-sign gates | `physically_validated` | `validation/strain/results/strain_bandedge.json` |
| `STRAIN-QW-INAS-GAAS` | Matched compressive QW HH/CB/LH-SO identity, convergence, zero/additive control, and reduced backend parity | `physically_validated` | `validation/strain/results/strain_qw.json` |
| `STRAIN-WIRE-DE-CARO-PERIODIC` | De Caro–Tapfer periodic finite-width strip with independent tensor, stress/traction, convergence, Bir–Pikus, eigenpair, and character evidence | `physically_validated` | `docs/lecture/evidence/de-caro-periodic-eigenstrain.json` |
| `SP-QW-CHARGE-NEUTRAL` | Bounded GaAs/AlAs QW SP fixed point with converged profiles, charge balance, exact DD boundaries, Poisson residual, and stable CB1 identity | `physically_validated` | `docs/lecture/evidence/sc-convergence.json` |

The matched strain-only QW row is the first possible optical candidate, not an
optical certificate. A downstream physical claim requires the final profile,
Fermi policy, physical state identity, complete finite normalized eigenpairs
with quality evidence, and route-appropriate velocity operators rebuilt from
that final profile at every downstream k-point.

The bounded QW SP fixed point is accepted from its complete machine-readable
payload. Its fixed-Fermi and k-parallel rows remain numerical controls, not
independent physical claims (`benchmark_only`). Any optical use still requires velocity
operators rebuilt from the accepted final profile; this handoff does not infer
that downstream result from the SP certificate.

The canonical combined strain+SP route remains `expected_rejection`: its
nominal and reduced combined SP controls do not provide complete converged
evidence under the fixed 60-second control bound. See the [combined final
verdict](combined-strain-sp-candidate.json) for the raw control cases and
actionable failures. The finite InAs/GaAs core-shell route remains
`expected_rejection`: it has no
boundary-matched physical reference and does not inherit the separate,
physically validated De Caro–Tapfer periodic-strip certificate.
The combined candidate records `provenance.strain_solver = pardiso`; this
solver provenance is synchronized metadata and does not change its
`expected_rejection` status or `promotion_ready = false` verdict.
Bulk SP remains excluded. This handoff does not certify
absorption, gain, spontaneous emission, ISBT, or spin-resolved accumulation.
