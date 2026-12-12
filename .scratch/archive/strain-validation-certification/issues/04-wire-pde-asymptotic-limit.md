Type: task
Status: resolved
Parent: ../map.md
Blocked by: 01

## Question

What is sufficient quantitative evidence for strain in a 2D-confined wire?

Audit the InAs/GaAs wide-core route as an asymptotic test of the wire
Navier–Cauchy strain field and Bir–Pikus band-edge response. Establish which
interior tensor statistics, PDE residuals, band-edge shifts, HH/LH splitting,
and gap shifts should approach the biaxial analytical limit. Add grid/domain
refinement and a finite-core profile row so the asymptotic fixture is not
mistaken for a universal finite-wire reference.

Replace qualitative sign-only or broad 60%/15% checks only where the
wide-core/resolution evidence justifies a tighter tolerance. Preserve
physically unresolved labels for finite-core effects that lack an external
reference.

## Answer

The current wire route cannot be promoted to physical certification against
the homogeneous [001] biaxial Bir–Pikus limit. The sufficient evidence contract
is narrower:

- Every run must pass the existing exact-count eigensolver contract, emit
  finite `strain.dat`, and retain complete wavefunction/band-character
  metadata. A missing or ambiguous physical subspace is an
  expected-rejection, not a best-effort comparison.
- Wire band edges must be selected from `parts.dat` subspace character and
  Kramers partners. Energy sign and sorted position are not valid VB/CB
  identities for a heterostructure wire.
- A wire physics certificate needs an independent elasticity reference with
  the same geometry, material interfaces, axial-mismatch prescription, and
  free-boundary conditions. Grid/domain ladders and finite-core profiles are
  numerical/benchmark evidence until that reference exists.
- If PDE residuals are claimed, the displacement solution (or an equivalent
  residual artifact) must be exported. The current `strain.dat` tensor output
  cannot establish a Navier–Cauchy residual by itself.
- Tolerances must be observable- and fixture-specific, derived from the
  independent reference and discretization uncertainty. The existing 60% and
  15% gates are diagnostic only; no universal wire percentage is accepted.

The existing tests demonstrate why the distinction is hard-gated. The profile
fixture uses a broad `[-1.5, 2.0]` eV ENERGY window and now returns 197 states
instead of the requested 12, so it is correctly rejected by the exact-count
contract. The quantitative fixture's `[-0.425, 0.35]` eV window returns 12
states, but its `parts.dat` rows are CB-dominated; the verifier then labels
states by energy sign and can mistake CB states below zero for valence states.
That is false-positive evidence, not a certificate.

The measured 200 Å wide-core run also does not establish the assumed biaxial
limit: at the core center it gives approximately
`(eps_xx, eps_yy, eps_zz)=(-0.06686, +0.02421, +0.03364)`, whereas the
homogeneous biaxial reference requires `eps_yy=eps_xx` and a different
`eps_zz`. The current free-boundary wire PDE therefore needs a matching
independent reference before any tighter energy-shift tolerance can be
justified.

Decision: retain wire strain rows as `benchmark-only` or
`expected-rejection`; do not change the PDE, Bir–Pikus formulas, or material
parameters in this ticket. A narrowly scoped research ticket now blocks the
final evidence handoff until a boundary-condition-matched reference is found
or the wire physical-publicability claim is explicitly withdrawn.
