Type: grilling
Status: resolved
Parent: ../map.md

## Question

What is the canonical observable contract at the shared velocity seam?

The current code has bulk/QW k-derivative paths and a wire commutator-on-CSR
path, while the lecture material calls their outputs “velocity matrix
elements.” Decide whether the deep module exposes the raw operator
`M_alpha = hbar v_alpha` in eV-Angstrom, physical `v_alpha`, or both; where the
`hbar^2/(2m0)` normalization belongs in the g-factor route; and where physical
velocity conversion belongs in later optics. Define the equivalence and
diagnostic gates for k-derivative versus commutator adapters wherever both are
available, without changing the Hamiltonian or Zeeman SSOTs.

The answer should name the module interface, its two or more concrete adapters,
unit ownership, Hermiticity/commutator checks, and the failure behavior for a
missing or mismatched operator. It must also state the terminology the lecture
chapters should use so they do not confuse `M_alpha`, momentum, and physical
velocity.

## Answer

The shared seam owns one canonical operator: `M_alpha = hbar * v_alpha =
dH/dk_alpha`, with units eV Angstrom. It does not expose a silently converted
physical-velocity matrix. A later consumer may call an explicitly named
conversion `v_alpha = M_alpha / hbar` when it genuinely needs units of
Angstrom/s or SI velocity.

The implementation handoff should introduce a deep `velocity_observables`
module with a `velocity_operator` result carrying the axis, source adapter,
units, matrix representation, and validation diagnostics. Matrix format
(dense or CSR) remains independent of the adapter and of the eigensolver
backend.

The supported adapters are:

- bulk: `ZB8bandBulk(g='g')` for x, y, and z k-derivatives;
- QW: `ZB8bandQW(g='g')` for the free x/y directions and
  `build_velocity_matrices_1d` for the confined z commutator;
- wire: `build_velocity_matrices_2d` for confined x/y commutators and
  `ZB8bandGeneralized(g='g3')` for free propagation in z.

All adapters produce the same `M_alpha` contract. Where two constructions
represent the same direction, the certification gate compares their matrix
dimensions, finite values, Hermiticity, and normalized matrix difference.
The commutator construction is explicitly
`M_alpha(i,j) = -i (r_alpha(i)-r_alpha(j)) H(i,j)`; since H and r are
Hermitian, the resulting M must be Hermitian up to the configured numerical
tolerance. The gate also checks the band-major spatial index mapping and the
expected zero operator for unavailable coordinates.

The g-factor route owns the `hbar^2/(2m0)` normalization when converting
matrix elements of M into the existing oscillator-strength/Löwdin expression.
The shared operator builder does not apply that factor. Later optical code
owns its explicit physical prefactor and any conversion to physical velocity;
it must not receive a pre-divided matrix while also dividing by `hbar^2`.

Missing, dimensionally inconsistent, non-Hermitian, non-finite, or adapter-
mismatched operators are hard failures. Diagnostics must identify geometry,
axis, adapter, matrix format, units, and the measured mismatch. No warning
fallback, zero replacement, or positional substitution is permitted.

Lecture terminology is consequently fixed as follows: call the shared object
the “raw k-derivative matrix” or `M_alpha = hbar v_alpha` in eV Angstrom;
reserve “physical velocity” for `v_alpha = M_alpha/hbar`; and use “momentum
matrix” only when the explicit `m0 v_alpha` rescaling is intended. Bare
“velocity matrix” is not sufficient in a teaching claim.
