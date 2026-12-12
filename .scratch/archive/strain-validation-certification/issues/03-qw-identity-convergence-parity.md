Type: task
Status: resolved
Parent: ../map.md
Blocked by: 01

## Question

What evidence certifies strained QW subbands beyond a single CB1 shift?

Use matched strained/unstrained QW fixtures to track CB-leading and VB-leading
edge subspaces by physical character. Cover the InAs/GaAs compressive fixture,
an appropriate tensile or zero-mismatch control, HH/LH ordering, CB/VB shifts,
grid and FD-order convergence, and the relation between the confined result
and the homogeneous Bir–Pikus limit. Add a reduced dense/FEAST parity row if
the sparse QW route is in scope for this certificate.

The answer must reject positional tracking when a subband crossing, unresolved
cluster, or mixed-character ambiguity makes the requested edge non-unique.
It must distinguish a numerically stable subband from one that is physically
validated against an independent reference.

## Answer

The QW certificate uses two separate selectors. The configured `num_vb = 12`
defines the valence/conduction manifold boundary and therefore locates the
VB-leading and CB-leading doublets. Normalized `parts.dat` basis weights then
certify their physical identity and track the LH/SO-mixed valence target; a
sorted position alone is never promoted to an HH, LH, or CB claim. An
ambiguous cluster or identity change fails the certificate.

The evidence implementation is in
`validation/strain/test_strain_qw.py` and the ledger is
`validation/strain/results/strain_qw.json`. It records:

- the matched InAs/GaAs compressive QW: CB1 shift 284.1368 meV versus the
  310.1595 meV homogeneous Bir–Pikus limit (8.39%), HH-edge shift 64.2420 meV
  versus 64.5139 meV, stable HH / CB / LH-SO identities, HH-above-LH-SO order,
  and exact Kramers pairing;
- FD grid refinement at 101, 201, and 401 points, with stable identities and
  a 1.007 meV final CB1 change;
- a GaAs/GaAs zero-mismatch control with zero measured strain shift; and
- one reduced InAs/GaAs strained dense-vs-FEAST QW fixture at `fd_step = 41`,
  with 0 eV maximum difference and the FEAST/CSR dispatch gate observed.

The reduced backend fixture is sufficient for this ticket; every strain row
does not need a second backend run. Shared dense/CSR Hermiticity, additive
insertion, and missing-result hard gates remain owned by ticket 05. The
existing positional-only rung-6 checks are retained as operational smoke
tests, not as physical state-identity evidence.

Verification: `python3 validation/strain/test_strain_qw.py` passed 4/4 rows;
`python3 -m py_compile validation/strain/test_strain_qw.py` passed.
