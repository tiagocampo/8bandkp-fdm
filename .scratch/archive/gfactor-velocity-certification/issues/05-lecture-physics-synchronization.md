Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 01, 02, 03, 04

## Question

Which lecture claims, examples, figures, and code anchors must be changed once
the velocity, state-identity, Löwdin, and certification decisions are closed?

Make Chapter 05 (`docs/lecture/05-gfactor.md`) the primary teaching surface and
audit the shared claims in Chapters 00, 02, and 06, plus any cross-references
found by the repository-wide search. The update must correct the raw-matrix
versus velocity units, zero-field Kramers language, supported wire perturbation
modes (`g`/`g3`), Roth-versus-full-8-band scope, non-universal confinement
trends, target-state selection, degeneracy handling, and validation labels. It
must not promote deferred optical-spectrum claims or stale implementation
anchors as certified physics.

Decide whether each affected figure/output anchor is regenerated, relabeled as
illustrative, or removed, and require every quantitative teaching claim to
point to a reproducible certified test or reference. The final answer should
name the files and sections to edit and the exact terminology that becomes
canonical for students.

## Answer

The lecture handoff adopts the following policy.

### Evidence boundary

The g-factor effort remains downstream of the closed diagonalization handoff.
Every quantitative teaching claim must distinguish a **certified eigenpair**
from **uncertified band-structure output**. A certified result is tied to a
passing diagonalization case and then to the relevant g-factor/operator gates;
an old table, plot, or plausible solver output is illustrative only until its
provenance is established.

If an upstream diagonalization gate fails, g-factor certification and dependent
lecture claims hard-stop. No positional selection, zero fill, warning-and-skip,
or plot-based rescue is allowed. A residual, normalization, orthogonality,
cardinality, window, or backend-parity failure creates or reopens a separate
diagonalization remediation effort. A numerically certified spectrum that
disagrees with a physical band benchmark is routed to Hamiltonian/material/
geometry validation; an operator, state-identity, or Löwdin failure remains in
the g-factor effort.

### Canonical student terminology

The shared observable is the raw k-derivative matrix

`M_alpha = hbar v_alpha = dH/dk_alpha`

with units eV Angstrom. “Physical velocity” is reserved for the explicit
conversion `v_alpha = M_alpha / hbar`. “Momentum matrix” is used only when the
explicit `m0 v_alpha` rescaling is intended. Bare “velocity matrix” is not used
for an eV-Angstrom object.

The zero-field target is a two-dimensional Kramers doublet, not a stable
spin-up/spin-down pair. `which_band` selects CB-leading or VB-leading
doublets, and `band_idx` is a physical doublet ordinal, never an eigenvector
position or a largest-gap fallback. Wire documentation names only `g` and
`g3`; it does not teach `g1` or `g2`. Roth is presented as a bulk analytical
reference limit, not as an exact statement about every full 8-band route.

### Evidence and figures

Chapter 05 may make quantitative claims only from the accepted certification
matrix: bulk CB Roth rows, valid strained-VB evidence, certified QW CB/VB rows,
and complete-spectrum wire parity/benchmark rows. It includes one compact
expected-rejection example for unresolved identity/degeneracy or incomplete
spectra. Current plots are regenerated only when a certified test/config
provenance exists; otherwise they are labelled illustrative, and stale or
missing anchors are removed or rewritten. A derived Zeeman fan may remain only
when explicitly derived from a certified `g_z`, not presented as a finite-field
spectrum.

Optical-spectrum figures remain outside this map's certification scope. Chapter
06 is still updated for the shared operator's units, adapter terminology, and
normalization ownership, but its absorption, gain, spontaneous-emission, and
ISBT numbers are not promoted to certified evidence here.

### Files and anchors

Chapter 05 is the primary surface, especially its Lowdin formula, target-state
selection, bulk-vs-confined comparison, wire route, figures, and validation
sections. Direct dependent claims are synchronized in Chapters 00, 02, 03, 06,
08, and 11. The broader raw-bandstructure lecture rewrite is a separate child
ticket. Lecture references use stable executable/configuration paths and
evidence labels—CTest for invariants, rejection cases, and backend parity;
verification for Roth and standard-star rows; convergence evidence for grid
stability. Internal routine names and line-specific anchors are not treated as
certification evidence, and `scripts/lecture_05_gfactor.py` remains a
pedagogical runner rather than proof by itself.

## Comments

- Accepted by the user: use the recommended lecture terminology, evidence
  boundary, figure policy, stable-anchor policy, and upstream hard-stop policy.
