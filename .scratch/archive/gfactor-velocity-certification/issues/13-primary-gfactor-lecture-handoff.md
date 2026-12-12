# 13 — Primary G-Factor Lecture Handoff

Status: resolved
Claimed: 2026-08-19 (Codex session)
Resolved: 2026-08-19
Blocked by: 12

**What to build:** The lecture material teaches and demonstrates only the
accepted velocity, target, Löwdin, and evidence contracts, with Chapter 05 as
the primary g-factor surface and direct dependent claims synchronized.

- [x] Chapter 05 uses canonical raw-operator units, explicit physical-velocity conversion, pair-level Kramers language, strict target identity, and complete-complement Löwdin terminology.
- [x] The chapter distinguishes Roth's bulk analytical reference from the full 8-band result and removes universal confinement-trend claims.
- [x] Wire material names only the supported `g`/`g3` modes and preserves the QW-versus-wire confinement-direction distinction.
- [x] Quantitative figures, tables, and examples are regenerated from certified evidence or labelled illustrative with the reason and provenance.
- [x] Shared operator and g-factor claims in dependent quickstart, wavefunction, optics, strain, wire, and convergence chapters agree with the certified matrix.
- [x] Lecture scripts and validation sections hard-stop when upstream diagonalization or g-factor certification fails; no plot-based rescue remains.

## Answer

Implemented the primary g-factor lecture handoff and its dependent claims.

- Chapter 05 now teaches the raw operator contract M_alpha = hbar v_alpha = dH/dk_alpha in eV Angstrom, explicit physical velocity conversion, pair-level Kramers targets, physical which_band / band_idx identity, complete-complement Löwdin partitioning, and hard rejection of incomplete or singular evidence.
- Roth is labelled as an analytical bulk reference rather than a universal full 8-band or confined result. Universal confinement trends and unproven historical plots are removed or labelled benchmark-only.
- Wire documentation names only g and g3, distinguishes the free-z wire direction from QW confinement, and keeps optical operators as a separate downstream consumer.
- Chapters 00, 02, 03, 04, 06, 08, and 11 are synchronized with the same operator, target, evidence-tier, and hard-stop language.
- scripts/lecture_05_gfactor.py consumes the machine-readable certificate, rejects uncertified fixtures before plotting, uses stable certified QW/wire configs, and regenerates the three Lecture 05 figures. The new lecture_05_certification_gate CTest covers both expected-rejection and certified metadata.

Evidence:

- MPLCONFIGDIR=/tmp/mpl-lecture05-final MPLBACKEND=Agg python3 scripts/lecture_05_gfactor.py passed all 7 sections and regenerated all 3 figures.
- python3 tests/integration/test_lecture_05_certification_gate.py passed.
- Focused CTest passed the Lecture 05 gate, bulk certification, wire certification, and QW DENSE/FEAST parity tests.
- The full suite passed through the g-factor/velocity certification tests. It also recorded 11 unrelated pre-existing optical/topology/BdG failures before the long cross-geometry matrix became nonresponsive; those areas are explicitly outside this ticket's scope.
