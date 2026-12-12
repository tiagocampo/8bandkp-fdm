# 08: Land A5 shared optical transition work

**What to build:** A shared internal optical transition-work seam that reuses per-k scratch and direction-resolved raw matrix-element work across enabled observables while preserving each observable’s pair selection, population physics, prefactors, accumulation, and output meaning.

**Blocked by:** 02: Ship the finite-kx optical certificate; 07: Consolidate A4 dense-to-CSR conversion

**Status:** resolved-with-limitation (matrix-selection raw log not retained; rerun waived, 2026-09-05)

- [x] Use one internal transition-work kernel with reusable dimensioned complex scratch per active k-point or thread context, consuming certified eigensystems, current-k direction-resolved operators, and each observable’s pair indices.
- [x] Compute direction-resolved raw matrix-element magnitudes once per applicable transition and allow interband work to feed absorption, spontaneous emission, and gain without sharing their observable-specific physics.
- [x] Keep ISBT’s conduction-to-conduction pair selection and observable loop distinct; it may call the common kernel but must not reuse interband values.
- [x] Keep occupations and Fermi levels, gain quasi-Fermi levels, lineshapes, energy accumulation, spin and k weights, prefactors, accumulators, writers, and worker ownership observable-specific; share no global scratch.
- [x] Compare every enabled optical output before and after A5 and rerun the full optical certificate, including energy, TE/TM, ordinary-dkx I_TE, TRK support, oracle, and DENSE/FEAST gates.
- [x] Record post-change assembly and optical timing under matched conditions as diagnostic evidence only, with no universal speedup claim and no new physical scope.

## Answer

Implemented in commits 6b23b822e90cfe54506325188a0afd82a32db907 and
9ab756c1fcc4b66236a957ac7a2fb78f5c760241: optics_engine owns private,
dimensioned per-context complex scratch and separate
interband/ISBT raw-magnitude caches. Absorption, spontaneous emission, gain,
and ISBT retain distinct pair selection, occupations/quasi-Fermi levels,
lineshapes, spin/k weights, prefactors, accumulators, writers, and worker
ownership. Canonicalized certificate vectors are re-certified against the
current dense/CSR Hamiltonian before use.

Closure evidence is recorded in
[a5-evidence-2026-09-05.md](../a5-evidence-2026-09-05.md). The exact bounded
fixture/config, before/after output snapshots, SHA-256 manifest,
source/executable provenance, host/build/thread settings, timing/RSS, and
numeric comparison are checked in there. All 14 enabled nonempty optical
artifacts are byte- and numerically identical before/after.

The current verbose verification_qw_optical_certificate passed 1/1 in
775.52 s. Exact gate values include max transition-energy error
5.2355679791560306e-09 eV, aggregate TE error 2.436539779625435e-08,
I_TE(51)=1.1034452075587793, I_TE(101)=1.102231272890538, TRK residual
1.3210881580282705e-13, DENSE/FEAST transition-table error
8.96710331547183e-08, and zero enabled-spectrum error. The fresh
matrix-selection regression passed in 53.02 s, and all 8 focused registered
tests passed.

The pre-existing certificate issue was unresolved numerical-manifold
canonicalization: machine-epsilon clustering left backend-dependent bases for
near-degenerate states. Commit d78fdad01b0e716a1ccbde4724ed0981a23c7705 adds
the certificate-local clustering path; 9ab756c1 re-certifies every resulting
representative with the unchanged 1e-10 eigensolver gates. This is confined to
certificate canonicalization and does not change A5 observable physics.

The supported claim is bounded to the exact fixture and recorded host/build:
the shared transition-work seam preserves enabled optical outputs and all
certificate gates. No universal speedup or broader physical scope is claimed.
The 24-file raw certificate bundle and hashes are retained. Per the user's
request not to wait for more long simulations, the already-passing
matrix-selection run was not repeated solely to preserve a separate raw log;
that evidence limitation is recorded in the linked closure document.
