# 14 — QW Strain Identity, Convergence, and Backend Certificate

Status: resolved

**What to build:** A physically identified strained QW certificate that tracks
CB, HH, and LH/SO edge subspaces across matched runs and numerical controls,
and proves a reduced dense/FEAST representation parity case.

**Blocked by:** 12 — Evidence Ledger and Fail-Closed Publication Gate

- [x] Certify the matched InAs/GaAs compressive QW against its unstrained
      counterpart and the homogeneous Bir–Pikus limit.
- [x] Use the configured valence-manifold boundary and normalized basis
      character to identify CB, HH, and LH/SO targets; never promote sorted
      position alone to a physical identity.
- [x] Reject crossings, unresolved mixed-character clusters, missing Kramers
      partners, incomplete output, and non-finite values.
- [x] Pass the GaAs/GaAs zero-mismatch additive control and the accepted FD
      grid-refinement ladder with stable target identity.
- [x] Pass one reduced strained dense-versus-FEAST/CSR parity fixture,
      including Hermiticity, eigenpair quality, and dispatch evidence.
- [x] Publish the physical and numerical status of each QW row through the
      shared ledger.

## Answer

Hardened `validation/strain/test_strain_qw.py` to normalize and validate
`parts.dat`, enforce the `num_vb` manifold boundary, reject unresolved
LH/SO character and identity drift, and require complete finite Kramers pairs.
The accepted ledger contains matched compressive, zero-mismatch, FD-refinement,
and reduced dense/FEAST rows. Backend parity records the actual parent CTest
quality gate and exact `QW k-sweep (FEAST/CSR):` dispatch marker.

Verification: `OMP_NUM_THREADS=1 python3 validation/strain/test_strain_qw.py` and
`ctest --test-dir build -R '^test_hamiltonian$' --output-on-failure`.
