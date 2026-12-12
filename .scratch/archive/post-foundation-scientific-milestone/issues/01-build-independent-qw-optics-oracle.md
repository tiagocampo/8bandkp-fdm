# 01: Build the independent QW optics oracle

**What to build:** A standalone NumPy dense 8-band quantum-well optics oracle that independently reproduces the canonical finite-kx transition calculation, emits the agreed transition data and provenance, and can serve as external evidence for the optical certificate.

**Blocked by:** None (can start immediately)

**Status:** resolved

- [x] Assemble the identical symmetric, unstrained, zero-field, non-self-consistent Vurgaftman AlGaAs/GaAs structure: 200 Å barrier, 100 Å GaAs well, 200 Å barrier, fourth-order finite differences on the 201-point z grid from −200 to 200 Å, interfaces at ±50 Å, and zero wavefunction boundaries.
- [x] Evaluate the same 101 equally spaced finite-kx samples from 0 through 0.1 Å^-1 and the 51-point quadrature-control sampling.
- [x] Independently assemble the dense 8-band Hamiltonian, use analytic k derivatives for Mx and My, use the discrete position-commutator raw-M route for Mz, apply the same per-k energy ordinals, and evaluate all four transitions between two selected conduction and two selected valence states.
- [x] Emit exactly six columns per row: kx in Å^-1, one-based selected valence state, one-based selected conduction state, ΔE in eV, dimensionless f_TE, and dimensionless f_TM; emit four rows per sampled kx with finite values and deterministic ordering.
- [x] Apply the exact raw-M formulas f_TE = (|M_x|² + |M_y|²) divided by (hbar2O2m0 times ΔE) and f_TM = |M_z|² divided by (hbar2O2m0 times ΔE), with positive ΔE and dimensionless oscillator strengths.
- [x] Emit provenance containing exactly the oracle version, parameter-source hash, configuration hash, grid, boundaries, and formula records, and fail closed for missing, malformed, non-finite, or mismatched output.
- [x] Demonstrate that the oracle has no production Fortran module, executable, library, or output dependency and is not a same-code mode comparison.
