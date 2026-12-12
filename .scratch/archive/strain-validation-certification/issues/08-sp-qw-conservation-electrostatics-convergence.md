Type: task
Status: resolved
Parent: ../map.md
Blocked by: 07

## Question

Can the QW SP baseline satisfy conservation, electrostatic, and numerical
convergence gates at once?

Certify charge neutrality against the integrated doping profile, the Poisson
residual and boundary/gauge behavior, the flat-band/no-doping control, the
Fermi-level and subband response, and reproducibility across grid spacing,
k∥ sampling, and mixing/DIIS settings. Use a matched flat-band run for
subband shifts and identify which observables should converge monotonically
and which require an uncertainty estimate instead.

Non-convergence, inconsistent charge, missing profiles, or an unresolved
Fermi-level policy must fail explicitly. Broad sanity factors may remain
diagnostic but cannot be the primary acceptance gate.

## Answer

Yes. The GaAs/AlAs QW SP baseline satisfies the conservation,
electrostatic, occupation, and reproducibility gates without a production-code
change.

- The three required spatial grids passed with 41 k_parallel points:
  `fd_step=51` (`dPhi=5.87e-9`, neutrality `5.75e-9`, Poisson residual
  `3.45e-6`), `81` (`3.64e-9`, `1.92e-8`, `4.12e-6`), and `101`
  (`7.12e-9`, `2.09e-9`, `1.26e-6`). All produced finite 12-state spectra,
  raw `sc_phi.dat`, and `sc_charge.dat` with DD boundaries.
- The flat-band CB1 is `0.785537 eV`; the zero-doping SC control reproduced
  it exactly and produced zero potential with Poisson residual `1.20e-15`.
- Fixed-Fermi mode at `0.75 eV` reproduced exactly across two independent
  runs: 28 iterations, zero Fermi/CB1/potential/charge deltas, and Poisson
  residual `2.89e-6`.
- k_parallel refinement at `21/41/81` points passed every per-case gate.
  The Fermi range was `0.845562` to `0.844487 eV`, CB1 ranged by `4e-6 eV`,
  and charge-integral variation was recorded as diagnostic uncertainty.
  The alternate mixing case also passed; monotonicity is diagnostic only.

The machine-readable ledger is generated at
`tests/integration/convergence_results/sc_convergence.json` by
`tests/integration/test_sc_convergence.py`. The ledger is intentionally
ignored by Git like the other convergence artifacts; the verifier remains the
reproducible source. Broad factor-of-5/factor-of-10 analytical sanity bounds
were not used as acceptance gates.
