# Set evidence triggers for performance work

Type: grilling
Status: resolved
Parent: ../map.md
Blocked by: 05, 06, 07

## Question

What measured runtime, memory, or scaling failure would justify each remaining optimization: wire CSR-copy removal, QW FEAST workspace consolidation, dense-to-CSR deduplication, or shared optical scratch? Defer any item without a measured threshold tied to the selected scientific milestone.

## Answer

Choose the preemptive batch: plan A3, A4, and A5 before profiling establishes a
hotspot. Implement them in this order:

1. **A3 — copy-free wire block-table selection.** Replace the allocatable CSR
   block copies in the wire insertion helpers with tag/pointer selection while
   preserving `get_kp_block_table()` and all Hamiltonian formulas. Require
   dense/CSR identity plus the converged wire Schrödinger–Poisson certificate
   (profile, charge neutrality, Poisson residual, refinement, and matched oracle)
   before accepting the change.
2. **A4 — one dense-to-CSR conversion policy.** Consolidate the duplicate
   converters on the existing sparse-matrix seam, proving identical zero rules,
   `rowptr`/`colind`, values, and solver results; retain Landau sweep ownership
   in the application. Require the existing dense/CSR and QW optics DENSE/FEAST
   equivalence gates before accepting the change.
3. **A5 — shared optical scratch and matrix elements.** Compute direction-
   resolved velocity matrix elements once per transition and reuse them across
   absorption, spontaneous emission, gain, and ISBT, without merging their
   occupation or prefactor physics. Require output equivalence and the first
   optics certificate's energy, TE/TM, quadrature, TRK, and backend gates.

A3 is first because it changes the wire assembly used by the selected SP
promotion route; A4 precedes A5 so optical accumulation sits on one settled
sparse-conversion policy. A1/A2 (persistent QW workspace and CSR-native QW
FEAST optics) are already landed prerequisites, not new batch work. Profiling
is post-change evidence and tuning input, not permission to begin this batch.
