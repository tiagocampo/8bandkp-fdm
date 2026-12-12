Type: research
Status: resolved
Parent: map.md

## Question

Trace `src/apps/main.f90` through `simulation_setup` and every diagonalization
call. For bulk, quantum well, and wire, identify the exact branch conditions,
matrix format held by the caller, solver object/backend selected, eigenvalue
window passed, returned eigenstate/eigenvalue count, and output assumptions.
Report any path where confinement, format, backend, or requested band window is
silently conflated or handled inconsistently.

## Answer

Evidence report: [Entrypoint diagonalization dispatch](../research/01-entrypoint-dispatch.md).

The top-level dispatch is geometry-safe: the wire branch exits before the
bulk/QW branch, so the later `conf_direction == 'n'` and `'z'` tests cannot
mistake a wire for a QW (`src/apps/main.f90:126-141,364-390`). The default
caller-held formats and solver contracts are:

- Bulk: dense 8x8 `ZB8bandBulk`, `solve_dense`, AUTO -> DENSE+FULL, `[il,iu]`
  = `[1,8]`, and eight output states (`src/apps/main.f90:662-689,808-826`;
  `src/core/defs.f90:1120-1198`).
- QW: global interval `il = 4*npoints-num_vb+1`,
  `iu = 4*npoints+num_cb`, target count `num_vb+num_cb`
  (`src/apps/main.f90:662-689`). The DENSE method branch holds dense
  `ZB8bandQW` output and calls `solve_dense`; the FEAST method branch holds
  CSR `ZB8bandQW_csr` output and calls `solve_sparse`
  (`src/apps/main.f90:829-919`). FEAST checks convergence and minimum count,
  then calls `reconcile_band_slice`; dense copies the first returned columns.
- Wire: setup always holds CSR from `ZB8bandGeneralized`, derives
  `nev=num_cb+num_vb`, and calls `solve_sparse` for every `kz`
  (`src/core/simulation_setup.f90:294-347`; `src/apps/main.f90:264-361`).
  AUTO resolves to FEAST+ENERGY; explicit DENSE+ENERGY is adapted from CSR to
  LAPACK by the solver (`src/math/eigensolver.f90:820-844`). ENERGY returns
  all states in the window, so output width is the maximum found count, not
  necessarily `nev` (`src/apps/main.f90:229-232,294-369`).

The concrete defects are at consumers, not the polymorphic solver interface.
QW dense extraction is mode-blind: explicit DENSE+FULL or DENSE+ENERGY copies
columns 1..M instead of reconciling the requested global slice, and short
results leave zero-filled columns still written as requested states
(`src/apps/main.f90:873-927`). Bulk permits explicit DENSE+ENERGY to return
fewer than eight states while emitting an eight-column output
(`src/apps/main.f90:808-826`). Wire checks under-delivery only inside the
non-converged branch; a converged empty/short ENERGY result is accepted, while
one global maximum-width eigenvalue file hides per-k missing states
(`src/apps/main.f90:279-306,328-369`; `src/io/outputFunctions.f90:140-182`).

The auto FEAST window is also inconsistent across geometries. QW and Landau
use a two-endpoint sweep envelope, but wire derives one window from `kz=0`
and reuses it over the sweep (`src/apps/main.f90:771-806`;
`src/core/simulation_setup.f90:326-347`). Finally, main chooses QW matrix
format from the configured method even though the solver object supports both
format/backend adapters; a compile-time FEAST fallback can make raw method
and actual backend disagree (`src/apps/main.f90:829-851`;
`src/math/eigensolver.f90:1018-1028`).

Fresh verification: the focused resolver/default/window/sweep suite passed
6/6: `test_eigensolver`, `test_solver_derivation`,
`verification_solver_defaults`, `verification_qw_window_envelope`,
`verification_qw_bandstructure_dense_feast`, and
`verification_landau_dense_feast`.
