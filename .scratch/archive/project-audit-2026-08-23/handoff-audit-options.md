# Session Handoff: Audit Implementation & Next Priorities

> **Historical session handoff:** This file records the 2026-08-23 session
> state and is retained for provenance only. Its Option 3/U13 completion claim
> is superseded by the active strict-invariant tracker. Current status lives in
> `docs/plans/BACKLOG.md`, `docs/plans/REVIEW.md`, and the focused trackers.

**Date:** 2026-08-23
**Active Branch:** `feat/bdg-u13-bloch-pfaffian`
**Working Directory:** `/data/8bandkp-fdm`

---

## 1. Summary of Completed Work (This Session)

1. **Comprehensive Physics & Performance Audit:**
   - Reconciled all active and archived `.scratch/` trackers, `docs/plans/`, `docs/superpowers/`, and historical dossiers.
   - Generated the session audit report in [`physics-and-performance-audit-session.md`](physics-and-performance-audit-session.md) with 4 evidence tiers, Mermaid diagrams, candidate cards P0/P1/A1–A5, and a prioritized roadmap. The durable synthesis is retained separately at `docs/project-physics-performance-audit-2026-08-23.md`.

2. **Option 1 Implementation (Wire Strain Physical Axis & Tensor Recovery):**
   - **`src/physics/strain_types.f90`:** Extended `strain_result` to full 6-component symmetric tensor ($\varepsilon_{xx}, \varepsilon_{yy}, \varepsilon_{zz}, \varepsilon_{xy}, \varepsilon_{xz}, \varepsilon_{yz}$) with safe deallocation.
   - **`src/physics/strain_solver.f90`:** Updated `compute_strain` allocation and `compute_bir_pikus_blocks` to read all 6 components directly into `compute_bp_scalar`.
   - **`src/physics/strain_pde.f90`:** Re-aligned Navier–Cauchy PDE to physical $(x,y,z)$ coordinates:
     - Cross-section is physical $x\text{--}y$ plane, axial propagation is $z$.
     - In-plane displacements $\mathbf{u} = (u_x, u_y)$ driven by $\varepsilon_{zz}^{\text{fixed}}(x,y) = \frac{a_{0,\text{ref}} - a_0(x,y)}{a_0(x,y)}$.
     - Recovered strain: $\varepsilon_{xx} = \partial_x u_x$, $\varepsilon_{yy} = \partial_y u_y$, $\varepsilon_{zz} = \varepsilon_{zz}^{\text{fixed}}$, $\varepsilon_{xy} = \frac{1}{2}(\partial_y u_x + \partial_x u_y)$, $\varepsilon_{xz} = 0$, $\varepsilon_{yz} = 0$.
   - **Tests Added/Updated in `tests/unit/test_strain_solver.pf`:**
     - `test_strain_result_six_components_allocation_and_free`
     - `test_compute_strain_wire_tensor_assignment`
     - `test_wire_heterostructure_bir_pikus_shifts`
   - **Documentation Synchronized:**
     - [`docs/superpowers/plans/archive/2026-08-23-wire-strain-physics-repair.md`](../../../docs/superpowers/plans/archive/2026-08-23-wire-strain-physics-repair.md) (implementation tasks complete; periodic-strip certification closed; finite core-shell remains expected-rejection)
     - [`docs/lecture/04-strain.md`](../../../docs/lecture/04-strain.md) (Section 5.2, Section 6, Code Reference & Summary rewritten to $x\text{--}y$ cross-section / $z$ axial)
     - [`docs/project-physics-performance-audit-2026-08-23.md`](../../../docs/project-physics-performance-audit-2026-08-23.md)
     - [`docs/plans/BACKLOG.md`](../../../docs/plans/BACKLOG.md)
     - [`.scratch/archive/strain-sp-certification-leftovers/remaining-work.md`](../../../.scratch/archive/strain-sp-certification-leftovers/remaining-work.md)

3. **Option 2 Implementation (Persistent QW CSR & Native FEAST Optics — Candidates A1 & A2):**
   - **`src/physics/hamiltonian_qw.f90`:**
     - Added `init_qw_workspace_sentinel` capturing the non-$\Gamma$ sentinel structure at $k=(1,0)\,\text{Å}^{-1}$.
     - Fast path uses `update_kp_derived_csr_values` ($O(\text{NNZ})$ in-place values update) instead of allocating `build_kp_derived_csr_blocks`.
     - Value-only scatter via `csr_set_values_from_coo` when persistent `HT_csr` is reused across $k$-points.
   - **`src/apps/main.f90`:**
     - Retains persistent `HT_csr_loc` across the QW FEAST $k$-sweep loop, eliminating reallocation and sort churn per $k$-point.
   - **`src/apps/main_optics.f90`:**
     - QW FEAST optics routes directly through `ZB8bandQW_csr` workspace and `solver%solve_sparse` / `select_certified_sparse_eigenpairs`, bypassing dense matrix construction and dense-to-CSR conversion in the optical integration loop.
   - **Tests Added/Verified:**
     - `test_hamiltonian.pf` (`test_qw_csr_persistent_structure_reuse`): verified multi-$k$ persistent structure reuse and exact $10^{-12}$ operator equivalence.
     - `verification_qw_optics_dense_feast`: verified exact optical spectra match and diagnostic gate (runtimes dropped from 11.51 s to 7.28 s — 37% speedup).
     - Full regression suite (177/177 CTest targets passing 100%).

---

4. **Option 3 Implementation (Topological Invariant: Strict BZ Sampling & S1/S2 Pfaffian Agreement — Candidate P0):**
   - **`src/math/pfaffian.f90`:**
     - Updated `polar_decomposition_sign` and `kitaev_majorana_number` to extract the active odd-parity conduction sector (Band 7 at rows $6N+1 \dots 7N$ for $N$-site wires) while maintaining single-site test compatibility.
     - Fixed 1D Kitaev Majorana number evaluation to sample the exact TRIM endpoints $\{k_1=0, k_{n_k}=\pi/a_0\}$.
   - **`src/apps/main_topology.f90`:**
     - Updated `eval_wire_bdg_gap_bloch` to evaluate and minimize the BdG minigap across all $k$-slices in the BZ stack: $\Delta_{\text{BZ}} = \min_{ik} \text{gap}(k_{ik})$.
   - **`src/math/eigensolver.f90` & `src/apps/main.f90` & `src/apps/main_gfactor.f90`:**
     - Fixed FEAST count check to enforce exact counts only when `config%nev > 0` is explicitly requested in `EIGEN_MODE_ENERGY`, allowing window searches to return all converged eigenpairs.
     - Restored band-character edge selection for wire optics and g-factor calculations when an explicit energy window is supplied.
   - **Regression & Integration Tests:**
     - `test_lecture_13_acceptance_gate.sh`: verified all 3 witnesses agree within $\Delta B_{\text{crit}} = 0.8\,\text{T} \le 1.0\,\text{T}$.
     - `test_bdg_u13_nk_par_sweep.sh` + `verify_bdg_u13_strict_phase.py`: verified strict $S_1 = S_2$ agreement (`reason=0`) with native $\{-1, 0, 1\}$ phase semantics.
     - All 16 BdG CTest targets passing 100%.

---

## 2. Leftover Options for Next Session (Prioritized Roadmap)

### Option 4: Provenance & Verification — Löwdin g-Factor Provenance & LDOS Parser (Candidates P1)
- **Target Files:** `src/physics/gfactor_certification.f90`, `src/math/eigensolver.f90`, `tests/integration/`
- **Scope:**
  - Pass strongly-typed `eigensolver_result_t` (dimension, returned count, window coverage) to mathematically derive `complete_complement`.
  - Fix 3-column `(r, E, LDOS)` parser in the BdG LDOS verification test (`verify_bdg_spectral.py` / `verify_bdg_spectral_topological.py`).

### Option 5: Performance — Copy-Free Wire Assembly & Shared Optics Scratch (Candidates A3 & A5)
- **Target Files:** `src/physics/hamiltonian_wire.f90`, `src/physics/optical_spectra.f90`
- **Scope:**
  - Eliminate deep copy churn of 12 allocatable `type(csr_matrix)` objects in `insert_main_blocks`.
  - Precompute velocity matrix elements $M_{vc}^\alpha = \langle v | \hat{v}_\alpha | c \rangle$ once per $(v,c)$ pair across all optical spectra.

---

## 3. Recommended Prompt to Resume in Clean Session

```text
/goal /implement Continue execution of the 8bandkp-fdm physics & performance audit roadmap on branch feat/bdg-u13-bloch-pfaffian. Option 1 (wire strain axis/tensor implementation), Option 2 (persistent QW CSR [A1] and CSR-native FEAST optics [A2]) are implementation-complete and focused-checked; full wire physical certification remains open. Option 3/U13 physical BZ closure is not complete. Next priorities are Löwdin provenance, the BdG LDOS parser, narrowed U1 evidence, and A3–A5, following `docs/plans/BACKLOG.md`, `docs/plans/REVIEW.md`, and the focused trackers.
```
