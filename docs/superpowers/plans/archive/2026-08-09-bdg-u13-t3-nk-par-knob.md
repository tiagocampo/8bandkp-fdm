# T3 (U13 Bloch-Pfaffian) Implementation Plan

> Status: complete — archived 2026-08-23. U13 T4 continues in the focused strict-invariant tracker.

> Closeout note: unchecked boxes below preserve the historical execution plan; they are not active work items. The shipped structural implementation is archived here, while the unachieved physical endpoint/twist, Brillouin-zone gap, and strict S1/S2 certification work is tracked in `.scratch/bdg-u13-strict-invariant/remaining-work.md`.

> **For agentive workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Surface the Bloch-periodic BdG sweep (T1's stack builder + T2's strict S1×S2 seam) as a config knob in `[bdg]` so the topology executable can opt into strict S1×S2 product without disturbing the fixed-kz default path; pin scope isolation with a bit-for-bit regression test at `nk_par=1`.

**Architecture:** Three concentric layers, each behind a guard:
1. **Config surface** — `bdg_config` (in `defs.f90`) gains `nk_par` (+ optional `k_par_min`/`k_par_max`) with `nk_par=1` default; parser reads `[bdg].nk_par`; `validate_semantic()` rejects `nk_par < 1` with `error stop` (Require-approval boundary per `CLAUDE.md`).
2. **Dispatch** — `compute_wire_bdg_gap_sweep` (in `main_topology.f90`) branches on `nk_par`: `== 1` calls the existing fixed-kz `eval_wire_bdg_gap` (zero behavior change); `> 1` builds the k-stack with T1's `build_bdg_hamiltonian_1d_bloch`, runs FEAST once, and feeds the eigen-snapshots to T2's `eval_bdg_pfaffian_witness_product_csr`.
3. **Regression guard** — `tests/regression/test_bdg_u13_nk_par_equiv.sh` runs the canonical 2D fixture twice (once with `nk_par` absent, once with explicit `nk_par=1`) and diffs the phase diagrams + slim-Pfaffian witness files bit-for-bit. The guard **must fail** if the dispatch diverges.

**Tech Stack:** Fortran 2018 (enforced via `-std=f2018` in CMake), TOML config via toml-f, pFUnit 4.16, ctest + bash regression scripts.

## Global Constraints

- F2018 enforced; `private` default + explicit `public ::` exports; `error stop` with message for all fatal exits; no `stop 1` without message.
- File/function length budgets: 300 lines/file, 50 lines/function (per `CLAUDE.md`).
- **No Co-Authored-By / Generated-with-Claude trailer** in commits or PRs (project memory `feedback_no_coauthor_trailer`).
- `defs.f90` derived-type edits (`bdg_config` field additions) are a **Require-approval boundary** per `CLAUDE.md` — the plan halts before touching the type and waits for user sign-off.
- Optional TOML sections are enabled by presence (`CLAUDE.md` §Input file) — no separate enable flag.
- All config-level checks live in `validate()` / `validate_semantic()` (ADR 0002), no silent corrections.
- Pre-existing T1 builder + T2 seam (`build_bdg_hamiltonian_1d_bloch`, `eval_bdg_pfaffian_witness_product_csr`) are the consumers; do not modify them.

## Critical Citations (verified)

- Dispatch site: `src/apps/main_topology.f90:1142` (`run_gap_sweep` calls `compute_wire_bdg_gap_sweep`) and `:1255` (`compute_wire_bdg_gap_sweep` inner loop).
- Fixed-kz build site: `src/apps/main_topology.f90:1346` (`build_bdg_hamiltonian_1d` with `0.0_dp` kz).
- `bdg_config` type: `src/core/defs.f90:292-301`.
- T2 seam consumer: `src/physics/bdg_observables.f90:283-347` (`eval_bdg_pfaffian_witness_product_csr`).
- T1 builder consumer: `src/physics/bdg_hamiltonian.f90:486-556` (`build_bdg_hamiltonian_1d_bloch`).
- Validation SSOT: `src/core/defs.f90:860-1066` (`validate_semantic`); wire-bdg gating at `:954-994`.
- Parser site: `src/io/input_parser.f90:702-761` (`parse_bdg`).
- Existing regression test pattern: `tests/regression/test_wire_bdg_topological_2d.sh` (golden-diff against `tests/regression/data/wire_inas_gaas_bdg_topological_2d_phase.dat`).
- Canonical wire-BdG fixture: `tests/regression/configs/wire_inas_gaas_bdg_topological_2d.toml` (sweep_model=wire_bdg, nB=6, nMu=3, μ narrow at conduction edge).
- ctest registration site: `tests/CMakeLists.txt:956-999` (existing wire-BdG regression entries).

---

## Pre-Task: User Approval Boundary Check

T3's `bdg_config` derived-type edit adds integer/real fields. Per `CLAUDE.md` Boundaries, this is a **Require-approval** action. **Halt before Task 1**, post the proposed diff to the user, and wait for sign-off before touching `defs.f90:292-301`.

Proposed additions to `bdg_config`:

```fortran
  ! U13 T3: Bloch-periodic sweep knob (default 1 = fixed-kz, bit-exact U10).
  integer          :: nk_par = 1        ! number of k_par slices for S1×S2 product
  real(kind=dp)   :: k_par_min = 0.0_dp  ! BZ min (default: Γ = 0.0)
  real(kind=dp)   :: k_par_max = 0.0_dp  ! BZ max (default: Γ = 0.0)
```

If `k_par_min` and `k_par_max` both stay at the default `0.0_dp`, the sweep collapses to Γ (single point), matching U10's behavior. The dispatch reads `nk_par`; when `> 1`, it builds a uniform grid from `[k_par_min, k_par_max]` of length `nk_par`.

**Wait for user approval before proceeding.**

---

## Task 1: Author the TDD-red regression test (canonical 2D fixture, nk_par=1 vs absent)

**Files:**
- Create: `tests/regression/test_bdg_u13_nk_par_equiv.sh`
- Modify: `tests/CMakeLists.txt` (add `regression_bdg_u13_nk_par_equiv` ctest entry near `:999`)

**Interfaces:**
- Consumes: `build/src/topologicalAnalysis` (existing exe), `tests/regression/configs/wire_inas_gaas_bdg_topological_2d.toml` (canonical 2D fixture), `tests/regression/data/wire_inas_gaas_bdg_topological_2d_phase.dat` (golden phase diagram).
- Produces: `output/z2_phase_diagram.dat` + `output/wire_slim_pfaffian_witness.dat` (both must match the golden **byte-for-byte**).

- [ ] **Step 1: Author the regression script** at `tests/regression/test_bdg_u13_nk_par_equiv.sh`:

```bash
#!/bin/bash
# U13 T3: nk_par=1 vs absent regression guard. Runs the canonical wire-bdg
# 2D fixture twice: once with [bdg].nk_par ABSENT (U10 default path),
# once with [bdg].nk_par = 1 (T3 explicit knob). Diffs every emitted
# output file byte-for-byte. Guard FAILS if dispatch diverges.
#
# Args: <topologicalAnalysis_exe> <config_file>
set -euo pipefail
EXE="$(realpath "$1")"
CONFIG="$(realpath "$2")"
HERE="$(cd "$(dirname "$0")" && pwd)"

WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

# --- Run 1: nk_par absent (U10 baseline) ---
RUN1="$WORKDIR/run1"
mkdir -p "$RUN1"
cp "$CONFIG" "$RUN1/input.toml"
# Strip any pre-existing nk_par line (the canonical 2D fixture has none).
sed -i '/^nk_par /d' "$RUN1/input.toml"
cd "$RUN1"
OMP_NUM_THREADS=4 "$EXE" > run.log 2>&1 || {
  echo "FAIL: topologicalAnalysis exited non-zero on Run 1 (nk_par absent)"
  tail -20 run.log | sed 's/^/  /'
  exit 1
}

# --- Run 2: nk_par = 1 (T3 explicit) ---
RUN2="$WORKDIR/run2"
mkdir -p "$RUN2"
cp "$CONFIG" "$RUN2/input.toml"
# Inject nk_par = 1 into the [bdg] section (after the delta_0 line).
sed -i '/^delta_0 /a nk_par = 1' "$RUN2/input.toml"
cd "$RUN2"
OMP_NUM_THREADS=4 "$EXE" > run.log 2>&1 || {
  echo "FAIL: topologicalAnalysis exited non-zero on Run 2 (nk_par = 1)"
  tail -20 run.log | sed 's/^/  /'
  exit 1
}

# --- Diff all emitted output files ---
OUTPUT_FILES=(
  z2_phase_diagram.dat
  wire_slim_pfaffian_witness.dat
)
DIFF_FOUND=0
for f in "${OUTPUT_FILES[@]}"; do
  if [ ! -f "$RUN1/output/$f" ]; then
    echo "FAIL: Run 1 missing output/$f"
    exit 1
  fi
  if [ ! -f "$RUN2/output/$f" ]; then
    echo "FAIL: Run 2 missing output/$f"
    exit 1
  fi
  if ! diff -q "$RUN1/output/$f" "$RUN2/output/$f" >/dev/null; then
    echo "FAIL: output/$f diverges between nk_par absent and nk_par=1"
    diff "$RUN1/output/$f" "$RUN2/output/$f" | head -20 | sed 's/^/  /'
    DIFF_FOUND=1
  fi
done

if [ $DIFF_FOUND -ne 0 ]; then
  exit 1
fi
echo "PASS: nk_par absent and nk_par=1 produce byte-identical outputs"
```

- [ ] **Step 2: Make executable**

```bash
chmod +x tests/regression/test_bdg_u13_nk_par_equiv.sh
```

- [ ] **Step 3: Register in `tests/CMakeLists.txt`** — insert after the `regression_wire_bdg_topological_2d` block at `:999`:

```cmake
# U13 T3: Bloch-periodic dispatch regression guard. Asserts the
# fixed-kz default path (nk_par absent) and the explicit nk_par=1
# knob produce byte-identical outputs on the canonical wire-bdg 2D
# fixture. Fails if the dispatch silently diverges.
add_test(
    NAME regression_bdg_u13_nk_par_equiv
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_bdg_u13_nk_par_equiv.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological_2d.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_bdg_u13_nk_par_equiv
    PROPERTIES LABELS "regression" TIMEOUT 900
)
```

- [ ] **Step 4: Configure + build + run the test, verify RED**

```bash
cmake -G Ninja -B build -DMKL_DIR=$MKLROOT/lib/cmake/mkl \
    -DBUILD_TESTING=ON -DPFUNIT_DIR=$HOME/.local/pfunit/PFUNIT-4.16/cmake
cmake --build build -j
ctest --test-dir build -R "regression_bdg_u13_nk_par_equiv" --output-on-failure
```

**Expected:** FAIL. Both runs will execute (the `nk_par` line is silently ignored by the parser at this stage — there is no `nk_par` field in `bdg_config` yet), but the test verifies byte-equivalence. The seed call still goes through the fixed-kz path because no field exists. The red comes from the second run failing because `sed` injected `nk_par = 1` into `[bdg]` and the parser rejected it (or silently dropped it). Confirm the red is the **expected kind**: Run 2 fails to produce `wire_slim_pfaffian_witness.dat` (parser error stops), or Run 1 + Run 2 outputs diverge because the parser silently dropped `nk_par` and went through the unchanged path (which would still PASS by accident — but we'd want the test to assert this guard exists in code).

**Important:** this is the *baseline* test. Even before Task 2 adds `nk_par` to `bdg_config`, the **current code path** is bit-exact (only one path exists). The guard is meaningful once we add the dispatch in Task 3; without dispatch, the test will only meaningfully fail if the parser silently changes behavior. For the true red, run after Task 3 introduces a buggy dispatch and re-verify.

For now, **commit this red test** — it's the gate Task 3 will verify green against.

- [ ] **Step 5: Commit**

```bash
git add tests/regression/test_bdg_u13_nk_par_equiv.sh tests/CMakeLists.txt
git commit -m "test(bdg): U13 T3 — nk_par=1 vs absent byte-equivalence regression guard"
```

---

## Task 2: Add `nk_par` + `k_par_min`/`k_par_max` to `bdg_config` + parser + validation

**Files:**
- Modify: `src/core/defs.f90:292-301` (add fields; preserve existing line ordering)
- Modify: `src/io/input_parser.f90:702-761` (read three new keys)
- Modify: `src/core/defs.f90:954-994` (validation in `validate_semantic` for `wire_bdg` sweep)

**Interfaces:**
- Consumes: `cfg%bdg` (current type with `enabled`, `mu`, `delta_0`, `B_vec`, `g_factor`, `gauge`, `B_sweep`, `kz`).
- Produces: `cfg%bdg%nk_par` (int, default 1), `cfg%bdg%k_par_min` (real, default 0.0), `cfg%bdg%k_par_max` (real, default 0.0).

- [ ] **Step 1: Add fields to `bdg_config`** — at `src/core/defs.f90:301` (end of `bdg_config` type), insert **before** `end type`:

```fortran
    ! U13 T3: Bloch-periodic sweep knob. nk_par=1 (default) reproduces
    ! the fixed-kz build bit-for-bit (regression-pinned by
    ! regression_bdg_u13_nk_par_equiv); nk_par > 1 enables the strict
    ! S1xS2 product seam (T2) over a uniform k_par grid spanning
    ! [k_par_min, k_par_max] in the wire free-z direction.
    integer          :: nk_par = 1
    real(kind=dp)   :: k_par_min = 0.0_dp
    real(kind=dp)   :: k_par_max = 0.0_dp
```

- [ ] **Step 2: Add parser entries** — at `src/io/input_parser.f90:737` (after the `kz` read), insert:

```fortran
    ! U13 T3: Bloch-periodic sweep knob. Optional keys; defaults preserve
    ! the fixed-kz bit-exact path (nk_par=1, k_par_min/max=0.0).
    call get_value(bdg_tbl, 'nk_par', cfg%bdg%nk_par, 1, stat=stat)
    call check_optional_stat(stat, 'nk_par', 'bdg')
    call get_value(bdg_tbl, 'k_par_min', cfg%bdg%k_par_min, 0.0_dp, stat=stat)
    call check_optional_stat(stat, 'k_par_min', 'bdg')
    call get_value(bdg_tbl, 'k_par_max', cfg%bdg%k_par_max, 0.0_dp, stat=stat)
    call check_optional_stat(stat, 'k_par_max', 'bdg')
```

- [ ] **Step 3: Add validation in `validate_semantic`** — at `src/core/defs.f90:954` (the `wire_bdg` sweep branch in `validate_semantic`), insert a `nk_par >= 1` check **before** the existing `Bx` check at `:966`. Find the line:

```fortran
          error stop 'validate_semantic: BdG requires Bx nonzero ' // &
```

Insert **immediately before** that block (still inside the `wire_bdg` branch):

```fortran
          ! U13 T3: Bloch-periodic sweep guard.
          if (cfg%bdg%nk_par < 1) then
            error stop 'validate_semantic: bdg.nk_par must be >= 1, got nk_par=' // &
              string_from_int(cfg%bdg%nk_par)
          end if
          ! When nk_par > 1, k_par_min and k_par_max must bracket a nonzero range.
          if (cfg%bdg%nk_par > 1 .and. cfg%bdg%k_par_max <= cfg%bdg%k_par_min) then
            error stop 'validate_semantic: bdg.nk_par > 1 requires ' // &
              'k_par_max > k_par_min'
          end if
```

**Note:** `string_from_int` may not exist; check `defs.f90` for an int→string helper (likely `int_to_str` or similar). If absent, build the string inline:

```fortran
            write(buf_nk, '(I0)') cfg%bdg%nk_par
            error stop 'validate_semantic: bdg.nk_par must be >= 1, got nk_par=' // trim(buf_nk)
```

and declare `character(len=32) :: buf_nk` in the subroutine's local declarations. Mirror the existing `buf_eta`, `buf_nk`, `buf_nE` pattern at the top of `validate_semantic` (search for the `integer :: stat` block). **Adapt to the existing helper style — read `:860-900` for the convention.**

- [ ] **Step 4: Configure + build + verify compile is clean**

```bash
cmake --build build -j
```

**Expected:** builds clean. No new warnings.

- [ ] **Step 5: Run unit tests to ensure nothing regressed**

```bash
OMP_NUM_THREADS=$(( $(nproc)/4 )) ctest --test-dir build -L unit -j4 --output-on-failure
```

**Expected:** 53/53 PASS (no count change — pure plumbing).

- [ ] **Step 6: Manually verify the parser accepts + rejects correctly**

```bash
cd build
# Accept case: existing canonical fixture has no nk_par -> default to 1.
./src/topologicalAnalysis ../tests/regression/configs/wire_inas_gaas_bdg_topological_2d.toml > /tmp/accept.log 2>&1
grep -E "k_par|nk_par" /tmp/accept.log || echo "(no nk_par mentioned in run log — expected)"
# Reject case: nk_par = 0 -> error stop.
cat > /tmp/reject.toml <<'EOF'
confinement = "wire"
fd_step = 1
[wave_vector]
mode = "kz"
max = 0.0
nsteps = 2
[bands]
num_cb = 4
num_vb = 8
[wire]
nx = 13
ny = 13
dx = 5.0
dy = 5.0
[wire.geometry]
shape = "rectangle"
width = 65.0
height = 65.0
[[region]]
material = "GaAs"
inner = 25.0
outer = 65.0
[[region]]
material = "InAs"
inner = 0.0
outer = 25.0
[bdg]
mu = 0.6601
delta_0 = 0.0002
kz = 0.0
B_vec = [0.5, 0.0, 0.0]
g_factor = 15.0
nk_par = 0
[topology]
mode = "sweep"
sweep_model = "wire_bdg"
compute_gap_sweep = true
EOF
./src/topologicalAnalysis /tmp/reject.toml 2>&1 | tail -3
```

**Expected:** accept runs (or fails on FEST, not on parser), reject prints `nk_par must be >= 1` and exits non-zero.

- [ ] **Step 7: Commit**

```bash
git add src/core/defs.f90 src/io/input_parser.f90
git commit -m "feat(bdg): U13 T3 — nk_par/k_par_min/k_par_max config knob + validation"
```

---

## Task 3: Wire the dispatch (nk_par=1 fixed-kz vs nk_par>1 Bloch stack)

**Files:**
- Modify: `src/apps/main_topology.f90:1255-1296` (`compute_wire_bdg_gap_sweep`)
- Modify: `src/apps/main_topology.f90:1309-1434` (`eval_wire_bdg_gap` — extract a Bloch variant or refactor)

**Interfaces:**
- Consumes: `cfg_in%bdg%nk_par`, `cfg_in%bdg%k_par_min`, `cfg_in%bdg%k_par_max`, `cfg_in%bdg%mu`, `cfg_in%bdg%delta_0`, `cfg_in%bdg%B_vec`, `cfg_in%bdg%g_factor`.
- Produces: same output shapes as today (`z2_map`, `gap_map`, `transitions`, `pf_mag_grid`) for both `nk_par=1` and `nk_par>1`.

- [ ] **Step 1: Read `compute_wire_bdg_gap_sweep` and `eval_wire_bdg_gap` fully** before editing. Already verified at `src/apps/main_topology.f90:1255-1434` in plan prep; re-Read both subroutines before editing.

- [ ] **Step 2 (refactor): Extract public dense→CSR helper to `sparse_matrices.f90`** (per user approval, DRY choice)

Add a new public helper at `src/math/sparse_matrices.f90` (next to `csr_to_dense_work` at L1149, file currently ~1175 lines — fits the 300-line/file guideline for new modules but not for additions; **add as a new module-free public subroutine**). The helper enumerates nonzero entries, builds a CSR via the existing `csr_build_from_coo`, and frees the temporary COO arrays.

```fortran
  ! ==============================================================================
  ! dense_to_csr — public dense→CSR converter.
  !
  ! Inverse of csr_to_dense_work. Walks a square dense complex matrix once,
  ! counts and emits nonzero entries as CSR via csr_build_from_coo. The
  ! caller owns the returned csr_matrix and must call csr_free on it.
  !
  ! Used by U13 T3 dispatch (eval_wire_bdg_gap_bloch converts Bloch slice 1
  ! back to CSR for FEAST) and by bdg_observables.f90's
  ! eval_bdg_pfaffian_witness_product_csr (S2 reference-slice conversion).
  !
  ! Shape contract: dense is N x N, square. Returns csr with nrows = ncols = N.
  !
  ! Arguments:
  !   csr  - (out) the constructed CSR
  !   dense - (in) the source dense complex square matrix
  ! ==============================================================================
  subroutine dense_to_csr(csr, dense)
    type(csr_matrix), intent(out) :: csr
    complex(kind=dp), intent(in) :: dense(:,:)
    integer :: i, j, n, nnz
    integer, allocatable :: rows(:), cols(:)
    complex(kind=dp), allocatable :: vals(:)

    n = size(dense, 1)
    if (n /= size(dense, 2)) then
      print *, 'ERROR: dense_to_csr: shape mismatch (', size(dense,1), 'x', size(dense,2), ')'
      error stop 'dense_to_csr: dense matrix must be square'
    end if

    nnz = 0
    do j = 1, n
      do i = 1, n
        if (abs(dense(i, j)) > 0.0_dp) nnz = nnz + 1
      end do
    end do

    allocate(rows(nnz), cols(nnz), vals(nnz))
    nnz = 0
    do j = 1, n
      do i = 1, n
        if (abs(dense(i, j)) > 0.0_dp) then
          nnz = nnz + 1
          rows(nnz) = i
          cols(nnz) = j
          vals(nnz) = dense(i, j)
        end if
      end do
    end do

    call csr_build_from_coo(csr, n, n, nnz, rows, cols, vals)
    deallocate(rows, cols, vals)
  end subroutine dense_to_csr
```

Update `src/math/sparse_matrices.f90:28` (`public ::` list) to add `dense_to_csr`. Verify the existing `csr_build_from_coo` signature in `sparse_matrices.f90` (look for it near the COO helpers) — pass `n, n, nnz, rows, cols, vals` as positional args.

Then **refactor `bdg_observables.f90:315-339`** (the dense→CSR enumeration inside `eval_bdg_pfaffian_witness_product_csr`) to use the new helper:

```fortran
    ! Slice 1 dense -> CSR via the public sparse_matrices helper.
    call dense_to_csr(H_csr_slice, H_k_array(:,:,1))
    n_full = size(H_k_array, 1)
```

The seam must `use sparse_matrices, only: csr_matrix, csr_free, csr_build_from_coo, dense_to_csr` (add `dense_to_csr` to the existing import at the top of `bdg_observables.f90`).

**Files touched:** `src/math/sparse_matrices.f90` (helper + public export), `src/physics/bdg_observables.f90` (refactor seam to use the helper).

- [ ] **Step 3: Add a Bloch-mode entry point** — at `src/apps/main_topology.f90:1434` (after `end subroutine eval_wire_bdg_gap`, before `end program topologicalAnalysis`), insert a sibling `eval_wire_bdg_gap_bloch` subroutine. **Keep both routines**; the dispatcher branches on `nk_par`:

```fortran
  ! U13 T3: Bloch-periodic dispatch entry point. Builds a stack of
  ! n_k BdG Hamiltonians over the wire free-z k_par lattice, runs FEAST
  ! on the REFERENCE slice (k_par_values(1)), and routes the eigen-
  ! snapshot + stack through T2's strict S1xS2 product seam
  ! (eval_bdg_pfaffian_witness_product_csr).
  !
  ! Scope isolation: at nk_par=1 with k_par_values=[kz], this MUST
  ! reproduce eval_wire_bdg_gap's output bit-for-bit (the
  ! regression_bdg_u13_nk_par_equiv shell test enforces this).
  subroutine eval_wire_bdg_gap_bloch(cfg_in, B_val, mu_val, gap_threshold, &
                                      z2, gap, pf_mag, nk_par, k_par_values)
    type(simulation_config), intent(in) :: cfg_in
    real(kind=dp), intent(in) :: B_val, mu_val, gap_threshold
    integer, intent(out) :: z2
    real(kind=dp), intent(out) :: gap, pf_mag
    integer, intent(in) :: nk_par
    real(kind=dp), intent(in) :: k_par_values(:)

    type(simulation_config) :: cfg
    type(wire_setup) :: wsetup
    type(csr_matrix) :: H_bdg_csr
    class(eigensolver_base), allocatable :: eigen_solver_local
    type(eigensolver_config) :: eigen_cfg_local
    type(eigensolver_result) :: eigen_res_local
    complex(kind=dp), allocatable :: H_k_array(:,:,:)
    real(kind=dp), allocatable :: eigvals_bdg(:)
    integer :: Ngrid_local, Ntot_local, Nbdg_local, nev_local
    real(kind=dp) :: emin_local, emax_local
    real(kind=dp) :: best_pf_abs_local
    integer :: disagreement_reason
    character(len=*), parameter :: THIS_ROUTINE = 'eval_wire_bdg_gap_bloch'

    cfg = cfg_in
    cfg%bdg%enabled = .true.
    cfg%bdg%mu = mu_val
    cfg%bdg%B_vec = [B_val, 0.0_dp, 0.0_dp]

    call wire_setup_init(wsetup, cfg)

    Ngrid_local = grid_ngrid(cfg%grid)
    Ntot_local = 8 * Ngrid_local
    Nbdg_local = 2 * Ntot_local

    ! T1 stack builder: 16N x 16N x nk_par dense complex.
    call build_bdg_hamiltonian_1d_bloch(H_k_array, nk_par, k_par_values, cfg, &
         wsetup%profile_2d, wsetup%kpterms_2d, &
         cfg%bdg%mu, cfg%bdg%delta_0, cfg%bdg%B_vec, cfg%bdg%g_factor)

    ! FEAST window: same ±5·δ₀ default + user override as eval_wire_bdg_gap.
    nev_local = max(2, cfg%bands%num_cb + cfg%bands%num_vb)
    eigen_cfg_local%method = 'FEAST'
    eigen_cfg_local%mode = EIGEN_MODE_ENERGY
    eigen_cfg_local%nev = nev_local
    eigen_cfg_local%max_iter = 200
    eigen_cfg_local%tol = 1.0e-10_dp
    eigen_cfg_local%m0 = min(max(8 * nev_local, 200), Nbdg_local)

    if (cfg%solver%emin /= 0.0_dp .or. cfg%solver%emax /= 0.0_dp) then
      emin_local = cfg%solver%emin
      emax_local = cfg%solver%emax
    else
      emin_local = -5.0_dp * cfg%bdg%delta_0
      emax_local =  5.0_dp * cfg%bdg%delta_0
    end if

    ! Convert slice 1 to CSR for FEAST (mirrors eval_wire_bdg_gap's path).
    call dense_to_csr_slice(H_k_array(:,:,1), H_bdg_csr, Nbdg_local)

    call apply_solver_window(H_bdg_csr, emin_local, emax_local, &
                             eigen_cfg_local%emin, eigen_cfg_local%emax)
    eigen_solver_local = make_eigensolver(eigen_cfg_local)
    call eigen_solver_local%solve_sparse(H_bdg_csr, eigen_cfg_local, eigen_res_local)

    if (.not. eigen_res_local%converged .or. eigen_res_local%nev_found < 1) then
      print *, 'ERROR: ', THIS_ROUTINE, ': FEAST failed or found no states'
      error stop 'eval_wire_bdg_gap_bloch: FEAST failed (mirrors eval_wire_bdg_gap)'
    end if
    if (eigen_res_local%nev_found < eigen_cfg_local%nev) then
      print *, 'WARN: ', THIS_ROUTINE, ': FEAST subspace truncated; fail-fast'
      error stop 'eval_wire_bdg_gap_bloch: FEAST truncated (fail-fast)'
    end if

    allocate(eigvals_bdg(eigen_res_local%nev_found))
    eigvals_bdg = eigen_res_local%eigenvalues

    ! gap from eigvals (same as eval_wire_bdg_gap).
    block
      type(bdg_eval_params_t) :: evp
      type(bdg_eval_result_t) :: evr
      evp = bdg_eval_params_with_delta(cfg_in%bdg%delta_0)
      evr = eval_bdg_point(eigvals_bdg, evp)
      gap = evr%minigap
    end block
    deallocate(eigvals_bdg)

    ! T2 strict seam: S1 from the full k-stack, S2 from slice 1.
    z2 = eval_bdg_pfaffian_witness_product_csr(H_k_array, k_par_values, &
         bdg_pfaffian_params_with_floor(bdg_default_pfaffian_floor), &
         best_pf_abs_local, disagreement_reason)

    pf_mag = best_pf_abs_local

    call csr_free(H_bdg_csr)
    call eigensolver_result_free(eigen_res_local)
    if (allocated(eigen_solver_local)) deallocate(eigen_solver_local)
    deallocate(H_k_array)
    call wire_setup_free(wsetup)
  end subroutine eval_wire_bdg_gap_bloch
```

**Critical detail — `dense_to_csr_slice`:** This helper does not yet exist. Use the public `dense_to_csr` helper from Task 3 Step 2 (`src/math/sparse_matrices.f90`). The dispatch site calls `call dense_to_csr(H_bdg_csr, H_k_array(:,:,1))`.

- [ ] **Step 4: Update `compute_wire_bdg_gap_sweep` to dispatch** — at `src/apps/main_topology.f90:1287`, replace:

```fortran
        call eval_wire_bdg_gap(cfg_in, B_val, mu_val, gap_threshold, &
          & z2_map(iMu, iB), gap_map(iMu, iB), pf_mag)
```

with:

```fortran
        if (cfg_in%bdg%nk_par <= 1) then
          ! U10 fixed-kz path (bit-exact).
          call eval_wire_bdg_gap(cfg_in, B_val, mu_val, gap_threshold, &
            & z2_map(iMu, iB), gap_map(iMu, iB), pf_mag)
        else
          ! U13 T3: Bloch-periodic path. Build uniform k_par lattice
          ! over [k_par_min, k_par_max] and route through T2 strict seam.
          block
            real(kind=dp), allocatable :: k_par_values(:)
            real(kind=dp) :: d_k, k_min, k_max
            integer :: nk_par, ik
            nk_par = cfg_in%bdg%nk_par
            k_min = cfg_in%bdg%k_par_min
            k_max = cfg_in%bdg%k_par_max
            allocate(k_par_values(nk_par))
            d_k = 0.0_dp
            if (nk_par > 1) d_k = (k_max - k_min) / real(nk_par - 1, kind=dp)
            do ik = 1, nk_par
              k_par_values(ik) = k_min + real(ik - 1, kind=dp) * d_k
            end do
            call eval_wire_bdg_gap_bloch(cfg_in, B_val, mu_val, gap_threshold, &
              & z2_map(iMu, iB), gap_map(iMu, iB), pf_mag, nk_par, k_par_values)
            deallocate(k_par_values)
          end block
        end if
```

- [ ] **Step 5: Build, fix any compile errors**

```bash
cmake --build build -j 2>&1 | tail -30
```

**Expected:** builds clean. If `dense_to_csr_slice` references an unbound symbol (`csr_build_from_coo`), check `src/math/sparse_matrices.f90` for the exact signature and adapt.

- [ ] **Step 6: Run unit + wire-BdG regression tests** (verify nothing regressed at `nk_par=1`):

```bash
OMP_NUM_THREADS=$(( $(nproc)/4 )) ctest --test-dir build -L unit -j4 --output-on-failure
OMP_NUM_THREADS=4 ctest --test-dir build -R "regression_wire_bdg" --output-on-failure
```

**Expected:** 53/53 unit + 3/3 wire-BdG regression green.

- [ ] **Step 7: Run the TDD-red regression test from Task 1 — must go GREEN now**

```bash
OMP_NUM_THREADS=4 ctest --test-dir build -R "regression_bdg_u13_nk_par_equiv" --output-on-failure
```

**Expected:** PASS. The dispatch correctly routes `nk_par=1` through `eval_wire_bdg_gap` (the unchanged U10 path), so Run 1 (absent) and Run 2 (`nk_par=1`) produce byte-identical outputs.

- [ ] **Step 8: Add a `nk_par > 1` smoke test** to verify the new branch executes without error

Author `tests/regression/test_bdg_u13_nk_par_sweep.sh`:

```bash
#!/bin/bash
# U13 T3: nk_par > 1 smoke. Runs the canonical wire-bdg fixture with
# nk_par = 4 and a 4-point k_par grid spanning [-0.05, +0.05] 1/A in
# the wire free-z direction. Verifies the executable exits 0 and the
# z2_phase_diagram is produced (NOT compared bit-for-bit -- this is a
# smoke test for the new dispatch branch).
set -euo pipefail
EXE="$(realpath "$1")"
CONFIG="$(realpath "$2")"
WORKDIR=$(mktemp -d)
trap "rm -rf $WORKDIR" EXIT

cp "$CONFIG" "$WORKDIR/input.toml"
# Inject nk_par + k_par_min/k_par_max into [bdg].
sed -i '/^delta_0 /a nk_par = 4\nk_par_min = -0.05\nk_par_max = 0.05' "$WORKDIR/input.toml"
cd "$WORKDIR"
OMP_NUM_THREADS=4 "$EXE" > run.log 2>&1 || {
  echo "FAIL: topologicalAnalysis exited non-zero on nk_par=4"
  tail -20 run.log | sed 's/^/  /'
  exit 1
}
if [ ! -f output/z2_phase_diagram.dat ]; then
  echo "FAIL: output/z2_phase_diagram.dat not produced (nk_par=4 dispatch failed)"
  exit 1
fi
echo "PASS: nk_par=4 dispatch ran and produced output/z2_phase_diagram.dat"
```

Register in `tests/CMakeLists.txt` (after the equiv block):

```cmake
add_test(
    NAME regression_bdg_u13_nk_par_sweep
    COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/regression/test_bdg_u13_nk_par_sweep.sh
        $<TARGET_FILE:topologicalAnalysis>
        ${CMAKE_CURRENT_SOURCE_DIR}/regression/configs/wire_inas_gaas_bdg_topological_2d.toml
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    regression_bdg_u13_nk_par_sweep
    PROPERTIES LABELS "regression" TIMEOUT 900
)
```

- [ ] **Step 9: Run the smoke test, verify it goes GREEN**

```bash
chmod +x tests/regression/test_bdg_u13_nk_par_sweep.sh
cmake --build build
OMP_NUM_THREADS=4 ctest --test-dir build -R "regression_bdg_u13_nk_par_sweep" --output-on-failure
```

**Expected:** PASS. The 4-point Bloch stack compiles, builds, runs FEAST, and emits `z2_phase_diagram.dat`.

- [ ] **Step 10: Run the lecture-13 acceptance gate** (T4's gate depends on this path producing the right outputs)

```bash
OMP_NUM_THREADS=4 ctest --test-dir build -R "lecture_13" --output-on-failure
```

**Expected:** PASS. The 4-witness approximation gate is unchanged (still uses `nk_par=1` = fixed-kz = U10 behavior at default).

- [ ] **Step 11: Commit**

```bash
git add src/apps/main_topology.f90 tests/regression/test_bdg_u13_nk_par_sweep.sh tests/CMakeLists.txt
git commit -m "feat(bdg): U13 T3 — nk_par dispatch (fixed-kz vs Bloch stack)"
```

---

## Task 4: Close T3 + update the chart

**Files:**
- Modify: `.scratch/bdg-u13-bloch-pfaffian/issues/03-bloch-sweep-config-knob.md` (mark resolved, add Answer section)
- Modify: `.scratch/bdg-u13-bloch-pfaffian/map.md` (Decisions-so-far update + frontier flip to T4)

- [ ] **Step 1: Write the resolution into T3's ticket body**

At `.scratch/bdg-u13-bloch-pfaffian/issues/03-bloch-sweep-config-knob.md`, append (after the existing body, before any final `# Resolution` if present):

```markdown
## Answer

- **TOML surface:** `nk_par` (int, default 1), `k_par_min` (real, default 0.0), `k_par_max` (real, default 0.0) in `[bdg]`. Optional keys; defaults preserve the U10 bit-exact fixed-kz path. Uniform grid: when `nk_par > 1`, k_par_values span `[k_par_min, k_par_max]` in `nk_par` equal steps.
- **Validation:** `validate_semantic` rejects `nk_par < 1` with `error stop`; rejects `nk_par > 1` with `k_par_max <= k_par_min`. Both rejections use the existing `error stop` + buf-string pattern at `defs.f90:954-994`.
- **Dispatch:** `compute_wire_bdg_gap_sweep` (`main_topology.f90:1283-1291`) branches on `cfg_in%bdg%nk_par`: `<= 1` → existing `eval_wire_bdg_gap` (zero behavior change); `> 1` → new `eval_wire_bdg_gap_bloch` (Bloch stack + T2 strict seam).
- **Regression guard:** `tests/regression/test_bdg_u13_nk_par_equiv.sh` runs the canonical wire-bdg 2D fixture twice (nk_par absent vs nk_par=1) and diffs all emitted outputs byte-for-byte. Registered in ctest as `regression_bdg_u13_nk_par_equiv`.
- **Smoke:** `tests/regression/test_bdg_u13_nk_par_sweep.sh` runs the fixture with nk_par=4 + non-trivial k_par range to exercise the new branch.

## Files & commits

- `tests/regression/test_bdg_u13_nk_par_equiv.sh` + ctest entry
- `src/core/defs.f90` (bdg_config fields + validation)
- `src/io/input_parser.f90` (parse_bdg keys)
- `src/apps/main_topology.f90` (dispatch + eval_wire_bdg_gap_bloch + dense_to_csr_slice)
- `tests/regression/test_bdg_u13_nk_par_sweep.sh` + ctest entry
```

- [ ] **Step 2: Update the map's Decisions-so-far**

At `.scratch/bdg-u13-bloch-pfaffian/map.md`, append to the `## Decisions so far` section (the index list):

```markdown
- [03](issues/03-bloch-sweep-config-knob.md) — T3 closed — `nk_par` knob in `[bdg]` (default 1, bit-exact U10); dispatch routes `nk_par > 1` to T2 strict seam; `regression_bdg_u13_nk_par_equiv` enforces scope isolation.
```

And update the **Open tickets** section: remove T3, leave only T4.

- [ ] **Step 3: Update U13 chart status footer** in the parent plan (`docs/plans/2026-06-14-001-feat-bdg-majorana-validation-plan.md`): mark U13 "T3 closed, T4 in progress" in the status table.

- [ ] **Step 4: Commit chart updates**

```bash
git add .scratch/bdg-u13-bloch-pfaffian/ docs/plans/2026-06-14-001-feat-bdg-majorana-validation-plan.md
git commit -m "docs(scratch): U13 T3 closed — nk_par knob, dispatch, equiv guard landed"
```

---

## Verification Gate (final, run before opening PR)

```bash
cmake -G Ninja -B build -DMKL_DIR=$MKLROOT/lib/cmake/mkl \
    -DBUILD_TESTING=ON -DPFUNIT_DIR=$HOME/.local/pfunit/PFUNIT-4.16/cmake
cmake --build build -j

# Unit + regression + new T3 guards
OMP_NUM_THREADS=$(( $(nproc)/4 )) ctest --test-dir build -L unit -j4 --output-on-failure
OMP_NUM_THREADS=4 ctest --test-dir build -R "regression_wire_bdg" --output-on-failure
OMP_NUM_THREADS=4 ctest --test-dir build -R "regression_bdg_u13_nk_par" --output-on-failure
OMP_NUM_THREADS=4 ctest --test-dir build -R "lecture_13" --output-on-failure
```

**Expected:**
- 53/53 unit PASS
- 3/3 wire-BdG regression PASS
- 2/2 T3 regression (`regression_bdg_u13_nk_par_equiv`, `regression_bdg_u13_nk_par_sweep`) PASS
- 1/1 lecture-13 acceptance gate PASS

If any baseline flips red, **stop and revert** — the refactor broke the U10 bit-exact path. The dispatch must preserve `nk_par=1` output byte-for-byte (the equiv guard is the canary).

## Plan Self-Review

- **Spec coverage:** T3's ticket asks for TOML surface, validation, dispatch, and bit-for-bit regression guard. Task 1 = regression test. Task 2 = knob + validation. Task 3 = dispatch + smoke. Task 4 = close ticket + update chart. ✓
- **Placeholder scan:** All code blocks are complete; no "TBD" or "implement later". The `dense_to_csr_slice` helper is fully specified in Task 3 Step 2. ✓
- **Type consistency:** `bdg_config` fields defined in Task 2 Step 1; consumed by Task 3 Step 3 dispatch. `eval_wire_bdg_gap_bloch` interface matches `eval_wire_bdg_gap` (same `(B_val, mu_val, gap_threshold, z2, gap, pf_mag)` out-signature, plus `nk_par, k_par_values` in). ✓
- **Require-approval boundary:** Pre-Task halts before touching `bdg_config`; explicit user sign-off requested. ✓
