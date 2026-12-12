# Repository Agent Guide

## Scope and inheritance

This is the repository-wide guide. For any target, read this file first and then the
nearest `AGENTS.md`; the nearest file adds constraints and wins on local details.
`AGENTS.md` at the repository root is a symlink to this file. Preserve unrelated
working-tree changes before editing.

Use the repository as the authority for live facts: inspect `CMakeLists.txt`,
`src/CMakeLists.txt`, `Makefile`, tests, scripts, configuration help, and `git
ls-files` instead of copying counts, runtimes, or file lists into instructions.

## Stabilization

For changes to the build or applications, run
`python3 tests/regression/check_baseline.py build` after compiling.
Use `--quick` during iteration. Report which cases actually ran.
Keep the acceptance criteria of the current change fixed. Record independent
research questions separately. A passing application baseline establishes
regression coverage only. Preserve failed scientific checks and their inputs.
Keep local recovery data out of commits and verify any required fixture
is tracked before relying on a clean checkout.

## Routing: read these when the trigger applies

- **Physics source:** before changing `src/physics/`, read `src/physics/AGENTS.md`.
- **Core source:** before changing `src/core/`, read `src/core/AGENTS.md`.
- **Applications:** before changing `src/apps/`, read `src/apps/AGENTS.md`.
- **Finite differences:** before changing `src/math/finitedifferences.f90`, read
  `src/math/AGENTS.md`; it owns FD matrix builders/orders 2–10, staggered
  operators, and Vandermonde derivative/interpolation solvers.
- **Integration tests:** before changing `tests/integration/`, read
  `tests/integration/AGENTS.md`.
- **Lecture scripts:** before changing `scripts/`, read `scripts/AGENTS.md`.
- **Planning artifacts:** before changing `.scratch/`, read `.scratch/AGENTS.md`.
- **Agent guidance:** before modifying `AGENTS.md` or `CLAUDE.md`, apply the
  `writing-for-agents` skill and check its pointer, hierarchy, pruning, and
  completion-criterion guidance.
- **Terminology:** before changing solver, wire, or `conf_direction` behavior, read
  `CONTEXT.md` and `UBIQUITOUS_LANGUAGE.md`.
- **Design or recorded decisions:** before a design change, read the applicable
  `docs/adr/` or `docs/plans/`; before debugging or adding a workaround, search
  `docs/solutions/` for the affected module.
- **Input schema:** when adding or changing a TOML field, inspect both
  `src/io/input_parser.f90` and `docs/reference/input-reference.md`, then update
  the appropriate tests/docs as part of the requested change.

## Immutable physics guardrails

- Basis ordering is fixed: bands 1–4 are valence (HH, LH, LH, HH), 5–6 are
  split-off, and 7–8 are conduction.
- Use Angstroms for length, eV for energy, and eV·s for time.
- Keep the k·p topology in `get_kp_block_table()`/
  `resolve_kp_term()` in `src/physics/hamiltonian_blocks.f90`; dense and COO
  builders consume that table.
- Keep strain topology/formulas in `get_strain_table()` and
  `compute_bp_scalar()` in `src/physics/strain_solver.f90`. The Bir–Pikus
  convention is `Q_eps = -(b_dp/2) * (eps_zz - 0.5*(eps_yy + eps_xx))`,
  `P_eps = -av * Tr(eps)`, with VB shifts `HH = -P_eps + Q_eps`,
  `LH = -P_eps - Q_eps`, and `SO = -P_eps`.
- Keep Zeeman topology in `get_zeeman_table()` in
  `src/physics/magnetic_field.f90`.
- Preserve `conf_direction()` semantics (`bulk='n'`, `qw='z'`, `wire='w'`,
  `landau='x'`) and use `grid%npoints()` for total grid points when the accessor
  applies. Only the velocity derivative modes `g` and `g3` exist.
- Do not change material parameters without checking the published source named
  by the parameter set (Vurgaftman 2001 or Winkler 2003). Record the reference in
  the change.
- Do not commit a personal `input.toml`; use a config under
  `tests/regression/configs/` for reproducible tests.

## Build and test authority

The primary build is CMake. The root build currently requires a Fortran 2018
compiler, Intel MKL, FFTW3, and OpenMP; `toml-f` is vendored and
`fortran-stdlib` is optional. CMake/Ninja is the supported path; check the root
`CMakeLists.txt` before assuming an installation or version requirement.

```bash
cmake -G Ninja -B build -DMKL_DIR="$MKLROOT/lib/cmake/mkl"
cmake --build build
```

If type-mismatch errors persist after a rebuild, check for stale `.mod` files in
the repository root: they can shadow fresh modules under `build/`. Remove only
the stale root module files (`rm -f *.mod`) and rebuild.

Enable tests at configure time, supplying the installed pFUnit CMake directory:

```bash
cmake -G Ninja -B build -DMKL_DIR="$MKLROOT/lib/cmake/mkl" \
  -DBUILD_TESTING=ON -DPFUNIT_DIR="$HOME/.local/pfunit/PFUNIT-<ver>/cmake"
cmake --build build
ctest --test-dir build --output-on-failure
```

Discover the current test inventory with `ctest --test-dir build -N`; labels and
counts are dynamic and overlap. For parallel runs, choose `OMP_NUM_THREADS` from
the actual machine and the chosen ctest `-j` so the product does not oversubscribe
the host. Treat long-running or cross-code validation as an explicit, reported
check rather than relying on a cached runtime.

The four CMake targets are `bandStructure`, `gfactorCalculation`,
`opticalProperties`, and `topologicalAnalysis`; verify their current output path
under `build/src/` from `src/CMakeLists.txt` before scripting around it. `fpm.toml`
is an experimental alternative and does not define the same target set as CMake.

## Running and validation

The executables read `input.toml` and write results under `output/`:

```bash
./build/src/bandStructure
./build/src/gfactorCalculation
./build/src/opticalProperties
./build/src/topologicalAnalysis
```

Use a checked-in regression config as the starting point. Optional TOML sections
are parsed by presence; legacy `[feast]` input is rejected and must be migrated to
`[solver]`. The parser's lifecycle is: parse TOML and run
`validate_preconstruction`, construct material/grid state, run `cfg%validate()`,
then let each application run `validate_semantic(cfg, app_name)` before physics.
Keep that order when adding fields or callers; invalid configuration must fail
with context rather than being silently corrected.

The `validation/` tree contains cross-code and analytical checks with their own
environment and result directories. Run them only when the requested task calls
for that level of evidence, and identify missing external tools or published
references instead of guessing.

For a request to validate simulation behavior or physical results, use the
[real-simulation checklist](docs/reference/real-simulation-checklist.md). A
direct executable run through a staged `input.toml`, its output artifacts, and
at least one mode-appropriate physical sanity check are the completion gate;
CTest and unit tests are supporting evidence. Record the executable, checked-in
config, solver backend/mode, observable checked, and any warning or rejection.

For self-consistent runs, report convergence explicitly: a returned profile is
usable output, but it is a converged physical result only when the convergence
flag is true and the final potential change is below tolerance. For FEAST
ENERGY runs, distinguish a variable number of states in an energy window from a
consumer that requires an exact count; see the eigensolver reference before
interpreting a rejection.

## Approval boundaries

Get explicit approval before changing any of these high-risk interfaces or
contracts: derived types in `src/core/defs.f90`; the k·p block table; Hamiltonian
construction; finite-difference stencil coefficients; the Poisson solver; or
self-consistent-loop convergence logic. Material-parameter changes additionally
require published-reference verification. Preserve the fixed basis, strain, and
Zeeman conventions above even when a test appears to suggest a shortcut.

## Checkable completion criteria

Before reporting a change complete:

1. The nearest instruction file and every triggered source-of-truth document were
   read.
2. `git status --short` and the final diff show only the requested files and
   intentional changes; unrelated worktree edits remain intact.
3. The relevant configure/build/test or documentation checks were run. If a check
   is expensive, unavailable, or needs an external/published reference, report it
   explicitly with the reason.
4. Commands, paths, links, target names, and generated-output assumptions were
   checked against the current repository rather than a cached count.
5. Any requested high-risk approval and any remaining limitation are stated in the
   handoff.

## Style and safety defaults

Use Fortran 2018 without compiler extensions, `private` by default with explicit
public exports, and interfaces in `src/math/linalg.f90` for external BLAS/LAPACK/
MKL calls. Use `error stop` for new fatal configuration errors. Prefer the existing
single-source-of-truth tables and narrow accessors over duplicating formulas or
topology. Keep cleanup targets exact and reviewable; do not turn a documentation
task into a broad deletion or rebuild.
