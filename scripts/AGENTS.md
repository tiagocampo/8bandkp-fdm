# Lecture and Figure Scripts

This directory contains the lecture companions `lecture_00_*.py` through
`lecture_14_*.py`, the plotting tools under `plotting/`, the top-level figure
orchestrator, and `convert_cfg_to_toml.py`. A lecture script is both teaching
material and an executable physics check; it must return a nonzero exit code
when a required check fails.

Apply the root instructions first. This file governs scripts only. Full
integration-test ownership is defined in `tests/integration/AGENTS.md`; unit
tests, regression fixtures, and the Fortran executables remain outside this
directory.

## Entry points and shared helpers

- Run one lecture with `python3 scripts/lecture_NN_name.py` from the
  repository root after building the required executable.
- Generate lecture figures with
  `python3 scripts/plotting/generate_all_figures.py`; use its documented
  `--skip-build` and `--only` options for focused work.
- Run the legacy topology figure orchestrator with
  `python3 scripts/generate_all_figures.py`.
- Convert legacy input with
  `python3 scripts/convert_cfg_to_toml.py <file.cfg>` or its documented batch
  mode.

Most lecture scripts import parsers, runners, physical constants, and
tolerances from `tests/integration/star_helpers.py`. `lecture_13_topological.py`
is an intentional exception: it owns its topology-specific orchestration and
parsing. Reuse `star_helpers` when its contracts fit; do not force topology
logic into a generic helper.

## Execution and artifact contracts

- Resolve the repository, build, regression-config, and figure directories
  from `Path(__file__)`; do not depend on the caller's current directory or a
  machine-specific executable path.
- Scripts that invoke Fortran executables directly run them in a
  `tempfile.TemporaryDirectory()`. Stage the selected configuration as that
  work directory's `input.toml` and create the expected `output/` directory.
  A delegating orchestrator such as `lecture_13_topological.py` may rely on
  the verifier's isolation instead; its declared reconciliation artifact is
  separate from scratch-run output.
- Source a stable configuration from `tests/regression/configs/` when the
  lesson uses an existing case. Generated configurations are allowed when a
  lesson varies a parameter or exercises an optional section; write those
  templates only in the temporary work directory (or to a temporary staged
  file passed to `run_exe`), never to the repository root. Declared figure or
  report artifacts may be written to their documented output directory.
- Use `matplotlib.use("Agg")` before importing `pyplot`. Save figures rather
  than calling `plt.show()`. Lecture figures normally go under
  `docs/lecture/figures/`; the plotting tools and legacy orchestrator may
  write under `docs/figures/` according to their own CLI/output contract.
  Preserve the existing per-script format, dpi, and filename unless the
  requested change explicitly updates the artifact contract.
- Use `compare_value` and the shared tolerance constants for numerical checks;
  do not create a second tolerance vocabulary in a lecture script.
- Collect failures, print a useful summary, and exit with status 1 if any
  required assertion fails. A demonstration-only lesson may report that it
  has no assertions, but it must still fail on an execution error.
- Make the physics gate visible in the lesson output: report the observable
  checked, the solver path, and the relevant artifact. SC lessons report
  convergence status and final `|dPhi|`; ENERGY-window lessons report the
  returned-state count and window; dense/sparse lessons report the comparison
  result when both paths are available.

## Adding or changing a lecture

1. Keep the example focused on one physics concept and use the existing
   executable/configuration interfaces.
2. Reuse shared runners, parsers, constants, and tolerance definitions where
   applicable. Add a helper only when the behavior is shared by more than one
   caller and its ownership is clear.
3. Isolate every run in a temporary directory, including generated TOML and
   output files. Do not commit personal `input.toml` files or generated
   figures unless the repository artifact is explicitly part of the change.
4. Add or update the corresponding integration coverage in
   `tests/integration/` when the lesson asserts a new observable. Put the
   `# COVERAGE:` annotation beside the test source that owns the observable.
5. The change is complete when the script exits 0, its expected figure/output
   artifacts exist, the relevant integration check passes, and a failing
   assertion produces a nonzero exit status.

## Positive replacement rules

- Build executable paths from `BUILD_DIR / "src" / name` and pass them through
  the established runner.
- Use temporary staging for every generated configuration, including strain,
  optics, SC, numerical-order, and exciton/scattering sweeps.
- Keep plotting headless and deterministic; save a named artifact and close
  figures when producing many plots.
- Keep converter behavior isolated from lecture execution and preserve its
  documented CLI.

## Context triggers

- When changing a numerical assertion or parser, read
  `tests/integration/AGENTS.md` and the relevant helper implementation before
  adding a local tolerance or parser.
- When changing a lecture's physics setup, read
  `src/physics/AGENTS.md` and the corresponding regression configuration.
- When changing figure destinations or plotting orchestration, inspect the
  actual script's output paths and the relevant documentation under `docs/`;
  do not infer a global dpi/path policy from another lecture.
