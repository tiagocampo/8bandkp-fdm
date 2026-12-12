# Wire Oracle SciPy Backend and Preflight Reuse Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Update the independent wire Schrödinger–Poisson oracle so canonical evidence uses an authoritative SciPy dense interval solve, diagnostics remain dependency-light NumPy runs, and the exact uniform-offset preflight work is reused without changing the certificate schema or physics contract.

**Architecture:** Keep the existing independent dense Hamiltonian, charge integration, Poisson solve, fixed-point loop, candidate classification, and JSON reader as the only wire-oracle implementation. Add one narrow backend helper, `dense_eigensolve(matrix, window, *, backend)`, with lazy SciPy loading and mandatory numerical gates; route canonical runs to SciPy `evr` value ranges and diagnostic runs to full NumPy `eigh`. For preflight only, solve each `(grid, kpar)` once at zero potential over `[-2.25, 6.0]` eV, shift those eigenvalues by `-offset`, and preserve the existing offset-major records, capacity calculation, and runtime nonuniform-potential solves.

**Tech Stack:** Python 3, NumPy, optional SciPy (`scipy.linalg.eigh` with LAPACK driver `evr`), `unittest`, CMake/Ninja/CTest, existing Markdown issue/spec documents, and the checked-in `tests/integration/wire_sp_oracle.py` JSON contract.

---

## Scope and preservation rules

The approved design is [docs/superpowers/specs/archive/2026-08-30-wire-oracle-scipy-design.md](/data/8bandkp-fdm/docs/superpowers/specs/archive/2026-08-30-wire-oracle-scipy-design.md). The milestone source documents are `.scratch/archive/post-foundation-scientific-milestone/spec.md` and `.scratch/archive/post-foundation-scientific-milestone/issues/04-build-independent-wire-sp-oracle.md`. Read the root `AGENTS.md`, `.scratch/AGENTS.md`, `tests/integration/AGENTS.md`, `CONTEXT.md`, `UBIQUITOUS_LANGUAGE.md`, and `docs/agents/issue-tracker.md` before implementation.

Keep the existing dirty `src/apps/main_optics.f90` changes intact. Do not edit production Fortran, `src/CMakeLists.txt`, Hamiltonian/topology tables, the certificate schema `sp-wire-fixed-point-certificate-v1`, or any personal `input.toml`. Do not introduce a project-wide dependency manager or a SciPy CMake/Fortran dependency. Generated canonical JSON, logs, and timing output belong in a temporary directory outside the repository and are not committed.

The implementation must not perform a long canonical solve before Task 4's final evidence step. The focused unit suite and the short CTest registration exercise only bounded/synthetic cases; the explicit full 11²/21²/31² canonical action is the final numerical operation.

### Task 1: Amend the wire contract and provenance documentation

**Files:**

- Modify: `README.md:21-30` (Python dependency requirements)
- Modify: `.scratch/archive/post-foundation-scientific-milestone/spec.md:153-162, 179, 184, 207-211` (wire contract and evidence wording)
- Modify: `.scratch/archive/post-foundation-scientific-milestone/issues/04-build-independent-wire-sp-oracle.md:1-17` (issue 04 contract)

- [ ] **Step 1: Confirm the stale contract wording before editing**

Run:

```bash
rg -n -i 'NumPy dense|NumPy-only|wire-sp-oracle-v1|independent wire' \
  README.md \
  .scratch/archive/post-foundation-scientific-milestone/spec.md \
  .scratch/archive/post-foundation-scientific-milestone/issues/04-build-independent-wire-sp-oracle.md
```

Expected RED: issue 04 describes a “standalone NumPy dense” canonical oracle, the milestone wire contract calls the matched reference a NumPy dense oracle without distinguishing diagnostic mode, and no README requirement says that SciPy is needed for canonical oracle generation.

- [ ] **Step 2: Replace issue 04's old solver contract with the approved backend contract**

Change the opening `What to build` sentence to describe a standalone dense 8-band oracle rather than a NumPy-only canonical solver, and add this contract paragraph immediately after `**Status:** claimed`:

```markdown
**Approved eigensolver contract:** canonical 11²/21²/31² evidence uses
`scipy.linalg.eigh` with `subset_by_value` and `driver="evr"`; bounded
`--diagnostic` runs use full `numpy.linalg.eigh`. SciPy is imported lazily and
is required for canonical evidence; a missing SciPy installation is a hard
canonical failure, with `--diagnostic --eigensolver numpy` available for
bounded diagnostics. The implementation identity is `wire-sp-oracle-v2`; the
certificate schema remains `sp-wire-fixed-point-certificate-v1`.
```

Replace the bullet claiming an independent dense eigensolve with this exact wording, while keeping its charge and Poisson clauses:

```markdown
- [ ] Independently perform the dense eigensolve, charge integration, and two-dimensional Poisson solve without importing or calling the production Fortran solver or consuming its output; canonical eigensolves use SciPy `evr` value-range selection and diagnostics use full NumPy `eigh`.
```

Append to issue 04's final bullet that diagnostic iteration-cap output is not promotable and that canonical interval results require finite paired raw eigenpairs, deterministic stable pair sorting before QR/Rayleigh--Ritz, finite ascending normalized output, residual and orthogonality residuals at most `1e-8`, outward-rounded interval queries followed by exact inclusive filtering, and SciPy `evr` interval completeness.

- [ ] **Step 3: Amend the milestone spec without changing settled physics**

In `### Wire Schrödinger–Poisson contract`, replace the sentence ending “a geometry-matched NumPy dense oracle” with:

```markdown
Promotion requires an explicit converged profile, final potential change below tolerance, independent charge-neutrality and Poisson checks, grid/refinement evidence, and a geometry-matched independent wire oracle. The canonical oracle uses dense SciPy `eigh` value-range selection; full NumPy `eigh` is diagnostic-only.
```

Replace the oracle sentence in the same section with:

```markdown
- The independent oracle is a separate dense 8-band wire implementation with the same GaAs parameters, zero doping, 55 Å physical rectangle, cell-center coordinates, DD boundaries, FDorder-2 stencil, kpar quadrature, occupations, and fixed-point controls. It has its own eigensolve, charge integration, and 2-D Poisson solve; it may not import or call the production Fortran solver. Canonical 11²/21²/31² evidence uses `scipy.linalg.eigh` with `subset_by_value` and `driver="evr"`; bounded diagnostic runs use full `numpy.linalg.eigh`. The implementation identity is `wire-sp-oracle-v2`, while the machine-readable certificate schema remains exactly `sp-wire-fixed-point-certificate-v1`. Provenance records the backend, SciPy version when applicable, LAPACK driver, interval-selection method, and exact uniform-offset preflight reuse rule.
```

Update the wire testing-decision paragraph so the independent artifact is named `wire_sp_oracle_v1.json` with `oracle_version=wire-sp-oracle-v2`, the short contract test remains bounded and NumPy-capable, and the canonical certificate invocation is separately timed and explicitly SciPy-backed. Retain all existing candidate, charge, Poisson, refinement, geometry, and evidence gates verbatim.

- [ ] **Step 4: Document the contract amendment and check the diff**

Run:

```bash
rg -n -i 'canonical.*(scipy|NumPy)|diagnostic.*numpy|wire-sp-oracle-v2|sp-wire-fixed-point-certificate-v1|uniform-offset' \
  .scratch/archive/post-foundation-scientific-milestone/spec.md \
  .scratch/archive/post-foundation-scientific-milestone/issues/04-build-independent-wire-sp-oracle.md
git diff --check -- README.md \
  .scratch/archive/post-foundation-scientific-milestone/spec.md \
  .scratch/archive/post-foundation-scientific-milestone/issues/04-build-independent-wire-sp-oracle.md
```

Expected GREEN: the approved canonical/diagnostic distinction, `wire-sp-oracle-v2`, the unchanged certificate schema, lazy/missing-SciPy behavior, and uniform-offset rule are present; no whitespace errors are reported. Commit only these three documentation files:

```bash
git add README.md \
  .scratch/archive/post-foundation-scientific-milestone/spec.md \
  .scratch/archive/post-foundation-scientific-milestone/issues/04-build-independent-wire-sp-oracle.md
git commit -m "docs: amend wire oracle SciPy contract"
```

### Task 2: Add the lazy SciPy interval backend and strict numerical gates test-first

**Files:**

- Modify: `tests/integration/wire_sp_oracle.py:1-18, 328-337, 751-764, 767-797, 989-1104, 1341-1358, 1527-1535, 1582-1604`
- Modify: `tests/integration/test_wire_sp_oracle.py:4-15, 84-116` and add focused backend tests beside the existing numerical-contract cases

- [ ] **Step 1: Add bounded RED tests for backend routing, interval boundaries, and failure gates**

Import `patch` and `SimpleNamespace` in the test module, then add tests with these concrete behaviors:

```python
def test_numpy_backend_filters_full_eigh_and_includes_exact_window_edges(self) -> None:
    matrix = np.diag(np.array([-2.25, -1.75, 0.0, 5.5, 6.0], dtype=float)).astype(complex)
    values, vectors = oracle.dense_eigensolve(
        matrix, (-1.75, 5.5), backend="numpy"
    )
    np.testing.assert_allclose(values, [-1.75, 0.0, 5.5])
    self.assertEqual(vectors.shape, (5, 3))

def test_scipy_backend_uses_outward_value_range_and_evr(self) -> None:
    calls: list[dict[str, object]] = []

    def fake_eigh(matrix: np.ndarray, **kwargs: object) -> tuple[np.ndarray, np.ndarray]:
        calls.append(kwargs)
        return np.linalg.eigh(matrix)

    fake_linalg = SimpleNamespace(eigh=fake_eigh)
    matrix = np.diag(np.array([-1.75, 0.0, 5.5], dtype=float)).astype(complex)
    with patch.object(oracle.importlib, "import_module", return_value=fake_linalg):
        values, vectors = oracle.dense_eigensolve(
        matrix, (-1.75, 5.5), backend="scipy"
        )
    np.testing.assert_allclose(values, [-1.75, 0.0, 5.5])
    self.assertEqual(calls[0]["driver"], "evr")
    self.assertEqual(
        calls[0]["subset_by_value"],
        (np.nextafter(-1.75, -np.inf), np.nextafter(5.5, np.inf)),
    )
    self.assertEqual(vectors.shape, (3, 3))

def test_bad_residual_orthogonality_shape_and_order_fail_closed(self) -> None:
    matrix = np.diag(np.array([-1.0, 0.0, 1.0], dtype=float)).astype(complex)
    for values, vectors, message in (
        (np.array([0.0, -1.0]), np.eye(3, 2, dtype=complex), "ascending"),
        (np.array([-1.0, 0.0]), np.ones((3, 2), dtype=complex), "orthogonality"),
        (np.array([-1.0, 0.0]), np.eye(3, 1, dtype=complex), "shape"),
    ):
        with self.subTest(message=message), patch.object(
            oracle, "_eigh_backend", return_value=(values, vectors)
        ), self.assertRaisesRegex(ValueError, message):
            oracle.dense_eigensolve(matrix, (-1.0, 0.0), backend="scipy")

def test_missing_scipy_is_a_canonical_failure_and_numpy_never_imports_it(self) -> None:
    matrix = np.eye(3, dtype=complex)
    with patch.object(
        oracle.importlib, "import_module", side_effect=ModuleNotFoundError("scipy")
    ), self.assertRaisesRegex(
        RuntimeError, "SciPy is required for canonical wire evidence.*--diagnostic --eigensolver numpy"
    ):
        oracle.dense_eigensolve(matrix, (0.5, 1.5), backend="scipy")
    with patch.object(
        oracle.importlib, "import_module", side_effect=AssertionError("unexpected SciPy import")
    ):
        values, _ = oracle.dense_eigensolve(matrix, (0.5, 1.5), backend="numpy")
    self.assertEqual(values.size, 3)
```

The fake backend deliberately exercises the same strict checks as a real range solve. Add assertions that `resolve_eigensolver("auto", diagnostic=True) == "numpy"`, `resolve_eigensolver("auto", diagnostic=False) == "scipy"`, and canonical `run_oracle(config, diagnostic=False, eigensolver="numpy")` raises a message containing `canonical`. If the implementation uses a helper name other than `_eigh_backend`, patch the one private backend seam introduced in Step 2; do not weaken the assertions or import SciPy at test-module import time.

Run:

```bash
python3 -m unittest -v tests/integration/test_wire_sp_oracle.py
```

Expected RED: the current one-argument `dense_eigensolve` rejects `window`/`backend`, `importlib` and `resolve_eigensolver` do not exist, and the old NumPy-only solver/provenance cannot satisfy the new assertions.

- [ ] **Step 2: Implement one lazy backend seam with exact interval and eigenpair gates**

Add `import importlib` and set:

```python
ORACLE_VERSION = "wire-sp-oracle-v2"
EIGENPAIR_TOLERANCE = 1.0e-8
```

Define the backend seam and public helper with these signatures and rules:

```python
def resolve_eigensolver(requested: str, *, diagnostic: bool) -> str:
    if requested not in ("auto", "numpy", "scipy"):
        raise ValueError("eigensolver must be auto, numpy, or scipy")
    if requested == "auto":
        return "numpy" if diagnostic else "scipy"
    if requested == "numpy" and not diagnostic:
        raise ValueError("canonical wire evidence requires eigensolver=scipy")
    return requested

def _eigh_backend(matrix: np.ndarray, window: tuple[float, float], backend: str) -> tuple[np.ndarray, np.ndarray]:
    if backend == "numpy":
        return np.linalg.eigh(matrix)
    if backend != "scipy":
        raise ValueError(f"unknown wire eigensolver backend: {backend}")
    try:
        scipy_linalg = importlib.import_module("scipy.linalg")
    except (ImportError, ModuleNotFoundError) as exc:
        raise RuntimeError(
            "SciPy is required for canonical wire evidence; "
            "use --diagnostic --eigensolver numpy for bounded diagnostics"
        ) from exc
    lower, upper = window
    return scipy_linalg.eigh(
        matrix,
        subset_by_value=(np.nextafter(lower, -np.inf), np.nextafter(upper, np.inf)),
        driver="evr",
        check_finite=False,
    )

def dense_eigensolve(
    hamiltonian: np.ndarray, window: tuple[float, float], *, backend: str,
) -> tuple[np.ndarray, np.ndarray]:
    matrix = np.asarray(hamiltonian, dtype=complex)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1] or not np.all(np.isfinite(matrix)):
        raise ValueError("dense wire Hamiltonian must be finite and square")
    lower, upper = (float(window[0]), float(window[1]))
    if not np.isfinite(lower) or not np.isfinite(upper) or lower > upper:
        raise ValueError("wire eigensolver window is invalid")
    values, vectors = _eigh_backend(matrix, (lower, upper), backend)
    values, vectors = np.asarray(values, dtype=float), np.asarray(vectors, dtype=complex)
    if values.ndim != 1 or vectors.ndim != 2 or vectors.shape != (matrix.shape[0], values.size):
        raise ValueError("wire eigensolver returned shape mismatch")
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(vectors)):
        raise ValueError("wire eigensolver returned non-finite values")
    if np.any(np.diff(values) < 0.0):
        raise ValueError("wire eigensolver returned non-ascending values")
    if backend == "numpy":
        mask = (values >= lower) & (values <= upper)
        values, vectors = values[mask], vectors[:, mask]
    if np.any(values < lower) or np.any(values > upper):
        raise ValueError("wire eigensolver returned a value outside the inclusive window")
    if values.size:
        scale = max(1.0, float(np.linalg.norm(matrix, ord=np.inf)))
        residual = matrix @ vectors - vectors * values[None, :]
        if float(np.max(np.abs(residual))) / scale > EIGENPAIR_TOLERANCE:
            raise ValueError("wire eigensolver eigenpair residual exceeds 1e-8")
        orthogonality = vectors.conj().T @ vectors - np.eye(values.size, dtype=complex)
        if float(np.max(np.abs(orthogonality))) > EIGENPAIR_TOLERANCE:
            raise ValueError("wire eigensolver orthogonality residual exceeds 1e-8")
    return values, vectors
```

For SciPy, the outward-rounded `subset_by_value` call is the interval-completeness contract: `evr` returns the complete value range, and the exact inclusive filter is applied after return. For runtime `eigsh`, validate finite paired raw values/vectors, then stable-sort each pair by value and returned ordinal before QR/Rayleigh--Ritz; only the normalized/repaired output must be ascending. For NumPy, call full `numpy.linalg.eigh` first and then apply that same exact filter. Do not use guessed `k`, extremal-only selection, silent fallback, or a module-level SciPy import. A zero-state interval remains a valid helper result; `_spectrum_at` must retain its existing contextual “returned no states” failure.

Change `_spectrum_at` to:

```python
def _spectrum_at(
    grid_size: int, kpar: float, potential: np.ndarray, config: WireSPConfig,
    *, backend: str, window: tuple[float, float] | None = None,
) -> tuple[list[Candidate], list[Candidate]]:
    hamiltonian = assemble_hamiltonian(grid_size, kpar, potential, config)
    selected_window = config.candidate_window_eV if window is None else window
    energies, vectors = dense_eigensolve(hamiltonian, selected_window, backend=backend)
    if not energies.size:
        raise ValueError(
            f"wire candidate window returned no states at grid={grid_size}, kpar={kpar}"
        )
    candidates = classify_candidates(energies, vectors)
    return candidates, select_states(candidates, config.num_cb, config.num_vb)
```

Pass `backend` through `run_preflight`, `_grid_record`, and the final re-evaluation; do not alter the candidate window, manifold thresholds, selected twelve-state shape, charge equations, or nonuniform runtime potential path.

- [ ] **Step 3: Record backend provenance and expose the explicit CLI selector**

Extend `run_oracle` without removing existing arguments:

```python
def run_oracle(
    config: WireSPConfig | None = None, *, run_preflight: bool = True,
    diagnostic: bool = False, allow_expensive_canonical: bool = False,
    eigensolver: str = "auto",
) -> dict[str, object]:
```

Resolve the backend after the existing canonical grid/k-point/expensive guards and before the first preflight solve. Canonical mode must resolve to SciPy; diagnostic `auto` must resolve to NumPy. Import SciPy only when the resolved backend is SciPy, so a missing installation fails immediately with the canonical diagnostic, before a long run begins. Pass the resolved backend into every preflight and runtime solve.

Add this CLI argument and call wiring:

```python
parser.add_argument(
    "--eigensolver", choices=("auto", "numpy", "scipy"), default="auto",
    help="canonical auto/scipy interval solve or diagnostic numpy full solve",
)
result = run_oracle(
    config, diagnostic=args.diagnostic,
    allow_expensive_canonical=args.allow_expensive_canonical,
    eigensolver=args.eigensolver,
)
```

Set `solver` and `provenance` from the resolved backend. Keep all existing top-level keys and the `wire_sp_oracle_v1.json` filename. The expected solver object is:

```python
solver = {
    "eigensolve": (
        "SciPy dense Hermitian eigh (driver=evr, subset_by_value)"
        if backend == "scipy" else "NumPy dense Hermitian eigh"
    ),
    "charge": "independent envelope integration",
    "poisson": "dense 2-D Dirichlet solve",
}
```

The provenance object must include exactly the existing parameter/configuration hashes and formulas plus these backend fields:

```python
"backend": backend,
"scipy_version": (
    importlib.import_module("scipy").__version__ if backend == "scipy" else None
),
"lapack_driver": "evr" if backend == "scipy" else "numpy.linalg.eigh",
"interval_selection": (
    "scipy evr subset_by_value with nextafter bounds and exact inclusive filter"
    if backend == "scipy" else "numpy full eigh with exact inclusive filter"
),
```

Avoid importing `scipy` a second time at module load; obtain the version from the same lazy module loader or cache the loaded SciPy module within the current run. Update `_validate_provenance`, the dynamic solver validator, and `_diagnostic_payload` so the reader rejects a wrong backend, version, driver, interval method, or implementation identity while still accepting bounded diagnostic records without SciPy. The certificate schema remains exactly `sp-wire-fixed-point-certificate-v1`.

- [ ] **Step 4: Run the focused backend suite and commit the implementation seam**

Run:

```bash
python3 -m unittest -v tests/integration/test_wire_sp_oracle.py
python3 -m py_compile tests/integration/wire_sp_oracle.py tests/integration/test_wire_sp_oracle.py
```

Expected GREEN: all existing wire-oracle tests plus the new backend tests pass; exact `-1.75` and `5.5` values are retained; residual, orthogonality, shape, ordering, non-finite, missing-SciPy, canonical-NumPy, and lazy-import checks fail closed as specified; no SciPy import occurs for diagnostic NumPy tests. Do not run the canonical CLI here. Commit only the oracle and its focused test:

```bash
git add tests/integration/wire_sp_oracle.py tests/integration/test_wire_sp_oracle.py
git commit -m "test: add certified wire oracle eigensolver backend"
```

### Task 3: Reuse exact uniform-offset preflight spectra test-first

**Files:**

- Modify: `tests/integration/wire_sp_oracle.py:751-797, 989-1104, 1081-1094, 1189-1321`
- Modify: `tests/integration/test_wire_sp_oracle.py` (bounded synthetic preflight tests and provenance assertions)

- [ ] **Step 1: Add RED tests for one base solve per `(grid, kpar)` and exact direct-offset equivalence**

Add a synthetic diagonal Hamiltonian factory so the test remains small, complete, and independent of physical 3×3 manifold availability:

```python
def synthetic_wire_hamiltonian(
    grid_size: int, kpar: float, potential: np.ndarray,
    config: oracle.WireSPConfig,
) -> np.ndarray:
    dimension = 8 * grid_size * grid_size
    diagonal = np.full(dimension, 100.0, dtype=float)
    diagonal[:8] = -1.0
    first_cb = 6 * grid_size * grid_size
    diagonal[first_cb:first_cb + 4] = 1.0
    diagonal -= np.asarray(potential, dtype=float).reshape(-1).repeat(8)
    return np.diag(diagonal).astype(complex)
```

Add these tests, patching only the independent assembler and counting calls:

```python
def test_preflight_reuses_one_zero_potential_solve_per_kpar(self) -> None:
    config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
    with patch.object(
        oracle, "assemble_hamiltonian", side_effect=synthetic_wire_hamiltonian
    ) as assemble:
        result = oracle.run_preflight(config, 3, backend="numpy")
    self.assertEqual(assemble.call_count, config.kpar_points)
    self.assertEqual(
        len(result.returned_counts),
        len(config.preflight_offsets_eV) * config.kpar_points,
    )
    self.assertTrue(all(count == 12 for count in result.returned_counts))
    self.assertTrue(all(pair == (4, 8) for pair in result.manifold_counts))

def test_preflight_shifted_records_equal_direct_offset_solves(self) -> None:
    config = oracle.WireSPConfig(grid_sizes=(3,), kpar_points=3)
    with patch.object(
        oracle, "assemble_hamiltonian", side_effect=synthetic_wire_hamiltonian
    ):
        reused = oracle.run_preflight(config, 3, backend="numpy")
        direct_counts: list[int] = []
        direct_manifolds: list[tuple[int, int]] = []
        for offset in config.preflight_offsets_eV:
            for kpar in config.kpar_values:
                candidates, _ = oracle._spectrum_at(
                    3, float(kpar), np.full((3, 3), offset), config,
                    backend="numpy",
                )
                direct_counts.append(len(candidates))
                direct_manifolds.append((
                    sum(candidate.manifold == "cb" for candidate in candidates),
                    sum(candidate.manifold == "vb" for candidate in candidates),
                ))
    self.assertEqual(reused.returned_counts, tuple(direct_counts))
    self.assertEqual(reused.manifold_counts, tuple(direct_manifolds))
```

Add a provenance test using the existing small diagnostic payload that asserts `preflight_reuse` states `H(V)=H(0)-V*I`, base window `[-2.25, 6.0]` eV, and no reuse across kpar or nonuniform potentials. The direct comparison must remain offset-major, preserving all `-0.5`, `0.0`, and `+0.5` records.

Run:

```bash
python3 -m unittest -v tests/integration/test_wire_sp_oracle.py
```

Expected RED: the current `run_preflight` assembles/solves once for every offset and k point (the call count is `3 * 3`, not `3`), no base interval exists, and provenance has no reuse rule.

- [ ] **Step 2: Add the exact base-window shift path without broad caching**

Define the constant and narrow helper:

```python
PREFLIGHT_BASE_WINDOW_EV = (-2.0, 6.0)

def _preflight_candidates_from_base(
    base_values: np.ndarray, base_vectors: np.ndarray, offset_eV: float,
    config: WireSPConfig,
) -> list[Candidate]:
    shifted = np.asarray(base_values, dtype=float) - float(offset_eV)
    lower, upper = config.candidate_window_eV
    mask = (shifted >= lower) & (shifted <= upper)
    if not np.any(mask):
        raise ValueError("wire candidate window returned no states after uniform offset shift")
    return classify_candidates(shifted[mask], np.asarray(base_vectors)[:, mask])
```

Rewrite `run_preflight(config, grid_size, *, backend)` as follows while retaining its `PreflightResult` shape and `require_valid()` checks:

```python
def run_preflight(
    config: WireSPConfig, grid_size: int, *, backend: str,
) -> PreflightResult:
    kpoints = config.kpar_values
    counts: list[int] = []
    manifolds: list[tuple[int, int]] = []
    zero_potential = np.zeros((grid_size, grid_size), dtype=float)
    base_spectra: list[tuple[np.ndarray, np.ndarray]] = []
    for kpar in kpoints:
        hamiltonian = assemble_hamiltonian(
            grid_size, float(kpar), zero_potential, config
        )
        base_spectra.append(
            dense_eigensolve(hamiltonian, PREFLIGHT_BASE_WINDOW_EV, backend=backend)
        )
    for offset in config.preflight_offsets_eV:
        if offset < config.potential_bounds_eV[0] or offset > config.potential_bounds_eV[1]:
            raise PreflightFailure(
                grid_size=grid_size, offset_eV=float(offset), kpar_A_inv=None,
                cause=ValueError("wire preflight potential lies outside its certificate bound"),
            )
        for k_index, kpar in enumerate(kpoints):
            try:
                candidates = _preflight_candidates_from_base(
                    *base_spectra[k_index], float(offset), config
                )
            except ValueError as exc:
                raise PreflightFailure(
                    grid_size=grid_size, offset_eV=float(offset),
                    kpar_A_inv=float(kpar), cause=exc,
                ) from exc
            counts.append(len(candidates))
            manifolds.append((
                sum(candidate.manifold == "cb" for candidate in candidates),
                sum(candidate.manifold == "vb" for candidate in candidates),
            ))
    result = PreflightResult(
        grid_size=grid_size,
        offsets_eV=tuple(float(value) for value in config.preflight_offsets_eV),
        kpar_values_A_inv=tuple(float(value) for value in kpoints),
        returned_counts=tuple(counts),
        manifold_counts=tuple(manifolds),
    )
    result.require_valid()
    return result
```

Use `H(V)=H(0)-V*I` and `E(V)=E(0)-V` only for this uniform preflight. Do not cache across different `kpar` values, do not reuse for `_grid_record` runtime potentials, and do not change the imposed offset coverage. Add `PREFLIGHT_BASE_WINDOW_EV` and `preflight_reuse` to the provenance record, not to the certificate schema's top-level keys. The exact provenance value is:

```python
"preflight_reuse": {
    "rule": "H(V)=H(0)-V*I; E(V)=E(0)-V",
    "base_window_eV": [-2.25, 6.0],
    "offsets_eV": [-0.5, 0.0, 0.5],
    "scope": "one zero-potential solve per grid and k_parallel; no cross-kpar or nonuniform reuse",
},
```

Update the provenance reader's exact expected object and the diagnostic payload fixture. Keep `_preflight_dict`'s existing `offsets_eV`, `returned_counts`, `manifold_counts`, `maximum_returned_count`, and `capacity` fields so artifact consumers retain all three offset records and capacity claims. If `run_preflight_fn` remains the injection seam, give it `backend` as a keyword and pass that keyword from `run_oracle`; preserve its name for existing tests.

- [ ] **Step 3: Route only preflight through reuse and retain runtime gates**

Update `_grid_record` and `run_oracle` signatures consistently:

```python
_grid_record(config, grid_size, capacity, *, backend)

# Inside the existing runtime k_parallel loop:
candidates, chosen = _spectrum_at(
    grid_size, float(kpar), potential, config, backend=backend
)

def run_preflight_fn(
    config: WireSPConfig, grid_size: int, *, backend: str,
) -> PreflightResult:
    return run_preflight(config, grid_size, backend=backend)
```

The final fixed-point re-evaluation must call `_spectrum_at(grid_size, float(kpar), potential, config, backend=backend)` with the actual nonuniform `potential`; it must never consume the preflight base spectra. Preserve capacity failures with grid/iteration/kpar/count/capacity context, all potential-bound checks, candidate classification gates, charge/Poisson calculations, and diagnostic expected-rejection status.

Validate the new provenance shape in `_validate_provenance` and assert that a tampered `base_window_eV`, offset list, or scope is rejected. Add a test proving `assemble_hamiltonian(3, 0.0, np.full((3, 3), offset), config) - assemble_hamiltonian(3, 0.0, np.zeros((3, 3)), config)` equals `-offset * I`; this is the mathematical precondition for the cache, not permission to reuse a nonuniform solve.

- [ ] **Step 4: Verify reuse and commit the focused implementation**

Run:

```bash
python3 -m unittest -v tests/integration/test_wire_sp_oracle.py
python3 -m py_compile tests/integration/wire_sp_oracle.py tests/integration/test_wire_sp_oracle.py
```

Expected GREEN: the synthetic preflight makes exactly three dense solves for three k points, direct offset-major solves and reused results have identical counts/manifolds, all three offsets remain in the serialized record, capacity remains the upward-rounded 1.25 multiple with minimum 32, and runtime nonuniform potentials still solve independently. Do not run the canonical CLI yet. Commit only:

```bash
git add tests/integration/wire_sp_oracle.py tests/integration/test_wire_sp_oracle.py
git commit -m "perf: reuse uniform-offset wire preflight spectra"
```

### Task 4: Document the optional dependency, register the bounded test after collision release, and collect final evidence

**Files:**

- Modify: `README.md:21-30` (if the dependency paragraph was not completed in Task 1; keep the change in the documentation commit if possible)
- Modify: `tests/CMakeLists.txt` (one short contract-test registration, only after the concurrent test-name collision is released)
- Test/verify: `tests/integration/test_wire_sp_oracle.py`, `tests/integration/wire_sp_oracle.py`
- Evidence output: a temporary directory outside `/data/8bandkp-fdm`; do not add generated files to Git

- [ ] **Step 1: Add the existing-project dependency note, with no global dependency manager**

In the README requirements list, retain the current NumPy/PyYAML line and add this exact bullet:

```markdown
- SciPy is optional for the solver build and ordinary diagnostics; it is required only to generate canonical wire Schrödinger–Poisson oracle evidence (`scipy.linalg.eigh`, LAPACK `evr`, value-range selection). A missing SciPy installation must use `--diagnostic --eigensolver numpy` for bounded diagnostics and cannot produce canonical evidence.
```

Do not create `requirements.txt`, `pyproject.toml`, `environment.yml`, a CMake `find_package(Scipy)`, or a production runtime dependency. Run:

```bash
rg -n -i 'SciPy|scipy.linalg|canonical wire|diagnostic.*eigensolver' README.md
git diff --check -- README.md
```

Expected GREEN: the dependency scope is explicit and no new dependency-manager file exists. If Task 1 already committed this exact README bullet, verify it and leave README untouched in this task.

- [ ] **Step 2: Wait for the test-name collision to be released, then add only the short CTest registration**

Before editing `tests/CMakeLists.txt`, inspect the current registration and worktree so unrelated changes are preserved:

```bash
git status --short -- tests/CMakeLists.txt src/apps/main_optics.f90
rg -n 'verification_wire_sp_oracle_contract' tests/CMakeLists.txt
```

The registration is deferred until the concurrent certificate/CTest change that owns the colliding wire-oracle test name has landed or been removed. Proceed only when the `rg` command returns no existing registration and the release is visible in the current checkout. If the collision is still present, do not edit `tests/CMakeLists.txt`; record that the short test remains manually runnable and continue with Steps 3–4.

Once released, add exactly this bounded test next to the existing Python oracle contract registrations:

```cmake
add_test(
    NAME verification_wire_sp_oracle_contract
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_wire_sp_oracle.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    verification_wire_sp_oracle_contract
    PROPERTIES LABELS "verification" TIMEOUT 120
               ENVIRONMENT "OMP_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1;MKL_NUM_THREADS=1"
)
```

Do not register the full canonical oracle in CTest: it is an explicit long-running evidence operation, not a short contract test. Preserve any pre-existing hunk in `tests/CMakeLists.txt`, stage only the new registration, and verify there is one name:

```bash
cmake -S . -B build -G Ninja -DMKL_DIR="$MKLROOT/lib/cmake/mkl" -DBUILD_TESTING=ON
ctest --test-dir build -N | rg -n 'verification_wire_sp_oracle_contract'
```

Expected GREEN: configure succeeds and exactly one bounded `verification_wire_sp_oracle_contract` entry is listed. Commit the registration separately, only if it was actually added:

```bash
git add tests/CMakeLists.txt
git commit -m "test: register wire oracle contract check"
```

- [ ] **Step 3: Run fast verification without starting a canonical solve**

Run the focused checks and, if Task 4 Step 2 registered the test, the single CTest entry:

```bash
python3 -m py_compile tests/integration/wire_sp_oracle.py tests/integration/test_wire_sp_oracle.py
python3 -m unittest -v tests/integration/test_wire_sp_oracle.py
if ctest --test-dir build -N 2>/dev/null | rg -q 'verification_wire_sp_oracle_contract'; then
  ctest --test-dir build -R '^verification_wire_sp_oracle_contract$' --output-on-failure
fi
git diff --check
git status --short
```

Expected GREEN: Python compilation and all bounded tests pass; the optional CTest command passes if registered; no command has used `--allow-expensive-canonical`; the final status still contains only the pre-existing `src/apps/main_optics.f90` change plus intentional plan implementation commits. If CMake cannot configure because the required MKL/pFUnit environment is absent, report that limitation and retain the successful direct Python evidence.

- [ ] **Step 4: Perform the one explicit canonical SciPy preflight/evidence action last**

Capture the canonical action outside the repository. Do not use a repository-root `input.toml` or commit the generated JSON:

```bash
evidence_dir="$(mktemp -d /tmp/wire-sp-oracle-v2.XXXXXX)"
{
  date -Is
  python3 --version
  python3 -c 'import scipy; print("scipy=" + scipy.__version__)'
  python3 tests/integration/wire_sp_oracle.py \
    --output-dir "$evidence_dir" \
    --eigensolver scipy \
    --allow-expensive-canonical
  python3 - <<'PY' "$evidence_dir/wire_sp_oracle_v1.json"
import json
import sys
from pathlib import Path

path = Path(sys.argv[1])
payload = json.loads(path.read_text(encoding="utf-8"))
assert payload["schema"] == "sp-wire-fixed-point-certificate-v1"
assert payload["oracle_version"] == "wire-sp-oracle-v2"
assert payload["evidence_mode"] == "canonical"
assert payload["status"] == "converged"
assert payload["provenance"]["backend"] == "scipy"
assert payload["provenance"]["lapack_driver"] == "evr"
assert payload["provenance"]["preflight_reuse"]["base_window_eV"] == [-2.25, 6.0]
assert payload["preflight_window"]["grids"]
print("canonical schema/backend/status checks passed")
PY
} 2>&1 | tee "$evidence_dir/run.log"
printf 'evidence_dir=%s\n' "$evidence_dir"
```

Expected GREEN: the command exits zero, `wire_sp_oracle_v1.json` passes its own strict reader, status is `converged`, all canonical grids are present, provenance says SciPy/`evr`/`wire-sp-oracle-v2`, and the preflight record retains all three offsets while citing base window `[-2.25, 6.0]`. This is the only long-running operation in the plan. If it cannot complete because SciPy, memory, or runtime resources are unavailable, report the exact command, failure, environment, and the fact that canonical physical evidence remains unclaimed; never substitute a diagnostic NumPy result.

- [ ] **Step 5: Final self-review and handoff check**

Review the approved design section by section against the plan:

```bash
rg -n -e 'T[B]D' -e 'T[O]DO' -e 'implement l[a]ter' -e 'f[i]ll in' \
  -e 'a[p]propriate' -e 'similar to T[a]sk' -e 'write tests f[o]r' \
  docs/superpowers/plans/archive/2026-08-30-wire-oracle-scipy.md
rg -n '\.\.\.' docs/superpowers/plans/archive/2026-08-30-wire-oracle-scipy.md
rg -n 'dense_eigensolve\(|resolve_eigensolver\(|run_preflight\(|run_preflight_fn\(|_grid_record\(' \
  docs/superpowers/plans/archive/2026-08-30-wire-oracle-scipy.md
git diff --check
```

Expected GREEN: the placeholder scan prints no matches; every later call uses the signatures defined in Task 2/3; the plan covers lazy dependency behavior, canonical/diagnostic routing, `evr` interval completeness and `nextafter` bounds, all five strict eigenpair/window gates, `wire-sp-oracle-v2` provenance, exact uniform-offset reuse and its exclusions, dependency documentation, deferred minimal CTest registration, fast checks, and one final canonical evidence action. Before handoff, run `git status --short` and `git diff --stat` to confirm unrelated optics edits remain unstaged and untouched.
