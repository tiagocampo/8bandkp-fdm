# Foundational Band-Structure Lecture Evidence Audit Implementation Plan

> Status: complete — archived 2026-08-23.

> Closeout note: unchecked boxes below are the original plan template, not open tasks. The ledger, chapter/script annotations, asset checks, and acceptance gate are present in the repository; remaining scientific-certification gaps are catalogued by `docs/project-physics-performance-audit-2026-08-23.md`.

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make Chapters 00–04 cite only classified, provenance-backed band-structure evidence and add a fast regression gate for the audit metadata.

**Architecture:** Keep the existing lecture runners and physics verifiers as the numerical authorities. Add one Markdown ledger that maps claim clusters to those authorities, update the five chapters/scripts to use the ledger, remove broken figure links, and add a dependency-free Python checker for ledger completeness and asset existence.

**Tech Stack:** Markdown, Python 3 standard library, CTest/CMake, existing Fortran executables and integration verifiers.

---

## File map

- Create: `docs/lecture/evidence/foundational-bandstructure.md` — the single human-readable ledger for Chapters 00–04.
- Create: `tests/integration/test_foundational_lecture_evidence.py` — parses the ledger and checks provenance, chapter/script coverage, and image assets.
- Modify: `docs/lecture/00-quickstart.md` through `docs/lecture/04-strain.md` — add evidence callouts and remove stale image references.
- Modify: `scripts/lecture_00_quickstart.py` through `scripts/lecture_04_strain.py` — record ledger IDs and distinguish illustrative demos from certification runners in module documentation.
- Modify: `tests/CMakeLists.txt` — register the short acceptance-gate test.
- Modify at close-out: `.scratch/gfactor-velocity-certification/issues/14-foundational-bandstructure-lecture-evidence-audit.md` and `.scratch/gfactor-velocity-certification/map.md` — record the resolved ticket and evidence pointer.

### Task 1: Add the failing ledger audit

**Files:**

- Create: `tests/integration/test_foundational_lecture_evidence.py`

- [ ] **Step 1: Write the failing test**

Create the checker with only Python standard-library imports. It must parse a
pipe-delimited table headed by these exact columns:

```text
id | chapter | section | claim | status | executable | runner | config | confinement | material | k_point_or_sweep | backend | representation | artifact | physical_reference | notes
```

Use this implementation:

```python
#!/usr/bin/env python3
"""Validate the foundational lecture evidence ledger and its assets."""

from __future__ import annotations

import re
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
LEDGER = ROOT / "docs" / "lecture" / "evidence" / "foundational-bandstructure.md"
CHAPTERS = tuple(ROOT / "docs" / "lecture" / name for name in (
    "00-quickstart.md", "01-bulk-band-structure.md", "02-quantum-well.md",
    "03-wavefunctions.md", "04-strain.md",
))
SCRIPTS = tuple(ROOT / "scripts" / name for name in (
    "lecture_00_quickstart.py", "lecture_01_bulk.py", "lecture_02_qw.py",
    "lecture_03_wavefunctions.py", "lecture_04_strain.py",
))
STATUSES = {
    "numerically certified", "physically validated", "benchmark-only",
    "expected-rejection", "illustrative",
}
REQUIRED = (
    "id", "chapter", "section", "claim", "status", "executable", "runner",
    "config", "confinement", "material", "k_point_or_sweep", "backend",
    "representation", "artifact", "physical_reference", "notes",
)
PATH_FIELDS = ("runner", "config", "artifact")


def parse_rows(text: str) -> list[dict[str, str]]:
    """Parse non-separator Markdown table rows from the ledger."""
    lines = [line.strip() for line in text.splitlines() if line.strip().startswith("|")]
    if not lines:
        return []
    header = [cell.strip() for cell in lines[0].strip("|").split("|")]
    rows = []
    for line in lines[2:]:
        cells = [cell.strip() for cell in line.strip("|").split("|")]
        if len(cells) != len(header):
            raise AssertionError(f"ledger row has {len(cells)} cells, expected {len(header)}: {line}")
        rows.append(dict(zip(header, cells)))
    return rows


def path_tokens(value: str):
    for token in value.split(";"):
        token = token.strip()
        if token and not token.startswith("runtime:"):
            yield token


def main() -> int:
    assert LEDGER.is_file(), f"missing evidence ledger: {LEDGER}"
    rows = parse_rows(LEDGER.read_text(encoding="utf-8"))
    assert rows, "evidence ledger contains no rows"
    assert set(rows[0]) == set(REQUIRED), "ledger columns do not match the contract"
    assert {row["chapter"] for row in rows} == {"00", "01", "02", "03", "04"}

    ids = set()
    for row in rows:
        assert row["id"] not in ids, f"duplicate evidence id: {row['id']}"
        ids.add(row["id"])
        assert row["status"] in STATUSES, f"invalid status for {row['id']}: {row['status']}"
        for field in REQUIRED:
            assert row[field] not in {"", "-"}, f"missing {field} for {row['id']}"
        for field in PATH_FIELDS:
            for token in path_tokens(row[field]):
                assert (ROOT / token).is_file(), f"missing {field} asset for {row['id']}: {token}"
        if row["status"] in {"numerically certified", "physically validated"}:
            assert row["runner"] != "illustrative", f"certified row has no runner: {row['id']}"
            assert row["physical_reference"] != "none", f"certified row lacks reference: {row['id']}"

    chapter_text = "\n".join(path.read_text(encoding="utf-8") for path in CHAPTERS)
    for chapter in CHAPTERS:
        for match in re.finditer(r"!\[[^]]*\]\(([^)]+)\)", chapter.read_text(encoding="utf-8")):
            image = (chapter.parent / match.group(1)).resolve()
            assert image.is_file(), f"lecture image link points to missing file: {match.group(1)}"

    for script in SCRIPTS:
        assert script.is_file(), f"missing lecture script: {script}"
        assert script.name in chapter_text or script.stem in chapter_text, (
            f"chapter docs do not mention {script.name}"
        )
        assert any(script.name in row["notes"] for row in rows), (
            f"no ledger row records {script.name}"
        )

    print(f"PASS: {len(rows)} foundational lecture evidence rows and assets are classified")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except AssertionError as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        raise SystemExit(1)
```

The test intentionally fails now because the ledger does not exist.

- [ ] **Step 2: Run the test to verify the expected red state**

Run:

```bash
python3 tests/integration/test_foundational_lecture_evidence.py
```

Expected: `FAIL: missing evidence ledger`.

- [ ] **Step 3: Commit the red test**

```bash
git add tests/integration/test_foundational_lecture_evidence.py
git commit -m "test: add foundational lecture evidence audit"
```

### Task 2: Add the evidence ledger and turn the audit green

**Files:**

- Create: `docs/lecture/evidence/foundational-bandstructure.md`
- Modify: `tests/integration/test_foundational_lecture_evidence.py` only if the test exposes a parser defect.

- [ ] **Step 1: Write the ledger rows**

Add the exact table contract used by Task 1 and these claim IDs. Keep every
path repository-relative and use an explicit `runtime:output/eigenvalues.dat` token only for temporary executable
outputs. The listed rows are the complete audit scope:

```text
F00-GAMMA, F00-DISPERSION,
F01-GAMMA, F01-MASS, F01-DIRECTIONS, F01-STRAIN, F01-DECOMPOSITION,
F01-INAS, F01-NEXTNANO,
F02-SUBBANDS, F02-ANTICROSSING, F02-DISPERSION, F02-OPTICS, F02-PROFILE,
F03-CHARACTER, F03-NORMALIZATION,
F04-BULK, F04-QW, F04-PLOT
```

Use these classification decisions:

- `F00-GAMMA`: numerically certified, `verify_8band_rung1_bulk_k0.py`,
  `bulk_gaas_k0.toml`, Vurgaftman reference.
- `F00-DISPERSION`: illustrative, `lecture_00_quickstart.py`,
  `bulk_gaas_kx_dispersion.toml`; do not present the demo plot as a proof.
- `F01-GAMMA`: numerically certified with Vurgaftman/Winkler parameter
  reference, `verify_8band_rung1_bulk_k0.py` and the five bulk k=0 configs.
- `F01-MASS`: numerically certified with kdotpy comparison, `verify_8band_rung2_dispersion.py`,
  `bulk_gaas_kx_dispersion.toml`.
- `F01-DIRECTIONS`: benchmark-only, `lecture_01_bulk.py`,
  `bulk_gaas_kxky.toml`; no independent directional certification is claimed.
- `F01-STRAIN`: physically validated, `verify_strain_rung5_bulk.py`,
  `bulk_gaas_strained.toml`, analytical Bir–Pikus reference.
- `F01-DECOMPOSITION`: numerically certified, `verify_8band_rung1_bulk_k0.py`,
  `bulk_gaas_k0.toml`, normalized band-character output.
- `F01-INAS`: numerically certified with Vurgaftman reference,
  `verify_8band_rung1_bulk_k0.py`, `bulk_inas_k0.toml`.
- `F01-NEXTNANO`: benchmark-only, `lecture_01_bulk.py`; external comparison
  is retained as context and not treated as an automated proof.
- `F02-SUBBANDS`: numerically certified with the accepted GaAs/AlGaAs
  benchmark, `verify_8band_rung3_qw.py`, `qw_gaas_algaas.toml`.
- `F02-ANTICROSSING`: benchmark-only, `lecture_02_qw.py`,
  `qw_gaas_algaas_double_qw.toml`.
- `F02-DISPERSION`: benchmark-only, `lecture_02_qw.py`,
  `qw_gaas_algaas.toml`; no universal confined-band claim.
- `F02-OPTICS`: illustrative, `lecture_02_qw.py`,
  `qw_gaas_algaas_optics.toml`; optical certification belongs to Chapter 06.
- `F02-PROFILE`: illustrative, `lecture_02_qw.py`, `qw_gaas_algaas.toml`.
- `F03-CHARACTER`: numerically certified, `verify_qw_state_character.py`,
  `qw_gaas_algaas.toml`.
- `F03-NORMALIZATION`: numerically certified, `verify_qw_state_character.py`,
  `qw_gaas_algaas.toml`, Euclidean normalization tolerance.
- `F04-BULK`: physically validated, `verify_strain_rung5_bulk.py`,
  `bulk_gaas_strained.toml`, analytical Bir–Pikus formula.
- `F04-QW`: numerically certified, `verify_strain_rung6_qw.py`,
  `qw_inas_gaas_strained.toml`; retain its qualitative status where the
  lecture text currently overstates a quantitative oracle.
- `F04-PLOT`: illustrative derived visualization from `F04-BULK` and `F04-QW`,
  `lecture_04_strain.py`; it is never the validation itself.
```

For each row, fill all required columns with the exact executable
(`bandStructure`), runner path, config path(s), confinement, material,
k-point/sweep, backend (`DENSE-LAPACK` or `script-check`), representation
(`dense` or `text-output`), generated artifact, physical reference, and a note
containing the owning lecture script name. Use the five generated lecture
images that actually exist as artifacts:
`lecture_00_quickstart.png`, `lecture_01_bulk_dispersion.png`,
`lecture_02_qw_subbands.png`, `lecture_03_wavefunctions.png`, and
`lecture_04_strain_shifts.png`.

- [ ] **Step 2: Run the audit to verify green**

Run:

```bash
python3 tests/integration/test_foundational_lecture_evidence.py
```

Expected: `PASS: 19 foundational lecture evidence rows and assets are classified`.

- [ ] **Step 3: Commit the ledger**

```bash
git add docs/lecture/evidence/foundational-bandstructure.md
git commit -m "docs: classify foundational lecture evidence"
```

### Task 3: Reconcile Chapters 00 and 01

**Files:**

- Modify: `docs/lecture/00-quickstart.md`
- Modify: `docs/lecture/01-bulk-band-structure.md`

- [ ] **Step 1: Add evidence callouts**

Immediately before each chapter's `Code-Output Anchors` section, add:

```markdown
### Evidence status

The Gamma-point anchors are `F00-GAMMA` / `F01-GAMMA`: numerically certified
by the repository bulk k=0 verifier and physically referenced to the named
material parameter source. The quickstart dispersion is `F00-DISPERSION`
(illustrative); the directional/warping examples are `F01-DIRECTIONS`
(benchmark-only). A lecture script completing or producing a plot does not
upgrade either status. A failed cardinality, normalization, or finite-output
gate is a hard stop for the corresponding claim.

See [the foundational evidence ledger](evidence/foundational-bandstructure.md)
for the runner, configuration, backend, representation, and artifact.
```

In Chapter 01, add separate short callouts under the strain, decomposition,
InAs, and nextnano example headings that link `F01-STRAIN`,
`F01-DECOMPOSITION`, `F01-INAS`, and `F01-NEXTNANO`. State explicitly that
nextnano is benchmark context, not an automated certification source.

- [ ] **Step 2: Remove stale Chapter 00/01 images**

Delete the Markdown image links whose targets are absent from
`docs/lecture/figures/`: `bulk_gaas_bands.png`, `bulk_gaas_bands_110.png`,
`bulk_gaas_warping.png`, `bulk_gaas_strained_bands.png`,
`bulk_gaas_strain_comparison.png`, `bulk_gaas_parts.png`,
`bulk_gaas_parts_vs_k.png`, and `bulk_inas_bands.png`. Retain the generated
`lecture_00_quickstart.png` and `lecture_01_bulk_dispersion.png` links and
label them as derived illustrations sourced from their ledger rows.

- [ ] **Step 3: Run the metadata test and commit**

```bash
python3 tests/integration/test_foundational_lecture_evidence.py
git add docs/lecture/00-quickstart.md docs/lecture/01-bulk-band-structure.md
git commit -m "docs: audit quickstart and bulk lecture evidence"
```

Expected: the audit remains green and reports no missing image links.

### Task 4: Reconcile Chapters 02 and 03

**Files:**

- Modify: `docs/lecture/02-quantum-well.md`
- Modify: `docs/lecture/03-wavefunctions.md`

- [ ] **Step 1: Add status callouts**

Mark the QW claims as follows: `F02-SUBBANDS` is numerically certified with
its named benchmark; `F02-ANTICROSSING`, `F02-DISPERSION`, and `F02-PROFILE`
are benchmark-only or illustrative; `F02-OPTICS` is explicitly owned by the
later optical certification effort. Mark `F03-CHARACTER` and
`F03-NORMALIZATION` numerically certified, with the character threshold,
normalization tolerance, config, and runner linked from the ledger.

Use this warning next to the existing Chapter 02 optical table:

```markdown
> Evidence boundary: this optical table is `F02-OPTICS` and remains
> illustrative until the Chapter 06 optical certification effort accepts its
> operator, normalization, and accumulation evidence. It is not a
> band-structure validation result.
```

- [ ] **Step 2: Remove stale Chapter 02/03 images**

Delete missing image links for `qw_dispersion_gaas_algaas.png`,
`qw_optical_matrix_elements.png`, `qw_potential_profile_gaas.png`,
`qw_dispersion_broken_gap.png`, `double_qw_potential_profile.png`,
`double_qw_anticrossing.png`, `qw_potential_profile.png`,
`qw_alsbw_gasbw_inasw_bands.png`, `qw_parts_gaas.png`,
`cb_parts_evolution.png`, `eigenvector_block_structure.png`,
`double_qw_wavefunctions.png`, `vb_hh_lh_mixing.png`, `perband_density.png`,
`qw_wavefunctions_gaas.png`, `qcse_stark_shift.png`, `qw_parts.png`, and
`qw_wavefunctions.png`. Retain only `lecture_02_qw_subbands.png` and
`lecture_03_wavefunctions.png`, labelled as derived artifacts.

- [ ] **Step 3: Run the metadata test and commit**

```bash
python3 tests/integration/test_foundational_lecture_evidence.py
git add docs/lecture/02-quantum-well.md docs/lecture/03-wavefunctions.md
git commit -m "docs: audit quantum well and wavefunction evidence"
```

### Task 5: Reconcile Chapter 04 and script provenance

**Files:**

- Modify: `docs/lecture/04-strain.md`
- Modify: `scripts/lecture_00_quickstart.py`
- Modify: `scripts/lecture_01_bulk.py`
- Modify: `scripts/lecture_02_qw.py`
- Modify: `scripts/lecture_03_wavefunctions.py`
- Modify: `scripts/lecture_04_strain.py`

- [ ] **Step 1: Add Chapter 04 status callouts**

Mark the analytical bulk strain result `F04-BULK` physically validated, the
strained QW result `F04-QW` numerically certified with its limited qualitative
scope, and the overlay `F04-PLOT` illustrative. Add a warning that a failed
strain residual, ordering, or QW split gate blocks the claim and routes to the
strain verifier. Remove all missing Chapter 04 image links, including
`wire_strain_tensor.png`, `strained_ingaas_qw_band_edges.png`,
`qw_strained_band_edges.png`, `wire_strain_2d.png`, `strain_biaxial_tensor.png`,
`bir_pikus_band_shifts.png`, `bulk_gaas_strained_bands.png`,
`strained_unit_cell.png`, `strain_lattice_mismatch.png`,
`hh_lh_splitting_vs_mismatch.png`, `qw_strained_bands.png`,
`bulk_gaas_strain_comparison.png`, and `hh_lh_ordering.png`. Retain only
`lecture_04_strain_shifts.png` as a derived artifact.

- [ ] **Step 2: Add ledger IDs to the five script docstrings**

Append one sentence to each module docstring:

```text
Evidence ledger: F00-GAMMA/F00-DISPERSION.
Evidence ledger: F01-GAMMA/F01-MASS/F01-DIRECTIONS/F01-STRAIN/F01-DECOMPOSITION/F01-INAS/F01-NEXTNANO.
Evidence ledger: F02-SUBBANDS/F02-ANTICROSSING/F02-DISPERSION/F02-OPTICS/F02-PROFILE.
Evidence ledger: F03-CHARACTER/F03-NORMALIZATION.
Evidence ledger: F04-BULK/F04-QW/F04-PLOT.
```

Also state in each docstring that nonzero exit status is the hard stop for
that script's validation claims and that generated plots are derived
illustrations, not evidence by themselves. Do not add a shared helper or a
new runtime dependency.

- [ ] **Step 3: Run each script's syntax check and commit**

```bash
python3 -m py_compile scripts/lecture_00_quickstart.py scripts/lecture_01_bulk.py scripts/lecture_02_qw.py scripts/lecture_03_wavefunctions.py scripts/lecture_04_strain.py
python3 tests/integration/test_foundational_lecture_evidence.py
git add docs/lecture/04-strain.md scripts/lecture_00_quickstart.py scripts/lecture_01_bulk.py scripts/lecture_02_qw.py scripts/lecture_03_wavefunctions.py scripts/lecture_04_strain.py
git commit -m "docs: label foundational lecture runner evidence"
```

### Task 6: Register the acceptance gate

**Files:**

- Modify: `tests/CMakeLists.txt`

- [ ] **Step 1: Add the CTest entry beside the existing Lecture 05 gate**

Insert:

```cmake
add_test(
    NAME lecture_foundational_evidence_audit
    COMMAND python3 ${CMAKE_CURRENT_SOURCE_DIR}/integration/test_foundational_lecture_evidence.py
    WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
)
set_tests_properties(
    lecture_foundational_evidence_audit
    PROPERTIES LABELS "regression;acceptance-gate" TIMEOUT 30
)
```

- [ ] **Step 2: Configure and run the focused gate**

```bash
cmake -G Ninja -B build -DMKL_DIR=$MKLROOT/lib/cmake/mkl -DBUILD_TESTING=ON
cmake --build build
ctest --test-dir build -R lecture_foundational_evidence_audit --output-on-failure
```

Expected: CTest reports `lecture_foundational_evidence_audit` as Passed with exit code 0.

- [ ] **Step 3: Commit the registration**

```bash
git add tests/CMakeLists.txt
git commit -m "test: register foundational lecture evidence gate"
```

### Task 7: Run the evidence ladder and close the ticket

**Files:**

- Modify: `.scratch/gfactor-velocity-certification/issues/14-foundational-bandstructure-lecture-evidence-audit.md`
- Modify: `.scratch/gfactor-velocity-certification/map.md`

- [ ] **Step 1: Run the focused evidence checks**

Run the new gate and the existing authoritative runners:

```bash
ctest --test-dir build -R lecture_foundational_evidence_audit --output-on-failure
python3 tests/integration/verify_8band_rung1_bulk_k0.py build .
python3 tests/integration/verify_8band_rung2_dispersion.py build .
python3 tests/integration/verify_8band_rung3_qw.py build .
ctest --test-dir build -R regression_qw_character_and_output_dir --output-on-failure
python3 tests/integration/verify_strain_rung5_bulk.py build .
python3 tests/integration/verify_strain_rung6_qw.py build .
```

Run each lecture script only when its configured build prerequisites are
available. A nonzero script exit is recorded as failed evidence, never hidden
by a generated figure.

- [ ] **Step 2: Update the ticket and map with evidence**

Append an `## Answer` section to ticket 14 listing the ledger path, the five
retained generated artifacts, the removed stale-link categories, the CTest
name, and the exact focused verification results. Change `Status: claimed` to
`Status: resolved`. Add a Decisions-so-far bullet in `map.md` linking to
ticket 14 and the ledger, then state that ticket 15 remains the next frontier.

- [ ] **Step 3: Review the final diff and commit the close-out**

```bash
git diff --check
git status --short
git add .scratch/gfactor-velocity-certification/issues/14-foundational-bandstructure-lecture-evidence-audit.md .scratch/gfactor-velocity-certification/map.md
git commit -m "docs: resolve foundational lecture evidence audit"
```

Expected: only the ticket/map close-out files are staged in this step; the
pre-existing unrelated worktree changes remain untouched.

## Plan self-review

- Every requirement in the approved design has a task: ledger and tiers (Task
  2), provenance and artifact checks (Tasks 1–2), stale-link cleanup (Tasks
  3–5), hard-stop ownership and runner metadata (Task 5), CTest registration
  (Task 6), and authoritative verification/closure (Task 7).
- The test has no third-party imports, no new abstraction, and no automatic
  natural-language parser.
- The only `runtime:` path exception is explicit temporary executable output;
  repository-backed runners, configs, and retained figures are checked as
  real files.
- Chapter 05/06 ownership is preserved: Chapter 02 optical material is marked
  illustrative and routed to the existing Chapter 06 effort.
