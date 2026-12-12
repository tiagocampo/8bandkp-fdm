#!/usr/bin/env python3
"""Validate the applied lecture evidence ledger and its assets."""

from __future__ import annotations

import re
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
LEDGER = ROOT / "docs" / "lecture" / "evidence" / "applied-bandstructure.md"
CHAPTERS = tuple(ROOT / "docs" / "lecture" / name for name in (
    "07-self-consistent-sp.md", "08-quantum-wire.md",
    "09-numerical-methods.md", "10-qcse.md", "11-convergence.md",
    "12-extending-the-code.md",
))
SCRIPTS = tuple(ROOT / "scripts" / name for name in (
    "lecture_07_scsp.py", "lecture_08_wire.py", "lecture_09_numerical.py",
    "lecture_10_qcse.py", "lecture_11_convergence.py",
    "lecture_12_extending.py",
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
            raise AssertionError(
                f"ledger row has {len(cells)} cells, expected {len(header)}: {line}"
            )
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
    assert {row["chapter"] for row in rows} == {"07", "08", "09", "10", "11", "12"}

    ids = set()
    for row in rows:
        assert row["id"] not in ids, f"duplicate evidence id: {row['id']}"
        ids.add(row["id"])
        assert row["status"] in STATUSES, f"invalid status for {row['id']}: {row['status']}"
        for field in REQUIRED:
            assert row[field] not in {"", "-"}, f"missing {field} for {row['id']}"
        for field in PATH_FIELDS:
            for token in path_tokens(row[field]):
                assert (ROOT / token).is_file(), (
                    f"missing {field} asset for {row['id']}: {token}"
                )
        if row["status"] in {"numerically certified", "physically validated"}:
            assert row["runner"] != "illustrative", f"certified row has no runner: {row['id']}"
            assert row["physical_reference"] != "none", (
                f"certified row lacks reference: {row['id']}"
            )

    for chapter in CHAPTERS:
        text = chapter.read_text(encoding="utf-8")
        for match in re.finditer(r"!\[[^]]*\]\(([^)]+)\)", text):
            image = (chapter.parent / match.group(1)).resolve()
            assert image.is_file(), f"lecture image link points to missing file: {match.group(1)}"

    chapter_text = "\n".join(path.read_text(encoding="utf-8") for path in CHAPTERS)
    for script in SCRIPTS:
        assert script.is_file(), f"missing lecture script: {script}"
        assert script.name in chapter_text or script.stem in chapter_text, (
            f"chapter docs do not mention {script.name}"
        )
        source = script.read_text(encoding="utf-8")
        assert re.search(r"^EVIDENCE_IDS\s*=", source, re.MULTILINE), (
            f"script lacks EVIDENCE_IDS metadata: {script.name}"
        )
        declared_ids = set(re.findall(r'"(A\d{2}-[A-Z0-9-]+)"', source))
        assert declared_ids and declared_ids <= ids, (
            f"script declares unknown evidence IDs: {script.name}"
        )
        assert any(script.name in row["notes"] for row in rows), (
            f"no ledger row records {script.name}"
        )

    print(f"PASS: {len(rows)} applied lecture evidence rows and assets are classified")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except AssertionError as exc:
        print(f"FAIL: {exc}", file=sys.stderr)
        raise SystemExit(1)
