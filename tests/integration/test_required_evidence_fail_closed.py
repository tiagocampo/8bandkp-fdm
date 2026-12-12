#!/usr/bin/env python3
"""Meta-tests for required verification prerequisites and evidence gates."""

from __future__ import annotations

import ast
import stat
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
VERIFY_DIR = ROOT / "tests" / "integration"

REQUIRED_VERIFIERS = (
    ("verify_qw_sparse_solver.py", "bandStructure"),
    ("verify_qw_gfactor_dense_feast.py", "gfactorCalculation"),
    ("verify_qw_optics_dense_feast.py", "opticalProperties"),
    ("verify_landau_dense_feast.py", "bandStructure"),
    ("verify_qw_bandstructure_dense_feast.py", "bandStructure"),
    ("verify_dense_sparse_all_geometries.py", "bandStructure"),
    ("verify_solver_defaults.py", "bandStructure"),
)


def run_script(script: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(script), *args],
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=False,
    )


def make_fake_bandstructure(build_dir: Path, *, empty_parts: bool = False) -> None:
    exe = build_dir / "src" / "bandStructure"
    exe.parent.mkdir(parents=True, exist_ok=True)
    parts = ": > output/parts.dat\n" if empty_parts else ""
    exe.write_text(
        "#!/bin/sh\n"
        "mkdir -p output\n"
        "printf '%s\\n' '0 -0.81 -0.81 0 0 0 0 1.42 1.42' > output/eigenvalues.dat\n"
        + parts,
        encoding="utf-8",
    )
    exe.chmod(exe.stat().st_mode | stat.S_IXUSR)


def make_bulk_configs(source_dir: Path) -> None:
    config_dir = source_dir / "tests" / "regression" / "configs"
    config_dir.mkdir(parents=True, exist_ok=True)
    for material in ("gaas", "inas", "insb", "gasb", "gasbw"):
        (config_dir / f"bulk_{material}_k0.toml").write_text(
            "confinement = \"bulk\"\n", encoding="utf-8"
        )


def test_required_verifiers_fail_for_empty_build() -> None:
    with tempfile.TemporaryDirectory(prefix="required_evidence_empty_") as empty:
        for filename, executable in REQUIRED_VERIFIERS:
            result = run_script(VERIFY_DIR / filename, empty, ROOT)
            output = result.stdout + result.stderr
            assert result.returncode != 0, f"{filename} passed with no build:\n{output}"
            assert executable in output, f"{filename} omitted missing executable:\n{output}"


def test_rung1_missing_configs_and_parts_fail() -> None:
    with tempfile.TemporaryDirectory(prefix="required_evidence_rung1_") as work:
        root = Path(work)
        build = root / "build"
        source = root / "source"
        make_fake_bandstructure(build)

        missing_configs = run_script(
            VERIFY_DIR / "verify_8band_rung1_bulk_k0.py", build, source
        )
        missing_output = missing_configs.stdout + missing_configs.stderr
        assert missing_configs.returncode != 0, missing_output
        assert "config not found" in missing_output, missing_output

        make_bulk_configs(source)
        missing_parts = run_script(
            VERIFY_DIR / "verify_8band_rung1_bulk_k0.py", build, source
        )
        missing_parts_output = missing_parts.stdout + missing_parts.stderr
        assert missing_parts.returncode != 0, missing_parts_output
        assert "parts.dat" in missing_parts_output, missing_parts_output

        make_fake_bandstructure(build, empty_parts=True)
        empty_parts = run_script(
            VERIFY_DIR / "verify_8band_rung1_bulk_k0.py", build, source
        )
        empty_parts_output = empty_parts.stdout + empty_parts.stderr
        assert empty_parts.returncode != 0, empty_parts_output
        assert "parts.dat" in empty_parts_output, empty_parts_output


def test_lecture08_required_parity_fixtures_fail() -> None:
    script = ROOT / "scripts" / "lecture_08_wire.py"
    with tempfile.TemporaryDirectory(prefix="required_evidence_wire_") as work:
        config_dir = Path(work)
        common = f"""
import importlib.util
import numpy as np
from pathlib import Path
spec = importlib.util.spec_from_file_location('lecture08', {str(script)!r})
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
module.CONFIGS_DIR = Path({str(config_dir)!r})
module.test_gaas_21x21_wire = lambda: (
    True, np.array([0.0]), np.zeros((1, 1)), 1, 1, 8
)
module.test_inas_rectangle_wire = lambda: True
module.plot_wire_subbands = lambda *args, **kwargs: None
try:
    module.main()
except SystemExit as exc:
    rc = exc.code
else:
    rc = 0
assert rc != 0, f'expected lecture08 main to fail, got {{rc!r}}'
"""
        result = subprocess.run(
            [sys.executable, "-c", common], cwd=ROOT, text=True,
            capture_output=True, check=False,
        )
        output = result.stdout + result.stderr
        assert result.returncode == 0, output
        assert "ERROR" in output and "configs" in output, output

        for filename in (
            "wire_gaas_dense_sparse_dense.toml",
            "wire_gaas_dense_sparse_sparse.toml",
        ):
            (config_dir / filename).write_text("fixture\n", encoding="utf-8")
        failed_solver = common.replace(
            "module.CONFIGS_DIR = Path(" + repr(str(config_dir)) + ")\n",
            "module.CONFIGS_DIR = Path(" + repr(str(config_dir)) + ")\n"
            "module.run_exe = lambda *args, **kwargs: (7, '')\n",
        )
        result = subprocess.run(
            [sys.executable, "-c", failed_solver], cwd=ROOT, text=True,
            capture_output=True, check=False,
        )
        output = result.stdout + result.stderr
        assert result.returncode == 0, output
        assert "ERROR" in output and "solver returned" in output, output


def test_lecture07_missing_qw_sc_data_fails() -> None:
    script = ROOT / "scripts" / "lecture_07_scsp.py"
    code = f"""
import contextlib
import importlib.util
import io
import tempfile
spec = importlib.util.spec_from_file_location('lecture07', {str(script)!r})
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
calls = [0]
valid = 'iter: 1 |dPhi|: 1.0E-7 mu: 0.0 max|rho|: 0.0\\nSC loop converged at iteration 1\\n'
def fake_run(*args, **kwargs):
    calls[0] += 1
    return (0, tempfile.mkdtemp(), valid if calls[0] == 1 else '')
module.run_with_stdout = fake_run
module.plot_convergence = lambda *args, **kwargs: None
buffer = io.StringIO()
with contextlib.redirect_stdout(buffer):
    rc = module.main()
output = buffer.getvalue()
assert rc == 1, output
assert 'ERROR: No QW SC data' in output, output
"""
    result = subprocess.run(
        [sys.executable, "-c", code], cwd=ROOT, text=True,
        capture_output=True, check=False,
    )
    output = result.stdout + result.stderr
    assert result.returncode == 0, output


def test_lecture07_optional_bulk_charge_reports_completed_with_skips() -> None:
    script = ROOT / "scripts" / "lecture_07_scsp.py"
    for bulk_mode in ("missing", "coarse"):
        code = f"""
import contextlib
import importlib.util
import io
import numpy as np
spec = importlib.util.spec_from_file_location('lecture07', {str(script)!r})
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
calls = [0]
valid = 'iter: 1 |dPhi|: 1.0E-7 mu: 0.0 max|rho|: 0.0\\nSC loop converged at iteration 1\\n'
def fake_run(*args, **kwargs):
    calls[0] += 1
    return (0, '/tmp/bulk-charge' if calls[0] == 1 else '/tmp/qw-charge', valid)
module.run_with_stdout = fake_run
module.plot_convergence = lambda *args, **kwargs: None
mode = {bulk_mode!r}
module.os.path.isfile = lambda path: 'qw-charge' in path or mode == 'coarse'
def fake_charge(path):
    if 'bulk-charge' in path:
        return np.array([-1.0, 1.0]), np.zeros(2), np.zeros(2)
    return (
        np.array([-25.0, 25.0]),
        np.full(2, 5.0e18),
        np.zeros(2),
    )
module.parse_sc_charge = fake_charge
buffer = io.StringIO()
with contextlib.redirect_stdout(buffer):
    rc = module.main()
output = buffer.getvalue()
assert rc == 0, output
assert 'SKIP:' in output, output
assert 'WITH SKIPS' in output, output
assert 'ALL CHECKS PASSED' not in output, output
"""
        result = subprocess.run(
            [sys.executable, "-c", code], cwd=ROOT, text=True,
            capture_output=True, check=False,
        )
        output = result.stdout + result.stderr
        assert result.returncode == 0, f"bulk charge mode={bulk_mode}\n{output}"


def test_lecture07_inline_qw_config_is_toml() -> None:
    script = ROOT / "scripts" / "lecture_07_scsp.py"
    tree = ast.parse(script.read_text(encoding="utf-8"))
    configs = [
        node.args[0].value
        for node in ast.walk(tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr == "write"
        and len(node.args) == 1
        and isinstance(node.args[0], ast.Constant)
        and isinstance(node.args[0].value, str)
        and "ND = 5.0e18" in node.args[0].value
    ]
    assert len(configs) == 1, "expected one inline QW SC configuration"
    tomllib.loads(configs[0])


def main() -> int:
    test_required_verifiers_fail_for_empty_build()
    test_rung1_missing_configs_and_parts_fail()
    test_lecture08_required_parity_fixtures_fail()
    test_lecture07_missing_qw_sc_data_fails()
    test_lecture07_optional_bulk_charge_reports_completed_with_skips()
    test_lecture07_inline_qw_config_is_toml()
    print("PASS: required verification evidence fails closed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
