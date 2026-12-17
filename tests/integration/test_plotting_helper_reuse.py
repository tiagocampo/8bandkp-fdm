#!/usr/bin/env python3
"""Focused characterization/regression checks for plotting helper reuse."""

from __future__ import annotations

import importlib.util
import ast
import stat
import subprocess
import sys
import tempfile
import tomllib
import re
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "tests" / "integration"))
import star_helpers  # noqa: E402


def load_plotting_module():
    path = REPO / "scripts" / "plotting" / "generate_all_figures.py"
    spec = importlib.util.spec_from_file_location("generate_all_figures", path)
    if spec is None or spec.loader is None:
        raise AssertionError(f"cannot load {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def make_executable(path: Path, body: str) -> Path:
    path.write_text("#!/usr/bin/env python3\n" + body)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


def write_outputs(work_dir: Path) -> None:
    output = work_dir / "output"
    output.mkdir(exist_ok=True)
    (output / "eigenvalues.dat").write_text(
        "# k, values\n"
        "0.0 1.0 2.0\n"
        "0.1 1.1 2.1\n"
    )
    (output / "parts.dat").write_text(
        "# k = 0.0\n"
        "1 0 0 0 0 0 0 0\n"
        "0 1 0 0 0 0 0 0\n\n"
        "# k = 0.1\n"
        "0 0 1 0 0 0 0 0\n"
        "0 0 0 1 0 0 0 0\n"
    )


def test_shared_runner_contracts() -> None:
    with tempfile.TemporaryDirectory(prefix="plot-helper-test-") as raw:
        root = Path(raw)
        config = root / "config.toml"
        config.write_text("confinement = \"bulk\"\n")
        ok = make_executable(
            root / "ok.py",
            "from pathlib import Path\n"
            "write_outputs = None\n"
            "Path('output').mkdir(exist_ok=True)\n"
            "print('ok')\n",
        )
        (root / "star-ok").mkdir()
        result, output_dir = star_helpers.run_executable_capture(
            str(ok), config, root / "star-ok"
        )
        assert result.returncode == 0
        assert Path(output_dir) == root / "star-ok" / "output"
        assert (root / "star-ok" / "input.toml").exists()
        rc, output_dir = star_helpers.run_executable(
            str(ok), config, root / "star-ok"
        )
        assert rc == 0
        assert Path(output_dir) == root / "star-ok" / "output"

        bad = make_executable(root / "bad.py", "raise SystemExit(7)\n")
        (root / "star-bad").mkdir()
        result, output_dir = star_helpers.run_executable_capture(
            str(bad), config, root / "star-bad"
        )
        assert result.returncode == 7
        assert Path(output_dir) == root / "star-bad" / "output"

        slow = make_executable(
            root / "slow.py", "import time\ntime.sleep(1.0)\n"
        )
        (root / "star-timeout").mkdir()
        result, output_dir = star_helpers.run_executable_capture(
            str(slow), config, root / "star-timeout", timeout=0.01
        )
        assert result.returncode == -1
        assert Path(output_dir) == root / "star-timeout" / "output"


def test_shared_parser_and_plot_shape_adapters() -> None:
    plots = load_plotting_module()
    with tempfile.TemporaryDirectory(prefix="plot-parser-test-") as raw:
        output = Path(raw) / "output"
        output.mkdir()
        write_outputs(Path(raw))

        rows = star_helpers.parse_eigenvalues(output / "eigenvalues.dat")
        assert len(rows) == 2
        assert len(rows[0][1]) == 2

        blocks = star_helpers.parse_parts(output / "parts.dat")
        assert [block.shape for block in blocks] == [(2, 8), (2, 8)]

        k_values, eig = plots.parse_eigenvalues(output)
        assert k_values.shape == (2,)
        assert eig.shape == (2, 2)
        assert np.allclose(k_values, [0.0, 0.1])

        first = plots.parse_parts(output)
        assert first.shape == (2, 8)
        all_k, all_parts = plots.parse_parts_all_k(output)
        assert all_parts[0].shape == (2, 8)
        assert len(all_parts) == 2
        assert np.allclose(all_k, [0.0, 0.1])

        (output / "eigenvalues.dat").write_text("0 1\n0.01 2\n0.02 3\n")
        path = output / "parts.dat"
        indexed = "# k_index = 1\n1 0 0 0 0 0 0 0\n# k_index = 3\n0 1 0 0 0 0 0 0\n"
        path.write_text(indexed)
        all_k, all_parts = plots.parse_parts_all_k(output)
        assert all_k == [0.0, 0.02]
        assert [block[0].argmax() for block in all_parts] == [0, 1]
        for invalid in (0, 1, 4):
            path.write_text(indexed.replace("index = 3", f"index = {invalid}"))
            with np.testing.assert_raises(ValueError):
                plots.parse_parts_all_k(output)


def test_plot_runner_is_labeled_adapter_to_shared_capture() -> None:
    plots = load_plotting_module()
    calls = []
    expected = subprocess.CompletedProcess(["fake"], 3, "stdout", "stderr")
    expected_output = Path("/tmp/fake-output")

    def fake_capture(exe, config, work_dir, timeout=300):
        calls.append((exe, config, work_dir, timeout))
        return expected, expected_output

    plots.run_executable_capture = fake_capture
    result = plots.run_executable(
        Path("fake-exe"), Path("config.toml"), Path("work"), label="unit", timeout=12
    )
    assert result is expected
    assert calls == [(Path("fake-exe"), Path("config.toml"), Path("work"), 12)]


def test_plot_runner_real_completed_process_contracts() -> None:
    plots = load_plotting_module()
    with tempfile.TemporaryDirectory(prefix="plot-runner-test-") as raw:
        root = Path(raw)
        config = root / "source.toml"
        config.write_text("answer = 42\n")

        ok = make_executable(
            root / "ok.py",
            "from pathlib import Path\n"
            "Path('output/marker.txt').write_text('made')\n"
            "print('captured stdout')\n",
        )
        ok_work = root / "ok-work"
        ok_work.mkdir()
        result = plots.run_executable(ok, config, ok_work, label="real-ok")
        assert isinstance(result, subprocess.CompletedProcess)
        assert result.returncode == 0
        assert result.stdout == "captured stdout\n"
        assert (ok_work / "input.toml").read_text() == config.read_text()
        assert (ok_work / "output" / "marker.txt").read_text() == "made"

        bad = make_executable(
            root / "bad.py",
            "import sys\nsys.stderr.write('captured stderr')\nraise SystemExit(9)\n",
        )
        bad_work = root / "bad-work"
        bad_work.mkdir()
        result = plots.run_executable(bad, config, bad_work, label="real-bad")
        assert isinstance(result, subprocess.CompletedProcess)
        assert result.returncode == 9
        assert result.stderr == "captured stderr"
        assert (bad_work / "input.toml").read_text() == config.read_text()
        assert (bad_work / "output").is_dir()

        slow = make_executable(root / "slow.py", "import time\ntime.sleep(1)\n")
        slow_work = root / "slow-work"
        slow_work.mkdir()
        result = plots.run_executable(
            slow, config, slow_work, label="real-timeout", timeout=0.01
        )
        assert isinstance(result, subprocess.CompletedProcess)
        assert result.returncode == -1
        assert "timed out" in result.stderr
        assert (slow_work / "input.toml").read_text() == config.read_text()
        assert (slow_work / "output").is_dir()


def test_literal_config_dir_references_exist() -> None:
    plots = load_plotting_module()
    source_path = REPO / "scripts" / "plotting" / "generate_all_figures.py"
    source = source_path.read_text()
    tree = ast.parse(source)
    names = {
        node.right.value
        for node in ast.walk(tree)
        if isinstance(node, ast.BinOp)
        and isinstance(node.op, ast.Div)
        and isinstance(node.left, ast.Name)
        and node.left.id == "CONFIG_DIR"
        and isinstance(node.right, ast.Constant)
        and isinstance(node.right.value, str)
    }
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id.endswith("_configs")
            for target in node.targets
        ):
            names.update(
                value.value
                for value in ast.walk(node.value)
                if isinstance(value, ast.Constant)
                and isinstance(value.value, str)
                and value.value.endswith((".cfg", ".toml"))
            )
    legacy = sorted(name for name in names if name.endswith(".cfg"))
    missing = sorted(name for name in names if not (plots.CONFIG_DIR / name).is_file())
    assert not legacy, f"legacy CONFIG_DIR references: {legacy}"
    assert not missing, f"missing CONFIG_DIR references: {missing}"
    assert len(names) == 30
    assert ".cfg" not in source
    legacy_key = re.compile(
        r'(?m)^\s*(?:waveVector(?:Max|Step)?|FDstep|numLayers|material\d+|'
        r'numcb|numvb|ExternalField|EFParams|whichBand|bandIdx|SC|Optics|Exciton|'
        r'strain(?:_ref|_solver)?|piezo):'
    )
    legacy_payloads = [
        node.value
        for node in ast.walk(tree)
        if isinstance(node, ast.Constant)
        and isinstance(node.value, str)
        and legacy_key.search(node.value)
    ]
    assert not legacy_payloads, "legacy colon-format config payload remains"
    assert {
        "bulk_gaas_bands", "bandstructure_qw_subbands", "wire_subbands"
    } <= plots.ALL_FIGURES.keys()


def test_config_override_adapter_writes_valid_toml() -> None:
    plots = load_plotting_module()
    with tempfile.TemporaryDirectory(prefix="plot-config-test-") as raw:
        root = Path(raw)
        config = root / "source.toml"
        config.write_text(
            'confinement = "wire"\n\n'
            '[wave_vector]\nmode = "kz"\nmax = 0.1\nnsteps = 21\n\n'
            '[solver]\nmode = "ENERGY"\n'
        )
        original_root = plots.REPO_ROOT
        plots.REPO_ROOT = root
        try:
            generated = plots.config_with_overrides(
                config,
                {"wave_vector.mode": '"k0"', "max": "0.01", "nsteps": "11"},
                "wire",
            )
        finally:
            plots.REPO_ROOT = original_root
        parsed = tomllib.loads(generated.read_text())
        assert generated.suffix == ".toml"
        assert parsed["wave_vector"]["max"] == 0.01
        assert parsed["wave_vector"]["nsteps"] == 11
        assert parsed["wave_vector"]["mode"] == "k0"
        assert parsed["solver"]["mode"] == "ENERGY"


def test_generated_config_writer_is_parser_backed() -> None:
    plots = load_plotting_module()
    with tempfile.TemporaryDirectory(prefix="plot-config-writer-test-") as raw:
        path = Path(raw) / "generated.toml"
        assert plots.write_toml_config(path, 'confinement = "bulk"\n') == path
        assert tomllib.loads(path.read_text()) == {"confinement": "bulk"}
        try:
            plots.write_toml_config(path, "confinement: bulk\n")
        except tomllib.TOMLDecodeError:
            pass
        else:
            raise AssertionError("legacy colon config was written")


def test_wire_subbands_uses_exact_near_gamma_window() -> None:
    plots = load_plotting_module()
    with tempfile.TemporaryDirectory(prefix="plot-wire-subbands-test-") as raw:
        root = Path(raw)
        config_dir = root / "configs"
        config_dir.mkdir()
        source = REPO / "tests" / "regression" / "configs" / "wire_gaas_convergence_11x11.toml"
        (config_dir / source.name).write_text(source.read_text())
        output = root / "output"
        output.mkdir()
        (output / "eigenvalues.dat").write_text(
            "# k, values\n"
            "0.0 -0.910361 -0.907879 1.25647 1.25850\n"
            "0.001 -0.910381 -0.907908 1.25656 1.25859\n"
        )
        (output / "parts.dat").write_text(
            "# k = 0.0\n"
            "1 0 0 0 0 0 0 0\n"
            "0 1 0 0 0 0 0 0\n"
            "0 0 0 0 0 0 1 0\n"
            "0 0 0 0 0 0 0 1\n\n"
            "# k = 0.001\n"
            "1 0 0 0 0 0 0 0\n"
            "0 1 0 0 0 0 0 0\n"
            "0 0 0 0 0 0 1 0\n"
            "0 0 0 0 0 0 0 1\n"
        )
        captured: list[Path] = []

        def fake_run(exe, config, cwd, label="", timeout=300):
            captured.append(config)
            return subprocess.CompletedProcess([str(exe)], 0, "", "")

        original = (plots.REPO_ROOT, plots.CONFIG_DIR, plots.FIGURE_DIR,
                    plots.run_executable)
        plots.REPO_ROOT = root
        plots.CONFIG_DIR = config_dir
        plots.FIGURE_DIR = root / "figures"
        plots.FIGURE_DIR.mkdir()
        plots.run_executable = fake_run
        try:
            plots.fig_wire_subbands(output)
        finally:
            (plots.REPO_ROOT, plots.CONFIG_DIR, plots.FIGURE_DIR,
             plots.run_executable) = original

        assert len(captured) == 1
        generated = tomllib.loads(captured[0].read_text())
        assert generated["bands"] == {"num_cb": 2, "num_vb": 2}
        assert generated["wave_vector"]["mode"] == "kz"
        assert generated["wave_vector"]["max"] == 0.01
        assert generated["wave_vector"]["nsteps"] == 11
        assert generated["solver"]["emin"] == -0.92
        assert generated["solver"]["emax"] == 1.27
        assert generated["solver"]["method"] == "FEAST"
        assert generated["wire"]["geometry"]["width"] == 55.0


if __name__ == "__main__":
    test_shared_runner_contracts()
    test_shared_parser_and_plot_shape_adapters()
    test_plot_runner_is_labeled_adapter_to_shared_capture()
    test_plot_runner_real_completed_process_contracts()
    test_literal_config_dir_references_exist()
    test_config_override_adapter_writes_valid_toml()
    test_generated_config_writer_is_parser_backed()
    test_wire_subbands_uses_exact_near_gamma_window()
    print("PASS: plotting helper reuse")
