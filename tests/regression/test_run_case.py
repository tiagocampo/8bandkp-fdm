"""Exercise the public run_case CLI from a non-repository working directory."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from check_baseline import HERE, check

RUNNER = HERE.parents[1] / "scripts" / "run_case.py"


def invoke(work, build, app, config, *, success=True):
    result = subprocess.run(
        [sys.executable, RUNNER, app, config, "--build", os.path.relpath(build, work),
         "--runs", "my results", *(["--bands-csv"] if app == "bandStructure" else [])],
        env=dict(os.environ, OMP_NUM_THREADS="2", MKL_NUM_THREADS="1"),
        cwd=work, capture_output=True, text=True, timeout=60,
    )
    if success != (result.returncode == 0) or "Traceback" in result.stderr:
        raise RuntimeError(f"{result.args}: {result.stdout}\n{result.stderr}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    build = parser.parse_args().build.resolve()
    with tempfile.TemporaryDirectory(prefix="run case ") as tmp:
        work = Path(tmp)
        (work / "input.toml").write_text("personal input")
        old = work / "output" / "eigenvalues.dat"
        old.parent.mkdir()
        old.write_text("earlier simulation")
        runs = work / "my results"
        config = work / "my case.toml"
        blocked = work / "blocked"
        (blocked / "output/eigenvalues.dat").mkdir(parents=True)
        (blocked / "input.toml").write_bytes((HERE / "configs/bulk_gaas_kx.toml").read_bytes())
        failure = subprocess.run([build / "src/bandStructure"], cwd=blocked,
                                 capture_output=True, text=True, timeout=30)
        if not failure.returncode or "Cannot open output/eigenvalues.dat" not in failure.stderr:
            raise RuntimeError("The native solver failed to report an unwritable result")
        previous = set()
        for app, name in (
            ("bandStructure", "bulk_gaas_kx"),
            ("bandStructure", "bulk_gaas_kx"),
            ("gfactorCalculation", "gfactor_bulk_gaas_cb"),
            ("opticalProperties", "bulk_gaas_optics"),
            ("topologicalAnalysis", "topology_bhz_z2_topological"),
        ):
            content = (HERE / "configs" / (name + ".toml")).read_bytes()
            config.write_bytes(content)
            result = invoke(work, build, app, config.name)
            case, = set(runs.iterdir()) - previous
            previous.add(case)
            if str(case / "output") not in result.stdout or not (case / "run.log").is_file():
                raise RuntimeError(f"Missing result path or diagnostics: {result.stdout}")
            if (case / "input.toml").read_bytes() != content or config.read_bytes() != content:
                raise RuntimeError("Input was changed")
            record = json.loads((case / "run.json").read_text())
            if (record["input_sha256"] != hashlib.sha256(content).hexdigest()
                    or record["app"] != app or record["runner_exit"] != 0
                    or record["solver_exit"] != 0 or record["elapsed_seconds"] <= 0):
                raise RuntimeError("Incorrect run record")
            check(name, case / "output")
            if app == "bandStructure":
                with (case / "bands.csv").open(newline="") as stream:
                    header, *rows = csv.reader(stream)
                native = (case / "output/eigenvalues.dat").read_text().splitlines()
                if (header != ["k_abs_A^-1"] + [f"E{i}_eV" for i in range(1, 9)]
                        or rows != [line.split() for line in native if line.strip() and not line.lstrip().startswith("#")]):
                    raise RuntimeError("CSV differs from native output")
        invoke(work, build, "bandStructure", "missing.toml", success=False)
        invoke(work, work / "missing build", "bandStructure", config.name, success=False)
        fake = work / "loader" / "src" / "bandStructure"
        fake.parent.mkdir(parents=True)
        for library in ("libmkl_core.so.3", "libfftw3.so.3"):
            message = (f"bandStructure: error while loading shared libraries: {library}: "
                       "cannot open shared object file: No such file or directory")
            fake.write_text(f"#!/bin/sh\necho '{message}' >&2\nexit 127\n")
            fake.chmod(0o755)
            result = invoke(work, work / "loader", "bandStructure", config.name, success=False)
            failed, = set(runs.iterdir()) - previous
            previous.add(failed)
            record = json.loads((failed / "run.json").read_text())
            if (result.returncode != 127 or record["solver_exit"] != 127
                    or record["runner_exit"] != 127 or message not in result.stderr
                    or (failed / "run.log").read_text() != message + "\n"
                    or ("MKLROOT/env/vars.sh" in result.stderr) != library.startswith("libmkl_")):
                raise RuntimeError(f"Incorrect loader diagnostic for {library}")
        config.write_text("confinement = 'invalid'")
        result = invoke(work, build, "bandStructure", config.name, success=False)
        failed, = set(runs.iterdir()) - previous
        if "Unknown confinement" not in result.stderr or not (failed / "run.log").stat().st_size:
            raise RuntimeError("Missing solver error diagnostics")
        previous.add(failed)
        sc = (HERE / "configs/sc_bulk_gaas_doped.toml").read_text()
        config.write_text(sc.replace("fd_step = 101", "fd_step = 31")
                          .replace("max_iterations = 50", "max_iterations = 1")
                          .replace("num_kpar = 21", "num_kpar = 3")
                          .replace("tolerance = 1.0e-6", "tolerance = 1.0e-14"))
        result = invoke(work, build, "bandStructure", config.name, success=False)
        partial, = set(runs.iterdir()) - previous
        record = json.loads((partial / "run.json").read_text())
        if (result.returncode != 3 or record["solver_exit"] != 0 or record["runner_exit"] != 3
                or not (partial / "output/sc_summary.dat").is_file()):
            raise RuntimeError("Unconverged results were not identified")
        if not previous.issubset(runs.iterdir()) or old.read_text() != "earlier simulation":
            raise RuntimeError("Older results were overwritten")
        if (work / "input.toml").read_text() != "personal input":
            raise RuntimeError("Personal input was overwritten")
    print("PASS run_case isolation, four applications, input and execution errors")


if __name__ == "__main__":
    main()
