"""Install into a temporary prefix, relocate it and run the packaged examples."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

from check_baseline import check, require


CASES = (
    ("bandStructure", "bulk_gaas_kx"),
    ("gfactorCalculation", "gfactor_bulk_gaas_cb"),
    ("opticalProperties", "bulk_gaas_optics"),
    ("topologicalAnalysis", "topology_bhz_z2_topological"),
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    build = parser.parse_args().build.resolve()
    env = dict(os.environ, OMP_NUM_THREADS="2", MKL_NUM_THREADS="1")
    env.pop("DESTDIR", None)
    with tempfile.TemporaryDirectory(prefix="8bandkp install ") as tmp:
        work = Path(tmp).resolve()
        original = work / "stage"
        subprocess.run(["cmake", "--install", build, "--prefix", original],
                       cwd=work, env=env, check=True, timeout=60)
        prefix = work / "moved prefix"
        require(original.is_dir(), "CMake installed no files")
        original.rename(prefix)
        runner = prefix / "bin/8bandkp-run"
        examples = prefix / "share/8bandkp/examples"
        expected = {runner, prefix / "share/8bandkp/LICENSE"}
        for app, name in CASES:
            expected.add(prefix / "bin" / app)
            expected.add(examples / f"{name}.toml")
        files = {path for path in prefix.rglob("*") if path.is_file()}
        require(files == expected, f"Missing: {expected - files}, unexpected: {files - expected}")

        for app, name in CASES:
            config = examples / f"{name}.toml"
            command = [runner, app, config]
            if app == "bandStructure":
                command.append("--bands-csv")
            subprocess.run(command, cwd=work, env=env, check=True, timeout=60)
            case, = (work / "output/runs").glob(f"{app}-*")
            require((case / "input.toml").read_bytes() == config.read_bytes(),
                    f"Input changed for {app}")
            if app == "bandStructure":
                require((case / "bands.csv").stat().st_size > 0, "Empty bands.csv")
            check(name, case / "output")
            print("PASS", app, name, flush=True)

        bad = work / "malformed.toml"
        bad.write_text("[wave_vector\n")
        result = subprocess.run([runner, "bandStructure", bad, "--bands-csv", "--runs", "bad"],
                                cwd=work, env=env, capture_output=True, text=True, timeout=60)
        case, = (work / "bad").iterdir()
        record = json.loads((case / "run.json").read_text())
        require(result.returncode != 0 and record["runner_exit"] == result.returncode
                and record["solver_exit"] != 0, "Malformed TOML reported success")
        require("Failed to parse input.toml" in result.stderr and "input.toml:1:" in result.stderr
                and str(case / "run.log") in result.stderr, "Missing TOML diagnostic")
        require("Traceback" not in result.stderr and "Backtrace" not in result.stderr
                and "Results:" not in result.stdout, "Misleading terminal output")
        require((case / "input.toml").read_bytes() == bad.read_bytes()
                and "Failed to parse input.toml" in (case / "run.log").read_text()
                and not (case / "bands.csv").exists() and not any((case / "output").iterdir()),
                "Malformed TOML left unexpected artifacts")
        print("PASS malformed TOML", flush=True)


if __name__ == "__main__":
    main()
