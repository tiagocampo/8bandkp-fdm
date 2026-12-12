"""Three-contact interval rejection on the current controlled-wire producer.

This checks diagnostic correctness, not positive Majorana certification or a
rigorous whole-process-tree memory bound. Optional persistent evidence is fresh.
"""
import argparse
from contextlib import nullcontext
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import time

from selected_ldos_reference import read_blocks, check_contact_reference, check_lattice_reference


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bounds(values, name):
    lo, hi = (float(values[name + suffix]) for suffix in ("_lower", "_upper"))
    assert math.isfinite(lo) and math.isfinite(hi) and 0 <= lo <= hi, (name, lo, hi)
    return lo, hi


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("config", type=Path)
    parser.add_argument("--artifact-dir", type=Path)
    args = parser.parse_args()
    exe, config = args.executable.resolve(), args.config.resolve()
    assert exe.is_file(), exe
    # Physical controls are fixed; raw exported blocks identify the constructed model.
    assert sha(config) == "39539a8d0f9a35aab74c6d7a12b7186ef786e3bc89e953d34ebd90a0f3f067eb"
    if args.artifact_dir:
        args.artifact_dir.mkdir(parents=True, exist_ok=False)
    context = nullcontext(args.artifact_dir) if args.artifact_dir else tempfile.TemporaryDirectory()
    with context as directory:
        root = Path(directory).resolve()
        (root / "input.toml").write_bytes(config.read_bytes())
        output = root / "output"
        output.mkdir()
        sentinel = output / "topology_stage1_numerical_certificate.json"
        sentinel.write_text("stale-sentinel\n")
        launch_hash = sha(exe)
        env = dict(os.environ, OMP_NUM_THREADS="2", MKL_NUM_THREADS="1", OMP_DYNAMIC="FALSE")
        started = time.monotonic()
        with (root / "stdout.txt").open("w") as stdout, (root / "stderr.txt").open("w") as stderr:
            result = subprocess.run([str(exe), "--verify-selected-ldos"], cwd=root,
                                    env=env, stdout=stdout, stderr=stderr, timeout=90)
        elapsed = time.monotonic() - started
        metadata = dict(executable=str(exe), launch_sha256=launch_hash,
                        config_sha256=sha(config), exit_code=result.returncode, elapsed_s=elapsed,
                        environment={k: env[k] for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OMP_DYNAMIC")},
                        positive_majorana_certificate=False, memory_certificate=False)
        (root / "run.json").write_text(json.dumps(metadata, indent=2) + "\n")
        assert sha(exe) == launch_hash, "executable changed during run"
        assert result.returncode == 0, (root / "stderr.txt").read_text()
        assert sentinel.read_text() == "stale-sentinel\n", "stale full-stage artifact changed"
        manifest = json.loads((output / "selected_ldos_verification/manifest.json").read_text())
        assert manifest["diagnostic_status"] == 0 and manifest["verdict"] == "REJECTED"
        assert manifest["canonical_reference"] == "enclosures_computed"
        assert not manifest["original_class_d_certified"]
        assert manifest["right_contact"] == "certified_zero_bias"
        assert manifest["zero_bias_all_contacts_certified"]
        assert manifest["all_contacts_continuous_ratio_enclosed"]
        assert not manifest["positive_majorana_certificate"] and not manifest["complete_stage1"]
        assert manifest["artifacts"] == ["witness.dat", "blocks.dat", "lattice_reference.dat"]
        assert all(manifest[key] == "not_computed" for key in
                   ("finite_spectrum", "decay", "splitting_sweep", "topological_invariant"))
        witness = output / "selected_ldos_verification/witness.dat"
        values = dict(line.split(" = ", 1) for line in witness.read_text().splitlines())
        assert values["scope"] == "represented_finite_wire" and values["status"] == "0"
        assert values["right_contact_measured"] == values["zero_bias_rejected"] == "T"
        assert values["positive_majorana_certificate"] == "F"
        assert float(values["selected_field_T"]) == .631
        assert float(values["pitch_A"]) == 200 and int(values["sites"]) == 400
        assert float(values["eta_eV"]) == 1e-6
        intervals = {name: bounds(values, name) for name in
                     ("left_zero", "center_zero", "right_zero", "center_left_ratio",
                      "center_min_end_ratio", "all_contacts_continuous_ratio")}
        # An unchanged TOML may construct a different model after an approved
        # builder repair. Check the actual same-run blocks, never the old ratio.
        blocks = output / "selected_ldos_verification/blocks.dat"
        _, onsite, hopping = read_blocks(blocks)
        reference = check_contact_reference(intervals, onsite, hopping)
        lattice_path = output / "selected_ldos_verification/lattice_reference.dat"
        lattice = check_lattice_reference(lattice_path, onsite, hopping, float(values["window_eV"]))
        lo, hi = intervals["center_min_end_ratio"]
        assert lo >= 1e-4
        assert intervals["right_zero"][0] > 0
        assert intervals["all_contacts_continuous_ratio"][1] > 1e-4
        assert intervals["center_min_end_ratio"][0] >= intervals["center_left_ratio"][0]
        summary = dict(intervals=intervals, elapsed_s=elapsed,
                       model_blocks_sha256=sha(blocks), same_block_reference=reference,
                       lattice_reference=lattice, lattice_reference_sha256=sha(lattice_path),
                       reference_scope="floating_point_sanity_only",
                       resource_time_below_60_s=elapsed < 60,
                       zero_bias_physical_gate="REJECTED",
                       continuous_acceptance="not_certified", witness_sha256=sha(witness))
        (root / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(json.dumps(summary, indent=2))
        # Report the unchanged physical time gate, even though the diagnostic
        # test is bounded separately to preserve output if it misses that gate.
        print("Three-contact LDOS diagnostic and stale-artifact isolation: PASS")


if __name__ == "__main__":
    main()
