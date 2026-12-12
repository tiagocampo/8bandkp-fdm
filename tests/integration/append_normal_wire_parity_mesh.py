"""Append a certified direct-backend mesh to a spatial sequence with explicit lineage."""
from pathlib import Path
import hashlib
import copy
import tomllib
import json
import math
import subprocess
import sys

baseline, parity, bridge, output = [Path(x).resolve() for x in sys.argv[1:5]]
saved = json.loads(baseline.read_text())
new = json.loads(parity.read_text())
comparison = json.loads(bridge.read_text())["against_cached17_full_reference"]
assert comparison["max_splitting_error_eV"] < 1e-10
assert comparison["max_strength_error_eV2A2"] < 1e-7
# The bridge pins both the old sequence and the direct executable. No silent mixing.
pins = {line.split(maxsplit=1)[1]: line.split()[0] for line in (bridge.parent / "pins.txt").read_text().splitlines()}
assert pins["build/tests/normal_wire_solver_observables"] == new["executable_sha256"]
root_hash = next(value for key, value in pins.items() if key.endswith("schur-spatial-17/results.json"))
bridge_hash = hashlib.sha256(bridge.read_bytes()).hexdigest()
if hashlib.sha256(baseline.read_bytes()).hexdigest() != root_hash:
    prior = saved["direct_backend_lineage"]
    assert prior.get("root_baseline_sha256", prior["baseline_sha256"]) == root_hash
    assert prior["bridge_sha256"] == bridge_hash, "different validated bridge"
cfg = new["configuration"]
# Fix all configured physics and the energy-window contract; only mesh spacing/count may vary.
reference_path = bridge.parent / "input.toml"
reference_bytes = reference_path.read_bytes()
if not any(key.endswith("/input.toml") and value == hashlib.sha256(reference_bytes).hexdigest()
           for key, value in pins.items()):
    raise ValueError("reference configuration does not match bridge pin")
reference_cfg = tomllib.loads(reference_bytes.decode())
def without_mesh(config):
    result = copy.deepcopy(config)
    for field in ("nx", "ny", "dx", "dy"):
        result["wire"].pop(field, None)
    return result
if without_mesh(cfg) != without_mesh(reference_cfg):
    raise ValueError("physical configuration or solver window differs from validated reference")
grid = cfg["wire"]
n = grid["nx"]
assert cfg["confinement"] == "wire" and cfg["FDorder"] == 2
assert grid["ny"] == n and n > max(x["n"] for x in saved["meshes"])
assert abs(n*grid["dx"]-55) < 1e-12 and abs(n*grid["dy"]-55) < 1e-12
assert new["actual_backends"] == ["dense LAPACK", "FEAST"] and isinstance(new["window_count"], int) and new["window_count"] >= 4
magnetic, transitions = [], []
for dense, feast in zip(new["backend_reports"]["DENSE"]["observables"], new["backend_reports"]["FEAST"]["observables"]):
    assert dense[0] == feast[0]
    for pair in (1, 2):
        magnetic.append([feast[0], .005, pair, feast[pair], dense[pair], 0])
    for axis in (1, 2, 3):
        transitions.append([feast[0], axis, feast[axis+2], dense[axis+2], abs(feast[axis+2]-dense[axis+2])])
# Magnitudes use the SSOT mu_B implicit in the saved same-field bridge, not a copied constant.
old = saved["meshes"][-1]["report"]["magnetic_rows"][0]
scale = old[5]/old[4]
for row in magnetic:
    row[5] = row[4]*scale
saved["meshes"].append({"n": n, "spacing_A": grid["dx"], "backend": "FEAST with same-mesh DENSE parity",
                         "report": {"magnetic_rows": magnetic, "raw_transition_rows": transitions}})
saved["direct_backend_lineage"] = {"root_baseline_sha256": root_hash, "baseline_sha256": hashlib.sha256(baseline.read_bytes()).hexdigest(),
                                    "bridge_sha256": hashlib.sha256(bridge.read_bytes()).hexdigest(),
                                    "parity_sha256": hashlib.sha256(parity.read_bytes()).hexdigest()}
output.write_text(json.dumps(saved, indent=2))
run = subprocess.run([sys.executable, str(Path(__file__).with_name("run_normal_schur_workflow.py")),
                      "spatial-report", str(output)], capture_output=True, text=True, timeout=30)
assert run.returncode == 0, run.stderr
saved["summary"] = json.loads(run.stdout)
target = float(sys.argv[5]) if len(sys.argv) > 5 else None
if target is not None and (not math.isfinite(target) or not 0 < target < 1):
    raise ValueError("relative numerical target must be finite and in (0,1)")
errors = [row["estimated_finest_relative_error"] for row in saved["summary"]["observables"]]
complete = all(error is not None and math.isfinite(error) for error in errors)
saved["numerical_target"] = {"relative_target": target,
    "all_estimates_present": complete,
    "target_met_by_estimates": None if target is None else complete and all(error <= target for error in errors),
    "physical_certification": False}
output.write_text(json.dumps(saved, indent=2, allow_nan=False))
