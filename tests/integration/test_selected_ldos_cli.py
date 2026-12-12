"""Fast CLI guard checks; the physical LDOS benchmark is a separate run."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

exe = Path(sys.argv[1]).resolve()
config = Path(sys.argv[2]).read_text()
cases = [(["--bad"], config, "unknown argument"),
         (["--verify-selected-ldos", "--extra"], config, "expected at most"),
         (["--verify-selected-ldos"], config.split("[topology.controlled_wire]")[0],
          "requires controlled BdG wire mode")]
for args, text, message in cases:
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "input.toml").write_text(text)
        output = root / "output"
        output.mkdir()
        sentinel = output / "topology_stage1_numerical_certificate.json"
        sentinel.write_text("stale-sentinel\n")
        result = subprocess.run([str(exe), *args], cwd=root, capture_output=True,
                                text=True, timeout=10)
        assert result.returncode != 0
        assert message in result.stdout + result.stderr, result.stdout + result.stderr
        assert sentinel.read_text() == "stale-sentinel\n"
        if args == ["--verify-selected-ldos"]:
            manifest = json.loads((output / "selected_ldos_verification/manifest.json").read_text())
            assert manifest["verdict"] == "RUNNING" and manifest["artifacts"] == []
            assert not manifest["positive_majorana_certificate"]
            assert not manifest["original_class_d_certified"]
            assert manifest["canonical_reference"] == "not_computed"
            assert manifest["right_contact"] == "not_computed"
            assert not manifest["zero_bias_all_contacts_certified"]
            assert not manifest["all_contacts_continuous_ratio_enclosed"]
print("Selected LDOS CLI guards and stale-artifact isolation: PASS")
