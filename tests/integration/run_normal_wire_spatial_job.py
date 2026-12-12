"""Persist one bounded mesh job; resume completed parity without repeating native solves.

Use inspect_normal_wire_job.py or the original exec session to verify a RUNNING record.
Cross-exec PID namespaces can differ; a namespace mismatch never proves termination.
An observation timeout never authorizes restarting a job.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import signal
import subprocess
import sys

parser = argparse.ArgumentParser(description=__doc__)
for name in ("executable", "fixture", "baseline", "bridge", "output"):
    parser.add_argument(name, type=Path)
parser.add_argument("n", type=int)
parser.add_argument("--count", type=int, default=6)
parser.add_argument("--parity-json", type=Path, help="resume a completed native parity result")
parser.add_argument("--native-timeout", type=int, help="per-backend seconds, bounded to 1..1800")
parser.add_argument("--relative-target", type=float, help="optional numerical mesh-error estimate target; no physical certification")
a = parser.parse_args()
if a.relative_target is not None and (not math.isfinite(a.relative_target) or not 0 < a.relative_target < 1):
    parser.error("--relative-target must be finite and in (0,1)")
if a.native_timeout is not None and not 1 <= a.native_timeout <= 1800:
    parser.error("--native-timeout must be in [1,1800]")
repo = Path(__file__).resolve().parents[2]
exe, fixture, baseline, bridge, out = [getattr(a, k).resolve() for k in ("executable", "fixture", "baseline", "bridge", "output")]
out.mkdir(parents=True, exist_ok=False)
state = {"status": "RUNNING", "pid": os.getpid(), "started_utc": datetime.now(timezone.utc).isoformat(),
         "pid_namespace": os.readlink("/proc/self/ns/pid"),
         "process_start_ticks": Path('/proc/self/stat').read_text().split()[21], "n": a.n, "relative_target": a.relative_target, "native_timeout_override_s": a.native_timeout, "commands": []}
def save():
    tmp = out / "status.json.tmp"
    tmp.write_text(json.dumps(state, indent=2))
    tmp.replace(out / "status.json")
def run(command, stage):
    state["commands"].append(command)
    with (out / (stage + ".json" if stage == "parity" else stage + ".log")).open("w") as log, (out / (stage + "-stderr.log")).open("w") as err:
        child = subprocess.Popen(command, cwd=repo, stdout=log, stderr=err, start_new_session=True)
        state.update(stage=stage, child_pid=child.pid)
        save()
        try:
            code = child.wait(timeout=2*(a.native_timeout or 600)+60 if stage == "parity" else 30)
        except BaseException:
            # Stop this job's entire native subprocess tree before recording failure.
            try:
                os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            child.wait()
            state.update(child_pid=None, child_exit_code=child.returncode)
            raise
        state.update(child_pid=None, child_exit_code=code)
        save()
        if code:
            raise RuntimeError(f"{stage} exited {code}; inspect stderr log")
def checkpoint(message):
    with (repo / 'docs/recovery/2026-10-04-handoff.md').open('a') as handoff:
        handoff.write(f'\nSpatial job {datetime.now(timezone.utc).isoformat()} — {message}; output={out}; status.json contains process/commands. No continuum/Majorana certificate.\n')
try:
    save()
    if a.n <= 0 or a.count < 4:
        raise ValueError('positive mesh and count>=4 required')
    if a.parity_json:
        source = a.parity_json.resolve()
        result = json.loads(source.read_text())
        if result['executable_sha256'] != hashlib.sha256(exe.read_bytes()).hexdigest():
            raise ValueError('resumed executable hash mismatch')
        if not result['configuration']['wire']['nx'] == result['configuration']['wire']['ny'] == a.n:
            raise ValueError('resumed mesh mismatch')
        if result['window_count'] != a.count:
            raise ValueError('resumed window count mismatch')
        shutil.copyfile(source, out / 'parity.json')
        state['resumed_parity_sha256'] = hashlib.sha256(source.read_bytes()).hexdigest()
    else:
        text, count = re.subn(r'(?ms)^\[wire\]\s*\n.*?(?=^\[)',
                             f'[wire]\nnx = {a.n}\nny = {a.n}\ndx = {55/a.n:.17g}\ndy = {55/a.n:.17g}\n\n', fixture.read_text())
        if count != 1:
            raise ValueError('fixture must contain exactly one wire section')
        (out / 'input.toml').write_text(text)
        command = [sys.executable, str(repo / 'tests/integration/run_normal_wire_solver_parity.py'), str(exe), str(out / 'input.toml'), str(a.count)]
        if a.native_timeout is not None:
            command.append(str(a.native_timeout))
        run(command, 'parity')
    command = [sys.executable, str(repo / 'tests/integration/append_normal_wire_parity_mesh.py'), str(baseline), str(out / 'parity.json'), str(bridge), str(out / 'results.json')]
    if a.relative_target is not None:
        command.append(str(a.relative_target))
    run(command, 'append')
    result = json.loads((out / 'results.json').read_text())
    state['numerical_target'] = result['numerical_target']
    state['transverse_estimated_relative_error'] = result['summary']['observables'][2]['estimated_finest_relative_error']
    checkpoint(f"mesh {a.n} SUCCEEDED (resumed parity={bool(a.parity_json)}), transverse estimated relative error={state['transverse_estimated_relative_error']}")
    state['status'] = 'SUCCEEDED'
except BaseException as error:
    state.update(status='FAILED', error=str(error))
    checkpoint(f"mesh {a.n} FAILED: {error}")
    raise
finally:
    state['finished_utc'] = datetime.now(timezone.utc).isoformat()
    save()
