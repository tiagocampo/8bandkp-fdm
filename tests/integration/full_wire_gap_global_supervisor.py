"""One bounded global attempt with zero or one explicitly planned new point. Importing launches nothing.

Human approval, quota and fixed attempt directory belong to the concrete runner.
The reviewed no-fork native producer may return unresolved numerical coverage;
sealed completed cells are reusable bounds, never a global physics certificate.
"""
import json
import hashlib
import math
import os
from pathlib import Path, PurePosixPath
import re
import resource
import shutil
import subprocess
import tempfile
import time
import tomllib

from tests.integration.full_wire_gap_point_supervisor import ABI, THREADS
from tests.integration.full_wire_gap_provenance import (
    context_identity, producer_context, verified_resume_environment,
    verified_cell_resume_environment, verify_and_stage, seal_cell_cache_snapshot,
    _digest, validate_point_cache_extension, write_manifest,
)


def _point_limit(next_theta):
    if next_theta is not None and (not math.isfinite(next_theta) or abs(next_theta) > 4):
        raise ValueError("planned point phase must be finite and within [-4,4]")
    return int(next_theta is not None)


def _validate_global_arguments(args):
    """Validate explicit parameters without running or authorizing the producer."""
    if len(args) == 4 and re.fullmatch(r'--global-gap=[0-9]{1,6}', args[2]):
        if not 3 <= int(args[2].split('=')[1]) <= 100000:
            raise ValueError('invalid logical point budget')
        if not math.isfinite(float(args[3])) or not 0 < float(args[3]) <= 86400:
            raise ValueError('invalid soft deadline')
        return 'global'
    if len(args) != 13 or not re.fullmatch(r'--joint-gap=[0-9]{1,6}', args[2]):
        raise ValueError('explicit joint or reviewed global arguments required')

    def finite_real(token):
        if not re.fullmatch(r'[0-9.eEdD+\-]+', token):
            raise ValueError('invalid real token')
        value = float(token.replace('d', 'e').replace('D', 'E'))
        if not math.isfinite(value):
            raise ValueError('nonfinite real token')
        return value

    pitch, alpha, wall, energy, eta = map(finite_real, (args[0], args[1], args[3], args[11], args[12]))
    if pitch <= 0 or alpha < 0 or not 0 < wall <= 86400 or eta <= 0:
        raise ValueError('invalid joint physical or deadline input')
    if not 3 <= int(args[2].split('=')[1]) <= 100000:
        raise ValueError('invalid logical point budget')
    if any(not re.fullmatch(r'[0-9]+', token) for token in args[4:11]):
        raise ValueError('invalid joint integer token')
    values = list(map(int, args[4:11]))
    if any(v > 2147483647 for v in values):
        raise ValueError('joint integer exceeds native range')
    sites, *limits = values
    if sites < 1 or any(not 1 <= limits[i] <= limits[i+1] <= sites for i in (0, 2, 4)):
        raise ValueError('invalid joint regions')
    return 'joint'


def _validate_joint_record(path, context, config, report):
    """Validate a private staged record; producer authentication remains caller-owned."""
    args = context['arguments']
    if _validate_global_arguments(args) != 'joint' or _digest(config) != context['config_sha256']:
        raise ValueError('joint context or config mismatch')
    statuses = [line for line in report.splitlines() if line.startswith('# status=')]
    stages = [line for line in report.splitlines() if line.startswith('# joint_gap_status=')]
    if len(statuses) != 1 or not re.fullmatch(r'# status=0 evaluations=[0-9]+', statuses[0]):
        raise ValueError('incomplete gap report')
    if not stages or stages[-1] != '# joint_gap_status=0 combined_status=0':
        raise ValueError('incomplete joint stage')
    with Path(path).open('rb') as stream:
        payload = stream.read(65537)
    if len(payload) > 65536:
        raise ValueError('oversized joint record')
    try:
        lines = payload.decode('ascii').splitlines()
        if len(lines) != 12 or lines[0] != '# scope: periodic FD2 gap and finite open-chain Nambu LDOS cell means; not a Majorana certificate':
            raise ValueError('unexpected joint record structure')
        if lines[1] != '# sites ' + str(int(args[4])):
            raise ValueError('site mismatch')
        for i in range(3):
            if lines[2+i] != f'# region index first last {i+1} {int(args[5+2*i])} {int(args[6+2*i])}':
                raise ValueError('region mismatch')

        def numbers(line, prefix, count):
            if not line.startswith(prefix + ' '):
                raise ValueError('missing record field')
            values = [float(v) for v in line[len(prefix)+1:].split()]
            if len(values) != count or not all(math.isfinite(v) for v in values):
                raise ValueError('invalid numerical record field')
            return values

        gap = numbers(lines[5], '# gap_eV', 2)
        gap_rows = [line for line in report.splitlines()
                    if line.startswith('# certified finite-difference gap interval_eV:')]
        if len(gap_rows) != 1 or numbers(gap_rows[0], '# certified finite-difference gap interval_eV:', 2) != gap:
            raise ValueError('gap interval differs from journal')
        eta, residual = numbers(lines[6], '# eta_eV inverse_residual', 2)
        if not 0 < gap[0] <= gap[1] or eta != float(args[12].replace('D', 'E').replace('d', 'e')) or residual < 0:
            raise ValueError('invalid gap or residual')
        if lines[7] != '# energy_eV region_1 region_2 region_3':
            raise ValueError('invalid LDOS header')
        row = [float(v) for v in lines[8].split()]
        if len(row) != 4 or not all(math.isfinite(v) for v in row) or any(v < 0 for v in row[1:]):
            raise ValueError('invalid LDOS values')
        if row[0] != float(args[11].replace('D', 'E').replace('d', 'e')):
            raise ValueError('energy mismatch')
        if lines[9] != '# claimed_context_sha256 ' + context_identity(context):
            raise ValueError('context identity mismatch')
        if numbers(lines[10], '# pitch_A alpha_eVA', 2) != [float(x.replace('D', 'E').replace('d', 'e')) for x in args[:2]]:
            raise ValueError('operator parameter mismatch')
        with Path(config).open('rb') as stream:
            bdg = tomllib.load(stream)['bdg']
        expected = [bdg['mu'], bdg['delta_0'], *bdg['B_vec'], bdg['g_factor']]
        if len(expected) != 6 or numbers(lines[11], '# mu_eV delta_eV Bx_T By_T Bz_T g_factor', 6) != expected:
            raise ValueError('BdG parameter mismatch')
    except (UnicodeError, KeyError, TypeError, IndexError, tomllib.TOMLDecodeError) as error:
        raise ValueError('invalid joint record or config') from error
    return hashlib.sha256(payload).hexdigest()


def _stage_joint_record(source, staged, context, config, report):
    """Copy into a NEW private file and validate those bytes; not a publication."""
    fd = os.open(source, os.O_RDONLY | os.O_NOFOLLOW)
    with os.fdopen(fd, 'rb') as stream:
        payload = stream.read(65537)
    if len(payload) > 65536:
        raise ValueError('oversized joint record')
    target = Path(staged)
    created = False
    try:
        fd = os.open(target, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        created = True
        with os.fdopen(fd, 'wb') as stream:
            stream.write(payload)
        digest = _validate_joint_record(target, context, config, report)
        if digest != hashlib.sha256(payload).hexdigest():
            raise ValueError('staged joint record changed during validation')
        return digest
    except BaseException:
        if created:
            target.unlink(missing_ok=True)
        raise


def _stage_verified_joint(work, context, report, pinned_references):
    """Stage a validated joint result in private work; context must already be authenticated."""
    work = Path(work)
    source = work / 'full_wire_joint_gap_ldos.dat'
    staged = work / 'verified-joint.dat'
    if _validate_global_arguments(context['arguments']) != 'joint':
        raise ValueError('joint context required')
    if set(pinned_references) - {'cache.bin', 'anchor.bin', 'cells.bin'}:
        raise ValueError('unexpected reference name')

    def verify_inputs():
        if _digest(work / 'producer') != context['executable_sha256']:
            raise ValueError('staged producer changed')
        if _digest(work / 'input.toml') != context['config_sha256']:
            raise ValueError('staged config changed')
        for name, expected in pinned_references.items():
            if _digest(work / name) != expected:
                raise ValueError('staged reference changed')

    verify_inputs()
    statuses = [line for line in report.splitlines() if line.startswith('# status=')]
    if len(statuses) != 1 or not re.fullmatch(r'# status=[03] evaluations=[0-9]+', statuses[0]):
        raise ValueError('invalid final status')
    if os.path.lexists(staged):
        raise FileExistsError(staged)
    if statuses[0].startswith('# status=3 '):
        if any(line.startswith('# certified finite-difference gap interval_eV:') for line in report.splitlines()):
            raise ValueError('unresolved gap carries a certified interval')
        if os.path.lexists(source):
            raise ValueError('unresolved gap produced joint output')
        return None
    digest = _stage_joint_record(source, staged, context, work / 'input.toml', report)
    try:
        verify_inputs()
        if _digest(staged) != digest:
            raise ValueError('verified joint staging changed')
    except BaseException:
        staged.unlink(missing_ok=True)
        raise
    return digest


def _publish_joint_bundle(work, context, report, pinned_references, destination, *, returncode, timed_out):
    """Publish one complete JSON bundle exclusively; caller authenticates context first."""
    if returncode != 0 or timed_out is not False:
        raise ValueError('producer did not complete successfully')
    destination = Path(destination)
    if os.path.lexists(destination):
        raise FileExistsError(destination)
    work = Path(work)
    journal = work / 'full_wire_global_gap.dat'
    if journal.read_text() != report:
        raise ValueError('journal mismatch')
    digest = _stage_verified_joint(work, context, report, pinned_references)
    if digest is None:
        return None
    staged = work / 'verified-joint.dat'
    payload = staged.read_bytes()
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError('staged record changed before publication')
    bundle = dict(schema=1, context=context, joint_record=payload.decode('ascii'), joint_sha256=digest,
                  journal=report, journal_sha256=hashlib.sha256(report.encode()).hexdigest(),
                  physical_acceptance=False)
    encoded = (json.dumps(bundle, sort_keys=True, separators=(',', ':')) + '\n').encode()
    fd, temporary = tempfile.mkstemp(prefix='.joint-', dir=destination.parent)
    try:
        with os.fdopen(fd, 'wb') as stream:
            stream.write(encoded)
        if (_digest(work / 'producer') != context['executable_sha256'] or
                _digest(work / 'input.toml') != context['config_sha256'] or
                journal.read_text() != report or _digest(staged) != digest):
            raise ValueError('inputs changed before publication')
        for name, expected in pinned_references.items():
            if _digest(work / name) != expected:
                raise ValueError('reference changed before publication')
        os.link(temporary, destination, follow_symlinks=False)
    finally:
        os.unlink(temporary)
    return hashlib.sha256(encoded).hexdigest()


def global_run_context(executable, config, arguments, points, anchor, cells=None, *, next_theta=None):
    """Reconstruct reviewed identity outside the output manifest."""
    environment = dict(THREADS, FULL_WIRE_GAP_MAX_NEW=str(_point_limit(next_theta)))
    if _validate_global_arguments(arguments) == 'joint':
        environment.update(PATH='/usr/bin:/bin', LC_ALL='C')
    if next_theta is not None:
        environment["FULL_WIRE_GAP_NEXT_THETA"] = repr(float(next_theta))
    context = producer_context(executable, config, arguments, environment, ABI)
    context.update(point_manifest_sha256=points["trusted_manifest_sha256"],
                   anchor_manifest_sha256=anchor["trusted_manifest_sha256"],
                   input_cell_manifest_sha256=cells["trusted_manifest_sha256"] if cells else None,
                   conditional_deterministic_replay=points["expected_context"].get("conditional_deterministic_replay", False))
    if next_theta is not None:
        context["expected_next_theta"] = float(next_theta)
    return context


def _inspect_joint_cgroup(proc_cgroup=Path('/proc/self/cgroup'), mountinfo=Path('/proc/self/mountinfo'),
                          mount=Path('/sys/fs/cgroup'), pid=None):
    """Inspect one current cgroup-v2 limit; a snapshot is not launch authorization."""
    if pid is None:
        pid = os.getpid()
    mount = Path(mount).resolve(strict=True)
    found = False
    for line in Path(mountinfo).read_text().splitlines():
        before, separator, after = line.partition(' - ')
        fields = before.split()
        if separator and after.startswith('cgroup2 ') and len(fields) >= 5:
            if fields[3] == '/' and fields[4] == str(mount):
                found = True
    if not found:
        raise ValueError('unambiguous cgroup-v2 root mount unavailable')
    records = [line[3:] for line in Path(proc_cgroup).read_text().splitlines() if line.startswith('0::')]
    if len(records) != 1 or not records[0].startswith('/') or '\\' in records[0]:
        raise ValueError('invalid unified cgroup membership')
    parts = PurePosixPath(records[0]).parts
    if '..' in parts:
        raise ValueError('invalid cgroup path')
    group = (mount / records[0].lstrip('/')).resolve(strict=True)
    if not group.is_relative_to(mount):
        raise ValueError('cgroup path escapes mount')
    members = (group / 'cgroup.procs').read_text().split()
    raw = (group / 'memory.max').read_text().strip()
    if raw != 'max' and (not raw.isascii() or not raw.isdecimal()):
        raise ValueError('invalid memory.max')
    limit = None if raw == 'max' else int(raw)
    member = str(pid) in members
    return dict(member=member, memory_max=limit,
                within_budget=member and limit is not None and 0 < limit <= 500_000_000)


def _joint_resource_policy():
    # The inspection is a snapshot: membership or limit could change afterward.
    try:
        snapshot = _inspect_joint_cgroup()
    except (OSError, ValueError) as error:
        raise ValueError('joint result verification not yet enabled: cgroup unavailable') from error
    if not snapshot['within_budget']:
        raise ValueError('joint result verification not yet enabled: aggregate memory unbounded')
    raise ValueError('joint result verification not yet enabled: cgroup stability not established')


def supervise_cached_global(executable, config, expected_context, points, anchor,
                             work, hard_seconds, cells=None, *, next_theta=None, joint_destination=None):
    """Execute once; optional planned phase permits at most ONE new point."""
    new_limit = _point_limit(next_theta)
    if not math.isfinite(hard_seconds) or not 1 <= hard_seconds <= 120:
        raise ValueError("hard deadline must lie in [1,120] seconds")
    args = expected_context["arguments"]
    joint = _validate_global_arguments(args) == 'joint'
    if joint:
        _joint_resource_policy()
        if joint_destination is None:
            raise ValueError('joint destination must be explicit')
    elif joint_destination is not None:
        raise ValueError('joint destination requires joint mode')
    available = int(next(x.split()[1] for x in Path("/proc/meminfo").read_text().splitlines()
                         if x.startswith("MemAvailable:"))) * 1024
    if available < 12 * 1024**3:
        raise ValueError("insufficient available memory")
    work = Path(work).resolve()
    work.mkdir(mode=0o700, exist_ok=False)
    try:
        resume = verified_resume_environment(**points, staged_path=work / "cache.bin")
        anchor_id = verify_and_stage(**anchor, staged_path=work / "anchor.bin")
        resume.update(FULL_WIRE_GAP_ANCHOR_RESUME=str(work / "anchor.bin"),
                      FULL_WIRE_GAP_ANCHOR_RESUME_ID=anchor_id)
        if cells is not None:
            resume.update(verified_cell_resume_environment(**cells, staged_path=work / "cells.bin"))
        shutil.copyfile(executable, work / "producer")
        (work / "producer").chmod(0o700)
        shutil.copyfile(config, work / "input.toml")
        actual = global_run_context(work / "producer", work / "input.toml", args, points, anchor, cells, next_theta=next_theta)
        if actual != expected_context:
            raise ValueError("reviewed producer/config/context mismatch")
        (work / "context.json").write_text(json.dumps(actual, indent=2) + "\n")
        staged = {name: _digest(work / name) for name in ("cache.bin", "anchor.bin", "cells.bin")
                  if (work / name).exists()}
    except (OSError, ValueError) as error:
        (work / "setup_failure.json").write_text(json.dumps(dict(
            execution_started=False, sealed=False, error=str(error)), indent=2) + "\n")
        raise
    env = ({'PATH': '/usr/bin:/bin', 'LC_ALL': 'C'} if joint else
           {k: v for k, v in os.environ.items() if not k.startswith("FULL_WIRE_GAP_")})
    env.update(THREADS)
    env.update(FULL_WIRE_GAP_MAX_NEW=str(new_limit), FULL_WIRE_GAP_PROVENANCE=context_identity(actual))
    env.update(resume)
    if next_theta is not None:
        env["FULL_WIRE_GAP_NEXT_THETA"] = repr(float(next_theta))

    def limits():
        # Per-process virtual limit only; it does not enforce aggregate RSS.
        # Joint execution remains blocked until a group-wide policy exists.
        limit = 500_000_000 if joint else 8 * 1024**3
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))

    result = dict(returncode=None, timed_out=False, sealed=False, physical_acceptance=False)
    started = time.monotonic()
    try:
        with (work / "stdout.txt").open("w") as out, (work / "stderr.txt").open("w") as err:
            try:
                result["returncode"] = subprocess.run(
                    [str(work / "producer"), *args], cwd=work, env=env, stdout=out,
                    stderr=err, timeout=hard_seconds, preexec_fn=limits).returncode
            except subprocess.TimeoutExpired:
                result["timed_out"] = True
        if result["timed_out"] or result["returncode"] != 0:
            return result
        report = work / "full_wire_global_gap.dat"
        lines = report.read_text().splitlines()
        counts = []
        for key in ("total_new_point_attempts", "total_physical_point_attempts_including_anchor"):
            prefix = "# " + key + "="
            rows = [x for x in lines if x.startswith(prefix)]
            if len(rows) != 1 or rows[0] not in {prefix + str(n) for n in range(new_limit + 1)}:
                raise ValueError("missing/duplicate/out-of-budget attempt counter: " + key)
            counts.append(int(rows[0].split("=")[1]))
        if counts[0] != counts[1]:
            raise ValueError("unexpected physical attempt outside point budget")
        result["new_point_attempts"] = counts[0]
        for key in ("anchor_reuse_status", "cell_reuse_status") if cells is not None else ("anchor_reuse_status",):
            if [x for x in lines if x.startswith("# " + key + "=")] != ["# " + key + "=0"]:
                raise ValueError("missing/duplicate/failed reuse status: " + key)
        statuses = [x for x in lines if x.startswith("# status=")]
        if len(statuses) != 1 or not re.fullmatch(r"# status=[03] evaluations=[0-9]+", statuses[0]):
            raise ValueError("invalid numerical completion status")
        cell_hits = [x for x in lines if x.startswith("# total_cell_cache_hits=")]
        if len(cell_hits) != 1 or not re.fullmatch(r"# total_cell_cache_hits=[0-9]{1,11}", cell_hits[0]):
            raise ValueError("invalid cell-cache hit counter")
        result["cell_cache_hits"] = int(cell_hits[0].split("=")[1])
        for name, digest in staged.items():
            if _digest(work / name) != digest:
                raise ValueError("private staged reference changed during execution")
        # Only a validated ONE-point extension may become a new reference.
        # If later cell sealing fails, this independently valid point artifact
        # remains separate; result.sealed stays false for the combined run.
        output_points = points
        if counts[0] == 1:
            if [x for x in lines if x.startswith("# cache_snapshot_status=")] != ["# cache_snapshot_status=0"]:
                raise ValueError("point snapshot save failed or status duplicated")
            snapshot = work / "full_wire_global_gap_cache.bin"
            extension = validate_point_cache_extension(
                work / "cache.bin", snapshot, resume["FULL_WIRE_GAP_RESUME_ID"],
                context_identity(actual), float(next_theta), ABI)
            pin = write_manifest(work / "point-manifest.json", actual, snapshot)
            result["point_artifact"] = dict(manifest_sha256=pin, context=actual, extension=extension)
            output_points = dict(manifest_path=work / "point-manifest.json",
                                 trusted_manifest_sha256=pin, expected_context=actual, snapshot=snapshot)
        sealed = seal_cell_cache_snapshot(
            work / "cell-manifest.json", context=actual,
            cells=work / "full_wire_global_gap_cells.bin", report=report,
            returncode=result["returncode"], timed_out=result["timed_out"],
            points=output_points, anchor=anchor)
        if joint:
            result['joint_bundle_sha256'] = _publish_joint_bundle(
                work, actual, report.read_text(), staged, joint_destination,
                returncode=result['returncode'], timed_out=result['timed_out'])
        result.update(sealed=True, cell_artifact=sealed, numerical_status=statuses[0])
        return result
    except (OSError, ValueError) as error:
        result["validation_error"] = str(error)
        return result
    finally:
        result["seconds"] = time.monotonic() - started
        (work / "run.json").write_text(json.dumps(result, indent=2) + "\n")
