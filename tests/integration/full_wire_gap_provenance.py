"""Snapshot provenance for the auxiliary driver; never a physics certificate.

The producer must be a trusted supervised run. The verifier requires a manifest
SHA supplied OUTSIDE that manifest and stages exactly the bytes it hashes.
Reading the unverified source path afterwards is not authorized by this API.
"""
import hashlib
import json
import os
from pathlib import Path


def _encoded(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def _digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def producer_context(executable, config, arguments, environment, native_abi):
    """Caller supplies the reviewed arguments, environment and producer ABI."""
    if not native_abi or not isinstance(native_abi, str):
        raise ValueError("explicit producer ABI required")
    if not all(isinstance(x, str) for x in arguments):
        raise ValueError("arguments must be strings")
    if not all(isinstance(k, str) and isinstance(v, str) for k, v in environment.items()):
        raise ValueError("environment must contain strings")
    return dict(executable_sha256=_digest(executable), config_sha256=_digest(config),
                arguments=list(arguments), environment=dict(environment), native_abi=native_abi)


def context_identity(context):
    return hashlib.sha256(_encoded(context)).hexdigest()


def write_manifest(path, context, snapshot):
    """Seal a completed trusted producer output; does not make arbitrary data trusted."""
    manifest = dict(schema=1, context=context, context_identity=context_identity(context),
                    snapshot_sha256=_digest(snapshot), snapshot_bytes=Path(snapshot).stat().st_size)
    payload = _encoded(manifest)
    with Path(path).open("xb") as stream:
        stream.write(payload)
    return hashlib.sha256(payload).hexdigest()


def verify_and_stage(manifest_path, trusted_manifest_sha256, expected_context, snapshot, staged_path):
    """Verify independent pins and copy verified bytes to a NEW caller-owned file.

    The caller must keep that private staged file unchanged until the native
    structural reader consumes it. This function does not populate a cache.
    """
    with Path(manifest_path).open("rb") as stream:
        payload = stream.read(1024 * 1024 + 1)
    if len(payload) > 1024 * 1024 or hashlib.sha256(payload).hexdigest() != trusted_manifest_sha256:
        raise ValueError("manifest differs from independently trusted pin")
    manifest = json.loads(payload)
    if set(manifest) != {"schema", "context", "context_identity", "snapshot_sha256", "snapshot_bytes"}:
        raise ValueError("unexpected manifest fields")
    if manifest["schema"] != 1 or manifest["context"] != expected_context:
        raise ValueError("producer/config/arguments/environment/ABI mismatch")
    if manifest["context_identity"] != context_identity(expected_context):
        raise ValueError("context identity mismatch")
    created = False
    target = Path(staged_path)
    try:
        fd = os.open(target, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        created = True
        with os.fdopen(fd, "wb") as out:
            digest = hashlib.sha256()
            count = 0
            with Path(snapshot).open("rb") as source:
                while chunk := source.read(1024 * 1024):
                    out.write(chunk)
                    digest.update(chunk)
                    count += len(chunk)
            if digest.hexdigest() != manifest["snapshot_sha256"] or count != manifest["snapshot_bytes"]:
                raise ValueError("snapshot differs from trusted manifest")
    except BaseException:
        if created:
            target.unlink()
        raise
    return manifest["context_identity"]


def verified_resume_environment(manifest_path, trusted_manifest_sha256, expected_context, snapshot, staged_path):
    """Supervisor-only handoff; no solve is launched and no trust is inferred."""
    identity = verify_and_stage(manifest_path, trusted_manifest_sha256, expected_context, snapshot, staged_path)
    return {"FULL_WIRE_GAP_RESUME": str(Path(staged_path).resolve()),
            "FULL_WIRE_GAP_RESUME_ID": identity}


def validate_point_cache_extension(parent, child, parent_identity, child_identity, theta, native_abi):
    """Check a trusted producer's ONE-point extension before sealing its output.

    Parent bytes MUST already be independently authenticated and privately
    staged. Child MUST come from the supervised pinned producer. This checks
    structure/prefix/operator preservation, never certifies arbitrary samples.
    Only the explicitly named native ABI is supported; no ABI inference.
    """
    import math
    import struct

    if native_abi != "gfortran-little-i32-real64-complex128":
        raise ValueError("unsupported snapshot ABI")
    for identity in (parent_identity, child_identity):
        if len(identity) != 64 or any(c not in "0123456789abcdefABCDEF" for c in identity):
            raise ValueError("invalid snapshot identity")
    if not math.isfinite(theta) or abs(theta) > 4:
        raise ValueError("invalid appended phase")

    def header(stream, identity):
        raw = stream.read(89)
        if len(raw) != 89 or raw[:17] != b"8BKP_GAP_CACHE_V1" or raw[17:81] != identity.encode("ascii"):
            raise ValueError("snapshot header mismatch")
        n, count = struct.unpack("<ii", raw[81:])
        if n < 1 or not 0 <= count <= 100000:
            raise ValueError("invalid snapshot dimensions")
        return n, count

    with Path(parent).open("rb") as old, Path(child).open("rb") as new:
        n, count = header(old, parent_identity)
        child_n, child_count = header(new, child_identity)
        if child_n != n or child_count != count + 1:
            raise ValueError("not a single-point extension")
        matrix_bytes = 32 * n * n
        if os.fstat(old.fileno()).st_size != 104 + matrix_bytes + 24 * count:
            raise ValueError("parent snapshot size mismatch")
        if os.fstat(new.fileno()).st_size != 104 + matrix_bytes + 24 * child_count:
            raise ValueError("child snapshot size mismatch")
        remaining = matrix_bytes
        while remaining:
            size = min(remaining, 1024 * 1024)
            a, b = old.read(size), new.read(size)
            if len(a) != size or a != b:
                raise ValueError("operator bytes changed")
            remaining -= size
        appended = []
        for field in range(3):
            a, b = old.read(8 * count), new.read(8 * child_count)
            if len(a) != 8 * count or len(b) != 8 * child_count or a != b[:8 * count]:
                raise ValueError("cached sample prefix changed")
            values = struct.unpack("<" + "d" * child_count, b)
            if not all(math.isfinite(x) for x in values):
                raise ValueError("nonfinite sample")
            if field == 0:
                if any(abs(x) > 4 for x in values) or len(set(values)) != child_count:
                    raise ValueError("invalid or duplicate phase")
                if b[-8:] != struct.pack("<d", theta):
                    raise ValueError("wrong appended phase")
            elif field == 1:
                lower = values
            elif any(lo < 0 or lo > hi for lo, hi in zip(lower, values)):
                raise ValueError("invalid point interval")
            appended.append(values[-1])
        for stream in (old, new):
            if stream.read(15) != b"END_SNAPSHOT_V1" or stream.read(1):
                raise ValueError("invalid snapshot trailer")
    return dict(dimension=n, parent_samples=count, samples=child_count,
                theta=appended[0], point_gap=[appended[1], appended[2]])


def validate_cell_cache_snapshot(points, cells, point_identity, cell_identity, native_abi,
                                 *, anchor=None, anchor_identity=None):
    """Bind a supervised producer's completed cells to authenticated A/T and R.

    Points and optional anchor MUST be independently authenticated private staged
    files; cells MUST be output of the reviewed supervised producer, with its
    successful cell-save status checked by the caller. This validates consistency,
    not the mathematical truth of arbitrary bounds. No manifest is sealed here.
    """
    import math
    import struct

    if native_abi != "gfortran-little-i32-real64-complex128":
        raise ValueError("unsupported snapshot ABI")
    for identity in (point_identity, cell_identity):
        if not isinstance(identity, str) or len(identity) != 64 or any(c not in "0123456789abcdefABCDEF" for c in identity):
            raise ValueError("invalid snapshot identity")

    def compare(left, right, remaining):
        while remaining:
            size = min(remaining, 1024 * 1024)
            x, y = left.read(size), right.read(size)
            if len(x) != size or x != y:
                raise ValueError("operator or inverse bytes changed")
            if not all(math.isfinite(v[0]) for v in struct.iter_unpack("<d", x)):
                raise ValueError("nonfinite matrix")
            remaining -= size

    with Path(points).open("rb") as point, Path(cells).open("rb") as cell:
        ph, ch = point.read(89), cell.read(93)
        if len(ph) != 89 or ph[:17] != b"8BKP_GAP_CACHE_V1" or ph[17:81] != point_identity.encode("ascii"):
            raise ValueError("point header mismatch")
        if len(ch) != 93 or ch[:17] != b"8BKP_GAP_CELLS_V1" or ch[17:81] != cell_identity.encode("ascii"):
            raise ValueError("cell header mismatch")
        n, samples = struct.unpack("<ii", ph[81:])
        cn, count, inverse = struct.unpack("<iii", ch[81:])
        if n < 1 or cn != n or not 0 <= samples <= 100000 or not 0 <= count <= 100000 or inverse not in (0, 1):
            raise ValueError("invalid cell dimensions")
        if os.fstat(point.fileno()).st_size != 104 + 32 * n * n + 24 * samples:
            raise ValueError("point size mismatch")
        if os.fstat(cell.fileno()).st_size != 105 + (32 + 16 * inverse) * n * n + 76 * count:
            raise ValueError("cell size mismatch")
        compare(point, cell, 32 * n * n)
        point.seek(24 * samples, os.SEEK_CUR)
        if point.read(15) != b"END_SNAPSHOT_V1" or point.read(1):
            raise ValueError("point trailer mismatch")
        if bool(inverse) != (anchor is not None):
            raise ValueError("inverse presence differs from reviewed context")
        if inverse:
            if not isinstance(anchor_identity, str) or len(anchor_identity) != 64 or any(c not in "0123456789abcdefABCDEF" for c in anchor_identity):
                raise ValueError("invalid anchor identity")
            with Path(anchor).open("rb") as key:
                header = key.read(94)
                if len(header) != 94 or header[:18] != b"8BKP_GAP_ANCHOR_V1" or header[18:82] != anchor_identity.encode("ascii"):
                    raise ValueError("anchor header mismatch")
                an, theta = struct.unpack("<id", header[82:])
                if an != n or theta != 0. or os.fstat(key.fileno()).st_size != 107 + 16 * n * n:
                    raise ValueError("anchor dimensions mismatch")
                compare(key, cell, 16 * n * n)
                if key.read(13) != b"END_ANCHOR_V1" or key.read(1):
                    raise ValueError("anchor trailer mismatch")
        seen = set()
        for _ in range(count):
            raw = cell.read(76)
            if len(raw) != 76:
                raise ValueError("truncated cell")
            values = struct.unpack("<9di", raw)
            left, right = values[:2]
            if not all(math.isfinite(x) for x in values[:9]) or not -4 <= left < right <= 4:
                raise ValueError("invalid cell interval")
            if any(x < 0 for x in values[2:9]) or values[9] not in (0, 1):
                raise ValueError("invalid cell bound or flag")
            if (left, right) in seen:
                raise ValueError("duplicate cell in native export")
            seen.add((left, right))
        if cell.read(12) != b"END_CELLS_V1" or cell.read(1):
            raise ValueError("cell trailer mismatch")
    return dict(dimension=n, cells=count, inverse_present=bool(inverse))


def seal_cell_cache_snapshot(manifest_path, *, context, cells, report, returncode,
                             timed_out, points, anchor=None):
    """Seal a completed supervised cell output after reference authentication.

    Caller has joined the reviewed pinned producer, reconstructed its context,
    and owns immutable output files. Completion arguments are observations of
    that child, never authorization supplied by its output. Reference mappings
    contain verify_and_stage arguments with independently trusted manifest pins.
    Reference producer contexts may differ (for example an older point cache
    and a separately computed anchor). Exact A/T/R bytes bind those references
    to this output; the recorded pins identify the authenticated references,
    not a claim that their producer contexts equal the cell producer context.
    A returned manifest records reuse provenance, not a physical certificate.
    """
    import tempfile

    if timed_out or returncode != 0:
        raise ValueError("cell producer did not complete successfully")
    statuses = []
    with Path(report).open(encoding="ascii") as stream:
        for line in stream:
            if line.startswith("# cell_snapshot_status="):
                statuses.append(line.strip())
    if statuses != ["# cell_snapshot_status=0"]:
        raise ValueError("missing, failed or duplicate cell-save status")
    # Authentication copies references into private files; do not reopen their
    # original paths for structural comparison after verification.
    with tempfile.TemporaryDirectory(prefix="8bkp-cell-seal-") as tmp:
        root = Path(tmp)
        point_id = verify_and_stage(**points, staged_path=root / "points")
        anchor_id = None
        if anchor is not None:
            anchor_id = verify_and_stage(**anchor, staged_path=root / "anchor")
        payload_id = context_identity(context)
        summary = validate_cell_cache_snapshot(
            root / "points", cells, point_id, payload_id, context["native_abi"],
            anchor=root / "anchor" if anchor is not None else None,
            anchor_identity=anchor_id)
        artifact_context = dict(kind="completed-bloch-cells-v1", producer_context=context,
                                payload_identity=payload_id,
                                point_manifest_sha256=points["trusted_manifest_sha256"],
                                anchor_manifest_sha256=anchor["trusted_manifest_sha256"] if anchor is not None else None)
        pin = write_manifest(manifest_path, artifact_context, cells)
    return dict(manifest_sha256=pin, context=artifact_context, **summary)


def verified_cell_resume_environment(manifest_path, trusted_manifest_sha256,
                                     expected_context, snapshot, staged_path):
    """Stage pinned cells and hand off their native producer identity.

    Caller supplies the independently reviewed artifact context including the
    reference manifest pins, and keeps the staged file private/immutable until
    native consumption. The outer manifest identity is NOT the native payload
    identity. This helper launches nothing and does not validate cell bounds.
    """
    required = {"kind", "producer_context", "payload_identity",
                "point_manifest_sha256", "anchor_manifest_sha256"}
    if set(expected_context) != required or expected_context["kind"] != "completed-bloch-cells-v1":
        raise ValueError("unexpected cell artifact context")
    producer = expected_context["producer_context"]
    if not isinstance(producer, dict) or producer.get("native_abi") != "gfortran-little-i32-real64-complex128":
        raise ValueError("unsupported cell producer ABI")
    identity = context_identity(producer)
    if expected_context["payload_identity"] != identity:
        raise ValueError("nested payload identity mismatch")
    for key in ("point_manifest_sha256", "anchor_manifest_sha256"):
        pin = expected_context[key]
        if key == "anchor_manifest_sha256" and pin is None:
            continue
        if not isinstance(pin, str) or len(pin) != 64 or any(c not in "0123456789abcdefABCDEF" for c in pin):
            raise ValueError("invalid cell reference pin")
    verify_and_stage(manifest_path, trusted_manifest_sha256, expected_context, snapshot, staged_path)
    target = Path(staged_path)
    try:
        with target.open("rb") as stream:
            if stream.read(81) != b"8BKP_GAP_CELLS_V1" + identity.encode("ascii"):
                raise ValueError("cell payload header identity mismatch")
    except BaseException:
        target.unlink()
        raise
    return {"FULL_WIRE_GAP_CELLS": str(target.resolve()), "FULL_WIRE_GAP_CELLS_ID": identity}
