"""Prepare an isolated cgroup-v2 for a future joint worker; never launches it.

An external operator must delegate a cgroup with memory already enabled.  This
module does not move the calling process or modify its parent group.  A real
kernel enforcement test and the worker launcher remain required before use.
"""
import ctypes
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def _filesystem_type(path):
    # Linux statfs f_type is the first native long; reserve ample aligned space
    # for the remaining fields. No child is spawned before cgroup entry.
    class StatFS(ctypes.Structure):
        _fields_ = [('f_type', ctypes.c_long), ('rest', ctypes.c_byte * 248)]
    data = StatFS()
    libc = ctypes.CDLL(None, use_errno=True)
    libc.statfs.argtypes = [ctypes.c_char_p, ctypes.POINTER(StatFS)]
    libc.statfs.restype = ctypes.c_int
    if libc.statfs(os.fsencode(path), ctypes.byref(data)) != 0:
        error = ctypes.get_errno()
        raise OSError(error, os.strerror(error), str(path))
    return 'cgroup2fs' if data.f_type == 0x63677270 else 'other'


def prepare_joint_group(delegated_parent):
    """Create one empty owned group with strict memory controls, or fail closed."""
    parent = Path(delegated_parent).resolve(strict=True)
    if not parent.is_dir() or _filesystem_type(parent) != 'cgroup2fs':
        raise ValueError('delegated cgroup-v2 directory required')
    if not os.access(parent, os.W_OK | os.X_OK):
        raise PermissionError('cgroup parent is not delegated to this process')
    if 'memory' not in (parent / 'cgroup.subtree_control').read_text().split():
        raise ValueError('memory controller is not enabled for descendants')
    group = Path(tempfile.mkdtemp(prefix='8bandkp-joint-', dir=parent))
    try:
        if (group / 'cgroup.procs').read_text().split():
            raise ValueError('new cgroup is not empty')
        for name, expected in [('memory.max', '500000000'), ('memory.swap.max', '0'),
                               ('memory.oom.group', '1')]:
            (group / name).write_text(expected)
            if (group / name).read_text().strip() != expected:
                raise ValueError('cgroup control did not retain requested value: ' + name)
        return group
    except BaseException as error:
        try:
            group.rmdir()
        except OSError as cleanup_error:
            raise RuntimeError(f'owned empty cgroup could not be removed: {group}') from cleanup_error
        raise error


def _enter_and_exec(group, argv):
    """Dedicated child only: join an empty prepared group before exec."""
    group = Path(group).resolve(strict=True)
    if not group.name.startswith('8bandkp-joint-') or _filesystem_type(group) != 'cgroup2fs':
        raise ValueError('owned cgroup-v2 child required')
    if not argv or not os.path.isabs(argv[0]):
        raise ValueError('absolute worker executable required')
    controls = [('memory.max', '500000000'), ('memory.swap.max', '0'), ('memory.oom.group', '1')]
    for name, expected in controls:
        if (group / name).read_text().strip() != expected:
            raise ValueError('unexpected cgroup control: ' + name)
    if (group / 'cgroup.procs').read_text().split():
        raise ValueError('prepared group is not empty')
    pid = str(os.getpid())
    (group / 'cgroup.procs').write_text(pid)
    if pid not in (group / 'cgroup.procs').read_text().split():
        raise RuntimeError('worker did not join cgroup')
    for name, expected in controls:
        if (group / name).read_text().strip() != expected:
            raise RuntimeError('cgroup control changed before exec: ' + name)
    os.execve(argv[0], argv, {'PATH': '/usr/bin:/bin', 'LC_ALL': 'C',
                              'OMP_NUM_THREADS': '1', 'MKL_NUM_THREADS': '1', 'OPENBLAS_NUM_THREADS': '1'})


def _group_populated(group):
    rows = [line.split() for line in (group / 'cgroup.events').read_text().splitlines()]
    values = [row[1] for row in rows if len(row) == 2 and row[0] == 'populated']
    if len(values) != 1 or values[0] not in ('0', '1'):
        raise ValueError('invalid cgroup population state')
    return values[0] == '1'


def _kill_direct(worker):
    try:
        worker.kill()
    except ProcessLookupError:
        # The child may have exited between poll() and kill().
        pass


def run_joint_worker(delegated_parent, argv, *, timeout, cwd):
    """Launch a dedicated child in an owned group; not yet a certified policy."""
    if not argv or not os.path.isabs(argv[0]) or not all(isinstance(x, str) for x in argv):
        raise ValueError('absolute worker executable and string arguments required')
    if not math.isfinite(timeout) or not 1 <= timeout <= 120:
        raise ValueError('timeout must lie in [1,120] seconds')
    group = prepare_joint_group(delegated_parent)
    worker = None
    try:
        if not (group / 'cgroup.kill').exists() or _group_populated(group):
            raise ValueError('empty killable cgroup required')
        worker = subprocess.Popen([sys.executable, str(Path(__file__).resolve()), '--enter', str(group), *argv],
                                  cwd=cwd, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                  stderr=subprocess.DEVNULL, start_new_session=True,
                                  env={'PATH': '/usr/bin:/bin', 'LC_ALL': 'C'})
        timed_out = False
        try:
            code = worker.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            try:
                (group / 'cgroup.kill').write_text('1')
            finally:
                if worker.poll() is None:
                    _kill_direct(worker)
            code = worker.wait(timeout=5)
        if _group_populated(group):
            (group / 'cgroup.kill').write_text('1')
            raise RuntimeError('worker left cgroup descendants; no result accepted')
        return dict(returncode=code, timed_out=timed_out)
    finally:
        if worker is not None and worker.poll() is None:
            try:
                (group / 'cgroup.kill').write_text('1')
            finally:
                _kill_direct(worker)
                worker.wait(timeout=5)
        # Preserve the owned group for investigation if any process remains.
        if not _group_populated(group):
            group.rmdir()


if __name__ == '__main__':
    if len(sys.argv) < 4 or sys.argv[1] != '--enter':
        raise SystemExit('usage: --enter OWNED_CGROUP ABSOLUTE_WORKER [ARG ...]')
    _enter_and_exec(sys.argv[2], sys.argv[3:])
