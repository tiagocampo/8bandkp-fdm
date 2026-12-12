"""Inspect a persisted worker without treating cross-namespace PIDs as dead jobs.

UNKNOWN requires polling the original exec session, never automatic restarting.
"""
import json
import os
from pathlib import Path
import sys

state = json.loads(Path(sys.argv[1]).read_text())
observation = state['status']
if observation == 'RUNNING':
    if state.get('pid_namespace') != os.readlink('/proc/self/ns/pid'):
        observation = 'UNKNOWN_OTHER_OR_UNRECORDED_PID_NAMESPACE'
    else:
        try:
            ticks = (Path('/proc') / str(state['pid']) / 'stat').read_text().split()[21]
            observation = 'LIVE_WORKER' if ticks == state['process_start_ticks'] else 'WORKER_PID_REUSED'
        except FileNotFoundError:
            observation = 'WORKER_NOT_FOUND'
print(json.dumps({'recorded_status': state['status'], 'observation': observation,
                  'automatic_restart_authorized': False}))
