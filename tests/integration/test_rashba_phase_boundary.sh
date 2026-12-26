#!/bin/bash
# Single-point wire gap check at Bx=6 T and kz=0. The original 720ba28
# fixture used Bz=6 T. The change to Bx in 782ac03 retained both limits.
# This sample alone cannot establish a phase boundary or Majorana modes.
# Args: <topologicalAnalysis_exe> <config_file>
set -euo pipefail

exec python3 "$(dirname "$0")/verify_rashba_detuning.py" "$1" "$2" --aligned
