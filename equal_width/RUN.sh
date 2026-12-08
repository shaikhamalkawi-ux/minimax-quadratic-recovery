#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p output
python code/run_pilot.py > output/replay.log
python code/verify_equal_width.py > output/equal_width_replay.log
python code/verify_witness.py > output/witness_replay.log
