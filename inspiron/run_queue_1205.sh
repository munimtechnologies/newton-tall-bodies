#!/bin/bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
# Queue 1205 on Inspiron: runs MV2's pre-registered plans of
# github.com/munimtechnologies/newton-tall-bodies at the current main commit, one at a time,
# single-threaded, each with its own time cap. Re-running skips plans that already have plan-exit.txt.
# Usage: bash run_queue_1205.sh   (its folder must also hold run_arm14.py, run_arm15.py and run_from_repo.py)
set -u
Q="$(cd "$(dirname "$0")" && pwd)"
PY="$HOME/mv2-jobs/newton-2026-11-27/venv-torch/bin/python"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
cd "$Q" || exit 2
echo "queue-start $(date -u +%FT%TZ)" >> queue.log
{
  echo "host $(hostname) $(uname -srm)"
  echo "started $(date -u +%FT%TZ)"
  "$PY" -c "import sys, numpy; print('python', sys.version.split()[0], 'numpy', numpy.__version__)"
  sha256sum run_queue_1205.sh run_arm14.py run_arm15.py run_from_repo.py
} > RUN-INFO.txt 2>&1

run() {
  name="$1"; limit="$2"; shift 2
  d="$Q/results-$name"
  if [ -f "$d/plan-exit.txt" ]; then echo "skip $name (done)" >> queue.log; return; fi
  mkdir -p "$d"
  echo "begin $name $(date -u +%FT%TZ) limit=$limit" >> queue.log
  timeout --signal=TERM --kill-after=120 "$limit" "$PY" -u "$@" "$d" > "$d/runner-stdout.txt" 2> "$d/runner-stderr.txt"
  rc=$?
  echo "$rc" > "$d/plan-exit.txt"
  echo "end $name rc=$rc $(date -u +%FT%TZ)" >> queue.log
}

# Order = priority. arm14 (PREREG-ARM14.md) first: it decides the next research step.
run arm14              5h  run_arm14.py
run arm15              4h  run_arm15.py
run arm13q             6h  run_from_repo.py arm13q
run finite-verify-B1b 12h  run_from_repo.py finite-verify-B1b
run finite-verify-B2a 12h  run_from_repo.py finite-verify-B2a
run finite-verify-B2b 12h  run_from_repo.py finite-verify-B2b
run finite-verify-E   12h  run_from_repo.py finite-verify-E

date -u +%FT%TZ > ALL-DONE.txt
echo "queue-done $(date -u +%FT%TZ)" >> queue.log
