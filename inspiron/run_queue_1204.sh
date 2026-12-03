#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
#
# Third Inspiron batch of pre-registered plans of github.com/munimtechnologies/newton-tall-bodies while the shared
# compete queue stays blocked on memory (first filed 2026-12-02 by the engineering run 20261202T231707Z; two lanes
# added 2026-12-03 by run 20261203T010530Z). Each plan is run_from_repo.py at the current main commit, exactly as
# its compete job would run it; only the machine differs. Three lanes run side by side:
#   floor-verify-split (arm 10w, PREREG-FLOOR-VERIFY-SPLIT.md: the 1.459 / 1.440 floors with directed rounding)
#   finite-split-A     (arm 12s, PREREG-FINITE-SPLIT.md: finite-height floors with Lemma F7, grid 100 x 8000)
#   finite-split-B     (arm 12s, the same on the grid 200 x 16000)
# Start it only after queue 1203 (newton-q1203) has finished, so the two never share the four cores.
# A plan that already has plan-exit.txt is skipped, so a restart never redoes finished work.
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
Q="$B/q1204"
PY="$B/venv-torch/bin/python"
cd "$Q" || exit 2
{
  date -u +%FT%TZ
  uname -a
  nproc
  free -g
  "$PY" -c "import sys, numpy; print('python', sys.version.split()[0], 'numpy', numpy.__version__)"
} > "$Q/RUN-INFO.txt" 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

run_plan() {   # run_plan PLAN MINUTES
  local plan="$1" mins="$2" d="$Q/results-$1"
  if [ -e "$d/plan-exit.txt" ]; then
    echo "SKIP $plan (already finished)" >> "$Q/queue.log"
    return 0
  fi
  mkdir -p "$d"
  date -u +%FT%TZ > "$d/STARTED.txt"
  echo "START $plan $(date -u +%FT%TZ)" >> "$Q/queue.log"
  PYTHONUNBUFFERED=1 nice -n 10 timeout "${mins}m" "$PY" "$Q/run_from_repo.py" "$plan" "$d" \
    > "$d/runner-stdout.txt" 2> "$d/runner-stderr.txt"
  local rc=$?
  echo "$rc" > "$d/plan-exit.txt"
  date -u +%FT%TZ > "$d/DONE.txt"
  echo "END $plan exit=$rc $(date -u +%FT%TZ)" >> "$Q/queue.log"
}

# three single-threaded lanes side by side (Inspiron has four threads; each plan needs well under 1 GB)
run_plan floor-verify-split 600 &
run_plan finite-split-A 360 &
run_plan finite-split-B 720 &
wait
date -u +%FT%TZ > "$Q/ALL-DONE.txt"
