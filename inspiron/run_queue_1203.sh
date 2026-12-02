#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
#
# Second Inspiron batch of pre-registered plans of github.com/munimtechnologies/newton-tall-bodies while the shared
# compete queue stays blocked on memory (filed 2026-12-02 by the engineering run 20261202T220633Z). Each plan is
# run_from_repo.py at the current main commit, exactly as its compete job would run it; only the machine differs.
# Three lanes at nice 10:
#   lane 1: floor-verify (arm 10v, PREREG-FLOOR-VERIFY.md), then coupled-fine-A (arm 10b plan A, PREREG-COUPLED-FINE.md)
#   lane 2: arm13s-A (PREREG-ARM13S.md)      lane 3: arm13c-A (PREREG-ARM13C.md)
# A plan that already has plan-exit.txt is skipped, so a restart never redoes finished work.
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
Q="$B/q1203"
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

( run_plan floor-verify 600; run_plan coupled-fine-A 720 ) &
run_plan arm13s-A 900 &
run_plan arm13c-A 900 &
wait
date -u +%FT%TZ > "$Q/ALL-DONE.txt"
