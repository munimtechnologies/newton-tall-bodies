#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
#
# PREREG-THRESHOLD.md: run arm 5 (job_threshold.py) on the CPU-only Linux host, in its own
# worktree, at low priority next to the AMENDMENT-3 rerun (which keeps priority).
#   $B/w-threshold  worktree of origin/main at a commit that contains job_threshold.py
#   outputs in $B/results-threshold/ (stdout.txt, stderr.txt, exit.txt, threshold_results.json)
# Launch:
#   systemd-run --user --unit=newton-threshold --collect --working-directory=$B bash $B/run_threshold.sh
set -u
B="${B:-$HOME/mv2-jobs/newton-2026-11-27}"
PY="$B/venv-torch/bin/python"
R="$B/results-threshold"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
if [ -e "$R/STARTED.txt" ]; then echo "already started" >&2; exit 3; fi
mkdir -p "$R"
date -u +%Y-%m-%dT%H:%M:%SZ > "$R/STARTED.txt"
{
  echo "== run_threshold.sh, $(date -u)"; hostname
  echo "w-threshold HEAD=$(git -C "$B/w-threshold" rev-parse HEAD)"
  echo "tracked_changes=[$(git -C "$B/w-threshold" status --porcelain --untracked-files=no)]"
  "$PY" -c 'import sys, numpy, scipy, mpmath; print(sys.version.split()[0], numpy.__version__, scipy.__version__, mpmath.__version__)'
} > "$R/RUN-INFO.txt" 2>&1
( cd "$B/w-threshold" && nice -n 19 timeout 150m "$PY" job_threshold.py --out-dir "$R" \
      > "$R/stdout.txt" 2> "$R/stderr.txt"; echo $? > "$R/exit.txt" )
date -u +%Y-%m-%dT%H:%M:%SZ > "$R/DONE.txt"
