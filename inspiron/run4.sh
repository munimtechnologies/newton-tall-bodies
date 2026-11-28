#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
#
# AMENDMENT-4.md: rerun the amendment-2 regrade of the AMENDMENT-3 rerun (results3/) with a
# 900-minute limit, through crosscheck_staged.py (same functions, staged saves), then grade
# everything with grade_run3.py.
#
# Uses, under $B (default ~/mv2-jobs/newton-2026-11-27):
#   venv-torch/   python with numpy, scipy, mpmath, torch
#   w-amend2/     the amendment-2 worktree used by run 3 (must have no tracked changes)
#   repo/         a clone whose origin/main has crosscheck_staged.py and grade_run3.py
#   results3/     the run-3 outputs (read only)
# Writes only $B/results4/.
#
# Launch:  systemd-run --user --unit=newton-run4 --collect --working-directory=$B bash $B/run4.sh
set -u
B="${B:-$HOME/mv2-jobs/newton-2026-11-27}"
PY="$B/venv-torch/bin/python"
R="$B/results4"
AW="$B/w-amend2"
S="$R/staged"
O="$R/amend2-long"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p "$R"

log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" | tee -a "$R/run4.log"; }

if [ -e "$R/STARTED.txt" ]; then
  log "results4/STARTED.txt already exists: refusing to start a second copy"; exit 3
fi
date -u +%Y-%m-%dT%H:%M:%SZ > "$R/STARTED.txt"
mkdir -p "$S" "$O"
git -C "$B/repo" show origin/main:crosscheck_staged.py > "$S/crosscheck_staged.py"
git -C "$B/repo" show origin/main:grade_run3.py > "$S/grade_run3.py"

{
  echo "== run4.sh environment, $(date -u)"
  hostname; nproc; free -g
  "$PY" -c 'import sys, numpy, scipy, mpmath, torch; print(sys.version.split()[0], numpy.__version__, scipy.__version__, mpmath.__version__, torch.__version__)'
  echo "repo origin/main $(git -C "$B/repo" rev-parse origin/main)"
  echo "w-amend2 HEAD=$(git -C "$AW" rev-parse HEAD) tracked_changes=[$(git -C "$AW" status --porcelain --untracked-files=no)]"
  if git -C "$AW" show HEAD:crosscheck_amend2.py | cmp -s - <(git -C "$B/repo" show origin/main:crosscheck_amend2.py); then
    echo "crosscheck_amend2.py at w-amend2 HEAD is identical to origin/main"
  else
    echo "crosscheck_amend2.py at w-amend2 HEAD differs from origin/main (w-amend2's copy is used)"
  fi
  sha256sum "$S/crosscheck_staged.py" "$S/grade_run3.py" \
            "$B/results3/newton-conefix-v2/conefix_results.json" \
            "$B/results3/newton-straddle-v1/straddle_results.json"
  echo "other python processes:"; pgrep -af "[p]ython" || true
} >> "$R/RUN-INFO.txt" 2>&1

if [ -n "$(git -C "$AW" status --porcelain --untracked-files=no 2>&1)" ] || [ ! -f "$AW/crosscheck_amend2.py" ]; then
  log "w-amend2 is missing crosscheck_amend2.py or has tracked changes: abort"
  echo "aborted: w-amend2 check failed" > "$R/DONE4.txt"; exit 4
fi

log "start amend2-long (timeout 900m)"
( cd "$AW" && PYTHONPATH="$AW" nice -n 10 timeout 900m "$PY" "$S/crosscheck_staged.py" \
      --conefix-json "$B/results3/newton-conefix-v2/conefix_results.json" \
      --straddle-json "$B/results3/newton-straddle-v1/straddle_results.json" \
      --out-dir "$O" > "$O/stdout.txt" 2> "$O/stderr.txt"; echo $? > "$O/exit.txt" )
log "end amend2-long exit=$(cat "$O/exit.txt")"

log "start grade_run3"
( cd "$S" && "$PY" grade_run3.py --b "$B" --amend "$O/amend2_results.json" --out "$R/grade_run3.json" \
      > "$R/grade_stdout.txt" 2> "$R/grade_stderr.txt"; echo $? > "$R/grade_exit.txt" )
log "end grade_run3 exit=$(cat "$R/grade_exit.txt")"

echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) amend2-long exit=$(cat "$O/exit.txt") grade exit=$(cat "$R/grade_exit.txt")" > "$R/DONE4.txt"
log "all done"
