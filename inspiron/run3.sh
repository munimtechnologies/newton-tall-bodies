#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
#
# AMENDMENT-3.md: rerun of the four pre-registered newton-tall-bodies jobs on a CPU-only
# Linux host, at their pinned commits, in a Python environment that has torch.
#
# Layout expected under $B (default ~/mv2-jobs/newton-2026-11-27):
#   venv-torch/                 python with numpy, scipy, mpmath, torch
#   w-conefix  @ ade9c6a        arm 3 (newton-conefix-v2)
#   w-straddle @ 744339e        arm 4 (newton-straddle-v1)
#   w-lz       @ 9db7028        arm 2 (newton-lz-v1)
#   w-tall     @ 4ef58af        arm 1 (newton-tall-v1)
#   w-amend2   @ a commit with crosscheck_amend2.py (amendment 2 regrade)
# Outputs go to $B/results3/<job>/ (stdout.txt, stderr.txt, exit.txt, job outputs).
# The killed first run's outputs in $B/results/ are never written to.
#
# Schedule (4 slow threads; every process is single-threaded):
#   phase A, in parallel: arm 3, arm 4, arm 2
#   phase B, once arms 3 and 4 have exited: arm 1 (2 workers) in parallel with the
#            amendment-2 regrade of the rerun, then the same regrade on the killed run's
#            partial arm-3 output (exploratory record only)
#   DONE3.txt with every exit code once everything has exited.
#
# Launch so it outlives the shell that starts it, e.g.
#   systemd-run --user --unit=newton-run3 --collect -p WorkingDirectory=$B bash $B/run3.sh
set -u
B="${B:-$HOME/mv2-jobs/newton-2026-11-27}"
PY="$B/venv-torch/bin/python"
R="$B/results3"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONUNBUFFERED=1
mkdir -p "$R"

log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" | tee -a "$R/run3.log"; }

if [ -e "$R/STARTED.txt" ]; then
  log "results3/STARTED.txt already exists: refusing to start a second copy"; exit 3
fi
date -u +%Y-%m-%dT%H:%M:%SZ > "$R/STARTED.txt"

# ---- environment record and pinned-commit check -------------------------------------
{
  echo "== run3.sh environment, $(date -u)"
  hostname; nproc; free -g
  "$PY" -c 'import sys, numpy, scipy, mpmath, torch; print(sys.version.split()[0], numpy.__version__, scipy.__version__, mpmath.__version__, torch.__version__)'
} >> "$R/RUN-INFO.txt" 2>&1

declare -A PIN=(
  [w-conefix]=ade9c6a4fb8b9ace1769344784e1e59938b5fbbc
  [w-straddle]=744339ee9d80a6cc9c64d0187482b007aff33db6
  [w-lz]=9db70283520014efeb1bc71ad881955b6d5e18b0
  [w-tall]=4ef58af104797cf1037726aed7afca59451e836d
)
bad=0
for w in "${!PIN[@]}"; do
  head=$(git -C "$B/$w" rev-parse HEAD 2>&1)
  dirty=$(git -C "$B/$w" status --porcelain --untracked-files=no 2>&1)
  echo "$w HEAD=$head expected=${PIN[$w]} tracked_changes=[${dirty}]" >> "$R/RUN-INFO.txt"
  if [ "$head" != "${PIN[$w]}" ] || [ -n "$dirty" ]; then bad=1; fi
done
AW="$B/w-amend2"
if [ ! -f "$AW/crosscheck_amend2.py" ]; then AW=""; fi
echo "amend2 worktree: ${AW:-MISSING} $( [ -n "$AW" ] && git -C "$AW" rev-parse HEAD )" >> "$R/RUN-INFO.txt"
if [ "$bad" != 0 ]; then
  log "a pinned worktree is not at its pre-registered commit or has tracked changes: abort"
  echo "aborted: pin check failed" > "$R/DONE3.txt"; exit 4
fi

# ---- one job: name, worktree, minutes, script and args --------------------------------
job() {
  local name=$1 wt=$2 min=$3; shift 3
  mkdir -p "$R/$name"
  log "start $name in $wt (timeout ${min}m): $*"
  ( cd "$B/$wt" && nice -n 10 timeout "${min}m" "$PY" "$@" \
        > "$R/$name/stdout.txt" 2> "$R/$name/stderr.txt"; echo $? > "$R/$name/exit.txt" )
  log "end $name exit=$(cat "$R/$name/exit.txt")"
}

regrade() {  # name, conefix json, straddle json (may be empty)
  local name=$1 cj=$2 sj=$3
  mkdir -p "$R/$name"
  if [ -z "$AW" ] || [ ! -f "$cj" ]; then
    log "skip $name (amend2 worktree or $cj missing)"; echo skipped > "$R/$name/exit.txt"; return
  fi
  log "start $name on $cj"
  local extra=()
  if [ -n "$sj" ] && [ -f "$sj" ]; then extra=(--straddle-json "$sj"); fi
  ( cd "$AW" && nice -n 10 timeout 90m "$PY" crosscheck_amend2.py --conefix-json "$cj" \
        "${extra[@]}" --out-dir "$R/$name" \
        > "$R/$name/stdout.txt" 2> "$R/$name/stderr.txt"; echo $? > "$R/$name/exit.txt" )
  log "end $name exit=$(cat "$R/$name/exit.txt")"
}

# ---- phase A ---------------------------------------------------------------------------
job newton-conefix-v2  w-conefix  200 job_conefix.py  --out-dir "$R/newton-conefix-v2" & P3=$!
job newton-straddle-v1 w-straddle 150 job_straddle.py --out-dir "$R/newton-straddle-v1" & P4=$!
job newton-lz-v1       w-lz       360 job_lz.py       --out-dir "$R/newton-lz-v1" & P2=$!
wait "$P3" "$P4"

# ---- phase B ---------------------------------------------------------------------------
job newton-tall-v1 w-tall 360 run_all.py --out-dir "$R/newton-tall-v1" --workers 2 & P1=$!
regrade amend2 "$R/newton-conefix-v2/conefix_results.json" "$R/newton-straddle-v1/straddle_results.json"
regrade amend2-killed-run "$B/results/newton-conefix-v2/conefix_results.json" \
        "$B/results/newton-straddle-v1/straddle_results.json"
wait "$P2" "$P1"

{
  date -u +%Y-%m-%dT%H:%M:%SZ
  for d in newton-conefix-v2 newton-straddle-v1 newton-lz-v1 newton-tall-v1 amend2 amend2-killed-run; do
    echo "$d exit=$(cat "$R/$d/exit.txt" 2>/dev/null || echo missing)"
  done
} > "$R/DONE3.txt"
log "all done"
