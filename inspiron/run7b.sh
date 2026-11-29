#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Re-run of run7.sh (AMENDMENT-6.md: arm 6b, then arm 7) after Inspiron rebooted mid-run on
# 2026-11-28 (NOTE-RUN7-REBOOT.md). Same code, same commit, same steps, same timeouts. The only
# change: it writes to NEW folders results6b-r2 and results7-r2, so the interrupted run's files in
# results6b and results7 are kept untouched. It refuses to start if either new folder exists.
# Run as:
#   systemd-run --user --unit=newton-run7b --collect --working-directory=$HOME/mv2-jobs/newton-2026-11-27 \
#     bash $HOME/mv2-jobs/newton-2026-11-27/run7b.sh <commit>
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
C="${1:?commit required}"
W="$B/w-push"
O6="$B/results6b-r2"
O7="$B/results7-r2"
if [ -e "$O6" ] || [ -e "$O7" ]; then
  echo "results6b-r2 or results7-r2 already exists; refusing to overwrite" >&2
  exit 7
fi
mkdir -p "$O6" "$O7"
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$O7/run7.log"; }
date -u +%Y-%m-%dT%H:%M:%SZ > "$O7/STARTED.txt"
if [ ! -d "$W" ]; then
  git -C "$B/repo" worktree add --detach "$W" "$C" >> "$O7/run7.log" 2>&1 || { log "worktree add failed"; exit 2; }
fi
HEAD_C=$(git -C "$W" rev-parse HEAD)
DIRTY=$(git -C "$W" status --porcelain --untracked-files=no | wc -l)
{ echo "commit=$HEAD_C"; echo "requested=$C"; echo "tracked_changes=$DIRTY"; echo "rerun_of=run7.sh (interrupted by reboot)"; } > "$O7/RUN-INFO.txt"
"$B/venv-torch/bin/python" -c "import mpmath, numpy, scipy, sys; print('python', sys.version.split()[0], 'mpmath', mpmath.__version__, 'numpy', numpy.__version__, 'scipy', scipy.__version__)" >> "$O7/RUN-INFO.txt" 2>&1
cp "$O7/RUN-INFO.txt" "$O6/RUN-INFO.txt"
case "$HEAD_C" in "$C"*) ;; *) log "w-push not at $C"; exit 3;; esac
[ "$DIRTY" = "0" ] || { log "w-push has tracked changes"; exit 4; }
[ -f "$W/AMENDMENT-6.md" ] || { log "AMENDMENT-6.md missing"; exit 5; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
cd "$W" || exit 6

log "start arm 6b job_exact (timeout 120m)"
timeout 120m "$B/venv-torch/bin/python" job_exact.py --results3 "$B/results3" --out-dir "$O6" \
  > "$O6/stdout.txt" 2> "$O6/stderr.txt"
EC6=$?
echo "$EC6" > "$O6/exit.txt"
log "end arm 6b exit=$EC6"
{ date -u +%Y-%m-%dT%H:%M:%SZ; echo "job_exact exit=$EC6"; } > "$O6/DONE6B.txt"

log "start arm 7 job_push (timeout 720m)"
timeout 720m "$B/venv-torch/bin/python" job_push.py --results3 "$B/results3" --out-dir "$O7" \
  > "$O7/stdout.txt" 2> "$O7/stderr.txt"
EC7=$?
echo "$EC7" > "$O7/exit.txt"
log "end arm 7 exit=$EC7"
{ date -u +%Y-%m-%dT%H:%M:%SZ; echo "job_exact exit=$EC6"; echo "job_push exit=$EC7"; } > "$O7/DONE7.txt"
