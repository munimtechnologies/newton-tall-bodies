#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# AMENDMENT-8.md: arm 7c, the resumable record push (job_push_resume.py).
# Safe to start again after a reboot with the SAME commit: it continues in results7c from the last
# completed refinement level. It refuses a different commit, refuses to run twice at once (flock),
# and does nothing once DONE7C.txt exists. Each session writes its own stdout-sN / stderr-sN / exit-sN.
# Run as:
#   systemd-run --user --unit=newton-run7c --collect --working-directory=$HOME/mv2-jobs/newton-2026-11-27 \
#     bash $HOME/mv2-jobs/newton-2026-11-27/run7c.sh <commit>
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
C="${1:?commit required}"
W="$B/w-push7c"
O="$B/results7c"
mkdir -p "$O"
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$O/run7c.log"; }
exec 9>"$O/.lock"
flock -n 9 || { log "another session holds the lock; not starting"; exit 8; }
if [ -f "$O/DONE7C.txt" ]; then log "DONE7C.txt exists; nothing to do"; exit 0; fi
if [ ! -d "$W" ]; then
  git -C "$B/repo" worktree add --detach "$W" "$C" >> "$O/run7c.log" 2>&1 || { log "worktree add failed"; exit 2; }
fi
HEAD_C=$(git -C "$W" rev-parse HEAD)
DIRTY=$(git -C "$W" status --porcelain --untracked-files=no | wc -l)
case "$HEAD_C" in "$C"*) ;; *) log "w-push7c is at $HEAD_C, not $C"; exit 3;; esac
[ "$DIRTY" = "0" ] || { log "w-push7c has tracked changes"; exit 4; }
[ -f "$W/AMENDMENT-8.md" ] || { log "AMENDMENT-8.md missing"; exit 5; }
if [ -f "$O/RUN-INFO.txt" ]; then
  FIRST=$(sed -n 's/^commit=//p' "$O/RUN-INFO.txt" | head -1)
  [ "$FIRST" = "$HEAD_C" ] || { log "results7c was started at $FIRST; refusing to continue at $HEAD_C"; exit 6; }
else
  { echo "commit=$HEAD_C"; echo "requested=$C"; echo "tracked_changes=$DIRTY"; } > "$O/RUN-INFO.txt"
  "$B/venv-torch/bin/python" -c "import mpmath, numpy, scipy, torch, sys; print('python', sys.version.split()[0], 'mpmath', mpmath.__version__, 'numpy', numpy.__version__, 'scipy', scipy.__version__, 'torch', torch.__version__)" >> "$O/RUN-INFO.txt" 2>&1
fi
N=$(ls "$O"/exit-s*.txt 2>/dev/null | wc -l)
S=$((N + 1))
while [ -e "$O/stdout-s$S.txt" ]; do S=$((S + 1)); done
echo "session $S $(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$O/STARTED.txt"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
cd "$W" || exit 7
log "session $S: start job_push_resume (timeout 720m)"
timeout 720m "$B/venv-torch/bin/python" job_push_resume.py --results3 "$B/results3" --out-dir "$O" \
  > "$O/stdout-s$S.txt" 2> "$O/stderr-s$S.txt"
EC=$?
echo "$EC" > "$O/exit-s$S.txt"
log "session $S: end exit=$EC"
if [ "$EC" = "0" ]; then
  cp "$O/stdout-s$S.txt" "$O/stdout.txt"
  { date -u +%Y-%m-%dT%H:%M:%SZ; echo "sessions=$S"; echo "job_push_resume exit=0"; } > "$O/DONE7C.txt"
fi
