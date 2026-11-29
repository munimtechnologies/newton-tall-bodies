#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# LOWER-BOUND.md: arm 9, rigorous lower bound on min J_inf (gates L0, L1; predictions P9a-c).
# Run as:
#   systemd-run --user --unit=newton-run9 --collect --working-directory=$HOME/mv2-jobs/newton-2026-11-27 \
#     bash $HOME/mv2-jobs/newton-2026-11-27/run9.sh <commit>
# Refuses to start if results9 already exists (never overwrites).
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
C="${1:?commit required}"
W="$B/w-lb"
O="$B/results9"
[ -e "$O" ] && { echo "results9 exists; refusing to overwrite" >&2; exit 7; }
mkdir -p "$O"
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$O/run9.log"; }
date -u +%Y-%m-%dT%H:%M:%SZ > "$O/STARTED.txt"
if [ ! -d "$W" ]; then
  git -C "$B/repo" worktree add --detach "$W" "$C" >> "$O/run9.log" 2>&1 || { log "worktree add failed"; exit 2; }
fi
HEAD_C=$(git -C "$W" rev-parse HEAD)
DIRTY=$(git -C "$W" status --porcelain --untracked-files=no | wc -l)
{ echo "commit=$HEAD_C"; echo "requested=$C"; echo "tracked_changes=$DIRTY"; } > "$O/RUN-INFO.txt"
"$B/venv-torch/bin/python" -c "import mpmath, sys; print('python', sys.version.split()[0], 'mpmath', mpmath.__version__)" >> "$O/RUN-INFO.txt" 2>&1
case "$HEAD_C" in "$C"*) ;; *) log "w-lb not at $C"; exit 3;; esac
[ "$DIRTY" = "0" ] || { log "w-lb has tracked changes"; exit 4; }
[ -f "$W/LOWER-BOUND.md" ] || { log "LOWER-BOUND.md missing"; exit 5; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
cd "$W" || exit 6
log "start arm 9 tests"
timeout 60m "$B/venv-torch/bin/python" -m unittest -v test_lower_bound > "$O/unittest_lower_bound.txt" 2>&1
log "tests exit=$?"
log "start arm 9 lower_bound (timeout 120m)"
timeout 120m "$B/venv-torch/bin/python" lower_bound.py --out-dir "$O" > "$O/stdout.txt" 2> "$O/stderr.txt"
EC=$?
echo "$EC" > "$O/exit.txt"
log "end arm 9 exit=$EC"
{ date -u +%Y-%m-%dT%H:%M:%SZ; echo "lower_bound exit=$EC"; } > "$O/DONE9.txt"
