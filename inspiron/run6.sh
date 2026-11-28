#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Arm 6 (AMENDMENT-5.md): exact-rim re-evaluation. Run as:
#   systemd-run --user --unit=newton-run6 --collect --working-directory=$HOME/mv2-jobs/newton-2026-11-27 \
#     bash $HOME/mv2-jobs/newton-2026-11-27/run6.sh <commit>
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
C="${1:?commit required}"
OUT="$B/results6"
mkdir -p "$OUT"
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$OUT/run6.log"; }
date -u +%Y-%m-%dT%H:%M:%SZ > "$OUT/STARTED.txt"
if [ ! -d "$B/w-exact" ]; then
  git -C "$B/repo" worktree add --detach "$B/w-exact" "$C" >> "$OUT/run6.log" 2>&1 || { log "worktree add failed"; exit 2; }
fi
HEAD_C=$(git -C "$B/w-exact" rev-parse HEAD)
DIRTY=$(git -C "$B/w-exact" status --porcelain --untracked-files=no | wc -l)
{ echo "commit=$HEAD_C"; echo "requested=$C"; echo "tracked_changes=$DIRTY"; } > "$OUT/RUN-INFO.txt"
case "$HEAD_C" in "$C"*) ;; *) log "w-exact not at $C"; exit 3;; esac
[ "$DIRTY" = "0" ] || { log "w-exact has tracked changes"; exit 4; }
[ -f "$B/w-exact/AMENDMENT-5.md" ] || { log "AMENDMENT-5.md missing"; exit 5; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$B/w-exact" || exit 6
log "start job_exact (timeout 600m)"
timeout 600m "$B/venv-torch/bin/python" job_exact.py --results3 "$B/results3" --out-dir "$OUT" \
  > "$OUT/stdout.txt" 2> "$OUT/stderr.txt"
EC=$?
echo "$EC" > "$OUT/exit.txt"
log "end job_exact exit=$EC"
{ date -u +%Y-%m-%dT%H:%M:%SZ; echo "job_exact exit=$EC"; } > "$OUT/DONE6.txt"
