#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# AMENDMENT-7.md: arm 8, rigorous interval enclosures of J_inf for the record bodies.
# Run as:
#   systemd-run --user --unit=newton-run8 --collect --working-directory=$HOME/mv2-jobs/newton-2026-11-27 \
#     bash $HOME/mv2-jobs/newton-2026-11-27/run8.sh <commit>
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
C="${1:?commit required}"
W="$B/w-cert"
O="$B/results8"
mkdir -p "$O"
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$O/run8.log"; }
date -u +%Y-%m-%dT%H:%M:%SZ > "$O/STARTED.txt"
if [ ! -d "$W" ]; then
  git -C "$B/repo" worktree add --detach "$W" "$C" >> "$O/run8.log" 2>&1 || { log "worktree add failed"; exit 2; }
fi
HEAD_C=$(git -C "$W" rev-parse HEAD)
DIRTY=$(git -C "$W" status --porcelain --untracked-files=no | wc -l)
{ echo "commit=$HEAD_C"; echo "requested=$C"; echo "tracked_changes=$DIRTY"; } > "$O/RUN-INFO.txt"
"$B/venv-torch/bin/python" -c "import mpmath, numpy, scipy, sys; print('python', sys.version.split()[0], 'mpmath', mpmath.__version__, 'numpy', numpy.__version__, 'scipy', scipy.__version__)" >> "$O/RUN-INFO.txt" 2>&1
case "$HEAD_C" in "$C"*) ;; *) log "w-cert not at $C"; exit 3;; esac
[ "$DIRTY" = "0" ] || { log "w-cert has tracked changes"; exit 4; }
[ -f "$W/AMENDMENT-7.md" ] || { log "AMENDMENT-7.md missing"; exit 5; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$W" || exit 6
log "start arm 8 job_certify (timeout 180m)"
timeout 180m "$B/venv-torch/bin/python" job_certify.py --root "$W" --out-dir "$O" \
  > "$O/stdout.txt" 2> "$O/stderr.txt"
EC=$?
echo "$EC" > "$O/exit.txt"
log "end arm 8 exit=$EC"
{ date -u +%Y-%m-%dT%H:%M:%SZ; echo "job_certify exit=$EC"; } > "$O/DONE8.txt"
