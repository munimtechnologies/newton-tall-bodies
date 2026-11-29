#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# COUPLED-BOUND.md: arm 10, coupled level-set lower bound on min J_inf (gates C0, C1; P10a-d).
# Run as:
#   systemd-run --user --unit=newton-run10 --collect --working-directory=$HOME/mv2-jobs/newton-2026-11-27 \
#     bash $HOME/mv2-jobs/newton-2026-11-27/run10.sh <commit> [suffix]
# Writes results10<suffix>/ (suffix e.g. -r2 after a reboot). Refuses to overwrite an existing folder.
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
C="${1:?commit required}"
SFX="${2:-}"
W="$B/w-cb"
O="$B/results10$SFX"
[ -e "$O" ] && { echo "$O exists; refusing to overwrite" >&2; exit 7; }
mkdir -p "$O"
log() { echo "$(date -u +%Y-%m-%dT%H:%M:%SZ) $*" >> "$O/run10.log"; }
date -u +%Y-%m-%dT%H:%M:%SZ > "$O/STARTED.txt"
if [ ! -d "$W" ]; then
  git -C "$B/repo" worktree add --detach "$W" "$C" >> "$O/run10.log" 2>&1 || { log "worktree add failed"; exit 2; }
fi
HEAD_C=$(git -C "$W" rev-parse HEAD)
DIRTY=$(git -C "$W" status --porcelain --untracked-files=no | wc -l)
{ echo "commit=$HEAD_C"; echo "requested=$C"; echo "tracked_changes=$DIRTY"; } > "$O/RUN-INFO.txt"
"$B/venv-torch/bin/python" -c "import numpy, sys; print('python', sys.version.split()[0], 'numpy', numpy.__version__)" >> "$O/RUN-INFO.txt" 2>&1
case "$HEAD_C" in "$C"*) ;; *) log "w-cb not at $C"; exit 3;; esac
[ "$DIRTY" = "0" ] || { log "w-cb has tracked changes"; exit 4; }
[ -f "$W/COUPLED-BOUND.md" ] || { log "COUPLED-BOUND.md missing"; exit 5; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
cd "$W" || exit 6
log "start arm 10 tests"
timeout 60m "$B/venv-torch/bin/python" -m unittest -v test_coupled_bound > "$O/unittest_coupled_bound.txt" 2>&1
log "tests exit=$?"
log "start arm 10 coupled_bound (timeout 150m)"
timeout 150m "$B/venv-torch/bin/python" coupled_bound.py --out-dir "$O" > "$O/stdout.txt" 2> "$O/stderr.txt"
EC=$?
echo "$EC" > "$O/exit.txt"
log "end arm 10 exit=$EC"
{ date -u +%Y-%m-%dT%H:%M:%SZ; echo "coupled_bound exit=$EC"; } > "$O/DONE10.txt"
