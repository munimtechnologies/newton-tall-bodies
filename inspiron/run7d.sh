#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# AMENDMENT-12.md: arm 7d, arm 7c's test gate run one module per process, then arm 7c's own grade
# on the unchanged arm 7c state files. Reads results7c and w-push7c; writes only results7d*.
# Run as (after `git -C $B/repo worktree add --detach $B/w-grade7d origin/main`):
#   systemd-run --user --unit=newton-grade7d --collect --working-directory=$HOME/mv2-jobs/newton-2026-11-27 \
#     bash $HOME/mv2-jobs/newton-2026-11-27/w-grade7d/inspiron/run7d.sh
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
G="$B/w-grade7d"
O="$B/results7d"
if [ -e "$B/results7d-exit.txt" ]; then echo "results7d-exit.txt exists; not running again" >&2; exit 0; fi
exec 9>"$B/.lock7d"
flock -n 9 || { echo "another arm 7d run holds the lock" >&2; exit 8; }
[ -f "$G/grade_run7d.py" ] || { echo "missing $G/grade_run7d.py" > "$B/results7d-stderr.txt"; echo 2 > "$B/results7d-exit.txt"; exit 2; }
mkdir -p "$O"
{ echo "grade_commit=$(git -C "$G" rev-parse HEAD)"; echo "code_commit=$(git -C "$B/w-push7c" rev-parse HEAD)";
  date -u +started=%Y-%m-%dT%H:%M:%SZ; } > "$O/RUN-INFO.txt"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
cd "$B" || exit 7
"$B/venv-torch/bin/python" "$G/grade_run7d.py" --code-dir "$B/w-push7c" --state-dir "$B/results7c" \
  --out-dir "$O" > "$B/results7d-stdout.txt" 2> "$B/results7d-stderr.txt"
EC=$?
date -u +ended=%Y-%m-%dT%H:%M:%SZ >> "$O/RUN-INFO.txt"
echo "$EC" > "$B/results7d-exit.txt"
cp "$B/results7d-stdout.txt" "$B/results7d-stderr.txt" "$B/results7d-exit.txt" "$O/" 2>/dev/null
exit "$EC"
