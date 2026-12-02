#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
# AMENDMENT-13.md: arm 7e. The SAME grade as arm 7d (grade_run7d.py in w-grade7d, unchanged; arm 7c code in
# w-push7c, unchanged; arm 7c state in results7c, unchanged), with a per-module time limit of 24 hours instead of
# 2 and stack dumps every 60 minutes. Before it, a timing diagnostic (not a gate) of one verify_poly call.
# Reads w-grade7d, w-push7c, results7c; writes only results7e*.
# Run as:
#   systemd-run --user --unit=newton-grade7e --collect --working-directory=$HOME/mv2-jobs/newton-2026-11-27 \
#     bash $HOME/mv2-jobs/newton-2026-11-27/r7e/run7e.sh
set -u
B="$HOME/mv2-jobs/newton-2026-11-27"
G="$B/w-grade7d"
R="$B/r7e"
O="$B/results7e"
if [ -e "$B/results7e-exit.txt" ]; then echo "results7e-exit.txt exists; not running again" >&2; exit 0; fi
exec 9>"$B/.lock7e"
flock -n 9 || { echo "another arm 7e run holds the lock" >&2; exit 8; }
[ -f "$G/grade_run7d.py" ] || { echo "missing $G/grade_run7d.py" > "$B/results7e-stderr.txt"; echo 2 > "$B/results7e-exit.txt"; exit 2; }
mkdir -p "$O"
{ echo "grade_commit=$(git -C "$G" rev-parse HEAD)"; echo "code_commit=$(git -C "$B/w-push7c" rev-parse HEAD)";
  echo "module_minutes=1440 dump_minutes=60"; date -u +started=%Y-%m-%dT%H:%M:%SZ; } > "$O/RUN-INFO.txt"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
cd "$B" || exit 7
# Diagnostic first (at most 70 minutes; its result never changes the grade).
timeout 70m "$B/venv-torch/bin/python" "$R/diag7e_timing.py" "$B/w-push7c" > "$O/diag7e-stdout.txt" 2> "$O/diag7e-stderr.txt"
echo "$?" > "$O/diag7e-exit.txt"
date -u +grade_started=%Y-%m-%dT%H:%M:%SZ >> "$O/RUN-INFO.txt"
"$B/venv-torch/bin/python" "$G/grade_run7d.py" --code-dir "$B/w-push7c" --state-dir "$B/results7c" \
  --out-dir "$O" --module-minutes 1440 --dump-minutes 60 > "$B/results7e-stdout.txt" 2> "$B/results7e-stderr.txt"
EC=$?
date -u +ended=%Y-%m-%dT%H:%M:%SZ >> "$O/RUN-INFO.txt"
echo "$EC" > "$B/results7e-exit.txt"
cp "$B/results7e-stdout.txt" "$B/results7e-stderr.txt" "$B/results7e-exit.txt" "$O/" 2>/dev/null
exit "$EC"
