#!/usr/bin/env bash
# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
# Arm 22L (PREREG-ARM22L.md): the arm 22a/22b programme of tag v0.9.21, unchanged, with a 1200-minute budget,
# on Inspiron. Expects in $Q: arm22a.py, test_arm22a.py, fetch22a.py (from tag v0.9.21), zonoid20.py and
# arm20a_results.json (written by fetch22a.py), and venv/ with numpy and scipy.
# Run as: systemd-run --user --unit=newton-arm22L --collect -p CPUWeight=1 -p MemoryMax=4G \
#           --working-directory=$HOME/mv2-jobs/newton-arm22L bash $HOME/mv2-jobs/newton-arm22L/run22L.sh
set -u
Q="$HOME/mv2-jobs/newton-arm22L"
cd "$Q" || exit 7
if [ -e "$Q/ALL-DONE.txt" ]; then echo "ALL-DONE.txt exists; not running again" >&2; exit 0; fi
exec 9>"$Q/.lock22L"
flock -n 9 || { echo "another arm 22L run holds the lock" >&2; exit 8; }
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONUNBUFFERED=1
PY="$Q/venv/bin/python"
date -u +started=%Y-%m-%dT%H:%M:%SZ > RUN-INFO.txt
hostname >> RUN-INFO.txt
sha256sum arm22a.py test_arm22a.py fetch22a.py zonoid20.py arm20a_results.json run22L.sh >> RUN-INFO.txt 2>&1
"$PY" -c "import sys, numpy, scipy; print('python', sys.version.split()[0], 'numpy', numpy.__version__, 'scipy', scipy.__version__)" >> RUN-INFO.txt 2>&1
"$PY" -m unittest -v test_arm22a > unittest_arm22a.txt 2>&1
echo "unittest_exit=$?" >> RUN-INFO.txt
"$PY" arm22a.py --stage m32 --out "$Q/results-arm22La" --budget-minutes 1200 > stdout-m32.txt 2> stderr-m32.txt &
P1=$!
"$PY" arm22a.py --stage n80 --out "$Q/results-arm22Lb" --budget-minutes 1200 > stdout-n80.txt 2> stderr-n80.txt &
P2=$!
wait "$P1"; echo "m32_exit=$?" >> RUN-INFO.txt
wait "$P2"; echo "n80_exit=$?" >> RUN-INFO.txt
date -u +ended=%Y-%m-%dT%H:%M:%SZ >> RUN-INFO.txt
sha256sum stdout-*.txt results-arm22La/* results-arm22Lb/* > SHA256SUMS.txt 2>&1
touch ALL-DONE.txt
D='E:/MV2-Pursuit/work/inspiron-results/newton-arm22L'
for i in 1 2 3 4 5 6; do
  if ssh -o BatchMode=yes -o ConnectTimeout=30 dell "mkdir -p '$D'" && \
     scp -o BatchMode=yes -o ConnectTimeout=30 -r RUN-INFO.txt SHA256SUMS.txt fetch22a.txt unittest_arm22a.txt \
       stdout-m32.txt stderr-m32.txt stdout-n80.txt stderr-n80.txt results-arm22La results-arm22Lb "dell:$D/"; then
    date -u > COPIED.txt
    break
  fi
  sleep 600
done
