# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Downloads for the sparse-assembly check (TOOL-SPARSE.md): zonoid20.py exactly as published with release
v0.9.19 (sha256 pinned, as in job22e/fetch22e.py; a mismatch is fatal) and the arm 22c results file, whose
converged M = 32 body must carry the value printed in results22c/stdout.txt."""
import hashlib
import json
import sys
import time
import urllib.request

REPO = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/"
Z_URL = REPO + "v0.9.19/zonoid20.py"
Z_SHA = "6538a3df8a97107f54c55f4b69d708fc982952ece364b7b681dc84bd9144c22b"
RESULT_URL = REPO + "main/results22c/arm22_m32c_results.json"
M32C_J = 2.140226909024852          # results22c/stdout.txt, SUMMARY best_J


def get(url, tries=5, wait=30):
    for attempt in range(tries):
        try:
            return urllib.request.urlopen(url, timeout=120).read()
        except Exception as exc:  # reported, never hidden
            print("FETCH failed url=%s error=%r attempt=%d" % (url, exc, attempt + 1), flush=True)
            time.sleep(wait)
    return None


def main():
    data = get(Z_URL)
    if data is None:
        return 1
    sha = hashlib.sha256(data).hexdigest()
    print("FETCH url=%s bytes=%d sha256=%s" % (Z_URL, len(data), sha))
    if sha != Z_SHA:
        print("FETCH zonoid20.py sha256 MISMATCH (expected %s)" % Z_SHA)
        return 1
    with open("zonoid20.py", "wb") as f:
        f.write(data)
    res = get(RESULT_URL)
    if res is None:
        return 1
    print("FETCH url=%s bytes=%d sha256=%s" % (RESULT_URL, len(res), hashlib.sha256(res).hexdigest()))
    b = json.loads(res.decode("utf-8"))["measure"]["M32_continue"]
    if not (float(b["J"]) == M32C_J and int(b["M"]) == 32 and int(b["N"]) == 40):
        print("FETCH arm22c body is not the graded one (expected J=%r M=32 N=40)" % M32C_J)
        return 1
    with open("arm22_m32c_results.json", "wb") as f:
        f.write(res)
    print("FETCH ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
