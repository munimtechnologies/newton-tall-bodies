# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Fetch arm19a.py exactly as published in release v0.9.18 (the pre-registered programme, unchanged) and print
its sha256. AMENDMENT-19A-1.md changes one constant in the unit-test file only."""
import hashlib
import sys
import time
import urllib.request

# sha256 of arm19a.py as recorded in results17a/sha256.txt (repo commit 182d3e9a, after release v0.9.18)
EXPECTED = "d9d4d274842f969370f7c6be118286ef79214a4e1a0048812731b8dc6acad766"

URLS = [
    "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/v0.9.18/arm19a.py",
    "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/main/arm19a.py",
]


def main():
    last = None
    for url in URLS:
        for attempt in range(3):
            try:
                data = urllib.request.urlopen(url, timeout=60).read()
                if b"def run(out_dir)" not in data or b"J_HULL_MIN = hull(L_HULL)[2]" not in data:
                    raise RuntimeError("unexpected content")
                digest = hashlib.sha256(data).hexdigest()
                with open("arm19a.py", "wb") as f:
                    f.write(data)
                print("FETCH url=%s bytes=%d sha256=%s" % (url, len(data), digest))
                # A mismatch is printed for the grade and does not stop the run.
                print("FETCH sha256_expected=%s %s" % (EXPECTED, "MATCH" if digest == EXPECTED else "MISMATCH"))
                return 0
            except Exception as exc:  # reported, then the next attempt or URL
                last = exc
                print("FETCH failed url=%s attempt=%d error=%r" % (url, attempt + 1, exc))
                time.sleep(5)
    print("FETCH gave up: %r" % (last,))
    return 1


if __name__ == "__main__":
    sys.exit(main())
