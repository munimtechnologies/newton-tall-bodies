# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Downloads for arm 22g (PREREG-ARM22G.md).

- job22f/sqp22f.py and job22f/fetch22e.py exactly as committed in newton-tall-bodies commit
  a4d555355fecb6153b19567fb1ecc0c349b7cb65 (release v0.9.29, PREREG-ARM22F.md). A commit hash names one fixed
  content, so this pins both files; their sha256 values are printed for the grade.
- then fetch22e.main(): zonoid20.py (v0.9.19) and arm22a.py (v0.9.21), both sha256-pinned there, and the arm 22c
  results file with the converged M = 32 body (J = 2.140226909024852).
"""
import hashlib
import sys
import time
import urllib.request

COMMIT = "a4d555355fecb6153b19567fb1ecc0c349b7cb65"
BASE = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/" + COMMIT + "/job22f/"
FILES = ("sqp22f.py", "fetch22e.py")
MARKERS = {"sqp22f.py": b"def sqp(fam, e, Y0, deadline, tr", "fetch22e.py": b"def main():"}


def get(url):
    return urllib.request.urlopen(url, timeout=120).read()


def main():
    for name in FILES:
        url = BASE + name
        data = None
        for attempt in range(5):
            try:
                data = get(url)
                break
            except Exception as exc:  # reported, never hidden
                print("FETCH failed url=%s error=%r attempt=%d" % (url, exc, attempt + 1), flush=True)
                time.sleep(30)
        if data is None:
            return 1
        print("FETCH url=%s bytes=%d sha256=%s" % (url, len(data), hashlib.sha256(data).hexdigest()), flush=True)
        if MARKERS[name] not in data:
            print("FETCH %s does not contain its expected definition" % name)
            return 1
        with open(name, "wb") as f:
            f.write(data)
    import importlib
    importlib.invalidate_caches()   # fetch22e.py was written after this interpreter started
    import fetch22e
    return fetch22e.main()


if __name__ == "__main__":
    sys.exit(main())
