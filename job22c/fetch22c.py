# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Downloads for arm 22c/22d (PREREG-ARM22C.md):

- zonoid20.py exactly as published with release v0.9.19 (sha256 as printed by arms 21a, 22a and 22L);
- arm22a.py exactly as published with release v0.9.21 (pinned by the tag; its sha256 is printed and compared
  with the one recorded in results22L/RUN-INFO.txt, a difference being reported, not fatal);
- the arm 22a results file results22a/arm22_m32_results.json, published with the grade of arm 22a. Its M = 32
  body must carry the value printed in results22a/stdout.txt.
"""
import hashlib
import json
import sys
import time
import urllib.request

REPO = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/"
PINNED = [
    ("zonoid20.py", REPO + "v0.9.19/zonoid20.py",
     "6538a3df8a97107f54c55f4b69d708fc982952ece364b7b681dc84bd9144c22b"),
    ("arm22a.py", REPO + "v0.9.21/job22a/arm22a.py",
     "b6994e93c6138f4892b872c1e05fbbe4c843f7e7db9ddb01f8011e3a1484f7ad"),
]
RESULT_URL = REPO + "main/results22a/arm22_m32_results.json"
M32_J = 2.1402417518072956          # results22a/stdout.txt, SUMMARY best_J


def get(url):
    return urllib.request.urlopen(url, timeout=120).read()


def main():
    for name, url, want in PINNED:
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
        sha = hashlib.sha256(data).hexdigest()
        print("FETCH url=%s bytes=%d sha256=%s" % (url, len(data), sha))
        if sha != want:
            if name == "zonoid20.py":      # this hash was printed by three earlier jobs: a mismatch is fatal
                print("FETCH %s sha256 MISMATCH (expected %s)" % (name, want))
                return 1
            # arm22a.py is pinned by its release tag. The expected hash is the one arm 22L recorded on another
            # machine and could not be recomputed when this job was written, so a difference is reported (and
            # must be reported in the grade) but does not stop the job.
            print("FETCH %s sha256 DIFFERS from results22L/RUN-INFO.txt (%s)" % (name, want))
        else:
            print("FETCH %s sha256 matches" % name)
        with open(name, "wb") as f:
            f.write(data)

    # The results file is committed by the publish lane right after the run that filed this job; the job may
    # start first. Retry for up to 40 minutes before giving up.
    res = None
    for attempt in range(40):
        try:
            res = get(RESULT_URL)
            print("FETCH url=%s bytes=%d sha256=%s attempt=%d"
                  % (RESULT_URL, len(res), hashlib.sha256(res).hexdigest(), attempt + 1))
            break
        except Exception as exc:  # reported, never hidden
            print("FETCH failed url=%s error=%r attempt=%d" % (RESULT_URL, exc, attempt + 1), flush=True)
            time.sleep(60)
    if res is None:
        return 1
    R = json.loads(res.decode("utf-8"))
    b = R["measure"]["M32"]
    print("FETCH arm22a M32 body J=%r M=%r N=%r" % (b["J"], b["M"], b["N"]))
    if not (float(b["J"]) == M32_J and int(b["M"]) == 32 and int(b["N"]) == 40):
        print("FETCH arm22a body is not the graded one (expected J=%r M=32 N=40)" % M32_J)
        return 1
    with open("arm22_m32_results.json", "wb") as f:
        f.write(res)
    print("FETCH ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
