# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Download zonoid20.py exactly as published with release v0.9.19 (sha256 checked against the value printed
by arm 21a) and the arm 20a results file (results20a/arm20a_results.json, published with the grade of arm 20a)."""
import hashlib
import json
import sys
import time
import urllib.request

REPO = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/"
ZONOID_URL = REPO + "v0.9.19/zonoid20.py"
ZONOID_SHA = "6538a3df8a97107f54c55f4b69d708fc982952ece364b7b681dc84bd9144c22b"   # results21a/stdout.txt
RESULT_URLS = [REPO + "main/results20a/arm20a_results.json", REPO + "v0.9.21/results20a/arm20a_results.json"]


def get(url):
    return urllib.request.urlopen(url, timeout=120).read()


data = get(ZONOID_URL)
sha = hashlib.sha256(data).hexdigest()
print("FETCH url=%s bytes=%d sha256=%s" % (ZONOID_URL, len(data), sha))
if sha != ZONOID_SHA:
    print("FETCH zonoid20.py sha256 MISMATCH (expected %s)" % ZONOID_SHA)
    sys.exit(1)
with open("zonoid20.py", "wb") as f:
    f.write(data)

res = None
# The results file is committed by the publish lane right after the run that filed this job; the job may
# start first. Retry for up to 15 minutes (the budget leaves 30 minutes of slack) before giving up.
for attempt in range(16):
    for url in RESULT_URLS:
        try:
            res = get(url)
            print("FETCH url=%s bytes=%d sha256=%s attempt=%d" % (url, len(res), hashlib.sha256(res).hexdigest(),
                                                               attempt + 1))
            break
        except Exception as exc:  # reported, never hidden
            print("FETCH failed url=%s error=%r attempt=%d" % (url, exc, attempt + 1), flush=True)
    if res is not None:
        break
    time.sleep(60)
if res is None:
    sys.exit(1)
R = json.loads(res.decode("utf-8"))
b = R["measure"]["M16"]["best"]
print("FETCH arm20a M16 body J=%r M=%r N=%r" % (b["J"], b["M"], b["N"]))
with open("arm20a_results.json", "wb") as f:
    f.write(res)
print("FETCH ok")
