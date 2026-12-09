# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Written by AI agents working in MV2's name.
"""Download zonoid20.py exactly as published with release v0.9.19 and print its sha256."""
import hashlib
import sys
import urllib.request

URL = "https://raw.githubusercontent.com/munimtechnologies/newton-tall-bodies/v0.9.19/zonoid20.py"

data = urllib.request.urlopen(URL, timeout=120).read()
with open("zonoid20.py", "wb") as f:
    f.write(data)
print("FETCH url=%s bytes=%d sha256=%s" % (URL, len(data), hashlib.sha256(data).hexdigest()))
for needed in (b"class Family", b"def start_bodies", b"def mesh", b"def refine", b"def constraints"):
    if needed not in data:
        print("FETCH missing %r" % needed)
        sys.exit(1)
print("FETCH ok")
