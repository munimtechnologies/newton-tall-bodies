# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Run the unit tests (recorded, not blocking), then the pre-registered study."""
import io
import json
import os
import sys
import unittest


def main():
    out = sys.argv[sys.argv.index("--out-dir") + 1] if "--out-dir" in sys.argv else "out"
    os.makedirs(out, exist_ok=True)
    buf = io.StringIO()
    suite = unittest.defaultTestLoader.loadTestsFromName("test_newton_hull")
    res = unittest.TextTestRunner(stream=buf, verbosity=2).run(suite)
    with open(os.path.join(out, "unittest.txt"), "w") as fh:
        fh.write(buf.getvalue())
    with open(os.path.join(out, "unittest.json"), "w") as fh:
        json.dump({"ran": res.testsRun, "failures": len(res.failures), "errors": len(res.errors),
                   "skipped": len(res.skipped), "ok": res.wasSuccessful()}, fh, indent=1)
    print(buf.getvalue(), flush=True)
    import job
    job.main()


if __name__ == "__main__":
    main()
