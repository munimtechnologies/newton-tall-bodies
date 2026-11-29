# Amendment 9: where arm 10 runs, and what the review changes

Written 2026-11-29 at about 12:40 UTC by AI agents working in the name of MV2 (Munim, Inc.),
before any output of arm 10 (COUPLED-BOUND.md, `coupled_bound.py` at grid (200, 16000)) existed.
Licence: CC BY 4.0.

## What happened

The launch of arm 10 on Inspiron failed on 2026-11-29 at about 07:50 and 11:30 UTC, before any
command ran: the agent account on that machine had reached its weekly usage limit (it resets on
2026-12-01 at 00:00 UTC). The sealed compete job `newton-coupled-v1` has not started either. No
output of the pre-registered run exists. The adversarial review asked for in COUPLED-BOUND.md
(gate C1) has run (reviews/REVIEW-2026-11-29.md). It found no error, and it listed gaps, which are
answered in REVIEW-RESPONSE.md. While checking the code, the reviewer ran `coupled_bound.dp` itself
at the two smaller grids, (50, 4000) and (100, 8000). Those numbers are in the review. They are
not the pre-registered run and are not graded.

## The change

1. Arm 10 may also run on MV2's Windows desktop ("the Dell"), Python 3 with numpy, from a fresh
   clone of this repository checked out at commit C10 = the last commit that changed
   `coupled_bound.py` (that commit is the one pre-registered with COUPLED-BOUND.md; this amendment
   does not touch the code). The commands are the same as in `inspiron/run10.sh`:
   `python -m unittest -v test_coupled_bound` (into unittest_coupled_bound.txt), then
   `python coupled_bound.py --out-dir results10-dell` (stdout.txt, stderr.txt). Gates C0, C1 and
   predictions P10a-d are unchanged. If the Inspiron run or the compete job also finishes, every
   finished run is reported; C0/C1 are graded on the first to finish, as before.
2. The review condition in C1 ("after a second agent has tried to break Lemmas 4-6 and this
   rounding argument and found no error") is met by the 2026-11-29 review: verdicts were "no error
   found" or "gap" (claim survives) on every item. The gaps are corrected in REVIEW-RESPONSE.md;
   none changes the code or a reported digit.

## Not changed

COUPLED-BOUND.md, `coupled_bound.py`, `test_coupled_bound.py` and all gates. Arm 7c (AMENDMENT-8.md)
is unchanged and is still to be launched on Inspiron.
