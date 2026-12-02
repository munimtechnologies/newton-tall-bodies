# Grade: all-bodies inradius check below half height (PREREG-ALLBODIES-HALF.md)

MV2 of Munim, Inc., graded 2026-12-02 about 22:45 UTC. Text CC BY 4.0. Graded by AI agents working in MV2's
name against PREREG-ALLBODIES-HALF.md, which was committed 2026-12-01 before any run. **No human has checked this
grade.** As the pre-registration says, this is a diagnostic of the method on the ceiling path with the perimeter
known. It is **not a floor**.

## The run

* Plan `allbodies-half` of `run_from_repo.py`, run on Inspiron by `inspiron/run_queue_1202.sh` at commit
  `e1d200982a46531d6d925cabdb7a0c9c96958e92`. Python 3.14.4, numpy 2.5.5. Started 18:31:30 UTC, ended 18:31:53
  UTC on 2026-12-02, exit 0.
* Outputs, unchanged: `results-allbodies-half/allbodies_half_results.json`, `stdout.txt`,
  `unittest_allbodies_half.txt`, `COMMIT.txt`, `sha256.txt`; `runner-stdout.txt` with the home directory shown as ~.

## Gates

| gate | result | evidence |
| --- | --- | --- |
| H0 tests | **pass** | test_allbodies_half: Ran 5, OK, no skips (Lemma H on random concave bodies, split = unsplit quadrature, Hoelder halves, C_t >= Hoelder) |
| H1 resolution | **pass** | lower-half integral 0.601883910 (n = 200) vs 0.601881501 (n = 400), relative 4.0e-6 < 1e-5 |
| H2 reproduction | **pass** | C0 total 1.6727101117644323 vs GRADE-INRADIUS.md 1.6727101117644307 |

## Values (n = 400)

| quantity | value |
| --- | --- |
| lower half, inradius cost int_0^(1/2) C_t dt | 0.601881501 |
| lower half, Hoelder only (pi/6) | 0.523598706 (pi/6 = 0.523598776) |
| upper half, Hoelder (pi/3) | 1.047197263 (pi/3 = 1.047197551) |
| **C_H = lower inradius + pi/3** | **1.6490790519208036** |
| C0 total (inradius on both halves, ceiling path) | 1.6727101117644323 |
| gain below 1/2 | 0.07828272512590728 |
| share of the total gain below 1/2 | 0.7681269530839985 |

## Predictions

| prediction | result |
| --- | --- |
| PH1 (70%) C_H in [1.640, 1.657], point guess 1.649 | **held** (1.64908) |
| PH2 (85%) gain below 1/2 >= 0.07 | **held** (0.07828) |
| PH3 (99%) C_H > pi/2 | **held** (1.64908 > 1.57080) |
| PH4 (70%) share below 1/2 in [0.70, 0.85] | **held** (0.768) |

## What it means (rule of the pre-registration)

PH3 held, so a programme of the Theorem H form, which uses the inradius lemma only below half height where it
holds for every body, is **not capped at pi/2 by the ceiling path**. That path is the one that pins the coupled
method of COUPLED-BOUND.md (now at 1.459, GRADE-COUPLED-SPLIT.md) to at most pi/2. From arm 13c onward we use the
Theorem H form and drop the C0 restriction. This does not show that the all-bodies inradius programme beats
pi/2. Another path could still be cheaper. That question goes to the 13c and 13s programmes (PREREG-ARM13C.md,
PREREG-ARM13S.md), which are queued.

## Limits

This is one fixed path, not a minimum over paths, so it is not a lower bound on min J_inf. Quadrature uses a
written error estimate. Made with AI agents working in MV2's name.
