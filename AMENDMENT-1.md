# Amendment 1 to PREREG.md (arm 1, job newton-tall-v1)

Written 2026-11-27, while newton-tall-v1 was still queued and before any of its output
existed. Made with AI agents working in MV2's name (Munim, Inc.).

1. **No change to arm 1's code, runs or pass rules.** Its verdicts will be reported
   exactly as `summary.json` grades them.
2. **Known weakness of P1's 1e-7 agreement rule.** The independent check of arm 1
   (`richardson_check` in `newton_hull.py`) uses one fixed rim polygon per level. At each
   switch between cone apices, it carries an O(h^2) error whose coefficient depends on
   where the exact switch angle falls between polygon vertices. Plain Richardson
   extrapolation does not remove that term. Over a body's rim triangles, its size can
   reach about 1e-7 at 2^15 samples, the same size as the tolerance.
3. **What we will do.** We will re-check every arm-1 body whose P1 verdict depends on that
   rule with `verify_poly.py` (rotation-averaged, see its docstring), and report both
   numbers. If the two disagree, we will say so. The original arm-1 verdict stays on
   record either way.
4. **A second arm** (PREREG-LZ.md, job newton-lz-v1) starts from LZ's own class E_1 and
   uses the rotation-averaged check from the outset.
