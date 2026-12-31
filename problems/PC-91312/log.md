# Research record for PC-091312

This is a summary of the work, not a complete trajectory.

2026-12-31 16:43 +08:00 — Reviewed the problem and the listed results.

Compared the size-independent variational result in #13500 with the one-phase estimate of Zhang and Cui. Used the second harmonic at both endpoints. Rejected direct averaging of the conditional quadratic bound because the second conditional moment can fluctuate. Replaced it by a weighted Cauchy estimate before certification.

2026-12-31 16:47:50 +08:00 — A proposed multiplier of 1.2 did not pass the interval test.

2026-12-31 16:48:04 +08:00 — Replaced the multiplier by 1.17, changed the direct-estimate cutoff to 1.01 and reran the rational check successfully.

2026-12-31T16:54:16+08:00 — Repeated the local check and matched the recorded output.

### 31 December 2026, UTC+8, evening update

Compared the public issue and decision history with the archived draft. The original targeted computation is unchanged. Reproduction command in this directory is `python -B -X utf8 check.py`. This is a summary only.
