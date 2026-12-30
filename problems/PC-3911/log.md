# PC-3911 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected milestones in UTC, not a transcript.

2026-12-29 16:22–16:24 UTC · Screened the official question. Queried open and closed issue matches and checked the available earlier manuscripts using the batch search and source readers.

2026-12-29 16:25 UTC · Checked the literature for the physical setting and related methods.

2026-12-29 16:30 UTC · Derived the tangent multiplier for an independently oriented plastic strain. The point kernel alone cannot generate a distance-varying ratio. Integrated its harmonics over the core disk and separated the real-space and wavevector-space screening tests.

2026-12-29 16:31:42 UTC · Prepared the derivation and local test. The test integrates the angular response directly and averages the point-source harmonics across a disk. It checks both sign changes independently of the polynomial expression.
2026-12-29T16:32:01.442042+00:00 · At squared radius ratio 0.8 an initial 128-direction midpoint rule gave absolute error 0.000111. Replaced the radial rule by two-point Gauss quadrature in squared radius, exact for the angular mean polynomial, and increased the angular resolution to 512 directions. The comparison then agreed to within 1e-10.

2026-12-29T16:35:43.643450+00:00 · Ran python -B -X utf8 check.py. The output matched check_output.txt. Final line: 16 angular comparisons and both sign reversals passed

## Reproduction record

- 2026-12-30T00:36:52+08:00 · Checked open and closed Physics Commons issues for PC-3911. Same-problem records include [#9102](https://github.com/OpenRSI-Foundation/physics-commons/issues/9102).
- 2026-12-29T16:39:50.683335+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ba348f01999beb3c9c57a2f20f7b2a7bb123d032854547dd32ba53270f762b1a`
- Saved output SHA-256 `bf00a864beba01d30c7fe99fc73d51039da984d71960498f8393dd8e7ec4ea36`

## Review follow-up

2026-12-30T17:56:05+08:00 · Separated the two screening operations following the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13993#issuecomment-8208397487). Derived the shifted symbol result for a fixed source and checked the two Fourier coefficients by quadrature on twelve shells.

Re-ran the local check with Python in isolated mode. Exit status 0. [Current output](check_output.txt). The earlier entries refer to the original version.

- Program SHA-256 fa4ea114339046ccb21a93ef78a4b6e505e9bfa87455c2ecf82983f0bb2b8c11
- Output SHA-256 ea14998f9dd61e471599e19d774890ffaa0a823660413629ead46ba9b56cfe55
