# PC-7580 research record

29 December 2026, UTC+08. Selected technical operations.

- 20:28–20:31. Inspected the problem statement, Physics Commons accepted record, GitHub issue history and earlier materials. Read the large-d result #7534 and its scope. Considered a fixed-width retained sector in the two-operator representation.
- 20:34–20:35. Checked the domain-wall geometry in Liu et al. and the mixed-field diagnostics in Mishra et al. Identified a positive return formed from the spatial sum of squared energy correlators.
- 20:41–20:43. Rechecked the full text of #7534. Used the single-site and two-site swap difference to make the local shapes orthogonal. Applied the unitary resolvent to both the tested vector and the adjoint, which avoids assuming diagonal renewal. Checked shell locality.
- 20:43. Ran `python -B -I -X utf8 check.py`. The two finite-ring formulas both gave 0.300277329 at step one. All 20 renewal identities passed. The auxiliary scalar test gave 0.282096908 at n = 50000. No diffusion exponent was inferred from the finite ring.

## Reproduction record

- 2026-12-29T20:45:20+08:00 · Checked open and closed Physics Commons issues for PC-7580. Same-problem records include [#7534](https://github.com/OpenRSI-Foundation/physics-commons/issues/7534).
- 2026-12-29T12:53:02.758999+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `51ff8b4a4b99f37fa842a1dcdc5d11d482ae493a3f2ec926091500bb7bbac4d9`
- Saved output SHA-256 `734bd06a902bd5ca5ab30c2e45370e2865a270c4de0c1742537d2b351e12a7f1`
