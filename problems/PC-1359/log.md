# PC-1359 research record

29 December 2026, UTC+08. Selected work milestones with private paths and account details omitted.

- 20:28–20:29. Read the problem card, public submission summaries and issue reports. Checked the posing literature on arXiv.
- 20:29–20:33. Inspected prior materials from public pinned repositories. The direct web preview of raw files was unavailable. Public read-only retrieval succeeded for the comparison material. Compared the nonlocal entry mechanism in #2523 with a zipper moving one bond at a time. Considered branches with distinct zipper speeds and Gibbs-dependent branch weights.
- 20:38–20:40. Used a fast-branch energy surcharge of three at the first site. The surcharge of one gave a weak turnover near infinite temperature. Solved the Dirichlet recurrence, then used the sign at the shared endpoint to capture the full low-frequency band. Ran `python -B check.py` for the three rational preparations and numerical matrices at N = 32, 128, 384. At N = 384 the ratio of the rescaled profile to its limit at t/N² = 0.05 was between 0.9965 and 0.9969. Checked the uniform tail in the spectral series.
- 20:46–20:47. Rechecked the newly posted [#13631](https://github.com/OpenRSI-Foundation/physics-commons/issues/13631). Its positive example uses mean-field dynamics and its spatially short-range control is negative. To address the onset question, used uniform projections for all small eigenangles and bounded the weight of an interval away from zero. This yields a common finite onset for all sufficiently large chains. Reran `python -B check.py` with a supplementary test at t = 100. For N = 384 the ratios to the coolest-start chi-square distance were 1, 1.958656, 1.671099. This test does not certify the best onset.

## Reproduction record

- 2026-12-29T20:45:27+08:00 · Checked open and closed Physics Commons issues for PC-1359. Same-problem records include [#13631](https://github.com/OpenRSI-Foundation/physics-commons/issues/13631), [#2523](https://github.com/OpenRSI-Foundation/physics-commons/issues/2523), [#2529](https://github.com/OpenRSI-Foundation/physics-commons/issues/2529).
- 2026-12-29T12:53:13.808186+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `387589e1d2e850e34a56809293ebfe5b7d7bca2c1981353793cc3243361a8049`
- Saved output SHA-256 `4b832d3872aad499de1d006dd209505a32c4537fe3b3edf01b89f61720378b44`
