# PC-2169 · Review supplement record

[Submission #5069](https://github.com/OpenRSI-Foundation/physics-commons/issues/5069) · [Files as reviewed](https://github.com/fykuang02/PC-2169/tree/db99d2b6f34f46b1336a6a29959cb02c0b958c93) · [Xiao Huang’s review #18276](https://github.com/OpenRSI-Foundation/physics-commons/issues/18276)

Original contributors: Feng-Yuan Kuang and Huai-Ming Yu.

Prepared for the response by Feng-Yuan Kuang, Huazhong University of Science and Technology, with OpenAI GPT-6 via Codex for drafting, argument checks and computation. This is a summary of the review work. It does not reproduce private session content.

The guide separates the time maximum, RMS width and auxiliary cutoff, and derives both cutoff choices. All seven checks passed. The longest-wave residuals at sizes 6–8 have small roundoff differences.

## Replay of the reviewed files

The source scripts were checked against the Git blobs of the version linked above. CPython 3.14.0 was used. The environment included NumPy 2.4.3, SciPy 1.17.1, SymPy 1.14.0 and threadpoolctl 3.6.0. OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS were set to 1. Run from the original problem directory. Comparisons normalize line endings and trim surrounding whitespace.

| Start UTC | Command | Archived output | Result |
|---|---|---|---|
| 2027-01-01 19:24:30 | `python -I -B -X utf8 algebra.py` | [algebra_output.txt](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/algebra_output.txt) | Matched |
| 2027-01-01 19:24:31 | `python -I -B -X utf8 check_bands.py` | [check_bands_output.txt](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/check_bands_output.txt) | Matched |
| 2027-01-01 19:24:32 | `python -I -B -X utf8 check_law.py` | [check_law_output.txt](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/check_law_output.txt) | Matched |
| 2027-01-01 19:24:34 | `python -I -B -X utf8 check_longest.py` | [check_longest_output.txt](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/check_longest_output.txt) | Passed with roundoff differences at N = 6, 7, 8 |
| 2027-01-01 19:24:35 | `python -I -B -X utf8 check_moments.py --eighth` | [check_moments_output.txt](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/check_moments_output.txt) | Matched |
| 2027-01-01 19:25:37 | `python -I -B -X utf8 check_onset.py` | [check_onset_output.txt](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/check_onset_output.txt) | Matched |
| 2027-01-01 19:25:38 | `python -I -B -X utf8 check_transverse.py` | [check_transverse_output.txt](https://github.com/fykuang02/PC-2169/blob/db99d2b6f34f46b1336a6a29959cb02c0b958c93/check_transverse_output.txt) | Matched |

[Complete output of the seven runs](replay.txt). The largest absolute discrepancy printed by check_longest.py was 1.066e-14 in both runs. The recorded and replayed B4a residuals at N = 8 were 3.225e-15 and 1.960e-15 respectively.

Finite checks address the indicated calculations only. The scope of the argument is described in the [supplement](README.md).
