# PC-3771 · Review supplement record

[Submission #6578](https://github.com/OpenRSI-Foundation/physics-commons/issues/6578) · [Files as reviewed](https://github.com/fykuang02/PC-3771/tree/19142fa996d244a0ade4ab6dac8d5c10f72bd580) · [Xiao Huang’s review #18399](https://github.com/OpenRSI-Foundation/physics-commons/issues/18399)

Original contributors: Feng-Yuan Kuang.

Prepared for the response by Feng-Yuan Kuang, Huazhong University of Science and Technology, with OpenAI GPT-6 via Codex for drafting, argument checks and computation. This is a summary of the review work. It does not reproduce private session content.

The rate calculation spells out how the density margin enters the disjoint-interval bound. The enumeration checks the vacancy certificates. The proof assumes strictly subcritical filling and interior limiting polarization.

## Replay of the reviewed files

The source scripts were checked against the Git blobs of the version linked above. CPython 3.14.0 was used. The environment included NumPy 2.4.3, SciPy 1.17.1, SymPy 1.14.0 and threadpoolctl 3.6.0. OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS were set to 1. Run from the original problem directory. Comparisons normalize line endings and trim surrounding whitespace.

| Start UTC | Command | Archived output | Result |
|---|---|---|---|
| 2027-01-01 19:25:39 | `python -I -B -X utf8 check.py` | [output.txt](https://github.com/fykuang02/PC-3771/blob/19142fa996d244a0ade4ab6dac8d5c10f72bd580/output.txt) | Matched |

Finite checks address the indicated calculations only. The scope of the argument is described in the [supplement](README.md).
