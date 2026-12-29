# PC-4268 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected research events in UTC, not a transcript.

2026-12-29 15:33–15:35 · Read the problem statement from the site snapshot and searched all issue states via GitHub. I found no earlier submission on this question in the Physics Commons catalogue or the all-status issue search.

2026-12-29 15:34–15:35 · Looked up related literature. I use the optical-weight ceiling of [Hazra, Verma and Randeria](https://arxiv.org/abs/1811.12428) and the setting studied by [Xiao et al.](https://arxiv.org/abs/2202.11741). I obtain an interaction-dependent deficit below the free filling construction by testing stationarity with momentum-filtered quartic operators.

2026-12-29 15:35–15:38 · A free filling ceiling alone loses the effect of repulsion. Chose orthogonal particle and hole filters weighted by the square root of kinetic excess. Commuting the first differentiated field through the other three gives a nonzero on-site contraction. Tested the integral scales numerically and replaced floating quadrature with rigorous one-sided bounds.

2026-12-29 15:39:41 UTC · Prepared the note and ran the local verification script. The script certifies the continuum integral inequalities by rational quadrature and integer square roots. The stiffness convention uses the phase of a charge-two pair.

## Reproduction record

- 2026-12-29T23:42:54+08:00 · Checked open and closed Physics Commons issues for PC-4268. No earlier submission on this problem was identified.
- 2026-12-29T15:46:03.572578+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `6a087564bb46f80e8204c9ab2f8c33417e61cb1ee2f9b530418c902ed64ca070`
- Saved output SHA-256 `1ee808d7569e6c2b7dd6e14a454bdff2f191da15bbcb2322b7c7a89cccb1000c`
