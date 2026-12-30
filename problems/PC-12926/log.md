# PC-12926 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). OpenAI GPT-6 via Codex assisted with source comparison, derivation and testing. These are research milestones, not a complete transcript.

2026-12-29T23:33:21+08:00 · Read the Physics Commons problem and checked public issues, including closed submissions. Compared the relevant conclusions and assumptions.

2026-12-29 15:36–15:37 UTC · A line of defects, unlike a dense subset of a plane, meets only O(1+r/k) centers in distance r. Use a decreasing exponential weight to absorb nonunitary spreading. A sum of squared oblique constraints can have a uniform gap without a global orthogonalization.

2026-12-29 15:38:03 UTC · Wrote the proof and executable test. The test transports two constraints in a noncommuting three-spin sample and checks their kernel, the exact thermofield vector and the gap inequality. It does not estimate the asymptotic packing constant.

2026-12-29 15:43:21 UTC · The individual transported constraints do not need to commute with the adjoints at other centers. Used the row sum of those commutators instead. Verified the positive diagonal contribution by applying idempotence to the image of a vector. Compared the line-count exponent with #3026 and checked that #4042 restricts degeneracy. Repeated the check with Python 3. Both runs agreed with the recorded output.

## Reproduction record

- 2026-12-29T23:42:48+08:00 · Checked open and closed Physics Commons issues for PC-12926. Same-problem records include [#3026](https://github.com/OpenRSI-Foundation/physics-commons/issues/3026), [#4042](https://github.com/OpenRSI-Foundation/physics-commons/issues/4042).
- 2026-12-29T15:45:58.466061+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ffab874a3780aa259e09eadeac3bccc3b5f111d220cc0831c3ad049e6708261f`
- Saved output SHA-256 `4f62c88a5da5e9d16c2c642174f86f1c6fc9fd5d0061b8804818369de660efb7`

## Revision of [#13913](https://github.com/OpenRSI-Foundation/physics-commons/issues/13913#issuecomment-8207516568)

2026-12-30 17:53–17:55 +08:00 · Reread the [strip model and proof of #4042](https://github.com/xiaohuang-6/pc-12926-ff-tfd-parent-nogo/blob/79f87bb309f31ec925fe47a620f592fd76952970/proof.md), especially the explicit inner-boundary ratio in the proof of Theorem 2 and the open frustrated-parent question in Section 6. The sparse-constraint result described earlier here is superseded and withdrawn as an answer to bounded degeneracy. Consulted [Crosson and Bowen](https://arxiv.org/abs/1703.10133) on the ground-state cut method.

2026-12-30 17:56–17:57 +08:00 · Replaced local annihilation by the global eigenvector identity. Conditional split exteriors admit an inner-boundary assignment by prescribing only the frame of a rectangle. Used one centered cut per tile and positivity of the full energy to bound the compressed trace. The large-support tail still pays for rare-event normalization.

2026-12-30T17:58:25+08:00 · Ran `python -B -X utf8 check.py` successfully. SHA-256 of the revised check and output files follows.

- dd63b0ff340e6567885e8df54fcfd4449b442d1257242b754d4d58efb09687ce
- 7687566c862864274ac3e575a995d78e4468caf07bd83c72ebf7b6e92085bd8b
