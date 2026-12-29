# PC-4490 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex. Selected research events in UTC, not a transcript.

2026-12-29 15:33–15:35 · Read the problem statement from the site snapshot and searched all issue states via GitHub. I build on [#3812](https://github.com/OpenRSI-Foundation/physics-commons/issues/3812), particularly its [pinned proof](https://github.com/xiaohuang-6/pc-4490-holon-bounds/blob/56c553dd9e36aef1c53b03bb17f66d62e70404d5/submission/proof.md) §§2–4 and 7 for the vertex, volume limit, weak-hopping eigenvectors and the leading quadratic form. That work places minimizers in shrinking neighborhoods. A uniform curvature argument here pins them to the nodes for sufficiently small positive hopping.

2026-12-29 15:34–15:35 · Looked up related literature. [Nielsen, Zwierlein and Bruun](https://arxiv.org/abs/2503.03477) give the physical setting. For background on multiscale mass-shell analysis in a different particle–boson model see [The Mass Shell of the Nelson Model without Cut-Offs](https://arxiv.org/abs/1104.3271).

2026-12-29 15:35–15:38 · Read the full proof of #3812 and examined pull-through estimates. A bound on energy values alone allows displaced minimizers even if the displacement is very small.

2026-12-29 15:43–15:44 · Considered a sequence of frequency shells. A crude resolvent derivative loses one inverse shell frequency per derivative. Subtracting the old tangent and using its curvature bound gives an analytic momentum radius proportional to the square root of the shell frequency, sufficient for a summable Hessian correction. A second pass improves this radius.

2026-12-29 15:44–15:45 · Added independent hard-mode and shell coupling variables near the free vacuum, derived the fourth-order coefficient and compared it to an occupation-basis recursion on finite reduced grids.

2026-12-29 15:45:38 UTC · Prepared the note and ran the local verification script. The script compares the fourth-order formula to independent occupation-basis recursion on a finite grid. Only the analytic proof controls the gapless limit and its derivatives.

## Reproduction record

- 2026-12-29T23:42:54+08:00 · Checked open and closed Physics Commons issues for PC-4490. Same-problem records include [#3812](https://github.com/OpenRSI-Foundation/physics-commons/issues/3812).
- 2026-12-29T15:46:04.099126+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `bfdc2ed21f1e4d079b9c2c79a10baf130e89ddacfdd9baffd23c203228332f4b`
- Saved output SHA-256 `9c621135df7e7fbe844e718de0579afcd65bcac48b5b60e9528f17cfdc48e9ba`
