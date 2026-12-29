# PC-2228 research record

Selected events and methods, summarized rather than a transcript.

- 2026-12-29T21:30:21+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002228/) and looked up earlier work. [#3182](https://github.com/OpenRSI-Foundation/physics-commons/issues/3182) proves a shrinking-arc estimate in the linear chain by counting fixed labels. [#5184](https://github.com/OpenRSI-Foundation/physics-commons/issues/5184) proves one-site decorrelation and a full-circle variance bound for arbitrary additional diagonal kicks. Here a spatial transfer argument permits shrinking arcs even with those kicks and controls off-diagonal resonances.
- 2026-12-29T21:34:47+08:00 — Adapted the transfer argument to Weyl-twisted traces and used a positive weighted eigenphase measure to resolve a second frequency window. Checked the trace closure and delayed-shift case.

The method uses space–time duality as in [Gutkin et al., Local correlations in dual-unitary kicked chains](https://arxiv.org/abs/2001.01298). The Fourier discrepancy argument and propagation estimate are adapted from the two Commons proofs above.

OpenAI GPT-6 via Codex assisted with the derivation, literature search, writing and checks. Small systems check the twisted spatial transfer identity and one-site decorrelation. The shrinking-arc theorem is analytic.

## Reproduction record

- 2026-12-29T21:41:33+08:00 · Checked open and closed Physics Commons issues for PC-2228. Same-problem records include [#5184](https://github.com/OpenRSI-Foundation/physics-commons/issues/5184), [#3182](https://github.com/OpenRSI-Foundation/physics-commons/issues/3182).
- 2026-12-29T13:42:31.817700+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `1ce43724afef7f239fe135cfa5d6273cd93c14d57fd11d5fed13988a6d1e4496`
- Saved output SHA-256 `81953bf43001efb0edced26bca136f2027e81d3a4cedccba07d0e8243147a74d`
