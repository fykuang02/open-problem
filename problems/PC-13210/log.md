# PC-13210 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected milestones in Shanghai time, not a transcript.

2026-12-30 00:46–00:48 +08:00 · Read the problem statement and screened the all-state issue search for earlier claims. No direct earlier Commons submission was found for PC-13210. [Goel, Theorem 1.3](https://hexagonmath.org/pdf/2612.03656v1) already reports an unconditional result for narrow bounded-dimensional lowest bands on square grids and tori. I do not use that preprint as a premise. The increment here is a quantitative fixed-mass criterion applicable beyond those geometries and without requiring the band to be lowest.

2026-12-30 00:50–00:57 +08:00 · Read Goel's square-grid and torus result. Set aside a chart extension whose exterior assumptions I could not verify. Instead tested spectral projection of low-entropy trials. Binary time refinement controls the mixing entropy. Minimax produces the required simultaneous support from individual Schmidt truncations.

2026-12-30T00:58:12+08:00 · Completed the local check. The finite test checks the filter domination identity for a two-level band using integer frequencies, a complex weighted trial mixture and an exact discrete Fourier average up to floating-point tolerance. It does not establish the thermodynamic hypothesis.

## Reproduction record

- 2026-12-30T00:58:21+08:00 · Checked open and closed Physics Commons issues for PC-13210. No earlier submission on this problem was identified.
- 2026-12-29T17:00:54.275685+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `d2b5aace32bad4eb4699e897102674c8a1ed82cb7695331d3f7ae76804332eec`
- Saved output SHA-256 `36b11b61375505fb3a75a9bd70078bd403aac89015107b193164850883f1e577`
