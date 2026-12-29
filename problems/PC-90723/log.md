# PC-90723 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected milestones in Shanghai time, not a transcript.

2026-12-30 00:46–00:48 +08:00 · Read the problem statement and screened the all-state issue search for earlier claims. [Proposal #5715](https://github.com/OpenRSI-Foundation/physics-commons/issues/5715) sets the normalization. I use the canting strategy and anisotropic star of [#6386](https://github.com/OpenRSI-Foundation/physics-commons/issues/6386), Theorem 2. The new ingredient is simultaneous control on four centers. [#13134](https://github.com/OpenRSI-Foundation/physics-commons/issues/13134) concerns conditional tower ratios, a different issue.

2026-12-30 00:47–00:48 +08:00 · Compared the single-star estimate with a plaquette block. A floating-point power iteration indicated a cluster average just above 2.221. Switched to a positive integer witness to avoid rounding assumptions.

2026-12-30 00:53 +08:00 · The first integer run disagreed with the provisional estimate. Corrected a missing factor of two in the shifted diagonal and kept the strict positivity shift.

2026-12-30T00:53:19+08:00 · Completed the local check. The integer comparison runs on every basis word of the cluster, with no floating-point eigenvalue premise.

## Reproduction record

- 2026-12-30T00:58:21+08:00 · Checked open and closed Physics Commons issues for PC-90723. Same-problem records include [#13134](https://github.com/OpenRSI-Foundation/physics-commons/issues/13134), [#6386](https://github.com/OpenRSI-Foundation/physics-commons/issues/6386), [#5715](https://github.com/OpenRSI-Foundation/physics-commons/issues/5715).
- 2026-12-29T17:00:55.493109+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `829c7207792fb68fd6eaa6c57be99e826f8cb264f2facfc334351c7fb6eeb88a`
- Saved output SHA-256 `f96e2b97fd35e81c84d88fb69905adaab0189909f96b35a3c78fd92a6b256d28`
