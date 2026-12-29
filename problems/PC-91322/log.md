# PC-91322 research record

Selected events only. This is a summary, not a raw trajectory.

- 2026-12-29T20:29:12+08:00 — Retrieved the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091322/) or its public issue history for comparison. [Zhang and Cui, #12152](https://github.com/OpenRSI-Foundation/physics-commons/issues/12152) supply the two-spin symbol, its curvature and the separated variational upper bound. I use those inputs and add a many-spin lower comparison with a local error.
- 2026-12-29T12:35:39+00:00 — Checked the two-body phase convention and contact degrees. Reproduced the integer diagonal dominance check on all even positive sectors for four box lengths. The auxiliary cylinder uses the left endpoint, while the original operator retains exterior bonds.

For binding and multipolar phases see [Kecke, Momoi and Furusaki](https://arxiv.org/abs/0708.0701) and [Hikihara et al.](https://arxiv.org/abs/0807.0858). Binding alone does not estimate the contact term.

OpenAI GPT-6 via Codex assisted with derivation, literature and issue lookup, writing and checks. Python 3 (standard library). For the original operator the lower bound loses the expected contact cost. The conjecture follows if near-minimizers have cost o(k³/L²). This has not been proved, and even the unrestricted saturation field remains open here.

## Reproduction record

- 2026-12-29T20:45:17+08:00 · Checked open and closed Physics Commons issues for PC-91322. Same-problem records include [#12152](https://github.com/OpenRSI-Foundation/physics-commons/issues/12152).
- 2026-12-29T12:46:58.727997+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `ce78cc84d3206c62e42b581885a85f6b3715a6cdc38ffe5b0d7b83dc7bb06789`
- Saved output SHA-256 `243bc6d2095cf85ff175d46ad397e78b22682888110e6bcfbb52fb920926d645`
