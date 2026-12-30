# PC-9112 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected research milestones, not a transcript.

2026-12-29 14:28:25 UTC · Read the six-dimensional field problem and isolated dilution allowed by the variance assumptions.

2026-12-29 14:33 UTC · Studied the connection to Pei's frustration cancellation. Derived the surviving site terms and considered an explicit monotone thinning with local pivotal surgery.

2026-12-29 14:44 UTC · Consulted Pei's public paper for the zero-field setting and checked the need to center the correlation and handle nonzero overlap.

2026-12-29 14:44:54 UTC · Prepared the note and the local check. The script checks the frustrated sign identity and tests the local comparison against every increasing event on the four edges at rational sample probabilities. The analytic argument supplies the general comparison and infinite-volume argument.

## Reproduction record

- 2026-12-29T22:41:15+08:00 · Checked open and closed Physics Commons issues for PC-9112. No earlier submission on this problem was identified.
- 2026-12-29T14:45:05.120236+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `37ed5c5ffea44890c6db5fcea54b80e2a3930c008c83e3924b5e1ce76b09ffe9`
- Saved output SHA-256 `7ab02df7953432c6dd0865df3741452f680280ea0183b6fc366f10c8bd119d10`


## Revision after [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13845#issuecomment-8206824503)

2026-12-30T17:57:41+08:00 · Read [Pei, November 2026, DOI 10.5281/zenodo.24049737](https://peabrane.github.io/files/papers/24049738.pdf), including Theorems 1.1 and 9.1, Definition 2.1, Lemma 2.3 and Proposition 3.5. Corrected the prior scope and derived the field-dependent arm log ratio. Added unequal-magnitude and induced-field checks. All tests passed, without independently re-proving the quantitative percolation input. The previous check hashes above refer to the previous version. Revision supported by OpenAI Codex.
