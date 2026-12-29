# Research log · PC-2490

Selected research events. OpenAI GPT-6 via Codex assisted with the source comparison, derivation, code and manuscript.

- 2026-12-29T22:28:02+08:00 · Reviewed the issue history. [#7360](https://github.com/OpenRSI-Foundation/physics-commons/issues/7360) derives response identities and full versus bubble results on small interacting clusters. I obtain a sign theorem and integral for a smooth thermodynamic vertex moment via the two-particle propagator.

- 2026-12-29 14:28 UTC · Compared the earlier exact diagonalization and transport references.
- 2026-12-29 14:34 UTC · Replaced the bare second moment by its thermal midpoint version to obtain a weighted optical integral. Separating the free cross term after the momentum integral gives a strict sign.

- 2026-12-29T14:40:24+00:00 · Ran `python -B -X utf8 check.py` twice. The outputs agreed. A grid test compares the pair-sector force trace, the factorized integral and the bubble for three couplings. The sign and positive margin hold by the infinite-volume argument.

```text
U, pair grid full, bubble, continuum margin 2.0 45.1597644 106.4979824 0.777671
U, pair grid full, bubble, continuum margin 6.0 102.6344235 316.8869087 1.9518227
U, pair grid full, bubble, continuum margin 12.0 107.2638898 428.4425452 0.5154821
```

## Reproduction record

- 2026-12-29T22:41:21+08:00 · Checked open and closed Physics Commons issues for PC-2490. Same-problem records include [#7360](https://github.com/OpenRSI-Foundation/physics-commons/issues/7360).
- 2026-12-29T14:45:07.399266+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `0cafa0f0e94ab12779106203d0b07e80685322d2e9403a38a12a47f577532578`
- Saved output SHA-256 `885741a42d5d40fbf0493f75c91318e09aebb590ffa8718830777355c43848a3`
