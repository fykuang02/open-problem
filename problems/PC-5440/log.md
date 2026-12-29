# PC-5440 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex. Selected milestones from this investigation.

- 2026-12-29 14:28:17 UTC · Retrieved the all-state issue history. Qian [#7093](https://github.com/OpenRSI-Foundation/physics-commons/issues/7093) uses a marked arc on a selected short interval to bound the approach to marginality. I integrate the marked arc with its full outside factor. The resulting relative comparison is uniform even for unbounded ratios of the two times and constrains the nonlocal part of the multiplier equation.
- 2026-12-29 14:36:26 UTC · Compared all late intervals by integrating over a marked arc and gluing its complement. The multiplier equation then tests whether a vanishing-memory response leaves enough integrated weight.

The input equations are those of [On weak ergodicity breaking in mean-field spin glasses](https://arxiv.org/abs/2303.00026). The positive expansion and speed estimate are from [the prior proof](https://github.com/QingyunQian/OpenProblemHunter/blob/99780d8cc7ac29e439164211b8a82ab8d5c6bed3/problems/PC-005440-result/proof.md).

## Reproduction record

- 2026-12-29T22:41:24+08:00 · Checked open and closed Physics Commons issues for PC-5440. Same-problem records include [#7093](https://github.com/OpenRSI-Foundation/physics-commons/issues/7093).
- 2026-12-29T14:45:08.585891+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `a1b8100f9ee97f8da13e6246d97dd49fb39588f88f0bd1c5be9ce3e3609301f6`
- Saved output SHA-256 `3a5c472523a2cb96abfbcbb4f7b3fdf18bf7c08d6623d8a5ac82802feed8f1e5`
