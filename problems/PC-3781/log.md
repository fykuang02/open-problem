# PC-3781 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected milestones in Shanghai time, not a transcript.

2026-12-30 00:46–00:48 +08:00 · Read the problem statement and screened the all-state issue search for earlier claims. [#7460](https://github.com/OpenRSI-Foundation/physics-commons/issues/7460) supplies the interior result for all terms in the question. It leaves O(L log L) top levels uncontrolled. I use that proof as an input and cover these levels under a separate growing-order hypothesis.

2026-12-30 00:48–00:50 +08:00 · Examined the close-packing obstruction in the two-island argument. Avoided ratios of adjacent packing counts by applying commuting raising operators on both sides of the interaction. Compared the Newton formula with extrapolation from the long sampled interval.

2026-12-30T00:54:02+08:00 · Completed the local check. The check compares lowering and raising paths for a hopping term on a small torus and tests the conjugation cutoff without assuming it preserves the tower.

## Reproduction record

- 2026-12-30T00:58:18+08:00 · Checked open and closed Physics Commons issues for PC-3781. Same-problem records include [#7460](https://github.com/OpenRSI-Foundation/physics-commons/issues/7460).
- 2026-12-29T17:00:53.977381+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `0dce2662928681f0722893b50b0c5e9455978a242d7182c432a6a4c63e98ba0c`
- Saved output SHA-256 `d6664f626ecdef246af05196ca04cd10efdc8a792b74beabe4dceb4df72faf42`
