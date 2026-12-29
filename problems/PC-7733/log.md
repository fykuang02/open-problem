# PC-7733 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected milestones in Shanghai time, not a transcript.

2026-12-30 00:46–00:48 +08:00 · Read the problem statement and screened the all-state issue search for earlier claims. [#10992](https://github.com/OpenRSI-Foundation/physics-commons/issues/10992) proves the area law when the visible nonnegative Born law itself is MTP2 and supplies the entropy accounting used below. My new step is a quantitative hidden-channel condition controlling posterior covariance after nonmonotone observations.

2026-12-30 00:49–00:50 +08:00 · Tested the scope of the conditioning argument from #10992. Binary hidden labels allow likelihood-ratio reordering. Used three labels with distinct peaked columns instead and bounded the loss of association by comparing two nested posterior events.

2026-12-30T00:55:06+08:00 · Completed the local check. The finite check uses exact probabilities, tests every hidden label order in the obstruction and checks the posterior inequality on a grid of priors.

## Reproduction record

- 2026-12-30T00:58:18+08:00 · Checked open and closed Physics Commons issues for PC-7733. Same-problem records include [#10992](https://github.com/OpenRSI-Foundation/physics-commons/issues/10992).
- 2026-12-29T17:00:54.154658+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `f4b283e16ade263a884757d5de72845e4d8b286fef37737a591234a48c92c3c4`
- Saved output SHA-256 `5d2bbc2fd661fa85d30d4bcc0122dd7825a7a2f8930287ee6c4212bb9958a798`
