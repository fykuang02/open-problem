# PC-4652 research record

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 in Codex. Selected research milestones, not a transcript.

- 2026-12-30T00:46:10+08:00 · Checked the published question, the catalogue and all-status issue search. No previous solution for PC-4652 was found in the Physics Commons catalogue or in an open and closed issue search.
- 2026-12-30 00:46–00:49 UTC+8 · Compared the shear-jamming review and problem-specific literature with the question. Compared the parent calibration and volume method with smooth shear dilatancy. Counting domains after removing continuous changes avoids assigning entropy to each smooth motion.
- 2026-12-30T00:55:37+08:00 · Completed a local check of the derivation. The program explicitly enumerates domain configurations, checks the entropy curve and volume variance, verifies the correlation penalty for locked pairs and tests the smooth plus jump decomposition on a prescribed trajectory.

## Reproduction record

- 2026-12-30T00:58:24+08:00 · Checked open and closed Physics Commons issues for PC-4652. No earlier submission on this problem was identified.
- 2026-12-29T17:00:56.266996+00:00 · Ran `python -B -X utf8 check.py` in this directory. Exit code 0. Compared the output with [check_output.txt](check_output.txt) after normalizing line endings and stripping boundary whitespace. They agreed.
- Script SHA-256 `eb9f885a44951e1741319548c90bea837753744ed4a792c03ca3155e92c380a5`
- Saved output SHA-256 `e652ba78d1b5c540da41aa9f86361c028430092524ca7eb2e1e3cc610b968eb0`

2026-12-30T18:01:24+08:00 · Revisited the endpoint identity and Peyneau and Roux (arXiv:0802.1502) following the reviewer’s sign objection. Removed the positive jump assumption and separated switched-fraction entropy from the volume-shell interpretation. Added signed-variant mean and variance tests.

2026-12-30T18:01:39+08:00 · Reran check.py for all three common-jump signs and three splits of the variant set. The two-moment formula recovered q=0.3 in all three signed-variant cases.
