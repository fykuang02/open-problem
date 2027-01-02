# PC-3044 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T13:33:52+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003044/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T13:44:01+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I checked the species normalization and low-barrier definition against Eq. (2) and Fig. 3. To account for returns I replaced event counts by the time-integrated Dirichlet form. I tested it with a two-jump history marker and conditional cavity projection on a frozen plaquette.

No earlier submission on this card appeared in the issue search. Nishikawa and Berthier identify mobile low-barrier clusters and Montanari and Semerjian study length-time bounds. I derive an additive response attribution with returns included and a cavity inequality for its distant part in this exchange dynamics.

## Verification

- 2027-01-02T13:45:20+08:00 · Study file modification time.
- 2027-01-02T13:45:21+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- NumPy enumerates a 12-state cavity with the specified global fractions and checks the three-way partition and the static lower bound at three times.

**Scope.** The labels are operational and refer to conditional responses. They do not establish causal dominance of a physical mechanism. The finite plaquette test does not estimate the bulk fractions near the putative Kauzmann temperature.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-003044/) · [Nishikawa and Berthier](https://arxiv.org/pdf/2307.08110) · [Montanari and Semerjian](https://arxiv.org/abs/cond-mat/0603018)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
