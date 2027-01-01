# PC-91692 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:43+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15980) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:26+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I read the existing transform and its translated-pair estimate. The upper bin is an unused service at the last queue. For the lower bin an earlier queue can be far from empty, causing a delay. To prove the positive tail for exact matches I coupled the hidden upstream queues bin by bin and bounded their starting heights using two past resets. I checked prefix order, the unused-service estimate and the final output bounds separately.

[Denis Titov, #18130](https://github.com/OpenRSI-Foundation/physics-commons/issues/18130) gives a candidate joint transform and leaves the marginal shapes unspecified. I use his translated counting and separation estimates, detailed in the note, to prove a strict contrast between the two marginal laws. A common priority construction with projected hidden queues controls exact lower matches under arbitrarily fine subdivision.

## Verification

- 2027-01-02T04:46:16+08:00 · Study file modification time.
- 2027-01-02T04:50:57+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The program checks 14,280 projected decisions, 16,384 reflection paths and 131,072 four-line flow bounds, plus the adjacent-window normalization.

**Scope.** These are marginal and outward-process results. They do not independently determine the full joint transform of both rightward counts or the mass of the zero atom. They apply for fixed q in (0,1).

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15980) · [Titov, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/4c04f45c951b2417fcb92154d85fc48d4734d7e8/pc-91692/proof.md) · [Martin, Theorems 1.5 and 3.2](https://arxiv.org/pdf/1810.10650v3) · [Amir, Angel and Valkó, Theorem 1.11](https://arxiv.org/pdf/0811.3706#page=7) · [Aggarwal, Corwin and Ghosal](https://arxiv.org/pdf/2204.05395v1) · [Tian](https://arxiv.org/pdf/2512.19897v1)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
