# PC-91708 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T01:26:49+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17968) with an all-state GitHub issue search. The catalogue had no previously accepted answer for this question.
- 2027-01-02T01:38:40+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the proposal and Chen's contour weights. Tested a scalar turn sum, then retained pair displacements and excluded repeated cells between consecutive blocks. Checked candidate weights by floating point transfer sums. Replaced these estimates by a standard-library integer certificate, checked both initial separators and used the strict margin for exponential decay.

Chen proves percolation at 0.99. Keeping both opposite sides of a boundary cell as a paired excursion and checking its displacement and turning constraints gives a smaller explicit upper bound.

## Verification

- 2027-01-02T01:34:10+08:00 · Study file modification time.
- 2027-01-02T01:41:12+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Exact contraction and two supersolution inequalities on 1536 states each. Excursion sum bounded by 148137283531/3796875000000 < 0.0391 < 1/25.

**Scope.** No bound separating the corner threshold from the stick threshold is proved.

## Sources

[Xiaotian Li, proposal #17968](https://github.com/OpenRSI-Foundation/physics-commons/issues/17968) · [Chen, Theorem 1 and Lemmas 2–3](https://arxiv.org/pdf/2609.10067) · [Coupier et al.](https://arxiv.org/pdf/2412.20781)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
