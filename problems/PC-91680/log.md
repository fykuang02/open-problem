# PC-91680 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:44+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17947) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:25+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the previous bridge entropy cost with two-coordinate unfolding. Rotating an eight-step triple put every piece in a separate cell. I checked the odd-length connector and compared both transfers together since the prescribed central lengths have equal long arms.

[Denis Titov, #18043](https://github.com/OpenRSI-Foundation/physics-commons/issues/18043) gave the limit with error O(k^(−1/6)). I reduce the entropy cost with corner walks routed through 24 disjoint cells and cancel the first variation by comparing opposite transfers in the same two-arm slot class.

## Verification

- 2027-01-02T04:50:55+08:00 · Study file modification time.
- 2027-01-02T04:50:56+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The program checks 63 embedded examples, the slot words and the two-direction binomial identity on 100 pairs of slot counts.

**Scope.** The constants are implicit. Neither the sign of the leading correction nor a fixed three-dimensional knot type is determined.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17947) · [Beaton and Owczarek](https://arxiv.org/abs/2605.04367) · [Denis Titov, pinned bridge and slot proof](https://github.com/DTitovAI/physics-commons-research/blob/f0420dbed99793e9be22ed369f24d1759cd391b0/pc-91680/proof.md) · [Duminil-Copin et al., §3](https://arxiv.org/pdf/1305.1257#page=7)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
