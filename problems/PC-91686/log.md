# PC-91686 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T05:33:30+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15741) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T05:45:34+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Compared the stack and clock conventions with the problem and §1 of the earlier proof. I first considered forcing particles to one site, but that would change the exterior environment. Summing over a whole block avoids modifying the stacks. Checked the sign of the first flux against equation (6), then added the two buffers before taking the joint cap event.

[Denis Titov, #18129](https://github.com/OpenRSI-Foundation/physics-commons/issues/18129) gives the Poisson answer and treats supercritical laws with conditionally unbounded single-site support. I keep the one-ray bound in §5 and replace §6 by two cuts around an overfull interval. The argument covers bounded active i.i.d. laws and a class of dependent fields.

## Verification

- 2027-01-02T05:38:08+08:00 · Study file modification time.
- 2027-01-02T05:47:14+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The script enumerates capped boundary counts, checks the exact two-buffer capacity inequality and sums probabilities for overlapping Bernoulli pairs. It does not test the infinite ray estimate.

**Scope.** Conditional on the earlier ray estimate and threshold identification. The critical point and general dependent fields without overfull intervals remain outside the result.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15741) · [Denis Titov, §5](https://github.com/DTitovAI/physics-commons-research/blob/c5741fc77e460f9ceb84c3522f6505a8ef6f724e/pc-91686/proof.md) · [Campailla, Forien and Taggi](https://arxiv.org/abs/2410.18905v2) · [Campailla et al.](https://arxiv.org/abs/2612.07571)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
