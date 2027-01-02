# PC-91711 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T09:33:08+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17972) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T09:48:46+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the sharp focal and square-power arguments and compared both accepted same-question results. A bare coherent-state error bound loses the entropy dependence near product states. Rescaling the leading weight restores that dependence through a bound on each exterior minor. Coupling one spin to its complement then gives a criterion from the marginal spin distribution.

Dong et al. supply the focal and scalar inequalities. Qingyun Qian (#18638) uses one-sided Gram minors, and Denis Titov (#18659) treats the balanced top interval and conditional entropy charges. I compare exterior products after rescaling the leading Schmidt weight and evaluate a spin-coherent measurement on the remaining sites. This covers arbitrary entropy and growing Schmidt ranks on the stated register class.

## Verification

- 2027-01-02T09:48:22+08:00 · Study file modification time.
- 2027-01-02T09:48:51+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- A rational logarithm enclosure certifies the large-register cutoff. Small matrix tests compare the site-averaged effect with its total-spin decomposition for two through six spins.

**Scope.** Arbitrary nonsymmetric cuts are unresolved. The threshold is sufficient and depends on the focal inequality and scalar estimates of Dong et al., used as preprint results.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17972) · [Dong et al.](https://arxiv.org/pdf/2612.28570) · [Wootters](https://arxiv.org/abs/quant-ph/9709029) · [Osborne and Verstraete](https://arxiv.org/abs/quant-ph/0502176) · [Qian #18638](https://github.com/OpenRSI-Foundation/physics-commons/issues/18638) · [Titov #18659](https://github.com/OpenRSI-Foundation/physics-commons/issues/18659) · [Titov, manuscript](https://github.com/DTitovAI/physics-commons-research/blob/b9bb51a4bf80b3e5f69afbfc0dabc0f5259a0d7a/pc-91711/proof.md)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
