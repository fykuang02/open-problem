# PC-91705 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T04:35:43+08:00 · Read the catalogue and checked the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/17965) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T04:49:25+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the tree cut formula with the lattice diffusivity exponent. A discontinuous cut on two surviving branches costs too much. I distributed its gradient on long paths and bounded the number of deletions affecting each site by the opposite height. For the reverse estimate I averaged generation masses and used a product-basis inverse degree to reduce the endpoint cost.

[Denis Titov, #18119](https://github.com/OpenRSI-Foundation/physics-commons/issues/18119) gives the cut formula and strict monotonicity. Using that formula, I bound the small-refresh speed through criticality by distributing flow endpoints over generations and tapering a trial potential on surviving branches. Zuo and Peres study the corresponding diffusivity window on Euclidean lattices.

## Verification

- 2027-01-02T04:41:15+08:00 · Study file modification time.
- 2027-01-02T04:50:57+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- The program checks taper costs and all open-edge deletions in 4096 depth-two configurations and 252 deeper examples, then tests 400 inverse-degree identities.

**Scope.** The theorem concerns radial speed on a regular tree in equilibrium. No limiting prefactor, crossover function or general nonamenable-graph estimate is claimed.

## Sources

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/17965) · [Gu et al.](https://arxiv.org/pdf/2407.15079) · [Denis Titov, pinned cut argument](https://github.com/DTitovAI/physics-commons-research/blob/c7ac0172d92ab30695b03fbd0358d3e726ceac14/pc-91705/proof.md) · [Zuo and Peres](https://arxiv.org/pdf/2612.47879)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
