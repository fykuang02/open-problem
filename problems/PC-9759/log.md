# PC-9759 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T15:29:30+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009759/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T15:50:22+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Read the overlap prescription in Supplement VI, including the Hungarian step and optimization over global symmetries. Compared the translation-invariance result and the literature on long-wave motion. Replaced a bounded occupancy probe by the smoothed empirical density to allow multiple particles in a cell. Conditioned on the exterior and label lists to add entropy costs, then used a translation net and a binary event for the entropy bound.

I found no earlier same-card solution. The finite systems studied in arXiv:2507.03590 use a global alignment and matching protocol. Starting from logarithmic translations as in Richthammer's work, I estimate the cost of an extensive overlap event by summing conditional entropy costs over many disjoint disks. A smoothed density estimate also controls matching without an occupancy cutoff.

## Verification

- 2027-01-02T15:33:06+08:00 · Study file modification time.
- 2027-01-02T15:52:24+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks annulus energy quadrature, a Jacobian estimate, a weighted entropy comparison and the separation of a four-particle matching score from its one-body upper envelope.

**Scope.** This concerns positional scores above an explicit threshold. It requires the reference averaging test, regular finite-range soft repulsion and equilibrium without external restrictions. It does not prove a zero-temperature singularity or characterize glass states defined modulo local distortions.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-009759/) · [Berthier et al.](https://arxiv.org/abs/1805.09035) · [Kauzmann review](https://arxiv.org/abs/2209.11049) · [Numerical study, Supplement VI](https://arxiv.org/pdf/2507.03590) · [Richthammer](https://arxiv.org/abs/0706.3637) · [Long-wave fluctuations](https://pmc.ncbi.nlm.nih.gov/articles/PMC5338416/)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
