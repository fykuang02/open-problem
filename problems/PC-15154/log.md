# PC-15154 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T15:29:41+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015154/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T15:50:23+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

Examined the small-distance statistic and pressure return in Figs. 3 and 4 and Eq. (1). Distinguished a pair reaching a common depth from one clone activating. Used conditional Gaussian centers to define consistent pair laws across independent clones. Divided out vibrational moments before taking differences of mixing variables and checked the sign-change asymptotic on synthetic distributions.

No earlier solution was found on this card. The hard-disk study compares compression and return histograms. I use both distributions for an inverse problem and derive a pressure-shift criterion that distinguishes slower structural escape from slower entry into shared sub-basins.

## Verification

- 2027-01-02T15:40:31+08:00 · Study file modification time.
- 2027-01-02T15:52:25+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Checks exact synthetic moment deconvolution and the three-atom annihilating polynomial. Evaluates the two-level finite-window crossover for four sets of slow rates without fitting experimental or simulated hard-disk data.

**Scope.** This is a conditional ensemble theory. It assumes a known aging clock, effective independent Gaussian modes, additive structural jumps and a tree reset on return. Neither hard-disk rates nor preparation parameters have been fitted. The thermodynamic transition remains open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-015154/) · [Dynamic Gardner cross-over](https://ludovicberthier.github.io/divers/pnas.2218218120.pdf) · [Hierarchical landscape](https://ludovicberthier.github.io/divers/PhysRevX.9.011049.pdf) · [Gardner review](https://arxiv.org/abs/2206.07868) · [Hard-sphere review](https://arxiv.org/abs/2305.02452)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
