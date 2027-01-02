# PC-13155 · Research log

This is a redacted activity summary. It records the calculation and checks, without a complete session transcript.

- 2027-01-02T15:29:34+08:00 · Read the catalogue and checked the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013155/) with an all-state GitHub issue search. The selected card was open or partially resolved at the time of the check.
- 2027-01-02T15:50:22+08:00 · Searched both number formats again and checked recent issue titles. The scope comparison below concerns the results found in these searches.

## Work and comparison

I compared the original drag equation and threshold convention with the discrete updates in the banding literature. Front speed alone did not give a displacement bound. I combined the fixed-cell energy balance with a tapered spatial test excluding the slip zone, then used traction differences to bound the time from above. A chain with one residual-traction seam reduces to a killed walk. Iterating its Green operator handles variable compliance. With unit mean compliance and drag the limiting coefficient was 0.44524346, versus 0.44521512 and 0.44522063 at 256 layers.

Singh, Ozawa and Berthier measured apparent exponents near 1.72 and 0.96. I found no earlier solution of this card. The bounds distinguish bulk unloading during the 99%–101% stress interval from propagation of the plastic front. The solvable chain tests unloading with layer disorder and constant residual traction.

## Verification

- 2027-01-02T15:38:09+08:00 · Study file modification time.
- 2027-01-02T15:52:24+08:00 · Ran `python -I -B -X utf8 check.py` on the packaged script. [Output](check_output.txt).
- Computes the limiting duration for equal residual and excess stresses. NumPy diagonalization checks finite uniform and alternating layers and both bounds. Uniform samples are also compared with the discrete sine formula. No particle simulation is used.

**Scope.** The conditions on localized yielding, elastic unloading and traction are untested in the particle ensembles. The layer model prescribes the weakened seam. These results leave the two original asymptotic exponents open.

## Sources

[Problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-013155/) · [Singh, Ozawa and Berthier, Sec. V](https://arxiv.org/pdf/1912.06416) · [Ozawa et al.](https://arxiv.org/abs/2102.05846) · [Discrete elastoplastic model](https://arxiv.org/pdf/2103.06782)

Research, writing and checks used OpenAI GPT-6 via Codex and Python. The local tests are separate from external review.
