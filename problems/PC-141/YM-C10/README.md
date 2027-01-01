# PC-141 · YM-C10 · A narrower Wilson plaquette interval near coupling ten and sharp concentration for prescribed faces

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted partial result

[Physics Commons](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [Block statement](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C10/)

## Claim

On a periodic four-dimensional hypercube take the defining representation of $\mathrm U(N)$ and Wilson exponent $N\beta\sum_p\operatorname{ReTr}U_p$, one term for each geometric plaquette. Write $u_{N,L}(\beta)=\mathbb E\operatorname{Tr}U_p/N$, real by conjugation. For the joint lower and upper limits $a,b$ of this number as $N,L\to\infty$ and $\beta\to10$, we obtain
$$
                 0.97188<a\le b<0.974927.
$$
No parity or relative growth condition is imposed. For the accumulation sets $S_N$ of YM-C10 at exactly ten this implies
$$
 \limsup_{N\to\infty}\sup_{z\in S_N}|z-0.9734035|<0.0015235.
$$
Indeed choose nearly extremal $z_N\in S_N$ and a side at least $N$ with mean within $1/N$ of $z_N$. Each subsequential limit lies in $[a,b]$. The strict margin follows from compactness. A zero radius, as required for planar uniqueness, remains open.

[Jinchen He #15438](https://github.com/OpenRSI-Foundation/physics-commons/issues/15438) obtained $(0.97177,0.974955)$. The width decreases from $0.003185$ to $0.003047$, about 4.33 percent. Here are the changes and the proof dependencies.

* [Upper bound](upper.md). Give 24 exterior links a second frame, count the same-link mixed derivatives and use both signs of a trace product bound. A finite-rank table includes $u_{N,L}(10)<0.974927$ for $N\ge32,L\ge16$.
* [Lower bound](lower.md). Tilt the residual simplex law of a rank-one twist, use new loop scores and degree-six lifts, and evaluate part of the multi-link derivative cost across the cut. This saves over $0.09655$ in the bond cost.
* [Concentration and selection](concentration.md). Extend the moving interval to rectangular tori and groups between $\mathrm{SU}(N)$ and $\mathrm U(N)$. The complex distance of a prescribed set of $m$ plaquettes from this interval has a tail with sharp exponential order $N^2m$ at small fixed tolerance for the average distance. Choosing $m$ faces after observing $F$ candidates changes the conclusion at the scale $\log(F/m)\asymp N^2$. No threshold constant is asserted.

## Analytic inputs

References to He use the [fixed source directory](https://github.com/Greyyy-HJC/physics-commons/tree/1f910489ae49a7e9b8a3d83786521d0e6a771204/solutions/Greyyy-HJC/PC-141/C10). We use upper.md (U1)–(U6), fisher.md (I2)–(I4), pressure.md (P1)–(P6), endpoint.md §§2–3 and 5, flux.md §§1–2 and 4, and opposite.md (S1)–(S2). The extension also uses ranks.md (R5). The transfer and feature identities use [Titov #6761](https://github.com/OpenRSI-Foundation/physics-commons/issues/6761). The lifts build on [Huang #9048](https://github.com/OpenRSI-Foundation/physics-commons/issues/9048). [Yu #4702](https://github.com/OpenRSI-Foundation/physics-commons/issues/4702) is a source for the twist. [#7135](https://github.com/OpenRSI-Foundation/physics-commons/issues/7135) gives an earlier spectral elimination. [#12646](https://github.com/OpenRSI-Foundation/physics-commons/issues/12646) treats a weak-coupling asymptotic with an unspecified constant.

## Reproduction

Run from this directory with Python 3.10 or later, standard library only, assertions enabled.

~~~sh
python -I -B verify.py
~~~

Compare with [the full output](check_output.txt). [Upper arithmetic](upper.py) and [lower arithmetic](lower.py) read the integer witnesses, reconstruct link geometry and check the inequalities by rational comparisons and outward rounding. [Contour checks](contours.py) classify each trace. [Run checks](check_runs.py) use direct Gaussian-integer matrix arithmetic at rank two. The negative controls test these particular witnesses. They give no optimality statement. [The research record](log.md) describes the numerical searches.

The analytical inputs require mathematical review. The finite verifiers do not certify reflection positivity or the passages to infinite rank and volume. There is no assumption of planar factorization and no conclusion about a continuum limit or a mass gap.
