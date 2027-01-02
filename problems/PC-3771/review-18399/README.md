# PC-3771 · Where the exponential estimate is uniform

[Original proof at the reviewed commit](https://github.com/fykuang02/PC-3771/tree/19142fa996d244a0ade4ab6dac8d5c10f72bd580) · [Submission #6578](https://github.com/OpenRSI-Foundation/physics-commons/issues/6578) · [Review #18399](https://github.com/OpenRSI-Foundation/physics-commons/issues/18399)

Thanks to Xiao Huang for checking the finite components and identifying the need to distinguish their enumeration from the large-system conclusion. Here is an explicit choice of rates in Section 3. The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-003771/) fixes $q=k-2$, assumes $(d-1)/2>1/q$, and restricts the filling to $0<\nu<1/q$ with an interior limiting polarization. No conclusion on the transition at or above $1/q$ is claimed.

## From a density margin to a rate

Let $g=1-q\nu$, $\delta=g/4$ and $\epsilon=g/2$. For large $L$ we have $qN/L\le1-3g/4$. Use the charge-matched product law of Section 2 and reflect the chain if necessary so that its means increase. Reflection preserves component sizes. For $r\le\delta L$, any initial segment of the suffix to the right of $r$ has mean occupation per site at most $N/(L-r)$. The left intervals have no larger mean. Hence

$$
qN/(L-r)\le(1-3g/4)/(1-g/4)\le1-\epsilon .
$$

The failure probability for a specified length-$h$ interval in (1) is at most $\exp(-ah)$ by the bounded independent variable inequality, with $a=2\epsilon^2/[q^2(d-1)^2]$. This also bounds the failure on the side with a strict passing inequality.

Let $\rho>0$ be the uniform single-site lower bound on both vacancy and occupation by exactly one particle from Section 2. Choose an integer $B$ with $2e^{-a(B+1)}/(1-e^{-a})\le1/2$ and put

$$
p_0=\rho^{2B+1}/2,\qquad \gamma=\delta p_0/4.
$$

Conditional on vacancies at distance at most $B$ including $r$, all shorter tests pass and any longer failure has probability no larger than before conditioning. This proves the lower bound $p_0$ for passing through any fixed radius $R>B$. The expected number passing among the first $\lfloor\delta L\rfloor$ sites is at least $2\gamma L$ for large $L$. Changing a coordinate changes that number by at most $2R+1$. Bounded differences bounds the probability of fewer than $\gamma L$ successes by $\exp(-a_1L)$, $a_1=2\gamma^2/(2R+1)^2$.

## Paying for the long intervals

If at least $\gamma L/2$ short-test successes subsequently fail, select disjoint enlarged intervals as in Section 3. Their total length after stripping the adjacent test sites is at least $\gamma L/12$. For a specified disjoint family, independence bounds its probability by $\exp(-a\gamma L/12)$. With $s$ intervals, record the weakly increasing list of endpoints and the side of each test. The number of possibilities is bounded above by

$$
\sum_{1\le s\le L/R}2^s{L+2s\choose 2s}
\le (L+1)\exp\left[\frac L R
\left(\log 2+2\log\frac{e(R+2)}2\right)\right].
$$

Indeed apply $\binom{n}{m}\le(en/m)^m$ and use that $s\log(e(L+2s)/(2s))$ increases for $s>0$. The endpoint encoding can overcount. Fix $R$ so that the parenthesis divided by $R$ is at most $a\gamma/48$. For large $L$, $\log(L+1)/L\le a\gamma/48$. The resulting probability is at most $\exp(-a_2L)$ with $a_2=a\gamma/24$.

A component either lies entirely in the exceptional set or contains a configuration with at least $\gamma L/2$ certified sites. In the latter case the original integer-slope lemma freezes one fixed set throughout this component. Its product probability is at most $\exp(-a_3 L)$, $a_3=-(\gamma/2)\log(1-\rho)$. Conditioning on the two charges costs at most $CL^2$ by Section 2. For every component the resulting fraction is bounded by

$$
CL^2\left(e^{-a_1L}+e^{-a_2L}+e^{-a_3L}\right)\le e^{-cL},
\qquad c=\tfrac12\min(a_1,a_2,a_3)
$$

for sufficiently large $L$. Taking the maximum uses no union bound over components. The constants depend on the limiting charge pair. The construction loses its margin as $g$ tends to zero or the tilt diverges.

## Finite checks

The four enumerations in the original script test the integer invariants and the vacancy certificate on every component. They provide no estimate of the above rate. The argument here uses the analytic conditioning estimate of Section 2 and the combinatorial lemma of Section 1. It has not been machine-formalized.
