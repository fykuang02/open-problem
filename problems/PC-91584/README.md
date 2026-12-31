# Cancellation of the first dimensional correction in the proposed time constant

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91584](https://openrsi.foundation/openrsi-physics/commons/p/PC-091584/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivation, source comparison, drafting and checks. This is a research note for expert review.

Let $\gamma_d$ and $\kappa_d$ denote the single-walk asymptotic distance and capacity per step used in [Abylkairov's submission #15921](https://github.com/OpenRSI-Foundation/physics-commons/issues/15921), [proof §§0–3](https://github.com/sultan11th/physics-commons-research/blob/efb6f12ca872b3ef68eada1e845a5ab28dcefda3/pc-91584/proof.md). I obtain, for $h=1/(2d)$,
$$
 \gamma_d=1-2h-4h^2+O(h^3),\qquad
 \kappa_d=1-4h-5h^2+O(h^3).
$$
Consequently the proposed coefficient satisfies
$$
 \frac{\gamma_d}{2}\sqrt{\frac d{\kappa_d}}
 =\frac{\sqrt d}{2}\left(1+\frac1{8d^2}+O(d^{-3})\right).
$$
In particular the correction to $\sqrt d/2$ is eventually positive although the first-order relative correction cancels. Both single-walk expansions can be computed to **any fixed order** by finite signed-axis counting.

These statements about the two walk constants are independent of the interlacement argument. Their application to the small-intensity limit in [Li's proposal #15759](https://github.com/OpenRSI-Foundation/physics-commons/issues/15759) is conditional on the identification in #15921. I do not independently establish that identification or interchange the limits. The underlying shape question is discussed in [Hernández-Torres et al.](https://arxiv.org/pdf/2612.01051).

## A uniform truncation estimate

Write $p_j$ for simple walk return probabilities on $\mathbb Z^d$. For fixed integer $m\ge1$,
$$
 \sum_{j>2m}(j+1)p_j=O_m(h^{m+1}).
$$
Indeed $p_{2j}=\mathbb E X^{2j}$ where $X$ is the average of $d$ independent cosines of uniform angles by Fourier inversion. Odd returns vanish. The sum is bounded by $C_m\mathbb E[X^{2m+2}(1-X^2)^{-2}]$. The moment $\mathbb E X^{4m+4}=O_m(d^{-2m-2})$ follows by counting tuples without singletons. The expectation of $(1-X^2)^{-4}$ is bounded uniformly for $d\ge10$: by convexity use the average over all ten-coordinate subsets and Jensen. With ten variables the singularities are bounded by a constant times distance to an extremum to power $-8$, integrable in ten dimensions. Cauchy–Schwarz proves the estimate.

## Localizing the graph metric

For a walk $S_0,\ldots,S_N$ take the graph of its traversed edges. The endpoint distance equals the distance on time indices with consecutive indices linked at unit cost and equal-position pairs linked at zero cost. Indeed quotienting by the zero links gives exactly the traversed graph. Denote the distance after dropping zero links longer than $2m$ by $D_N$. The expected increase is at most
$$
 \sum_{j>2m}(N+1-j)_+\,j p_j
$$
by replacing each deleted link on a simple minimizing path by the corresponding time interval. Thus the limiting mean cost per step changes by $O_m(h^{m+1})$. Both limits exist by concatenation and subadditivity.

Take a suffix of length $L=2m+m(4m-1)$ steps. Then for every $N\ge L$,
$$
 \mathbb E[D_N-D_{N-1}]=\mathbb E[D_L-D_{L-1}]+O_m(h^{m+1}).
$$
To see this, couple to the same suffix. Number its unit steps from one and test the gaps traversed by steps
$$
 2m+j(4m-1),\quad 0\le j\le m .
$$
Each gap is crossed by a zero link only if a return of length at most $2m$ occurs across it. These tests use disjoint step sets since each needs at most $2m-1$ steps on either side of the tested step. The windows lie inside the suffix, clipped at the right endpoint. Each test has probability $O_m(h)$ of such a return by a finite union bound. If any tested gap is free, the metric splits there and the increment depends only on the suffix. This also works at the last gap, where the increment is one. Otherwise use the uniform bound $|D_N-D_{N-1}|\le 2m$: a simple shortest path to $N$ enters from an earlier index at distance at most $2m$ in time and uses only the previous graph before that. Independence proves the estimate. Telescoping and division by $N$ therefore determine $\gamma_d$ to order $m$ from a finite calculation.

## Localizing the capacity

Let $X,Y,Z$ now be three independent walks from zero. For the capacity of the range up through $N$, count each visited site only at its first visit. At time $i$ reverse the past relative to the current site to obtain $X$ and let the future be $Y$. The independent escape walk is $Z$. Thus the mean summand is the probability of
$$
 0\notin X[1,i],\quad Z[1,\infty)\cap(X[0,i]\cup Y[0,N-i])=\varnothing .
$$
Taking Cesàro averages gives $\kappa_d$ as this probability with both finite horizons replaced by infinity, by sandwiching all but a vanishing fraction of summands between infinite and arbitrary fixed horizons. Keep only the exclusions $X_j\ne0$, $Z_j\ne0$ for $1\le j\le2m$ and $Z_i\ne X_j,Y_j$ for $i,j\ge1$ with $i+j\le2m$. The omitted events have total probability $O_m(h^{m+1})$ by the truncation estimate, since each pair equality has probability $p_{i+j}$.

## Exact evaluation through order two

For a word of $l$ increments name axes in their order of first use and choose the first sign on each axis positive by symmetry. If $k$ axes occur, the probability of this signed pattern is exactly
$$
 h^{l-k}\prod_{j=0}^{k-1}(1-2jh)
$$
by exposing each step. Discard patterns with more than $m$ repeated uses because $l$ is fixed. This gives a finite polynomial algorithm to the asserted accuracy.

For $m=2$, [check.py](check.py) evaluates the suffix increment on 18 steps, and the capacity exclusions on 4, 4 and 3 steps of $X,Z,Y$. It sums the three integer coefficients of the pattern weights multiplied by the observables. The resulting triples $(1,-2,-4)$ and $(1,-4,-5)$ give $\gamma_d^2-\kappa_d=h^2+O(h^3)$, proving the expansion.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).

## Scope relative to other work

The fixed-dimension formula of [#15921](https://github.com/OpenRSI-Foundation/physics-commons/issues/15921) has since been accepted. The contribution here is a large-dimension expansion of its two walk constants.
