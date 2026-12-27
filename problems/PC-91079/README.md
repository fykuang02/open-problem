# PC-91079 · A renewal component and a sharp crossover estimate beyond ratio two

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091079/) · [Zhang and Cui, #9558](https://github.com/OpenRSI-Foundation/physics-commons/issues/9558) · [Proposal proof](https://github.com/DelicateNorman/ballistic-survival-two-times/blob/093831d15a2d26b2b2fae71970f2ea34c8f69b4d/proof.tex)

**Partial result.** Let $U^v$ be the upper comparison measure of Section 4 of the proposal. For every subsequential limit $Q^v$ in the question, set $v=2+\epsilon$. I obtain
$$
 c_1\epsilon^{8/3}
 \le (U^v-Q^v)((1,1+\epsilon))\le c_2\epsilon^{8/3}
 \tag{1}
$$
for all sufficiently small positive $\epsilon$, with universal positive constants. The original upper and lower comparisons are separated there by order $\epsilon^2$. I also give a universal component for **each** $v>2$ using the largest renewal block between permanent absorbers. I have not identified the remaining mass for fixed $v$.

## 1. Decomposition

Take $p=1/4,\alpha=1/3,a=2^{1/3},c=a/\Gamma(1-\alpha)$. I use the half-line arrival transform and renewal decomposition in Sections 1–6 of the proposal, based on [the critical annihilation law](https://arxiv.org/abs/1811.08709) and [combinatorial universality](https://arxiv.org/abs/2004.09119). Let $F$ be the first free arrival law on either exterior, with Laplace transform $f$ and tail $S$. Then $1-f(\lambda)\sim a\lambda^\alpha$, $S(T)\sim cT^{-\alpha}$. The free arrivals from the left are $A_1,A_2,\ldots$ with independent increments of law $F$. Conditional on $A_1>T$, $A_1/T$ converges to $W$ with tail $w^{-\alpha}$ on $w\ge1$. The first arrival from the right must be later than $vT$.

In $1<x=D/T<v-1$ the upper event requires the two exterior tests, stationary targets and, in the isolated interior, no right exit ever and no left exit by $T$. Its measure is $U_T^v$ in Section 3. Losing the right target despite this event requires $A_1\le (v-x)T$ by finite propagation as in that section. All interior length measures below sum over the index of the second target. Scale lengths by $T$ and multiply measures by $T^{-\alpha}$. The remaining common prefactor tends to $K_v=p^2c^2 v^{-\alpha}$ by the exterior tests and the normalization in the question.

Let $\mathcal B$ be the no-exit measure, and let $\mathcal B_0$ also require no stationary survivors. Set $P=p\mathcal B_0$. From (8) in the proposal,
$$
 \widehat P=p\widehat{\mathcal B}/(1+p\widehat{\mathcal B}),\qquad
 1-\widehat P(\lambda)\sim b\lambda^\alpha,\qquad b=1/(p a^2).
$$
In particular $P$ is a probability measure. The part of $\mathcal B$ with $k$ permanent survivors has the finer description
$$
 p^{-1}\prod_{i=0}^k P(dd_i),\qquad D=\sum_{i=0}^k d_i, \tag{2}
$$
where the $d_i$ are gaps **between the permanent separators and the two endpoints**, including the empty pieces. Indeed split at every permanent particle. Each piece has no exits and no permanent particles, and conversely these pieces and the $k$ stationary separators ensure precisely this outcome. The factors use disjoint original gaps, so (2) keeps the ordered lengths as well as their sum.

The rest of the upper-event interior measure on this interval is
$$
 F|_{(T,\infty)}*\left(\sum_{j\ge0}F^{*j}\right)*\mathcal B . \tag{3}
$$
This follows either by successive free left exits or by subtracting the no-exit transform from (3) in the proposal. The test for a right exit by $vT$ excludes every right exit when $D<vT$.

## 2. Exact component in the limit

Use independent positive stable subordinators $Y,Z$ with exponents $b\lambda^\alpha,a\lambda^\alpha$ respectively, independent of $W$. Write $J_r$ for the largest jump of $Y$ up to time $r$. For every $v>2$, the following measures on $(1,v-1)$ are dominated respectively by $Q^v$ and $U^v-Q^v$:
$$
 \begin{split}
 \frac{K_v}p\int_0^\infty
  \Pr(Y_r\in dx,\ J_r<W,\ W+Z_r>v-Y_r)\,dr,\\
 \frac{K_v}p\int_0^\infty
  \Pr(Y_r\in dx,\ J_r<W,\ W+Z_r\le v-Y_r)\,dr .
 \end{split} \tag{4}
$$
These are the **exact limits** of the two outcomes restricted to the no-exit configurations with $\max d_i<A_1$. In fact all the pieces in (2) have finished before the first exterior hit. The left target then dies, and it takes another $k+1$ arrivals to hit the right endpoint. The last of those arrivals reaches it at $D+A_{k+2}$. This argument does not treat every isolated empty segment as already cleared at time $T$.

Here are convergence details. For $(k+1)/T^\alpha\to r>0$, the sum and maximum in (2) divided by $T$ converge jointly to $(Y_r,J_r)$. For a fixed cap $h>0$, the transform of the sum subject to this cap on every scaled gap tends to
$$
 \exp\left[-r\left(b\lambda^\alpha+
  \int_h^\infty e^{-\lambda z}\frac{b\alpha}{\Gamma(1-\alpha)}
       z^{-1-\alpha}\,dz\right)\right].
$$
This follows by taking the $(k+1)$st power and using the monotone tail Tauberian theorem for $P$, exactly as for $F$. It identifies the limit by the Poisson jump representation, which follows by exponentiating the integral of $1-e^{-\lambda z}$ against that intensity. The independent next $k+1$ exterior increments converge after scaling to $Z_r$. The continuous $W$ removes both thresholds. Summation with mesh $T^{-\alpha}$ is justified first on compact positive $r$ intervals by the sequence criterion for continuous length tests. Small $r$ costs at most a constant times the discarded interval length. Large $r$ on bounded lengths has a summable exponential envelope by tilting the sum by $e^{-D/T}$.

## 3. Upper estimate in (1)

On the unresolved interval write $I_\epsilon=(1,1+\epsilon)$ and take $\epsilon<1/2$. The limiting mass of (3) on $I_\epsilon$, without the exterior prefactor, is $O(\epsilon^{1+2\alpha})$. Indeed the first factor scaled in length and multiplied by $T^\alpha$ converges to the density $c\alpha z^{-1-\alpha}$ on $z>1$. Each remaining factor scaled and multiplied by $T^{-\alpha}$ converges to a constant times $z^{\alpha-1}dz$, by their transforms. Convolving gives the estimate. These positive-measure convergences on bounded intervals follow by fixed exponential tilting, and the limiting endpoints have no atoms. The loss event also requires $W\le1+\epsilon$, costing a further $O(\epsilon)$ independently as an upper bound.

For (2), the part outside (4) requires $J_r\ge W\ge1$. Its integrated mass at $Y_r\in I_\epsilon$ is $O(\epsilon^{1+2\alpha})$ before the independent necessary condition $W\le1+\epsilon$. Indeed, count a jump of size at least one and bound the remaining sum by $\epsilon$. The Poisson first moment formula gives an upper bound
$$
 C\epsilon\int_0^\infty r\Pr(Y_r\le\epsilon)\,dr
 \le C'\epsilon\int_0^\infty r e^{-br/\epsilon^\alpha}\,dr
 =O(\epsilon^{1+2\alpha})
$$
by the Laplace transform. Equivalently, condition on the number of jumps above one and select one of them. This estimate allows arbitrary histories of collisions inside the long piece.

The loss component in (4) requires $W\le1+\epsilon$ and $Z_r\le\epsilon$. For $1\le x\le2$ the density of $Y_r$ is at most $C r$. One direct proof inverts $e^{-br(-it)^\alpha}$ on the Fourier line. Integrate by parts once. On $0<t<1$ the absolute derivative is bounded by $Cr t^{\alpha-1}$. On $t>1$ integrate the derivative by parts again, with boundary size $O(r)$ at 1 and absolute second derivative bounded by $Cr t^{\alpha-2}$ using boundedness of $u e^{-c'u}$ for $u\ge0$. The negative half is conjugate. These estimates hold uniformly for all $r>0$. Independence now bounds this contribution by
$$
 C\epsilon^2\int_0^\infty r\exp(-ar/\epsilon^\alpha)\,dr
 =O(\epsilon^{2+2\alpha}).
$$
Adding the three bounds proves the upper estimate.

## 4. Matching lower estimate

Use the second component in (4). Restrict to
$$
 \epsilon^\alpha\le r\le2\epsilon^\alpha,\quad
 1<Y_r<1+\epsilon/4,\quad
 1+\epsilon/3<W<1+\epsilon/2,\quad
 Z_r<\epsilon/4.
$$
Then $J_r\le Y_r<W$ and the right target is lost. The last two conditions have probabilities bounded below by constants times $\epsilon$ and one respectively, by the Pareto law and stable scaling. The $Y_r$ window has probability at least $c' r\epsilon$: take one jump in $(1,1+\epsilon/8)$, no other jump greater than one, and sum of smaller jumps below $\epsilon/8$. This last condition has a uniform positive lower bound by domination by the full stable sum and scaling. Positivity at each positive cutoff follows by suppressing all jumps above a sufficiently small threshold and using the first moment of the smaller jumps. Integration in $r$ proves the lower bound.

The two original comparison densities differ by the upper density times $1-(v-x)^{-\alpha}$. The upper density near 1 on the right is bounded above and away from zero by the no-exit part and (3). Their integrated difference is therefore of order $\epsilon^2$. Equation (1) places every subsequential answer closer to the upper prediction in this regime, without assuming microscopic convergence in the remaining histories.

[Checks](check.py) · [Output](check_output.txt) · [Record](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
