# PC-13584 · A logarithmic time cost for pendulum transfers with small leakage

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-013584/). **Partial result, necessary times.** I give a lower bound with a time-dependent penalty for keeping the energy near two sites. It applies to fixed admissible short-range and summably decaying interactions under the explicit locality condition below. For a path of $n$ steps, energy $h>0$ and accuracy $0\le\eta<h/2$, let $\mathcal S$ contain the path edges on which the pair invariance hypothesis holds. Take it to be the set of these path edges or any enlargement satisfying the same hypothesis. Define
$$
 \ell(t)=\inf_{S\in\mathcal S}\sup_{j\notin S}|E_j(t)|,\qquad
 W(u)=1+\log^+(1/u),\qquad E_j=p_j^2/2+\cos q_j-1.
$$
For every orbit realizing the visits in elapsed time $T$,
$$
 n(h-2\eta)\ \le\ C\epsilon\left[n+\int_0^T\frac{dt}{W(\epsilon+\ell(t))}\right]. \tag{1}
$$
Here $C$ depends on $h$ and the interaction, independent of the path, dimension of a finite truncation with the same bounds, $\eta$ and small $\epsilon$. This is also an infinite-lattice estimate. In particular for $\eta\le h/4$ and sufficiently small $\epsilon$,
$$
 T\ge c_h n/\epsilon .
$$
If $\ell(t)\le\delta$ between visits as well, the lower bound improves to
$$
 T\ge (c_h n/\epsilon)\,[1+\log^+(1/(\epsilon+\delta))].
$$
One may take $\delta=\eta$ **only under this extra condition**. More generally, for any $\delta>0$,
$$
 T/W(\epsilon+\delta)+|\{t:\ell(t)>\delta\}|\ \ge\ c_h n/\epsilon.
$$
Thus a trajectory achieving $T\le K n/\epsilon$ must spend at least $c_h n/(2\epsilon)$ time outside a fixed two-site energy tolerance depending on $K,h$ and the interaction, for sufficiently small $\epsilon$. The best pair can change with time. Neither a construction with a matching time nor an upper bound on waiting times is obtained.

## Interaction assumptions

Write the perturbation vector field as $\epsilon F$. Use angular distance on the circle. On the bounded momentum range $p_j^2/2\le 2h+2$ assume
$$
 |F_j(z)|\le C,\qquad
 |F_j(z)-F_j(z')|\le \sum_k b_{jk}\,\operatorname{dist}(z_k,z_k'),
 \qquad b_{jk}\ge0,\quad\sup_j\sum_k b_{jk}<\infty .
$$
For $j\in S\in\mathcal S$ suppose $F_j$ vanishes when every site outside $S$ is at the saddle $(0,0)$. This is the pair condition of [Giuliani and Guardia, §3 H2](https://arxiv.org/pdf/2204.10602#page=16). The Lipschitz assumption holds for smooth finite-range interactions with uniform derivative bounds and for sums of local interactions with uniformly summable derivative bounds. For example one can sum the bounds of the derivatives of $F_j$ with respect to coordinate $k$ over all terms containing both sites to form $b_{jk}$. A uniform bound $C\Gamma(j-k)$ with summable $\Gamma$ suffices for these sums. Stating the estimate on differences avoids a coordinatewise differentiation issue for general maps on $\ell^\infty$.

Compare [Kaloshin, Levi and Saprykina](https://www.marklevimath.com/_files/ugd/4d55eb_c1bca5c15c4342578c1ad0d9b9a7d8c8.pdf) on transfer for a specially localized perturbation and [Berti, Biasco and Bolle](https://arxiv.org/abs/math/0203188) on logarithmic diffusion times in a different finite-dimensional class. The estimate here uses time spent near the pendulum separatrix in the actual variable energy profile.

## A short interval near the separatrix

On the bounded range $|\dot E_j|\le C\epsilon$ for every $j$ by cancellation of the free Hamiltonian vector field. This also bounds the Lipschitz constant of $\ell$. Put $D=\epsilon+\ell(t_0)$ and consider an interval starting at $t_0$ of length at most $W(D)/4$ within the bounded range. I claim
$$
 \int|\dot E_j(t)|\,dt\le C\epsilon\quad\text{for every }j. \tag{2}
$$
This is immediate for $D$ bounded away from zero. Otherwise choose one pair $S$ at $t_0$ with $|E_k(t_0)|\le D$ off $S$. It need not stay optimal.

Write $r(q,p)=2|\sin(q/2)|+|p|$, comparable to distance from the saddle. At each $k$ off $S$, start a free zero-energy solution at the same angle and choose momentum $p_0$ of magnitude $2|\sin(q/2)|$ with the original sign (either at zero). Then $|p-p_0|\le\sqrt{2D}$. On a free separatrix $r=2|p|$, whose integral over all time is $4\pi$ by monotone traversal of one period in lifted angle. The constant saddle costs zero.

The free field $(p,\sin q)$ is 1-Lipschitz in the sum norm on lifts. At elapsed time $s$ the perturbed pendulum differs from this free solution by at most $e^s(\sqrt{2D}+C\epsilon)$ by Gronwall, regardless of forces from other coordinates. Its integrated difference on this interval is bounded by $C D^{-1/4}(\sqrt D+\epsilon)$. Thus
$$
 \int r(q_k(t),p_k(t))\,dt\le C
$$
uniformly for every site outside the pair. This step uses that small *absolute* energy constrains distance to the separatrix, although a pendulum can initially be far from the saddle.

For $j\notin S$, $|\dot E_j|\le C\epsilon r(q_j,p_j)$ since the local energy gradient vanishes at the saddle. For $j\in S$, pair invariance and the summable Lipschitz bound give $|\dot E_j|\le C\epsilon\sum_{k\notin S} b_{jk} r(q_k,p_k)$. Both prove (2), even with infinitely many simultaneous excursions.

## Adaptive intervals and stopping

On each such interval $W(\epsilon+\ell(t))\le C W(D)$. Indeed if $D\le\sqrt{\epsilon}$ the inequality follows by replacing the argument on the left by $\epsilon$. Otherwise $C\epsilon W(D)=o(D)$ uniformly, so $\epsilon+\ell(t)\ge D/2$. Partition any bounded-range segment greedily into intervals of length $W(D)/4$ with $D$ recomputed at each start, plus possibly a final shorter interval. Each full interval contributes at least a constant to the integral in (1). By (2) the total variation of any one site energy on the segment is bounded by $C\epsilon$ times one plus that integral.

For each path step stop at the next visit or when $\sup_j E_j$ first reaches $2h$, whichever comes first. The range used above holds on this prefix, and the supremum is continuous for the bounded lattice flow. If the visit comes first, the departing site loses at least $h-2\eta$. Otherwise some site attains more than $7h/4$ from initial energy at most $h+\eta$. Its change is at least $(h-2\eta)/2$. This avoids any global momentum hypothesis between visits. Sum the prefix bounds, using positivity of the integrand on the omitted portions, to obtain (1).

[Check](check.py) · [Output](check_output.txt) · [Record](log.md). The numerical check isolates (2)'s comparison with the free separatrix for both signs of the energy.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
