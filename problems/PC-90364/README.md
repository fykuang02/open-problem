# A Poisson scale for late winding changes in the phase-lag ring

**PC-90364 · partial result.** Use the oscillator ring and the last winding change $T_N$ in [#3267](https://github.com/OpenRSI-Foundation/physics-commons/issues/3267). Take $2\pi/5\le\alpha\le\pi/2$, including both endpoints. Define the one-edge instantaneous intensity $\lambda_N(t)$ by (2) below. I obtain, uniformly,
$$
 c_0 e^{-6t}\le\lambda_N(t)\le C e^{3t}.
$$
For **any** sequence $0\le t=t_N\le b\log N$, $0<b<1/18$, and any fixed $x>0$, the number of actual changes of $q$ on
$$
 \left(t,t+\frac{x}{N\lambda_N(t)}\right)
$$
converges in total variation to a Poisson variable of mean $x$. In particular the silence probability on that interval tends to $e^{-x}$. For any fixed $b$ in this range, with probability tending to one **every** subinterval of $[0,b\log N]$ of length
$$
 C_b N^{-1+6b}\log N
 \tag{1}
$$
contains a winding change in its interior. On a fixed positive horizon the corresponding upper bound on silence length is $C_H(\log N)/N$.

[Yu and Qian #3594](https://github.com/OpenRSI-Foundation/physics-commons/issues/3594) and [Zhang and Cui #3627](https://github.com/OpenRSI-Foundation/physics-commons/issues/3627) use two-coordinate hitting tests to give a longer logarithmic horizon, with a width-squared cost for short intervals. I use the [flow derivative estimate (1) in #3627](https://github.com/DelicateNorman/pc-90364-metric/blob/5cc95a58668aff71ee2e2deccc6189af9b6f4ed3/proof.pdf), the degree principle of those papers, and a three-coordinate transverse test with a **linear** width cost. New ingredients are the volume-uniform local upper estimates and the rare-event law. The result improves the resolution in time on shorter growing horizons. It does not improve their lower bound for the full mean.

## 1. Cut flux and density bounds

Write $c=\cos\alpha$, $\beta=\pi/2-\alpha$, and take all gaps modulo $2\pi$. Then
$$
 F_i=\dot X_i=\cos(X_{i+1}-\beta)-\cos(X_{i-1}+\beta)-2c\sin X_i .
$$
Both the row and column absolute sums of $DF$ are at most 3. Speeds are at most 3 and accelerations at most 9. Initial gaps have Haar law on the sum-zero subtorus, so omitting any one gap gives independent uniform angles. As in #3627, almost every initial condition has only transverse, nonsimultaneous hits over all finite times. Indeed two cuts impose two independent conditions. At a single cut tangency requires equality of the two neighbor cosines, the union of two additional affine conditions each independent of the cut. Sweep the resulting codimension-two sets backwards over bounded time, then take the countable union. No other events change the winding. For these initial data hits are isolated and finite on compact intervals.

Let $p_t$ be the gap law density relative to Haar. When writing densities of a few gaps, also use normalized Haar on each coordinate. With $p_t^{(3)}$ the density of $(X_{i-1},X_i,X_{i+1})$, set
$$
 \lambda_N(t)=\frac{1}{2\pi}\int
 |\cos(v-\beta)-\cos(u+\beta)|\,p_t^{(3)}(u,\pi,v)
                 \frac{du\,dv}{(2\pi)^2}.                     \tag{2}
$$
It is independent of $i$ by cyclic symmetry.

Writing $\Phi$ for the gap flow, the negative logarithm of $p_t$ at a final point is the integral of $\operatorname{div}F$ along its backward trajectory for time $t$. The divergence on the constrained subtorus equals the ambient trace $-2c\sum_i\cos X_i$, because $DF$ has range tangent to it. The gradient of this trace has infinity norm at most $2c$. Backwards the variational flow has induced 1-norm at most $e^{3s}$. Consequently in coordinates omitting a compensating gap, every derivative of $\log p_t$ has magnitude bounded by
$$
 4c\int_0^t e^{3s}ds\le e^{3t}=:L .
$$
The factor two is for the compensating displacement. This relative bound survives integrating out coordinates. Thus every $k$-gap density for $k<N$ is bounded by $C_k L^k$, by integrating over a cube of side $1/L$ at its maximum. For (2) use the one-gap bound after integrating the neighbors.

For the lower bound vary the three initial gaps, compensating on a fourth gap, keeping other free coordinates fixed. The resulting map to the three gaps at time $t$ has degree one by the flow homotopy. Its derivative norm is at most $4e^{2t}$: the lifting inclusion costs 2, and #3627 bounds the full Euclidean derivative by $2e^{2t}$ or less. By change of variables with multiplicity, preimages of measurable sets have at least $(4e^{2t})^{-3}$ times the target volume. Equivalently, apply degree integration to each smooth nonnegative density against the signed Jacobian, then bound the Jacobian by its absolute supremum. Integrating the other free coordinates gives $p_t^{(3)}\ge 4^{-3}e^{-6t}$ everywhere by continuity. The two shifted cosines in (2) have a mean absolute difference bounded below by $1/2$, since their difference has second moment one and magnitude at most two. This proves the stated positive lower bound.

## 2. A short window

Let $H_i$ denote at least one cut hit at edge $i$ in $(t,t+h)$ and $B_i$ that the lift crosses a cut between endpoint values, meaning the two endpoint values are in different cut intervals. For $0<h<1/10$ and $Lh\le 1/10$,
$$
 \Pr(H_i)=h\lambda_N(t)+O(L^2h^2),\quad
 \Pr(H_i\setminus B_i)+\Pr(\text{at least two hits at }i)=O(Lh^2),
 \quad
 \Pr(H_i\cap H_j)\le C L^2 h^2\quad (i\ne j).                   \tag{3}
$$
To verify the middle bound, two hits require a zero velocity between them and initial distance $O(h^2)$ from the cut by the acceleration bound. The last bound follows from two initial distances at most $3h$. Both use the local density estimates at time $t$.

For the first formula use the signed distance $y$ to the cut at time $t$ and freeze the velocity there to $f=\cos(v-\beta)-\cos(u+\beta)$ at the observed neighbor values. The endpoint crossing test agrees with $y$ lying between 0 and $-hf$ except possibly when $|y+hf|\le C h^2$, since any relevant initial $y$ has $|y|\le3h$. For a strip of this width, use the relative derivative estimate in the central coordinate to bound the density by a constant times $p_t^{(3)}(u,\pi,v)$, whose integral is $O(L)$. Inside the main strip the relative density error is $O(Lh)$. This proves (3).

## 3. Localizing the tests

For each site keep only initial gaps within cyclic distance $R=\lceil100\log N\rceil$ and set the rest to zero. Evolve on the full gap torus and use the endpoint test for this approximate central track, denoted by $\widetilde B_i$. No sum constraint is needed for the auxiliary evolution. The central lift error through $b\log N+1$ is bounded by
$$
 2\pi\sum_{k\ge R}\frac{(3(b\log N+1))^k}{k!}\le N^{-30}
$$
for large $N$, by iterating the Lipschitz integral inequality with nearest-neighbor support and using $k!\ge(k/e)^k$. A disagreement with $B_i$ requires an endpoint within that distance of the cut, so its probability is $O(N^{-29})$ by the one-site bound at the two times. Disjoint neighborhoods define independent tests whenever their **union omits at least one gap**, by the exact marginal property of initial Haar measure.

Put $h=x/(N\lambda_N(t))$. Uniformly $h\le C_x N^{-1+6b}$, $L\le N^{3b}$ and $N R L^2 h^2=o(1)$. Thus the actual count equals the sum of localized indicator variables with probability $1-o(1)$ by (3). Each localized probability is $x/N+o(1/N)$.

Partition the ring into retained consecutive blocks of $m=\lceil(\log N)^2\rceil$ test centers with gaps of at least $2R+2$ unused centers between blocks, discarding a final remainder. This loses $o(N)$ centers and hence $o(1)$ in probability. The blocks are mutually independent, with unused coordinates even after enlargement. Within retained blocks the total probability of a pair of successes is bounded by
$$
 C N R (L^2 h^2+N^{-29})+O(Nm/N^2)=o(1)
$$
using (3) for nearby pairs and independence for more distant pairs. Hence the indicators of nonempty blocks have total mean $x+o(1)$ and maximal probability $o(1)$. Their sum converges in total variation as stated: coupling a Bernoulli of parameter $p$ with a Poisson of mean $p$ costs $O(p^2)$ by direct summation, and these costs add. This elementary blocking argument avoids asserting independence of all the local tests around the constrained ring.

## 4. Uniform control of silent intervals

On a grid take $h=A N^{-1+6b}\log N$ for a fixed large $A$. Then $p=h\lambda_N(t)\ge c_0 A\log N/N$ and $m L^2 h^2=o(p)$ uniformly. Each retained block above is nonempty with probability at least $mp/2$ for large $N$ by the first two inclusion-exclusion terms and (3). Consequently the probability of silence on one grid cell is at most $\exp(-Np/4)+O(N^{-28})$, since any endpoint crossing is a hit. A union bound on the grid proves (1) with $C_b=3A$, as every such interval contains a full open grid cell. For fixed horizon use the same proof with $L$ and $1/\lambda_N$ bounded in terms of that horizon and $h=A_H(\log N)/N$.

The times studied here remain far short of the scale in the conjecture of [Yan et al.](https://arxiv.org/abs/2603.02135). This argument makes no assertion about almost sure stabilization, eventual means, or superlinear growth. For background on basin questions see [the cycle-graph sync basin work](https://arxiv.org/abs/2506.03419).

Run **python -I -B check.py** with NumPy and SciPy. It tests the flux normalization, constrained derivative and log-density sign, including a direct integration of the tangent determinant. It does not simulate the claimed scaling limit.
