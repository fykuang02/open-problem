# PC-14027 · A static disorder contribution to front wandering in a quartic SYK chain

## Results and limitations

For the ordinary time-independent Gaussian chain below we determine the first possible nonconstant Gaussian polynomial component of the front. It is an explicit sum of **time-independent** independent variables with coefficients equal to local response derivatives. It is asymptotically Gaussian after normalization, with an exact covariance kernel. The remainder is orthogonal and can add further fluctuations.

Two consequences are a lower bound on the transition time width of the disorder-averaged front, uniform in distance and volume, and an independent common shift of all log arrival times in finite volume. In units of the interaction strength, if the averaged squared commutator changes by any fixed amount $\delta>0$ between times $t_1<t_2$, $t_1\ge1$, then
$$
 t_2-t_1\ \ge\ c\,\delta\,\frac{\sqrt{t_1}}{N^{5/2}}.            \tag{1}
$$
In a chain of length $L=O(t_1)$ the denominator improves to $N^2$ with a constant depending on $L/t_1$. At a ballistic arrival $t_1\asymp x$ this gives a temporal broadening bound directly in terms of the separation. It rules out a forever bounded-width disorder-averaged ballistic front at any fixed $N$ in this model.

These are partial results for [PC-14027](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14027). We do not assume or prove that the model has an infinite-$N$ limiting front of a specific form. The leading nonconstant order in the Gaussian polynomial decomposition need not dominate all orders in $1/N$. Neither a sharp broadening coefficient nor a full stochastic evolution follows. For comparison see [Xu and Swingle](https://arxiv.org/abs/1805.05376) on operator growth and [Stanford, Vardhan and Yao](https://arxiv.org/abs/2311.12121) on ordinary and Brownian chains.

## 1. Model and exact projection

Use a finite interval of $L$ clusters with $N\ge4$ even Majoranas per cluster, $\{\gamma_i,\gamma_j\}=2\delta_{ij}$ with a global indexing. Start with the infinite-temperature normalized trace $\tau$. A block $a$ is a single cluster or a nearest-neighbor link. Write $\mathcal I_a$ for all four-subsets within a single cluster, or all four-subsets with two indices on each endpoint of a link. Put
$$
 H=\sum_a H_a,\quad H_a=\frac{J_a}{N^{3/2}}\sum_{I\in\mathcal I_a}G_I\Gamma_I,
 \quad d_a=|\mathcal I_a|=\binom N4\ \text{or}\ \binom N2^2 .
$$
Here $\Gamma_I$ is the ordered product of the four Majoranas, a Hermitian unitary, and $G_I$ are independent real standard normals **drawn once**. Take $0<J_a\le1$, in particular fixed homogeneous strengths by block type. At distinct clusters $0,x$ average over all bilinear probes $A=i\gamma_i\gamma_j$ on 0 and $B=i\gamma_k\gamma_l$ on $x$. Put
$$
 F(x,t)=\operatorname{avg}_{A,B}\ \tfrac14\tau([A(t),B]^\dagger[A(t),B]),
 \quad A(t)=e^{itH}Ae^{-itH},\qquad f(x,t)=\mathbb E F(x,t).
$$
Thus $0\le F\le1$. Write $u=(x,t)$, $\partial_a=J_a\partial_{J_a}$, and allow independent strength variations at the homogeneous point.

**Projection formula.** The linear Gaussian component vanishes. The orthogonal projection of $F(u)-f(u)$ onto all centered quadratic polynomials in the couplings is
$$
 F^{[2]}(u)=\sum_a\frac{\partial_a f(u)}{2d_a}
     \sum_{I\in\mathcal I_a}(G_I^2-1).
 \tag{2}
$$
Consequently for every finite set of spacetime arguments the covariance matrix of $F$ dominates, in positive semidefinite order,
$$
 \mathcal K(u,v)=\sum_a\frac{\partial_a f(u)\,\partial_a f(v)}{2d_a}.
 \tag{3}
$$
These conclusions also apply to bounded functions of the front history invariant under local relabelings, with their own means replacing $f$.

**Proof.** Flipping the sign of a single Majorana transforms every coupling containing it by a minus sign and leaves $F$ unchanged. Such basis changes preserve the operator relations and normalized trace, and change each probe at most by a sign. Thus the coefficient of $G_I$ is zero. For $I\ne I'$ flip an index in the symmetric difference to eliminate $G_I G_{I'}$. Permutations within clusters show that the coefficients of $G_I^2-1$ agree in each block. Finally differentiation of the Gaussian density for the scaled coefficients $J_aG_I$ gives
$$
 \partial_a f=\mathbb E\!\left[F\sum_{I\in\mathcal I_a}(G_I^2-1)\right].
$$
This works for bounded measurable front functionals too, holding their definitions fixed as the strength varies. The centered sum has variance $2d_a$. Orthogonality proves (2) and (3).

At large $N$ any deterministic linear combination of the projected field with positive variance, standardized by its own standard deviation, converges to a standard Gaussian, allowing the arguments and $L$ to vary with $N$. Indeed the independent $G_I^2-1$ have a common finite third absolute moment and each normalized coefficient is bounded by $(2\min_a d_a)^{-1/2}=O(N^{-2})$. The sum of the cubed absolute coefficients is therefore $O(N^{-2})$, giving the central limit theorem by Lyapunov's criterion. This component has temporal correlations from **the same** variables at all times. Treating this component alone as independent noise increments would in general give a different covariance.

As a microscopic check the projection captures the entire first nonzero Taylor term at $x=1$. At order $t^2$, only the connecting block contributes. For a microscopic quartic to anticommute with both probes, each pair must have odd overlap with its probe's pair. The fraction of such probes per endpoint is $p_N=2(N-2)/\binom N2$. Each contributing double commutator has norm four, and distinct monomials are trace-orthogonal after multiplying by the same probes. Thus the coefficient of $t^2$ is precisely
$$
 \frac{4J_{(0,1)}^2 p_N^2}{N^3}\sum_{I\in\mathcal I_{(0,1)}} G_I^2 .
$$
This early-time example does not establish quadratic dominance in the front regime.

## 2. A common clock and arrival statistics

Scaling all $J_a$ rescales time, so
$$
 \sum_a\partial_a f=t\,\partial_t f,\qquad
 \operatorname{Var}F(x,t)\ge \frac{(t\partial_t f)^2}{2D},
 \quad D=\sum_a d_a .                                            \tag{4}
$$
The inequality follows from (3) and Cauchy–Schwarz. In a chain with $L\le C t_1$, using $D\le 2 L N^4$ and $\operatorname{Var}F\le1$ in (4) and integrating gives the stronger version of (1).

There is also an exact finite-volume statement for first arrival times. For a threshold strictly between zero and one let $T_x=\inf\{t>0:F(x,t)\ge\text{threshold}\}$. Work conditionally on finite arrivals at a specified list of sites if that event has positive probability. The Gaussian vector has the decomposition $G=R\,\widehat G$ where $\|\widehat G\|=\sqrt D$, its direction is uniform and $D R^2$ is independent chi-squared with $D$ degrees of freedom. The event of eventual arrival depends only on direction. On this event,
$$
 \log T_x(G)=\log T_x(\widehat G)-\log R.
$$
The second term is independent of the entire first vector. Its variance is $\psi_1(D/2)/4=1/(2D)+O(D^{-2})$, with $\psi_1$ the trigamma function. This follows by differentiating $\mathbb E R^s=(2/D)^{s/2}\Gamma((D+s)/2)/\Gamma(D/2)$ twice in the log and using $\psi_1(y)=\sum_{k\ge0}(y+k)^{-2}$. The normalized fluctuation is asymptotically Gaussian by the chi-square central limit theorem. This common component disappears from differences of log arrival times. It is a coherent sample-wide correction and depends on Gaussian rather than fixed-norm disorder.

## 3. Eliminating the volume from (4)

The estimate (4) alone degenerates on long intervals. The following locality argument limits the number of relevant coupling blocks without assuming ballistic transport. For any link,
$$
 \mathbb E\|H_a\|\le N.
$$
Indeed represent it on its two clusters of dimension $2^N$. Expanding the $2N$-th trace moment and pairing the real Gaussian entries gives at most $2^N(2N-1)!!(d_a/N^3)^N$, by the operator norm one of a product of monomials and $J_a\le1$. This bounds the mean of $\|H_a\|^{2N}$ and is at most $N^{2N}$ by $d_a\le N^4/4$ and $(2N-1)!!\le(2N)^N$. Even operators on disjoint clusters commute, so ordinary support comparisons below apply.

Truncate to clusters within radius $r$ of zero, intersecting with the finite chain, and write $A_r(t)$ for the truncated evolution. Let $S_r$ be the sum of norms of the at most two bonds between shells $r-1$ and $r$. Duhamel comparison against the inner Hamiltonian plus the uncoupled outer shell gives, for $r\ge2$,
$$
 \delta_r(t):=\|A_r(t)-A_{r-1}(t)\|
 \le 2S_r\int_0^t \delta_{r-1}(s)\,ds .
$$
Indeed the added bonds commute with $A_{r-2}(s)$, which can be subtracted inside the commutator. For $r=1$ use $\delta_1(t)\le2S_1 t$. Therefore
$$
 \delta_r(t)\le \frac{(2t)^r}{r!}\prod_{j=1}^r S_j,\qquad
 \mathbb E\delta_r(t)\le(4Nt)^r/r!
$$
by independence. The squared-commutator functional changes by at most $2\delta_r$ between successive truncations, including when the probe lies outside the truncated region. These summable bounds also give a volume-independent infinite-chain limit of $f$ at fixed $x,t,N$.

For a coupling block $a$ of outer radius $r$ (largest absolute site index in it), the radius $r-1$ truncated observable is independent of that block. Subtract it in the Gaussian derivative identity. The centered quadratic score there has first absolute moment at most $\sqrt{2d_a}\le 2N^2$. To avoid any dependence between the score and the shell increments, one can use the following bound directly. The truncated and full observables differ by at most one and in mean by at most $2\sum_{j\ge r}(4Nt)^j/j!$. Thus by Cauchy–Schwarz
$$
 |\partial_a f|\le 2 N^2\left(2\sum_{j\ge r}(4Nt)^j/j!\right)^{1/2}. \tag{5}
$$
For $r\ge R=\lceil32Nt\rceil$ the factorial bound $j!\ge(j/e)^j$ makes this at most $4N^2\,2^{-r/2}$. There are at most four blocks per positive radius. Summing (5) bounds the outer contribution by $C N^2 2^{-R/2}$.

Apply Cauchy–Schwarz to the **inner** sum using (3), with at most $4R+1$ blocks of size at most $N^4$. For $t\ge1$ this gives
$$
 |t\partial_t f|\le C N^2 \sqrt{Nt}\,\sqrt{\operatorname{Var} F}
                   + C N^2 2^{-R/2}.
$$
Using the bounded variance gives $|\partial_t f|\le C' N^{5/2}/\sqrt t$. Integration over $[t_1,t_2]$ proves (1), uniformly over all finite intervals. Taking limits of the two endpoint values transfers it to the infinite chain. In particular the absence of eventually sharp transitions at fixed $N$ does not require identifying the late-time stochastic process.

## Reproduction

Run `python -I -B -X utf8 check.py`. It verifies the parity count, the short-time coefficient variance, the trace-moment constants and the shell-tail estimate for finite examples. Equations (1)–(5) are analytic bounds.
