# Cardy crossings for signed Ising bond perturbations on the pivotal scale

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-8529](https://openrsi.foundation/openrsi-physics/commons/p/PC-008529/). Related threads include [#11136](https://github.com/OpenRSI-Foundation/physics-commons/issues/11136) · [#14194](https://github.com/OpenRSI-Foundation/physics-commons/issues/14194).

## Result and limitations

Consider $n=1$ in the loop problem. Use triangular faces of the domain in the following sense. Put spins on the triangular **dual** sites indexing the honeycomb faces and set the exterior spin to plus. Disagreements are the loops, so their edge weight is $x_e=e^{-2J_e}$. At $J_e=0$ the interior spins are independent fair signs. Use mesh $1/N$. In a fixed rhombus with sides along lattice directions strictly inside the domain, let $F$ denote a plus crossing between two specified opposite sides, using only the sites of the rhombus. Use the usual discretization by a lattice parallelogram with side counts proportional to $N$ (equality of the two side counts is unnecessary).

Write $\pi_4(r,R)$ for the alternating critical four-arm probability in lattice units and
$$
 a_N=\frac1{N^2\pi_4(1,N)}=N^{-3/4+o(1)}.
$$
For arbitrary fixed $B<\infty$, uniformly in **signed, spatially varying** nearest-neighbor couplings $|J_e|\le B a_N$ in a finite domain with $O(N^2)$ sites,
$$
                    |\Pr_J(F)-\Pr_0(F)|=O_B(N^{-c})               \tag{1}
$$
for some $c>0$ (constants may depend on geometry). Thus the Cardy limit persists throughout this shrinking window, including $x>1$. Comparing directly to independent site parameters $1/2\pm O(a_N)$ does not give this conclusion, since that is precisely the nontrivial near-critical field scale. The key is extra smallness for even local bond observables.

This is about a crossing observable of the coloring recovered from the loops. It proves neither full loop convergence nor a result at a fixed $x\ne1$. [#11136](https://github.com/bochencs/pc8529-honeycomb-o2-nested-cle4-schramm-sle4/tree/bff692addd05aead99dac17a6a322e04182684a0) concerns $n=2$. [Pei, #14194](https://github.com/OpenRSI-Foundation/physics-commons/issues/14194) concerns quenched concentration in the ferromagnetic $n=1$ regime, leaving the annealed limit open. See also [Feng's heuristic for fixed positive inverse temperature](https://arxiv.org/abs/2611.35535). I work directly with a local covariance on nearly independent scales.

## Percolation inputs

I use the following triangular-site results.

* Critical quasi-multiplicativity, the plane alternating four-arm exponent $5/4$, plane polychromatic five-arm exponent 2 and half-plane one-arm exponent $1/3$, as reviewed in [Nolin, §§4–5](https://arxiv.org/abs/0711.4948). For example $\pi_4(r,R)\le C_\epsilon(r/R)^{5/4-\epsilon}$, using the fixed-ratio estimates on successive annuli. Fixed factors in radii will be suppressed.
* The four-face coupling, [Garban, Pete and Schramm, Proposition 3.1](https://arxiv.org/pdf/1008.1378), hereafter GPS-I. In particular for arbitrary alternating faces around a square of radius $R$, conditional on reaching an inner square of radius $r$ with four corresponding arms and having an open crossing of the open faces, the induced faces at $r$ couple to the same reference distribution up to error $C(r/R)^b$ for some $b>0$. I use the same-crossing case. The coupling includes the good four-interface event.
* [Garban, Pete and Schramm, Lemma 8.4 and the near-critical scaling theorem](https://arxiv.org/pdf/1305.5526), GPS-II. For independent marks at rate $O_B(a_N)$ independent of fair colors, even the existence of **some** recoloring on the marks producing four alternating arms across an annulus has probability at most $C_B\pi_4(r,R)$ for $1\le r<R\le O(N)$. Use dyadic rounding and a fixed enlargement of the ambient length scale. Also, on scales $L\to\infty$, $L\le N^{0.98}$, independent site density $1/2+O_B(a_N)$ gives critical crossing limits for every fixed-shape quad. Indeed $a_N/a_L\to0$ there. This follows from near-critical process convergence and continuity at deterministic parameter zero (or squeeze between fixed parameters $\pm\varepsilon$ and use continuity there in probability at zero), with the critical quad continuity property.

Here is a useful consequence of the last input for arbitrary measures with every single-site conditional probability within $C_B a_N$ of $1/2$. Color sequentially. At each site use an independent fair coin unless marked with probability $2C_Ba_N$, choosing the marked color with the adaptive probability needed to match the next conditional. Thus the four-arm upper bound applies. Also plus paths are dominated by independent density $1/2+C_Ba_N$ using the fair colors with all marks plus. Bounds for the occurrence of arms in disjoint annuli multiply if we use these independent envelopes, even though the actual spins need not be independent.

In a half-plane along a lattice direction an open arm from distance $l$ to $L\le N^{0.98}$ has probability at most $C(l/L)^{0.30}$ under this upper envelope. For completeness, crossing of a half-annulus of fixed large ratio $M$ by such an arm is a quad crossing. Its limiting probability is at most $M^{-0.32}$ by the critical half-plane exponent (equivalently Cardy's formula in a half-annulus), for $M$ sufficiently large. For growing inner scale the preceding quad limit therefore gives at most $M^{-0.31}$, uniformly by subsequences. Use disjoint half-annuli with bounded factor gaps, say 2, discarding scales below a fixed constant. Choose $M$ so $0.31\log M/\log(2M)>0.30$. This also applies to an arm starting in a box of diameter $O(l)$ near a side by centering on that side.

## Cancellation in a fair inner box

Let $u,v$ be neighboring sites in the center of a square of radius $s$ inside the crossing quad. Fix the colors outside it arbitrarily and use independent fair signs inside. Uniformly in these data,
$$
             |\mathbb E_0[\sigma_u\sigma_v F]|
                   \le C s^{-b_1}\pi_4(1,s),                     \tag{2}
$$
with $b_1>0$. The conditional expectation here and below treats $F$ as a zero-one variable.

First consider an alternating four-face domain $\Theta$ around $u$ at radius $R$. Write $U$ for its open crossing and $P$ for the event that $u$ is pivotal for $U$. Then
$\mathbb E[\sigma_u\sigma_v U]=\tfrac12 \mathbb E[\sigma_v\mathbf1_P]$.
For the color-reversed boundary $\bar\Theta$, interchanging plus and minus sends $U$ to $1-U$ by planar duality, preserving $P$. The signed expectation on the right therefore reverses, and the probability of $P$ is unchanged.

For each of these two boundaries condition on reaching the square of fixed lattice radius 30 with the four arms and on $U=1$. Denote this conditioning event by $A$. It has probability at most $C\pi_4(1,R)$. Since $P$ does not depend on the sign at $u$, and $P\cap\{U=1\}\subset A$,
$$
          \mathbb E[\sigma_v\mathbf1_P\mid A]
           =\mathbb E[\sigma_v\mathbf1_P]/(2\Pr(A)).
$$
If one conditioning has probability zero, pivotality is impossible for both. Otherwise GPS-I applied twice couples the induced faces of the two conditioned systems **with the same colors** except with probability $O(R^{-b})$. Given matching good induced faces the remaining laws inside coincide. Indeed the four interfaces are explored inward up to the inner square. The unexamined center has the product law conditioned on the open connection of the induced open faces. This is the same domain Markov step as in GPS-I §3. The local pivotal test is now a test of this connection alone. Therefore the two conditional signed expectations differ by $O(R^{-b})$. They have opposite signs, giving the required cancellation with factor $\pi_4(1,R)$.

For a general fixed exterior explore the four crossing interfaces from the marked corners inward (wire the alternating target sides with their required colors). Stop each on reaching radius $r=\lfloor\sqrt s\rfloor$ about $u$. If the crossing is decided first, there is no central pivotal. On the pivotal event all four must reach this radius, since both pairings must be possible by changing $u$. Whenever the four explored interfaces form enclosing alternating faces, the unexplored domain has fair independent colors and the remaining test is the open-face crossing. This face extraction is the one in GPS-I §3, in particular the discussion of $G(r,R)$. To spell out its use, adjacent strands in their cyclic order must share a hexagon of their common side in the annulus unless there is a fifth disjoint arm. Otherwise the colored paths along those two sides are disjoint, giving two arms in that sector in addition to one per other sector. On pivotality the sectors continue separately to the inner square. Shared hexagons close the four sides around the unrevealed component. One can check for the enclosing faces from the explored strands themselves, without conditioning on absence of five arms. The part of the experiment where this extraction fails and $u$ is pivotal costs at most
$$
 C\pi_4(1,r)\pi_5(2r,s/2)\le C s^{-b_2}\pi_4(1,s)
$$
by independence on separated annuli and the two exponents. Here sight of a fifth arm refers to the annulus within the fair box. The chance of reaching $r$ on all four strands is at most $C\pi_4(r,s/2)$. On successful extraction apply the face estimate at radius comparable to $r$ and quasi-multiplicativity. This proves (2), working throughout with the pivotal expectation so the error only counts pivotal configurations.

## Integrating bond covariances

Interpolate the couplings by $tJ_e$ for $0\le t\le1$. Write $s=\lfloor N^{1/50}\rfloor$, $L=\lfloor N^{0.98}\rfloor$. For an interior edge $uv$ at distance $l\ge10s$ from the quad boundary, condition outside a square of radius $s$ about $u$. The conditional density inside relative to fair colors differs from one by $O_B(a_N s^2)$ pointwise, by counting incident bonds. The exterior-dependence of the conditional mean of $\sigma_u\sigma_v$ is $O(2^{-c s})$. Indeed in a common-clock single-site heat bath coupling with any two boundaries, at stationarity the disagreement probability satisfies $d_x\le C B a_N\sum_{y\sim x} d_y$ by the logistic conditional law. Iterate up to distance from the boundary, bounding residual disagreements by one. This works with fixed boundary spins as well. The covariance-of-conditional-means term is consequently exponentially small.

The conditional covariance vanishes if $F$ cannot vary by resampling the square. Otherwise replacing the conditional law by fair colors costs $O_B(a_N s^2)$, and (2) applies to the fair covariance. Nonconstancy requires four arms from that box to distance comparable to $l$ (compare all-plus and all-minus fillings and use crossing duality). If $l<L$, there must also be a plus arm to distance comparable to $L$ inside the supporting half-plane of the nearest side, since the two target sides are macroscopically separated. Use annuli separated by fixed factors. Therefore, writing $H(l)=\min(1,(l/L)^{0.30})$,
$$
 |\operatorname{Cov}_{tJ}(\sigma_u\sigma_v,F)|
 \le C_B 2^{-c s}+
 C_B\big(s^{-b_1}\pi_4(1,s)+a_Ns^2\big)\pi_4(s,l)H(l).
$$
For edges within $10s$ of the boundary (including the exterior strip), condition in the same way but use just $C H(s)$ plus the exponential error. A plus crossing affected there must still reach macroscopic distance from this strip location. Further exterior edges give only exponential error. For sites at a fixed exterior boundary the same argument can use the intersection of the box with the spin domain, as fixed exterior spins never change.

There are $O(Nl)$ edges per dyadic depth $l$. By quasi-multiplicativity, after summing the interior bound and multiplying by $a_N$ the nonexponential part is bounded by a constant times
$$
 (s^{-b_1}+a_Ns^2/\pi_4(1,s))
 \sum_{l\ {\rm dyadic},\ s\le l\le C N}
               (l/N) H(l)/\pi_4(l,N)
$$
with the last arm probability taken as one at $l\ge N$. For $l\ge L$ the ratio $1/\pi_4(l,N)$ could eat a small power. To avoid this loss use instead $L=N^{1-\xi}$ **in this interior estimate**, for any sufficiently small fixed $\xi>0$. The half-plane argument works unchanged since $a_N/a_L\to0$. The sum is $O((N/L)^{0.26})$ using $1/\pi_4(l,N)\le C(N/l)^{1.26}$ and $0.30>0.26$. Choose $\xi$ so $0.26\xi<b_1/100$ and $\xi<0.02$. This leaves a power saving. For the boundary strip the original $L=N^{0.98}$ already gives
$a_N N s(s/L)^{0.30}=N^{0.27-0.288+o(1)}$.
Finally the derivative of $\Pr_{tJ}(F)$ is the sum of bond covariances times $J_e$. Integrating proves (1).

The possible gain in (1) is qualitative in the exponent since I take the face coupling exponent as given. A uniform continuation to fixed interaction would require estimates beyond the independent marked-site comparison used here.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3 with the standard library. See the [script](check.py), [recorded output](check_output.txt) and [redacted research summary](log.md). The finite checks cover only the indicated steps.
