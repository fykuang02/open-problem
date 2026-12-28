# PC-13163 · Square-root window probabilities throughout the ordered phase in the plane

## Priority and scope

[Schuture's review of #8769](https://github.com/OpenRSI-Foundation/physics-commons/issues/8769#issuecomment-8098767281) correctly identifies earlier work that I missed in the [original note](https://github.com/fykuang02/open-problem/blob/a7d32fe0aff4f6ea870a573303f600122dcf2b5c/problems/PC-13163/README.md). Seth Douglas and Nidhal Mghirbi (DM), *Every phase mixture recurs*, [v1.0.0](https://doi.org/10.5281/zenodo.24385705) and [v2.1.0](https://doi.org/10.5281/zenodo.24454765), have priority for the recurrence theorem. Their v2.1.0 covers all $\beta>\beta_c$ for recurrence, and its Theorem D already gives the two-sided fixed-window law for $\beta>\log 2$, including the regime in my earlier note. I correct the novelty claim accordingly.

**Proposed extension.** I prove the missing upper bound for $\beta_c<\beta\le\log 2$, including both parities of the side length. The step that changes the temperature range is a joint estimate on arc diameters. It retains the even-subgraph partition functions on the successive graphs left after deletion. I also give the lower-bound argument for both parities to make the resulting window statement explicit. This is a partial result for [PC-13163](https://openrsi.foundation/openrsi-physics/commons/p/PC-013163/).

[Jacob Damböck’s submission #10438](https://github.com/OpenRSI-Foundation/physics-commons/issues/10438) cites #8769 and proposes a higher-dimensional extension at sufficiently large inverse temperature. Here I use the planar dual model to extend the temperature range. I make no assessment of the higher-dimensional argument.

Let $V$ be either $[-N,N]^2$ or $[-N+1,N]^2$ on the square lattice, with side length $L=2N+1$ or $2N$. The $n=4L$ exterior nearest neighbours have independent fair spins $\eta$. All bonds meeting $V$ have unit coupling, including bonds to the exterior. There is no bulk field. Write $\mu^\eta$ for the finite-volume law, $m(\eta)=\mu^\eta(\sigma_0)$, and $m_*=\mu^+(\sigma_0)>0$ for the infinite-volume plus expectation. Fix any finite $\beta>\beta_c=\tfrac12\log(1+\sqrt2)$.

**Claim.** For each nonempty open interval $I$ with closure in $(-m_*,m_*)$ there are $0<c_I<C_I<\infty$ such that eventually
$$
 c_I n^{-1/2}\le {\mathbb P}\{m(\eta)\in I\}\le C_I n^{-1/2}. \tag{1}
$$
Thus every fixed interior interval for $(1+m/m_*)/2$ has the same order. The bounds concern the distribution over boundaries of the thermal expectation. No uniformity in $\beta$ or a shrinking window is asserted.

## 1. Collar representation and the cost of a single arc after arbitrary deletions

I use the physical collar and deterministic pairing in DM v2.1.0, section *Dual lines and exact conditioning*, especially the lemmas *Collar sources*, *Deleting an arc* and *Conditioning on the open arcs*. Here are the details needed below. Distances and diameters are in the sup norm.

Let $G$ be the square dual grid of side $L$ in edge units. Its edges cross the bonds meeting $V$ one for one. Its perimeter vertices are the gaps of the cyclic collar, including the gap between the two exterior neighbours of each corner. Let $S$ be the gaps at which $\eta$ changes sign. For an edge-deleted graph $H\subseteq G$ with all vertices retained, put
$$
 w=e^{-2\beta},\qquad
 Z_H(Y)=\sum_{F\subseteq E(H),\ \partial F=Y}w^{|F|},
$$
where $\partial F$ is the odd-degree set. Disagreement edges in $G$ have this weight at $Y=S$, normalized by $Z_G(S)$. The physical partition function is $e^{\beta |E(G)|}Z_G(S)$. Indeed the parity constraints express consistency around each face and between consecutive collar spins. Propagating from a collar spin then recovers the spins uniquely.

Pair west with south and north with east at degree four. At degree three pair the available such pair, at degree two pair the two edges, and terminate all unpaired ends. This gives edge-disjoint trails, with one open end at each source. Vertices may be revisited. For an open trail $\gamma$ that can occur, let $\Delta_\gamma$ be its edges and their designated mates at both ends, restricted to the available graph. If its endpoints $a,b$ are sources, occurrence requires precisely the edges of $\gamma$ present and all other edges of $\Delta_\gamma$ absent. This rule still works on a graph with edges removed since missing edges are simply vacant. At a non-mate passage both unused directions are forbidden. At a terminal the mate is forbidden and parity forces either both or neither of the opposite pair.

Define
$$
 q_H(\gamma)=w^{|\gamma|}\frac{Z_{H\setminus\Delta_\gamma}(\varnothing)}{Z_H(\varnothing)} .
$$
For fixed distinct $a,b$ and any integer $d\ge1$,
$$
 \sum_{\gamma:a\to b,\ \operatorname{diam}\gamma\ge d}q_H(\gamma)
 \ \le\ C e^{-cd} . \tag{2}
$$
Only allowable trails are summed. The constants are independent of the deleted edges. Here is a proof that also avoids any splitting at a self-contact.

In the ensemble with sources exactly $a,b$ there is a unique open trail. The left side of (2) is its diameter-event weight divided by the **even** partition function, by the deletion rule. Enlarge $F$ to $D$ by adding each vacant edge independently with probability $w$. Before normalization each admissible $F\subseteq D$ contributes
$$
 w^{|D|}(1-w)^{|E(H)|-|D|}.
$$
For empty sources the number of such $F$ is $2^{|D|-|V(H)|+k(D)}$, by the dimension of the cycle space with $k(D)$ connected components counting isolated vertices. For sources $a,b$ it is the same if $a,b$ are connected in $D$, and zero otherwise, by toggling a connecting path. Consequently after division by $Z_H(\varnothing)$ the empty-source law of $D$ is the free random-cluster law with $q=2$, $p=2w/(1+w)$. The two-source mass is this law restricted to $a\leftrightarrow b$, **without** conditioning or further normalization.

If the open trail has diameter at least $d$, the enlarged cluster of $a$ reaches distance $\lceil d/2\rceil$. For each point $z$ at that distance its connection probability is $Z_H(\{a,z\})/Z_H(\varnothing)$ by the same counting. This is the zero-field two-point function at $\beta^*=\operatorname{artanh} w<\beta_c$ by high-temperature expansion. Griffiths monotonicity bounds it by the infinite-lattice value. [Duminil-Copin and Tassion, the finite-range Ising sharpness theorem](https://arxiv.org/pdf/1502.03050) gives exponential decay. Summing over the $O(d)$ points proves (2). This also covers disconnected $H$ directly.

## 2. A joint bound without counting walks by length

Take distinct prescribed endpoint pairs $(a_j,b_j)$ with all $2k$ endpoints distinct and let $B$ be their union. For any tuple of jointly possible trails joining the pairs set $G_1=G$ and $G_{j+1}=G_j\setminus\Delta_{\gamma_j}$. No trail uses a mate deleted by another, since occupied mates are paired. Assume $B\subseteq S$, as otherwise the event is empty. The deletion rule gives the exact probability
$$
 w^{\sum_j|\gamma_j|}\frac{Z_{G_{k+1}}(S\setminus B)}{Z_G(S)}
 \ \le\ \frac{Z_G(S\setminus B)}{Z_G(S)}
 \prod_{j=1}^k q_{G_j}(\gamma_j). \tag{3}
$$
Indeed $Z_H(S\setminus B)/Z_H(\varnothing)$ is a spin product expectation in the dual zero-field ferromagnet. The second Griffiths inequality makes it nondecreasing under restoration of edges. Apply this once from $G_{k+1}$ to $G$, then telescope the even partition functions. Each $\gamma_j$ is still allowable on $G_j$, as its edges alone reproduce its pairings. One cannot simply replace all the $G_j$ in the product by $G$.

For integer $d_j\ge\|a_j-b_j\|_\infty$ let $T$ require each pair to be joined by a trail of diameter at least $d_j$, and put $D_*=\sum_j d_j$. For each prefix of trails the next graph is fixed. Sum (3) **last trail first**, dropping any further compatibility restrictions for an upper bound and applying (2) on the actual remaining graph. The sum of products is at most $C^k e^{-cD_*}$.

To compare collars use the procedure of DM, *Joint annealed price for specified arcs*. For each pair take a shortest perimeter interval and let $U$ be the symmetric difference of these intervals of collar spins. Then $|U|\le2D_*$ since on the same or adjacent sides perimeter distance is at most twice sup distance, and on opposite sides the sup distance is $L$. Flipping $U$ toggles precisely $B$ in $S$. Put
$$
 F_U=\log Z_G(S\mathbin{\triangle}B)-\log Z_G(S).
$$
This is defined for every collar, irrespective of $B\subseteq S$. Thus $\mu^\eta(T)\le \min(1,e^{F_U}C^ke^{-cD_*})$. Given the bits off $U$, reversal negates $F_U$, and changing one bit alters it by at most $4\beta$. Bounded differences gives
$$
 {\mathbb P}(F_U>t)\le e^{-t^2/(8\beta^2|U|)}
$$
for $t>0$ and nonempty $U$. For $U$ empty the log ratio is zero. Taking $t=cD_*/4$ and all $d_j\ge r_0$ large enough that $k\log C\le cD_*/4$ proves
$$
 {\mathbb E}\mu^\eta(T)\le 2e^{-aD_*},\qquad
 a=\min\{c/2,c^2/(256\beta^2)\}>0. \tag{4}
$$
This replaces the walk count $4^\ell e^{-2\beta\ell}$ in DM's joint estimate. A diameter price for a single arc alone would not justify (4).

Fix $\varepsilon>0$. Let $\mathcal B_r$ be the event that the **sum of diameters** of all open trails of diameter at least $r$ is at least $\varepsilon N$. Select all such trails on this event and record their actual integer diameters. Give the perimeter a fixed linear ordering. Choose the smaller endpoint of each pair and sort these starts. There are at most $\binom nk$ choices of starts and at most $(2d_j+1)^2$ choices of the corresponding other endpoint for a recorded diameter $d_j$. Apply (4) to each valid specification, discarding half the exponential for the threshold. This gives
$$
 {\mathbb E}\mu^\eta(\mathcal B_r)
 \le 2e^{-a\varepsilon N/2}(1+A_r)^n,\qquad
 A_r=\sum_{d\ge r}(2d+1)^2e^{-ad/2}.
$$
Taking $r\ge r_0$ sufficiently large gives exponential decay since $n\le12N$. Markov's inequality gives $\mu^\eta(\mathcal B_r)\le e^{-bN}$ off a set of collars of probability at most $e^{-bN}$, for some $b>0$ and large $N$.

## 3. A positive covariance at fixed depth

Let $K\subset(-m_*,m_*)$ be a compact interval. I show that a collar outside the exceptional set with $m\in K$ forces many large responses. Condition on **all** open trails $\Gamma$. By the DM conditioning lemma cited above, sites incident to primal bonds crossed by $\bigcup\Delta_\gamma$ are fixed. Each remaining connected component has a constant boundary sign and the conditional law is a product of these Ising laws. The fixed sites lie within distance two of some open trail. In particular conditional covariances between spins are nonnegative. Closed curves remain thermally distributed.

Fix a tolerance $\delta>0$ and take a radius $h$ large enough that the plus-boundary expectation at the centre of a radius-$h$ square differs from $m_*$ by at most $\delta$. By monotonicity this holds in any larger plus-boundary domain containing that square, and with reversed sign for minus. Take $\varepsilon<1/8$ small, then $r\ge2h+8$ as in Section 2. Put $D=r+h+4$ and let $Y$ be the spin average on the row at height $N-D$ over $|x_1|\le\lfloor N/2\rfloor$.

On $\mathcal B_r^c$ every open trail is within $\max(r,\varepsilon N)$ of the dual perimeter since it starts there. The centre, its radius-$h$ square and the horizontal segment at height zero under the selected columns therefore lie in one free component for large $N$. Call its boundary sign $s$. For each long trail of diameter $d\ge r$, omit columns in its horizontal projection enlarged by $h+2$ on both sides. This removes at most $d+2h+6\le 2d$ columns per trail. In each remaining column the vertical path up to the selected row and the radius-$h$ square about the row site avoid all fixed sites. Short trails cannot reach these sets even from the north side, by the choice of $D$. Their sites thus belong to the same component as the centre. Since the row has at least $N$ sites, at most a fraction $2\varepsilon$ was omitted.

Write $A=\mu^\eta(\sigma_0\mid\Gamma)$ and $B'=\mu^\eta(Y\mid\Gamma)$. On the good event,
$$
 |A-m_*s|\le\delta,\qquad |B'-m_*s|\le\delta+4\varepsilon .
$$
The law of total covariance and the conditional association above give, for the nonexceptional collars,
$$
 \begin{aligned}
 \operatorname{Cov}_{\mu^\eta}(\sigma_0,Y)
 &\ge \operatorname{Cov}_{\mu^\eta}(A,B')\\
 &\ge m_*^2-m(\eta)^2-4\delta-8\varepsilon-4e^{-bN}.
 \end{aligned} \tag{5}
$$
Indeed $AB'$ differs from $m_*^2$ by at most $2\delta+4\varepsilon$ on the good event, and $|B'-A|$ has the same bound. Each error is at most two on the bad event. Choosing $\delta,\varepsilon$ sufficiently small in terms of $K$ gives a uniform positive lower bound in (5).

## 4. Influence bound and fixed windows

Retain the single-spin argument from the original note. With $x_i$ the interior neighbour of bit $i$, $\eta^i$ the flipped word and $\tau=\tanh(2\beta)$, reweighting by $e^{-2\beta\eta_i\sigma_{x_i}}$ gives
$$
 b_i:=|m(\eta^i)-m(\eta)|
 =\frac{\tau\operatorname{Cov}_{\mu^\eta}(\sigma_0,\sigma_{x_i})}
 {1-\eta_i\tau\mu^\eta(\sigma_{x_i})}. \tag{6}
$$
For adjacent sites $x,y$ away from the origin, the covariance with $\sigma_0$ at $y$ is at least $u$ times that at $x$, where
$$
 u=\tfrac12\min_{j\in\{-3,-1,1,3\}}
 \{\tanh(\beta(j+1))-\tanh(\beta(j-1))\}>0 .
$$
Indeed couple the spin laws conditional on $\sigma_0=+$ and $-$ in increasing order. If $x$ differs the one-site conditional means at $y$ differ by at least $2u$, and otherwise by at least zero. The difference of expectations of any spin in these two laws is twice its covariance with $\sigma_0$ divided by $1-m^2$.

Propagate (5) up $D$ steps column by column and sum (6). Thus for some $\alpha>0$, whenever $m\in K$ off the exceptional set, $\sum_{\rm north} b_i\ge\alpha n$. Since $b_i\le 2$, at least $\kappa n$ north bits have $b_i\ge\kappa$ for a fixed $\kappa>0$. But monotonicity and fairness imply
$$
 {\mathbb E}\sum_i b_i=2{\mathbb E}\left[m(\eta)\sum_i\eta_i\right]\le 2\sqrt n .
$$
This proves the claimed upper bound for every such $K$.

For completeness here are the lower-bound details for either parity. Write $I=(t-\lambda,t+\lambda)$ and use the increasing event $f=1_{\{m\ge t\}}$. Both ends of every boundary-cube edge crossing this threshold lie in a common compact interior interval $K$ for large $N$. Take simultaneous subsequential local limits. Each is a Gibbs state, hence a mixture by [Aizenman–Higuchi, as stated in Coquille and Velenik, Corollary 1.1](https://arxiv.org/pdf/1003.6034). The single-flip likelihood ratio is in $[e^{-4\beta},e^{4\beta}]$ and domination passes to cylinder limits. A Gibbs state dominated by a constant times an extremal one must equal it, since the scaled difference gives a convex decomposition. Thus if one endpoint tended to a pure phase so would the other with the same sign, impossible at this threshold. Enlarge $K$ to contain $\overline I$. Spin reversal and the upper bound on compact intervals give $\operatorname{Var} f\to1/4$.

If $P$ counts pivotal bits then $\operatorname{Var} f\le(\pi/4)\mathbb E\sqrt P$. Indeed, put $D_i f=(f(\eta)-f(\eta^i))/2$ and let $T_s$ average $f(\xi)$ over independent signs given $\eta$ with means $s\eta_i$. Walsh expansion gives
$$
 \operatorname{Var} f=\int_0^1 \sum_i {\mathbb E}[D_i f\,D_i T_s f]\,\frac{ds}{s}.
$$
Conditionally the variables $(\eta_i\xi_i-s)/\sqrt{1-s^2}$ are orthonormal. Their inner products with $f(\xi)$ are $\sqrt{1-s^2}\,D_i T_s f/s$, so Bessel and $\|D f\|_2=\sqrt P/2$ pointwise give the inequality. Hence $\mathbb P(m\in K)\ge\mathbb P(P>0)\ge c/\sqrt n$.

A uniform north run of sufficiently large fixed odd length $\ell$ ensures $b_i<\lambda$ at its midpoint. This uses the unique half-plane Gibbs state at uniform wall strength one, [Pfister and Velenik, (3.17) and (3.25)](https://www.unige.ch/~velenik/papers/PV96.pdf), as also used by DM. Inside a half-box under the run, the extreme assignments on the other three sides bracket the midpoint-neighbour means under either sign of the distant centre spin. Their gap tends to zero with $\ell$ by compactness and half-plane uniqueness. Apply the conditioning identity above and (6).

Partition the north side into disjoint $\ell$-blocks, ignoring the remainder. Except with exponentially small probability all but at most $\kappa n/2$ north positions have both a uniform plus and a uniform minus block with midpoint within a fixed distance $R$. Indeed for an interior position the failure probability is at most $2(1-2^{-\ell})^{\lfloor R/(2\ell)\rfloor}$ for large $R$. Choose $R$ large and ignore $O(R+\ell)$ end positions. A single bit changes at most $2R+1$ failure indicators, so bounded differences applies.

For $m\in K\setminus I$ outside both exceptional sets, use nearby negative blocks when $m<t$ and positive ones when $m>t$. Propagation along the top row and (6) give at least $\rho n$ distinct midpoint flips toward $t$, each of size in $[s_0,\lambda)$, where
$$
 s_0=\kappa u^R(1-\tau)/(1+\tau),\qquad
 \rho=\kappa/[2(2R+1)] .
$$
Let $T_j=\{m\in K,\ |m-t|<\lambda+js_0\}$ for $j\ge0$. Each nonexceptional point of $T_{j+1}\setminus T_j$ has at least $\rho n$ neighbours in $T_j$, whereas each target has at most $n$ incoming edges. Thus
$$
 {\mathbb P}(T_{j+1})\le(1+\rho^{-1}){\mathbb P}(T_j)+O(e^{-cN}).
$$
A fixed number of steps covers $K$, yielding the lower bound for $T_0$.

## 5. Consequences

For every fixed finite spin set $X$, the distance of the marginal from the mixture with clipped weight $(1+m/m_*)/2$ tends to zero uniformly in the boundary by compactness and the plane mixture theorem. Here clipping projects onto $[0,1]$. In total variation, writing $\Delta_X$ for the distance of the two pure marginals, the probability of distance at least $\epsilon$ from **both** is therefore $O(N^{-1/2})$ for fixed $\epsilon>0$, and of exact order $N^{-1/2}$ when $0<\epsilon<\Delta_X/2$, by taking a small fixed window around weight $1/2$ for the lower bound. The argument does not give a matching lower bound at equality.

For odd sides, successive physical collars are disjoint under a single random field. Applying Borel–Cantelli to a countable interval basis in (1) recovers DM's recurrence statement. Neither that statement nor the older low-temperature window bound is claimed as new. Planarity enters through both the dual line representation and the identification of all Gibbs states. This proof gives no three-dimensional recurrence conclusion.

## Finite checks

Run `python -B -I -X utf8 check_joint.py` with the standard library. The [program](check_joint.py) enumerates the dual grid of a two-by-two square at $w=1/3$, inside the additional temperature range. It checks 4,514 arc specifications for the joint probability, the telescoping identity and (3), and 147,456 endpoint-pair counts in the cluster coupling. [Output](check_joint_output.txt). These checks test finite identities only. The old tests in the linked original directory concern the earlier proof.
