# Common Gaussian fluctuations for heterogeneous random-link costs

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-12589](https://openrsi.foundation/openrsi-physics/commons/p/PC-012589/) · Research extension · Not independently refereed

## Statement

[A-rated #3803](https://github.com/OpenRSI-Foundation/physics-commons/issues/3803) gives the centered CLT and variance for uniform costs in the question. I assume its [uniform theorem and simultaneous completion estimate](https://github.com/DTitovAI/physics-commons-research/blob/9e1869ad7b077b1826ce7e3a58a17d28a4bd8a35/pc-12589-matching-clt/proof.md) and the PWIT facts in its [tree argument](https://github.com/DTitovAI/physics-commons-research/blob/9e1869ad7b077b1826ce7e3a58a17d28a4bd8a35/pc-12589-matching-clt/trees.md). See also [Aldous](https://arxiv.org/abs/math/0010063) for the invariant tree optimizer and [Malatesta, Parisi and Sicuro](https://arxiv.org/abs/1905.08529) for replica and cavity fluctuation calculations.

Take even $n$, independent uniform $U_e$ on the edges of $K_n$ and deterministic nonnegative nondecreasing costs $h_e(U_e)$, allowed to depend on $n$. Assume for some $c>0$ and $\eta>0$
$$
 \lim_{\delta\downarrow0}\sup_{n,e,0<u\le\delta}|h_e(u)/u-c|=0,\qquad
 \sup_{n,e}\mathbb E h_e(U_e)^{2+\eta}<\infty .
$$
Write $M_h,M_0$ for the two minimum total costs with the transformed and original uniform prices. Then
$$
 n\operatorname{Var}(M_h-cM_0)\to0.
$$
Thus any fixed finite family on the **same uniforms** with respective slopes $c_i$ has jointly centered $\sqrt n$ fluctuations converging to $(c_i Z)_i$, with covariance convergence, $Z$ centered normal with variance $2(\zeta(2)-\zeta(3))$. No rate of approach to the slopes is assumed. Exact expectation centering matters. If additionally $h_e(u)=cu+d u^{3/2}+o(u^{3/2})$ uniformly for common $d$, I obtain
$$
 \sqrt n(M_h-cM_0)\longrightarrow \tfrac d2\mathbb E Y_\star^{3/2}
 \quad\text{in }L^2
$$
for the price $Y_\star$ matched to the root in the canonical Poisson weighted infinite tree (PWIT).

## 1. Common prices and overlap

Put $x_e=nU_e$, $H_e(x)=n h_e(x/n)$ and $F_h=nM_h$, $F_0=nM_0$. At ties choose the optimizer of smallest total $x$ among primary minimizers. Almost surely this is unique by continuity of the common uniform inputs. Values at endpoints can be assigned by one-sided limits.

We may initially suppose $a x\le H_e(x)\le A x$ with fixed $0<a<A<\infty$. Indeed choose a fixed small $\delta$ where the two-sided linear bounds hold and extend the quantiles above $\delta$ linearly with slope $c$. In both models each edge of price $x>n\delta$ costs at least $an\delta$ on the scaled axis. On the simultaneous good event of #3803, deleting one edge leaves two vertices that can be rematched at added uniform price $O(\log^2 n)$ using only edges below $n\delta$. Thus neither optimum uses a high edge, and transformed optima in the original and extended models agree. The failure probability can be $O(n^{-p})$ for arbitrarily large fixed $p$. Each scaled optimum has $L^{2+\eta}$ norm $O(n^2)$ by comparison to one fixed perfect matching. Hölder thus makes the replacement error $o(\sqrt n)$ in $L^2$ by choosing $p$ large.

Denote by $Y_h$ the **uniform** price matched to a uniform vertex in the transformed optimizer, and similarly $Y_0$. Both have all fixed moments bounded uniformly. In fact remove the selected edges of uniform price greater than $z$. If $m>0$ vertices are exposed the scaled price removed exceeds $amz/2$ and completion costs at most $AC_p m\log^2(en/m)$ on the same good event. Hence the expected exposed fraction is bounded by $e\exp(-c_p\sqrt z)+O(n^{-p})$ for $z\le n$. Integrate with $p$ chosen for the desired moment.

On bounded price intervals $H_e(x)-cx=o(1)$ uniformly. The previous tail bound and linear domination give $o(n)$ expected absolute total discrepancy on **either** matching. Comparing their transformed costs in both directions shows
$$
 0\le\mathbb E(Y_h-Y_0)=o(1).
$$
Now mark the graph by both matchings on the uniform price axis. As in the tree argument of #3803, fixed-depth, bounded-price explorations at a uniform root are tight with their two binary marks. Every subsequential limit has underlying PWIT law. Reversal of distinguished edges passes to this limit by bounded second moments of the short degree. It holds by uniform rooting even when the quantiles vary by label. The matched-price tails ensure a matched root for both marks and convergence of their mean prices. Reversal along finite-price edges then gives perfect matchings throughout the tree. Each marginal attains the same optimal root mean, since #3803 identifies the limit of $Y_0$. By invariant PWIT uniqueness and measurability of the canonical matching from the prices, both marks coincide almost surely. Truncating the price first and then sending the cutoff to infinity gives
$$
 \Pr(\text{different partners at a uniform vertex})=o(1).
$$

## 2. The extra estimate required for fluctuations

Freeze all variables except $x_e$. For $n\ge4$ the scaled optimum is the minimum of the best cost without $e$ and a constant plus $H_e(x_e)$. Let $B_e$ be the difference of these two constant terms (without minus with), clipped to $[0,H_e(n)]$. Its variable part, anchored at $x=n$, is $-(B_e-H_e(x))_+$. Let $V_e$ be the uniform price threshold for selection, so $e$ is chosen below $V_e$ and omitted above, up to a null set. Such an interval exists even on a plateau since the secondary criterion increases strictly with $x$ in the class containing $e$. The uniform optimizer has analogous threshold $T_e$ and variable part $-(T_e-x)_+$.

For an edge chosen uniformly independently of everything, integration conditional on its environment yields
$$
 \mathbb E V_e^{r+1}=\frac{n(r+1)}{n-1}\mathbb E Y_h^r,\qquad
 \mathbb E|V_e-T_e|=\frac{2n}{n-1}\Pr(\text{different partners}).
$$
Indeed the integral of $x^r$ over a selected interval is $V_e^{r+1}/(r+1)$, and each differing vertex is incident to two edges of the symmetric difference. Thus all fixed positive integer moments of both thresholds are bounded, and their difference vanishes in probability.

Write
$$
 I_e=\int_0^n\!\left[(B_e-H_e(x))_+-c(T_e-x)_+\right]^2dx .
$$
For $0<V_e<n$, $B_e$ lies between the one-sided limits of $H_e$ at $V_e$. At zero it is zero and at $n$ it equals $H_e(n)$ by the endpoint convention. Consequently $B_e\le A V_e$, and on bounded $V_e$, $|B_e-cV_e|=o(1)$ uniformly, including jumps. On bounded $V_e,T_e$ the integrand thus tends uniformly to zero in probability, vanishing beyond their maximum. In general $I_e\le C(V_e^3+T_e^3)$, so uniform integrability gives $\mathbb E I_e=o(1)$ under the random-edge average. The independent-coordinate variance bound now gives
$$
 \operatorname{Var}(F_h-cF_0)\le\sum_e\frac{\mathbb E I_e}{n}=o(n).
$$
This uses conditional variance bounded by the second moment about the anchor. Convergence of average cost alone would not justify this step.

## 3. Bias at the fluctuation scale

For the additional expansion, evaluate $\sum_{e\in P}(H_e(x_e)-cx_e)/\sqrt n$ on each of the two optimizers $P$. Its expectation tends to $d\mathbb E Y_\star^{3/2}/2$ by the joint marked limit and moment bounds. Indeed on $x\le\delta n$ the expansion error before division by $\sqrt n$ is at most $\epsilon x^{3/2}/\sqrt n$ per edge for small $\delta$, and higher moments dispose of $x>\delta n$. The difference $(F_h-cF_0)/\sqrt n$ lies between these two evaluations. Sandwiching expectations and using section 2 proves the $L^2$ assertion. Equivalently $\mathbb E Y_\star^{3/2}=\int_0^\infty x^{3/2}\Pr(X+X'>x)\,dx$ for independent standard logistics by the cavity selection rule. This gives a relative bias between coupled models, leaving the uniform model's finite-size bias separate.

Run `python -B check.py` to test the threshold, anchor and symmetric-difference identities on all perfect matchings of a small heterogeneous example, including a plateau and a jump. No scalar CLT for a changing slope at the origin is asserted.

Research, derivation, drafting and checks were carried out with OpenAI Codex. See the [research record](log.md), [check program](check.py) and [recorded output](check_output.txt).
