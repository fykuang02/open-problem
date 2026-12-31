# Absence of Nishimori order through p = 0.8618 by a degree-four plaquette certificate

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-15452](https://openrsi.foundation/openrsi-physics/commons/p/PC-015452/). Related submissions include [#11073](https://github.com/OpenRSI-Foundation/physics-commons/issues/11073), [#8897](https://github.com/OpenRSI-Foundation/physics-commons/issues/8897).

**Theorem.** For $1/2\le p\le4309/5000$ on the square-lattice Nishimori line the disorder-averaged plus-box magnetization at a site is at most $Ce^{-c r}$, with $r$ its distance to the fixed spins. In particular $p_N\ge0.8618$. This addresses the strict absence milestone in the updated problem. I do not determine the exact threshold.

I use the comparison and prior-averaged estimator of [Qingyun Qian, #11073](https://github.com/QingyunQian/OpenProblemHunter/blob/7a50c1f86a0b9f4af89904c0f7361840ff569394/problems/statistical/PC-015452-nishimori-star-bound/proof.md), which reaches $p=0.861$. I change the positivity certificate by introducing a fourth prior index before checking signs. A newly computed estimator then works at $\eta=2p-1=1809/2500$. The free-boundary consequence below is related to [my earlier estimate for PC-15451](https://github.com/OpenRSI-Foundation/physics-commons/issues/8897). For the information-percolation framework see [Abbe and Boix](https://arxiv.org/abs/1806.03227).

## Comparing four bond observations

Use four-bit masks, with set bits denoting minus signs, and let $\mathcal X$ consist of the eight even masks. Take any joint law of $X\in\mathcal X$ and a real square-integrable target $T$. In the noisy experiment observe $Y=X\oplus Z$ where each noise bit independently represents a sign of mean $\eta$. In the reveal experiment retain a random subset $U$ of coordinates, independently with probability $1/2$ each, and observe $(U,X\cap U)$. All experimental randomness is fresh. I show
$$
 \mathbb E[\mathbb E(T\mid Y)^2]\le
 \mathbb E[\mathbb E(T\mid U,X\cap U)^2]. \tag{1}
$$
Write $\chi_s(x)=(-1)^{|x\cap s|}$ and $\pi$ for the law of $X$. For nonempty $s$ transfer the Walsh character $\chi_s(Y)$ to
$$
 g_s(u,x)=\sum_{y\in\mathcal X}\pi(y)\chi_s(y) A_s(u,x\oplus y).
$$
The array depends on its last argument only through its intersection with $u$. It satisfies
$$
 16^{-1}\sum_u A_s(u,x)=\eta^{|s|}\chi_s(x),
$$
so the conditional means of the transferred estimators given $X$ agree with the originals. Constants transfer identically.

Define $15$ by $15$ matrices with entries
$$
 M_{st}(x,y,z)=\eta^{|s\oplus t|}\chi_{s\oplus t}(x)
 -\frac{\chi_s(y)\chi_t(z)}{16}\sum_u A_s(u,x\oplus y) A_t(u,x\oplus z).
$$
The unconditional noisy minus transferred second-moment matrix is the expectation of $M$ for three independent prior samples. The first term integrates the noise and the second expands the two prior averages. Add a fourth independent sample. For every unordered quartet $w$, including repetitions, put
$$
 H(w)=\sum_{\sigma\in S_4} M(w_{\sigma(1)}, w_{\sigma(2)}, w_{\sigma(3)}).
$$
Then $\mathbb E H/24$ equals the same matrix difference. The fourth index allows a deficit on one triple to be compensated by the other three triples in that quartet. This criterion suffices for *every* prior, even with zeros. It is a degree elevation of the polynomial on the probability simplex.

All $H(w)$ are strictly positive definite by the integer verification below. Consequently every function of $Y$ transfers linearly with no larger second moment and unchanged mixed moment against $T$ by conditional independence. The constant part makes no difference by mean matching. Taking the supremum over estimators $f$ of $\mathbb E(2Tf-f^2)$ proves (1).

## Reconstructing and verifying the new coefficients

For masks $u$ of size at most two, sort the distinct tuples
$$
 (|s|,|u|,|s\cap u|,|x\cap s\cap u|,|x\cap(u\setminus s)|)
$$
lexicographically for nonempty $s$ and even $x$. In this ordering use the 45 integers in the list A of [check.py](check.py) divided by $10^8$. For fixed $s,x$ fill the remaining five masks with the common value making the displayed mean exact. Each such mask reveals $x$ by even parity. The ordering follows Qian. The numerical search for the new coefficients used a squared negative-eigenvalue penalty with a positive margin and a quasi-Newton optimizer. No convergence property of that search is needed.

The program scales the array by $b=5\cdot10^8\cdot2500^4$ and the matrices by $16b^2$. It checks the means and observability, sums all 24 orderings including multiplicity, and checks symmetry. For all $\binom{11}4=330$ quartets it verifies the 15 leading principal minors by fraction-free elimination. At pivot $k$, replace each trailing entry by $(M_{kk}M_{ij}-M_{ik}M_{kj})$ divided by the preceding pivot, starting with divisor one. These pivots are the leading determinants by the bordered-minor identity. All 4,950 are positive.

Strictness also yields (1) for some reveal probability $r_*<1/2$. Keep the short-mask array fixed and re-solve for the common long-mask value using the product mask law with the new probability. The denominator is the total long-mask probability, positive near $1/2$. Use that same mask law instead of the uniform average in $M$. All finitely many strict inequalities persist by continuity.

## Thermodynamic bounds

Fix known boundary spins to plus and give all interior latent spins $S_i$ independent uniform signs. Observe $Y_{ij}=S_i S_j\xi_{ij}$ on bonds with independent $\Pr(\xi_{ij}=+1)=p$. The posterior at $K=\frac12\log(p/(1-p))$ is the Ising Gibbs law with signed interactions $K Y_{ij}$. For a site $i$, the plus-boundary expectation $m_i$ transforms under the gauge change as $m_i(Y)=S_i m_i(\xi)$. Thus
$$
 \mathbb E_\xi m_i(\xi)=\mathbb E[S_i m_i(Y)]=\mathbb E[m_i(Y)^2].
$$
This last quantity is nondecreasing in $p$ by independently adding noise to simulate any lower reliability, so take $p=4309/5000$.

Complete the edge set to a union of edge-disjoint black squares of a checkerboard colouring by adding observations outside the box and fixing new exterior spins. This only increases the posterior second moment. Conditional on the data from all other blocks, the four edge products in a square still have even parity and the channel randomness is independent of them and the target. Apply (1) at $r_*$ to replace one square at a time. The final posterior mean squared equals the indicator of connection to a known spin by revealed edges, by sign symmetry of unpinned components. This costs at most a full-plane one-arm probability to distance $r$. It is exponentially small by [the square-lattice threshold](https://arxiv.org/abs/math/0410359) and [subcritical sharpness](https://arxiv.org/abs/1502.03050). The mean per site is $O(1/L)$ on boxes of side $L$ by summing boundary layers.

For any other thermal parameter $K'$ the gauge identity gives
$\mathbb E_\xi m_{i,K'}(\xi)=\mathbb E[m_{i,K}(Y)m_{i,K'}(Y)]$.
Cauchy–Schwarz therefore gives the asserted absolute bound on the **signed average**, with exponent halved. In free boxes, use independent new spins for the plaquette completion and take $T=S_i S_j$. The revealed criterion is then connection between the two sites. The same argument bounds the averaged two-point function in absolute value by $C'e^{-c'|i-j|}$ for arbitrary $K'$, including the finite-volume zero-temperature limit. Summing gives $O(1/|\Lambda|)$ for the disorder-averaged Gibbs second moment of magnetization per site.

## Reproduction

Run **python -B -X utf8 check.py** from this directory with the Python 3 standard library. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
