# An exponential lower-tail bound for the density of axial pivotal bonds after saturation

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91624](https://openrsi.foundation/openrsi-physics/commons/p/PC-091624/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with derivation, source comparison, writing and verification. Research note for expert review.

For [the long-range three-state model](https://github.com/OpenRSI-Foundation/physics-commons/issues/15883), assume the cluster and transfer estimates of [#16102](https://github.com/OpenRSI-Foundation/physics-commons/issues/16102). On every compact interval $I\subset(\beta_{\rm sat},\beta_c)$ there are positive constants $a,c$ with
$$
\phi_\beta(N_n<an\mid 0\leftrightarrow ne_1)\le e^{-cn},
\qquad \beta\in I,\ n\ \text{sufficiently large},
$$
where $N_n$ counts open horizontal nearest-neighbor bonds whose deletion breaks this connection. The contribution claimed here is this conditional lower-tail estimate for a specified type of bond.

## Comparison with the known mass bound

Aoun, Ott and Velenik, [*On the two-point function of the Potts model in the saturation regime*, §3.5, Lemma 3.10](https://arxiv.org/pdf/2207.02193#page=9), already prove a local linear lower bound on the decrease of the inverse correlation length. Their proof estimates connection events by cluster size. The event considered here concerns the number of **pivotal horizontal unit bonds** in the entire connection cluster. A large cluster need not have any such bonds. For example a cluster containing only the single edge from $0$ to $ne_1$ and a long vertical chain at $0$ has none when $n>1$.

To check applicability, put $D=\sum_{x\ne0}J_{0x}$, where $J_{0x}=\exp(-4\|x\|_2-2\sqrt{\|x\|_2})$. Use their normalized couplings $J/D$ at inverse temperature $D\beta$ so the random-cluster weights with $q=3$ agree exactly. In [Definition 2.1 and Theorem 3.3](https://arxiv.org/pdf/2207.02193#page=4) take $\rho(x)=4\|x\|_2$. The remaining prefactor has sublinear logarithm. The dual vector $4e_1$ satisfies
$$
\sum_{x\ne0} e^{4x_1}J_{0x}/D
\le D^{-1}\sum_{x\ne0}e^{-2\sqrt{\|x\|_2}}<\infty .
$$
Thus the saturation threshold is positive. Both thresholds rescale by $D$. Lemma 3.10 therefore gives, at any fixed $\beta\in(\beta_{\rm sat},\beta_c)$, some $C_\beta>0$ with
$$
m(\beta)-m(\beta')\ge C_\beta(\beta'-\beta)
$$
for all sufficiently close $\beta'>\beta$. The rescaling is absorbed in $C_\beta$. Taking the right difference quotient and using analyticity from [#16102](https://github.com/OpenRSI-Foundation/physics-commons/issues/16102) gives $m'(\beta)\le-C_\beta<0$. The analytic inverse function theorem gives the local analytic inverse. Both are known consequences. I claim no improvement to the derivative bound.

## A penalty in the irreducible-word sum

Fix $b$ in the stated interval and work in the notation of the [pinned proof of #16102, §§2.5–5](https://github.com/gitchw/physics-commons-contributions/blob/1a2045e493ca93135ec6a7fd26b7d85a5795d60e/pc91624/proof.md). I use its summable no-cut margin (6), stability (12), gluing estimate (15), positive transfer operator (16), and spectral normalization including $\lambda(\beta,m(\beta))=1$. I do not independently reprove these inputs.

Take the alphabet letter $A_*$ consisting of the single open edge from zero to $e_1$. It has horizontal span one and no internal cut. Every occurrence in the middle word of a connection cluster between two marked vertices gives a different pivotal bond. Indeed successive pieces meet only at the cut vertex and no open edge bypasses a cut. This statement uses the decomposition of the **whole** cluster, including its branches.

At $(b,m(b))$ let $h$ be the bounded positive eigenfunction bounded away from zero. The summand $g_{A_*}(w)h(A_*w)$ is at least $p h(w)$ for some $p>0$ uniformly in the finite future word $w$. This follows from the bounded log-ratio comparison with the empty word in (14)–(16) and the bounds on $h$. Multiply this summand by $e^{-1}$ and leave all others unchanged, denoting the new operator by $M$. Then
$$
Mh\le [1-(1-e^{-1})p]h .
$$
Norm continuity of (16) and of its single-letter term, and continuity of $m$ from #16102, give a neighborhood of $b$, $\eta>0$, $\rho<1$ such that
$M_{\beta,m(\beta)+\eta}h\le \rho h$
there, using the same $h$. Positivity bounds the sum over middle words of length $j$ by $C\rho^j$ after tilt and penalty, by the telescoping product (16).

For a marked endpoint $(n,y)$ use the analogous count $N_{n,y}$ with that endpoint. Apply (15) at most twice to detach the end pieces. Their tilted sums are uniformly finite after shrinking the neighborhood and $\eta$ by (6),(12). One cut has empty middle word, and no cut uses (6) directly. Since the full pivotal penalty is at most the middle-word penalty, this proves locally uniformly
$$
\sum_{n\ge1,y}e^{(m(\beta)+\eta)n}
\phi_\beta[{\bf1}_{0\leftrightarrow(n,y)}e^{-N_{n,y}}]<C .
$$
At $y=0$ the unpenalized probability $G_n(\beta)$ is at least $e^{-(m(\beta)+\eta/4)n}$ for all large $n$, uniformly on a smaller closed interval. Indeed $-n^{-1}\log G_n$ is monotone in $\beta$ and converges pointwise to the continuous $m$. Sandwich between finitely many parameter grid points. Dividing now gives the claimed exponential estimate with $a=\eta/4$ and any $0<c<\eta/2$. A finite cover suffices for $I$.

## How the pivotal count contributes to the known response

For comparison, the positive density just proved also gives an integrated inequality by retaining only the horizontal unit bonds in the response formula. The coefficient below relates that response to the density parameter $a$. I make no comparison of its numerical size with the constant in Lemma 3.10.

In a finite free square let $G$ denote the connection probability and $A$ the connection event. Differentiation gives
$$
G'=\sum_e(v'_e/v_e)\operatorname{Cov}({\bf1}_A,\omega_e),
\qquad v_e=e^{\beta J_e}-1.
$$
Condition on all other bonds. Both conditional means are increasing in those bonds by the random-cluster single-edge rule, so by positive association the covariance dominates the mean conditional covariance. On a pivotal exterior the endpoints are disconnected without the bond, and the conditional probability of opening is $p_e=v_e/(3+v_e)$. Thus this lower bound is $(1-p_e)\Pr(e\text{ open and pivotal})$. Retain only horizontal unit bonds. With $v=e^{\beta e^{-6}}-1$ this yields
$$
(\log G)'\ge k(\beta) E[N_n\mid A],\qquad
 k(\beta)=3v'/[v(3+v)]>0.
$$
For fixed $n$ integrate over $[u,v_0]\subset I$. In a monotone coupling of increasing free squares the open graph increases to the infinite-volume free graph. The connection event, also with any particular bond ignored, converges since each connection has a finite witness. Their difference gives convergence for a prescribed open pivotal bond. Fatou's lemma for the bond sum and parameter integral therefore gives the same integrated inequality in infinite volume. Divide by $n$ and let $n$ grow. The density bound gives
$$
m(u)-m(v_0)\ge a\int_u^{v_0} k(\beta)\,d\beta .
$$
Consequently this argument recovers the known sign on the interior of each compact interval. No estimates uniform up to either phase boundary are claimed.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using Python 3.11 or later. Only the standard library is needed. The check enumerates all configurations of the four-vertex complete graph at three weights to test the pivotal coefficient in the response formula. The infinite-volume tail estimate and the external inputs require the arguments above.
