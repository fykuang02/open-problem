# One particle above the Fermi diamond hole and a small-fugacity crossover

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91468](https://openrsi.foundation/openrsi-physics/commons/p/PC-091468/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Related research note outside the original constant-term question.

[The proposal, Section 8](https://github.com/DelicateNorman/empty-diamond-fermi-sea/blob/63b2a0c0e868cece53b5f5cf7bd2438eaa2bf0c9/proof.md) gives a parity product for the hole probability. See [#14289](https://github.com/OpenRSI-Foundation/physics-commons/issues/14289), [Titov #15512](https://github.com/OpenRSI-Foundation/physics-commons/issues/15512) and [Zhang and Cui #15646](https://github.com/OpenRSI-Foundation/physics-commons/issues/15646). The last manuscript already proposes the constant. Here I study the first occupation sector without assuming that constant.

Let $X_n$ count the particles in the diamond, $P_n=\Pr(X_n=0)$ and $B=3+\sqrt8$. Let $s_1\ge\ldots\ge s_n$ be the singular values of $C_{jk}=2/[\pi(2j-2k-1)]$, $0\le j\le n$, $0\le k<n$. Put $W=(1+s_1^2)/(1-s_1^2)$ and $H=B^{2n}/\sqrt n$. Then
$$
 \Pr(X_n=1)/P_n=W(1+O(1/n)),\quad W\asymp H,\quad
 \mathbb E[(t/W)^{X_n}]/P_n=1+t+O_T(1/n)
$$
uniformly for $0\le t\le T$. Tilting by $(t/W)^{X_n}$ thus gives a Bernoulli limit of parameter $t/(1+t)$.

### Arc estimates

On Laurent polynomials with frequencies $-n,\ldots,n$, the Gram matrix of the arc $[-\pi/2,\pi/2]$ against full circle measure $d\theta/(2\pi)$ has diagonal blocks $I/2$ on even and odd frequencies. Direct integration and alternating sign changes give cross block $C/2$ up to overall sign and transposition. Its bottom $n$ eigenvalues are $\mu_j=(1-s_j)/2>0$. The eigenvalues of the full squared norm relative to the arc squared norm are the reciprocals. We show
$$
 1/\mu_1\asymp H,\qquad \sum_{j\ge2}1/\mu_j=O(H/n),
 \qquad \sum_{j\ge3}1/\mu_j=O(H/n^2).
$$

Split into $p(x)$ and $\sin\theta\,q(x)$ with $x=\cos\theta$ and degrees at most $n,n-1$. They are orthogonal on both domains. The arc uses $[0,1]$, the full norm adds $[-1,0]$, with weights $(1-x^2)^{-1/2}$ and $(1-x^2)^{1/2}$ respectively, omitting common constants.

For polynomials of degree at most $n$ with Lebesgue norm on $[0,1]$, squared evaluation norm at $x\le0$ equals $\sum_{k=0}^n(2k+1)P_k(1-2x)^2$ by shifted Legendre orthogonality. Write $b(x)=1-2x+\sqrt{(1-2x)^2-1}$. On $[-1,-1/2]$ this sum is $O(b(x)^{2n})$. Indeed
$$
 P_k(z)=\pi^{-1}\int_0^\pi(z+\sqrt{z^2-1}\cos u)^k\,du
$$
by summing the geometric generating series and integrating by tangent half-angle substitution to recover $(1-2zt+t^2)^{-1/2}$. For $2\le z\le3$ the integrand divided by its maximum is at most $e^{-cku^2}$ uniformly for an absolute $c>0$. This gives the inverse square root factor needed before summing geometrically. On $[-1/2,0]$ use $O((n+1)^2 b(-1/2)^{2n})$. For the even arc norm the Lebesgue estimate applies directly. For the odd arc norm apply it to $(1-x)q(x)$ since $(1-x)^2\le\sqrt{1-x^2}$ on $[0,1]$, and divide by $1-x\ge1$ on the added interval.

The trace of the added norm relative to the arc norm integrates the squared evaluation norm against the added weight, by summing in an arc-orthonormal basis. Since $b(x)\le B\exp[-c'(1+x)]$ on $[-1,-1/2]$ for some $c'>0$, the traces are $O(H)$ and $O(H/n)$ respectively. Imposing $p(-1)=0$ improves the first bound by $n^{-2}$, by factoring $1+x$ before the evaluation estimate. Division by this factor only decreases the arc norm, and on the added interval its square gives two extra powers in the Laplace integral. The same improvement holds for $q(-1)=0$. The identity costs only $O(n)$ in full trace.

The trace on a subspace of codimension $j$ is at least the sum after discarding the $j$ largest eigenvalues by the variational principle. Use first the constraint on $p$, then both, proving the two tail estimates. The total trace gives $1/\mu_1=O(H)$. For the matching lower bound use $T_n(1-2x)$, the Chebyshev polynomial bounded by one on the arc and of magnitude at least a constant times $B^n$ on $[-1,-1+1/n]$ at large $n$ by the hyperbolic cosine formula. The added even weight of this interval has order $n^{-1/2}$.

### Returning to the diamond

The original parity factorization gives eigenvalues $(1\pm s_js_k)/2$ for each ordered pair and $2n+1$ additional halves. The generating polynomial divided by $P_n$ is $\prod_\lambda(1+z\lambda/(1-\lambda))$ by principal minor expansion. Minus signs and halves contribute $O(n^2)$ to the sum of odds. The largest plus odds are $W\asymp1/\mu_1$. For $\max(j,k)=l$ each plus odds is at most $1/\mu_l$ since $s_js_k\le s_l$. Omitting the leading pair, the sum of plus odds is at most $3/\mu_2+2n\sum_{l\ge3}1/\mu_l=O(H/n)$ for large $n$. This proves the first assertion by coefficient extraction. At $z=t/W$ the remaining product is between one and $\exp(O(T/n))$, proving the generating estimate and tilted limit.

No rate for the original constant term follows here.
