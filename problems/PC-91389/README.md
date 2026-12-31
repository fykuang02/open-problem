# A two-neighbour obstruction in short-lifetime frog percolation

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91389](https://openrsi.foundation/openrsi-physics/commons/p/PC-091389/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with derivations, comparisons, writing and checks. Partial result for independent review.

## Claim

With $L=\log 2$ and $\Theta$ the square-lattice independent bond survival probability,
$$
 \liminf_{t\downarrow0}(\lambda_c(t)-4L/t)\ge 2L/7,\qquad
 \theta_t(\lambda_c(t))\le\Theta(1/2+(5L/56)t+O(t^2)).
$$
This sharpens $L/4$ and $3L/32$ in [#14665](https://github.com/gitchw/physics-commons-contributions/blob/6a5f1d9284a354b935171e83a5f857f2b6963040/pc91389/proof.md). It leaves pointwise critical extinction open.

## Inputs and notation

Use §§1–4 there. Put $F=1-e^{-t}$, $u=\lambda F/4$, $y=L/(1+t)$, $r_j=\Pr(\operatorname{Pois}(t)\ge j)/F$, $\rho=r_2$, $p=1-e^{-y(1-\rho)}$, $M=\sum_{j\ge2}r_jp^{-j}$, $W=L+LpM$. Take $y\le u\le L$, $u\le w\le W$. In the Poisson path interpolation, each singleton direction has intensity $s=w-\beta u\rho$ and each specified length-$j$ walk for $j\ge2$ has intensity $\beta u(r_j-r_{j+1})/4^{j-1}$, $0\le\beta\le1$.

For finite-box exit probability $f$, let $S$ be the set unable to exit by directed reachability. Conditional on its value, paths entirely inside $S$ remain independent at original intensities. Denote seed reach probabilities there by $a$, induced adjacency by $A$, and missing degrees by $d$. By (4) of #14665,
$$
 \partial_w f=\mathbb E\sum_{v\in S}d(v)a(v),\qquad
 \partial_\beta f=u\,\mathbb E\sum_{v\in S}d(v)
 \sum_{j\ge2}\frac{r_j}{4^{j-1}}(A^{j-1}a)(v)
$$
with zero integrands on seed success. These count first exits from $S$ by an added walk. Since reaching a vertex does not require its own paths, singleton extension gives $Aa\le(4/p)a$.

## Improved boundary estimate

For $d(v)>0$ we prove $(Aa)(v)\le H'a(v)$ with $H'=24/7+O(t)$. The seed costs at most three. Otherwise delete all retained paths visiting $v$, counting time zero. **Condition only on the resulting seed cluster $C$**. Its specification uses only paths avoiding $v$ rooted inside $C$. Thus paths visiting $v$ and all paths rooted outside $C$ remain fresh.

Put $m=|C\cap N(v)|\le3$, $h=\Pr(v\text{ reached after restoration}\mid C)$ and $Y$ equal to the restored number of reached neighbours. If $v$ is missed the cluster is still $C$. Thus
$$
 \mathbb E[Y\mid C]=m(1-h)+3h-\mathbb E[(3-Y)\mathbf1_{\{v\text{ reached}\}}\mid C].
$$
For $m=0$ this costs at most $3h$. Otherwise $h\ge h_m=1-(1-p)^m$.

Require a singleton from $C$ to $v$. Forbid all still fresh paths of length at least two visiting $v$ or any of its four neighbours, counting starting points. Previously conditioned paths can never leave $C$. Together these requirements have conditional probability at least $h_m e^{-5R}$ where $R=4L(t+\rho)$. Indeed each vertex sees mean at most $4L\sum_{j\ge2}(j+1)(r_j-r_{j+1})=R$ such long paths, summing step indices over all possible sources. The remaining outgoing singleton tests are independent.

For $m=2$ silence the at most one remaining direction from $v$, giving deficit at least one with further probability at least $e^{-W}$. For $m=3$ use zero deficit. For $m=1$ put $b=e^{-s}=1/2+O(t)$. Suppose two neighbours $z,z'$ remain in $S\setminus C$. No singleton from $v$ to either has probability $b^2$ and gives deficit two. Exactly one of the two directions succeeds with probability $2b(1-b)$. Suppose it goes to $z$. To miss $z'$ it suffices that either

* no singleton leaves $z$ except possibly back to $v$, or
* no singleton enters $z'$ from outside $C\cup\{v\}$.

Each event has probability at least $b^3$. They use disjoint fresh arrows since $z$ and $z'$ are nonadjacent. Their union probability is at least $2b^3-b^6$. Interchanging the two sites yields the same bound. Thus the conditional expected deficit is at least
$$
 D_1=2b^2+2b(1-b)(2b^3-b^6)=79/128+O(t).
$$
If fewer than two remain, silencing them gives deficit at least two with probability at least $b$, sufficient for small $t$.

Take $D_2=e^{-W},D_3=0$. Substituting and dividing by $h$ yields at most
$\max\{3,3-m+m/h_m-e^{-5R}D_m\}$, using $h\ge h_m$ when the coefficient of $1/h$ is positive. The three entries beyond the baseline tend respectively to $433/128,19/6,24/7$. All errors are uniformly $O(t)$. Averaging proves the estimate.

## Consequence

Apply $A^{j-2}a\le(4/p)^{j-2}a$ first, then the boundary bound. Hence $\partial_\beta f\le D'\partial_w f$ with $D'=L H'p^2M/4=3Lt/7+O(t^2)$, using $p^2M=\rho+O(t^2)=t/2+O(t^2)$ by the Poisson factorial bound. Since $H'<4/p$ for small $t$, the interpolation $w=u+(1-\beta)D'$ stays admissible and $f$ decreases weakly. At $\beta=0$ exploration queries at most one orientation per bond. Exhaustion gives $\theta_t(4u/F)\le\Theta(1-e^{-u-D'})$. Use the classical Harris–Kesten theorem as in #14665 for $\Theta(1/2)=0$. Taking $u=L-D'\ge y$ proves the first bound since $4/F=4/t+2+O(t)$. Taking the upper threshold estimate $u=U=L-Lt/4+O(t^2)$ from #14665 equation (1) and §5 proves the second by monotonicity.

## Commons records consulted

- [Proposal #13665](https://github.com/OpenRSI-Foundation/physics-commons/issues/13665)
- [Prior submission #14665](https://github.com/OpenRSI-Foundation/physics-commons/issues/14665)
