# Sharp finite-depth error for critical diamond persistence

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91627](https://openrsi.foundation/openrsi-physics/commons/p/PC-091627/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with the literature comparison, derivation, drafting and checks. Partial result for independent review.

Take $p=(\sqrt5-1)/2$, $b=1-p=p^2$, $\zeta=4p^2$, and let $q_k(T)$ denote uninterrupted conduction over observation time $T$ with redraw rate $\zeta^{-k}$ per leaf, as in [#15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868). Use the demand monotonicity and existence of $q=\lim q_k$ in [#16066, Sections 1–2](https://github.com/gitchw/physics-commons-contributions/blob/d5ea9c2c3562ea50cbad5199db2ab2ba51c05b67/pc91627/proof.md). My result is
$$
 q(T)-q_k(T)\asymp_T \zeta^{-k}\qquad (0<T<\infty).
$$
More quantitatively, writing $d=\log_4\zeta$, for $T\ge1$ and $\zeta^k\ge T$ there are absolute positive constants such that
$$
 c e^{-CT}T^2\zeta^{-k}
 \le \log(q(T)/q_k(T))\le C T^{4-2d}\zeta^{-k}.
$$
The prior upper estimate $C T^{5/2}(2/\zeta^2)^k$ can still help at relatively small depths. The result here concerns approximation at finite depth. It leaves the long-time persistence rate open.

### Conditional demand

Interpolate between depths $k$ and $k+1$ by replacing each level-$k$ leaf independently with probability $\theta$ by a one-step diamond with edge rates divided by $\zeta$. Put $h=T\zeta^{-k}\le1$. Let $Z$ be the probability of success throughout the interval and $Q$ the conditional law given success. All paths have finitely many jumps at finite depth. For a fixed leaf position, the other histories either make success impossible or impose an open demand on a set of times, possibly empty. Use $D_i$ for a feasible nonempty demand. The finite-list comparisons in #16066 also hold on these demands by using dense lists in their finitely many constant pieces, including endpoints.

The replacement gain on any feasible demand is nonnegative and at most $C h^2$ by the two-endpoint estimate in #16066. Either option meets it with probability at least $pe^{-bh}$. Thus differentiating the finite product of mixtures gives
$$
 0\le\partial_\theta\log Z\le C h^2\sum_i Q(D_i).
$$
Also $Z\ge pe^{-bT}$. At success every demanded position is pivotal at some time. We will bound the number of such positions **without** counting the jumps of all microscopic bonds.

### Pivotal paths over one time unit

For a rooted subtree use its own time unit, so its level-$j$ descendants evolve at speed $\zeta^{-j}$ in these units. Every subtree has stationary conduction probability $p$ and stationary mean exit count $pb$ per own unit. Indeed the base processes have this property, and in the gate each child contributes its scaled exit intensity times the probability $p(1-p^2)=p^2$ that its siblings permit pivotality. This argument works also for any fixed pattern of replacements, since different children are independent.

For an interval of length $u\le1$ let $Y_m$ count paths down $m$ levels that satisfy the following relaxed condition at each ancestor. At some time the chosen child must have its series partner open and the other branch blocked. The times may differ between ancestors. Set $Y_0=1$. Then $Y_m=\sum_{i=1}^4 B_i Y_{m-1,i}$ with the four subtree counts independent on intervals of length $u/\zeta$. The indicator $B_i$ of the local sibling test is independent of its own count and
$$
 \Pr(B_i)\le p^2+6pb\,u/\zeta
$$
by charging any change since time zero to a sibling jump. The indicators need not be mutually independent.

Uniformly in $m,u$ and the replacement pattern,
$$
 \mathbb E\exp(t_0 Y_m/\zeta^m)\le C_0
$$
for some absolute $t_0>0$. Here are details to handle the singleton terms at the critical normalization. Let $F_m(u,t)$ majorize the expectation of $\exp(tY_m/\zeta^m)-1$ by taking the supremum over replacement patterns. With $f=F_{m-1}(u/\zeta,t/\zeta)$, expanding the product and dropping the indicators in terms of order two or higher gives
$$
 F_m(u,t)\le\zeta(1+C u) f+6f^2+4f^3+f^4.
$$
Choose $A(u)=2e^{K u}$ with $K(1-1/\zeta)\ge C$. Inductively $F_m(u,t)\le A(u)(t+M t^2)$ for $t\in[0,t_0]$. Indeed choose $M\ge1$, $t_0\le1/M$ small enough so $2A(1)t_0\le1$. The first term is at most $A(u)(t+Mt^2/\zeta)$ and the rest at most $44A(1)^2t^2$. Choose $2M(1-1/\zeta)\ge44A(1)^2$ before fixing $t_0$. The base follows from $e^t-1\le 2t$ here.

### Conditioning and summing

Take $l=\lfloor\log_4 T\rfloor\le k$ for $T\ge1$. At depth $l$ the $4^l$ disjoint subtrees are independent before conditioning. Partition the time interval into at most $2T/\zeta^l$ windows of length at most one in their own units. On each window use the exponential moment for the sum of their normalized counts. Restricting the expectation to success and applying Jensen gives
$$
 E_Q \sum_i Y_{k-l,i}
 \le \zeta^{k-l}t_0^{-1}(4^l\log C_0+\log(1/Z))
 \le C\zeta^{k-l}T .
$$
No independence across windows or under $Q$ is needed. Every pivotal position is counted in at least one such window, even after ignoring all ancestor tests above the cut. Thus $\sum Q(D_i)\le C\zeta^k T^{2-2d}$. Multiplying by $h^2$, integrating over $\theta$ and summing geometrically over depths proves the upper bound. For $T<1$ use one window with $l=0$.

### A matching lower bound in depth

At one replaced position the probability gain for the **whole interval** is at least $c h^2$. For the stationary open set of the single diamond, killed on closing, survival is $p\mathbb E e^{-hX}$ by self-adjoint spectral decomposition with starting vector the open indicator. The spectral mean is $b$ by the exit intensity. Its variance is strictly positive since the killed generator on the constant vector has nonconstant exit rates on the open states. In fact the rate is zero for two complete branches and $2b/\zeta$ for just one. The spectrum lies in $[0,4/\zeta]$ by compression. Strong convexity of the exponential on this compact range gives the claim for $0<h\le1$.

Force whole-interval demand on any selected position by requiring at each depth $j=1,\ldots,k$ its series partner to be open throughout and at least one child of the other branch to be closed throughout. These requirements involve disjoint subtrees. For time $u=T/\zeta^j$ their combined probability at this depth is at least
$$
 p e^{-bu}\left(2b e^{-pu}-b^2e^{-2pu}\right)\ge p^2 e^{-u}.
$$
Indeed killed spectral Jensen gives $pe^{-bu}$ and $be^{-pu}$ for either state, also after averaging replacement patterns. Use $2b-b^2=p$ and independence. Multiplying gives at least $(p^2)^k e^{-T/(\zeta-1)}$. In the derivative of $Z$, summing over $4^k$ choices therefore gives a lower bound $cT^2\zeta^{-k}e^{-T/(\zeta-1)}$. Integrating to the next level alone suffices since all later gains are nonnegative and $Z\le1$. This proves both statements.

## Running the archived check

From this directory run `python -B -X utf8 check.py` with Python 3. Compare standard output with [check_output.txt](check_output.txt).

## Scope relative to other work

The long-time rate bound in [#16123](https://github.com/OpenRSI-Foundation/physics-commons/issues/16123) addresses decay as the observation time grows. Here the main result is a matching finite-depth error for each fixed positive time.
