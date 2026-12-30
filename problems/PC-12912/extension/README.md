# A rate, exponential moments and joint passage times in long-range first-passage percolation

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-12912](https://openrsi.foundation/openrsi-physics/commons/p/PC-012912/) · Research extension for review

## Results and dependencies

In the model of [Chatterjee and Dey](https://arxiv.org/abs/1309.5757), every unordered edge of the complete graph on $\mathbb Z^d$ has an independent exponential time of rate $\|x-y\|_1^{-\alpha}$. Fix $d<\alpha<2d$. Write $T$ for the resulting passage metric and $|x|=\|x\|_\infty$.

[Jacob Damböck, #10445](https://github.com/OpenRSI-Foundation/physics-commons/issues/10445) proposes a one-target limit in total variation. **We assume the intermediate estimates in that [fixed proof](https://github.com/JD-AI-Research-Labs/physics-commons-pc12912/tree/9118e7c936aef7d6913cf4919335152fccd3c58f)**, detailed below. Their validity is a dependency of this extension. Our [earlier note](https://github.com/fykuang02/open-problem/blob/e5fbc9bf9408e2b825cb47ce15e720aa00404038/problems/PC-12912/README.md) treats a different observable, successive deletions. Here we work with the original shortest times.

Use the normalization of #10445. Set $p=d/\alpha$, $\gamma=\log_2(2p)\in(0,1)$, $Z(t)=|\{y:T(0,y)\le t\}|$, $m(t)=\mathbb E Z(t)$, $f=\log m$ and
$$
 K=\int_{\mathbb R^d}(1-e^{-\|u\|_1^{-\alpha}})\,du,\qquad
 h(t)=t^{-\gamma/4},\quad
 \ell(t)=\frac{f(te^{h(t)})-f(te^{-h(t)})}{2h(t)}.
$$
For each pair of endpoints with large displacement $x$ put
$$
 b=m^{-1}(K\|x\|_1^d),\qquad a=pb/\ell(b),\qquad
 V=\frac{T-b}{a}.
$$
Let $\mu$ be the law of $\log E$ with $E$ exponential of mean one.

**Joint rate.** There exist $\epsilon,\kappa>0$ depending on $d,\alpha$ such that for any finite family of sites with all distinct-site distances between $n^{1-\epsilon}$ and $n$ in maximum norm, and any nonempty set $\mathcal P$ of distinct unordered pairs of these sites,
$$
 d_{\rm TV}\big(\mathcal L((V_{ij})_{\mathcal P}),\mu^{\otimes |\mathcal P|}\big)
 \le C|\mathcal P|(\log n)^{-\kappa}. \tag{A}
$$
Each pair uses its own $a,b$. In particular the pairs may share endpoints, and their number may grow as $o((\log n)^\kappa)$. The same bound applies to the whole interpoint distance matrix after retaining just its strict upper triangle.

**Tails and moments.** Uniformly in the displacement for sufficiently large $|x|$, for every $0<\sigma<1$, $M>0$ and $z\ge0$,
$$
 \Pr(V\le-z)\le C_\sigma e^{-\sigma z},\qquad
 \Pr(V>z)\le C_M e^{-Mz}. \tag{B}
$$
The large-distance threshold can depend on $\sigma,M$. Thus on every compact subset of $\Re w>-1$ there is $\kappa'>0$ such that
$$
 \mathbb E e^{wV}=\Gamma(1+w)+O((\log |x|)^{-\kappa'}).
 \tag{C}
$$
For real $w\le-1$ the expectations diverge to infinity as $|x|\to\infty$. Every fixed mixed polynomial moment in (A) for a fixed number of pairs has error $O((\log n)^{-\kappa/2})$. In particular, writing $\gamma_E$ for Euler's constant and $r=(\log |x|)^{-\kappa/2}$,
$$
 \mathbb ET=b-\gamma_E a+O(ar),\qquad
 \operatorname{Var}T=a^2(\pi^2/6+O(r)),\qquad
 \operatorname{skew}(T)=-12\sqrt6\,\zeta(3)/\pi^3+O(r).
$$
These statements apply to $x=nv$ of the question. None of the estimates are uniform at the endpoints of the $\alpha$ interval.

## 1. Quantifying volume concentration

We recall the inputs from [Part II, (7)–(8)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12912/blob/9118e7c936aef7d6913cf4919335152fccd3c58f/volume.md) and [Part III, (10)–(14)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12912/blob/9118e7c936aef7d6913cf4919335152fccd3c58f/bridge.md). There is a concave increasing profile $g$ with $g(2t)=2p g(t)$, $g(t)\asymp t^\gamma$ and $f(t)\sim g(t)$. For every small fixed $u>0$,
$\Pr(Z(t)<\exp((1-u)g(t)))\le C_u e^{-c_u t}$.
For independent volume paths $X,Y$ write
$$
 J_t=\int_0^t X(s)Y(t-s)\,ds,\qquad I(t)=\mathbb E J_t,\quad
 F_t(X)=K\mathbb E_Y J_t^p.
$$
A superscript $0$ restricts this integral to $D_t=[\delta t,(1-\delta)t]$ for sufficiently small fixed $\delta>0$. With $G=g(t)$, for either version,
$$
 \mathbb E|X(t)-F_t(X)|\le m(t)e^{-cG},\qquad
 1-I^0(t)/I(t)\le C e^{-cG}.
$$
For $|d\log|x|-G|\le c_* G$ one has
$$
 \Pr(T(0,x)>t)=\mathbb E\exp(-\|x\|_1^{-\alpha} J_t)+O(e^{-cG}). \tag{1}
$$
Here and below the positive constants in exponential savings can decrease.

We keep the remainder in the contraction from [Part IV, §1](https://github.com/JD-AI-Research-Labs/physics-commons-pc12912/blob/9118e7c936aef7d6913cf4919335152fccd3c58f/concentration.md). For every fixed $q\ge1$,
$$
 D_q(t)=q^{-1}\log\mathbb E(m(t)/Z(t))^q
 \le p\sup_{s\in D_t}D_q(s)+C_q e^{-c_qG}. \tag{2}
$$
Indeed split at $X(t)\ge m(t)e^{-uG}$ with $u<c/(4q)$. The contribution below this threshold to the inverse moment is at most $m(t)^q C_u e^{-c_u t}$ by the lower-tail input with $u/2$. Above the threshold the exceptional event $|X(t)-F_t^0(X)|>m(t)e^{-cG/2}$ costs at most $e^{quG-cG/2}$. Elsewhere $F_t^0(X)/X(t)=1+O(e^{-(c/2-u)G})$, and $\mathbb E F_t^0(X)/m(t)=1+O(e^{-cG})$. By concavity $\mathbb E F_t^0(X)\le F_t^0(m)$. To bound the remaining expectation, tilt $Y$ by $J_t^0(m,Y)^p$ with normalization to a probability. Given $Y$, use the probability density $m(s)Y(t-s)/J_t^0(m,Y)$ on $D_t$. Then $F_t^0(X)/F_t^0(m)$ is the tilted average of the $p$th power of the inner average of $X(s)/m(s)$. Jensen with powers $-q$ and $-pq$ in succession bounds the expected inverse $q$th power by $\sup_{s\in D_t}\mathbb E(m(s)/X(s))^{pq}\le e^{pq\sup_{D_t}D_q}$. Taking logs gives (2) since $D_q\ge0$.

Choose $\rho>0$ with $p\delta^{-\rho}<1$. Multiplying (2) by $t^\rho$ gives a contraction with bounded additive term. Starting with a compact time interval, enlarge its right endpoint repeatedly by $1/(1-\delta)$ to obtain $D_q(t)=O_q(t^{-\rho})$. For $W=Z/m$, the identity $\mathbb E[(W-1)^2/W]=e^{D_1}-1$ and Cauchy give $\mathbb E|W-1|=O(t^{-\rho/2})$. Integrating over $D_t$ with deterministic weights proportional to $m(s)m(t-s)$, using independence and the exponentially small omitted mean, yields
$$
 \mathbb E|J_t/I(t)-1|\le Ct^{-\rho/2},\qquad
 \mathbb E(I(t)/J_t)^q\le C_q. \tag{3}
$$
For the second inequality first use $J_t\ge J_t^0$, then Jensen with the same weights and (2). Taking means in the full recursion and using $|x^p-y^p|\le|x-y|^p$ gives
$$
 m(t)=K I(t)^p(1+O(t^{-p\rho/2})). \tag{4}
$$

## 2. Slopes, including early times

We use [Part V, (21)–(24)](https://github.com/JD-AI-Research-Labs/physics-commons-pc12912/blob/9118e7c936aef7d6913cf4919335152fccd3c58f/regularity.md) in the quantitative form
$$
 |f(t)-g(t)|\le Ct^{\gamma/2}\log t,\qquad
 \sup_{|u|\le1/4}|f(te^u)-A_t(u)|\le C e^{-c t^{\gamma^2/200}},
$$
where $A_t(u)+Ct^{11\gamma/10}u^2/2$ is convex. The displayed statement (22) there gives an $o(1)$ error, but the proof after (24) bounds the relative error by a constant times $\exp(-c(t^{\gamma/100})^\gamma\theta^N)$ with $\theta^N\ge t^{-\gamma^2/200}$. Taking logs gives the asserted bound.

By concavity and dyadic scaling the supporting slopes of $g$ at times comparable to $t$ are between positive multiples of $t^{\gamma-1}$. Thus $\ell(t)\asymp t^\gamma$. Furthermore $g(te^u)-Ct^\gamma u^2/2$ is concave for $|u|\le1/4$, by taking the infimum of the corresponding corrected supporting lines composed with $te^u$. Put $h=h(t)$. For the convex corrected $A_t$, the slope on $[h/2,h]$ minus that on $[-h,-h/2]$ is at most
$$
 C\big[t^{11\gamma/10}h+t^{\gamma/2}\log t/h\big]=O(t^{\gamma-\gamma/8}).
$$
Both every inner secant and the full secant lie between these two slopes. Removing the quadratic correction costs $O(t^{11\gamma/10}h)$ per slope. Hence for $|u|\le h/2$,
$$
 f(te^u)-f(t)=\ell(t)u+O(t^{\gamma-\gamma/8}|u|+e^{-c t^{\gamma^2/200}}). \tag{5}
$$
In particular $b^\gamma\asymp\log|x|$, $a\asymp b^{1-\gamma}$ and, for each fixed $C_0$ and $|z|\le C_0\log b$,
$$
 f(b+az)-f(b)=pz+O(b^{-\gamma/10}). \tag{6}
$$

We will also need a global one-sided estimate for $0\le t\le b$. With $z=(b-t)/a$ it reads
$$
 f(b)-f(t)\ge (1-o(1))pz-o(1) \tag{7}
$$
uniformly. Up to the point $t_*=be^{-h(b)/2}$ when moving left, this follows from (5) and $-\log(t/b)\ge 1-t/b$. At $t_*$ the difference $g(b)-g(t_*)$ is at least $(1-o(1))\ell(b)(1-t_*/b)$ since the error $O(b^{\gamma/2}\log b)$ is $o(b^{3\gamma/4})$. By concavity the chord slope to every $t<t_*$ is at least this chord slope. Returning to $f$ costs $O(1+b^{\gamma/2}\log b)$ uniformly, negligible there in comparison with $z\gtrsim b^{3\gamma/4}$. This proves (7).

## 3. Simultaneous bridges and a total variation bound

Take disjoint cubes of radius $R=\lfloor n^{1-\tau}\rfloor$ about the sites, with $\tau>0$ small and $0<\epsilon<\tau/4$. Condition on **all** their internal metrics. For each pair let $S$ minimize travel using internal access paths and just one intervening edge. These times are conditionally independent, since distinct unordered pairs of cubes use disjoint lists of crossing edges. For a pair with displacement $x$ set $t=b+az$. Its conditional survival probability at $t$ equals $e^{-H(z)}$, with
$$
 H(z)=\sum_{y,w}\|y-w\|_1^{-\alpha}(b+az-T_i(y)-T_j(w))_+,
$$
using the internal times from the respective centers. Fix $|z|\le C_0\log b$. All comparisons below are uniform, since $G\sim d\log |x|$ and thus $d\log R/G\in[1-2\tau,1-\tau/2]$ for large $n$.

Two consequences of Part III are used here. First, the probability of $T\le t$ and $T\ne S$ is at most $Ce^{-cG}$. This uses the **path** exceptional event proved in (13), since outside it a minimizing path itself has the required form. Second, in a coupling with independent unrestricted volume paths for this pair,
$$
 \mathbb E|H(z)-\|x\|_1^{-\alpha}J_t|
 \le Ce^{-cG}+C(R/|x|)\|x\|_1^{-\alpha} I(t).
$$
Indeed replacing the kernel gives the second term, as the confined integral is bounded by the full integral under monotone coupling. The loss of that integral times the constant kernel is at most twice the integral term in (14) by independence. Both exponential estimates use the strict gap $3g(t/3)\le(2/p-1-c')G$ from (12). In (13) the two-jump term is bounded by $Ct^2(t/R)^{2\alpha-d}\max_{u+v+w=t}m(u)m(v)m(w)$. The confinement loss has the same bound up to polynomial factors and an exponentially small path cutoff error, using $|x|\ge R$. The gap absorbs $2\tau(2/p-1)G$ for small $\tau$. These couplings need only be made separately to bound expectations for each pair.

Choose $s>0$ smaller than $\min(p\rho/2,\gamma/10)$. Equations (3), (4), (6) and $m(b)=K\|x\|_1^d$ now give
$$
 \mathbb E|H(z)-e^z|\le C b^{-s}e^z. \tag{8}
$$
Let $L=(s/8)\log b$ and use (8) also outside $[-L,L]$ by one unit. The convexity of $H$ sandwiches its right derivative between the two secants of length $b^{-s/2}$. Substituting (8) at the three endpoints and bounding the deterministic secant errors of $e^z$ yields
$\mathbb E|H'_+(z)-e^z|\le C b^{-s/2}e^z$.
The conditional density of $(S-b)/a$ is $H'_+e^{-H}$ almost everywhere. The expected absolute density error on the interval is therefore bounded pointwise by
$$
 C(b^{-s/2}e^z+b^{-s}e^{2z}).
$$
The integral is $O(b^{-3s/8})$. The expected conditional mass outside is $O(b^{-s/8})$ by (8) at the endpoints and the tails of $\mu$. Thus the expected conditional total variation distance is $O(b^{-s/8})$. Also $\Pr(T\ne S)\le\Pr(T\ne S,T\le b+aL)+\Pr(S>b+aL)=O(b^{-s/8})$. Tensorizing the conditional bound by telescoping, averaging and applying a union bound to the coupling proves (A) with $\kappa=s/(8\gamma)$.

## 4. Tails of the true passage time

For $t=b-az\in[t_*,b]$, use (1), (4), (7) and $1-e^{-u}\le u$ to bound the early-arrival probability by $C e^{-(1-o(1))z}+C e^{-c b^\gamma}$. Here $z=O(b^{3\gamma/4})$. For $0\le t<t_*$ we instead use the fixed-endpoint path bound from [Part I, §1](https://github.com/JD-AI-Research-Labs/physics-commons-pc12912/blob/9118e7c936aef7d6913cf4919335152fccd3c58f/shape.md) with step cutoff $A b$ even if $t$ is small. A path with at most that many steps must have an edge of length at least $|x|/(Ab)$. Summing over a marked such edge using the arrow insertion bound gives
$$
 \Pr(T\le t)\le C e^{-b}+C (b/|x|)^\alpha I(t).
$$
For the first term count paths of more than $Ab$ steps by time $b$. In the second term use $I(t)\le C m(t)^{1/p}$ by (4) and local boundedness, then (7). The polynomial $b^\alpha$ is absorbed since $z\gtrsim b^{3\gamma/4}$. Also $z\le b/a=O(b^\gamma)$ and $\gamma<1$. For $t<0$ the probability is zero.

For $t=b+az$ and $0\le z\le c_0 b^\gamma$ with small fixed $c_0$, (1) holds by continuity at this relative scale, using the slope bounds of $g$. Uniformly in this window $f(t)-f(b)\ge c_1z-C$ with $c_1$ independent of decreasing $c_0$. Indeed apply (5) at each successive base time $r=b+ja$ with displacement $\log(1+a/r)$ to obtain a positive constant lower increment, and use monotonicity for the last fraction. By $e^{-u}\le C_q u^{-q}$, (3) and (4),
$$
 \Pr(T>t)\le C_q e^{-q c_1 z/p}+C e^{-c b^\gamma}.
$$
For prescribed $M$ first take $q$ sufficiently large, then reduce $c_0$ so both rates dominate $M$. The exponent in the second term comes from (1) on its original fixed window.

Set $t_0=b+c_0ab^\gamma$. The sharp upper-tail estimate in Part I, (1) there, gives $\Pr(T>t_0)\le C_{c_0} e^{-c_{c_0}b}$ because $t_0/b$ stays above one by a fixed margin and $b\sim U(\log|x|)$ with $U(L)=g^{-1}(dL)$ by dyadic slope bounds. For $t\ge t_0$ let $k=\lfloor t/t_0\rfloor$. Take $k$ independent environments and on each edge use $W'_e=k\min_{1\le j\le k} W_e^{(j)}$. Independence across edges and exponential scaling give the original law. Comparing costs on every path gives $T'\le k\min_j T^{(j)}$. Thus $\Pr(T>t)\le\Pr(T>t_0)^k\le e^{-c'kb}$ for large $b$. As $z\le C k b^\gamma$, this proves (B).

Finally couple to $\mu$ with mismatch probability bounded by (A). On a compact subset of $\Re w>-1$ choose $r_0>1$ with $r_0\Re w>-1$ throughout. By (B) the $r_0$th absolute moments of the exponentials are bounded. Hölder on mismatches proves (C), using $\mathbb E E^w=\Gamma(1+w)$. Divergence for real $w\le -1$ follows by truncation. For a fixed polynomial of finitely many coordinates, (B) gives a uniform second moment by Hölder without independence. Apply Cauchy on mismatches, then differentiate the limiting gamma transform at zero for the stated constants.

[Finite algebra checks](check.py) · [Output](check_output.txt) · [Research record](log.md). The checks test finite identities used in this argument. They do not establish the assumed estimates in #10445.
