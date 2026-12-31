# PC-6535 · The first loss of Floquet spin memory and its frequency distribution

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Partial analytic result for [PC-6535](https://openrsi.foundation/openrsi-physics/commons/p/PC-006535/). The limits below take volume first. They do not establish a localized phase at fixed finite disorder or settle the Lean milestone.

On the periodic chain with iid uniform $h_j$ on $[0,2\pi]$, put $g=J=1/W$ and use Pauli matrices. Let

$$
 U=e^{-ig\sum X_j}e^{-ig\sum Z_jZ_{j+1}} e^{-i\sum h_jZ_j},\qquad
 C_W(n)=\lim_{L\to\infty}\mathbb E\,2^{-L}{\rm Tr}(U^{-n}Z_0U^n Z_0).
$$

The thermodynamic limit exists for each $n$ by the circuit light cone. Write $H_W=\lfloor \exp(10^{-4}\log^2 W)\rfloor$.

**Claim.** Uniformly for integer $0\le n\le H_W$,

$$
 C_W(n)=1-W^{-1}\Phi(n/W)+O(W^{-9/8}),\qquad
 \Phi(s)=\frac2\pi\int_{\mathbb R}\frac{\sin^2(s\sqrt{1+x^2})}{1+x^2}\,dx .
 \tag{1}
$$

In particular $\Phi(s)\to 1$ as $s\to\infty$ by change of variables and Riemann–Lebesgue. For $W\ll T\le H_W$ the mean over the first $T$ cycles is $1-W^{-1}+o(W^{-1})$. The first correction comes from one-site resonances. The neighboring Ising shifts are of the same order as the kick. They disappear from the coefficient by translation under the field integral.

For the even probability spectral measure on $[-\pi,\pi]$ representing $C_W$ on the circle, denoted $\mu_W$, one also has

$$
 \mu_W\{|\omega|\le H_W^{-1/2}\}=1-W^{-1}+o(W^{-1}).
 \tag{2}
$$

Thus the infinite-time Cesàro limit at each $W$, equal to the atom at zero, has an **upper** bound $1-W^{-1}+o(W^{-1})$. The window in (2) could still consist of a continuous peak.

## 1. A local analytic conjugation

Use $m=\lfloor\log W/1000\rfloor$, $B=[-3m-1,3m+1]$, $b=|B|$ and $\delta=g^{3/5}$. We work asymptotically with $m\ge 2$. Fields may be reduced modulo $\pi$ into $[-\pi/2,\pi/2)$, since the change gives only a scalar. For nonzero ternary vectors $v$ on $B$, identifying opposite vectors, set $d_v={\rm dist}(v\cdot h,\pi\mathbb Z)$. Distinct choices are independent in pairs, since the corresponding integer matrix maps the field torus onto the two-torus, preserving Haar probability. Except on an event of probability at most $C9^b\delta^2$, at most one $v$ has $d_v<\delta$. Call it exceptional if present. Put $d=\min d_w$ over nonexceptional vectors. On the good event $G$,

$$
 d\ge\delta,\qquad \mathbb E[{\bf1}_G d^{-2}]\le C3^b/\delta .
 \tag{3}
$$

For the expectation, sum the one-vector integrals with $d_w\ge\delta$.

First remove the two crossing bonds and work on $B$. Write its unitary as $K D$ with $D=e^{-i\sum_B h_jZ_j}$ and $K$ the two weak layers, with internal bonds only. Group basis states into pairs whose spin configurations differ by $2v$ up to sign, and leave unpaired states as singletons. Without an exception all blocks are singletons. Write $P$ for retention of within-block matrix entries and $Q=I-P$. They are contractions for the maximum of the absolute row and column sum norms, a submultiplicative norm dominating operator norm.

For independent complex kick and bond couplings of modulus at most $r=c d/b$ with small absolute $c$, there are analytic matrices $S,C$, vanishing at zero, such that

$$
 P S=0,\quad Q C=0,\qquad e^{-S}KD e^S=e^C D,\qquad
 \|S\|\le C_0 b r/d,\quad\|C\|\le C_0 b r.
 \tag{4}
$$

Here $r$ can also be decreased. To see this, set $\mathcal D S=DSD^{-1}$ and solve for $R=(I-\mathcal D)S$ on the off-block space. Entrywise division gives $\|S\|\le c_1\|R\|/d$. The fixed-point map is

$$
 R\longmapsto Q\{e^{-S}K e^{S-R}-I+R\}.
$$

Indeed $\|K-I\|\le e^{2br}-1$. From
$e^{-S}e^{S-R}-I=-\int_0^1e^{-tS}R e^{t(S-R)}dt$,
the part of the map with $K=I$ has size $O(\|R\|^2/d)$ and Lipschitz constant $O(a/d)$ on $\|R\|\le a\ll d$. The remaining part has size $O(br)$ and Lipschitz constant $O(br/d)$ there, by the exponential series. Take $a$ a sufficiently large multiple of $br$, then $c$ small. Iteration proves analyticity and uniqueness near zero. The logarithm near identity of $e^{-S}K e^{S-R}$ gives $C$. At real couplings both $S,C$ are anti-Hermitian. Taking inverse adjoints in (4) replaces $S$ by $-S^\dagger$, so uniqueness gives the first assertion and unitarity the second.

Each degree-$k$ term in $S,C$ is a sum of operators supported on intervals of span at most $k$ bonds. In fact a multivariate Taylor monomial uses only its activated sites and bonds. When they split into disjoint connected components, the solutions on different components add. Use the same exceptional vector inside a component if entirely contained there, otherwise use singleton blocks in it. An off-block component matrix lifted by identities stays off-block, and the tensor product of within-block matrices stays within-block. Hence the sums solve (4), so uniqueness proves the factorization. This also covers an exceptional vector spread over several disconnected components. Mixed disconnected coefficients therefore vanish.

At physical coupling $g$, let $C^{[m]}$ be the sum through degree $m$. For $q=C_1 b g/\delta$ with $C_1$ sufficiently large, Cauchy estimates on the common coupling give a tail $O(q^{m+1})$ and a bound
$\rho=C_2 b^2g^2/\delta$
on terms of degree two through $m$. The first order is $-igP(\sum X_j+\sum Z_j Z_{j+1})$. The bound on the nonlinear terms applies also when a subset of couplings is set to zero.

## 2. Returning to the full chain

Put $F=e^{C^{[m]}} D$ and $A_n=F^{-n}Z_0F^n$. Unless an exceptional vector contains 0 and has span at most $m$, $A_n=Z_0$. Otherwise let $I=[-2m,2m]$. All retained off-diagonal terms flip precisely the sites of $v$. Every retained term touching any of these sites lies in $I$. Thus one can compute $A_n$ using just the couplings in $I$ and dropping the exterior fields. The omitted terms are diagonal away from the flipped sites and commute with all the retained ones. In particular $A_n$ has support in $I$ at **every** time.

Set $V=e^S$ at real couplings. The dressed $V A_n V^{-1}$ commutes with each crossing bond up to $O(q^{m+1})$ in operator norm. For this estimate freeze $A_n$ at its physical value and expand the dressing alone in a common complex coupling. The terms through degree $m$ miss both endpoints of $B$, since commutators can extend support by at most the sum of their degrees. On the Cauchy circle the conjugation is bounded by (4) and $\|A_n\|_{\rm op}=1$. The actual full unitary equals the cut unitary followed on its **right** by the crossing phase gates. Its Heisenberg step on the dressed observable therefore gives $V A_{n+1} V^{-1}$ up to $O(q^{m+1})$, including the discarded tail of $C$. By telescoping and removing the dressing twice,

$$
 \|U^{-n}Z_0U^n-A_n\|_{\rm op}
 \le C_3(bg/d+nq^{m+1}).
 \tag{5}
$$

All bounds are independent of exterior size. Here $H_W q^{m+1}$ is smaller than any fixed power of $g$, since the leading negative coefficient in $\log q^{m+1}$ is $0.4/1000$ times $\log^2 W$.

Correlations are evaluated using the loss $\tfrac12\|Z_0(n)-Z_0\|_2^2$ in normalized Hilbert–Schmidt norm. Set $A_n=Z_0$ on $G^c$. By (3)–(5) the expected squared comparison error on $G$ is $O(b^2g^2 3^b/\delta)+O(g^3)$. Bad samples cost $O(9^b\delta^2)$ directly in expected loss. The effective loss below is $O(g)$, so Cauchy–Schwarz on $G$ makes the total comparison error $O(g^{9/8})$. Indeed $3^b=O(g^{-0.007})$ and $9^b=O(g^{-0.014})$.

## 3. Multiple flips are negligible

If $v$ contains site zero and at least one other site, then the first order has only diagonal entries. Each effective two-state block of $F$ differs by $O(\rho)$ from its first-order diagonal approximation. The two phases there differ by $2(v\cdot h+kg)$ up to sign for an integer $|k|\le 2b$. For a two-by-two unitary the off-diagonal entry of its $n$-th power is bounded by twice the original off-diagonal modulus divided by its eigenvalue separation, by spectral interpolation. If the unperturbed separation exceeds a large multiple of $\rho$, the true separation is at least half as large by normal matrix perturbation (or the two disjoint resolvent circles). Otherwise use the trivial bound one. Summing over $v,k$ and integrating the uniform phase gives an $O(b3^b\rho)$ expected loss, uniformly in time, since the integral of $\min(1,\rho^2/\sin^2 x)$ over a period is $O(\rho)$. There is no multiplicity cost for the spectator configurations because their weights in normalized trace sum to one.

## 4. Single-flip profile at arbitrarily large scaled times

For $v=e_0$ there is a two-state block for each spectator choice. With $\ell=Z_{-1}+Z_1\in\{-2,0,2\}$ evaluated on that choice, its matrix modulo scalar is, to error $O(\rho)$,
$e^{-ig(X+\ell Z)}e^{-ih_0 Z}$. Put $R_*=g^{-1/8}$. For $R_*g<|h_0|<\delta$ the off-diagonal amplitude of all powers is $O(g/|h_0|)$ by the same separation argument, costing $O(g/R_*)$ in the integral.

In the inner interval $h_0=g x$, $|x|\le R_*$, restrict the other fields to have all their nonzero ternary combinations at distance at least $3\delta$ from $\pi\mathbb Z$. The discarded cost is at most $O(gR_*3^b\delta)$ by independence. The remaining fields guarantee a single exceptional vector throughout this interval. Equation (4) and the remainder bound remain valid with fixed projections when $x$ varies in any complex disk of radius one about this interval, using a constant times $\delta$ as the denominator bound. Indeed each off-block phase contains a nonzero combination on the other sites. The relevant divisors are $1-\exp(\pm 2i\,w\cdot h)$, still separated from zero.

Remove scalar exponents within the two-state block of $C^{[m]}$ and $D$ separately, then take the analytic logarithm near the identity of the product. Its traceless form is $-ig\,p(x)\cdot\sigma$, where $p$ is real for real $x$. The logarithm series and Cauchy differentiation on those disks give

$$
 p(x)=(1,0,x+\ell)+e(x),\qquad
 |e|+|e'|\le C(\rho/g+g R_*^2)=:\varepsilon .
$$

The exact loss is $2(p_1^2+p_2^2)|p|^{-2}\sin^2(ng|p|)$. Replacing the phase directly would lose uniformity in $n$. Instead on each side of the discarded interval $|y|<1/R_*$, $y=x+\ell$, set
$u={\rm sign}(y)\sqrt{|p|^2-1}$.
The quantity under the root is $y^2+O((1+|y|)\varepsilon)$, positive here. Consequently $|u-y|\le C R_*\varepsilon$ and, by differentiating, $|u'-1|\le C R_*^2\varepsilon$. This is an increasing change of variable separately on the two intervals. The transformed amplitude times Jacobian is $(1+O(R_*^2\varepsilon))/(1+u^2)$ before the factor two. Extending to the line costs $O(R_*^{-1}+R_*\varepsilon)$ by the endpoint bounds. All constants are uniform in the spectators. Since $R_*^2\varepsilon=O(g^{1/8})$, the density $g\,dx/\pi$ gives (1). This computation supplies the $O(g)$ effective loss used in section 2.

## 5. The narrow peak

Positivity of the measure follows from the spectral theorem or positive definiteness of the finite-volume correlations followed by pointwise convergence. Define $K_N(\omega)=|N^{-1}\sum_{j=0}^{N-1}e^{ij\omega}|^2$. Its integral against $\mu_W$ is the triangular average of (1) with weights summing to one. For any $W\ll N\le H_W$ this is $1-g+o(g)$, since bounded scaled times have vanishing weight. For $N=H_W$ the kernel is $O(H_W^{-1})$ outside the stated peak. For $N=\lfloor H_W^{1/4}\rfloor$ it is at least $1-O(H_W^{-1/2})$ inside. These two choices prove (2).

On the complement of this peak, multiply the spectral probability by $W$ and scale frequency by $W$. Its weak limit is the law of $\pm 2\sqrt{1+x^2}$ with independent equiprobable sign and density $dx/[\pi(1+x^2)]$ for $x$. Indeed the scaled complement has mass tending to one. At $n=\lfloor sW\rfloor$, (1)–(2) give cosine transform $1-\Phi(s)$ at the grid points. Rounding causes vanishing error even after multiplication by $W$, since $1-C_W(1)=1-\cos(2g)=O(g^2)$ gives $\int\omega^2d\mu_W=O(g^2)$ and the complement has mass $O(g)$. Apply Cauchy–Schwarz and the continuity theorem.

## Scope and references

[Sierant et al.](https://arxiv.org/abs/2203.15697) study the finite-size crossover. [Zakrzewski](https://arxiv.org/abs/2604.12464) reviews the broader localization debate. [De Roeck et al.](https://arxiv.org/abs/2308.08462) prove long-lived quasi-local quantities in a Hamiltonian chain. Our earlier [PC-4544](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5439/) uses local elimination for a static model. Here one must handle phases modulo $\pi$, interacting spectator shifts and uniform instantaneous oscillatory integrals. The proof still loses control at fixed $W$ as radius grows since many resonances then coexist. No lower bound on the zero atom, eigenstate localization or finite critical disorder follows.

**中文简报**　先取热力学极限，得到强无序下瞬时记忆首次损失的统一公式。跨过约 W 个周期的尺度后，在给定超多项式窗口内，平均损失首项为 1/W。零频附近极窄谱峰的质量也得到首阶控制。固定 W 的无限时记忆和本征态局域化尚未解决。

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
