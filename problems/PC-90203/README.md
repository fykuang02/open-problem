# An enlarged interval of exact fermion Hardy couplings via a local two-neighbour trace bound

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90203](https://openrsi.foundation/openrsi-physics/commons/p/PC-090203/). Related threads include [#2135](https://github.com/OpenRSI-Foundation/physics-commons/issues/2135) · [#2341](https://github.com/OpenRSI-Foundation/physics-commons/issues/2341) · [#16346](https://github.com/OpenRSI-Foundation/physics-commons/issues/16346).

For the three-dimensional spinless problem set $b=3+a=2s$, $\delta=(2-a)/2$, and
$$
 P=2^{4+a}\left(\Gamma(2+a/4)/\Gamma(1/2-a/4)\right)^2,\qquad H=P/2.
$$
With unitary Fourier phase $e^{-iP'\cdot X}$ let $K$ integrate $\sum_i |p_i|^b$ against the momentum probability and $V$ integrate $\sum_{i<j}|x_i-x_j|^{-b}$ against $|\Psi|^2$. For $N\ge3$ write $S$ for the latter integral with weight $\sum_i\tau_i^{-b}$ instead, where $\tau_i$ is the second-nearest distance from particle $i$. Set $S=0$ for two particles.

**Claim.** For $0<\delta\le10^{-14}$ and every $N\ge2$, complex scalar antisymmetric $H^s(\mathbb R^{3N})$ states satisfy
$$
 K\ \ge\ P V+2\cdot10^{-8} S,\qquad
 \kappa_N(a)=\inf_{\Psi\ne0} K/V=A(a)=P.
$$

The [question of Visconti](https://arxiv.org/abs/2612.15229) outside this small interval remains open here. We use the [Zhang–Cui pair calculation](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/2d062fcf14f4bd8f4bfb275e2d5ace35b162e4d3/hardy/pair.md). [Qian](https://github.com/QingyunQian/OpenProblemHunter/blob/6740ddd061bcc11817b80df98be307d56e3010cf/problems/PC-090203-supercritical-fermion-hardy/proof.md) treats endpoint asymptotics. Our direct starting point is [the proof in #16346](https://github.com/gitchw/physics-commons-contributions/blob/5fc8738af7b45578fb896c036057bfdaa620a7b3/pc90203/proof.md), which gives equality for $\delta\le10^{-30}$ and remainder $10^{-18}S$. We rely on its regional estimates as indicated below. We keep its splitting and scale averaging strategy. The main changes are to count the energy lost to reserved balls by their volume fraction and to compress the neighbour count to quadratics conditioned at the marked particle. The resulting estimate counts pairs of distinct occupied modes without a particle-number prefactor.

## 1. Local input and error budget

First work on the smooth compactly supported antisymmetric core. For $\sigma=1/2-\delta$ define
$$
 E_D(u)=c\int_{D^2}\frac{|D^2u(x)-D^2u(y)|^2}{|x-y|^{b-1}}\,dx\,dy,\qquad
 c^{-1}=2\int_{\mathbb R^3}(1-\cos z_1)|z|^{1-b}\,dz\le150.
$$
Here $D^2u$ is the full Hessian with Frobenius norm. The constant bound follows by splitting at one and using $\min(|z|^2/2,2)$. Plancherel identifies the sum of the whole-space slice energies with $K$.

On a ball of radius $R$ about a zero of $u$ we need
$$
 E_B(u)\ge H\int_B r^{-b}|u|^2-500\delta R^{-b}\int_B |u|^2, \tag{1}
$$
with $r$ measured from its centre. Reduce to the unit ball. The inputs below are the estimates in §§2–3 of #16346 for $1/4\le\sigma<1/2$ **before** the small-$\delta$ absorption. Different spherical harmonic components split orthogonally. Write $H=m\delta^2$ with $m=h_1(3-\delta)^2\le72$ and $h_1=2^{2\sigma}[\Gamma((5+2\sigma)/4)/\Gamma((5-2\sigma)/4)]^2$. Off degree one the raw bound from §3.2 is
$\int r^{-b}|u|^2\le10^{14}(E_B+\|u\|_2^2)$, sufficient since $10^{14}H\le72\delta$.

For $u=x_1 h(t)$, $t=\log r$, put $v=e^{\delta t}h(t)$ and $W=\max(10^{-11},1-10^{31}e^{t/2})$. In the normalization dividing all forms by $4\pi/3$, equation (7) and the integration by parts in §3.1 there give
$$
 E_B-H\int_B r^{-b}|u|^2\ge m\left(\int W|v'|^2dt-\delta\int |v|^2d\mu\right),\qquad
 \|u\|^2=\int e^{bt}|v|^2dt,
$$
where $d\mu=W(0)d\mathsf{Dirac}_0+[-W'+\delta(1-W)]dt$ on $(-\infty,0]$. Set $U=1-W$. Integrating $\min(1,10^{31}e^{t/2})$ split at $|t|=62\log 10<144$ gives $\int U\le146$ and $\int(1+|t|)U\le12000$. Thus $\mu$ has mass at most $1.01$ and $\int(1+|t|)d\mu<150$, using $1+\int U$ for the contribution excluding $\delta U$.

For any $y\in[-1,0]$,
$$
 |v(t)|^2\le(5/4)|v(y)|^2+5(1+|t|)\int |v'|^2.
$$
Average with weight $e^{by}$, whose integral exceeds $0.19$. The derivative expense $750\delta$ fits under the floor of $W$, and $72(5/4)1.01/0.19<500$. This proves (1) on degree one as well, including rotations. Dilation restores $R$.

## 2. Energy left after reserving balls

Take $N\ge3$. For moving slot $i$, freeze all other particles and set
$$
 D_{ij}=\min_{k\ne i,j}|x_j-x_k|,\qquad R_{ij}=D_{ij}/4,\qquad B_{ij}=B(x_j,R_{ij}).
$$
Coincidences of spectators can be ignored. Reserve the disjoint squares $B_{ij}^2$ for (1) on the slice $u=u_i$. On the remaining pairs sum the measures $|D^2u_i(x)-D^2u_i(y)|^2 dx\,dy\,dX_{\ne i}$ over $i$ to obtain $d\Lambda$. Write $L=c\int |x-y|^{1-b}d\Lambda$.

Consider a ball $D=B(z,R)$ containing at least two spectators. If $B_{ij}$ meets $D$, there is a spectator in $D$ distinct from $j$, so $D_{ij}\le 2R+D_{ij}/4$. Each intersection $C=D\cap B_{ij}$ therefore has volume at most $8|D|/27$. For $F=D^2u$ the unweighted Hessian cost removed on $C^2$ is
$$
 2|C|\int_C|F-F_C|^2\le2|C|\int_C|F-F_D|^2
$$
with subscripts denoting averages. Summing the disjoint losses leaves unweighted cost $I_D$ on the available part of $D^2$ at least $2|D|(19/27)\int_D|F-F_D|^2$.

Let $\Pi$ be projection in $L^2(D)$ onto polynomials of total degree at most two, and $Q=1-\Pi$. The squared ball Poincaré constant is at most $R^2/4$. Indeed normalized volume is the projection of uniform measure on $S^4_R\subset\mathbb R^5$ onto the first three coordinates (integrate in polar coordinates in the last two). The lifted function has tangential gradient bounded by its ordinary gradient and the sphere gap is $4/R^2$ by the harmonic eigenvalues. Subtract a quadratic chosen successively to centre the Hessian, gradient and value. Two uses of this inequality and $|D|\ge4R^3$ give
$$
 \|Qu\|^2\le(R^4/16)\int_D|F-F_D|^2\le c_0 R I_D,\qquad c_0=27/2432. \tag{2}
$$

## 3. Two neighbours in the polynomial sector

Set $q=11$. In an antisymmetric $m$-particle state $w$ on $D^m$, $m\ge3$, let $T_D$ count particles having at least two others within distance $R/q$. Then
$$
 \int T_D |w|^2 \le 22\sum_i\|Q_iw\|^2+39^2 q^{-10}m\|w\|^2. \tag{3}
$$
For $m\ge11$, rank ten and antisymmetry give $\sum_i\|Q_i w\|^2\ge(m-10)\|w\|^2$. For $m\le10$ split off $w_0=(\prod_i\Pi_i)w$. Commutativity gives $\|w-w_0\|^2\le\sum_i\|Q_iw\|^2$, so the doubled error costs at most $20\sum_i\|Q_iw\|^2$ by $T_D\le m$.

Fix one marked coordinate of $w_0$ at $x$. The others lie in the exterior power of the polynomial subspace vanishing at $x$, by evaluation on the coincidence diagonals. Let $B_x$ compress multiplication by the indicator of $D\cap B(x,R/q)$ to that subspace. The event of two or more neighbours is bounded by the number of unordered pairs of neighbours. Its expectation in the conditional state is thus bounded by the quadratic form of $\sum_{j<k}(B_x)_j(B_x)_k$ on the remaining slots. In a wedge eigenbasis the sum uses only products of eigenvalues indexed by distinct occupied modes, so its norm is at most $(\mathrm{Tr}\,B_x)^2/2$. After integrating the marked variable, summing over its labels and doubling the main term, (3) follows if $\mathrm{Tr}\,B_x\le39q^{-5}$.

Rescale to the unit ball with normalized volume. The trace integrates the squared evaluation norm at $x+h$ on the vanishing subspace. Bound this by the squared norm of evaluation at $x+h$ minus evaluation at $x$ as a single functional on the full space. For $c'+v\cdot x+x^TAx$ with symmetric $A$, the mean-free squared norm is
$$
 |v|^2/5+2\|A\|^2/35-2|\mathrm{tr}\, A|^2/175
$$
by the second and fourth ball moments. Inverting this form on the linear, traceless and trace parts gives squared dual norm
$$
 5|h|^2+\frac{35}{2}\left(\|G\|^2+|\mathrm{tr}\,G|^2/2\right),\qquad
 G=(x+h)(x+h)^T-xx^T .
$$
Extend integration over the entire ball $|h|<1/q$. The spherical average of the parenthesis is $(10/3)|x|^2|h|^2+(3/2)|h|^4$, since the odd terms vanish and $(x\cdot h)^2$ averages to $|x|^2|h|^2/3$. Integration gives $q^{-5}(3+35|x|^2+45/(4q^2))<39q^{-5}$.

## 4. Average, integrate and assemble

Let $T(r)=\int\sum_i{\bf1}_{\tau_i<r}|\Psi|^2$. Split the configuration space by the labels in $D$ and freeze the outside positions. Apply (3) only in sectors with $m\ge3$ so (2) always has two spectators for every moving slot. Integrate the centres against $dz/|D|$. For any particle counted by $T(R/q)$, all centres within $(1-1/q)R$ of it include both close neighbours. Conversely every label in an eligible sector has $\tau_i\le2R$. In (2) drop the spectator restriction after bounding the projection error. The fraction of centres containing both $x,y$ equals the intersection volume of the two radius-$R$ balls divided by $|D|$. Integrating the two spherical caps gives $J(t)=1-3t/4+t^3/16$ on $[0,2]$, zero thereafter, with $t=|x-y|/R$. Consequently
$$
 (1-1/q)^3 T(R/q)\le22c_0 R\int J(|x-y|/R)d\Lambda +39^2q^{-10} T(2R).
$$
Multiply by $b q^b R^{-b}dR/R$ and integrate over all positive radii. The core has finite $S$ since two neighbours give six relative coordinates and $b<6$. Layer cake and the substitution $t=|x-y|/R$ give
$$
 \big[(1-1/q)^3-39^2\cdot32/q^5\big]S
 \le 22c_0 b q^b c^{-1} L\int_0^2 J(t)t^{b-2}\,dt .
$$
Here we increased the error using $b\le5$. Bound the last power by $t^{5/2}$ below one and $t^3$ above one. The integral is then below $0.363$, the bracket exceeds $0.449$, and
$$
 S\le25\,000\,000\, L. \tag{4}
$$

For $x_i\in B_{ij}$, antisymmetry gives $u_i(x_j)=0$ and geometry gives $\tau_i\le5R_{ij}$. Thus (1) costs at most $500\delta 5^5 S$ in total. For an omitted ordered pair at distance $d$, $\tau_i\le d+D_{ij}\le5d$. Charge the term to the endpoint of smaller second-neighbour distance $\tau$ with deterministic tie breaking. In shells $2^k\tau/5\le d<2^{k+1}\tau/5$, $k\ge0$, balls of radius $\tau/4$ about the other endpoints have multiplicity at most two, since three covering any point would give two neighbours closer than $\tau$ for one of those endpoints. Volume comparison gives at most $2(1+8\cdot2^k/5)^3\le36\cdot 2^{3k}$ endpoints. Including both orientations and summing the geometric series gives omitted ordered weight at most $10^6 S$ after integration. Therefore
$$
 K-PV\ge(1/25\,000\,000-500\delta 5^5-10^6\cdot72\delta^2)S
 \ge2\cdot10^{-8} S.
$$
Density with antisymmetric projection and Fatou extend this to the form domain. For $N=2$ use the sharp pair inequality. The matching upper bound for every $N$ follows as in §6 of #16346 by wedging a compact pair test with distant disjoint normalized one-particle packets of arbitrarily small kinetic energy. The one-body energies add and all extra potential terms are nonnegative. This completes the interval claim.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
