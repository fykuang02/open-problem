# PC-5461 · A close-pair excess at every fixed cutoff and a weak-exchange time window

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005461/)

**Partial result.** For the infinite two-leg ladder at infinite spin temperature, every fixed finite close-pair cutoff has strictly positive excess for all sufficiently small positive times. This holds at every finite XXZ anisotropy including the isotropic point. Separately, the full joint position law remains close in total variation to the Ising law as $\alpha\to0$ through times $o(\alpha^{-2/3})$ at fixed nonzero couplings. The latter transfers any Ising signal that exceeds the error bound. It does not prove a nonzero Ising excess uniformly at long times, or decide the long-time limit for fixed $\alpha>0$.

## Setup and formulas

Set $\hbar=1$. Write $t=|t_\parallel|>0$, $s$ for time and $J>0$. There is no rung hopping. On each occupied leg or rung bond the interaction is $J h_{ij}$ where
$$
h_{ij}=S_i^z S_j^z+\alpha(S_i^x S_j^x+S_i^y S_j^y).
$$
We use exactly this interaction, without a density term. Initially the holes are at $(0,0)$, one per leg. All remaining spins are independently maximally mixed. Take increasing open ladders about the origin. Let $P(x,y)$ be the joint law of positions $X,Y$, with marginals $p(x),q(y)$ **of this same two-hole experiment**. Define
$$
C(x,y)=P(x,y)-p(x)q(y),\qquad R_d=\sum_{x-y=d} C(x,y),\qquad E_m=\sum_{|d|\le m} R_d .
$$
The question concerns excess over those marginals. $R_d$ is the signed correction to the independent distribution of the separation.

Put $G=J^2(1+2\alpha^2)/16$. For each fixed $d\ge2$ define
$$
M_k(a,b)=1-\frac{k}{k+a}-\frac{k}{k+b}+\frac{k}{k+a+b},
\qquad
B_d=\sum_{a=1}^{d-1}\frac{M_2(a,d-a)-M_1(a,d-a)^2}{[a!(d-a)!]^2}.
$$
Then $B_d>0$, $B_2=1/18$, $B_3=43/1440$, and
$$
\begin{aligned}
R_0 &= G t^4 s^6/3+O(s^8),\\
R_{\pm1} &=-G t^4 s^6/9+O(s^8),\\
R_{\pm d}&=-G B_d t^{2d}s^{2d+2}+O(s^{2d+4}) \quad(d\ge2).
\end{aligned}
$$
In particular $E_0=R_0$ and for every fixed $m\ge1$,
$$
E_m=2G B_{m+1}t^{2m+2}s^{2m+4}+O(s^{2m+6}).
$$
For example at $J=t=\alpha=1$ the leading terms of $E_0,E_1,E_2$ are $s^6/16,s^6/48,43s^8/3840$. Section 3 gives a uniform error bound. The positive signal measures an initial correlation. Its sign alone is insufficient evidence for a bound state.

## 1. Extracting the first interaction-dependent coefficient

Order the spins within each leg by their original positions, skipping the origin. Since holes move only along their own legs, hopping preserves this order. These ordered positions label spin **slots** whose values can change under exchange. A hole at $x>0$ shifts slots $1,\ldots,x$ one step left, with the reflected rule for $x<0$. In this basis the hopping is free on the two position coordinates and acts as the identity on the slots. For fermions one can order the constrained sites leg by leg, so that every allowed hop joins consecutive sites and has the same sign. Spin flips are products of even on-site operators. For each hole configuration let $V(x,y)$ be the dimensionless sum of $h_{ij}$ acting on the adjacent occupied slots. The interaction is diagonal in positions with operator value $J V(x,y)$.

Fix nonzero endpoints $x,y$, with $a=|x|, b=|y|$, $d=a+b$. Arrival needs at least $d$ hops. At $J=0$ the walkers are independent. The amplitudes for the shortest paths have a common free prefactor $(its)^d/(a!b!)$. After factoring it out, the remaining shortest-path amplitude is the mean of the spin propagators along two independent monotone trajectories. Their jump times in units of $s$ are the order statistics of $a$ and $b$ independent uniforms, respectively. Indeed the interlacings of the two ordered simplexes are precisely the possible shortest-hop sequences, all with the same integrand weight before spin evolution.

For such a trajectory define $Z=\int_0^1 V(x(v),y(v))\,dv$ and use the normalized spin trace norm $\|X\|_2^2=\operatorname{Tr}(X^\dagger X)/\dim$. The spin propagator $U_{\rm path}$ is unitary and starts with $1-iJs Z$ in its Taylor expansion. Thus
$$
\|\mathbb E U_{\rm path}\|_2^2
=1-\mathbb E\|U_{\rm path}-\mathbb E U_{\rm path}\|_2^2
=1-J^2s^2 \operatorname{Var}_2 Z+O(s^3),
$$
where $\operatorname{Var}_2 Z=\mathbb E\|Z-\mathbb E Z\|_2^2$. This handles noncommuting spin terms without replacing them by classical energies.

Only shortest paths contribute to the coefficient with $2d$ hops and two spin insertions. A detour needs at least two further hops, and the pure hopping terms cancel in $C$. Odd time powers vanish by reality of the Hamiltonian and initial diagonal ensemble. For the term with $2a$ hops and two spin insertions in $p(x)$ the second hole must stay put. An analogous statement holds for $q(y)$. Consequently the coefficient of $s^{2d+2}$ in $C(x,y)$ is
$$
\frac{J^2t^{2d}}{(a!b!)^2}\big[
\operatorname{Var}_2 Z_X+\operatorname{Var}_2 Z_Y-\operatorname{Var}_2 Z
\big],
$$
where the subscripts indicate that only that hole takes its trajectory. All lower powers vanish. This argument concerns coefficients in finite volume. Their thermodynamic control is given below.

## 2. The rung that couples the two histories

Different unordered slot bonds are orthogonal for the normalized trace, even when they share one slot, because an unpaired Pauli matrix has zero trace. Moreover $\|h_{ij}\|_2^2=(1+2\alpha^2)/16$. It suffices to track the random fractions of time each slot bond is present.

**Opposite directions.** For $x=a>0,y=-b<0$ the affected leg terms and the changes on positive and negative rungs are exactly the separate single-trajectory changes. The additional bond is at rung zero between slot $+1$ of leg one and slot $-1$ of leg two once both holes have moved. This slot pair occurs nowhere else. If $T_X,T_Y$ are the two first jump times, the fraction of time for this extra bond is $L=1-\max(T_X,T_Y)$. Its survival probability on $0<l<1$ is
$$
\Pr(L>l)=(1-l^a)(1-l^b).
$$
Therefore $\mathbb E L^k=M_k(a,b)$ for $k>0$, with strictly positive variance. The independent path contributions cancel in the variance difference. The extra bond contributes **minus** $\|h\|_2^2\operatorname{Var}L$ there.

**Same first step.** For $x=y=1$, the original rung bond between the two $+1$ slots is present before the earlier hop and after the later one. In the latter interval the bond sits at rung zero. Its random total fraction is $1-|T_X-T_Y|$, with variance $1/18$ for independent uniforms. In each one-moving path the fraction is a uniform with variance $1/12$. All other terms cancel, so the variance difference contributes **plus** $\|h\|_2^2(2/12-1/18)=\|h\|_2^2/9$. Reflection gives the other same-step case.

In units of $Gt^4s^6/18$, the leading coefficients on rows and columns $-1,0,1$ of $C$ are
$$
\begin{pmatrix}2&-1&-1\\-1&2&-1\\-1&-1&2\end{pmatrix}.
$$
Indeed the four off-axis entries just computed fix the axes by zero row and column sums. More generally $C(x,0)$ for $x\ne0$ starts no earlier than $s^{2|x|+4}$ by summing over $y\ne0$. Thus for $d\ge2$ the leading coefficient along $x-y=d$ comes only from $x=a>0$, $y=-(d-a)<0$. This yields $-G B_d t^{2d}$ and proves the separation formulas. Summing the omitted tail with the opposite sign gives $E_m$.

## 3. Infinite ladder and an explicit early-time sign window

In the original site basis each nearest-neighbor term has norm at most $t+J(1+2|\alpha|)/4$ and the degree is at most three. Write $h_*=3[t+J(1+2|\alpha|)/4]$. For a position projector on one or two sites, the $n$th Taylor coefficient of the expectation is bounded by $(n+1)(2h_*)^n$. In a nested commutator only overlapping bonds contribute, the support starts with at most two sites and grows by at most one per commutator. The product bound divides by $n!$. All fixed-order coefficients stabilize once the ends are sufficiently far.

For $C(x,y)$ the corresponding coefficient is bounded by $[(n+1)+\binom{n+3}{3}](2h_*)^n$ by convolution. It is zero for $2(|x|+|y|)>n$ by the required hops on both sides of the probability, including the product of marginals. There are at most $(n+1)^2$ remaining pairs. Thus sums over any subset have coefficient bound $A_n(2h_*)^n$ with $A_n=(n+1)^2[n+1+\binom{n+3}{3}]$. This summable majorant for $2h_*|s|<1$ justifies all coefficient manipulations in the limit.

If the displayed leading term for a cutoff is $c_m s^k$, its error for $2h_*|s|\le1/4$ is at most $2 A_{k+2}(2h_*|s|)^{k+2}$. This follows by summing even terms using $A_{n+2}/A_n\le[(n+3)/(n+1)]^5$ for $n\ge8$. In particular $E_m\ge c_m s^k/2$ for
$$
0<s\le\min\left\{\frac{1}{8h_*},\sqrt{\frac{c_m}{4A_{k+2}(2h_*)^{k+2}}}\right\}.
$$
The interval is sufficient and generally very conservative.

## 4. Weak-exchange comparison for longer times

Let $P_\alpha(s)$ denote the entire two-hole position distribution. For every integer $R\ge1$ and $s\ge0$,
$$
\|P_\alpha(s)-P_0(s)\|_{\rm TV}
\le 6(\alpha Js)^2(R+1)+2\sum_{j>R}\frac{(4ts)^j}{j!}.
$$
Here TV is the supremum over events. The bound is uniform over sufficiently long finite ladders, with no assumption on localization.

First restrict both hole coordinates to $[-R,R]$, keeping all spins, and drop hops that leave the box. In the interaction picture of the position-diagonal spin Hamiltonian both evolutions agree on the initial vectors through $R$ hops. A sharp way to bound their difference is to treat the dropped boundary hops by Duhamel's formula. Applied to the restricted evolution from the origin, these hops require at least $R$ preceding hops. The restricted interaction-picture hopping norm and the dropped hopping norm are each at most $4t$ by the row and column sums of the adjacency graph with unitary spin blocks. Thus the norm difference on initial vectors is at most
$$
4t\int_0^s \sum_{j\ge R}(4tv)^j/j!\,dv
=\sum_{j>R}(4ts)^j/j!.
$$
This bounds TV for a pure initial spin basis vector and hence for the mixture. Use it for each of the two exchange parameters.

Inside the box call all original spin slots $1\le |i|\le R+1$ on both legs the core. Fix one initial core spin configuration and let $\Pi$ project onto it for every hole position, leaving outside slots unrestricted. In the restricted Hamiltonian $H$, the compression $\Pi H\Pi$ yields exactly the Ising position law. Indeed all exchange terms touching a core slot are projected out. Outside-core exchange is independent of the holes. The changes of all Ising bonds from the configuration with holes at the origin involve only core slots, including the extra neighbor at distance $R+1$. Thus the compressed operator is a sum of a hole Hamiltonian with the Ising potential differences and a position-independent outside-spin Hamiltonian. They commute.

Only spin exchanges touching the core connect the block to its orthogonal complement. For fixed hole coordinates their nonzero outputs from the block are mutually orthogonal. An internal bond flips a distinct pair of core slots, while each crossing bond flips one boundary slot, with only one outgoing leg edge there. Different coordinates are already orthogonal. The core has $4(R+1)$ slots of degree at most three, each exchange with norm $\alpha J/2$. Hence
$$
b_*^2=\|(1-\Pi)H\Pi\|^2\le 3(R+1)(\alpha J)^2 .
$$
A state started in the block has leakage norm at most $b_*s$ by Duhamel applied to its outside component. Its inside component differs from compressed evolution by at most $\int_0^s b_*^2v\,dv=b_*^2s^2/2$. Every position event commutes with $\Pi$, so the probability error is at most $2b_*^2s^2$ by adding leakage probability to twice the inside norm error. Mixing the initial spin states and adding the two box errors proves the inequality.

The infinite-ladder distribution at fixed time exists. Each fixed position event is a product of local hole projectors. Its finite-volume dynamics converges by the same absolutely convergent nested-commutator expansion used in Section 3 on short time steps, iterated by approximating evolved observables by local ones and using norm preservation. For any fixed finite initial support the additional growth factor in the coefficient bound is only polynomial in the order. The box estimate ensures tightness.

Choose $R=\lceil8e\,t s\rceil+z$ with $z\ge1$ integral. The factorial bound $j!\ge(j/e)^j$ makes the tail sum at most $2^{-R}$. For fixed $J,t>0$, take $z=\lceil\log_2(1/\alpha)\rceil$ as $\alpha\downarrow0$. The comparison vanishes uniformly up to $s\le S(\alpha)$ whenever $S(\alpha)=o(\alpha^{-2/3})$. The excess $E_m$ changes by at most three times the TV bound, by contraction to marginals and the product triangle inequality. This provides a conditional retention test for an Ising signal on a growing time interval. It gives no conclusion about a sharp unbinding transition or the persistence of pairing at fixed nonzero exchange.

## Reproduction and prior work

- [Yang, Anand and Nielsen](https://arxiv.org/pdf/2507.16042) discuss the two-dopant question at the end of their single-dopant study. [Nielsen](https://arxiv.org/abs/2407.01252) reports pairing in the Ising ladder. The comparison above requires no measured or fitted property of the Ising dynamics.
- Run `python -I check.py` with NumPy and SciPy. The [output](check_output.txt) gives exact rational coefficients for a five-rung ladder. The test builds the integer matrix $4H$ for four parameter pairs in a fixed-site basis, takes powers on all 256 initial spin configurations and convolves the transition amplitudes through eighth order. It checks the leading cutoff coefficients for $m=0,1,2$ independently of the random-path argument. The contributing shortest displacements in these cases fit on the five rungs. Missing end bonds do not enter the surviving rung variances.
- These are consistency checks. The problem lists expert review and no official checking program.
