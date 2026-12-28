# Stretched-exponential one-body clustering throughout the thermodynamically charge-gapped phase

Partial result for [PC-90736, proposal #5731](https://github.com/OpenRSI-Foundation/physics-commons/issues/5731). Use its exact, untruncated one-dimensional Bose–Hubbard model at unit filling. All constants below may depend on the fixed hopping $g>0$. Denote the open-chain thermodynamic slopes by $\mu_\pm=\partial_\rho^\pm e(1,g)$, their difference by $\Delta$ and their midpoint by $\mu$.

**Theorem.** If $\Delta>0$, there are $c_g,C_g>0$ such that
$$
 G_g^+(r)=\limsup_{L\to\infty}G_L(r)\le C_g\exp(-c_g r^{1/2})\qquad(r\ge1).
 \tag{1}
$$
In addition,
$$
 \Delta\left(1+2\sum_{r\ge1}G_g^-(r)\right)\le 2-2g-\mu_+ .
 \tag{2}
$$
In (2) one can replace $G_g^-$ by **any one simultaneous subsequential limit** of the correlations. This stronger interpretation also bounds the limsup of each fixed partial sum. We assert (2) when $\Delta>0$.

Consequently a polynomial lower bound of **any** finite exponent, even just for $G_g^+$ on an unbounded set of distances, forces $\Delta=0$. This concerns the order of limits in the question. The proof needs neither a uniform gap of the finite rings nor a neutral excitation gap.

[Bai, #6928](https://github.com/OpenRSI-Foundation/physics-commons/issues/6928), [Theorems 1 and 4](https://github.com/wwwbxy123/physics-commons-solutions/blob/313e974d83bc2fc8650a0c8a1e6b764fcb352fb1/pc-90736/PROOF.md), gives exponential bounds at small hopping and, for general positive thermodynamic gap, an $O_g(\sqrt R)$ bound on limiting partial sums. The double commutator is related to the charge-gap inequality of [Tasaki and Watanabe](https://arxiv.org/abs/2105.10692). The key change here is to derive local charged **spectral support** directly from the thermodynamic slopes by independent dilute operations. We include a propagation estimate to handle the unbounded fields. For related and sharper bosonic locality methods and spectral filtering see [Kuwahara and Saito](https://arxiv.org/abs/2103.11592). No inference of a finite-ring many-body gap from $\Delta$ is used.

## 1. Uniform local moments

Write $H=H_L(g)$, $E_s$ for the ring ground energy at $s$ particles, $\Psi$ for the unit-filling ground vector, and $\langle\cdot\rangle$ for its expectation. Its density is exactly one by translation invariance. All algebraic manipulations of polynomials on a given number sector take place between finite-dimensional spaces.

Using the creation trials $b_j^\dagger\Psi_s$ on the $s$-particle ground vector and summing the Rayleigh inequalities,
$$
 (s+L)(E_{s+1}-E_s)\le 2\langle V\rangle_s+2s+\langle H-V\rangle_s,
 \quad V=\tfrac12\sum_i n_i(n_i-1).
$$
Indeed $[V,b_j^\dagger]=b_j^\dagger n_j$. For $s\le L$, $E_s\le0$ by an occupation trial and $H-V\ge-2gs$, so the right side is at most $(2+2g)s$. In particular $E_{L-m}\ge E_L-Cm$ for $0\le m\le L$. Similarly, the annihilation trials at $s=L+1$ give $s(E_{s-1}-E_s)\le-\langle H-V\rangle_s-2\langle V\rangle_s\le2gs$. Thus the two neighboring sectors have a common lower energy bound relative to $E_L$, independent of $L$.

Let $D_m=\langle n_i^{\underline m}\rangle$ use falling factorials. Applying the $m$-particle removal estimate to $b_i^m\Psi$ gives
$$
 D_{m+1}+\tfrac{m-1}2D_m
 \le C D_m+2g\sqrt{D_m(2D_m+(m-1)D_{m-1})} .
 \tag{3}
$$
Here the on-site energy removed is $m(n_i-m)+m(m-1)/2$. The hopping term after division by $m$ uses Cauchy–Schwarz on $b_i^m\Psi$ and $b_i^{m-1}b_j\Psi$ for each neighbor $j$. For nonnegative integers $a,b$,
$$
 a^{\underline{m-1}}b\le a^{\underline m}+(m-1)a^{\underline{m-1}}+b^{\underline m}.
$$
For $b\le a$ use the first two terms, and for $b>a$ use the last. This proves (3) through $m=L$ and it is trivial thereafter. Absorbing the cross term with $2g\sqrt{(m-1)D_mD_{m-1}}\le (m-1)D_m/2+2g^2D_{m-1}$ yields $D_m\le C_1^m$. Hence
$$
 \langle e^{a n_i}\rangle\le \exp(C_1(e^a-1))\qquad (a\ge0).
 \tag{4}
$$
In particular $\langle n_i^p\rangle^{1/p}\le C p$ for integers $p\ge1$.

Every word $W$ of $d\ge1$ creation or annihilation letters satisfies $\|W\Psi\|\le(Cd)^{d/2}$. In the number basis its squared weight is bounded by the product of $n_i+d$ for the $d$ indices, counting repetitions. Its action is an injective translation on the configurations that survive. Apply Hölder and (4). Constants in word bounds are independent of the indices.

## 2. A local slope inequality

For a polynomial $A$ on a fixed interval with definite charge $[N,A]=q A$, and every $\lambda\in[\mu_-,\mu_+]$,
$$
 \liminf_{L\to\infty}\langle A^\dagger[H-\lambda N,A]\rangle\ \ge0 .
 \tag{5}
$$
Coefficients and support are held fixed in this limit.

First cut off $A$ to $B=P_M A P_M$ by the spectral projector on total occupation at most $M$ in its interval. Acting on disjoint translates of this interval separated by at least one unused site, apply the same independent trace-preserving operation with Kraus operators
$$
 \sqrt{s}\,B,\quad (I-s B^\dagger B)^{1/2}
$$
for sufficiently small $s>0$. Pack $m_L$ intervals with $m_L/L$ tending to a positive number. No energy or number term meets two. For $K_\lambda=H-\lambda N$, the change in its expectation is therefore
$$
 m_L\left(s\langle B^\dagger[K_\lambda,B]\rangle+O_M(s^2)\right).
$$
The derivative is the expectation of $B^\dagger K_\lambda B-\{B^\dagger B,K_\lambda\}/2$, equal to the stated commutator expression by stationarity. Terms outside the interval and its incident edges cancel. On its interior the Taylor remainder is uniform because each nonidentity correction is supported in the finite occupation cutoff. A crossing hop has one exterior field with uniformly bounded vector norm on $\Psi$, which also gives a uniform expectation remainder.

For any output state, the open-chain grand energy is at least $L(e(1,g)-\lambda)$ by applying $E^\circ_{L,s}\ge L e(s/L,g)$ and the supporting line sector by sector. The cut back from the ring can cost at most $2g$ in expectation by choosing two adjacent unused sites at the cut, unchanged by the channels. Such a packing can always be used. Also $E_L/L\to e(1,g)$, since the open ground energy differs by at most $2g$ on the upper side by the same cut in $\Psi$, and the open Perron vector has nonnegative hopping expectation on the closing bond. Hence division by $m_L$, passage to the liminf and then $s\downarrow0$ prove (5) for $B$. Finally remove $M$: the finitely many local products in the expectation converge uniformly in $L$ by (4) and the word bound. Explicitly each removed occupation path has initial interval occupation $>M-d$ for a product of degree at most $d$, and its polynomial weight against this tail goes uniformly to zero by Cauchy–Schwarz. This proves (5).

Take $A=a^\dagger$ at $\lambda=\mu_+$ and $A=a$ at $\lambda=\mu_-$, where $a=\sum u_j b_j$ for a real finite unit vector. Add the inequalities and use stationarity and
$$
 \langle[a,[H,a^\dagger]]\rangle=2-2g\sum_j u_j u_{j+1}.
$$
It follows that $\Delta\limsup_L\langle a^\dagger a\rangle\le 2-2g\sum u_j u_{j+1}-\mu_+$ when $\Delta>0$. For $u$ constant on a length-$R$ interval and zero outside, the left side divided by $\Delta$ is the limsup of $1+2\sum_{r<R}(1-r/R)G_L(r)$. Nonnegativity and then $R\to\infty$ prove (2) and its subsequential version.

## 3. Charged local spectral support

Set $K=H-\mu N$, $D=K-(E_L-\mu L)$ and $\delta=\Delta/2>0$. Let $A$ be any fixed linear combination of finitely many $b_j^\dagger$, or of finitely many $b_j$, with charge $q=\pm1$. The spectral measures of $D$ on $A\Psi$ are supported on $[-C,\infty)$ uniformly in $L$ by Section 1. Every weak subsequential limit $\sigma$ is supported on $[\delta,\infty)$.

Indeed $D^m A\Psi=(\operatorname{ad}_K^m A)\Psi$, with $\operatorname{ad}_K A=[K,A]$. Commuting each letter with $K$ replaces it by a bounded-coefficient sum of a bounded number of words of length at most three. At step $j$ the length is at most $2j+1$. The sum of absolute coefficients after $m$ steps is bounded by $C_A C^m m!$. Section 1 therefore gives
$$
 \|D^m A\Psi\|\le C_A(Cm)^{2m}\qquad (m\ge1).
$$
This implies tightness and convergence of all moments along the weakly convergent subsequence. Apply (5) to $P(\operatorname{ad}_K)A$ with $\lambda=\mu+q\delta$ for every polynomial $P$. At fixed degree the inserted operator is a fixed local polynomial for all large rings. We obtain
$$
 \int (x-\delta)|P(x)|^2\,d\sigma(x)\ge0 .
$$
To justify testing the negative interval, put $d\omega=(1+|x|+\delta)d\sigma$. The moment bounds, with Cauchy–Schwarz and the binomial formula, give $\int(x+C)^m d\omega\le C_A(C' m)^{2m}$ for $m\ge1$, increasing $C$ so $x+C\ge0$. Push $\omega$ to a symmetric measure at $\pm\sqrt{x+C}$. It has an exponential moment in the absolute variable by summing the cosh series. Polynomials are dense in its $L^2$, since a function orthogonal to them has a zero Fourier transform by strip analyticity and vanishing derivatives at zero. Taking even parts yields polynomial density in $L^2(\omega)$. Testing the indicator of $x<\delta$ proves the assertion. Polarization gives the same support for mixed spectral measures within either charge.

## 4. Local propagation in a matrix element

Here is a direct bound sufficient for (1). For $L>4r$, write
$$
 F_L(t)=\langle[b_r^\dagger(t),b_0]\rangle,\qquad B(t)=e^{itK}B e^{-itK}.
$$
For all large $r$, uniformly over $|t|\le T=r^{1/2}$,
$$
 |F_L(t)|\le C e^{-c r^{1/2}} .
 \tag{6}
$$
The centered energies and norms in Section 3 also give $|F_L(t)|\le C\min(1,|t|)$ by the spectral theorem and $F_L(0)=0$.

### A uniform tail for a local excitation at every time

Use the sectors $s=L+q$, $q=0,\pm1$. Let $M\ge1$, and consider their spectral subspace of $|D|\le M$. Write $d_m$ for the supremum of the falling factorial expectation of order $m$ over all unit vectors in one such subspace and all sites, taking only nonempty subspaces. Then
$$
 d_m\le C^m\prod_{j=1}^m(1+M/j).
 \tag{7}
$$
To see this, take any such vector $\zeta$ and set $A=b_i^m$, $1\le m\le s$. Section 1 gives $D\ge-C(m+1)$ in the output sector since $s-m\le L$. Also $D\zeta$ is in the input spectral subspace, with norm at most $M$. Hence
$$
 \operatorname{Re}\langle A\zeta,[D,A]\zeta\rangle\ge-[C(m+1)+M]d_m .
$$
Expanding the commutator as in (3), bounding the two incident terms by Cauchy–Schwarz and absorbing the cross term **before** taking suprema gives
$$
 d_{m+1}\le(C+M/m)d_m+C d_{m-1}.
$$
In detail the square root on a bond is bounded by
$\sqrt{d_m(2d_m+(m-1)d_{m-1})}$, but the first $d_m$ inside this bound may be retained as the individual expectation $\|A\zeta\|^2$. Thus its mixed part after multiplication by $2g$ can be absorbed against $(m-1)\|A\zeta\|^2/2$ on the left. The chemical potential term is bounded by $|\mu|d_m$ after division by $m$. Higher falling factorials vanish above the particle number. Since $d_1^2\le d_2+d_1$, the recurrence gives $d_1\le C(1+M)$. Induction proves (7) with a larger constant, using $1+M/m\le 2(1+M/(m+1))$.

For $\xi=\Psi,b_0\Psi,b_0^\dagger\Psi$ put $\xi_v=e^{-ivK}\xi$. We claim, uniformly in $v$,
$$
 \|(1+n_i+n_j)\mathbf1_{\max(n_i,n_j)\ge Q}\xi_v\|\le C e^{-cQ},
 \qquad \|(1+n_i+n_j)\xi_v\|\le C.
 \tag{8}
$$
Indeed take $M=a Q^2$ for a sufficiently small fixed $a>0$ and large integer $Q$. On the low spectral subspace the probability of $n_i\ge Q$ is at most
$$
 d_Q/Q! \le [Ce^2(Q+M)/Q^2]^Q\le 2^{-Q}.
$$
Its fourth moments grow at most polynomially in $Q$ by (7), so the low part has the required tail by Cauchy–Schwarz. For the rest, Section 3 implies $\|\mathbf1_{|D|>u}\xi_v\|\le C e^{-c\sqrt u}$ by choosing $m=\lfloor c'\sqrt u\rfloor$ with $c'$ small. On each dyadic band $u<|D|\le2u$ the norm of $1+n_i+n_j$ acting on a unit vector is at most $C(1+u)$ by (7). Sum the norms over $u=2^j M$, $j\ge0$. This proves (8), enlarging constants for small $Q$.

### Truncated interior

Take the interval $I$ of radius $R=\lfloor r/2\rfloor$ about $r$. Remove both boundary edges, leave the exterior alone, and inside keep the on-site terms but replace each field by $b_j^{[Q]}=b_j\mathbf1_{n_j\le Q}$ or its adjoint **in the hopping only**. Write $K'$ for this generator. Set $B=(b_r^{[Q]})^\dagger$, and $B'_s=e^{isK'}B e^{-isK'}$. We record the bound for $B''_s$ defined on radius $R-1$ in the same way:
$$
 \|B'_s-B''_s\|\le C\sqrt Q\exp(C_g Q |s|-R).
 \tag{9}
$$
To see this, work in the on-site interaction picture, which preserves supports and norms. Extend each smaller interval evolution by the decoupled exterior. For the difference between consecutive radii $m,m-1$, Duhamel gives an integral of commutators with the two new bonds, of total norm at most $4gQ$. Inside those commutators one can subtract the radius-$m-2$ evolution, whose support misses the new bonds. Taking suprema over starting times on intervals of length $s$ gives the recursion $d_m(s)\le8gQ\int_0^{|s|}d_{m-1}(v)\,dv$, with $d_1\le2\sqrt Q$. Iteration and $u^k/k!\le\exp(eu-k)$ give (9).

In the expectation commutator with $b_0$ the replacement of $b_r^\dagger$ by $B$ costs $C e^{-cQ}$ by stationarity, (4), and Cauchy–Schwarz on each side. The $K'$ evolution of $B$ commutes with $b_0$. For the difference of the evolutions, Duhamel now gives matrix elements of
$$
 [K-K',B'_s]
$$
between a pair of the vectors from (8) evolved for time $t-s$, up to fixed norm factors. The identity follows by differentiating $e^{i(t-s)K}B'_s e^{-i(t-s)K}$ on the relevant finite sectors.

* An interior hopping difference $V_{jk}$ vanishes unless one initial occupation on the bond is at least $Q$. It is self-adjoint. On either outside vector $\zeta$ of the matrix element,
$$
 \|V_{jk}\zeta\|\le C_g\|(n_j+n_k+1)\mathbf1_{\max(n_j,n_k)\ge Q}\zeta\|
 \le C_g e^{-cQ}.
$$
Use (8). Move $V_{jk}$ to the bra or ket as appropriate, using $\|B'_s\|\le\sqrt Q$.
* For a removed edge use $B'_s-B''_s$ in the commutator, since $B''_s$ misses the edge. The untruncated edge has vector norm at most $C_g$ by (8). Apply (9).

Choosing $Q=\lfloor a_g R/T\rfloor$ with $a_g>0$ small enough yields $C_g Q T\le R/2$ in (9), and $Q$ grows as $r^{1/2}$. Polynomial factors from summation, integration and the norms are absorbed into the exponential. This proves (6).

## 5. Extracting one sign of the frequency

For fixed $r$ take a subsequence realizing $G_g^+(r)$ and further subsequences so the two mixed spectral measures converge. Tightness and bounded total variation follow by Section 3 and polarization. The limit $F(t)$ is a superposition of $e^{i\omega t}$ with $\omega\le-\delta$ from $\langle b_r^\dagger(t)b_0\rangle$, and $\omega\ge\delta$ from $-\langle b_0 b_r^\dagger(t)\rangle$. The mass of the negative part in this frequency split is exactly $G_g^+(r)$ by translation and reflection. Also $F(0)=0$.

Use $\alpha=\delta/(2T)$. The multiplier
$$
 \frac12\operatorname{erfc}\!\left(\frac{\omega}{2\sqrt\alpha}\right)
 =\frac12-\frac1\pi\int_0^\infty e^{-\alpha t^2}\frac{\sin(\omega t)}{t}\,dt
$$
approximates the negative-frequency indicator on the support to within $C e^{-\delta T/2}$. The identity follows by differentiation, and the first absolute moments justify integration. Its constant term vanishes after integration against the frequency measure. On $0<t<T$, (6) and the small-time bound show that the integral of $|F(t)-F(-t)|/t$ is exponentially small in $r^{1/2}$ by using the geometric mean of the two bounds. On $t>T$ the Gaussian tail gives $C_g e^{-\delta T/2}$ for large $T$. This proves (1).

The result supplies a necessary feature of every gapped phase, without proving that the hopping ever leaves it or identifying the BKT exponent. Run `python -B -I -X utf8 check.py` here. [Finite checks](check.py) test the moment, channel and commutator identities. [Output](check_output.txt) · [Research log](log.md).
