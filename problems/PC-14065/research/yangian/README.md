# A dyadic lower bound for the signed XXX spin second moment

**Research draft for [PC-14065](https://openrsi.foundation/openrsi-physics/commons/p/PC-014065/).** This is a transport obstruction, not a derivation of a hydrodynamic profile. I adapt the bilocal charge, independent smoothing of its two legs, high-moment estimate and dyadic doubling in [Toru Tanaka (submitter), 2612.04305v1, §§2–3](https://hexagonmath.org/pdf/2612.04305v1). That manuscript gives a bound for the **positive part** of the spatial second moment. Here the test is paired directly with the translation-invariant current, using the norm of its primitive to estimate the smoothed legs. This gives a **signed** bound. The method depends on the nearest-neighbor XXX contact cancellation and a bounded perturbation in the momentum fiber. All estimates below are at infinite temperature and zero background field.

## Statement

On the infinite spin-half chain let $S^a=\sigma^a/2$ and $H=\sum_i S_i\cdot S_{i+1}$. Write $U_t B=\exp(itH)B\exp(-itH)$ with thermodynamic dynamics, $\omega$ for normalized product trace, and $C(x,t)=\omega(S^z_0 U_t S^z_x)/\chi$, $\chi=1/4$. Define $J_i^a=(S_i\times S_{i+1})^a$ with cyclic axes. Use $(A,B)_k=\sum_x e^{-ikx}\omega(A^\dagger\tau_x B)$ on centered densities, where $\tau_x$ shifts to the right. Write $j$ for $J_0^z$, $L_k$ for the self-adjoint commutator in this fiber, $Y_k(t)=\int_0^t e^{iv L_k}j\,dv$, $X(t)=\|Y_0(t)\|_0$ and $m_0(s)=(j,s^2(s^2+L_0^2)^{-1}j)_0$.

Set $\gamma=(3-\sqrt3)/2$, $\delta=(1-\gamma)/(4-2\gamma)$. For some $c>0$ and every sufficiently large horizon $R$, there is a **dyadic** time $T$ in $[R^{1/3},R]$ with

$$
 \chi\sum_x x^2 C(x,T)= X(T)^2
 \ge c\,T^{3-\sqrt3}(\log T)^{-2\delta},\qquad
 m_0(1/T)\ge (c/8)\,T^{1-\sqrt3}(\log T)^{-2\delta}.
 \tag{1}
$$

Here $2\delta=2-\sqrt3$. No sign assumption is made on the two-point function. Neither an every-time estimate nor a bound with the anticipated exponent $4/3$ is asserted. This does not identify the current through a single cut.

## Preliminary facts

The Fourier representatives of translation classes of nonempty Pauli words anchored at their first nonidentity letter form an orthonormal basis. Dynamics preserve the fiber inner product by translation invariance and traciality. We use the standard finite-range Lieb–Robinson localization estimate for local spin dynamics, namely an operator initially supported on a bond or site can be approximated by its trace conditional expectation on a radius-$r$ enlargement with operator norm error at most $C e^{v|t|-c r}$, where $v,c>0$ are independent of position. See [Nachtergaele and Sims, overview](https://arxiv.org/abs/1004.2086). Thus all fixed-time spin correlations above have summable spatial moments of every order. A centered operator supported on $r$ sites in an interval has fiber norm at most $\sqrt{2r}\,\|B\|_{2,\omega}$ by disjoint independence and Cauchy–Schwarz. Exponentially localized operators can therefore be approximated by telescoping their conditional expectations in increasing intervals, also in fiber norm. This justifies passage from tracial dynamics to a strongly continuous unitary group in each fiber. On finite words its generator is the commutator by differentiation with the same localization bound. The finite words are a core by the analytic vector theorem: on spans of lengths at most $r$ the row and column sums of absolute commutator coefficients are $O(r+1)$, and the length increases by at most one. Hence the $n$th power is bounded there by $C^n(r+n)!/r!$.

In this common basis $\|L_k-L_0\|\le3|k|$ for $|k|\le\pi$. Indeed a Pauli commutator term changes the left endpoint only on one of the two incident bonds, and only by one site since one anticommuting letter remains nonidentity. At most six terms of modulus $1/2$ acquire a phase difference, per column and by symmetry per row. Duhamel's formula for the forced equation gives

$$
 \|Y_k(u)\|_k\le X(u)+3|k|\int_0^u X(v)\,dv.
 \tag{2}
$$

By rotation this holds for each spin component. Integrating $\dot S_i^a=J_{i-1}^a-J_i^a$ and squaring in a fiber gives $4\sin^2(k/2)\|Y_k(t)\|_k^2=2\chi(1-\sum_x e^{-ikx}C(x,t))$ by reflection. Taking $k\to0$ proves the equality of (1). Spectral calculus gives $X(T)^2\le8 T^2 m_0(1/T)$ from $|\int_0^T e^{iv\lambda}dv|^2\le\min(T^2,4/\lambda^2)$.

## Compact Yangian difference

Write $P_i=S_i^x$, $Q_i=S_i^y$, and $A\circ B=(AB+BA)/2$. For an integer $l\ge2$ smooth any field by $\bar B_i=\sum_a w_a B_{i+a}$, where $w$ is the convolution of two uniform probabilities on $\{0,\ldots,l-1\}$. Thus $\|w\|_2\le l^{-1/2}$, $\|\nabla w\|_2\le 2l^{-3/2}$. Define a finite zero-momentum density

$$
 A_l=\sum_r a_r P_0\circ Q_r,\quad
 a_r=\operatorname{sgn}(r)-\sum_{a,b}w_a w_b\operatorname{sgn}(r+a-b).
$$

Here $\operatorname{sgn}(0)=0$. The coefficients vanish beyond $2l$, are odd, and $a_1=1-O(1/l)$. Hence $\|A_l\|_0\le C\sqrt l$ by Pauli orthogonality, while $(j,A_l)_0=a_1/8$.

Let $B_i^a(t)=\int_0^t U_v J_i^a\,dv$. The exact increment of $A_l$ in the zero fiber is

$$
 (U_t-1)A_l
 = \bar B_0^x(t)\circ U_t(\bar Q_0+\bar Q_1)
 -(\bar P_0+\bar P_1)\circ\bar B_0^y(t).
 \tag{3}
$$

Here and in products the factors are actual operators before passing to the fiber. To verify (3), for a finitely supported kernel $f(r)$ differentiate $\sum_r f(r) P_0\circ Q_r$. The result in the zero fiber, after translating the first current to the origin in the first sum, is

$$
 -\sum_r Df(r)\,J_0^x\circ Q_r
 +\sum_r Df(r+1)\,P_0\circ J_r^y,\qquad Df(r)=f(r)-f(r-1).
$$

For $f=a$ one has $Df=(\delta_0+\delta_1)-(\delta_0+\delta_1)*w*\widetilde w$ with $\widetilde w_a=w_{-a}$. The unsmoothed terms vanish because $J_0^x\circ(Q_0+Q_1)=(S^z_1-S^z_0)/4$, and $(P_0+P_1)\circ J_0^y=(S^z_0-S^z_1)/4$ are both gradients. The others give $\bar J_0^x\circ(\bar Q_0+\bar Q_1)-(\bar P_0+\bar P_1)\circ\bar J_0^y$. Differentiate the right side of (3). Relative to the evolution of this last expression the excess terms are

$$
 \bar B_0^x(t)\circ U_t(\bar J_{-1}^y-\bar J_1^y)
 +(\bar B_{-1}^x(t)-\bar B_1^x(t))\circ U_t\bar J_0^y ,
$$

which cancel by translation. Both sides start at zero. All products have zero mean by spin rotations. Thus (3) requires no infinite nonnormalizable charge.

## Time, support and high moments

Suppose towards contradiction that $X(t)=o(t^\gamma(\log t)^{-\delta})$ along dyadic times. This also holds for all positive real times tending to infinity. Indeed $X$ is subadditive, one can sum over the binary expansion above a fixed threshold, and the bounded residual time has bounded norm. The powers with the logarithmic correction form a geometric sum up to a constant. Put $F(t)=t^\gamma(\log(2t))^{-\delta}$ for $t\ge1$. Equations (2) and Parseval yield for $1\le t\le l$

$$
 \|\bar B_0^a(t)\|_{2,\omega}
 \le \|w\|_2 X(t)+ C\|\nabla w\|_2\int_0^t X(v)\,dv
 \le C l^{-1/2} F(t).
 \tag{4}
$$

The last estimate is $o(l^{-1/2} F(l))$ at $t=l$. Parseval applies to the ordinary tracial norm, with spectral factor $|\widehat w(k)|^2$ and $|k|\le(\pi/2)|1-e^{ik}|$.

The smoothed spin sum $Z=\bar Q_0+\bar Q_1$ (or the analogous $P$) is a weighted sum of commuting independent centered two-valued variables with total squared weights at most $4/l$. Its tracial distribution satisfies $\omega(1_{|Z|>b})\le 2e^{-c l b^2}$ by the exponential moment bound for independent signs. The same holds after any time evolution. For $b=C_*\sqrt{\log(2l)/l}$ with $C_*$ sufficiently large, split $Z$ by this spectral projection. Since $\|\bar B_0^a(t)\|_\infty\le C t$ and $\|Z\|_\infty\le1$, either order of multiplication has tracial norm bounded by $b\|\bar B_0^a(t)\|_{2,\omega}+O(l^{-6})$. This bound uses no independence at different times.

For $t\le l$ each product in (3) is supported up to exponentially small tails in an interval of length $C l$. More precisely approximate each evolved bond or spin on a common interval extending $R$ beyond the initial smoothed support. Each product error in operator norm is at most $C(1+l)e^{vl-cR}$. Center the approximations and telescope over $R\ge C_*' l$ to bound the residual fiber norm by $O(l^{-5})$. Use the interval-to-fiber estimate on the first approximation. We obtain for $1\le t\le l$

$$
 D_l(t):=\|(U_t-1)A_l\|_0
 \le C\sqrt{\log(2l)/l}\,F(t),
 \qquad D_l(l)=o(\sqrt{\log(2l)/l}\,F(l)).
 \tag{5}
$$

For $0<t\le1$, $D_l(t)\le Ct/\sqrt l$. Indeed the differentiated formula after (3) is a finite sum of at most $Cl$ translated Pauli products with coefficients $O(1/l)$ and bounded multiplicities apart from contact positions, of which there are only finitely many. For dyadic $t\ge l$ and dyadic $l$, unitarity gives $D_l(t)\le(t/l)D_l(l)$.

## Dyadic obstruction

Set $b(t)=(Y_0(t),A_l)_0/t$. Since $Y_0(2t)=Y_0(t)+U_tY_0(t)$,

$$
 |b(2t)-b(t)|\le X(t)D_l(t)/(2t).
$$

The limit at zero is $(j,A_l)_0$. Sum over all dyadic times below $T$ with $l$ and $T$ dyadic and $T>l$. For $t<1$ the sum costs $O(l^{-1/2})$. From $1$ to $l$ the sum is bounded by $C\sqrt{\log(2l)/l}\sum_{t\le l}F(t)^2/t=o(1)$ because $2\gamma<3/2$. For $l\le t<T$ it is at most

$$
 C D_l(l) F(T)/l
 =o\left(l^{\gamma-3/2}(\log(2l))^{1/2-\delta}
 T^\gamma(\log(2T))^{-\delta}\right).
$$

The terminal value $|b(T)|$ is $o(\sqrt l\, T^{\gamma-1}(\log(2T))^{-\delta})$. Choose $l$ within a factor two of $T^{2(1-\gamma)}(\log(2T))^{2\delta}$. The powers of $T$ in the last two bounds vanish by $2(1-\gamma)(\gamma-3/2)+\gamma=0$, and the logarithmic powers vanish by $1/2-(5-2\gamma)\delta=0$. This contradicts $(j,A_l)_0\to1/8$, proving (1) for arbitrarily large dyadic times.

## Uniform windows for the witness

Suppose the stated window version fails. Then along horizons $R\to\infty$ the maximum of $X(t)/F(t)$ over dyadic $R^{1/3}\le t\le R$ tends to zero, since the second bound of (1) follows from the first. Call that maximum $\epsilon_R$. Take $T$ to be the largest power of two at most $R$, choose $l$ as above and set $M=R^{1/3}$. For arbitrary real $1\le v\le T$, the binary decomposition stopped below $M$ gives $X(v)\le C(M+\epsilon_R F(v))$. Hence (4) and (5) hold on $[1,l]$ with $F(t)$ on their right sides replaced by $M+\epsilon_R F(t)$. In particular the little-oh bound for $D_l(l)$ survives since $M=o(F(l))$.

For dyadic $t<M$ use $X(t)\le Ct$ and $D_l(t)\le Ct/\sqrt l$ from the generator bound, valid for all times. This part costs $O(M/\sqrt l)=o(1)$ because $1/3<1-\gamma$. On the dyadic range $M\le t\le l$, $X(t)\le\epsilon_R F(t)$, so the extra summand from $M$ in the bound for $D_l(t)$ costs at most
$$
 C\sqrt{\log(2l)/l}\, M\sum_{M\le t\le l,\ t\ \mathrm{dyadic}} F(t)/t
 \le C\sqrt{\log(2l)/l}\,M^\gamma=o(1).
$$
The other contributions are unchanged and the contradiction follows for every sufficiently large window.
