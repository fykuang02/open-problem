# Sharp-time crossover and smooth probes

Take the infinite-temperature trace at half filling with no magnetic field. Use $\mathcal W,M_2,K$ from [the lower estimates](lower.md), $\gamma>0$ from [the upper estimate](upper.md), and define
$$
         D_*=1+U^{-2},\qquad b(t)=t(1+t/D_*)^{-\gamma}.
$$
We give two consequences for the spatial response at individual times.

## 1. Exact criteria for the two endpoints

In any joint limit $0<|U|\to0$, $t\to\infty$,
$$
 \begin{aligned}
        M_2(t)/t^2\to2 &\quad\Longleftrightarrow\quad U^2 t\to0,\\
        M_2(t)/t^2\to0 &\quad\Longleftrightarrow\quad U^2 t\to\infty .
 \end{aligned}                                                      \tag{D1}
$$
In particular for $0<c_1\le U^2t\le c_2<\infty$ the normalized moment stays uniformly away from both endpoints at small enough coupling. The statements do not assert a unique function in this intermediate regime.

The implications from the right follow from (L3) and (U1). For a direct sharp-time lower bound take $R=C_0(1+t+\log(2+|U|))$ in (L11)–(L12). The same disjoint-support argument used in proving (L20) gives
$$
       \Re\langle \alpha_u\mathcal J,Q_R\rangle
                 \ \ge\ 1/4-C |U|t\,e^{-cR}\ \ge\ 1/8
                   \qquad (0\le u\le t)
$$
by taking $C_0$ sufficiently large. Indeed integrate (L12) backwards in time against the initial current. After integration in $u$, (L8) and Cauchy–Schwarz give the useful bound
$$
      \sqrt{M_2(t)}\ge
          \frac{ct}{1+|U|\sqrt{1+t+\log(2+|U|)}}.                \tag{D2}
$$
Hence convergence to zero in (D1) requires $U^2 t\to\infty$. This also gives an order-$\sqrt t$ lower bound on the root width at all late times for any fixed finite coupling.

If $U^2 t\ge\epsilon>0$ on a subsequence, (C1) of [the current expansion](current.md) implies $2-K(y)\ge 2U^2 y/\pi^2$ whenever $y$ is sufficiently large and $0<U^2 y\le\delta$ for sufficiently small absolute $\delta>0$. This uniform formulation follows by contradiction with the joint limit. On any further subsequence with $U^2t\le M<\infty$, take $y/t$ in $[a,2a]$ for $a=\min(1/4,\delta/(2M))$. There is a strictly positive lower bound for $2-K(y)$ on this whole interval. Everywhere else it is nonnegative. The triangular integral in (L8) therefore bounds $2-M_2(t)/t^2$ away from zero. If $U^2t$ escapes to infinity, apply (U1) directly. This proves (D1).

For small coupling and each fixed fraction in $(0,1)$, first and last crossings of that fraction of the free value by $M_2(t)/t^2$ are both of order $U^{-2}$. The **first** such crossing by $K(t)$ is also of this order, by (L3) and the same triangular average. This allows later revivals of $K$.

## 2. Upper bounds on every momentum

Let $I(k,t)$ be the fiber of the integrated cut current from (L7). Then
$$
      \|I(k,t)\|\le C\min(b(t),1/|k|),\qquad |k|\le\pi,           \tag{D3}
$$
where the second entry at zero is infinite. In particular
$$
     0\le1-F_U(k,t)\le C k^2 b(t)^2,\qquad
     A_U(t)\le C\min\{b(t),b(t)^2\}.                              \tag{D4}
$$
Here $F_U$ is the susceptibility-normalized spin or eta response in [the profile calculation](profile.md) and $A_U$ is the common transfer variance in [the two-measurement calculation](transfer.md). This sharpens the upper estimate obtained there from (T3).

Indeed in the proof of (U1) allow the weights to satisfy $f(\mathbf x+u{\bf1})=e^{iku}f(\mathbf x)$. The absolute values of all derivatives are translation invariant, so (U5)–(U7) are unchanged for the product of an invariant three-site kernel with this weight. The arithmetic mean shifts by $u$, preserving the phase. All cancellations through (U18) precede folding the words, and folding now uses the phases of (L4) of modulus one. The disjoint-support and derivative estimates (U19)–(U20) use absolute values with simultaneous shifts allowed. Thus the same construction starting at the one-slot weight $e^{ikx}$ gives the same bound when $|k|R\le1$, since its initial norm is $\sum_{r\ge0}(\rho R|k|)^r/(r!)^2\le C$. At large $t/D_*$ the choice of $R$ at the end of the upper proof is comparable to $b(t)$. At other frequencies use the integrated continuity identity before (L8), giving $C/|k|$. For bounded $t/D_*$ simply use the initial current norm and this same identity. These are (D3) and the first inequality of (D4), extended periodically in the latter case. Integrating the square of (D3) gives the last inequality by Parseval.

In particular whenever $\ell\to\infty$ with $b(t)/\ell\to0$, the profile tested at $x/\ell$ tends to a point mass at zero for Schwartz tests. By Fourier inversion the absolute error is bounded by $C(b(t)/\ell)^2\int p^2|\widehat\varphi(p)|\,dp$ for such a test $\varphi$. This applies on the ballistic scale $\ell=t$ when $t\to\infty$ and $U^2t\to\infty$. It gives no pointwise identification of a peak on the narrower scale.
