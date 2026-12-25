# Appendix. Explicit time windows for the power-law chain

Take $p_r=r^{-2-\delta}$, $\tau=Jt$, and the tracial spin structure factor $F_L$ of Section 3. First let $L\to\infty$, then take any sequence $\tau\to\infty$, $\delta\downarrow0$. The following bounds apply to the **power-law chain itself**.

* If $\limsup\delta\tau\le15$, then $\limsup\limsup_L\operatorname{Re}F_L(2/\tau,\tau)\le1/3$.
* If $\limsup\delta\tau\le48$, then $\limsup\limsup_L\operatorname{Re}F_L(1/(10\tau),\tau)<1$ with a uniform, possibly small gap.

Both exclude a full normalized subballistic profile with controlled tails in the sense of Section 4. These are sufficient windows. They locate neither a crossover nor its cause. The improvement comes from dressing the trial current by a bounded correction and retaining its first-order commutator defect.

## Corrected current

It suffices to consider subsequences $\delta\tau\to v<\infty$. Fix $\lambda>0$ and $q=\lambda/\tau$. In the notation of Section 3 take $W_{ij}=u_{ij}$ and

$$
H_r=1/r+\delta g_r,\qquad g_r=\frac56-\frac{\log r}{2r}.
$$

This trial function was suggested by a least-squares search in the span of $1$ and $(\log r)/r$. The argument only needs the displayed coefficients. Since $|g_r|\le5/6$ and $|u_{ij}|\le\min(1,2/(qr))$, the added term has squared norm $O(\delta^2/q)=o(1)$. Hence $\|Q_q-K_q\|\to0$ and $\|Q_q\|^2\to V=\pi^2/12$.

The derivative norm now satisfies

$$
\lim\lim_{L\to\infty}\tau^2\|\dot Q_q\|^2
=\lambda^2\pi^4/80+v^2 C,\qquad C<0.01404 .
\tag{P1}
$$

For $s=a+d$, define

$$
b_{ad}=-\frac{\log(s/a)}{ads}
+\frac{g_a+g_d}{s^2}+\frac{g_s-g_d}{a^2},
\qquad
C=\frac18\sum_{a,d\ge1}\big[b_{ad}^2+b_{da}^2+(b_{ad}-b_{da})^2\big].
$$

To prove (P1), the additional single-site coefficient divided by $q$ is bounded by a constant times $\sum_r r p_r|\delta g_r u_{i,i+r}|\,|u_{i,i+r}|=o(1)$ by Cauchy–Schwarz. For three sites write $U=u_{ij}-u_{jk}$. Since $su_{ik}=au_{ij}+du_{jk}$, the extra terms in the nondefect part of $B_i/q$ are

$$
\delta g_a p_s U/q,\qquad \delta g_s a p_a U/(qs).
$$

Their squared sums are respectively $O(\delta^2\sum_{s\ge2}s^{-1-2\delta})=O(\delta)$ and $O(\delta^2/q)=o(1)$ by $|U|\le\min(qs/2,2)$. Interchanging $a,d$ handles $B_k$. Thus the part independent of the defect has the same limit as in Section 3.

The exact defect is

$$
D_{ad}=\frac{s^{-\delta}-a^{-\delta}}{ads}
+\delta\big[p_s(g_a+g_d)+p_a(g_s-g_d)\big].
$$

Then $D_{ad}/\delta\to b_{ad}$ in $\ell^2$. Indeed $|g_s-g_d|\le(1+\log s)a/(2ds)$ by integrating $|g'(x)|$ from $d$ to $s$, so for $s\ge3$ both $|D_{ad}/\delta|$ and $|b_{ad}|$ are bounded by

$$
\frac{2\log s}{ads}+\frac5{3s^2}.
\tag{P2}
$$

This bound is square summable as shown below. After removal of the common phase, the new limiting terms in $\tau(B_i,B_j,B_k)$ are $v(b_{ad},b_{da}-b_{ad},-b_{da})$. They are real, whereas the unchanged terms are purely imaginary. Orthogonality of the Pauli strings gives (P1), including the factor $1/8$.

## A spectral lower bound

Define $\Phi(x)=\mathrm{sinc}^2(\sqrt{x}/2)$ for $0\le x\le4\pi^2$ and zero above this interval. It is decreasing in the weak sense and convex. For $y=\sqrt{x}\in(0,2\pi)$,

$$
2y^6\Phi''(x)=h(y)=(y^2-8)\cos y-5y\sin y+8.
$$

Here $h(0)=h'(0)=0$ and $h''(y)=y(\sin y-y\cos y)$. The parenthesis has derivative $y\sin y$, so it changes sign once from positive to negative. Consequently $h$ first increases from zero and is then concave with $h(2\pi)>0$, proving nonnegativity. At the cutoff $\Phi$ and its first derivative vanish.

In finite volume, apply Jensen's inequality to the matrix entries of $Q_q$ in the energy basis, with weights proportional to their absolute squares and argument $\tau^2(E_j-E_k)^2$. The squared norm of its time average is at least $\|Q_q\|^2\Phi(\tau^2\|\dot Q_q\|^2/\|Q_q\|^2)$. The vanishing norm difference allows replacement by $K_q$ on the left. The continuity equation therefore gives

$$
\liminf\liminf_L(1-\operatorname{Re}F_L(\lambda/\tau,\tau))
\ge\frac{\lambda^2 V}{2}\Phi(4\pi^2 R),\qquad
R=\frac{3\lambda^2}{80}+\frac{3v^2 C}{\pi^4}.
$$

For $\lambda=2,\ v\le15$, one has $R<1/4$, hence $\Phi\ge4/\pi^2$. For $\lambda=1/10,\ v\le48$, $R$ stays uniformly below one. Both comparisons use only $\pi>3.14$ and the certified bound on $C$.

## Rational certificate for $C$

The companion program check_power.py uses integer and rational arithmetic. With $N=384$ the contribution from $s\le N$ is bounded above by

$$
\frac{11200737816573253324533}{800000000000000000000000}.
$$

For $B=10^{12}$, each $B\log n$ is approximated from below to within 2. Reduce $n$ by a power of two to $z\in[1,2]$, and use $2\sum_{j=1,3,\ldots,39}t^j/j$ with $t=(z-1)/(z+1)\le1/3$ for both $\log z$ and $\log 2$. The remainder is at most $2t^{41}/(41(1-t^2))$. The resulting integer floor approximating $B b_{ad}$ has absolute error at most 5, since the log errors in its three terms are bounded by $4/(ads)$, $(1/a+1/d)/s^2$, $(1/d+1/s)/a^2$ respectively, plus one unit for flooring. The program adds these allowances before squaring.

For the remaining triangle use $\sum_{a+d=s}(ad)^{-2}\le4\zeta(2)/s^2$ and (P2). The tail is bounded by $3/4$ times the sum of $b_{ad}^2$ there. Squaring (P2) with $(x+y)^2\le2x^2+2y^2$ and comparing decreasing sums to integrals bounds the tail by

$$
\frac34\left[\frac{25}{9N^2}
+\frac{32\zeta(2)}{3N^3}
\left(\log^2 N+\frac23\log N+\frac29\right)\right]
<\frac{203}{7962624}
$$

using $\zeta(2)<2$ and $\log384<6$. Adding the two rational bounds gives $C<351/25000$.
