# Ballistic-scale Fourier response through bounded $\kappa^2\tau$

Use [Section 3](solution.md) with the thermodynamic limit taken at fixed parameters and time, followed by $\tau\to\infty$, $\kappa\to0^+$. The claim here concerns the **fitted Inozemtsev model**.

**Result.** For every finite $U\ge0$ there are fixed $\lambda>0$ and $d_U>0$ such that if $\limsup\kappa^2\tau\le U$, then

$$
\limsup\mathrm{Re}\,F(\lambda/\tau,\tau)\le 1-d_U .
$$

In particular a full normalized subballistic collapse as defined in Section 4 requires $\kappa^2\tau\to\infty$. Otherwise there is a bounded subsequence. For the exact optimizer as $\delta\downarrow0$ the necessary condition is $\tau e^{-2c/\delta}\to\infty$. This does not imply that the physical power-law chain follows the reference chain or that a crossover occurs at this time.

## 1. Thermodynamic interpretation for both models

Here is a fixed-time justification for using the spatial Fourier series. Write $f_{ij}\le |i-j|^{-2}$ for either dimensionless exchange, zero on the diagonal. In a finite open box let $C_{ij}(t)$ be the supremum of the operator norm of $[A_i(t),B_j]$ over single-site operators of norm at most one. Put $G_{ik}=f_{ik}+\mathbf1_{i=k}\sum_l f_{il}$. Entrywise, for $t\ge0$,

$$
C(t)\le 2I+\frac32\int_0^t G C(s)\,ds .
$$

Indeed $\dot A_i(t)=i[H_i(t),A_i(t)]$ where $H_i$ sums bonds meeting $i$. In the derivative of $[A_i(t),B_j]$ the commutator with $H_i(t)$ generates an isometric conjugation. The remaining term has norm at most $2\|[H_i(t),B_j]\|_{\rm op}$. Each exchange is a sum of three Pauli products with coefficient $f_{ik}/4$, giving the inequality. Iteration is justified by $C_{ij}\le2$ and uniformly bounded row sums.

For $w(n)=(1+|n|)^{-2}$ one has $G_{ik}\le4w(i-k)$ and $w*w\le8\|w\|_1 w$, by splitting the convolution according to which separation is at least half the total. Iteration thus gives $C_{ij}(t)\le c_t w(i-j)$ with $c_t$ bounded on compact time sets. In a larger box compare to the decoupled dynamics using Duhamel's formula on bonds crossing the old boundary. The difference on $A_i$ is bounded by

$$
c'_t\sum_{x\in\Lambda,\,y\notin\Lambda} f_{xy}w(x-i).
$$

It tends to zero as the distance from $i$ to the boundary tends to infinity, by summability. This also proves continuity in the exchange parameters at fixed time, by uniform approximation by finite boxes.

Averaging conjugations of $A_i(t)$ by the identity and three Pauli matrices at $j$ removes its correlation with $\sigma_j^z$. The difference from the average is bounded by $C_{ij}(t)$. Thus normalized spin correlators are absolutely summable in displacement, uniformly in the box at fixed time. Averaging translates in $F_L$ and then using dominated convergence gives their Fourier series $F$ on the infinite line. At $q=0$, conservation gives $F(0,t)=1$. This argument never exchanges an infinite-time and an infinite-volume limit.

## 2. A current without a taper

Take $q=\lambda/\tau$ and a subsequence with $\kappa^2\tau\to u<\infty$. Put $\eta=u/\lambda$. Use $Q_q$ from Section 3 with $W_{ij}=u_{ij}$, and write

$$
H_r=\kappa+\rho_r,\qquad \rho_r=2\kappa/(e^{2\kappa r}-1)\le1/r .
$$

The estimate $|u_{ij}|\le\min(1,2/(qr))$ makes the constant part square summable for every fixed $q>0$. Remove the left-endpoint phase from the bond coefficients. Those for $K_q$ and for the $\rho$ part of $Q_q$ converge strongly in $\ell^2$ to $1/r$ by domination. The $\kappa$ part tends pointwise to zero with bounded squared norm since

$$
\kappa^2\sum_{r\ge1}\mathrm{sinc}^2(qr/2)\longrightarrow\eta\pi .
$$

This is a Riemann sum with an integrable inverse-square tail. The integral follows by Parseval on the indicator of $[0,1]$, using Fourier phase $e^{izx}$ and total squared transform norm $2\pi$ times the original squared norm. Pointwise convergence and bounded norms imply weak convergence to zero, so all mixed terms with strongly convergent vectors vanish. Hence

$$
\|K_q\|^2,\ \langle K_q,Q_q\rangle\to V=\pi^2/12,\qquad
\|Q_q\|^2\to A=V+\pi\eta/2 .
\tag{C1}
$$

## 3. The derivative including the long tail

We claim

$$
\|\dot Q_q\|^2/q^2\to D_\eta=\pi^4/80+\eta\pi^3/36 .
\tag{C2}
$$

The single-site contribution is unchanged since $f_r H_r\le C/r^3$ for small $\kappa$ by boundedness of $x^3\coth(x)/\sinh^2 x$. For $a=j-i$, $d=k-j$, $s=a+d$, write $U_{ad}=u_{ij}-u_{jk}$, ignoring an overall unit phase. Since $su_{ik}=au_{ij}+du_{jk}$ and the defect vanishes, Section 3 gives

$$
\frac{B_i}{q}=
\left[f_s H_a+\frac{a}{s}f_a\rho_s\right]\frac{U_{ad}}q
+\kappa a f_a\frac{U_{ad}}{qs}.
$$

The expression for $B_k/q$ uses $d$ in place of $a$ in the coefficients with the same $U_{ad}$. Uniformly $|U_{ad}|\le\min(qs/2,2)$. The first part is bounded by $C/(as)$ since $aH_a\le 1+\kappa s$ and $(1+\kappa s)s^2 f_s$ is bounded. Thus it converges strongly to the old limit $-i/(as)$. The second part tends pointwise to zero.

For fixed $a$, putting $z=qs$ yields

$$
q\sum_{d\ge1}\left|\frac{U_{ad}}{qs}\right|^2
\to\int_0^\infty
\left|\frac{1-(e^{iz}-1)/(iz)}{z}\right|^2dz=\pi/3 .
$$

Indeed the interval averages tend to $1$ and $\int_0^1e^{izx}dx$ on compact $z$ intervals away from zero. The integrand and the mesh values are bounded by $\min(1/4,4/z^2)$, controlling both ends uniformly and bounding the sums independently of $a$. The integral follows by integrating by parts and applying Parseval to $(1-x)\mathbf1_{[0,1]}$. Since $(a f_a)^2\le a^{-2}$, the second part has limiting squared norm $\eta\zeta(2)\pi/3$ and converges weakly to zero. Its inner product with the corresponding $k$ tail tends to zero. To see this, truncate the first tail at bounded $a$ and the second at bounded $d$, with uniformly small discarded squared norms. The intersection is a finite rectangle and the entries there vanish.

The two tails have equal norms by reflection, since interchanging $a,d$ reflects the two averages about the midpoint of the entire interval and preserves $|U_{ad}|$. Consequently in $(B_i,B_j,B_k)/q$ the two tails contribute four copies of this squared norm, as $B_j=-B_i-B_k$. The Pauli factor $1/8$ gives the extra $\eta\pi^3/36$ in (C2). At each fixed $q,\kappa$ the same summable estimates justify the open-box limit before the joint limit.

## 4. Turning moments into an observable gap

Let $P$ be the orthogonal projection in the finite-volume energy matrix basis onto $|\omega|\tau\le\theta$ with $0<\theta<2\pi$. Then $\|(1-P)Q_q\|\le\tau\|\dot Q_q\|/\theta$. By Cauchy–Schwarz,

$$
\|P K_q\|\ge
\frac{[|\langle K_q,Q_q\rangle|-\|K_q\|\tau\|\dot Q_q\|/\theta]_+}{\|Q_q\|}.
$$

The squared norm of the time average of $K_q$ is at least $\mathrm{sinc}^2(\theta/2)\|P K_q\|^2$, since sinc is positive and decreasing on $(0,\pi)$. Equations (C1)–(C2) and continuity of the spin density imply

$$
\liminf(1-\mathrm{Re}\,F(\lambda/\tau,\tau))
\ \ge\ \frac{\lambda^2\,\mathrm{sinc}^2(\theta/2)}{2A}
\left[V-\frac{\sqrt V\,\lambda\sqrt{D_\eta}}{\theta}\right]_+^2 .
\tag{C3}
$$

Take $\theta=\pi$. For any fixed finite $U$, choose $\lambda>0$ sufficiently small that
$\lambda^2\pi^4/80+U\lambda\pi^3/36<\pi^2 V$.
Evaluating the right-hand side at $\eta=U/\lambda$ gives a strictly positive $d_U$ valid on every convergent subsequence with $u\le U$, proving the claim. At $u=0$ the stronger signed bound in Section 3 remains available.
