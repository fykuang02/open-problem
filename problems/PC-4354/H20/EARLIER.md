# H20. Earlier bound using the conditional matrix

This preliminary bound for PC-4354 has a separate [integer certificate](verify.py) and [recorded output](check_output.txt). It has not been formalized in Lean.

**Update.** The [spectral extension](spectral/README.md) strengthens the bound to $U\le0.501$ for $L\ge40$ and $U\le0.510$ for $L\ge52$. The present proof and its checks remain available separately, including the result for $L=16$. See the [review of the original argument](REVIEW.md).

## Statement and relation to prior work

Take the nearest-neighbor square torus of side $L\in4\mathbb N$, volume $V=L^2$ and periodic hopping one. Put
$$
H=-\sum_{\langle x,y\rangle,\sigma}(c^\dagger_{x\sigma}c_{y\sigma}
+c^\dagger_{y\sigma}c_{x\sigma})+U\sum_x n_{x\uparrow}n_{x\downarrow},
\qquad K=\sum_x(-1)^{x_1+x_2}c_{x\downarrow}c_{x\uparrow}.
$$
Each undirected bond appears once. For $N=7V/8$, **every** ground vector at fixed total particle number $N$ is annihilated by $K$ provided $0<U\le U_0$ and $L$ is at least the corresponding entry below.

| Minimum $L$ | 16 | 20 | 24 | 28 | 32 | 36 | 40 | 44 | 48 | 56 | 64 | 80 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $U_0$ | 0.235 | 0.335 | 0.383 | 0.418 | 0.433 | 0.442 | 0.448 | 0.452 | 0.454 | 0.457 | 0.459 | 0.460 |

The vanishing of $K$ on these vectors means minimum pseudospin at fixed particle number. Indeed $[K,K^\dagger]=V-\widehat N$ and the pseudospin projection $(\widehat N-V)/2$ is negative, so a vector killed by the lowering operator has only the lowest allowed spin representation. The claim includes the balanced-sector formulation of [H20](https://openrsi.foundation/openrsi-physics/hubbard-2d/#H20). To see this, the fixed-total ground space is invariant under the total physical spin operators (both the spin-independent hopping and the interaction $Un_x(n_x-1)/2$ commute with them). Every spin multiplet at this even particle number has a vector with zero spin projection. Thus the balanced-sector minimum equals the global fixed-total minimum. This reasoning does not extend to a spin-sector minimum higher than the global minimum.

The [OpenRSI H20 proof](https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824/H20-pseudospin) uses an electron-stability reduction. [Haoyu Sun, #8024](https://github.com/OpenRSI-Foundation/physics-commons/issues/8024) and the [accompanying report](https://github.com/DavetheSlayer/pc-4354-hubbard-2d/blob/954400481071d2ed437e4cccb216c8e62ae80710/h20/REPORT.md) give a pointwise momentum inequality and certify $0.16$, $0.32$, $0.36$ at $L\ge16,24,32$ respectively. We reproduce the necessary reduction and pointwise bound below. We condition on the **entire configuration of one spin species**. A single Hermitian matrix must realize all the other spin's momentum constraints simultaneously. Its distance from a generally non-Hermitian trial matrix improves the density lower bound. An uncertainty inequality controls the size of this improvement. We do not settle the intermediate-coupling regime or the full H20 question.

## 1. It suffices to be stable against addition

Set $H'=H-U\widehat N/2$ and let $F(M)$ be its lowest energy at total number $M$. The identity $[H',K]=0$ follows on each site from the equal shifted energies of an empty and a doubly occupied site. For the hopping part the commutator on each bond has the sum of the two opposite sublattice signs as a factor. If a ground vector at $N$ has a nonzero image under $K$, that image is an eigenvector at $N-2$ with the same shifted energy. Thus $F(N-2)\le F(N)$. Choose $M$ in $\{N-2,N-1\}$ minimizing $F$ on these two numbers. Either choice gives $F(M)\le F(M+1)$.

Take a ground state at $M$, then average over translations and spin exchange. Write its expectation as $\omega$. It satisfies
$$
\nu=\omega(n_{x\uparrow})=\omega(n_{x\downarrow})=M/(2V),\qquad
7/16-1/V\le\nu\le 7/16-1/(2V).
$$
For every one-electron creation operator $a^\dagger$,
$\omega(a[H',a^\dagger])\ge0$ by the sector minimum at $M+1$. All later estimates use only this addition inequality and positivity.

## 2. The conditional matrix and the pointwise bound

Let an overbar on a momentum function denote its sum divided by $V$. Use
$$
T_{kx}=V^{-1/2} e^{-ik\cdot x},\quad c_k=\sum_x T_{kx}c_{x\uparrow},\quad
d_k=\sum_x T_{kx}n_{x\downarrow}c_{x\uparrow},\quad
\varepsilon_k=-2(\cos k_1+\cos k_2).
$$
Put $n_k=\omega(c_k^\dagger c_k)$, $p_k=1-n_k$,
$b_k=\nu n_k-\operatorname{Re}\omega(c_k^\dagger d_k)$, and $G=\nu(1-\nu)$.
The canonical anticommutation relations (CAR) give
$\omega(\{c_k,d_k^\dagger\})=\nu$ and
$\operatorname{Re}\omega(c_k d_k^\dagger)=\nu p_k+b_k$.
Since $[H',c_k^\dagger]=(\varepsilon_k-U/2)c_k^\dagger+U d_k^\dagger$, addition stability gives
$$
b_k\ge(1/2-\nu-\varepsilon_k/U)p_k.
\tag{1}
$$

For $L<128$ set $\ell=7/16-1/L^2$ and $v=7/16-1/(2L^2)$. For $L\ge128$ use $\ell=7/16-1/128^2$ and $v=7/16$. Thus
$$
\ell\le\nu\le v,\qquad g_-=\ell(1-\ell)\le G\le v(1-v)=g.
$$
In each size range take the largest applicable $U_0$ in the table. On $\varepsilon_k\le0$ put $z_k=1/2-v+|\varepsilon_k|/U_0$. There $b_k\ge z_k p_k$ for all $0<U\le U_0$. Set $z_k=0$ on positive energies, where we make no such assertion.

Measure simultaneously all $n_{x\downarrow}$, with outcome $\zeta=(\zeta_x)_x$. For each outcome of positive probability let $\omega_\zeta$ be the conditioned state. The spectral projectors commute with every up-spin operator. Define
$$
A_{k l}=\omega_\zeta(c_k c_l^\dagger),\quad
Z=T\,\mathrm{diag}(\zeta_x-\nu)\,T^\dagger,\quad P_*=\mathrm{diag}(p_k).
$$
By the CAR, $A$ is a Hermitian positive contraction. Translation invariance gives $\mathbb E A=P_*$. Also $\mathbb E Z=0$ and $\mathbb E Z^2=G I$. As $d_k^\dagger-\nu c_k^\dagger$ restricts on each outcome to $\sum_l c_l^\dagger Z_{lk}$,
$$
\operatorname{Re}\mathbb E(AZ)_{kk}=b_k .
$$
Cauchy–Schwarz on row $k$ of $A-P_*$ and column $k$ of $Z$ gives
$$
b_k^2\le G\,\mathbb E[(A-P_*)^2]_{kk}
\le Gp_k(1-p_k).
$$
This recovers the pointwise restriction
$$
n_k\ge\frac{z_k^2}{z_k^2+g}.
\tag{2}
$$
It holds trivially when $p_k=0$ or $\varepsilon_k>0$.

## 3. A joint constraint from Hermiticity

Take any real $h_k\ge0$ supported on $\varepsilon_k\le0$. Write $H_h=\mathrm{diag}(h_k)$, $B=\mathrm{diag}(1-z_k h_k)$ and $m=\overline h$. Then
$$
\frac1V\mathbb E\|A-B-H_h Z\|_{\rm HS}^2
\le \overline{(1-zh)^2+g h^2}-\overline p .
\tag{3}
$$
Indeed, the $A^2$ term is at most $\overline p$, the $B,H_h Z$ cross term averages to zero, and the two remaining cross terms sum to
$-2\overline{(1-zh)p}-2\overline{h b}\le-2\overline p$. For clarity, $\operatorname{Re}\mathrm{Tr}(A H_h Z)=\operatorname{Re}\mathrm{Tr}(H_h A Z)$ by taking the adjoint and using cyclicity. No commutation between the three matrices is assumed. Here $\|X\|_{\rm HS}^2=\mathrm{Tr}(X^\dagger X)$.

The anti-Hermitian part of the matrix on the left is $(ZH_h-H_h Z)/2$. Its squared norm is a lower bound since the Hermitian and anti-Hermitian parts are orthogonal in the real trace inner product. In the site basis $Z$ is diagonal and $H_h$ has kernel
$\widehat h_r=V^{-1}\sum_k h_k e^{ik\cdot r}$. Write $N_j=n_{j\downarrow}$,
$$
C_r=\omega(N_0N_r)-\nu^2,\qquad D_r=G-C_r=\tfrac12\mathbb E(\zeta_0-\zeta_r)^2 .
$$
The lower bound for (3) is exactly
$$
\frac{1}{4V}\sum_{x,y}|\widehat h_{x-y}|^2\mathbb E(\zeta_x-\zeta_y)^2
=\tfrac12\sum_{r\ne0}|\widehat h_r|^2D_r .
$$
For our choice below, $W_h=\overline{h^2}-m^2>0$. Define
$w_0=0$, $w_r=|\widehat h_r|^2/W_h$ for $r\ne0$. Parseval gives $\sum_r w_r=1$, and $w_r=w_{-r}$. If $\sum_r w_rD_r\ge d$, set $\gamma=d/2$ and use (3) to obtain
$$
\nu\ge\overline{2zh-(z^2+g-\gamma)h^2}-\gamma m^2 .
\tag{4}
$$
This step retains the common matrix constraint omitted by separate row estimates.

## 4. Bounding the density covariance

Use the original, unconditioned state throughout this section. Put $a_j=c_{j\downarrow}$,
$\Gamma_{ij}=\omega(a_i^\dagger a_j)$ and
$$
S_1=\sum_{j\ne0}|\Gamma_{0j}|^2=\overline{n^2}-\nu^2.
$$
The equality follows from translation invariance, spin exchange and Parseval. By (2),
$$
0\le G-S_1=\nu-\overline{n^2}\le v-\overline{P(z)}\le\tau,
\qquad P(z)=\frac{z^4}{(z^2+g)^2}.
\tag{5}
$$
Here $\tau$ will use a certified lower bound on the average.

For nonnegative weights $q_j$ with $q_0=0$, put $F_q=\sum_j q_j N_j$,
$V_q=\operatorname{Var}_\omega(F_q)$ and $C_q=\sum_j q_j C_j$. No normalization is required. We claim
$$
2\lambda C_q\le\tau+\lambda^2 V_q\quad(\lambda\ge0),
\qquad C_q\le\sqrt{\tau V_q}.
\tag{6}
$$
If $S_1>0$, take $a_\eta=\sum_{j\ne0}\overline{\Gamma_{0j}}a_j/\sqrt{S_1}$, and
$Y=i(a_0^\dagger a_\eta-a_\eta^\dagger a_0)$. The two modes are orthonormal and $Y^2$ projects onto their singly occupied subspace. For $X=N_0-\lambda F_q$ the commutator satisfies
$$
\tfrac12|\omega([X,Y])|
=\sum_{j\ne0}(1+\lambda q_j)|\Gamma_{0j}|^2/\sqrt{S_1}\ge\sqrt{S_1}.
$$
Cauchy–Schwarz for the centered operators and $\operatorname{Var}_\omega(Y)\le1$ give $\operatorname{Var}_\omega(X)\ge S_1$, also trivial for $S_1=0$. Expand this variance and use (5). Minimizing over $\lambda>0$ yields (6), with the limiting case when $V_q=0$.

For $L<28$ use $V_w\le G\le g$ by convexity of the squared norm of centered variables. For larger sizes Section 5 will show that $\alpha=\sum_j w_j^2\le\alpha_*$, where $\alpha_*=1/4$ at $L=28$ and $\alpha_*=0.1762$ for $L\ge32$. Set
$q=w*w-\alpha\delta_0$, using ordinary convolution on the torus with no volume factor. Symmetry of $w$ gives nonnegative weights vanishing at zero and $C_q=V_w-\alpha G$. Further,
$$
V_q\le(1-2\alpha)V_w+\alpha^2G .
$$
Indeed the translation invariant covariance matrix $(C_{i-j})$ is positive semidefinite. In its Fourier basis the multipliers of convolution by $w$ are real numbers $y\in[-1,1]$. Apply $(y^2-\alpha)^2\le(1-2\alpha)y^2+\alpha^2$ to each nonnegative spectral weight in the variance, using that their sum is $G$.

Take $\lambda=3/4$ in (6). We conclude
$$
V_w\le B_*=\max_{a\in\{0,\alpha_*\}}
\frac{\tau+(2\lambda a+\lambda^2 a^2)g}
{2\lambda-\lambda^2(1-2a)} .
\tag{7}
$$
The quotient at $\alpha$ is bounded by the larger endpoint value because the numerator is convex and the denominator positive affine. For $L<28$ set $B_*=g$ instead. Applying (6) now to $w$ shows that it suffices to check
$$
g_-\ge d,\qquad (g_{-}-d)^2\ge\tau B_* .
\tag{8}
$$
Indeed $\sum_j w_jD_j=G-C_w\ge g_{-}-\sqrt{\tau B_*}$.

## 5. Choice of multiplier and the size test

Use $d=0.185$ except for $d=0.170$ at $L=20$ and $d=0.165$ at $L=24$. Put $s=0.014$ for $L<28$ and $s=0.020$ otherwise. Set $c=g-d/2>0.153$. On $\varepsilon_k\le0$ let
$$
h_k=H_1(z_k)=\frac{z_k-s}{z_k^2+c},\qquad
R_k=R(z_k)=\frac{(z_k-s)^2}{z_k^2+c}.
$$
Set both to zero elsewhere. Since $z_k\ge1/16>2s$ on the support, $h$ is positive there. The support has fraction $f=(1+a_L)/2$ with $a_L=(2L-2)/L^2$. In fact $k\mapsto k+(\pi,\pi)$ reverses energy, and $\cos k_2=-\cos k_1$ has two solutions except at $k_1=0,\pi$, which contribute one each. Cauchy–Schwarz gives $W_h\ge m^2(1-f)/f>0$.

For $L\ge28$ we justify the bound on $\alpha$ in (7). Signed permutations of the two coordinates preserve $h$, and hence the weights. Every nonzero orbit has at least four elements except those containing only coordinates $0,L/2$. For any exceptional nonzero $r$ choose a coordinate equal to $L/2$. Holding the other momentum coordinate fixed, the Fourier sum in this coordinate is alternating. Its absolute value is at most half the cyclic variation of the samples, by subtracting the sum shifted one place. On each half of the momentum circle the cosine is monotone. On the supported part of this half, $H_1$ first increases then decreases as a function of $z$ (either branch can be absent). The cutoff at positive energy extends the smaller-$z$ end by zeros, so the variation on each half is at most $2\sup H_1$, counting the jump. Hence
$$
|\widehat h_r|\le 2\sup H_1/L\le 1/(L\sqrt c).
$$
The verifier checks
$$
m^2(1-f)/f\ge b/(cL^2),\qquad
b=4\ \text{at }L=28,\quad b=5\ \text{for }L\ge32 .
\tag{9}
$$
It uses a lower bound on $m$ and an upper bound on $f$. Thus each exceptional $w_r$ is at most $1/b$. At $L=28$ this proves $\alpha\le1/4$.

For $L\ge32$ we sharpen the estimate by separating the odd displacements ($r_1+r_2$ odd) from the even ones. Let $\beta$ be the sum of $w_r$ over odd displacements, and $a$ its part on the four nearest neighbors. Write $\delta=1/2-v$ and $h_0^*=H_1(\delta)$ for the value at zero energy. Parseval applied to $h_k$ and $h_{k+(\pi,\pi)}$ gives
$$
\beta=\frac{\overline{h^2}-a_L(h_0^*)^2}{2 W_h}
=\frac12+\frac{m^2-a_L(h_0^*)^2}{2W_h}.
$$
Indeed the two supports overlap only at zero energy. Also
$$
4\widehat h_{(1,0)}
=\overline{(-\varepsilon)h}
=U_0(\overline R-(\delta-s)m).
$$
The first equality uses the four equivalent nearest neighbors and the second uses $R=(z-s)h$ on the support. Thus
$$
a=\frac{4|\widehat h_{(1,0)}|^2}{W_h}
=\kappa(\beta-1/2),\qquad
\kappa=\frac{U_0^2(\overline R-(\delta-s)m)^2}{2(m^2-a_L(h_0^*)^2)} .
$$
The code verifies that the denominator is positive and $0.36\le\kappa\le1$. Explicitly, given lower bounds $r_-\le\overline R$, $m_-\le m$ and upper bounds $m\le m_+$, $f\le f_+$, it checks
$$
\begin{aligned}
l&=r_{-}-(\delta-s)m_+>0,\\
U_0^2 l^2&\ge 2(0.36)m_+^2,\\
U_0^2 f_+^2&\le 2(m_-^2-2(h_0^*)^2/L).
\end{aligned}
$$
These suffice since $R\le1$ on its support and $0\le a_L\le2/L$.

In particular $1/2<\beta\le1$. Every exceptional displacement is even because $4\mid L$. Each nonexceptional even weight is at most $(1-\beta)/4\le1/8$, so every even weight is at most $1/5$. The nearest neighbors contribute $a^2/4$ to $\alpha$. All other odd orbits have at least four elements. Hence
$$
\alpha\le \frac{a^2+(\beta-a)^2}{4}+\frac{1-\beta}{5}.
$$
For fixed $\kappa$ the right side is convex in $\beta$. At $\beta=1/2$ its value is $1/16+1/10$, and at $\beta=1$ it is at most $(0.18^2+0.82^2)/4$ since $\kappa/2\in[0.18,0.5]$. This proves the claimed bound $\alpha\le0.1762$.

Finally $2zh-(z^2+c)h^2=R+2s h$ on the support and both sides vanish elsewhere. By (4), a necessary condition is
$$
v\ge\nu\ge\overline R+2s m-\frac d2m^2.
\tag{10}
$$
After checking (8) and, where required, (9), we obtain a strict contradiction to (10). It suffices to use lower bounds on $\overline P,\overline R$ and the smaller value of the concave quadratic at the endpoints of a certified interval for $m$. The test is uniform in $U\in(0,U_0]$ because (1) is applied only on nonpositive energies.

## 6. Bounding all large sizes

For $J=P,R,H_1$ use the scalar rational formulas on $z\ge1/2-v$, and let $M_L(J)$ be their full momentum mean with argument $1/2-v+|\varepsilon_k|/U_0$. The mean with the positive-energy modes zeroed, as used above, is exactly
$$
\frac{M_L(J)+a_L J(1/2-v)}{2}.
\tag{11}
$$
This counts all zero modes in the nonpositive part. For $L\ge128$ the parameters are common. Write $M_\infty(J)$ for the normalized integral over the two angles. We use
$$
|M_L(J)-M_\infty(J)|\le A_J/L^2,\qquad
(A_P,A_R,A_{H_1})=(160,105,550).
\tag{12}
$$

Here is a derivation. For $z\ge1/16$, $s=0.020$, $g=63/256$ and $c=g-0.0925$, the following bounds hold.

| $J$ | $\sup \lvert J'\rvert$ | Total variation of $J'$ |
|---|---:|---:|
| $P$ | 2.7 | 5.4 |
| $R$ | 1.8 | 3.6 |
| $H_1$ | 6.6 | 26.4 |

* $P'=4gz^3/(z^2+g)^3$ has one peak. For the bound on its height, the derivative of $z^2/(z^2+g)$ is at most $3\sqrt3/(8\sqrt g)$.
* $R'=2(z-s)(c+sz)/(z^2+c)^2$ lies between zero and $3\sqrt3/(8\sqrt c)+s/(2c)<1.8$. The sign of $R''$ is the sign of $c(c-s^2)+6scz-3(c-s^2)z^2-2sz^3$, with only one positive root by the rule of signs.
* $H_1'=(c-z^2+2sz)/(z^2+c)^2$ has magnitude at most $1/c<6.6$ since $z\ge2s$. The sign of $H_1''$ is the sign of $z^3-3sz^2-3cz+sc$. This is negative at $z=s$ and decreases then increases for $z\ge s$, as seen by differentiation. Thus $H_1'$ has at most two monotone pieces on the required interval.

For each fixed $u$ write $F(t)=J(1/16+2|\cos t+\cos u|/U_0)$, with $U_0=0.460$. The inner function has at most four monotone pieces on $[0,2\pi]$. Its derivative has magnitude at most $2/U_0$ and variation at most $16/U_0$, including at most two jumps of magnitude $4/U_0$ each. The product rule for variation gives
$$
\operatorname{TV}(F')\le(8\operatorname{TV}(J')+16\sup|J'|)/U_0.
$$
Over a periodic mesh of width $b=2\pi/L$, the unnormalized trapezoid error is the integral against $dF'$ of the kernel $x(b-x)/2$, with $x$ measured from the left mesh point. This follows by integration by parts twice on each cell, including any interior derivative jumps. The kernel vanishes at the mesh points. Since the periodic measure $dF'$ has total mass zero, subtract $b^2/16$ from the kernel and bound its absolute value by $b^2/16$. After normalization the error is at most $\pi\operatorname{TV}(F')/(8L^2)$. Applying this in both coordinates with the uniform bounds in the table and $\pi<22/7$ proves (12).

Set $L_{\rm ref}=2048$, $L_{\rm tail}=1024$. For every $L\ge L_{\rm tail}$ use the bounds on $M_{2048}(J)$ enlarged on each side by $A_J(2048^{-2}+1024^{-2})$. In (11) drop the nonnegative zero-mode correction for a lower bound. For an upper bound add at most $J(1/16)/1024$ to half the full mean. In (9) use $f\le1/2+1/1024$ and the right side at $L=1024$.

## 7. Exact certificate

Run from this directory with Python 3.10 or later.

~~~text
python -I -B -S verify.py
~~~

The [verifier](verify.py) uses integers and rational numbers throughout. The three scales are $W=2^{22}$ for cosines, $D=2^{17}$ for absolute energies and $S=10^{12}$ for function values. The following details specify the rounding and the multiplicities.

1. For $0\le j\le L/2$ replace $\pi$ by $355/113$ in $\cos(\pi j/L)$ and truncate the alternating series after degree 18. This gives a lower bound. Before rounding the error is less than $1/W$, using $(355/113-\pi)/2+(8/5)^{20}/20!$. The verifier checks this with the alternating arctangent bounds in Machin's identity $\pi=16\arctan(1/5)-4\arctan(1/239)$, which follows by the tangent addition formula and the first-quadrant choice for $\pi/4$. Clipping at zero and rounding down in units of $1/W$ gives error at most $2/W$.
2. The absolute energy of labels $(i,j)$ equals $4|\cos(\pi(i+j)/L)\cos(\pi(i-j)/L)|$. The map $(i,j)\mapsto(i+j,i-j)$ modulo $L$ has kernel of size two and image the equal-parity pairs. Fold both coordinates into $[0,L/2]$. Each endpoint has multiplicity one and each interior coordinate multiplicity two, with parity preserved. The code doubles both multiplicities and divides by $2L^2$ to include the kernel. It counts off-diagonal entries twice, correcting the first column for its smaller multiplicity.
3. After multiplication and downward rounding to units $1/D$, the energy error is at most $16/W+1/D$. Both $P$ and $R$ increase for $z\ge1/16$ and are rounded down in units $1/S$. For $H_1$ we bound the error in either direction by
$$
\eta=\frac1S+\frac{16/W+1/D}{U_0 c}
$$
using $|H_1'|\le1/c$ for all the chosen parameters. The separate zero-mode correction in (11) is evaluated at the exact argument, with downward rounding by less than $1/S$.
4. A common denominator for $z$ makes the table entries integer divisions. The code packs three nonnegative integer sums in base $10^{24}$. Each final component before division is at most $4L^2 S<10^{24}$ on the evaluated grids, so unpacking is exact.

The check covers the 252 multiples of four from 16 to 1020 and then all remaining admissible sizes via (12). The last column of [the output](check_output.txt) is the certified lower bound on the right side of (10) minus $v$, rounded down in units of $10^{-12}$. The smallest bound in the finite scan is $16186341/10^{12}$ at $L=44$ and the tail bound is $62301502/10^{12}$. These margins quantify the density contradiction.

For a second check of the grid counting, run `python -I -B -S audit_grid.py`. This [optional audit](audit_grid.py) enumerates the original 93,148,960 momentum pairs across all 252 finite grids and the reference grid. It compares the three exact sums with the folded evaluation. It shares the main script's tables, tests selected entries by direct rational arithmetic and uses no orbit multiplicities in its comparison sum.
