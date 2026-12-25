# PC-8538 · A uniform obstruction to end-spin equilibration at large field

[Physics Commons PC-8538](https://openrsi.foundation/openrsi-physics/commons/p/PC-008538/) · Partial result

A sufficiently large static end field gives an **exact conserved binary observable** close in operator norm to the end Pauli. This yields a positive lower bound on the quench discrepancy at *every time*, uniformly in the chain length. The field bound is sufficient and quite conservative.

## Statement

Number sites from the quenched end. Write $Z=Z_1$ for its Pauli matrix, $\Delta=J_z$, and

$$
H_g=H_0+gZ/2,\qquad H_0=\sum_{j=1}^{L-1}h_{j,j+1},\qquad
h=(X\otimes X+Y\otimes Y+\Delta Z_{\rm P}\otimes Z_{\rm P})/4,
$$

where $X,Y,Z_{\rm P}$ in the bond formula denote one-site Pauli matrices. Use $g>0$ by spin flip. Let $\rho_g$ be the Gibbs state at fixed $\beta>0$ and let $Z(t)$ evolve under $H_g$. Set

$$
c=\frac{\sqrt{3+\Delta^2}}2,\qquad x=\beta g/2,\qquad
\delta=\frac{4c}{\sqrt{9g^2-25c^2}}.
$$

For any real anisotropy and $g>5c/3$, for every $L\ge2$,

$$
\begin{aligned}
D_L(t)&=\operatorname{tr}(\rho_0 Z(t)/2)-\operatorname{tr}(\rho_g Z/2),\\
D_L(t)&\ge\frac12\left[\frac{\log\cosh x}{x}-
 \min\left(\frac{x}{2g^2},\frac1g\right)\right]-\delta\min(x,1).
\end{aligned}\tag{1}
$$

For **$g\ge 7\max(1,c)$** this lower bound is strictly positive for all $\beta>0$. Consequently the liminf over length of the infinite-time averaged discrepancy is positive, in the order of limits in the question. At fixed $\Delta,\beta$ the discrepancy is $1/2+O_{\Delta,\beta}(g^{-1})$ as $g\to\infty$, uniformly in length and time. Negative fields reverse its sign.

At $\Delta=0.3,\ \beta=1,\ g=7$ the lower bound is about $0.2120481$. It does **not** reach the benchmark $g=0.6$. The exact thermodynamic value at a fixed finite field, the sharp threshold and the benchmark remain open here.

## 1. A commuting double row

The construction uses the six-vertex double row with diagonal boundary. To make normalizations and finite-length commutation checkable, we give the local cancellation explicitly. Put $u=1/2$, $a=c+\Delta u$ and

$$
R=\begin{pmatrix}a&0&0&0\\0&u&1&0\\0&1&u&0\\0&0&0&a\end{pmatrix},
\qquad K=cI+gZ_{\rm P}.
$$

The first factor is an auxiliary spin. Let $R_j$ act on it and site $j$. Define the Hermitian operator

$$
T=\tfrac12\operatorname{tr}_{\rm aux}
 \left(R_L\cdots R_1 K_{\rm aux}R_1\cdots R_L\right).
$$

With $d=\Delta c+(\Delta^2-1)u$ set $D=\operatorname{diag}(d,c,c,d)$. Direct multiplication using $4c^2=3+\Delta^2$ gives

$$
2[h_{j,j+1},R_{j+1}R_j]=R_{j+1}D_j-D_{j+1}R_j ,
$$

$$
[gZ,R_1K_{\rm aux}R_1]=R_1K_{\rm aux}D_1-D_1K_{\rm aux}R_1.
$$

The bulk commutators telescope to insertions of $D$ at the two ends of each row. For the reverse row use minus the adjoint of the first identity. At site one the second identity cancels the remaining term. At the other end, for any auxiliary matrix $U$ with entries supported away from site $L$,

$$
\operatorname{tr}_{\rm aux}(R_L U D_L-D_L U R_L)=0,
$$

where $D_L$ here denotes the inserted matrix at site $L$. This follows on diagonal auxiliary matrix units by commutation of the diagonal blocks. On the two off-diagonal units the factors multiplying the spin flip are both $d$. Thus $[H_g,T]=0$ exactly. The accompanying script checks the three identities as polynomial identities.

## 2. The sign is close to the boundary spin

In the site-one up/down decomposition, write $T=\begin{pmatrix}A&B\\B^\dagger&-E\end{pmatrix}$. The useful estimate is relative to the diagonal blocks. It remains stable even when the long double row has a large condition number.

First make the same block decomposition $A_0,B_0,-E_0$ of $R_1K_{\rm aux}R_1$ alone. In the auxiliary up/down order its two positive blocks are

$$
A_0=\operatorname{diag}\big((g+c)a^2,(3g+5c)/4\big),\qquad
E_0=\operatorname{diag}\big((3g-5c)/4,(g-c)a^2\big).
$$

Here $a>0$ and $g>5c/3$. The only entry of $B_0$ is $c$ in row two, column one. Thus $\|A_0^{-1/2} B_0 E_0^{-1/2}\|=\delta$, equivalently

$$
\begin{pmatrix}\delta A_0&B_0\\ B_0^\dagger&\delta E_0\end{pmatrix}\succeq0 .
$$

Tensor with the identity on the rest, conjugate by $R_L\cdots R_2$ and take the normalized auxiliary trace. These operations leave the site-one block structure intact and preserve positivity. Both diagonal blocks stay strictly positive since every $R$ is invertible. In particular

$$
|\langle v,Bw\rangle|\le\delta
 \sqrt{\langle v,Av\rangle\langle w,Ew\rangle}. \tag{2}
$$

For clarity, replace $B$ by $sB$, $0\le s\le1$. The Schur complement $-E-s^2B^\dagger A^{-1}B$ stays negative definite. The positive subspace has half the total dimension and is the graph of a map $Y_s$ from the up space to the down space, because no nonzero vector supported only on the latter is positive. The graph depends continuously on $s$, starting at zero. Its invariance gives

$$
sB^\dagger-EY_s=Y_s A+sY_s B Y_s.
$$

Take unit top singular vectors with $Y_sv=k w,\ Y_s^\dagger w=k v$, $k=\|Y_s\|$. Taking the real matrix element between $w,v$ gives

$$
s(1-k^2)\operatorname{Re}\langle v,Bw\rangle
 = k(\langle v,Av\rangle+\langle w,Ew\rangle).
$$

Thus $k$ cannot cross one and (2) implies $k\le\delta/2$. In each singular plane the graph makes angle $\arctan k_i$ with the up space. Therefore the Hermitian involution $Q=\operatorname{sign}(T)$ satisfies

$$
[H_g,Q]=0,\qquad \|Q-Z\|\le 2\|Y_1\|\le\delta.
$$

This proves $\|Z(t)-Z\|\le2\delta$ uniformly even on arbitrarily long time intervals. We only claim norm proximity to a boundary operator. The proof does not require a decay estimate for the spatial tail of $Q$.

## 3. From operator memory to a Gibbs discrepancy

Write $m=-\operatorname{tr}\rho_g Z$ and $\psi(y)=\log\operatorname{tr}\exp(-\beta H_0-yZ)$. Spin reversal gives $\psi'(0)=0$, and $\psi'(x)=m$. For a log partition function affine in a Hermitian perturbation $V$ the second derivative is nonnegative and at most $\|V\|^2$. Indeed the integrated quadratic form is $\int_0^1\operatorname{tr}(\rho^s V\rho^{1-s} V)\,ds$ minus the squared mean. In an eigenbasis of $\rho$ the logarithmic mean of each two weights lies between zero and their arithmetic mean, and the diagonal terms alone cover the squared mean. It follows that

$$
D(\rho_0\Vert\rho_g)=\psi(x)-\psi(0)\le x^2/2,\qquad
\|\rho_0-\rho_g\|_1\le x
$$

by quantum Pinsker with natural logarithms. Since the initial end mean vanishes and the final Gibbs state is stationary,

$$
\left|D_L(t)-m/2\right|
=\tfrac12|\operatorname{tr}(\rho_0-\rho_g)(Z(t)-Z)|
\le \delta\min(x,1).
$$

For the second bound inside the minimum take the trace in $\rho_0$ alone.

To bound $m$, delete just the transverse part $V=(X_1X_2+Y_1Y_2)/4$ of the first bond. Its norm is $1/2$. The two $Z$ blocks of the remaining zero-field Hamiltonian are interchanged by spin flip, hence the change in the reduced log partition function from $0$ to $x$ is exactly $\log\cosh x$. Restoring $V$ increases each log partition function by a quantity in $[0,\min(\beta^2/8,\beta/2)]$. The first derivative at zero coupling vanishes by block diagonality, the preceding curvature bound applies, and the derivative everywhere is bounded by $\beta/2$. Convexity now gives

$$
m\ge[\psi(x)-\psi(0)]/x
\ge\log\cosh(x)/x-\min(x/(2g^2),1/g).
$$

This proves (1). To check positivity for $g\ge7\max(1,c)$ note $\delta\le4/\sqrt{416}$. On $0<x\le1$ use $\log\cosh x\ge x^2\log\cosh 1$, following by integrating the decreasing ratio $\tanh x/x$. On $1\le x\le2$ use $\log\cosh x/x\ge\log\cosh 1$ by convexity. In these ranges (1) divided by $\min(x,1)$ is at least $(\log\cosh 1-1/49)/2-4/\sqrt{416}>0$. For $x\ge2$ it is at least $(\log\cosh(2)/2-1/7)/2-4/\sqrt{416}>0$. Finally $m\le1$ and $\log\cosh x\ge x-\log 2$ give the stated uniform large-field estimate.

## Context and checks

[Reimann and Eidecker-Dunkel](https://arxiv.org/pdf/2604.11392) motivate the comparison and give the interacting benchmark. For the open-boundary transfer-matrix method see [XYZ integrability the easy way, Sec. 3](https://arxiv.org/pdf/2511.04674). [Quasilocal boundary charges from open-chain transfer matrices](https://hexagonmath.org/2612.03091v2) gives related context for boundary modes with modified bonds. The step used here for the field quench is to transport a **relative block bound** through the double row, take its exact sign and compare against the post-quench Gibbs magnetization. No linear response or exchange of large-time and large-volume limits enters (1).

Run `python -B -I check.py` with Python 3, NumPy and SymPy. The [script](check.py) checks the local identities symbolically, constructs the finite transfer operator, tests its sign and diagonalizes the two Hamiltonians separately. Time averaging keeps matrix elements within equal-energy blocks (numerical tolerance $10^{-10}$). The small-system benchmark results in [the output](check_output.txt) are diagnostics only. [Research log](log.md)
