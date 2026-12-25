# A depth-uniform analytic disk for centered optical entropy

[PC-090273](https://openrsi.foundation/openrsi-physics/#commons/p/PC-090273) · Feng-Yuan Kuang

## Result

Use the $L=2d$ alternating independent Haar layers on the open line of $n=4L+4=2k$ modes in the question. Include fresh end phases on idle sites. Let $W$ consist of the top $k$ rows of the circuit $U$, $B$ the upper right block of $UU^T$ and $X=BB^*$. Write $A^\circ=A-\mathbb E A$ for centering a random variable. There exist absolute $r,C>0$ such that
$$
 \sup_{d\ge1,\ |a|\le r}\big\|(\operatorname{Tr}\log(I+aX))^\circ\big\|_{L^2}\le C ,
 \qquad a\in\mathbb C. \tag{1}
$$
Use the analytic branch at zero. In particular, for every $m\ge1$
$$
 \sup_d\|(\operatorname{Tr}X^m)^\circ\|_{L^2}\le C m r^{-m},
\quad
 \sup_d\big\|(2S/a)^\circ-(\operatorname{Tr}X)^\circ\big\|_{L^2}=O(a)
 \quad(a=\sinh^2(2s)\downarrow0). \tag{2}
$$
Cauchy's formula in $L^2$ gives the first estimate, summing the Taylor tail for $a<r/2$ the second. Thus **every** sequence of positive squeezing tending to zero has the same leading centered fluctuation as the linear statistic after normalization. In particular $\operatorname{Var}S\asymp a^2$ for small $a$ and large depths by the nonvanishing variance of $\operatorname{Tr}X$ in the earlier work. This follows also from Theorem B of #2838, cited below, by taking $a=L^{-1}$ there. The estimates concern centering and say nothing about limits of uncentered means.

The fixed positive squeezing question of [Shou et al.](https://arxiv.org/abs/2604.14277) and [#2654](https://github.com/OpenRSI-Foundation/physics-commons/issues/2654) was answered by [#2756](https://github.com/OpenRSI-Foundation/physics-commons/issues/2756) and [#2860](https://github.com/OpenRSI-Foundation/physics-commons/issues/2860). This note extends the transfer in [Zhang and Cui, #2838](https://github.com/OpenRSI-Foundation/physics-commons/issues/2838), Theorem B, which required $a L^{1/6}\to0$. It builds on two specific manuscripts.

* [Qian, revision 23c75da, §§1–5](https://github.com/QingyunQian/OpenProblemHunter/blob/23c75da4b0d21aa6a4d3e5e87db265655430b2d7/problems/PC-090273-optical/proof.md), denoted Q. I use the circuit smoothing bounds of §1, the step estimate and the commutator estimate of §3, and adapt the compression proof to complex weights.
* [Zhang and Cui, revision 5bacab6, §2](https://github.com/DelicateNorman/pc-90273-upper/blob/5bacab64f3d2e97dde5de856c79415833f07ed4e/submission/proof.md), denoted ZC. I adapt their phase interpolation, using the scalar comparison directly at complex weights.

Pointwise variance bounds on the real line alone do not imply (1). The changes needed include replacing the ordered scalar evolution of Q and avoiding positivity and convex optimization for complex weights.

## 1. A complex pair evolution

Take $t^2=\epsilon=a/(1+a)$, with $|t|$ small. Constants in the proof below are uniform on a sufficiently small closed disk. Let $P_j$ average the gate pairs of layer $j$, fixing singletons. The weighted mean of Q has the algebraic form
$$
 M_z(x,y)=b+\epsilon z(x-y)^2/[4(1-\epsilon zb)],\qquad b=(x+y)/2.
$$
Use the same pair equations as Q. Start $p_L$ at the indicator of the first half, take $u_0=p_0$, and on each pair of layer $j$ require
$$
 p_{j-1}=M_{u_j}(p_j^{(1)},p_j^{(2)}),\qquad
 u_j=M_{p_{j-1}}(u_{j-1}^{(1)},u_{j-1}^{(2)}).
$$
The resulting pair values are duplicated, and singletons copy through. The simultaneous boundary conditions have a uniformly bounded small-parameter solution, as follows.

Read a history $v_m$ in the order $p_L,\ldots,p_0=u_0,\ldots,u_L$. Write $A_{b,a}$ for linear averaging from index $a$ through $b$ (the identity for $a=b$). There is at most one repeated matching at the fold, and its square equals itself. Use the norm
$$
 \sup_{0\le m\le2L}
 (\|v_m\|_\infty+\|\nabla v_m\|_1+\sqrt{m+1}\|\nabla v_m\|_\infty).
$$
In a fixed ball the nonlinear correction $F_m$ at the step $m\to m+1$, evaluated on the input and its partner from the trial history, satisfies
$$
 \|F_m\|_1\le C|\epsilon|(m+1)^{-1/2},
 \qquad \|F_m\|_\infty\le C|\epsilon|(m+1)^{-1}.
$$
For trial histories not yet pair-constant use the mean of the partner pair. The same bounds for differences hold multiplied by the distance between trials by factoring the difference of the squares. Denominators stay bounded away from zero.

Use the map
$$
 v_b\longmapsto A_{b,0}p_L+\sum_{m<b}A_{b,m+1} F_m .
$$
The kernel of $l$ linear steps has $\ell^1\to\ell^\infty$ norm $O((l+1)^{-1/2})$. Its output difference has norms $O((l+1)^{-1/2})$ on both $\ell^1,\ell^\infty$ and $O((l+1)^{-1})$ from $\ell^1$ to $\ell^\infty$ by Q §1. The linear image of the step has bounded history norm by monotonicity and kernel smoothing. The forcing sum has supremum and variation $O(|\epsilon|)$ since $\sum_{m<b}[(m+1)(b-m)]^{-1/2}=O(1)$. For its gradient in supremum norm split at $b/2$, using the $\ell^1\to\ell^\infty$ gradient bound early and the $\ell^\infty$ gradient bound late. This gives $O(|\epsilon|/\sqrt{b+1})$. Taking twice the linear bound as radius yields a contraction for small $|\epsilon|$. This works without any ordering on the complex plane.

Put $R=\sqrt L$, $d_j=1-\epsilon u_j$, $q_j=p_j/(1-\epsilon u_jp_j)$. In particular
$$
 \|d_j-1\|_\infty\lesssim|\epsilon|,\quad
 \|\nabla d_j\|_p\lesssim|\epsilon| R^{1/p-1}\ (1\le p\le\infty),
 \quad\|\nabla q_j\|_2\lesssim1 .
$$
For $m=P_jd_{j-1},\ e=d_{j-1}-m,\ h=P_jq_j$ the same rational identities as in Q give
$$
 d_j=m-\frac{e^2p_{j-1}}{1-(1-m)p_{j-1}}=m-e^2h+O(e^4),\quad
 q_{j-1}=\frac h{1+(d_{j-1}-d_j)h}=h-eh^2+O(|e|^3).
 \tag{3}
$$
Indeed $h=p_{j-1}/(1-\epsilon u_jp_{j-1})$ by the mean formula. Powers here are ordinary powers, with no complex conjugation. Boundary values are $q_L=p_L/d_L$ and $q_0=p_0/(1-\epsilon p_0^2)$.

## 2. Complex compressions

Let $W_j$ be the top $k$ rows of the suffix after layer $j$, $D_j=\operatorname{diag} d_j$, $K_j=W_j^*(W_jD_jW_j^*)^{-1}W_j$. Every inverse has norm at most two by closeness to identity. We need
$$
 N_0=\sum_{i\ne l}|(K_0)_{il}|^4+\|\operatorname{diag}K_0-q_0\|_2^2,\qquad
 \|N_0\|_{L^2}+\|(\operatorname{Tr}\log(WD_0W^*))^\circ\|_{L^2}\lesssim1 . \tag{4}
$$
Here are details of the extension of Q §§3–5 to matrices which need not be Hermitian.

For a matching write $K^{\rm loc}$ for the diagonal pair blocks with each block's scalar part removed. Then
$$
 \sup_j\big\|\|K_j^{\rm loc}\|_F\big\|_{L^8}\lesssim1,\qquad
 \left\|\sum_{i\ne l}|(K_0)_{il}|^4\right\|_{L^2}\lesssim1 .
$$
Indeed Q §1 (2) for conjugation by $b$ independent layers applies to arbitrary deterministic matrices by splitting into Hermitian parts. The $L^8$ bounds for the local Frobenius norm and off-diagonal entrywise fourth norm are respectively $Cw^{-1/2}\|M\|_{S_2}$ and $Cw^{-1/4}\|M\|_{S_4}$, $w=\sqrt{b+1}$, with $S_p$ Schatten norms. To use this, conjugate $K_{j+b}$ back by the first $b$ gate layers of the suffix, telescoping at $b=0,1,2,4,\ldots,L-j$, capping at the end. The last diagonal $p_L/d_L$ is a step plus a sequence with gradient $O(R^{-1/2})$ in $\ell^2$ and $O(1/R)$ in supremum norm. Apply the step and continuous-diagonal bounds at the beginning of Q §3 to its real and imaginary parts. For successive approximants the difference inside the $b$-layer conjugation is independent of those $b$ layers, and has $L^8(S_p)$ norm at most $Cw R^{1/p-1}$. Indeed the inverse identity bounds it by the difference between $D_{j+b}$ conjugated through the next segment and the new diagonal. Use Q §3's commutator estimate separately on real and imaginary parts. Linear evolution changes a diagonal by at most $Cw\|\nabla d\|_p$ by the heat kernel and telescoping spatial differences. The accumulated nonlinear change is at most $Cw^2 R^{1/p-2}$ by (3). Thus the successive bounds are $C(w/R)^{1-1/p}$ and sum geometrically.

For the scalar part write $Z_j=\operatorname{diag}K_j-q_j$, $B_j=\|Z_j\|_{L^4(\ell^2)}$. Condition on the suffix and write $g$ for the independent layer, $K=K_j$,
$$
 X'=g\operatorname{diag}(e)g^*,\quad H=\operatorname{diag}(h),\quad C'=H\operatorname{diag}(e^2),\quad
 \Delta'=gD_{j-1}g^*-D_j.
$$
Set $\alpha=C_1/R$ so $\|e\|_\infty\le\alpha,\ \|e\|_2\le\sqrt R\,\alpha$. Let $J$ consist of the diagonal blocks of $K-H$, including singletons. Its Frobenius norm in $L^4$ is $O(1+B_j)$ by the local bound and the gradient of $q_j$. The identity $X'HX'=C'$ uses complex squares, exactly as needed. From (3)
$$
 K_{j-1}=g^*Yg,\qquad
 Y=(I+K\Delta')^{-1}K=K-KX'K+K(X'KX'-C')K+O_F(\sqrt R\,\alpha^3).
$$
Take $L$ sufficiently large for the expansion. Finitely many shorter chains are bounded by compactness. In conditional mean $X'KX'-C'$ has Frobenius norm at most $\alpha^2\|J\|_F$ by independence of traceless rotations.

Split $Z_{j-1}-P_j Z_j$ into its conditional mean's pair-constant and pair-antisymmetric parts and a centered noise. Their bounds, respectively, in $L^4(\ell^2)$ are
$$
 C[\alpha^2(1+B_j)+\sqrt R\,\alpha^3],\qquad
 C[\alpha(1+B_j)+\sqrt R\,\alpha^2].
$$
For the first take pair traces before the outer conjugation. The linear random term averages to zero. For the second the zeroth term averages to a scalar. In the linear term on a block only its own rotation survives conditional averaging. Replacing the two diagonal blocks by $H$ costs $C\alpha\|J\|_F$, and the result cancels $-eh^2$ in (3). The quadratic terms cost $O(\sqrt R\,\alpha^2)$.

After $l-1$ further linear averages the centered noise has squared $L^4(\ell^2)$ norm at most
$$
 C[l^{-3/2}(1+n\alpha^2)+l^{-1/2}R\alpha^2].
$$
Indeed resampling block $b$ changes $Y$ by trace norm $O(|e_b|)$ via the inverse identity. The outer conjugation alone changes two diagonals by opposite amounts $O(\|K_{bb}^{\rm loc}\|_F+\alpha)$. Use the heat column norm $O(l^{-1/4})$ and neighboring column difference norm $O(l^{-3/4})$ respectively and sum squared bounds by the Hilbert-space martingale estimate of Q §4 on real and imaginary parts. These squared estimates sum to $O(1)$ also across layers by the same martingale inequality. Pair-antisymmetric drift gains $O(l^{-1/2})$ under averaging by kernel differencing. Therefore, since $Z_L=0$,
$$
 B_i\le C+C\sum_{j>i}[R^{-2}+R^{-1}(j-i)^{-1/2}]B_j.
$$
The coefficient sum is bounded and is below $1/2$ on blocks of $\delta L$ terms for a sufficiently small absolute $\delta$. Backward induction over a bounded number of such blocks gives $\sup B_i=O(1)$.

Finally telescope the compression log determinants, with last value deterministic. The increments are
$$
 \operatorname{Tr}(KX')+\operatorname{Tr}(KC')-\tfrac12\operatorname{Tr}(KX'KX')+O(R\alpha^3).
$$
The trace remainder uses two Frobenius factors and an operator norm, with the diagonal error bounded by $\sum|e_i|^4$. The identity for the log is valid on the branch from zero by continuity and the determinant identity. Linear conditional variance (complex mean square) is bounded by $C\alpha^2\|K^{\rm loc}\|_F^2$. Quadratic conditional variance costs $O(R\alpha^4)$ by single-block changes $O(\alpha|e_b|)$. These centered increments are martingale differences. The conditional drift through second order equals $\tfrac12\operatorname{Tr}(HC')$ up to $O(\alpha^2\|J\|_F^2)$ by expanding the surviving diagonal blocks $H+J$ and using $X'HX'=C'$. The latter error and trace remainders sum to $O(1)$ in $L^2$. This proves (4).

## 3. Complex phase comparison

Append independent uniform phases to the inputs, absorbed in law by the first Haar layer. Let their squares be $e^{i\theta_i}$. Set $C=W\operatorname{diag}(e^{i\theta_i})W^T$. In this realization $X=I-CC^*$. Let $V$ be the realification of $W$ with each complex coordinate represented by a real pair, and $T_i$ the reflection $z\mapsto e^{i\theta_i}\bar z$ on the pair. As in ZC §2,
$$
 \det[V(I+t\bigoplus_i T_i)V^T]=\det(I-t^2 CC^*).
$$
Both sides are polynomials, so this holds at complex $t$.

Along the straight segment $z=0$ to $t$ use scalar functions
$$
 g_i(z)=\frac{2q_{0,i}}{1+\sqrt{1+4z^2 q_{0,i}^2}},\qquad
 b_i(z)=d_{0,i}+z^2g_i(z),\qquad
 b_i'=\frac{2zg_i}{1+z^2g_i^2}.
$$
The square root is near one. Then $g_i(t)=p_{0,i}$, $b_i(t)=1$, and $g_i'=-b_i'g_i^2$, including when $q_{0,i}=0$. Put $D(z)=\bigoplus_i(b_i I_2+zT_i)$ and $G=V^T(VD(z)V^T)^{-1}V$. Deleting a phase means removing only its $zT_i$ term. All inverses, including deletions, have norm bounded by two since $\|D(z)-I\|=O(|t|)$. Use superscripts for deletions. With $A_i=G^i_{ii}$ let
$$
 a_i=\|A_i-g_iI\|_F,\quad x_{ij}=\|G_{ij}\|_F\ (i\ne j),\quad x_{ii}=0,\quad
 N=\sum_i a_i^2+\sum_{ij}x_{ij}^4 .
$$
At zero the complexification of the real-pair coordinates splits $G$ unitarily as $K_0\oplus K_0^T$ because the same **complex scalar** $d_{0,i}$ acts in both copies. Thus each diagonal block is scalar and $x_{ij}^2=|(K_0)_{ij}|^2+|(K_0)_{ji}|^2$, giving $N(0)\le4N_0$.

We justify $\mathbb E_\theta N(z)\lesssim N(0)$ along this segment. This is the forward estimate of ZC §2 with complex symmetric matrices. Here are the norm and cancellation details so that no positivity continuation is assumed. The numbers $p_{ij}=x_{ij}^2$ are symmetric with bounded row sums by transpose symmetry and the inverse norm. Deleting index $l$ changes an external block $ij$ by $O(x_{il}x_{jl})$ and $A_i$ by $O(p_{il})$ by the inverse identity. Incident off-diagonal block norms change by bounded factors. In the derivative acting at site $l$ the external block has derivative
$$
 -G^l_{il}\mathcal W_l(A_l)G^l_{lj},\qquad
 \mathcal W_l(A)=(I+zT_l A)^{-1}(b_l'I+T_l)(I+z A T_l)^{-1}.
$$
For $A_i$ use the same formula after deleting $i$. The function $\mathcal W_l$ is uniformly Lipschitz on the bounded range and $\mathbb E_l\mathcal W_l(g_l I)=0$ by the formula for $b_l'$. The calculation of real derivatives of squared norms takes real parts with conjugates and a common unit direction along the segment. Conditional centering still holds.

For detail, put $f_i=\sum_j p_{ij}^2$, $h_i=a_i+\sqrt{f_i}$. Incident derivatives cost $O(N)$ in sum, using $(A_i-g_iI)'_i=-b_i'(A_i^2-g_i^2I)$. For an external derivative replace the cubic coefficient of the fourth norm by its deleted version. The total cost is bounded by
$$
 C\sum_{ijl}(p_{ij}+p_{il}p_{jl})p_{il}p_{jl}\lesssim N
$$
by bounded row sums, $2p_{il}p_{jl}\le p_{il}^2+p_{jl}^2$ and $\sum f_l^2\lesssim N$. Deleting from a diagonal error coefficient costs $O(\sum p_{il}^2)$. Now subtract the conditionally centered value $\mathcal W_l(g_l I)$, leaving a factor $O(a_l)$ or $O(a_l+p_{il})$ for $A_i$. The coefficients at fixed $l$ are bounded in absolute sum by $C(h_l+\sum_i p_{il}h_i)$, since $\sum_j x_{ij}^3\le C\sqrt{f_i}$ and the preceding deletion errors at fixed $l$ cost $O(f_l)$. The extra $p_{il}$ for diagonals costs $O(\sum p_{il}^2)$ in total. Cauchy–Schwarz and bounded row sums therefore give $|(\mathbb E_\theta N)'|\lesssim\mathbb E_\theta N$ in arc length, proving the estimate.

Write $F(z)=\operatorname{Tr}\log(VD(z)V^T)$. For a phase derivative the trace factor
$\operatorname{Tr}[A_i(I+zT_iA_i)^{-1}z\partial_{\theta_i}T_i]$
vanishes at scalar $A_i=g_iI$ by tracelessness and $T_i^2=I$. Hence circle Poincaré on the product gives
$\mathbb E_\theta|F(t)-\mathbb E_\theta F(t)|^2\lesssim |t|^2 N(0)$.
For the complex derivative along the interpolation the site contribution is
$\operatorname{Tr}[A_i(I+zT_iA_i)^{-1}(b_i'I+T_i)]$.
At the scalar argument it equals $b_i'g_i$, deterministic. Its first variation is the trace against $\mathcal W_i(g_iI)$, centered conditionally on all other phases. The remainder is $O(a_i^2)$ by uniform inverse control. Integrating and using the preceding bound on $\mathbb E_\theta N$ shows that $\mathbb E_\theta F(t)$ differs from $F(0)$ plus a deterministic term by at most $C N_0$. Since $F(0)=2\operatorname{Tr}\log(WD_0W^*)$, (4) bounds both sources of centered fluctuation in $L^2$. Adding $k\log(1+a)$ to $F(t)$ proves (1).

## Checks and limits

Run `python -B -X utf8 check.py` with NumPy. The [record](output.txt) tests the folded pair relations at nonreal parameters, scalar cancellations, the transpose block splitting, the phase determinant and contour extraction through degree five. They are finite identities, independent of the general estimates. I do not obtain a limiting variance or a central limit theorem. [Log](log.md) · [events](trace/events.jsonl).
