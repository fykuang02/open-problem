# How many Peter–Weyl label vectors must a compression retain?

Consider the periodic defining $SU(2)$ Wilson model with exponent $10\sum_p\operatorname{Tr} U_p$, normalized Haar measure, and all periods at least four. Let $E$ be the number of positive spatial links, equal to the number of spatial plaquettes. Use the [Gram convention of Titov, #6372, §1](https://github.com/DTitovAI/physics-commons-research/blob/e79f0661ae9628f087674e4b912f6f73c98f2ffb/pc-141-ym-r11-split-cutoff/proof.md). On the gauge-invariant subspace write $B=K^{1/2} W K^{1/2}$ with product convolution $K$ by $k(g)=e^{10\operatorname{Tr}g}$ and the spatial Wilson multiplier $W$. Write $\lambda_0$ for its top eigenvalue and $\Omega$ for its unit vacuum. The one-link labels $j=0,1,\dots$ index spins $j/2$.

**Claim.** For any subspace supported on $m$ distinct joint parity patterns of the $E$ labels, its orthogonal projection $P$ satisfies

$$
 \|P\Omega\|^2\le \|PBP\|/\lambda_0\le m e^{-0.0804E}.              \tag{1}
$$

This applies to an arbitrary selection of $m$ link-label vectors, with all multiplicities and intertwiners allowed. Retaining any fixed positive fraction of the leading eigenvalue thus requires exponentially many label vectors. The restriction to these sectors matters, since an unrestricted one-dimensional projection could retain the vacuum. The estimate does not give a uniform gap.

## 1. Reduction to a positive deformation

Let $P_\pi$ prescribe one parity on each link and $P_+$ prescribe all even. The kernel of $K P_\pi$ on the full link space has factors $(k(g)\pm k(-g))/2$. Its absolute value is bounded by the kernel of $K P_+$. Taking the modulus of a physical test vector preserves gauge invariance. Thus

$$
 \|P_\pi B P_\pi\|
   =\|W^{1/2}K P_\pi W^{1/2}\|
   \le \|P_+ B P_+\|.
$$

For projections in (1) use $\|PBP\|=\|B^{1/2}P B^{1/2}\|$, $P\preceq\sum_\pi P_\pi$ over the selected patterns, and $B\succeq\lambda_0|\Omega\rangle\langle\Omega|$. It suffices to treat $P_+$.

For $0\le s\le1$, let $D_s$ multiply a label vector with $n$ odd entries by $s^n$, with $D_0=P_+$. Then $K_s=K D_s$ has strictly positive factors
$k_s(g)=((1+s)k(g)+(1-s)k(-g))/2$
and nonnegative spectrum. At temporal period $M\ge4$ put

$$
 C=K_s^{1/2},\quad B_s=CWC,\quad Z_s=\operatorname{Tr} B_s^M,\quad
 A=Z_s^{-1} W^{1/2}(W^{1/2} K_s W^{1/2})^{M-1}W^{1/2}.
$$

The trace is physical. Then $\rho_s=B_s^M/Z_s=C A C$, and $A$ is positive as an operator and has a nonnegative kernel. To represent the latter on the full space insert the commuting gauge projection, an average over site transformations. All these traces are finite by the summable dimension-weighted character coefficients and bounded spatial factors. The usual temporal gauge integration gives the periodic law with $k_s$ on all temporal faces and $k$ on spatial ones.

For the odd projection $Q_e$ at link $e$ let $\bar p=E^{-1}\sum_e\operatorname{Tr}(\rho_s Q_e)$. Cyclic differentiation of $B_s=D_s^{1/2} B D_s^{1/2}$ gives

$$
 \frac{d}{ds}\log Z_s = M E\,\bar p/s,\qquad 0<s\le1 .        \tag{2}
$$

For every spatial plaquette $p$, putting $f=\operatorname{Tr}U_p$ and $u=I_2(20)/I_1(20)$, the deformed expectation satisfies

$$
                 \operatorname{Tr}(A M_f K_s)=\mathbb E_s f\ge 2u,  \tag{3}
$$

where $M_f$ denotes multiplication. Use the [one-face comparison of #4736, §7.2](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-D11/proof.md#L395-L437) with one spatial axis of $p$ as transfer direction. All kinetic factors have nonnegative spectrum and the step is translation invariant along this axis. Vary only the marked face coupling to $b'$, dividing its weight by its scalar integral $I_1(2b')/b'$. The eigenvalues $I_{j+1}(2b')/I_1(2b')$ are nondecreasing. Indeed consecutive ratios $I_{\nu+1}(x)/I_\nu(x)$ are means of $t$ under densities proportional to $e^{xt}(1-t^2)^{\nu-1/2}$ on $[-1,1]$, with derivative a variance. This identity follows by integrating the exponential series. Tensoring, gauge compression and sandwiching preserve order, as does tracing against the remaining power of the original positive transfer. The logarithmic derivative at $10$ gives (3).

## 2. Two bounded operators at a plaquette

We use the Gaussian factorization in [Jinchen He, #15427, current.md §3](https://github.com/Greyyy-HJC/physics-commons/blob/fc245af977ec00f3e57d6bb939800927e6f4fb9f/solutions/Greyyy-HJC/PC-141/R11/flux/current.md) and its [inverse-moment argument](https://github.com/Greyyy-HJC/physics-commons/blob/fc245af977ec00f3e57d6bb939800927e6f4fb9f/solutions/Greyyy-HJC/PC-141/R11/flux/inverse.md). The point here is that estimates for the ordinary kernel survive the parity deformation. Set

$$
 a=\tfrac14[(6/5)^4+3]=1.2684 .
$$

On the full slice there are bounded operators $U,V$ satisfying

$$
 K^{1/2}U=M_f K,\qquad V=K^{1/2}M_f .
$$

For $X=U D_s^{1/2}$, $Y=V D_s^{1/2}$ we claim

$$
      \operatorname{Tr}(A X^*X)\le4a,\qquad
      \operatorname{Tr}(A Y^*Y)\le4.                             \tag{4}
$$

Identify the links with unit quaternions. Thus $k(vv'^{-1})=e^{20v\cdot v'}$. Factor $K=G G^*$ with $G(v,w)$ a positive constant times the product of $e^{-20|v_e-w_e|^2}$ over all links, with Lebesgue measure on the auxiliary four-vectors $w_e$. Completing the square shows that under the normalized product $G(v,w)G(v',w)$ one has $2w-v=v'+\zeta$ and $2w-v'=v+\zeta$, with independent centered Gaussian vectors of covariance $I_4/20$ on different links.

Extend $f$ multilinearly as twice the scalar part of the four-quaternion product, using quaternion conjugation for reverse traversal. The Hilbert–Schmidt kernel $H(v,w)=G(v,w) f(2w-v)$ then satisfies $G H^*=M_f K$ by independence and unbiasedness. In the polar factorization $G=K^{1/2}J$ take $U=J H^*$. Thus $U^*U\preceq H H^*$ since $J$ is a contraction. Also $K^{1/2}$ is injective because every convolution eigenvalue $I_{j+1}(20)/10$ is positive. Its defining identity therefore shows that $U$ preserves gauge invariance and flips parity on exactly the four boundary links of $p$, just as $V$ does.

The pointwise bound $|(H H^*)(v,v')|\le4a K(v,v')$ follows by Cauchy–Schwarz over the shared noise. To see the constant, let $R_q$ act on imaginary quaternions by $x\mapsto q x\bar q$. Direct multiplication gives
$4(\Re q)^2=|q|^2+\operatorname{tr} R_q$ and $R_{q q'}=R_q R_{q'}$. For one noisy unit quaternion, $\mathbb E|v+\zeta|^2=6/5$ and $\mathbb E R_{v+\zeta}=R_v$, since the four coordinate variances are equal and their quadratic contributions cancel. The same holds upon conjugation. Independence along the four links now gives $\mathbb E f(v+\zeta)^2\le(6/5)^4+3$. For $V$ the kernel of $V^*V=M_f K M_f$ is bounded in modulus by $4K$.

The operator $D_s^{1/2}=D_{\sqrt s}$ averages independent central sign flips with nonnegative probabilities. Sandwiching the two kernel bounds by it replaces $K$ on the right by $K_s$. In the first comparison use the **operator** inequality $X^*X\preceq D_{\sqrt s} H H^*D_{\sqrt s}$ before using the **pointwise** estimate on the latter. The positive operator $A$ preserves the first comparison under trace, and its nonnegative kernel preserves the second. Since $\operatorname{Tr}(A K_s)=1$, this proves (4).

## 3. Counting odd labels

Let $F_k$ project onto exactly $k$ odd labels on the four links of $p$. Define

$$
 p_k=\operatorname{Tr}(A C F_k C),\quad
 a_k=\tfrac14\operatorname{Tr}(A F_k X^*X F_k),\quad
 b_k=\tfrac14\operatorname{Tr}(A F_k Y^*Y F_k).
$$

Both $X$ and $Y$ send $F_k$ into $F_{4-k}$. Consequently $\sum a_k\le a$ and $\sum b_k\le 1$ by (4). The identities

$$
 CX=D_{\sqrt s} M_f K D_{\sqrt s}=(CY)^*,\qquad
 M_f K_s F_k=s^{k-2} C X F_k
$$

follow from the four parity flips, since on these links the two half multipliers contribute $s^{k/2}s^{(4-k)/2}=s^2$ while $K_s$ contributes $s^k$. All other link multipliers commute through $M_f$.

Apply Cauchy–Schwarz for the positive functional $\operatorname{Tr}(A\,\cdot)$ first to $CX F_k=C F_{4-k} X F_k$ and then to its adjoint. The latter equals $C F_k Y F_{4-k}$. Thus

$$
 \tfrac12|\operatorname{Tr}(A C X F_k)|
       \le\min\{\sqrt{p_{4-k} a_k},\sqrt{p_k b_{4-k}}\}.
$$

Use the first estimate for $k=0,1$ and the second for $k=3,4$. For $k=2$ take a convex combination with weights $t,1-t$. By (3) and Cauchy–Schwarz over $k$,

$$
 u\le \sqrt{a(s^{-4}p_4+s^{-2}p_3+t^2p_2)}
       +\sqrt{s^4p_4+s^2p_3+(1-t)^2p_2}.
$$

Squaring by $(x+y)^2\le(1+r)x^2+(1+1/r)y^2$ with $r>0$ and taking $t=1/(1+ar)$ gives

$$
 \begin{aligned}
 u^2s^4&\le H_r(s)\sum_{k=0}^4 k p_k,\\
 H_r(s)&=(1+r)\max\left\{
 \frac{a+s^8/r}{4},\
 \frac{a s^2+s^6/r}{3},\
 \frac{a s^4}{2(1+ar)}\right\}.
 \end{aligned}                                                     \tag{5}
$$

Summing (5) over spatial plaquettes counts each link four times, so
$\bar p\ge u^2 s^4/(4H_r(s))$. The estimate holds for each $r>0$ independently at every $s>0$.

## 4. A rational certificate

Use $n=512$, $v_i=i/n$, and $h_i=\min_{d\in\{2,3,4\}} H_{v_i^d}(v_i)$ for $1\le i\le n$. For each fixed $r$, $H_r(s)$ is nondecreasing in $s$. Use the minimizing $r$ at $v_i$ throughout the interval $(v_{i-1},v_i]$. The [exact check](gaussian.py) gives

$$
 \frac1{ME}\log\frac{Z_1}{Z_0}
  =\int_0^1\frac{\bar p}{s}\,ds
  \ge \frac{u^2}{16}\sum_{i=1}^n \frac{v_i^4-v_{i-1}^4}{h_i}
  > 0.0804 .
$$

The equality uses (2) and continuity at $s=0$. The check bounds $u$ from below by $0.9259$ using the Bessel recurrence for consecutive ratios starting from the interval $[0,1]$, then rounds each positive contribution down on a $10^{-12}$ grid. No discretization of an eigenvalue or of a measure is used. Taking $M$th roots and passing to the limit in the traces of powers of the positive trace-class operators $B_0=P_+ B P_+$ and $B_1=B$ proves (1).

Run `python -I -B gaussian.py` to reproduce the finite comparisons.
