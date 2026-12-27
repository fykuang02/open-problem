# PC-91023 · Quantitative exit stability and small real-frequency tails for impedance tapers

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091023/) · [Proposed qualitative solution #10111](https://github.com/OpenRSI-Foundation/physics-commons/issues/10111) · [Earlier finite-section study](https://github.com/fykuang02/open-problem/tree/8d1d16e7770af1fa09548c3d7cfb43025fb5b704/problems/PC-91023) · [Log](log.md) · [Checks](check.py) · [Output](check_output.txt)

**Proposed extension, subject to review.** Write $A(a)=a+\frac12\log a+\frac12(1+\log\pi)$. In the exact scattering problem there are absolute constants $C,a_0$ such that for $a\ge a_0$,

$$
 A(a)-C a^{-1/4}(\log a)^{5/4}
 \ \le J(a)\le J_\uparrow(a)\le
 A(a)+C\frac{(\log a)^2}{a} .                                    \tag{1}
$$

Thus, for instance, both errors are $O(a^{-1/5})$. I make no optimality claim for the exponents. There is no section-count or slope-norm bound in (1).

**Provenance.** [Zhang and Cui, #9058](https://github.com/OpenRSI-Foundation/physics-commons/issues/9058) (ZC, [proof §§2–10](https://github.com/DelicateNorman/taper-reflection-constant/blob/e67f3a43783b482229f980eab44dd05ab3eb1a03/proof.tex)) introduced the logarithmic lower bound and the limiting kernel. [Yohtaro Soga's manuscript](https://github.com/gawakkyu0603-bit/physics/blob/ab476f0f61be8d6fe778faa1657a7b34dc7883df/OpenRSI-Physics/physics-commons-pc91023/solution.md) (S, #10111) proposes the sharp monotone asymptotic with an $o(1)$ remainder. I use S's positive deformation in §3 of that manuscript and the stopping method in Appendix A, treating the manuscript as unreviewed. I recall the needed identities to make the dependence checkable. The new estimates use a split of the Cauchy jump density to control geometric asymmetry, retain the mean-exit deficit in the stopping test, and estimate the ordered scattering terms on monotone half-intervals at each frequency. They concern the error terms only. The earlier finite-section study linked above does not give this rate.

## 1. Scattering data and the stopping inequality

For real $p\in L^2(0,1)$ of integral $a$, let $B_p(k)$ be minus entry 21 of the transfer matrix in the question. Flux conservation and unit determinant give $|r(k)|^2=H(|B_p(k)|)$ for $H(v)=v^2/(1+v^2)$. With $F(k)=(B_p(k)+B_p(-k))/2$ we have

$$
 F(0)=\sinh a,\qquad
 I=\tfrac12\int_{\mathbb R} H(F(x))\,dx\le\mathcal J(p).
$$

Indeed the transfer series for $B_p$ (S, §2) sums over odd $j\ge1$ the integrals on $0<s_1<\cdots<s_j<1$ with integrand
$\prod_i p(s_i)\exp(ik[2(s_1-s_2+\cdots+s_j)-1])$,
by iterating the two free propagation equations. The bracket is in $[-1,1]$. Thus $F$ is real on the line, equals $\operatorname{Re}B_p$ there, is bounded by $C_p e^{|\operatorname{Im}k|}$ in the plane, and tends to zero at real infinity by Fourier decay in the last variable and the summable bounds $\|p\|_1^j/j!$.

Use the symmetric Cauchy process $X_t$ with transition density $P_t(x)=t/[\pi(t^2+x^2)]$ and exit times $\tau_E$ from open sets. We recall S, Appendix A.1. For an entire function $P$ positive and bounded away from zero on the line, with $|P(z)|\le C_P e^{|\operatorname{Im}z|}$, let

$$
 d\nu(u)=\tfrac2\pi\sqrt{1-u^2}\,\mathbf1_{[-1,1]}\,du,\quad
 S_0(v)=\int\log|v-u|\,d\nu(u),\quad
 W(z)=\int\log|F(z)-uP(z)|\,d\nu(u).
$$

For real $v$, $S_0$ is 2-Lipschitz and $C_0\le S_0(v)\le C_0+v^2$ where $C_0=-\log2-\tfrac12$. These follow by integrating the real boundary value of $2(z-\sqrt{z^2-1})$, the semicircle transform (substitute $u=\cos\theta$), normalizing at infinity. For any bounded open $E$ containing zero,

$$
 W(0)\le\mathbb E_0\tau_E+\mathbb E_0 W(X_{\tau_E}).                  \tag{2}
$$

For clarity, bounded analytic functions $(F-uP)e^{iz}$ in the upper half-plane give $W(x+ih)\le h+(P_h*W)(x)$ by log subharmonicity and integration in $u$. One may subtract a common upper bound before interchanging the integrals. The real-axis $W$ is bounded and continuous. In a sufficiently thin strip $P$ stays away from zero, and the first two derivatives of $F/P$ are bounded by Cauchy estimates. Real values on the axis and $S_0(z)\ge S_0(\operatorname{Re}z)$ give $W(x+ih)\ge W(x)-O_{p,P}(h^2)$ uniformly in $x$, using also $\log|P(x+ih)|=\log P(x)+O_{P}(h^2)$. Iterate with $h=t/n$ and take $n\to\infty$ first at fixed $p,P$. This makes $t+W(X_t)$ a submartingale. Stopping at $\tau_E\wedge n$ gives (2) by boundedness of $W$ and finite mean exit time (jumps exceeding the diameter suffice). No uniform strip is required when we later vary $P$.

## 2. Quantitative stability of the exit law

Let $D=(-1,1)$. The inputs used also in S, Appendix A.2, are the mean exit time $u_D(x)=\sqrt{1-x^2}$ and density

$$
 \rho_x(y)=\frac{\sqrt{1-x^2}}{\pi |y-x|\sqrt{y^2-1}}\mathbf1_{|y|>1}
 \quad(x\in D)
$$

from [Ryznar, Theorem 1.1](https://arxiv.org/pdf/2503.12272) and [Profeta and Simon, Theorem A(a)](https://arxiv.org/pdf/1501.03926), with the Lévy measure $du/(\pi u^2)$. Write $\rho=\rho_0$. For a bounded open $\Omega$ of length 2, survival from any point is bounded above by that from zero in $D$, at each time. This is the symmetric rearrangement comparison used by ZC and S, see [Bañuelos and Méndez-Hernández, Theorem 1.2](https://arxiv.org/pdf/0907.1598). On dyadic time grids apply the comparison to the site indicators. Survival implies grid occupancy. For $D$ the limiting grid event detects exits by right continuity and the absence of endpoint hits. In particular $\mathbb E_0\tau_\Omega\le1$.

**Sharper stability for symmetric sets.** Suppose $0\in\Omega$, $\Omega=-\Omega$, $|\Omega|=2$, and put
$\eta=1-\mathbb E_0\tau_\Omega$ and $\Delta=|\Omega\triangle D|$. We show
$$
 \eta\ge c_1\Delta^{5/2},\qquad
 \mathbb P_0(\tau_\Omega\ne\tau_D)\le C\eta^{1/5},                      \tag{3}
$$
where both exits use the same path. Symmetry is available for the real part of the transfer even when the taper itself is asymmetric.

### 2.1. Marked jumps and a quantitative rearrangement

Split off from the Cauchy process an independent compound Poisson process of jumps with density per unit time
$$
 k(v)=c(9-v^2)_+,\quad c=1/(162\pi),\quad \lambda=\int k(v)\,dv=36c.
$$
The remaining symmetric process $Y$ has Lévy density $1/(\pi v^2)-k(v)$, which is nonnegative and decreasing on the positive half-line. Indeed its derivative is negative on $(0,3)$ since $c v^4<1/\pi$, and it agrees with the Cauchy density beyond 3. This independent decomposition follows by addition of the characteristic exponents. The law of $Y_t$ has a density for $t>0$, since with probability $e^{-\lambda t}$ there is no marked jump and the original law has a density. Likewise $Y$ avoids endpoints starting in $D$, by the no-mark event on each bounded time interval. Its Lévy measure is already symmetrized, so Theorem 1.2 of Bañuelos and Méndez-Hernández applies to $Y$ with the same comparison process $Y$.

For a bounded open set $O$, let $u_O(x)=\mathbb E_x\tau_O$ for the original Cauchy process, extended by zero off $O$. Define the finite measure
$$
 \mu_O(dx)=\int_0^\infty e^{-\lambda t}
       \mathbb P_0(Y_t\in dx,\ t<\tau_O^Y)\,dt.
$$
Stopping at the first marked jump, or earlier on exit, yields
$$
 u_O(0)=\int\left(1+\int k(x-y)u_O(y)\,dy\right)\mu_O(dx).            \tag{4}
$$
In fact the first term is the expected duration before that stopping time, and the other term averages the remaining lifetime. Conditional on the jump time the preceding $Y$ position has no jump at that deterministic instant. The jump time has a density independent of $Y$ so a tie with $\tau_O^Y$ has probability zero.

We need two comparison facts. For nonnegative bounded even $f$ nonincreasing on $[0,\infty)$,
$$
 \int f\,d\mu_\Omega\le\int f\,d\mu_D.
$$
To see this, approximate survival in $Y$ by grid occupancy as above, testing the last position by $f\mathbf1_\Omega$. Its rearrangement is dominated by $f\mathbf1_D$ by comparing superlevel lengths. Use the finite-grid comparison, pass to the limit on $D$, and integrate in time. Also, for measurable $A\subset\Omega$ and $A^*=(-|A|/2,|A|/2)$,
$$
 \int_A u_\Omega(y)\,dy\le\int_{A^*} u_D(y)\,dy .
$$
Indeed integrate the Cauchy grid test in the starting position against $\mathbf1_A$. Its integrand consists of $\mathbf1_A$ at the start, site indicators $\mathbf1_\Omega$ at later times and the already symmetric decreasing transition densities of differences. Apply the multiple integral rearrangement inequality [Bañuelos and Méndez-Hernández, Theorem 1.5](https://arxiv.org/pdf/0907.1598), then pass to the limit and integrate in time. This second inequality applies to arbitrary measurable sets of starting positions, even touching holes of the domain.

Let $\bar x=\max(-1,\min(x,1))$ and $w(x)=1-\bar x^2$. Clipping is nonexpansive, so $k(x-y)\le c(9-(\bar x-\bar y)^2)$. Since $u_\Omega$ is even, the mixed term cancels after integrating in $y$. Thus
$$
 \int k(x-y)u_\Omega(y)\,dy
 \le c(8-\bar x^2)\int_\Omega u_\Omega + c\int_\Omega w u_\Omega .
$$
The first integral on the right is at most $\int_D u_D$. In the second, use the comparison with $A=\Omega\cap\{w>t\}$ for $0<t<1$ and integrate in $t$. The length of $A$ is at most both $2\sqrt{1-t}$ and $|D\cap\Omega|=2-\Delta/2$. Hence
$$
 \int_\Omega w u_\Omega\le\int_{|y|<1-\Delta/4}w(y)u_D(y)\,dy
 \le\int_D w u_D-\frac{\Delta^{5/2}}{40}.
$$
The missing integral is at least $2\int_0^{\Delta/4}r^{3/2}dr$ because $w u_D=(1-y^2)^{3/2}$ on $D$. If
$$
 f(x)=1+c(8-\bar x^2)\int_D u_D + c\int_D w u_D,
$$
then $f$ is even and nonincreasing for positive $x$, and on $D$ it equals the entire bracket in (4) for $O=D$. Combining the inequalities yields
$$
 u_\Omega(0)\le u_D(0)-c\,\Delta^{5/2}\mu_\Omega(\mathbb R)/40.
$$
When $\eta\le1/2$ we have $\mu_\Omega(\mathbb R)\ge1/(2\sup f)$ by (4) and the same bound on the bracket. Otherwise $\Delta\le4$ suffices. This proves the first assertion of (3).

### 2.2. The time spent after the first exit

It remains to prove the probability estimate in (3). It suffices to take small positive $\eta$ since when $\eta=0$ the first part of (3) gives $\Delta=0$ and both positive-part expectations below vanish.

The exit distribution $\rho$ assigns mass at most $C\sqrt l$ to a set of length $l$, by its inverse square root singularities and boundedness elsewhere. Hence $\mathbb P(\tau_D<\tau_\Omega)\le C\sqrt\Delta$. A further gain comes from bounding the remaining lifetime on this event.

Let $U=D\cup\Omega$, $u_U(x)=\mathbb E_x\tau_U$ extended by zero outside $U$, and $M_*=\sup_{U\setminus D} u_U$ (zero for the empty set). This is finite by the large-jump bound for bounded sets. For $y\in D$ the strong Markov property gives $u_U(y)\le\sqrt{1-y^2}+M_*$. For $x\in U\setminus D$ and $t>0$,

$$
 \begin{aligned}
 u_U(x)
 &\le t+\mathbb E_x u_U(X_t)\\
 &\le t+\sqrt2\,\mathbb E_0|X_t|^{1/2}
   +M_*\left(\tfrac12+\frac{\Delta}{2\pi t}\right).
 \end{aligned}
$$

Indeed $\sqrt{1-y^2}\le\sqrt{2|x-y|}$ for $y\in D$, the probability of entering $D$ at that time is at most $1/2$, and the remaining length is $\Delta/2$. The fractional moment is $O(\sqrt t)$ by scaling. Take $t=\Delta$ for $\Delta>0$ and absorb the last coefficient to get $M_*=O(\sqrt\Delta)$. When $\Delta=0$, openness forces $U=D$.

It follows that $\mathbb E(\tau_\Omega-\tau_D)_+\le C\Delta$ by stopping at $\tau_D$ and using $u_\Omega\le u_U$. Subtract the two mean exit times to obtain

$$
 \mathbb E(\tau_D-\tau_\Omega)_+\le C(\eta+\Delta).
$$

Set $b_*=\eta+\Delta$. On $\tau_\Omega<\tau_D$, let $l$ be the distance of the first exit position to the nearer endpoint of $D$. If $l\ge b_*$, the mean remaining time in $D$ is at least $\sqrt{b_*}$, so this case has probability $O(\sqrt{b_*})$. For $0<l<b_*<1/2$, the exit law from that position assigns mass at least $1/(6\pi)$ to the strip between $l$ and $2l$ beyond that endpoint. Indeed with $y=1+lv$ from $x=1-l$ the density in $1<v<2$ is $\sqrt{(2-l)/(2+lv)}/[\pi(1+v)\sqrt v]$ and the opposite side follows by symmetry. The two strips of width $2b_*$ have total mass $O(\sqrt{b_*})$ from zero. Strong Markov thus gives the same probability bound for this last case. In summary
$$
 \mathbb P_0(\tau_\Omega\ne\tau_D)\le C(\eta+\Delta)^{1/2}
 \le C'\eta^{1/5} .                                                     \tag{5}
$$
This proves (3), including for disconnected symmetric $\Omega$.

## 3. Lower bound with a varying weight

It suffices to consider $I\le a+2\log a$ for large $a$. Set $E=\{|F|>a^2\}$, $2L=|E|$ and $m=\int_{E^c}H(F)$. The set is bounded, open and contains zero. On $E$, $H(F)\ge1-a^{-4}$, hence $L=O(a)$ and

$$
 L+m/2\le I+O(a^{-3}).
$$

Apply (2) with $P=1$. At zero $W(0)=a-\log2+O(e^{-a})$ whereas at exit $W\le\log(1+a^2)$. Scaling the Cauchy process and using survival comparison gives $a-O(\log a)\le\mathbb E_0\tau_E\le L$. Therefore $L=a+O(\log a)$ and $m=O(\log a)$. In (3) take $\Omega=E/L$, which is symmetric because $F$ is even. Keep the **actual** normalized deficit $\eta=1-\mathbb E_0\tau_E/L$, known at this point only to be $O((\log a)/a)$. The law of $X_{\tau_E}/L$ may be replaced by $\rho(y)\,dy$ in any test of supremum $O(\log a)$ at cost
$$
 O(\eta^{1/5}\log a).                                                   \tag{6}
$$
This follows by scaling and coupling. The logarithm accounts for the test size.

**Constructing the weight.** In the majorant method of S, Appendix A.3, take $b=a^{-1/2}$, $\epsilon=a^{-1/3}$, $n=a/2$ and set

$$
 G_0(y)=\sqrt{\epsilon^2+2\rho(\max(|y|,1+b))}.
$$

It has supremum $O(b^{-1/4})$ and Lipschitz constant $O(b^{-5/4})$ uniformly in $\epsilon$. On the varying part differentiate and use $|\rho'|/\sqrt{2\rho}$, which is $O((|y|-1)^{-5/4})$ near the endpoints and $O(|y|^{-2})$ at infinity. Let $K$ be the probability density proportional to $(\sin(y/4)/(y/4))^4$. It has finite first absolute moment and Fourier support in $[-1,1]$ by convolving four indicators. Put $G=G_0*(nK(n\,\cdot))+e$, where $e$ is the Lipschitz constant times that first moment divided by $n$. Then

$$
 G_0\le G\le G_0+2e,\qquad e=O(a^{-3/8}).
$$

Since $G_0-\epsilon$ is integrable, the convolution minus $\epsilon$ has bounded compactly supported Fourier transform. Fourier inversion gives an entire extension with growth bounded by $C_a e^{n|\operatorname{Im}y|}$. Thus $P(x)=L^{-1/2}G(x/L)$ is admissible in (2), since $n<L$ for large $a$.

On $|y|>1$ we have $G\le\sqrt{2\rho}+\epsilon+2e$. In particular

$$
 \int \rho\log G
 \le \tfrac12\int\rho\log(2\rho)+O(a^{-1/3}\log a)
 =-\tfrac12\log\pi+O(a^{-1/3}\log a).                                 \tag{7}
$$

To check the error write $v=\epsilon+2e$. The excess integrand is at most $\rho\log(1+v/\sqrt{2\rho})$. For $1<|y|\le2$ its integral is bounded by $C v\int_{1<|y|\le2}\sqrt\rho$. Beyond 2, $\rho\asymp |y|^{-2}$, so split at $1/v$ and use $\log(1+C v |y|)\le C v|y|$ below the split and the substitution $z=v|y|$ above. The bound is $O(v\log(1/v))$. For the constant in (7), $|y|=\sec\theta$ makes $\theta$ uniform on $(0,\pi/2)$ and $\rho(\sec\theta)=\cos^2\theta/(\pi\sin\theta)$.

**Testing at exit.** Both $\log G$ and

$$
 f(y)=\mathbf1_{\{Ly\notin E\}}\left[S_0(F(Ly)/P(Ly))-C_0\right]
$$

are bounded in absolute value by $C\log a$ since $G\ge\epsilon$, $S_0(z)\le\log(1+|z|)$ and the indicator cuts the spectrum off at $a^2$. Apply (6). The region $1<|y|<1+b$ contributes $O(\sqrt b\log a)$ to $\int f\rho$. Put $\theta_*=a^{-1/8}$. On $\{Ly\notin E,\ |F(Ly)|>\theta_*\}$ the length is $O(m/(L\theta_*^2))$ by the lower bound on $H$ there, so the cost is $O(a^{-3/8}(\log a)^{3/2})$ by the square-root mass bound. Elsewhere in the support of $\rho$ we have $G^2\ge2\rho$, and $S_0(z)-C_0\le z^2$ gives

$$
 f(y)\rho(y)\le
 \mathbf1_{\{Ly\notin E\}} L(1+\theta_*^2)H(F(Ly))/2 .
$$

This last integral is bounded by $m/2+O(a^{-1/4}\log a)$. All three error terms are $O(a^{-1/4}\log a)$.

Finally $P(0)=O(a^{-1/2}b^{-1/4})$, so $W(0)=a-\log2+O(e^{-a})$. At exit the indicator in $f$ is one, and $W(Ly)=-\frac12\log L+\log G(y)+C_0+f(y)$ there. Using (2), (6), (7), $\mathbb E_0\tau_E=L(1-\eta)$ and $\log L=\log a+O((\log a)/a)$ gives
$$
 a-\log2\le I-\tfrac12\log a+C_0-\tfrac12\log\pi
       -L\eta+C\eta^{1/5}\log a+O(a^{-1/4}\log a).
$$
The maximum of $-L\eta+C\eta^{1/5}\log a$ over $\eta\ge0$ is $O(L^{-1/4}(\log a)^{5/4})$ by putting $\eta=(\log a/L)^{5/4}t$. This proves the first inequality of (1) uniformly over the unrestricted profiles.

## 4. Matching the mass with a single variable seed

Here we use Soga's positive deformation [S, §3](https://github.com/gawakkyu0603-bit/physics/blob/ab476f0f61be8d6fe778faa1657a7b34dc7883df/OpenRSI-Physics/physics-commons-pc91023/solution.md). For a symmetric nonnegative seed $q\in L^2(0,1)$ of positive mass it supplies symmetric $p(t)\ge0$ with $p(0)=q$ and

$$
 B_{p(t)}(k)=B_q(\sqrt{k^2-t}).                                        \tag{8}
$$

For reference, here is a check of this input. With $U(s)=2\int_0^s p(t,v)\,dv$, $M=U(1)$, evolve by

$$
 \partial_t p(s)=2\gamma(s)=
 \int_0^1\frac{\sinh U(\min(s,u))\sinh(M-U(\max(s,u)))}{\sinh M}\,du.
$$

The vector field is locally Lipschitz in $L^2$ on $M>0$, since the primitive is bounded into continuous functions. On symmetric nonnegative profiles it is symmetric and between zero and one, so integral Picard iteration preserves the constraints, and bounded speed and nondecreasing mass give global continuation. To verify the transfer identity, define

$$
 d_0=-\frac{\int_0^1\sinh(M-U(u))\,du}{2\sinh M},
 \qquad d(s)=d_0\cosh U(s)+\tfrac12\int_0^s\cosh(U(s)-U(u))\,du.
$$

Expanding the integrand for $\gamma$ gives $\gamma_s=-2pd$, $d_s=1/2-2p\gamma$, $\gamma(0)=\gamma(1)=0$ and $d(1)=-d(0)$ by symmetry. Indeed $U(1-u)=M-U(u)$, so averaging the reflected integrals gives $\int_0^1\cosh(M-U(u))\,du=\coth(M/2)\int_0^1\sinh(M-U(u))\,du$. For $k=\sqrt{z^2+t}$, $z>0$, and the usual Pauli matrices $\sigma_j$, direct multiplication gives

$$
 A=ik\sigma_3-p\sigma_1,\quad C=(id\sigma_3+\gamma\sigma_2)/k,
 \qquad \dot A=C_s+[C,A].
$$

For the solution $V_s=AV$ with $V(0)=1$ in matrix notation, this implies $\dot V=CV-VC(0)$ by uniqueness of the differentiated equation. Differentiability follows from the integral equation and differentiability of $A$ into $L^1$. Thus entry 21 at $s=1$ is constant along this characteristic. Reflection of the ordered variables in the transfer series makes $B_q$ even, so entire continuation gives (8).

**Varying cutoff.** Let $R$ increase continuously. For all large $R$ choose

$$
 \delta=8\log R/R,\qquad K=3\delta^{-1}\log R=3R/8<R,\qquad
 h=h_\delta\mathbf1_{[0,K]},
$$

using the ZC kernel on the positive half-line

$$
 h_\delta=\sqrt{2/\pi}\left(
 \frac{e^{-\delta u}}{\sqrt{\pi u}}*\frac{e^{-u}}{\sqrt{\pi u}}
 \right),\qquad g(w)=\int_0^K h(u)e^{iwu}\,du .
$$

For $0<\delta\le1/2$,

$$
 0\le h_\delta(u)\le C(1+u)^{-1/2}e^{-\delta u}.
$$

Indeed factor out $e^{-\delta u}$ and integrate $e^{-(1-\delta)v}/\sqrt{v(u-v)}$. For $u\le1$ use the beta integral. Above one split at $u/2$, using $(u-v)^{-1/2}\le\sqrt{2/u}$ on the first part and exponential decay times the beta integral on the second. Consequently

$$
 \|h\|_1\le C\delta^{-1/2},\quad \|h\|_2^2\le C\log R,\quad
 \|u h\|_2\le C/\delta,\quad
 \|h_\delta-h\|_2^2\le C e^{-2\delta K}/(\delta K).
 \tag{9}
$$

The full transform is $g_\delta(w)=\sqrt{2/\pi}/(\sqrt{\delta-iw}\sqrt{1-iw})$, with positive roots at $i$, by the gamma integral. Thus $g(i)=1/\sqrt{\pi(1+\delta)}+O(e^{-K})$.

As in S, §4 set $q_R(s)=\sqrt R[h(2Rs)+h(2R(1-s))]$ and let $p_R$ be the output of (8) at $t=R^2$. By disjointness $\|q_R\|_2=\|h\|_2$ and $\|q_R\|_1=R^{-1/2}\|h\|_1=O((R\delta)^{-1/2})$. Its linear transfer term is

$$
 L_R(z)=\frac{e^{-iz}g(z/R)+e^{iz}g(-z/R)}{2\sqrt R}.
$$

To control the required $R$ it suffices to bound the nonlinear imaginary-frequency terms **from below by zero**. In fact for $a_R=\int p_R$,

$$
 \frac{e^R g(i)}{2\sqrt R}\le B_{q_R}(iR)=\sinh a_R
 \le e^R\sinh\|q_R\|_1 .
$$

Both inequalities follow termwise from the series in §1, and (8) gives the equality. In particular $R-\frac12\log R+\log g(i)\le a_R\le R+C$. The seed varies continuously in $L^1$ by dominated convergence locally in $R$, including at the moving cutoff up to null sets. Hence $a_R$ is continuous by the locally uniform transfer series. Its range includes every sufficiently large mass. For any such exact match $a_R=a$ we have $R=a+O(\log a)$ and

$$
 R\le a+\tfrac12\log a+\tfrac12\log\pi+
 O(\delta+(\log a)/a).                                                 \tag{10}
$$

## 5. A pointwise real-frequency bound for the nonlinear terms

The crude real-axis Plancherel estimate costs too much when $\delta$ is as small as $8\log R/R$. Instead we exploit ordered integrals at each real frequency. On the left half $q_R$ is nonincreasing. Indeed after changing the convolution variable to $ur$,
$$
 h_\delta(u)=\frac{\sqrt{2/\pi}}{\pi}
   \int_0^1 \frac{e^{-u(\delta(1-r)+r)}}{\sqrt{r(1-r)}}\,dr.
$$
The cutoff preserves monotonicity. Also $q_R(s)\le C/\sqrt{s}$ on $0<s<1/2$ by (9), with reflected statements on the right half. In particular the total $L^1$ norm is uniformly bounded.

For any subinterval $I\subset[0,1]$, let $T_j(I)$ be the ordered $j$-fold integral in the transfer series restricted to $I$, omitting the outside phase and allowing either initial sign of the alternating phase. For real $z\ge2$, uniformly in $R$ and $I$,
$$
 |T_1(I)|\le C z^{-1/2},\qquad
 |T_2(I)|\le C z^{-1}\log z,\qquad
 |T_3(I)|\le C z^{-3/2}\log z.                                        \tag{11}
$$
First let $I$ lie on the left. A one-letter integral on $[s,t]$ there is bounded by $C/(z\sqrt s)$ by monotonicity and the bounded primitive of $\exp(\pm 2izu)$. Splitting at $1/z$ and using the integrable envelope below it also gives $C z^{-1/2}$. For two letters integrate the later one first. The remaining integral is bounded by
$$
 C\int_0^{1/2}s^{-1/2}\min(z^{-1/2},z^{-1}s^{-1/2})\,ds
 \le C z^{-1}\log z .
$$
For three letters fix the middle variable $s$. The first gives $C z^{-1/2}$, and the last and middle together cost at most the preceding integral. Reflection and reversal of order give the same estimates on the right. For a crossing interval split by the number of variables on each half. Each term factors into the corresponding ordered integrals, yielding (11) also in this case.

For every odd $j\ge5$, fix variables $3,\ldots,j-2$ and integrate both remaining end pairs separately. By (11) and integration in absolute value over the ordered middle variables,
$$
 |T_j([0,1])|\le C z^{-2}(\log z)^2
                 \frac{\|q_R\|_1^{j-4}}{(j-4)!}.
$$
This sums to $O(z^{-3/2}\log z)$ since $(\log z)/\sqrt z$ is bounded. For $0\le z\le2$ the whole series is bounded by $\sinh\|q_R\|_1$. Thus, with constants uniform in $R$,
$$
 |L_R(z)|\le \frac{C}{\sqrt{1+z}},\qquad
 |B_{q_R}(z)-L_R(z)|\le C\frac{\log(2+z)}{(1+z)^{3/2}}.                \tag{12}
$$

By the exact shift (8) the region $0\le k\le R$ costs at most $R$. Above it take $z=\sqrt{k^2-R^2}$, use $H(v)\le v^2$, and bound the error from replacing $|B_{q_R}(z)|^2$ by $|L_R(z)|^2$ via
$$
 C\int_0^\infty \min(z/R,1)\frac{\log(2+z)}{(1+z)^2}\,dz
 = O\left(\frac{(\log R)^2}{R}\right)
$$
by splitting at $R$. This is where the factor $dk/dz$ is important. With $w=z/R$ and $V(w)=w/\sqrt{1+w^2}$ it follows that
$$
 \mathcal J(p_R)\le R+
 \tfrac12\int_0^\infty V(w)|g(w)|^2\,dw+
 \tfrac12\operatorname{Re}\int_0^\infty e^{-2iRw} V(w)g(w)^2\,dw
 +O\left(\frac{(\log R)^2}{R}\right).
$$

Replace $g$ by $g_\delta$ in **both** integrals. By (9) and Plancherel, $\|g-g_\delta\|_2=O(R^{-3}/\sqrt{\log R})$ and both transform norms are $O(\sqrt{\log R})$, so this costs $O(R^{-3})$. On $0<w<1$,
$$
 |g_\delta|^2\le\frac{C}{\delta+w},\qquad
 |g_\delta'|\le\frac{C |g_\delta|}{\delta+w}.
$$
For $w\ge1$, $|g_\delta|=O(1/w)$ and $|g_\delta'|=O(1/w^2)$. Hence $\|(Vg_\delta^2)'\|_{L^1(0,\infty)}\le C\log R$, since $V(w)\le w$ and $V'\le1$. The product vanishes at each endpoint, and integration by parts bounds the oscillatory integral by $O(\log R/R)$.

The nonoscillatory integral including its factor $1/2$ equals
$$
 \frac1\pi\int_0^\infty \frac{w\,dw}{(1+w^2)\sqrt{\delta^2+w^2}}
 =\frac{\arccos\delta}{\pi\sqrt{1-\delta^2}}
 \le\tfrac12
$$
by substituting $v=\sqrt{\delta^2+w^2}$ or using $w/\sqrt{\delta^2+w^2}\le1$ for the inequality. As $\delta=8\log R/R$, (10) now proves the upper estimate in (1).

## Reproduction and scope

Run `python -I -B -X utf8 check.py` with NumPy and SciPy. The [diagnostics](check_output.txt) include tests of the clipping loss, the exponents, the oscillatory bounds for the varying seed and a small-flow transfer comparison. They do not certify a rate at infinite contrast or finite values for the absolute constants. All estimates in (1) rest on the analytic argument. This proof provides a remainder to the previously proposed leading law, without claiming that the powers are optimal.
