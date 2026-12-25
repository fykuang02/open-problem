# A crossover scale uniform in the interaction range

Use $J=1$, $S=\sigma/2$ and the infinite-temperature trace per site. Write $L=L(0)$ and take one component of the uniform current $\mathcal J$. Define
$$
 \xi=\min(1,\kappa),\qquad D=\xi^{-2},\qquad
 V_\kappa=\|\mathcal J\|^2,\qquad
 C_\kappa(t)=(\mathcal J,e^{itL}\mathcal J),\qquad
 w(t)=\left\|\int_0^t e^{iuL}\mathcal J\,du\right\|.
$$
Here $1/8\le V_\kappa=\sum_{r\ge1}r^2h_r^2/8\le\pi^2/48$ because $h_1=1$ and $h_r\le r^{-2}$. For absolute $C<\infty$ and $\gamma>0$ we have, simultaneously for all $\kappa>0$ and $t>0$,
$$
 \frac{w(t)}{t}\le C(1+t/D)^{-\gamma},\qquad
 0\le V_\kappa-C_\kappa(t)\le C\min(1,t/D).
 \tag{R1}
$$
The first estimate concerns a time integral. The second gives a short-time bound directly on the correlation. Together they determine the order of the first crossing of every fixed fractional threshold and the order of every fixed interior quantile of the absolute current frequency.

## 1. Choice of scales in the iterative proof

We use the notation and local identities of [the power estimate](power.md), including (P2)–(P22). The shift variable in (P2) is unrelated to the scalar $\xi$ here. Take a dimensionless $X$ above a sufficiently large absolute constant and set
$$
 R=DX,\qquad H=DX^{1/2},\qquad H_0=DX^{1/4},\qquad
 A=\lfloor DX^{1/8}\rfloor .
 \tag{R2}
$$
Keep $s_j=16^j\lambda d$ and $d_n=2^{-n}\lambda d$ unchanged. The constants $\rho,K,\epsilon,\lambda,\beta$ of (P17)–(P20) can be chosen once. Indeed the only coefficients propagated to children in (P13)–(P15) are functions of the fixed cutoffs, signs, component labels and $\chi=1/4$. The truncated current including $h_r$ remains a single slot. The product and derivative inequalities (P3)–(P4) have no Hamiltonian dependence. Thus one can choose the same contraction before bounding the local errors. Enlarge the absolute lower threshold on $X$ so $A<H_0/10$ and $\lambda H\ge 10H_0$. Each local scale $s$ then satisfies $D\le s\le d/100$.

We record uniform bounds that will control the errors. For $r\ge1$,
$$
 h_r\le C r^{-2}e^{-\xi r},\qquad
 |W(\pm r)\mp1|\le(\xi r)^{-1}.
 \tag{R3}
$$
For $\kappa\le1$ use boundedness of $e^u(u/\sinh u)^2$ on $u\ge0$. For $\kappa\ge1$ use $h_r\le C e^{-2\kappa(r-1)}$. The second estimate follows from $\coth u-1=2/(e^{2u}-1)$. In particular
$$
 \begin{aligned}
 \sum r h_r&\le C\log(2/\xi),&
 \sum r^2h_r&\le C/\xi,&
 \sum r^2h_r^2&\le C,\\
 \sum r^3h_r^2&\le C\log(2/\xi),&
 \sum r^4h_r^2&\le C/\xi,&
 \sum |W(r)-1|^2&\le CD .
 \end{aligned}
 \tag{R4}
$$
All sums here run over positive integers. A fixed polynomial in $X$ and $\xi^{-1}$ times $e^{-c\xi A}$ is $O_N(X^{-N})$ for every fixed $N$, uniformly in $\kappa$, since $\xi A\ge X^{1/8}/(2\xi)$. In particular the discarded-bond estimate (P5) holds with $C(m+1)e^{-c\xi A}$ in place of $C(m+1)e^{-cA}$. By (R4) the current-slot estimate (P6) is uniform.

## 2. Uniform local remainder

At an active node let $M=N_{\rho d}(f)$. The estimates we need in place of (P8) and (P16) are
$$
 \|P_s(f)\|\le CsM,\qquad
 \|E_s(f)\|\le C\sqrt{H_0/s}\,M .
 \tag{R5}
$$
All bounds below use the ordered-word multiplicities in (P6) and the shifted lattice norms in (P2). For fixed relative offsets of the inserted sites the arithmetic mean is fixed after one of these sites is anchored. Taking the square sum over the old slots therefore costs at most the shifted norm of the old weight or its indicated derivative. The offset counts below are in addition to that square sum.

**Primitive.** For each offset $j-i$ in (P7) there are $O(s)$ choices of $k-i$. The squared sum of $W(j-i)$ over $0<|j-i|\le 2s$ is at most $C(s+D)$. This gives $C\sqrt{s(s+D)}\,M\le CsM$. We will use this same estimate with derivatives of $f$.

**Two-site contraction.** In (P9) the error of replacing the weight at $i+r$ by that at $i$ is at most $C|r|M/s$ in the norm over the old slots. Put $l_r=|r|h_{|r|}$ for $r\ne0$ and $l_0=0$. For each nonzero $x$,
$$
 \sum_{r\ne0,x}l_r\big(2|W(r)|+|W(x-r)|\big)
   \le C\left(\log(2/\xi)+\xi^{-1}\|l\|_2
               \left(\sum_{r\ne0}r^{-2}\right)^{1/2}\right)
   \le C/\xi .
$$
This uses Cauchy-Schwarz also for the translated sequence $1/|x-r|$, omitting its singular point. The term $|W(x)|\sum_r l_r$ has $\ell^2$ norm over $0<|x|\le2s$ at most $C\log(2/\xi)\sqrt{s+D}\le C\sqrt s/\xi$. The whole replacement thus costs at most $CM/(\xi\sqrt s)$. Restoring the omitted $|r|>A$ in the scalar sum costs at most $C\sqrt s\,\xi^{-1}e^{-c\xi A}M$. After the exact scalar identity in (P9), dropping $|x|>A$ costs at most $Ce^{-c\xi A}M$ by (R3). For the remaining $x$ the cutoff is one. The shift from $i+x/3$ to $\min(i,i+x)$ has size at most $|x|$, for either sign of $x$. Its norm cost, including the factor $|x|h_{|x|}$, is bounded by
$$
 C\,\frac M d \sum_{x\ge1} x^2 h_x \le \frac{CM}{\xi d}
$$
by (P3). This recovers the same current coefficient as in (P16).

**Four-site contraction.** In the subtraction preceding (P11) the noncancelling triples have $c=a+b>A$. Each scalar coefficient is bounded by $C h_c(|W(a)|+|W(b)|)$ by the hyperbolic identity there. The squared sum over $a,b$ is at most $C\xi^{-2}\sum_{c>A} c h_c^2\le C\xi^{-2}e^{-2\xi A}$. The extra site costs $O(s)$ choices in the squared norm. For the omitted third difference coefficient use
$$
 \begin{aligned}
 &\sum_{a,b\ge1} h_{a+b}^2
       \big(b|W(a)|+a|W(b)|\big)^2\\
 &\hspace{15mm}\le C\sum_{c\ge2} c^2 h_c^2(c+D)\le CD .
 \end{aligned}
$$
Indeed $\sum_{a<c}|W(a)|^2\le C(c+D)$ and (R4) applies. The difference bounds $CaM/s,CbM/s$ and the $O(s)$ choices of the extra site yield norm cost $CM/(\xi\sqrt s)$. For each of the two retained difference coefficients the replacement of $W$ by a sign costs the same, since
$$
 \sum_{a,b\ge1}a^2h_a^2 |W(b)-1|^2\le CD.
$$
For (P10) sum first at fixed $r$ and $z-y$, with $O(s)$ choices of $y-x$, and use (R4) on the two remaining offsets. This gives the same estimate.

After these replacements, the Taylor remainder in (P12) costs at most
$$
 \frac{CM}{s}\left(\sum_{r\ge1}r^4 h_r^2\right)^{1/2}
       \le \frac{CM}{s\sqrt\xi}.
$$
In this estimate one uses the full $O(s^2)$ offset count, including the region where the shifted cutoff alone is nonzero. Equivalently, first multiply the actual differences by $\zeta_{u_*}$ of (P15), charge the discarded near-coincidence strips using $CrM/s$, and perform Taylor expansion on the retained differences. The telescoping of (P15) is needed only for the leading kernels supported on $\mathcal D\le2s$. As in (P16), the discarded strips cost $C\sqrt{H_0/s}\,M$ by $\sum r^2h_r^2\le C$.

**Old spectators.** The second-order error of the shift of an old slot, summed over all such slots before (P14), is at most
$$
 Cs\sum_{r\ge1}r^2 h_r\sum_{b\ne q}|\partial_b^2 f|_*
       \le \frac{CsM}{\xi d^2}.
$$
Here $Cs$ comes from the primitive estimate, which already includes the full $W$ factor. In (P14) replace $W(j-i)$ by its sign on all distinct triples before discarding any strips. By (R4) the cost is at most $C\sqrt{sD}\,M/d$, using (P3) to sum the spectator derivatives. The remaining near-coincidence loss is $C\sqrt{H_0s}\,M/d$ as before.

Since $s\le d$, $s\ge D$ and $H_0\ge D$, all of these errors are bounded by the second estimate in (R5). The exponentially small terms are absorbed uniformly using $s\le DX$ and $\sqrt{H_0/s}\ge X^{-3/8}$. In particular no factor depending on the number of old slots occurs in (R5).

## 3. Iteration and time integration

In (P18) the averaged error is now bounded by $CX^{-1/8}M$ since $s_j\ge\lambda H$. The contraction (P20) is unchanged. The ratio $H/R=X^{-1/2}$ bounds the sum of terminal norms by $2X^{-\beta/2}$. The maximum number of occupied sites is $O(1+\log X)$, since an active path multiplies the scale by at most $\lambda$ at each generation. Summing the primitives and restoring all bonds as in (P21)–(P22) gives
$$
 \|P_R^{\rm tot}\|\le CDX,\qquad
 \|\mathcal J-iL P_R^{\rm tot}\|\le C X^{-\eta},
 \qquad \eta=\beta/2<1/8 .
 \tag{R6}
$$
In particular the cost of restoring $L$ is at most $C(1+\log X)DX e^{-c\xi A}$, which is absorbed as above. Hence $w(t)\le C(DX+t X^{-\eta})$. Taking $X=(t/D)^{1/(1+\eta)}$ when it exceeds the fixed lower threshold gives the first part of (R1) with $\gamma=\eta/(1+\eta)$. Otherwise $w(t)\le t\sqrt{V_\kappa}$ suffices after increasing the absolute constant.

## 4. Time thresholds and frequency quantiles

The [instantaneous current variance calculation](crossover.md) gives $\|L\mathcal J\|^2\le C\kappa^3$ for $0<\kappa\le1$. This upper estimate alone follows by squaring its coefficient bound $C\kappa^2 e^{-\kappa(a+b)}/a$ and summing. For $\kappa\ge1$, the two-occupied-site sector bound and $\sum_r h_r\le C$ give $\|L\mathcal J\|\le C$. The correlation is real and even by traciality. Thus
$$
 0\le V_\kappa-C_\kappa(t)
  =\tfrac12\|(e^{itL}-1)\mathcal J\|^2
  \le \tfrac12 t^2\|L\mathcal J\|^2\le Ct/D
 \quad(0\le t\le 1/\xi).
$$
For $\kappa\le1$ and $t\ge1/\kappa$, [Section 6 of the lower bound](lower.md) gives $C(\kappa+\kappa^2t)\le 2Ct/D$ as an upper bound on the difference. Together with $|C_\kappa(t)|\le V_\kappa$ this proves the second part of (R1).

Put $F_\kappa(t)=w(t)^2/t^2$, extended by $F_\kappa(0)=V_\kappa$. This is the signed second spin moment divided by $t^2$ in the conventions of the lower bound. Its time-average representation is
$$
 F_\kappa(t)=\frac{2}{t^2}\int_0^t(t-u)C_\kappa(u)\,du .
$$
For any fixed $0<\theta<1$ the following three times lie between $c_\theta D$ and $C_\theta D$, with positive constants depending only on $\theta$,
$$
 \inf\{t>0:C_\kappa(t)\le\theta V_\kappa\},\qquad
 \inf\{t>0:F_\kappa(t)\le\theta V_\kappa\},\qquad
 \sup\{t>0:F_\kappa(t)>\theta V_\kappa\}.
 \tag{R7}
$$
Indeed both functions exceed the threshold on $[0,c_\theta D]$ by (R1), while $F_\kappa(t)<\theta V_\kappa$ for all $t\ge C_\theta D$. By the positive triangular averaging kernel, $C_\kappa$ must have crossed by $C_\theta D$ as well. This permits later revivals of $C_\kappa$.

Let $\mu_\kappa$ be the current spectral measure for $L$ with total mass $V_\kappa$. For all $\Omega>0$ we have
$$
 \mu_\kappa([-\Omega,\Omega])\le C(\Omega D)^{2\gamma},
 \qquad
 \mu_\kappa(\{|\omega|\ge\Omega\})\le \frac{C}{\Omega D}.
 \tag{R8}
$$
In fact $F_\kappa(t)=\int\operatorname{sinc}^2(\omega t/2)\,d\mu_\kappa(\omega)$, with $\operatorname{sinc} x=\sin(x)/x$ defined by continuity. Take $t=1/\Omega$ to lower bound this kernel by a positive constant on the central interval and apply (R1). Take $t=4/\Omega$ to upper bound the kernel by $1/4$ outside the interval and use $0\le V_\kappa-F_\kappa(t)\le Ct/D$. It follows that for every fixed $0<\theta<1$,
$$
  c_\theta D^{-1}\le
  \inf\{\Omega>0:\mu_\kappa([-\Omega,\Omega])\ge\theta V_\kappa\}
  \le C_\theta D^{-1}.
$$
## 5. A matching spectral tail and the initial loss of current memory

There are absolute constants $c_0,c_1>0$ such that
$$
 \begin{aligned}
 \mu_\kappa(\{|\omega|>\Omega\})&\asymp
        \min\{1,1/(D\Omega)\}
           &&(0<\Omega\le c_0\xi),\\
 V_\kappa-C_\kappa(t)&\asymp \min\{\xi^3 t^2,t/D\}
           &&(0<t\le c_1D),\\
 V_\kappa-F_\kappa(t)&\asymp \min\{\xi^3 t^2,t/D,1\}
           &&(t>0).
 \end{aligned}
 \tag{R9}
$$
All comparison constants are absolute. This section uses the high-frequency upper bound of (R8), which follows from the short-time estimate alone. It needs only one cubic primitive and is independent of the recursive contraction.

**A single probe.** Use (P7) with $f=1$, no old spectators and the full Hamiltonian. Denote the primitive by $P_s$. It is a finite-word vector at every fixed $s$. For all $s\ge1/\xi$,
$$
 \|P_s\|^2\le Cs(s+D),\qquad
 \|L P_s\|^2\le C(1+D/s),\qquad
 \left|(\mathcal J,iLP_s)-V_\kappa\right|\le \frac{C}{\xi s}.
 \tag{R10}
$$
Here $s$ can be much smaller than $D$. The first bound is the primitive count of Section 2 before using $s\ge D$. To justify the commutator calculation one may take the bond truncation to infinity at fixed $\kappa,s$, by (P5). The identities for each fixed output support then involve all bonds. In particular the three-term cancellation preceding (P11) is exact.

Write the two-site part of $iLP_s$ as $\mathcal J+E_2$. By (P9) with $G=\Phi_s$, only $|x|\le 2s$ occurs. Replacing $\Phi_s(i,i+r,i+x)$ by $\Phi_s(i,i,i+x)$ gives a norm error at most
$$
 \frac C s\left(\frac{\sqrt s}{\xi}
              +\log(2/\xi)\sqrt{s+D}\right)
 \le \frac C{\xi\sqrt s}.
$$
The first bound follows from the sums with $l_r$ in Section 2, with no bond cutoff. For the second use $\log(2/\xi)\le C\sqrt s$ and $\log(2/\xi)\le C/\xi$. By the scalar identity the replaced expression agrees with $\mathcal J$ for $|x|\le s$, and its difference outside this region has norm bounded by $C(\sum_{x>s}x^2h_x^2)^{1/2}\le C/\sqrt s$. Thus $\|E_2\|\le C/(\xi\sqrt s)$.

For the overlap, the part of $\mathcal J$ with distances above $s/4$ has norm at most $C/\sqrt s$, so it pairs with $E_2$ at cost $C/(\xi s)$. For $0<|x|\le s/4$ the original cutoff equals one whenever $|r|\le s/2$. For $|r|>s/2$ we have $|x-r|>s/4$, so both $|W(r)|$ and $|W(x-r)|$ are bounded by an absolute constant. By (P9) the coefficient error at such $x$ is bounded by
$$
 C(1+|W(x)|)\sum_{r>s/2}h_r\le \frac C s(1+|W(x)|).
$$
Pairing this error with $\mathcal J$ costs at most $C/(\xi s)$ by $\sum_{x\ge1}xh_x(1+|W(x)|)\le C/\xi$. The four-site part is orthogonal to the current. This proves the last bound in (R10).

For the four-site norm, keep the actual differences and the full $W$ factors in (P10) and in the three coefficients just before (P11). In (P10), $|\Delta G|\le Cr/s$ for every $r$. For each fixed $r$ and $z-y$ the two support regions are centered at $x$ and $x+r$. Thus there are $O(s)$ choices of $y-x$ in their union even when $r\gg s$, and $|z-y|\le2s$. The squared norm costs at most
$$
 C s^{-2}\sum_{r\ge1}r^2h_r^2\cdot s\sum_{0<|b|\le2s}|W(b)|^2
             \le C(1+D/s).
$$
For the first difference coefficient $h_a W(b)\Delta_1$, nonzero terms require $b\le2s$ and $|k-w|\le2s$ in the notation $u<v<w$ of (P11). Since $|\Delta_1|\le Ca/s$, this gives the same bound. For $h_b W(a)\Delta_2$ use $a\le2s$, $|k-u|\le2s$ and $|\Delta_2|\le Cb/s$. For the third coefficient use the sum with $h_{a+b}^2$ in Section 2, with $O(s)$ possible extra sites for each $a,b$. Its squared norm is at most $CD/s$. In all these counts, assigning the four sites of an output word to the four roles has bounded multiplicity. This completes (R10).

**Low-frequency subtraction.** Choose an absolute $B\ge1$ large enough that $(\mathcal J,iLP_s)$ has modulus at least $1/16$ for every $s\ge B/\xi$, by (R10). Use the nonempty interval
$$
                        B/\xi\le s\le BD .
$$
Let $E_{\le y}$ denote the spectral projection of $L$ onto $[-y,y]$. By the second inequality in (R8),
$$
 \|E_{\le y} L\mathcal J\|^2
 \le \int_0^y 2u\,\mu_\kappa(\{|\omega|>u\})\,du\le Cy/D .
$$
For $y=\alpha/s$ the overlap with the low-frequency part of $\mathcal J$ is bounded by
$$
 |(E_{\le y}\mathcal J,iLP_s)|
 \le \|E_{\le y}L\mathcal J\|\,\|P_s\|
 \le C\sqrt{\alpha(1+s/D)}\le C\sqrt{\alpha(1+B)} .
$$
Fix $0<\alpha<1$ small enough for this to be at most $1/32$. The remaining overlap and Cauchy-Schwarz imply
$$
 \mu_\kappa(\{|\omega|>\alpha/s\})
       \ge \frac{1}{32^2\|LP_s\|^2}\ge c\frac{s}{s+D}.
$$
Take $s=\alpha/\Omega$ for $\alpha/(BD)\le\Omega\le\alpha\xi/B$. For smaller $\Omega$ use monotonicity and $s=BD$. This proves the first assertion in (R9) with $c_0=\alpha/B$, using (R8) and bounded total mass for the other direction.

**A frequency band.** Let $c_*>0$ be the lower comparison constant in the first line of (R9) and $C_*$ the upper constant in the second inequality of (R8). Choose
$$
 0<c_1\le\min(1,c_* /(2C_*)),\qquad
 0<b<\min(1,c_0 c_1,c_* /(2C_*)),\qquad t_0=b/(c_0\xi).
$$
Then $t_0\le c_1 D$. For $t_0\le t\le c_1D$ the band $b/t<|\omega|<1/t$ has mass at least
$$
 c_*\min(1,t/(bD))-C_*t/D\ \ge\ (c_*/2)t/D .
$$
For $t\le bD$ this follows from the choice of $b$, and for $t\ge bD$ from the choice of $c_1$. On this band $1-\cos(\omega t)\ge 1-\cos b$. For $0<t<t_0$ use instead the band at $t_0$, of mass at least $(c_*/2)t_0/D$. There $1-\cos(\omega t)\ge c b^2(t/t_0)^2$, giving a lower bound of order $t^2/(D t_0)\asymp\xi^3t^2$. The upper bounds were proved in Section 4. This proves the second line of (R9).

For $t\le c_1D$ the same comparison holds for $V_\kappa-F_\kappa(t)$ by the triangular average, restricting to $t/4\le u\le t/2$ for the lower bound. For $t\ge c_1D$ the set $|\omega|>c_0/D$ has mass bounded below by an absolute constant by the first line of (R9). On this set $1-\operatorname{sinc}^2(\omega t/2)$ is bounded below by a positive constant since $|\omega t/2|\ge c_0c_1/2$. This proves the final line of (R9).

For example, in the joint limit $\kappa\downarrow0$, $a\downarrow0$ with $a\ge\kappa$, the loss $V_\kappa-C_\kappa(a\kappa^{-2})$ is of order $a$. The more precise [slope theorem](slope.md) computes its leading coefficient when $a/\kappa\to\infty$. The [onset formula](onset.md) also treats bounded $a/\kappa$. Neither requires convergence to a profile at fixed positive $a$.
