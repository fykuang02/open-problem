# Sharp exchange proximity and a long-wavelength obstruction for PC-10564

**Partial result.** Consider [Physics Commons PC-10564](https://openrsi.foundation/openrsi-physics/commons/p/PC-010564/). The infinite-distance fit selects an exponentially small Inozemtsev parameter near the inverse-square endpoint. For a time window that grows exponentially in the inverse distance from this endpoint, the fitted model retains an order-one signal on ballistic length scales. We give an explicit Fourier test for when this precludes tracking a full KPZ profile. The power-law chain's entry into such a profile is an extra hypothesis. No claim is made about its late-time exponent at fixed coupling.

**How to check this note.** Sections 1–2 treat the exchange fit. The [uniform counterexample](check_uniform.py) can be verified independently of all optimizer and transport arguments. Section 3 proves the Fourier bound and Section 4 states its physical scope. The [critical-window supplement](critical_window.md) strengthens the comparison and the [global fit supplement](global_fit.md) gives a computer-assisted bound over all exponents. OpenAI Codex performed the derivations, verification and drafting. The [disclosure](../README.md#ai-use) distinguishes the AI tools from human credit.

## 1. The fit

Put $\delta=\alpha-2>0$, $p_r=r^{-2-\delta}$, $f_r=(\sinh\kappa/\sinh(r\kappa))^2$, $f_r(0)=1/r^2$, and

$$
E_\delta(\kappa)=\sum_{r\ge1}|p_r-f_r|.
$$

All sums here count positive separations once. Write $\epsilon_*(\alpha)=\min_{\kappa\ge0}E_{\alpha-2}(\kappa)$ for the optimal residual and let a finite objective include $1\le r\le M$ with $M\ge2$. Define

$$
h(x)=(x/\sinh x)^2,\quad g=-\log h,\quad m=xg'=2(x\coth x-1),\quad
W=\coth x-x\,\mathrm{csch}^2 x.
$$

Write $W(b)=1/2$ and $c=g(b)$. Numerically $b\simeq0.816153296359$, $c\simeq0.217304044366$.

**Theorem 1.** Every minimizer $\kappa_*$ is a crossing $f_n=p_n$ for an integer $n\ge2$. As $\delta\downarrow0$, uniformly over minimizers,

$$
\begin{aligned}
\kappa_* &= b e^{-c/\delta}(1+O(e^{-c/\delta}/\delta)),\qquad
n_* \sim e^{c/\delta},\\
E_\delta(0)-E_\delta(\kappa_*)&=\frac{2h(b)\delta}{1+\delta}e^{-c/\delta}
+O(e^{-2c/\delta}),\\
\epsilon_*(2+\delta)&\sim -\zeta'(2)\delta.
\end{aligned}
$$

If the fitting sum stops at an integer $M\to\infty$ with $\delta\log M\to0$, every corresponding minimizing parameter instead satisfies

$$
\kappa_M\sim 2\sqrt{3\delta\log M}/M .
$$

This last statement concerns the numerical objective only. It makes no assumption on how the published fits were obtained.

### 1.1 Crossings and derivative weights

The summable majorant $r^{-2}$ gives continuity including the endpoints $\kappa=0,\infty$. For $r>1$ the exchange decreases strictly in $\kappa$, so there is one crossing per $r$. At fixed $\kappa>0$, $\log(f_r/p_r)=\delta\log r-g(\kappa r)+g(\kappa)$ is strictly concave in $\log r$ because $m'>0$. It starts at zero. If $\delta>m(\kappa)$, its second zero is at $r=X/\kappa$ where

$$
g(X)-g(\kappa)=\delta\log(X/\kappa).
\tag{1}
$$

The positive sign occupies the initial interval. Otherwise all $r>1$ have negative sign. In particular the crossing parameters decrease with the crossing index.

The positive derivative weights for $r>1$ are

$$
w_r=-\partial_\kappa f_r
=\frac{\kappa}{h(\kappa)}\left[W'(\kappa r)-m(\kappa)\mathrm{csch}^2(\kappa r)\right],
\qquad W'(x)=m(x)\mathrm{csch}^2 x.
$$

Here $w_1=0$. The identities $m'=2W>0$, $m''=2W'$ follow by differentiation for $x>0$, with $W'(0)=2/3$ by smooth extension. Positivity of $W$ follows from $\sinh(2x)>2x$. The derivative series converges locally uniformly away from zero by exponential decay in $r$ and can be used one-sided at a crossing. Since $W'$ has bounded variation on the half-line (analytic at zero and exponentially decaying with its derivative at infinity), uniformly for $0\le Y\le\infty$,

$$
\sum_{\kappa r\le Y} w_r = W(Y)+O(\kappa).
\tag{2}
$$

Indeed the mesh error is bounded by the mesh times a variation bound plus one endpoint cell. The subtracted sum is $O(\kappa)$ by $m(\kappa)=O(\kappa^2)$ and $\mathrm{csch}^2 x\le x^{-2}$. We use $W(0)=0$, $W(\infty)=1$. Any one weight is $O(\kappa)$ at small $\kappa$. For fixed $\delta$, $X\to\infty$ as $\kappa\downarrow0$ since at each fixed $x>0$ the log ratio at $r=x/\kappa$ tends to $+\infty$. Thus both one-sided slopes tend to $-1$. This excludes zero, while sufficiently large $\kappa$ gives a strictly increasing cost. A minimum exists in the interior. The finite sum has the same endpoint exclusion by inspection.

### 1.2 Why only integer crossings need be searched

Let $D(x)=xm'(x)$. As a function of $m$, $D$ is strictly concave. Indeed

$$
\frac{dD}{dm}=1+\frac{xm''}{m'},\qquad
\frac{xm''}{m'}=\frac{2x(x\cosh x-\sinh x)}
{\sinh x(\sinh x\cosh x-x)}.
$$

In powers $x^{2j}/(2j)!$, $j\ge2$, the numerator coefficients are $8j(j-1)$ and the denominator coefficients are $(9^j-1)/4-2j$. The first sequence grows by factors at most 3, the second by factors greater than 9. Hence the ratios strictly decrease. Differentiating the quotient and pairing the $(i,j)$ and $(j,i)$ terms proves strict decrease for $x>0$.

Now $\kappa\partial_\kappa\log w_r$ equals an $r$-independent term plus

$$
-m(\kappa r)+\frac{D(\kappa r)-D(\kappa)}{m(\kappa r)-m(\kappa)}.
$$

It decreases strictly with $r$. On any open interval between crossings the cost derivative is the weight of the tail minus that of the initial segment. When both are nonempty their ratio (tail divided by initial) strictly decreases with $\kappa$ by pairwise comparison. A stationary point there can only be a maximum. This proves the crossing assertion for both objectives.

### 1.3 Asymptotics

The error at zero tends to zero. The $r=2$ term forces every minimizer to tend to zero. At the selected crossing, the partial sums of the weights immediately before and at the crossing index bracket half of the total. Equation (2) gives $2W(X)=1+O(\kappa_*)$. Thus $X=b+O(\kappa_*)$ since $W'(b)>0$. Equation (1) gives first $\delta\log(1/\kappa_*)\to c>0$, then
$\log(\kappa_*/b)=-c/\delta+O(\kappa_*/\delta)$.
The first limit makes $\kappa_*/\delta=o(1)$, justifying the sharper expansion.

For the improvement in error set $\kappa=\kappa_*$ and write it exactly as

$$
\sum_{r\ge1}(r^{-2}-f_r)-2\sum_{r>X/\kappa}(p_r-f_r).
$$

The first sum is $\kappa+O(\kappa^2)$ by integrating $x^{-2}-\mathrm{csch}^2 x$ from zero to infinity (primitive $\coth x-1/x$) and using $1/h(\kappa)=1+O(\kappa^2)$. The second sum before multiplication by two is

$$
\kappa\left[\frac{\kappa^\delta X^{-1-\delta}}{1+\delta}
-\frac{\coth X-1}{h(\kappa)}\right]+O(\kappa^2)
=\frac{\kappa}{h(\kappa)}
\left[1-W(X)-\frac{\delta X\,\mathrm{csch}^2 X}{1+\delta}\right]+O(\kappa^2).
$$

These mesh errors are uniform by bounded variation, with the tail starting away from zero. The second equality uses (1). Substitution gives the stated improvement. Finally $E_\delta(0)=\zeta(2)-\zeta(2+\delta)$.

For the finite sum, the crossing index $n\le M$ implies $g(X)\le g(\kappa_M)+\delta\log M\to0$. The weight condition gives $2W(X)=W(\kappa_M M)+O(\kappa_M)$, forcing $\kappa_M M\to0$. Since $W(y)\sim2y/3$ and $M\to\infty$, this gives $n\sim M/2$. Substituting $g(y)\sim y^2/3$ into (1) proves the finite-cutoff formula.

### 1.4 Ordering of all optimal branches

Let $\kappa_n(\alpha)$ denote the unique crossing at $n$. Each optimal $n$ is the **strict** median of the weights at its own $\kappa$. Indeed, for $S_j=\sum_{r\le j}w_r$ and total weight $T$, the left and right cost derivatives are $T-2S_n$ and $T-2S_{n-1}$. If the left derivative were zero, the tail-to-initial ratio in Section 1.2 would be larger than one just to the left, excluding a minimum. The symmetric argument on the right gives $S_{n-1}<T/2<S_n$. For each fixed nontrivial initial segment $S_j/T$ increases strictly with $\kappa$, again by Section 1.2.

For $\alpha_1<\alpha_2$, **every** pair of optimal parameters satisfies $\kappa_1<\kappa_2$. Suppose first that $\kappa_1>\kappa_2$. At each distance, exchanging the two fitted parameters sorts the two fitted values in the same order as the two targets. For absolute loss this decreases the sum by twice the length of intersection of the intervals between the targets and between the fitted values. Thus optimality implies both exchanged parameters also minimize and every intersection has length zero. At a crossing of $\kappa_2$ for $\alpha_1$, the larger fitted value equals the larger target, and both smaller values are strictly below it. This is a positive intersection, a contradiction. Equality of parameters is impossible since they would have the same strict median and hence the same crossing index, although the target at that index changes strictly.

It follows that the optimal crossing index is nonincreasing with the exponent, even allowing ties at an exponent. In particular the certificate at $\alpha=3$ below proves that **for every $\alpha\ge3$ the unique optimum matches distance two**, with $\cosh\kappa_*=2^{\alpha/2-1}$. All residuals at $r>2$ then have $p_r>f_r$. The $r=3$ term is $3^{-\alpha}-(2^\alpha-1)^{-2}$ and $\sum_{r\ge4}p_r=O(4^{-\alpha})$ by integral comparison. This proves the large-exponent asymptotic $\epsilon_*(\alpha)=3^{-\alpha}+O(4^{-\alpha})$ independently of the failed uniform bound below.

## 2. Finite-exponent certificate

For comparison with [Anand et al., Table 2 and Fig. 2](https://arxiv.org/html/2602.15933v2#A3), the infinite-sum optimum is as follows. The decimals in this table are rounded. Exact cost enclosures in units of $10^{-18}$ are in [the run output](../check_output.txt).

| $\alpha$ | crossing $n$ | $\kappa_*$ | $\epsilon_*$ |
|---:|---:|---:|---:|
|2.2|6|0.17856524|0.09473648|
|2.3|4|0.29518413|0.09823185|
|2.5|3|0.46944937|0.08819559|
|3|2|0.88137359|0.05245846|
|4.5|2|1.51213128|0.00826625|
|6|2|2.06343707|0.00146198|

In particular

$$
0.098231852949821226\le\epsilon_*(2.3)\le0.098231852950178372 .
$$

This agrees with the approximate 0.098 in Anand et al.'s main text at the quoted exponent. It contradicts the uniform $<0.095$ clause of [Qian, PC-10565, issue 4087, pinned Eq. (35)](https://github.com/H-Freax/physics-commons-submissions/blob/bd3a36b82880fa2f1ac5431f882132c822ff7492/PC-10565/submission/solution.md#L237). The [global certificate](global_fit.md) places the worst optimal residual strictly between 0.0985273895 and 0.0985273897.

[check_fit.py](check_fit.py) implements the following certificate. Put $x=e^{-2\kappa}$. Then $f_r=x^{r-1}/(1+\cdots+x^{r-1})^2$. For each $2\le n\le48$ bisect the crossing in $x$ to one unit of $10^{-18}$. All comparisons reduce to integers by raising positive quantities to the denominator of $\alpha$. Enclose the geometric sum, the numerator and the power law by outward integer rounding. For $r>M=4096$, convexity bounds the sum of the power law between

$$
\int_{M+1}^\infty y^{-\alpha}dy+\tfrac12(M+1)^{-\alpha}
\quad\text{and}\quad
\int_{M+1/2}^\infty y^{-\alpha}dy.
$$

The omitted Inozemtsev tail is bounded above by $x^M/(1-x)<10^{-18}$ at each candidate, including its upper enclosure. The absolute-error tail therefore differs from the power tail by at most this amount. For $x\ge x_{48}$ even the signed sum $\sum_{r=2}^{48}(f_r-p_r)$ exceeds the best upper bound, by monotonicity and the test at $x_{48}$. The winning intervals are strictly separated from the rest. The proof of globality uses Section 1.2.

### Independent lower bound without Theorem 1

For $\alpha=23/10$ the short [check_uniform.py](check_uniform.py) proves $E_\delta(\kappa)\ge0.097209274$ for every $\kappa$. Only monotonicity of each $f_r$ in $x$ is needed. Divide $[0,1]$ into 1,024 equal closed intervals. For each $r=2,\ldots,200$ compute $P=\lfloor10^9p_r\rfloor$ by integer tenth powers, and $L,U$ as the floors of $10^9 f_r$ at the left and right endpoints. The contribution in units of $10^{-9}$ is at least $\max(0,L-P-1,P-U-1)$. Sum these lower bounds within each cell and then minimize over cells. All omitted terms are nonnegative. This independent check suffices to exclude the claimed uniform 0.095 bound.

## 3. A spin structure factor bound

Set $\tau=Jt$, $S=\sigma/2$, and use open boxes of $L$ sites with dimensionless Hamiltonian $H=\sum_{i<j}f_{j-i}\mathbf S_i\cdot\mathbf S_j$. For the power-law version replace $f_r$ throughout by $p_r$. Take the tracial infinite-temperature ensemble (zero mean magnetization, all sectors). Write $\langle A,B\rangle=2^{-L}\mathrm{Tr}(A^\dagger B)$, $\dot A=i[H,A]$, and define

$$
N_q=\frac2{\sqrt L}\sum_j e^{iqj}S_j^z,\qquad
F_L(q,\tau)=\langle N_q,N_q(\tau)\rangle .
$$

This convention has $F_L(q,0)=1$. Take $L\to\infty$ first at each fixed time and set of parameters. Upper bounds below hold with $\limsup_L$ even without an existence assumption for the limit $F$. The real part removes any Fourier sign convention.

**Theorem 2.** Fix $\lambda>0$. In the Inozemtsev model let $\kappa\to0^+$ and $\tau\to\infty$ with $\kappa^2\tau\to0$. In the power-law model instead require $\delta\downarrow0$ and $\delta\tau\to0$. In either regime,

$$
\liminf\liminf_{L\to\infty}
[1-\mathrm{Re}\,F_L(\lambda/\tau,\tau)]
\ \ge\ \lambda^2/3-\lambda^4/40 .
\tag{3}
$$

In particular $\lambda=\sqrt{20/3}$ gives $\limsup\limsup_L\mathrm{Re}\,F_L\le-1/9$.
The two windows differ. The result for the fitted chain does not extend the power-law window by substitution.

### 3.1 Current and its square-summable approximation

For $i<j$ put $r=j-i$, $A_{ij}=(\mathbf S_i\times\mathbf S_j)^z$ and $u_{ij}=r^{-1}\int_i^j e^{iqy}dy$. Direct commutation gives $\dot N_q=iqK_q$ with

$$
K_q=\frac2{\sqrt L}\sum_{i<j}r f_r u_{ij} A_{ij}.
$$

Introduce $Q_q$ by replacing $r f_r u_{ij}$ by $H_r W_{ij}$ in this expression, where

$$
H_r=\kappa\coth(\kappa r),\qquad W_{ij}=u_{ij}(1-r/R)_+,\qquad
R=\lceil\sqrt{\tau}/\kappa\rceil .
$$

Here $H_r$ is a scalar kernel. Its constant tail at zero wave number motivates the taper, which simplifies the joint-limit estimates below. At nonzero $q$ one can also omit it because $|u_{ij}|\le\min(1,2/(|q|r))$, as used in the [stronger bound](critical_window.md). With the taper $R/\tau\to\infty$ and $\kappa^2R\to0$. For the power-law version use $H_r=1/r$, $W_{ij}=u_{ij}$ with no cutoff.

Pauli orthogonality gives the squared norm of a bond sum with the prefactor $2/\sqrt L$ as $1/(2L)$ times the sum of absolute squares of its coefficients. We have $r f_r\le1/r$ and $H_r^2\le r^{-2}+\kappa^2$. The squared tails above $r=m_0$ are bounded by a constant times $\sum_{r>m_0}r^{-2}+\kappa^2R$. Fixed-separation coefficients of the two operators coincide in the limit up to vanishing error, after removing their common phase. Consequently

$$
\|K_q-Q_q\|\to0,\qquad \|Q_q\|^2\to \zeta(2)/2=\pi^2/12
\quad(q=\lambda/\tau).
\tag{4}
$$

### 3.2 Computing the derivative norm

We show

$$
\lim\lim_{L\to\infty}\|\dot Q_q\|^2/q^2=\pi^4/80 .
\tag{5}
$$

**Single-site terms.** The same-bond commutator is $i[\mathbf S_i\cdot\mathbf S_j,A_{ij}]=(S_i^z-S_j^z)/2$. Up to the common factor $2e^{iqi}/\sqrt L$, the bulk coefficient of $S_i^z$ is

$$
\frac12\sum_{r\ge1} f_r H_r (1-r/R)_+\,
\mathrm{sinc}(qr/2)(e^{iqr/2}-e^{-iqr/2}),
\qquad \mathrm{sinc}(x)=\sin(x)/x .
$$

The power case uses taper one. Boundary terms vanish in mean square at fixed parameters as $L\to\infty$ by summability (first truncate the sum at a fixed distance, then bound the tail). After division by $q$ the coefficient tends to $i\zeta(2)/2$. For uniform tail control use Cauchy–Schwarz on $\sum r f_r H_r (1-r/R)_+$ and the estimates in (4). The single-site contribution to (5) is $\zeta(2)^2/4$.

**Three-site terms.** Let $i<j<k$, $a=j-i$, $d=k-j$, $s=a+d$. Suppress the common prefactor. Put $T_i=S_i^z\mathbf S_j\cdot\mathbf S_k$ and define $T_j,T_k$ cyclically. The coefficients of these three operators are

$$
\begin{aligned}
 B_i &= f_s H_a(W_{ij}-W_{jk})+f_a H_s(W_{ik}-W_{jk}) + D_{ad}W_{jk},\\
 B_k &= - f_s H_d(W_{jk}-W_{ij})-f_d H_s(W_{ik}-W_{ij}) - D_{da}W_{ij},\\
 B_j &= -B_i-B_k,\qquad D_{ad}=f_s(H_a+H_d)+f_a(H_s-H_d).
\end{aligned}
$$

For example the commutator of the $ik$ interaction with $A_{ij}$ gives $T_i-T_k$ after multiplication by $i$ (imaginary unit). Combining all six shared-site commutators yields the display. Hyperbolic addition gives $D_{ad}=0$ exactly, since $\coth x+\coth y=\sinh(x+y)/(\sinh x\sinh y)$ and $\coth(x+y)-\coth y=-\sinh x/(\sinh(x+y)\sinh y)$. In the power case $D_{ad}=(s^{-\delta}-a^{-\delta})/(ads)$, so its squared-sum norm is $O(\delta)$ by the bound $\delta\log(s/a)/(ads)$. Indeed $\log(s/a)\le\log(1+d)$. Thus $D/q\to0$ in this norm in the stated window.

After dividing out $q e^{iqi}$, at each fixed pair of spacings the limiting coefficients are

$$
(-i/(as),\ i/(ad),\ -i/(ds)),
$$

in site order. To justify passage through the double sum, use

$$
 |W_{ij}-W_{jk}|\le s\eta,\qquad |W_{ik}-W_{jk}|\le a\eta,
 \qquad \eta=|q|/2+1/R .
$$

These follow by pairing points at equal fractional coordinate in the two interval averages and using the taper's Lipschitz constant. The first difference vanishes unless $\min(a,d)\le R$ and the second unless $d\le R$. With $\eta/q$ bounded, the squared terms in $B_i/q$ other than the defect are therefore bounded up to constants by

$$
\frac{a^{-2}+\kappa^2}{s^2}\mathbf1_{\min(a,d)\le R}
\quad\text{and}\quad
\frac{s^{-2}+\kappa^2}{a^2}\mathbf1_{d\le R}.
$$

The parts independent of $\kappa^2$ have summable majorants. The rest have total mass $O(\kappa^2 R)$, by counting at most $2R$ pairs for a fixed $s$ in the first expression and at most $R$ per $a$ in the second. The same argument applies to $B_k$, and the power-law case uses the same majorants with $\kappa=0$, $R=\infty$. This proves convergence in squared-sum norm.

The common three-$z$ string cancels because the coefficients sum to zero. The remaining two strings per site choice are orthogonal, each of squared normalized Hilbert–Schmidt norm $1/64$. The prefactor and the number of translates therefore give the three-site contribution to (5) as

$$
\frac18\sum_{a,d\ge1}\left(\frac1{a^2s^2}+\frac1{a^2d^2}+\frac1{d^2s^2}\right)
=\frac{2\zeta(2)^2-\zeta(4)}8 .
$$

Here at fixed spacings the open-box translation factor is $(1-s/L)_+\to1$ and the preceding sums control the tail. Adding the single-site contribution gives (5).

### 3.3 From the current to a finite wave number

For every real $y$,

$$
\mathrm{sinc}^2(y/2)\ge 8/\pi^2-4y^2/\pi^4 .
$$

Equivalently $|\cos(y/2)|\le |1-y^2/\pi^2|$. For $0\le y\le\pi$ use concavity of $\sin(y/4)$ above its endpoint chord. For $y\ge\pi$ use $|\cos(y/2)|\le(y-\pi)/2\le y^2/\pi^2-1$. The case $y=0$ in the sinc bound follows by continuity.

At finite $L$ expand $Q_q$ in the energy matrix units. The squared norm of its time average weights each entry by $\mathrm{sinc}^2((E_j-E_k)\tau/2)$. Thus

$$
\left\|\tau^{-1}\int_0^\tau Q_q(v)dv\right\|^2
\ge\frac8{\pi^2}\|Q_q\|^2-\frac{4\tau^2}{\pi^4}\|\dot Q_q\|^2.
$$

Changing $Q$ back to $K$ changes the averaged norm by at most $\|K-Q\|$, which vanishes. Finally $1-\mathrm{Re}\,F_L=\|N_q(\tau)-N_q\|^2/2$ equals $(q\tau)^2/2$ times the squared norm of the averaged $K_q$. Equations (4) and (5) give (3). [check_spin.py](check_spin.py) compares the continuity equation, the three-site expansion and the derivative norm with direct six-site matrices. These are algebra checks only.

## 4. What the comparison can decide

Let $\delta\downarrow0$ and $\tau\to\infty$. By Theorem 1, $\tau=o(e^{2c/\delta})$ implies $\kappa_*^2\tau\to0$. This includes every diverging time bounded by a fixed power of $\epsilon_*^{-1}$. At $q=\sqrt{20/3}/\tau$, the fitted chain then has $\mathrm{Re}\,F\le-1/9+o(1)$.

Suppose the actual power-law profile at such times obeys $\mathrm{Re}\,F_{\rm power}(q,\tau)\to1$. A sufficient condition is a full normalized profile $C(x,\tau)=\ell^{-1}G(x/\ell)+e_x$ of width $\ell\to\infty$, $\ell=o(\tau)$, with $\sum_x C(x,\tau)=1$, $\sum_x|e_x|\to0$, locally bounded integrable $G$ and $\lim_{A\to\infty}\limsup_{\ell\to\infty}\ell^{-1}\sum_{|x|>A\ell}|G(x/\ell)|=0$. This follows by splitting at $|x|\le A\ell$, where $qx\to0$ uniformly and the absolute mass is bounded at fixed $A$, then taking $A\to\infty$. A full KPZ collapse with bounded metric factor and controlled tails would meet this test. Then

$$
\liminf |F_{\rm power}(q,\tau)-F_{\rm fit}(q,\tau)|\ge10/9.
$$

Thus on these scales a subballistic power-law profile and full-profile tracking of the optimal comparator cannot both hold. The unconditional power-law part of (3) also rules out such a profile when $\delta\tau\to0$. No nonnegativity of the real-space spin correlator was assumed.

The [critical-window supplement](critical_window.md) shows that full subballistic scaling of the fitted chain requires $\kappa_*^2\tau\to\infty$, including when the limiting constant in $\kappa_*^2\tau$ could have been nonzero. The [power-law supplement](power_window.md) studies bounded $\delta\tau$ for the actual chain. These are joint-limit obstructions to one interpretation of the proximity hypothesis. They leave the later power-law profile, a KPZ-shaped center with appreciable wings and indirect effects of nearby integrability open. Neither bound determines an exact crossover time. In particular one cannot substitute $\alpha=2.2$ and $\tau=400$ in a limiting inequality.

**Relation to earlier work.** [Anand et al.](https://arxiv.org/html/2602.15933v2#A3) proposed this objective, gave numerical fits and reported a slow crossover. [Qian's issue 4087](https://github.com/OpenRSI-Foundation/physics-commons/issues/4087) discusses distance-two matching, the large-exponent asymptotic, bare-current leakage and a near-endpoint second-moment bound. The coefficient-ratio argument in Section 1.2 is a direct application of the principle in [Biernacki and Krzyż, Lemma 1](https://bc.umcs.pl/Content/30632/PDF/czas4050_9_1955_8.pdf#page=2). We prove the needed special case above.

The hyperbolic kernel is the bulk Yangian kernel up to normalization and orientation, see [De La Rosa Gomez, MacKay and Regelskis, §4](https://arxiv.org/pdf/1610.01523#page=6). [Song et al., §II and Appendix A](https://arxiv.org/html/2503.15756v3) study total-current commutators and quasiballistic transport. [Ilievski and Prosen](https://arxiv.org/abs/1111.3830) give a Mazur-type bound using almost-conserved charges. [Bulchandani and Ha](https://arxiv.org/html/2407.08727v2#S4) predict ballistic transport at the Haldane–Shastry endpoint. In our normalization a uniform limiting velocity density on $[-\pi/2,\pi/2]$ would give the second and fourth moments $\pi^2/12$ and $\pi^4/80$. The sign of a Fourier component at that endpoint by itself is therefore unsurprising.

Our argument treats a nonzero wave number tied to the observation time and controls the joint limits, including the constant tail of the hyperbolic kernel in (C1)–(C3). It provides inequalities for the evolving structure factor without assuming the endpoint profile, a scattering rate, or the conclusions of the related submission. It leaves open a quantitative explanation of the measured finite-time window.
