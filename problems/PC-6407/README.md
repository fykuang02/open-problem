# PC-6407 · Finite-bias soliton gas at two time scales

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6407) · [Earlier contribution #7520 by Yixiong Chen](https://github.com/OpenRSI-Foundation/physics-commons/issues/7520)

## What changes at finite bias

Consider the nonlinear crossing equations of [Chen, §§2–4](https://github.com/Schuture/physics-commons-solutions/blob/2586a0880d97760c515cac8692d4579924993425/swarm/PC-006407/solution.md) with **all positive integer species**, independent Poisson or spacing-two Bernoulli initial data and fixed $0<m=\tanh h<1$. We use a completed graph at point-particle jumps, allowing the fraction of an atom at an endpoint to be specified by the crossing equation. This convention gives existence. Every bounded solution, including either extremal wall root when there are several, has the same limits below.

1. On time scale $T$ the wall and one-cut transfer converge jointly to $Z$ and $m|Z|/2$ in units $\sqrt T$, with $Z$ Brownian of variance rate $2D$. The mean spin profile converges on diffusive spatial intervals to $-(m/2)\operatorname{erf}(x/\sqrt{4Dt})$. This proves the fixed-bias asymptotics proposed in #7520 directly for the nonlinear equations, without assuming the images are close to their linearization.
2. At times $T+u\sqrt T$ the residual transfer
   $$
   R_T(u)=T^{-1/4}\left(Q_{T+u\sqrt T}-\frac m2|X_{T+u\sqrt T}|\right)
   $$
   has a new joint limit. Given the macroscopic path, it is a centered stationary Gaussian process with covariance
   $$
   \boxed{\ \mathcal K_Z(u-u')=\sum_{s\ge1}H_s^2 w_s
       \big(g_s|Z(1)|-v_s|u-u'|\big)_+\ } .
   $$
   At distinct positive macroscopic times the corresponding local processes are conditionally independent. Conditioning here describes the **joint limiting law**. It does not presume a Gaussian conditional law at finite time.
3. The averaged covariance $K_h(\ell)=\mathbb E\mathcal K_Z(\ell)$ decays as a stretched exponential on the logarithmic scale at $\Delta=1$. At $\Delta>1$ it has a power tail with a logarithmic factor and a nonconstant periodic coefficient. In the isotropic gas the small-bias decorrelation lag has scale $\sqrt T\,h^{-3/2}$ in the iterated limit. The function of scaled lag is given in §6.

The new time scale is visible by subtracting the measured wall motion from the transfer. Each species samples a noisy interval between two cuts. Between observations this interval translates. Its overlap with the old interval determines the covariance.

These statements concern the **classical kinetic theory**. There is no asserted equality to the finite-bias quantum Heisenberg chain. The proof fixes $h>0$ before taking $T\to\infty$. The simultaneous crossover at $h^3T=O(1)$, coherent melting at $m=1$, the microscopic pointwise spin density and the order-$\sqrt T$ covariance cancellation proposed in #7520 remain outside the proof.

## 1. Model and observables

Use $\eta=\operatorname{arcosh}\Delta\ge0$ and $v_s=e^{-\eta(s-1)}/s^2$ in the units of #7520. For each $s\ge1$ and direction $\sigma=\pm1$, independently, take either a Poisson measure of intensity $r_s/2$ on the line, or Bernoulli occupations with parameter $r_s$ on $2\mathbb Z+1$, where

$$
 r_s=\frac{\sinh^2 h}{\sinh^2((s+1)h)},\quad
 w_s=\begin{cases}r_s&\text{Poisson},\\ r_s(1-r_s)&\text{Bernoulli}.\end{cases}
$$

Let $I_{\sigma s}(a)$ denote the signed count from zero to $a$, and $F_{\sigma s}(a)=I_{\sigma s}(a)-r_sa/2$. At a jump allow the entire closed segment joining the two limits of the count. In bounding a supremum include both limits. At deterministic arguments use a fixed half-open convention unless solving the graph equations.

Set $M_{sb}=2\min(s,b)-\delta_{sb}$ and define, componentwise,

$$
 N_s(c;t)=-\sum_\sigma I_{\sigma s}(c_s-\sigma v_s t)
 =-r_s c_s+\xi_s(c;t),\qquad
 \xi_s(c;t)=-\sum_\sigma F_{\sigma s}(c_s-\sigma v_st).
$$

The cut at $x$ solves $c=x\mathbf1+M N(c;t)$. The wall obeys the same equation at the unknown point $x=X_t$ together with $X_t=-2\sum_s sN_s(c;t)$. Denote solutions at zero and at the wall by $c^0,c^W$. All use the **same** initial measures. The one-cut convention is

$$
 Q_t=-\operatorname{sgn}(X_t)\sum_s sN_s(c^0;t).
$$

Take $\operatorname{sgn}(0)=0$. These are the finite-bias equations in #7520, extending the point-particle image formulation of [Kethepalli, Urilyon and De Nardis, Eqs. (3)–(4)](https://arxiv.org/html/2611.33274v1). We study the equations themselves, including fractional endpoints. No uniqueness of a microscopic sorting prescription is assumed.

For the profile define the integrated spin in the positive vacuum convention by

$$
 A_t(x)=x/2+\sum_s s\left[N_s(c^x;t)-N_s(c^0;t)\right].
$$

This counts the background minus the spin of the particles in the interval, oriented from $0$ to $x$. The signed spin on $[x,y]$, $x<y$, is $2A_t(b)-A_t(x)-A_t(y)$, $b=\min(y,\max(x,X_t))$, by reversing the vacuum sign to the right of the wall. At an interior wall take its own solution. These definitions concern integrated intervals and do not require differentiating a discontinuous image map.

## 2. Dressing and existence of nonlinear solutions

Use the following formulas from #7520, Proposition 1. Write $r$ for the diagonal matrix of $r_s$, $\mathbf s$ for the vector of species indices, and

$$
 g_s=\frac{m\coth((s+1)h)}{1-r_s},\qquad
 H_s=\frac{(s+1)\coth((s+1)h)-\coth h}{1-r_s},\qquad
 L_{sb}=\frac2m H_{\min(s,b)}g_{\max(s,b)}-\frac{\delta_{sb}}{1-r_s}.
$$

They satisfy $(1+Mr)g=\mathbf1$, $(1+Mr)H=\mathbf s$, $(1+Mr)L=M$, and $1-2\sum_s sr_sg_s=m$. For a direct check, applying the second difference in $s$ to $\min(s,b)$ gives $-\delta_{sb}$. The two sequences $\coth((s+1)h)$ and $(s+1)\coth((s+1)h)-\coth h$ solve $f_{s+1}+f_{s-1}=2f_s/(1-r_s)$, with discrete Wronskian one. Substitution gives these identities using the values at zero and zero limiting slope of each difference between the bare and dressed functions. The scalar identity follows by sending $s\to\infty$ in the first equation.

In particular $g_s$ is bounded, $H_s=O_h(s)$, $|L_{sb}|\le C_h b$. All sums are absolutely convergent on bounded $c$ and noise sequences with $\|\xi\|_*=\sum_s s|\xi_s|<\infty$. The symmetric identity for $L$ also gives $L(1+rM)=M$ and $(1+Mr)^{-1}=1-Lr$ on bounded sequences. Thus the cut equations are equivalent to

$$
 c=g x+L\xi(c;t),\qquad
 \sum_s s N_s(c;t)=-\frac{1-m}{2}x+\sum_s H_s\xi_s(c;t).
$$

The wall uses $c^W=g X_t+L\xi(c^W;t)$ with $X_t=-(2/m)\sum_s H_s\xi_s(c^W;t)$. Consequently

$$
 Q_t-\tfrac m2|X_t|=
 -\operatorname{sgn}(X_t)\sum_s H_s\left[\xi_s(c^0;t)-\xi_s(c^W;t)\right].
 \tag{1}
$$

**Uniform a priori bounds.** For any fixed $p\ge2$, interval center $a$ and radius $B\ge1$,

$$
 \left\|\sup_{|y-a|\le B}|F_{\sigma s}(y)-F_{\sigma s}(a)|\right\|_p
 \le C_p\left[(B r_s)^{1/2}+(B r_s)^{1/p}\right].
 \tag{2}
$$

Apply the martingale maximal inequality separately to the two directions. For Poisson counts use the centered Poisson moment bound, obtained for even integer moments by expanding $\exp(\lambda(e^z-1-z))$, with no singleton powers and hence orders $\lambda,\ldots,\lambda^{p/2}$. For Bernoulli sums the same bound follows by expanding independent centered moments, with each repeated-index moment bounded by $2r_s$. Lattice centering adds $O(r_s)$ and endpoints at most two extra sites. Even integer $p$ suffice throughout, with interpolation or Lyapunov bounds for other moments.

Let $G(B)=\sum_{\sigma,s}s\sup_{|y|\le B}|F_{\sigma s}(y)|$. Minkowski and exponential decay of $r_s$ give $\|G(B)\|_p\le C_{p,h}\sqrt B$. In particular $G(B)=o(B)$ almost surely by dyadic summation. For $0\le t\le AT$, $|x|\le A\sqrt T$, $T\ge1$, both types of solution satisfy, with $U=\|c\|_\infty$,

$$
 U\le C_{h,A}\left(\sqrt T+G(AT+U+2)\right).
 \tag{3}
$$

The wall bound follows by eliminating $X_t$. If $U/\sqrt T\in[j,2j]$ for large $j$, Markov's inequality applied to (3) gives an upper bound $C_{p,h,A}j^{-p/2}$ on the probability that **any** such solution occurs. Summing dyadically and taking $p$ as large as needed controls all finite moments of the uniform normalized bound. The same argument controls $|X_t|/\sqrt T$ by its dressed formula.

**Existence.** First convolve the count functions with a smooth probability density supported in $[-\delta,\delta]$, $0<\delta<1$, symmetric so the linear part is unchanged. The right sides $gx+L\xi$ and $(L-2gH^\top/m)\xi$ map a sufficiently large closed ball of bounded sequences into itself by $G(B)=o(B)$, uniformly in $\delta$. They are continuous and compact there. Indeed, on the enlarged input interval the weighted sum of the component suprema is finite, and truncating the input of either linear operator gives a uniformly convergent sequence of finite rank maps. Schauder's theorem gives fixed points. The same compactness gives a subsequence converging in sup norm as $\delta\downarrow0$. Along a further diagonal subsequence the individual counts converge to values in their closed jump segments. The weighted tail bound passes the equations to the limit. For any bounded solution only finitely many species have nonzero raw counts almost surely on a bounded argument interval, since their expected total count is finite. Measurable choices at fixed observation points can for example be made on integer balls in increasing order, splitting the finitely many active coordinates at the observed jumps and selecting a vertex of the first feasible closed bounded linear system. Inactive coordinates are determined by the raw equations. The subsequent bounds apply to all choices.

## 3. The macroscopic limit

Let $B_s(u)$ be independent Brownian motions with variances $w_s v_s u$. For fixed $A$,

$$
 T^{-1/2}\xi(0;Tu)\ \Longrightarrow\ B(u),\qquad 0\le u\le A,
$$

in the weighted norm, with the usual continuous-limit interpretation for step paths. This follows from the independent-increment invariance principle for each fixed collection of species and (2) for the summable tail. We can replace 0 by every cut or wall image in this statement. Indeed, restrict first to $U\le K\sqrt T$ by (3). For each fixed species the perturbation changes the macroscopic argument of the centered counting process by at most $K/\sqrt T$, and its modulus of continuity in probability tends to zero by the same invariance principle. For the remaining species (2) bounds the weighted tail uniformly on the full macroscopic interval. Then let $K$ grow. This proves

$$
 \sup_{t\le AT}\sup_{\text{images}}\frac{\|\xi(c;t)-\xi(0;t)\|_*}{\sqrt T}
 \ \longrightarrow\ 0
$$

in probability and in each finite moment by (2)–(3), for $|x|\le A\sqrt T$ and for the wall. One may bound all suprema by the measurable counting-process moduli just used.

It follows jointly that

$$
 \begin{aligned}
 Z(u)&=-\tfrac2m\sum_s H_s B_s(u),\qquad
 D=\tfrac{2}{m^2}\sum_s H_s^2w_s v_s,\\
 \frac{(X_{Tu},Q_{Tu})}{\sqrt T}&\Longrightarrow
 \left(Z(u),\tfrac m2 |Z(u)|\right),\qquad
 \operatorname{Var}Z(u)=2Du .
 \end{aligned}
$$

This includes convergence of moments and of paths after linear interpolation on any deterministic rescaled grid with mesh tending to zero. The uniform approximation avoids any path regularity assumption on root selection. In particular the one-cut law for $Q_t/\sqrt t$ has density $2e^{-q^2/(m^2D)}/(m\sqrt{\pi D})$ on $q\ge0$. In the notation of [Gopalakrishnan et al.](https://arxiv.org/abs/2203.09526) the open-chain imbalance change is twice the one-cut transfer.

Similarly $A_{Tu}(x)=m x/2+o_{L^1}(\sqrt T)$ uniformly for bounded $x/\sqrt T$. Inserting the clipped wall into the signed interval formula shows that the mean spin on $[a\sqrt T,b\sqrt T]$, divided by $\sqrt T$, tends to

$$
 -\frac m2\int_a^b\operatorname{erf}\!\left(\frac y{\sqrt{4Du}}\right)dy,\quad u>0.
$$

This gives the profile in the weak spatial sense. It also explains why the mean can be computed without treating local counts as independent of the wall.

## 4. Mesoscopic fluctuations

Use a fixed macroscopic time $\tau>0$ and write $t_u=T\tau+u\sqrt T$ for bounded $u$. The dressed equations and §3 give jointly

$$
 \frac{c^0(t_u)}{\sqrt T}\Longrightarrow C=LB(\tau),\qquad
 \frac{c^W(t_u)}{\sqrt T}\Longrightarrow C+gZ(\tau)
$$

uniformly over these lags. To resolve the differences in (1), center the initial measures at the **deterministic** points $a_{\sigma s}=-\sigma v_s T\tau$. On each bounded spatial window the processes

$$
 T^{-1/4}\left[F_{\sigma s}(a_{\sigma s}+y\sqrt T)-F_{\sigma s}(a_{\sigma s})\right]
 \ \Longrightarrow\ W_{\sigma s}(y)
$$

are independent two-sided Brownian motions of variance density $w_s/2$, independent of the whole macroscopic limiting field. For a proof first fix finitely many species, observation windows and distinct $\tau$'s. The windows for a given direction and species become disjoint since $v_s>0$. Delete their centered increments from the macroscopic processes. By (2) the sup norm cost after division by $\sqrt T$ is $O_{L^p}(T^{-1/4})$ for this finite family. The remaining processes depend on disjoint initial variables from the windows. This proves joint independence in the limit, even when a window straddles an endpoint in a macroscopic count. The invariance principle for the local processes follows from the same independent counts as before.

Evaluating the local processes at the converging random arguments now gives the limiting residual

$$
 -\operatorname{sgn}(Z(\tau))
 \sum_{\sigma,s} H_s\big[
 W_{\sigma s}(C_s+g_s Z(\tau)-\sigma v_s u)
 -W_{\sigma s}(C_s-\sigma v_s u)\big].
 \tag{4}
$$

The sign is continuous almost surely at this nondegenerate Gaussian. For justification of the infinite sum, on $\sup U/\sqrt T\le K$ all local arguments lie within $(K+\sup |u|)\sqrt T$ of their deterministic centers. After the factor $T^{-1/4}$, the $L^p$ bound for the tail beyond $S$ is at most

$$
 C_{p,h}(1+K+\sup|u|)^{1/2}\sum_{s>S}s(r_s^{1/2}+r_s^{1/p})
$$

by (2). For unrestricted solutions apply this bound with moment $2p$ on successive dyadic ranges of $K$, using Hölder's inequality and the arbitrarily high moment bounds from (3). This gives convergence of the tails in every finite moment uniformly in $T$. It also handles the interpolation convention at atoms, including the difference between any two endpoint selections. The same reasoning gives joint convergence for compact lag intervals with the interpolation convention of §3.

Conditional on the macroscopic field, (4) is centered Gaussian. Two increments of the same Brownian motion have covariance given by signed overlap. Their orientations agree, their lengths are $g_s|Z(\tau)|$ and their separation is $v_s|u-u'|$. Summing over directions gives the boxed covariance, replacing $Z(1)$ by $Z(\tau)$. The conditional law depends only on the wall at that time. For Bernoulli data the conditional variance is $(1-m^2)|Z(\tau)|/4$ by the susceptibility identity in #7520, obtained by differentiating $1-2\mathbf s^\top r g=m$ and using $r_s'=-2r_s(1-r_s)H_s$.

An equivalent diagnostic uses transfer and wall **increments**. At a common positive lag $\ell$ from $T$, in units $T^{1/4}$, the two increments of $Q$ and $m|X|/2$ separately have conditional variance $m^2D\ell/2$. Their conditional covariance is

$$
 \sum_s H_s^2 w_s\big(v_s\ell-g_s|Z(1)|\big)_+ .
$$

Indeed the cut and wall representations now sample intervals of length $v_s\ell$ displaced by $g_s Z(1)$. Their endpoint corrections are $o_P(\sqrt T)$ in image coordinates, hence negligible for the centered local counts by continuity. The sign is constant with probability tending to one on the lag window. This joint law does not determine the smaller conditional mean correction that would be needed for the subleading variance of $Q_t$ alone.

## 5. Long lags of the limiting process

Set $\tau=1$, $Y\sim N(0,2D)$, $\psi(a)=\mathbb E(|Y|-a)_+$, and $\ell\ge0$. Then

$$
 K_h(\ell)=\sum_s H_s^2 w_s g_s\,\psi(v_s\ell/g_s),\qquad
 \psi(a)=2\sqrt{D/\pi}\,e^{-a^2/(4D)}-a\operatorname{erfc}(a/\sqrt{4D}).
$$

For fixed $h$, $H_s^2 w_s g_s\sim c_h s^2 e^{-2hs}$ with $c_h=4m\sinh^2 h\,e^{-2h}$, and $g_s\to m$. The following are large-lag statements **after** the process limit.

**Isotropic case.** For $\eta=0$,

$$
 \lim_{\ell\to\infty}\ell^{-2/5}\log K_h(\ell)
 =-\min_{a>0}\left(2ha+\frac1{4Dm^2a^4}\right)
 =-\frac{5h}{2}(2hDm^2)^{-1/5}.
$$

The Gaussian integral gives $\log\psi(b)=-b^2/(4D)+O(\log(2+b))$ for large $b$, by integration over a segment of width $1/b$ beyond the threshold for the lower bound and Gaussian decay for the upper bound. On compact subintervals of $s/\ell^{2/5}\in(0,\infty)$ this gives the stated rate uniformly. Above $M\ell^{2/5}$ the exponential species weight dominates, and below $\epsilon\ell^{2/5}$ the boundedness of $g_s$ gives an upper bound of order $\exp(-c\ell^{2/5}/\epsilon^4)$ times a constant. Sending $M$ up and $\epsilon$ down proves the result by a largest-term bound and a single term near the minimizer.

**Easy axis.** For $\eta>0$ let $b=b(\ell)>0$ solve $\ell=m b^2 e^{\eta(b-1)}$. Then

$$
 \begin{aligned}
 K_h(\ell)&=c_h b^2 e^{-2hb}
       \left[P(\{b\})+o(1)\right],\\
 P(a)&=\sum_{j\in\mathbb Z} e^{-2h(j-a)}
                  \psi(e^{-\eta(j-a)}).
 \end{aligned}
$$

In particular its order is $\ell^{-2h/\eta}(\log\ell)^{2+4h/\eta}$. For $s=\lfloor b\rfloor+j$ the threshold equals $(m/g_s)(b/s)^2e^{-\eta(j-\{b\})}$. On the upper side the normalized terms are dominated by a polynomial times $e^{-2hj}$, and on the lower side by $C e^{2h|j|}\exp(-c e^{2\eta|j|})$. This proves the uniform asymptotics by summation. The periodic coefficient is positive and nonconstant. Its $n$th Fourier coefficient is

$$
 \frac{\mathbb E|Y|^{p+1}}{\eta p(p+1)},\qquad
 p=(2h-2\pi i n)/\eta ,
$$

by changing variables to $e^{-\eta(j-a)}$ and integrating the positive-part function. Gaussian absolute moments are powers times a gamma function with no zeros. Thus discreteness persists even in the averaged covariance.

## 6. Isotropic small-bias limit of the lag law

Let $U(x)=(x\coth x-1)^2/\sinh^2 x$, $C_2=\int_0^\infty U(x)x^{-2}dx$, $Y_0\sim N(0,4C_2)$. Then $hD\to2C_2\simeq0.307684$ as in #7520, and for $\ell\ge0$ the new covariance limit is

$$
 \lim_{h\downarrow0}\sqrt h\, K_h(\ell h^{-3/2})
 =\int_0^\infty U(x)\coth x\,
   \mathbb E\left(|Y_0|-\frac{\ell\tanh x}{x^2}\right)_+dx .
$$

Indeed for $x=hs$ fixed, $H_s^2w_s\to U(x)$, $g_s/h\to\coth x$, and $v_s/h^2=x^{-2}$. The diffusion sum and the displayed covariance become Riemann sums of mesh $h$. For $hs\le1$, $1-r_s\ge3/4$ and $x\coth x=1+O(x^2)$ give $H_s^2w_s\le C(hs)^2$ and $g_s/h\le C/(hs)$. For $hs\ge1$ the first quantity is bounded by $C(1+hs)^2 e^{-2hs}$ and the second by a constant. These also control the expectation since $hD$ stays bounded. This establishes the limit for both initial ensembles.

The limiting function is positive at zero, decreases strictly and tends to zero. Thus any fixed fractional decay time of the residual covariance scales as $\sqrt T\,h^{-3/2}$ in original units in this order of limits. Its ratio to the age scales as $(h^3T)^{-1/2}$, consistent with the proposed crossover scale. Uniform control of the nonlinear equations down to that crossover would require an additional argument.

## Checks and sources

The [standard-library checks](check.py) verify the dressed matrix identities, the two signs of a five-time interval covariance by direct overlap integration, the isotropic small-bias limit and the periodic easy-axis coefficient at two fractional indices. Run `python -B -I -X utf8 check.py` here. [Output](check_output.txt) and [research log](log.md) are included. The numerical checks test formulas, while convergence follows from the arguments above.

The earlier [random-walk result](https://arxiv.org/abs/2203.09526) supplies the easy-axis comparison, [the soliton-gas paper](https://arxiv.org/abs/2611.33274) supplies the moving-image approach, and [#7520](https://github.com/OpenRSI-Foundation/physics-commons/issues/7520) supplies the finite-bias model and its dressing. [Krajnik's edge analysis](https://arxiv.org/abs/2612.05902) treats a reservoir expanding into vacuum. Its observable and initial condition differ from the two finite-density sides considered here.
