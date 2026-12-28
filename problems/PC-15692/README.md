# PC-15692 · Saturation of absolute Burgers exponents in a separated cutoff limit

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015692/) · [Research record](log.md) · [Finite checks](check.py) · [Output](check_output.txt)

**Proposed partial result.** I obtain a bifractal law for the full nonlinear stationary equation along an explicit family of joint limits. In this family, departures from the dimensional exponent occur precisely above order $3/|\beta|$. At these orders, fixed-amplitude negative increments carry a leading contribution. The argument does not assume a power law for the shock strengths, close a moment hierarchy or require the existence of a stationary solution at infinite cutoff.

Take the circle of length $2\pi$, fix $\alpha=-\beta\in(0,1)$ and $D>0$, and let $K$ be the integer forcing cutoff. Write

$$
du=(\nu u_{xx}-u u_x)\,dt+\partial_x dW,\qquad
W(t,x)=\sqrt D\sum_{k=1}^K k^{-1-\alpha/2}
(B_k(t)\cos kx+\widetilde B_k(t)\sin kx)
$$

with independent standard Brownian motions. The force covariance per unit time is $F_K(r)=D\sum_{k\le K}k^{-\alpha}\cos(kr)$. Use any adapted stationary solution with spatial mean zero, smooth in space at positive viscosity for finite $K$. Brackets include uniform spatial averaging and expectation. Set $S_p(r)=\langle|u(x+r)-u(x)|^p\rangle$ for $p>0$.

### Statement

Suppose

$$
K\to\infty,\qquad 0<\nu\le K^{-48},\qquad r\downarrow0,\qquad Kr\to\infty.
\tag{1}
$$

Then for each fixed $p>0$,

$$
\lim \frac{\log S_p(r)}{\log r}=\min\{p\alpha/3,1\}.
\tag{2}
$$

For $p>3/\alpha$ the result is stronger. There exist $c_p,C_p,c_0>0$ with

$$
c_p r\le \left\langle |\delta_r u|^p\,\mathbf1_{\{\delta_r u<-c_0\}}\right\rangle
\le S_p(r)\le C_p r,\qquad \delta_r u=u(x+r)-u(x).
\tag{3}
$$

Moreover the part with $|\delta_r u|\le\lambda$ is $o(r)$ in the successive limits (1) then $\lambda\downarrow0$. Fixed-size positive increments are negligible at this scale. In the one-unit inviscid comparison used below, the negative tail is produced by downward jumps. This is a mechanism for saturation, with no universal prefactor asserted.

The restriction in (1) is deliberately conservative. It also allows an iterated limit taking viscosity small first. Estimates below give no claim when forcing extends deeply into the dissipative range, or about slowly varying factors in (2). The exponent is defined logarithmically, so (2) does not assert pure power asymptotics. The issue of nontrivial forcing-dependent exponents appears in [the original discussion](https://arxiv.org/pdf/nlin/0310022) and [the multifractal analysis, Sec. III.1](https://arxiv.org/pdf/nlin/0005050). The endpoint computations in [Mitra et al., note 15](https://arxiv.org/pdf/nlin/0406049) and [the Monte Carlo study](https://arxiv.org/pdf/1104.1435) do not give (2) for the interior exponents. [Boritchev's white-forcing estimates](https://arxiv.org/pdf/1201.5567) treat spatially smooth forcing. Although each finite cutoff here is smooth, its smoothness norms diverge, and estimates with uncontrolled dependence on those norms would not suffice. I use only the signed third-order balance from the hierarchy studied by [Xie](https://arxiv.org/pdf/2103.12310). The new steps proposed here are an upper tail uniform in $K$, a matching mechanism for large drops, and their transfer to (1).

## 1. An estimate along tilted lines

All estimates here are on one time interval $[0,1]$, resetting $W(0)=0$. Write $H=(1+\alpha)/2$. Fix

$$
1/2<h<H,\qquad 0<\theta<1/2,\qquad \delta>0,\qquad
b=\theta-\delta/2,\qquad b+h>1.
$$

For each finite $K$ there is a random $M$ with moments of every finite order bounded independently of $K$ such that, for each interval $I$ of length $\tau$, intercepts $a,a'$ and slope $v$,

$$
Z_I(a,v)=\int_I dW(t,a+vt),\qquad
\|Z_I(\cdot,v)\|_{C^h}\le M(1+|v|)^\delta\tau^\theta .
\tag{4}
$$

The norm includes the supremum. The time differential is taken in the field alone. For a finite-energy path $\gamma$ on $I=[s,t]$, the pathwise definition is

$$
\mathcal W_I(\gamma)=W(t,\gamma(t))-W(s,\gamma(s))
-\int_s^t W_x(l,\gamma(l))\dot\gamma(l)\,dl.
\tag{5}
$$

This agrees with the Gaussian integral on deterministic affine paths. It allows the eventual minimizers to depend on the entire noise. There is no stochastic integral of an anticipative integrand in the proof.

**Uniform moments and support.** Here are details of (4), including a small-ball property needed later. For any subset of modes with indices $\ge J$ choose $h<h'<H$. The standard deviation of a parameter increment of $Z_I$ between $(a,v)$ and $(a',v')$ is bounded by

$$
C\tau^{1/2} J^{-(H-h')} (|a-a'|+|v-v'|)^{h'} .
$$

Indeed use $|e^{ikx}-e^{iky}|\le 2(k|x-y|)^{h'}$ and sum $k^{-2-\alpha+2h'}$. The bound without the last factor holds at one point. Cover the parameter strip by rectangles $[0,2\pi]\times[m,m+1]$, $m\in\mathbb Z$. On each rectangle and for each dyadic time interval of length $2^{-j}$ take the value at a corner and all nearest grid increments in parameter meshes of relative sizes $2^{-l}$, $l\ge0$. Multiply increments by $2^{lh}$, and all these variables by $2^{j\theta}(1+|m|)^{-\delta}$. Their $\ell^q$ norm has $q$th mean norm bounded by $C_q J^{-(H-h')}$ for all sufficiently large $q$. In fact the three geometric or summable factors after raising to power $q$ are

$$
2^{j(1-q(1/2-\theta))},\qquad
2^{l(2-q(h'-h))},\qquad (1+|m|)^{-q\delta}.
$$

The supremum of the weighted coordinates times a fixed constant suffices as $M$. Telescoping successive grid approximations controls the parameter Hölder norm, and splitting any interval into at most two dyadic intervals at each scale gives the time bound. Continuity for finite $K$ follows from (5). Taking $q$ arbitrarily large proves the stated moments.

For every $\xi>0$, the probability of (4) with $M\le\xi$ is bounded below independently of sufficiently large $K$. Choose $J$ large enough that the high-mode part is below half the threshold with probability at least $1/2$. The fixed low-mode weighted array is a centered Gaussian random element in a separable $\ell^q$ space. A small ball at zero has positive probability. Indeed some ball of arbitrarily small radius has positive mass by separability, and two independent copies landing there have difference distributed as $\sqrt2$ times the original array. Independence from the high modes proves the assertion. The same conclusion holds for the residual after subtracting a prescribed time integral of a deterministic square-integrable drift in the first mode. The finite low-mode laws with and without this shift are equivalent by the Brownian drift formula. The pulse below is piecewise constant in time, so equivalence also follows directly by shifting Gaussian interval increments and leaving the bridges unchanged.

### From lines to paths

Let $\gamma(l)=vl+g(l)$, with $g$ absolutely continuous, and $E=\int_I|\dot g|^2$. For any constant $a$,

$$
|\mathcal W_I(\gamma)-Z_I(a,v)|
\le C M(1+|v|)^\delta\tau^\theta
\left(|g(s)-a|^h+(\tau E)^{h/2}\right).
\tag{6}
$$

Freeze $g$ at left endpoints on successive equal dyadic partitions of $I$, keeping the tilt $v$. Refining intervals of length $d=\tau 2^{-j}$ changes the sum by at most

$$
CM(1+|v|)^\delta d^{\theta+h/2}
\sum_{J\text{ in partition}}\left(\int_J|\dot g|^2\right)^{h/2}
\le CM(1+|v|)^\delta\tau^{\theta+h/2} E^{h/2}2^{-j(\theta+h-1)}.
$$

This is summable. At finite $K$ the sums converge to (5). In the integration-by-parts expression on each subinterval, the endpoint jumps of the frozen intercept contribute the Riemann sums for $-\int W_x\,dg$, by continuity and finite variation. The terms along the tilted parts give $-\int W_x v\,dl$. This proves (6), also for random choices of paths on the same event.

## 2. The inviscid comparison and its one-sided modulus

For a periodic initial potential $U_0$ define the comparison potential at time one by

$$
U^0(x)=\inf_{\gamma(1)=x}
\left\{U_0(\gamma(0))+\frac12\int_0^1|\dot\gamma|^2+\mathcal W_{[0,1]}(\gamma)\right\}.
\tag{7}
$$

Use absolutely continuous lifts, with periodic initial data and all windings. In this application $U_0$ is smooth. Existence follows by coercivity from (6) with $v=0$, weak lower semicontinuity of the kinetic term and continuity of (5) under uniform convergence and weak $L^2$ convergence of velocities. A straight path from an initial minimum to $x$ of length at most $\pi$ gives an upper comparison. Consequently every minimizer has total kinetic integral at most $P(M)$, with $P$ here and below a fixed polynomial upper bound in $1+M$ independent of $U_0$ and $K$.

For any subinterval $I$ let $v$ be the mean velocity of a minimizing lift and $E_I=\int_I|\dot\gamma-v|^2$. Replacing the path by its chord there and using (6) gives

$$
E_I/2\le CM(1+|v|)^\delta\tau^\theta(\tau E_I)^{h/2}
\le P(M)\tau^b(\tau E_I)^{h/2}.
$$

The last step uses $|v|\le\tau^{-1/2}P(M)$. Thus

$$
E_I\le P(M)\tau^{2s-1},\qquad
s=\frac{1+b}{2-h}>1.
\tag{8}
$$

In particular the velocity has a continuous representative. Averages over nested half-intervals differ by at most $P(M)\tau^{s-1}$ by Cauchy–Schwarz. Summing at each endpoint of any interval and using differentiation almost everywhere gives a Hölder representative with this modulus. If the action noise on an interval has constant $M\le1$ and the total kinetic integral is bounded by $R$, the deviation of either endpoint velocity from its interval chord velocity is at most

$$
C_R M^{1/(2-h)}\tau^{s-1}.
\tag{9}
$$

This follows by retaining the power of $M$ in the first inequality and summing the same geometric series.

Now change the endpoint by $\pm r$ along a linear ramp over the last $\tau=r^{1/s}$ units of time. Compare each new path and the old one to the **same** affine chord of the old path in (6). The ramp adds at most $2r^2/\tau$ to twice the previous residual energy. The two linear kinetic terms cancel in the sum. Since $\tau^b r^h=r^2/\tau$,

$$
U^0(x+r)+U^0(x-r)-2U^0(x)\le P(M)r^{1+\gamma_*},
\quad \gamma_*=1-1/s=\frac{b+h-1}{1+b}.
\tag{10}
$$

The same comparison for one sign includes the linear term $\pm r v$. Thus $U^0$ is Lipschitz and at every differentiability point $u^0=\partial_x U^0$ equals the terminal velocity of any minimizing path there. These conclusions use the chord convergence in (8).

Successive halving of a forward difference quotient gives
$(U^0(x+r)-U^0(x))/r\le u^0(x)+P(M)r^{\gamma_*}$ at differentiability points, by (10) at the midpoint. Halving backwards at the other endpoint gives

$$
u^0(x+r)-u^0(x)\le A r^{\gamma_*},\qquad \|u^0\|_\infty\le A,\qquad A=P(M)\ge1.
\tag{11}
$$

The uniform bound also follows from (8) and the unit-interval velocity average. The exponent $\gamma_*$ can approach $\alpha/3$ from below. Use a new choice of parameters for each fixed desired accuracy. Constants need not stay bounded as that accuracy improves.

## 3. A tail estimate from recovery between drops

Let $w$ be any periodic function satisfying (11) at points of a common full-measure set. Write $\mathbb P_x$ for normalized length and $g=\gamma_*$. For $0<r<1$ and $0<\lambda\le2A$,

$$
\mathbb P_x(|w(x+r)-w(x)|>\lambda)\le
\min\{1,C_g r(A/\lambda)^{1/g}\}.
\tag{12}
$$

Indeed put $d=(\lambda/(2A))^{1/g}$ and take $m=\lfloor d/r\rfloor$. When $d<2r$ use the trivial bound with the constant enlarged. Otherwise no positive step can exceed $\lambda$. Count the $J$ drops larger than $\lambda$ in the $m$ successive steps from $x$. The parts before, between and after those drops can each recover at most $\lambda/2$ by the one-sided estimate over their entire lengths. Therefore

$$
w(x+mr)-w(x)\le -J\lambda+(J+1)\lambda/2.
$$

Integrating in $x$ gives $\mathbb E_x J\le1$ and proves (12). This argument permits many overlapping small shocks.

Integrating the tail, then averaging the finite moments of $A$, gives

$$
\mathbb E\mathbb E_x|\delta_r u^0|^p\le C_{p,g}
\begin{cases}
r^{pg},&pg<1,\\
r(1+|\log r|),&pg=1,\\
r,&pg>1.
\end{cases}
\tag{13}
$$

For $p>1/g$ the contribution from $|\delta_r u^0|\le\lambda$ is at most $C r\lambda^{p-1/g}$ by (12). That of positive increments is at most $Cr^{pg}$ by (11).

## 4. Returning to the stationary viscous solution

We compare on a **single time unit**, taking $U_0$ in (7) to be the primitive of the actual initial velocity. The comparison field need not be stationary. This avoids any passage to an infinite-past inviscid action.

For a random variable $X$, the notation $X=O_{\rm m}(a)$ means $\|X\|_{L^q}\le C_q a$ for each fixed $1\le q<\infty$, uniformly in $K,\nu$. On a unit time interval
$B=1+\sup_t\|W(t)\|_{C^4}=O_{\rm m}(K^4)$ by summing the Brownian maximum bounds mode by mode. Use the same estimate on the preceding unit interval.

**Rough polynomial bounds at fixed cutoff.** Write the viscous primitive as $U^\nu=V+W$ choosing its additive function of time so that

$$
V_t=\nu V_{xx}+\nu W_{xx}-\tfrac12(V_x+W_x)^2 .
\tag{14}
$$

For $p_0=V_{xx}$, $u=V_x+W_x$,

$$
(p_0)_t+u(p_0)_x=\nu(p_0)_{xx}-(p_0+W_{xx})^2-uW_{xxx}+\nu W_{xxxx}.
$$

At a maximum $P=\max p_0\ge0$, $\|u\|_\infty\le 2\pi(P+B)$ since $\int u=0$ and $u_x\le P+B$. The upper time derivative of $P$ is at most $-P^2/4+CB^2$ for $\nu\le1$. Comparison with $C'(B+1/t)$ from the start of the interval yields, at time one,

$$
\sup u_x,\ \|u\|_\infty=O_{\rm m}(K^4).
\tag{15}
$$

Applying this on the preceding interval gives $\operatorname{Lip}(U_0)=O_{\rm m}(K^4)$ independently of any earlier gradient.

**Uniform potential comparison.** Equation (14) has the following elementary backward control representation at time one. Let $\mathcal B$ be an auxiliary standard Brownian motion independent of the fixed field and initial data, and set $X_l=x+\int_0^l a_j\,dj+\sqrt{2\nu}\mathcal B_l$. Minimize over adapted finite-energy drifts the auxiliary expectation of

$$
U_0(X_1)+\int_0^1
\big[\tfrac12 a_l^2+a_l W_x(1-l,X_l)+\nu W_{xx}(1-l,X_l)\big]\,dl.
\tag{16}
$$

The value is $V(1,x)$. Indeed applying Itô to $V(1-l,X_l)$ and adding the running cost leaves the square $(a_l+u(1-l,X_l))^2/2$, attained at the negative feedback velocity. At zero viscosity (16) becomes the deterministic minimum in (7) minus $W(1,x)$ by reversing time in (5).

Put $L_0=1+B+\operatorname{Lip}(U_0)$. In each optimization the optimal expected drift energy is at most $C L_0^2$ by comparison with zero drift, the oscillation bound on $U_0$, and completing a square in the running cost. Evaluate (16) with the same drift but with its Brownian displacement deleted. The error in expected cost is at most $C\sqrt\nu L_0^2$ by the path Lipschitz bounds and Cauchy–Schwarz for $\sup|\mathcal B|$ and the drift energy. Every resulting drift realization gives a valid deterministic competitor. Conversely the deterministic optimizer can be used as an adapted drift in (16). This proves the pathwise bound, uniform in $x$,

$$
\Delta=\|U^\nu(1)-U^0\|_\infty\le C\sqrt\nu L_0^2
=O_{\rm m}(\sqrt\nu K^8).
\tag{17}
$$

No deterministic replacement of a random endpoint is used to construct an adapted competitor.

**From potentials to velocities.** For a coarse bound at finite $K$, shift an optimizer of (7) by $\pm rl$ over the entire interval $0\le l\le1$. In (5) the second difference of the endpoint term costs $\le B r^2$, that of the integral costs $\le C B r^2(1+\|\dot\gamma\|_2)$, and the kinetic term costs $r^2$. Thus (10) also holds with exponent one in place of $\gamma_*$ and constant $O_{\rm m}(K^4)$, using the cutoff-independent energy bound of Section 2. Both velocities consequently satisfy a one-sided Lipschitz estimate with common constant $J=O_{\rm m}(K^4)$ by (15) and halving. Take $J\ge1$.

For either velocity $w$, the spatial $L^1$ distance to its average on a forward interval of length $d\le1$ is at most $Jd$, since its positive increments are bounded by $Jd$ and mean increments vanish. Comparing the two averages by (17), and using $d=\nu^{1/4}$, gives

$$
\|u(1)-u^0\|_{L^1_x}\le 2Jd+2\Delta/d
=O_{\rm m}(\nu^{1/4}K^8)=O_{\rm m}(K^{-4}).
\tag{18}
$$

The viscous velocity is bounded above by its backward average plus $Jd$ and below by its forward average minus $Jd$. Hence its supremum norm is at most $A+Jd+2\Delta/d=O_{\rm m}(1)$. All spatial norms use normalized length. In particular the initial velocity also has uniform moments by stationarity.

For $p\ge1$ the difference of the absolute moments of the increments is $O_p(K^{-4})$ by (18), the uniform supremum moments and the power difference inequality. The same estimate holds for positive parts raised to $p$. For $0<p<1$ the error is $O_p(K^{-4p})$ by subadditivity and Jensen. Here the subscript on the big O denotes dependence on fixed $p$. These errors are negligible in (13) under (1). Also, for $p>1/g$ and fixed $\lambda>0$,

$$
\left\langle|\delta_r u|^p\mathbf1_{\{|\delta_r u|\le\lambda\}}\right\rangle
\le C r(2\lambda)^{p-1/g}+O_{p,\lambda}(K^{-4}).
\tag{19}
$$

Indeed use the power comparison where $|\delta_r u^0|\le2\lambda$, and (18) with Markov's inequality elsewhere. This already proves the small-increment and positive-increment estimates in the statement.

## 5. A large drop with probability bounded away from zero

Here we show that the rare tail in (12) actually carries order $r$ probability for some fixed positive threshold. The construction uses only a first-mode pulse and small residual **action** on the next unit of time. Small residual velocity forcing in a smooth norm would have a probability that need not be uniform in $K$.

By stationarity and Section 4 choose $R$ such that $\operatorname{osc}U_0\le R$ has probability at least $1/2$, independent of the subsequent noise. By the support argument of Section 1, with probability bounded below independently of sufficiently large $K$ the action noise on this next unit is a deterministic potential pulse plus a residual satisfying (4) with $M\le\xi$. Up to an irrelevant spatial constant, take the potential in the action to be

$$
\frac{L}{d}(1-\cos x)\mathbf1_{[0,d]}(t),\qquad
0<d\le1/4,\quad L>0,\quad 0<\xi\le1.
$$

The three parameters are fixed below, without dependence on $K,\nu,r$. For any endpoint, compare the minimizer with the path staying at zero through the pulse then proceeding along the shortest straight lift to the endpoint. Its kinetic cost is at most $\pi^2/[2(1-d)]$. By (6) at zero tilt the residual noise cost of any path of kinetic integral $E$ is bounded in absolute value by $C\xi(1+E^{h/2})$. Consequently for every optimizer, simultaneously for all endpoints,

$$
\int_0^1|\dot\gamma|^2+\frac Ld\int_0^d(1-\cos\gamma(l))\,dl\le C_R,
$$

where $C_R$ does not depend on the pulse strength or duration. Choose $L$ large enough that at some time in the pulse the path is within $\pi/32$ of a multiple of $2\pi$. Next choose $d$ so small that $(d C_R)^{1/2}<\pi/32$. At the end of the pulse, every optimizer thus starts its last segment at some lift of $y$ with $|y|\le\pi/16$.

For $x\in[\pi/2,3\pi/2]$, the last-segment displacement has the form $z=x-y+2\pi j$. Comparison with the shortest lift from $y$ on this segment gives

$$
z^2\le\min_{i\in\mathbb Z}|x-y+2\pi i|^2+C_R'\xi
$$

by the kinetic lower bound and the same residual estimate on that interval. To change winding keep the pulse prefix on the circle and use the new lift thereafter. For sufficiently small $\xi$, only $j=0,-1$ are possible. Only $0$ is possible for $x\in[\pi/2,5\pi/8]$, and only $-1$ for $x\in[11\pi/8,3\pi/2]$ by the fixed gap in squared distances there. Both candidate displacements have magnitude at least $7\pi/16$ throughout the middle half-circle. By (9) on $[d,1]$ the terminal velocity differs from $z/(1-d)$ by at most $C_R''\xi^{1/(2-h)}$. Take $\xi$ still smaller. At differentiability points $|u^0(x)|\ge1$ on the middle half-circle, with positive sign on the indicated left band and negative sign on the right band. The terminal-velocity identification applies since the pulse vanishes near time one.

For small enough $r$, the set with $u^0(x)\ge1$ and $u^0(x+r)\le-1$ has length at least $r$ on this event. Integrate the difference of the positive-sign indicators at $x$ and $x+r$ from $\pi/2$ to $3\pi/2-r$. The difference telescopes to $r$ by the two boundary bands. Also, the finite-$K$ one-sided Lipschitz bound makes $u^0(x)-Jx$ nonincreasing up to a null set, so the sign change across a gap in velocities indeed involves a downward jump. This argument does not presume that every large negative increment samples exactly one shock.

After averaging, (18) changes the probability bound by at most $O(K^{-4})$ when relaxing the threshold from a drop of two to a drop strictly greater than one. Thus $\langle\mathbf1_{\{\delta_r u<-1\}}\rangle\ge c r$ under (1). Together with (13) and Section 4 this proves (3) for $p>3/\alpha$ by choosing $g$ close enough to $\alpha/3$. The particular threshold one is in the chosen velocity units and the constant $c$ may be extremely small.

## 6. Recovering the low and intermediate orders

For completeness the signed third-order law with these conventions is

$$
\langle(\delta_r u)^3\rangle=-6\int_0^r F_K(t)\,dt+6\nu S_2'(r).
\tag{20}
$$

Apply Itô to the stationary two-point correlation $C(r)=\langle u(x)u(x+r)\rangle$. The advective term is $\partial_r\langle(\delta_r u)^3\rangle/6$ by spatial integration by parts, the viscous term $2\nu C''$, and the quadratic variation $F_K(r)$. Integrate from zero and use $S_2=2(C(0)-C(r))$. Energy balance gives $\nu\langle u_x^2\rangle=F_K(0)/2$. These finite-cutoff identities can also be obtained by integrating in time first, localizing and then taking expectations. The energy equality has an integrable stochastic term by the uniform velocity moments, giving finite expected dissipation. The correlation calculation in weak spatial form then uses only those moments and the energy bound.

Cauchy–Schwarz and Section 4 give $|\nu S_2'|\le C\sqrt{\nu K^{1-\alpha}}=o(r^\alpha)$. Meanwhile

$$
r^{-\alpha}\int_0^r F_K(t)\,dt
=D r\sum_{k=1}^K\frac{\sin(kr)}{(kr)^{1+\alpha}}
\longrightarrow D \int_0^\infty\frac{\sin t}{t^{1+\alpha}}\,dt>0.
$$

Use the integrable envelopes $t^{-\alpha}$ near zero and $t^{-1-\alpha}$ at infinity, and pair alternate sine lobes for strict positivity. Thus $S_3\ge c r^\alpha$. This concerns fixed noise amplitude and would change if a cutoff-dependent normalization were imposed to hold the total injection fixed.

By (13) and (18), $\liminf \log S_p/\log r\ge\min(p\alpha/3,1)$ on sending $g\uparrow\alpha/3$. For $p\ge3$, monotonicity of moment norms and Section 5 give $S_p\ge\max(c_p r^{p\alpha/3},c_p' r)$. For $0<p<3$ fix $3<q<3/\alpha$ and write $3=a p+(1-a)q$. Hölder interpolation yields

$$
c r^\alpha\le S_3\le S_p^a S_q^{1-a}
\le C S_p^a r^{(1-a)qg}.
$$

This bounds the limsup exponent by $(\alpha-(1-a)qg)/a$, tending to $p\alpha/3$. This proves (2), including the critical order, with no assumption on the signs of even-order hierarchy terms.

## 7. What can be checked and what remains open

The proposed mechanism is a cap on the frequency of large drops imposed by recovery on a periodic domain, together with an event producing macroscopic jumps. It is compatible with a signed third moment fixed by the forcing. At $p>3/\alpha$ the small increments cannot carry a positive fraction in the successive limits of (19). This does not identify a unique shock-strength distribution.

The strong viscosity condition was used for (18) and (20). It was chosen for a short comparison proof and is unlikely to be sharp. At comparable dissipation and forcing lengths the crude $C^4$ comparison loses control. The analysis also excludes $\beta=-1$ and $\beta=0$, assumes fixed $D$, and does not prove existence of a nonzero asymptotic prefactor for any absolute moment.

Run **python -I -B -X utf8 check.py** in this directory. The script checks the exponent identities with rational arithmetic, tests the drop count on overlapping sawteeth and verifies the factor of six in (20) with a trigonometric polynomial. It also prints finite sine sums next to the continuum integral $\Gamma(1-\alpha)\sin(\pi\alpha/2)/\alpha$, obtained by integration by parts and the damped cosine integral. These examples keep $Kr=32$ to illustrate finite-range error. They are not a sequence satisfying (1) or a simulation of the stochastic PDE.
