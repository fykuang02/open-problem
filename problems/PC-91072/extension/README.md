# PC-91072 · Exact correction for escaping critical moments in a cone

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091072/) · [Proposal #9480](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480) · [Soga #10151](https://github.com/OpenRSI-Foundation/physics-commons/issues/10151) · [Earlier study](https://github.com/fykuang02/open-problem/tree/34fc8ed90f12afde5feca90421367adfb9ac7a6c/problems/PC-91072) · [Checks](check.py) · [Output](check_output.txt) · [Log](log.md)

**Extension for $p>2$.** Under a bounded critical moment, the excess survival coefficient is the expected lifetime of the limiting centered walk times a one-step Brownian correction. This gives a necessary and sufficient condition for the original coefficient, including directions of drift arbitrarily close to a face. A family of walks in a wedge has an explicit continuous transition between a factor of $3/2$ and a factor of one, even though uniform integrability fails throughout the family.

[Zhang and Cui, §§12–13](https://github.com/DelicateNorman/cone-persistence/blob/acea1c7d2d63011416a204aac5a5ff029e456682/proof.md) already show by an example that a bounded critical moment alone is insufficient. [Soga's submission #10151](https://github.com/OpenRSI-Foundation/physics-commons/issues/10151) addresses the full exponent range with uniform integrability. Neither claim is being made as new here. This note addresses the larger bounded-moment class for $p>2$. The examples below do not contradict the original conjecture.

## 1. Statement

Keep the question's hypotheses. Thus $C$ is a proper open convex cone in dimension $d\ge2$ with $C^2$ spherical boundary. Independent steps of law $Z_j$ in row $j$ lie on $\mathbb Z^d$, have common positive definite covariance $\Sigma$ and means $m_j\in C$ for $j\ge1$, and converge in law to a centered step $Z_0$ with the same covariance. Assume $m_j\to0$ and irreducibility of the centered killed chain. Write $X_n$ for the position started at a fixed interior lattice site $x$, and $\tau$ for its first exit at a positive integer time.

Put $A=\Sigma^{-1/2}$. Use the positive first angular Dirichlet eigenfunction $\phi$ of $AC$, normalized in ordinary surface $L^2$, and $p(p+d-2)=\lambda_1$. Take **$p>2$** and replace uniform integrability by
$$
 M=\sup_{j\ge0}\mathbb E|Z_j|^p<\infty .
$$
Write
$$
 h(y)=|Ay|^p\phi(Ay/|Ay|),\qquad
 \kappa=\frac{2^{1-p}\pi^{d/2}}{\Gamma(p+d/2)},\qquad
 V(x)=\lim_{n\to\infty}\mathbb E_{0,x}[h(X_n);\tau>n].
$$
Extend $h$ by zero off $C$. Let $f_m(y)$ be the probability of never exiting $C$ for Brownian motion with drift $m\in C$, covariance $\Sigma$ per unit time and starting point $y$, also zero off $C$. Define
$$
 g_m(y)=\frac{f_m(y)}{\kappa h(m)},\qquad
 \Delta_j=\mathbb E g_{m_j}(Z_j)-\mathbb E h(Z_0).
$$

**Theorem.** As $j\to\infty$,
$$
 \frac{\mathbb P_{j,x}(\tau=\infty)}{\kappa h(m_j)}
       = V(x)+\mathbb E_{0,x}[\tau]\,\Delta_j+o(1).              \tag{1}
$$
In particular $\Delta_j$ is bounded with $\liminf_j\Delta_j\ge0$. The original asymptotic with coefficient $V(x)$ holds if and only if for **every** fixed $B>0$,
$$
 \lim_{R\to\infty}\limsup_{j\to\infty}
 \mathbb E[h(Z_j);\,R<|Z_j|\le B/|m_j|]=0.                      \tag{2}
$$
Condition (2) tests only large inward steps on or below the inverse-drift length. The angular weight matters. Neither steps outside $C$ nor steps much longer than this scale can contribute a limiting excess at bounded $p$th moment.

## 2. Uniform estimates for a single jump

For every $B<\infty$ there are constants $c_B,C_B>0$ such that
$$
 c_B h(y)\le g_m(y)\le C_B h(y)
       \qquad (|y|\,|m|\le B).                                  \tag{3}
$$
The ratio $g_m(y)/h(y)$ tends to one uniformly for interior endpoints as $|y|\,|m|\to0$. For all $m$,
$$
 0\le g_m(y)\le C |y|^p \min\{1,(|y|\,|m|)^{1-p}\},             \tag{4}
$$
with value zero at the origin. For each $D<\infty$,
$$
 \lim_{r\to\infty}\ \sup_{\substack{|y|\ge r,\ |u|\le D\\m\in C}}
 \frac{|g_m(y+u)-g_m(y)|}{|y|^p}=0.                              \tag{5}
$$

**Brownian bridge.** The change of time $t=s/(1-s)$ and multiplication by $1-s$ turn the whitened path into a unit-time bridge from $Ay$ to $Am$. The centered Gaussian part has bridge covariance. Since $C$ is a cone, survival equals the ratio of killed to free unit-time heat kernels at these endpoints. This identity holds at each pair of interior endpoints by the bridge law up to $1-\epsilon$ followed by the approximate identity at the terminal point.

For $r=|Ay|$, $s=|Am|$ the killed kernel is
$$
 e^{-(r^2+s^2)/2}(rs)^{1-d/2}\sum_{i\ge1}
 I_{\nu_i}(rs)\phi_i(Ay/r)\phi_i(Am/s),\qquad
 \nu_i=\sqrt{\lambda_i+(d/2-1)^2},
$$
by [Bañuelos and Smits, Lemma 1](https://www.math.purdue.edu/~banuelos/Papers/cones.pdf). The ordered angular eigenfunctions have $C^1$ norms bounded by a polynomial in $1+\lambda_i$ by iterating global Dirichlet $W^{2,q}$ estimates and Sobolev embedding. The Hopf lemma gives $|\phi_i|\le C(1+\lambda_i)^b\phi$ on the spherical domain. Domain comparison with the sphere bounds $\lambda_i$ below by $c i^{2/(d-1)}-C$. For $rs$ in a bounded interval, the Bessel series divided by its leading term $(rs/2)^{\nu_i}/\Gamma(1+\nu_i)$ is bounded by $\exp((rs)^2/4)$ and tends to one as $rs\to0$, uniformly in $i$. After dividing by the free kernel and $h(y)h(m)$, the inverse gamma factor thus gives summable domination. Only the first mode remains in the small-product limit, with coefficient $\kappa$ because $\nu_1=p+d/2-1$. This proves the uniform limit and the upper half of (3).

For the lower half use $f_m(y)=f_{t m}(y/t)$ for $t>0$ and take $t=|y|$. The two whitened endpoints are now bounded when $|m|\,|y|\le B$. Split the killed kernel at time $1/2$ and integrate the intermediate point over a fixed small ball strictly inside $AC$ near the vertex. Choose its radius and location so that each half-time kernel, rescaled to unit time, has sufficiently small endpoint product for the first-mode lower estimate. Its free kernel factor is bounded below. The integral of the square of the positive harmonic factor over this ball is positive. The full free kernel is bounded above, which proves the lower estimate.

**Large product.** Write $\delta(m)=\operatorname{dist}(m,C^c)$. For a supporting half-space whose inward unit normal $a$ satisfies $a\cdot m=\delta(m)$, the half-line survival formula gives
$$
 f_m(y)\le 1-\exp[-2(a\cdot y)\delta(m)/(a^{\mathsf T}\Sigma a)]
 \le C|y|\delta(m),\qquad y\in C .
$$
The Hopf bound and homogeneity give $h(m)\ge c |m|^{p-1}\delta(m)$, proving (4) with (3). To prove (5), put $t=|y|$. On $t|m|\le B$ the functions $g_{tm}$ are uniformly Lipschitz on the annulus $1/2\le|z|\le2$, including across the boundary by zero extension. Indeed on this annulus the same Bessel series after division by $h(tm)$ has uniformly summable first derivatives in $z$. A radial derivative costs at most a factor $C_B(1+\nu_i)$ by the power series, and angular derivatives have the polynomial bound above. The local bound suffices for short line segments in the annulus. By scaling $g_m(tz)=t^p g_{tm}(z)$ the normalized difference is at most $C_B D/t$. On $t|m|>B$ it is at most $C B^{1-p}$ by (4) when $B>2$ and $t>2D$. Let $B$ grow after $r\to\infty$.

The bound in (4) and fixed-site convergence immediately give boundedness of $\Delta_j$ and the lower limit by truncation. For every fixed $R$ the contribution from $|Z_j|\le R$ converges to the corresponding centered expectation of $h(Z_0)$, by convergence of lattice masses. The part $|Z_j|>B/|m_j|$ contributes at most $CM B^{1-p}$ for $B>1$. The two-sided comparison (3) on the intermediate region now gives $\Delta_j\to0$ if and only if (2).

## 3. The fixed-time correction

By [Denisov and Wachtel, Theorems 2 and 3(a)](https://arxiv.org/pdf/2112.10244) after whitening, $V(x)$ exists and $\mathbb E_{0,x}\tau<\infty$. Indeed $p>2$ gives the required second logarithmic moment and the survival tail bound at fixed $x$ is $O_x(n^{-p/2})$. The smooth angular boundary supplies their distance estimates. Interior asymptotics and irreducibility give $V(x)>0$.

Fix $n$. For any subsequence with $\Delta_j\to\Delta$ we claim
$$
 \lim_j \mathbb E_{j,x}[g_{m_j}(X_n);\tau>n]
 =\mathbb E_{0,x}[h(X_n);\tau>n]
     +\Delta\,\mathbb E_{0,x}(\tau\wedge n).                      \tag{6}
$$

Split paths according to how many of their $n$ increments exceed a fixed radius $L$ in norm. On the event of at least two such steps, (4) bounds the integrand by $C_{n,x}(1+\sum_i |Z_{j,i}|^p)$. For every summand in the sum there is at least one **other** large step. Independence and the moment bound show that this event contributes $O_{n,x,M}(L^{-p})$ uniformly in $j$, including for the centered $h$ expectation. On the event of no large step, passage to the limit is immediate.

For exactly one large step at index $i$, freeze the other $n-1$ increments of norm at most $L$. Ignore paths killed before $i$. For a value $z$ of the distinguished step, the positions from $i$ through $n$ are $z+u_i,\ldots,z+u_n$ with bounded, fixed shifts. Put
$$
 B_m(z)=g_m(z+u_n)\prod_{a=i}^n\mathbf1_C(z+u_a).
$$
Then $B_m(z)-g_m(z)=o(|z|^p)$ uniformly in $m$ as $|z|\to\infty$. This follows from (5) at $u_n$ if all positions survive. Otherwise the same estimate at any failed position applies because its shifted value is zero. Therefore the expectation of this difference on $|Z_j|>L$ converges to its centered counterpart with $h$ replacing $g_m$. To justify this, truncate at a second radius $L'$ and use the uniform little-oh times $M$ beyond $L'$, keeping $L,n$ fixed. More explicitly, set $D=|x|+(n-1)L$ and let $\omega_D(R)$ be the supremum of $|g_m(z+u)-g_m(z)|/|z|^p$ over $|z|>R$, $|u|\le D$ and inward $m$. By (5), $\omega_D(R)\to0$. The tail expectation of the absolute difference is at most $M\omega_D(L')$ for every frozen path, and the same bound holds for $h$ by the fixed-site limit. The unshifted expectation on $|Z_j|>L$ converges to $\mathbb E[h(Z_0);|Z_0|>L]+\Delta$.

Summing over the finitely many frozen choices gives the centered contribution plus $\Delta$ times the probability under row zero that the prefix survives to $i-1$ and all steps except $i$ have norm at most $L$. As $L\to\infty$ these factors sum to $\sum_{i=1}^n\Pr_{0,x}(\tau>i-1)=\mathbb E_{0,x}(\tau\wedge n)$. This proves (6). The extra lifetime factor counts **all** opportunities for one large step before killing.

## 4. Passing to infinite time

The [uniform block estimate below](#6-uniform-block-estimate) supplies an integer $R\ge2$ and a deterministic $\epsilon_k\to0$ such that for every sufficiently late row,
$$
 \left|\frac{\mathbb P_{j,x}(\tau=\infty)}{\kappa h(m_j)}
  -\mathbb E_{j,x}[g_{m_j}(X_{R^k});\tau>R^k]\right|\le\epsilon_k .       \tag{7}
$$
It uses only the bounded critical moment. Apply (6) at $n=R^k$ on a subsequence where $\Delta_j$ converges and then let $k$ grow in (7). The two centered quantities on the right of (6) tend to $V(x)$ and $\mathbb E_{0,x}\tau$. Since $\Delta_j$ is bounded this proves (1) along the whole sequence. The equivalence with (2) follows from Section 2 and $\mathbb E_{0,x}\tau>0$.

## 5. Explicit transition in a wedge

Use $C=\{x_1>x_2>0\}$ and $v=(2,1)$ as in the counterexample of Zhang and Cui. Here we use another base walk to compute the two constants exactly. The centered law places mass $1/8$ at each of the four axial unit vectors and $1/2$ at zero. It has covariance $I/4$ and is irreducible in the wedge by moving down to the second coordinate one, then left to $v$, with reverse paths also allowed. Thus $A=2I$, $p=4$ and
$$
 h(x)=64\sqrt{8/\pi}\,x_1x_2(x_1^2-x_2^2),\qquad \kappa=\pi/192 .
$$
Extend the polynomial for the next calculation. It is discrete harmonic for the axial walk and vanishes on both faces. The first exit lands exactly on a face, so $V(v)=h(v)$. The polynomial $Q(x)=x_2(x_1-x_2)$ has one-step expected increment $-1/4$ and also vanishes on the faces. Stopping at $n\wedge\tau$ gives $\mathbb E\tau\le4Q(v)=4$. By the martingale isometry and finite mean lifetime the stopped positions converge in $L^2$ to the exit position. Consequently the quadratic expectations converge and $\mathbb E_{0,v}\tau=4$.

For $N\to\infty$ choose $0<a_N\le\sqrt N/4$ and drift $m=(a_N/N,a_N/N^2)$. Put $b=1/(8N^4)$, $d_N=2bN^2-m_1m_2\ge0$. Define the step distribution as follows.

* Give the single atom $Nv$ mass $b$ and the two atoms $\pm(1,-1)$ mass $d_N/2$ each.
* For $i=1,2$ give $\pm e_i$ mass $(q_i\pm r_i)/2$, where $q_i=1/4+m_i^2-bN^2v_i^2-d_N$ and $r_i=m_i-bNv_i$.
* Place the remaining mass at zero.

The masses are nonnegative for large $N$ since $q_i\to1/4$, $r_i\to0$ and the remaining mass tends to $1/2$. Direct summation gives mean $m$ and covariance exactly $I/4$. The fourth moments are bounded, but the distant atom contributes $|v|^4/8$ to every sufficiently far fourth-moment tail as $N$ grows. The drift approaches a face at slope $1/N$.

If $a_N\to\rho\in[0,\infty]$, then
$$
 \boxed{\displaystyle
 \lim_N\frac{\Pr_{N,v}(\tau=\infty)}{\kappa h(v)h(m)}
 =1+\frac12\,\frac{1-e^{-8\rho}}{8\rho}
          \left(\frac{1-e^{-4\rho}}{4\rho}\right)^2 .}             \tag{8}
$$
Use continuous endpoint values. Thus the limiting factor is $3/2$ at zero, strictly decreases with $\rho$, and tends to one at infinity.

Only $Nv$ contributes to the limiting correction, by convergence on the bounded support of the other atoms. By scaling, its contribution to $\Delta_N$ is $g_{Nm}(v)/8$. For $\rho=0,\infty$ use (3)–(4). For $0<\rho<\infty$ use the reflection identity in this wedge, for $w=Nm$,
$$
 f_w(v)=4e^{-4v\cdot w}\det\!\left[\sinh(4v_iw_j)\right]_{i,j=1,2}.
$$
Indeed antisymmetrize the free Gaussian kernel over independent sign changes and the permutation of coordinates. The result vanishes on the two reflection walls and has the correct initial mass in the chamber, hence is the killed kernel by the reflection principle. Division by the free kernel gives the formula. As $w_1\to\rho$, $w_2\to0$ the numerator $f_w(v)$ divided by $w_2$ tends to $16e^{-8\rho}(\sinh(8\rho)-2\sinh(4\rho))$. Meanwhile $\kappa h(v)h(w)/w_2\to1024\rho^3$. Dividing and factoring the hyperbolic functions gives the product in (8). The factor of $1/2$ results from $4/8$ in (1).

## 6. Uniform block estimate

Here are the details of (7), adapted from [my earlier $p>2$ study](https://github.com/fykuang02/open-problem/blob/34fc8ed90f12afde5feca90421367adfb9ac7a6c/problems/PC-91072/README.md). The moving Brownian normalization and smoothing by an earlier block come from [Zhang and Cui, §§4–11](https://github.com/DelicateNorman/cone-persistence/blob/acea1c7d2d63011416a204aac5a5ff029e456682/proof.md). The argument below explicitly separates the bounded-moment comparison from the fixed-time passage in Section 3.

Fix an interior unit vector $e$. Suppress the row index and write $f=f_m$. It is increasing in the cone order by path translation. For real $n\ge1$, put $F_n=f(nm+\sqrt n\,e)$. Uniformly in $n$ and $a\ge1$,
$$
 F_{an}\le C_0 a^{p/2}F_n,\qquad
 f(nm+\sqrt n\,v)\le C F_n(1+|v|)^p.                                \tag{9}
$$
In fact over time $(a-1)n$ a centered Brownian path from $\sqrt n\,e$ stays in $C$ and ends in $\sqrt{an}(e+C)$ with probability at least $c a^{-p/2}$ for large $a$. Rescale to unit time and integrate the killed kernel of Section 2 over a small ball about $3Ae$, starting at $Ae/\sqrt{a-1}$. Adding the cone-valued deterministic term $m(n+t)$ up to that time gives the first inequality by the Markov property. For bounded $a$ use monotonicity and a fixed larger $a$. Choose $\sqrt a=C'(1+|v|)$ so $\sqrt a\,e-v\in C$ for the second bound. Also $F_1\le f(2e)=O(h(m))$ for late rows by (3).

For centered sums $S_N$ of $N$ steps in a row, every event $E$ on the same probability space obeys
$$
 \mathbb E[|S_N/\sqrt N|^p;E]\le C\{\Pr(E)^{1/2}+N^{1-p/2}\}.       \tag{10}
$$
Split each centered step at norm $\sqrt N$ and recenter both parts. The truncated part has bounded variance and $2p$ moment at most $C N^{p-1}$ by using its bounded second moment. Its normalized sum therefore has bounded $2p$ moment by Rosenthal's inequality. Use Cauchy–Schwarz on $E$. The large part has variance $O(N^{1-p/2})$ and bounded $p$ moment, hence its normalized sum has $p$ moment at most $C[N^{1-p/2}+(N^{1-p/2})^{p/2}]$. This proves (10) with a constant independent of the row.

Over $N$ time units one can couple the linearly interpolated walk and Brownian motion of equal mean and covariance with sup discrepancy at most $N^{1/2-\eta}$ except on an event of probability at most $C N^{-\eta}$ for some $\eta>0$. To see this, set $r=\min(p,3)$, $u=(r-2)/(2r)$. A centered sum over $\ell$ steps divided by $\sqrt\ell$ couples to its Gaussian counterpart with expected distance $O(\ell^{-u})$. Indeed smoothing a Lipschitz test of constant one by a Gaussian of width $\delta$ costs $O(\delta)$ and bounds its second and third derivatives by $O(\delta^{-1})$ and $O(\delta^{-2})$. The error beyond quadratic Taylor order is bounded by $C|h'|^r\delta^{1-r}$ for an increment $h'$, taking the smaller of the second and third order bounds. Replacing one summand at a time cancels through quadratic order. Use $\delta=\ell^{-u}$ in $C(\delta+\ell^{1-r/2}\delta^{1-r})$ and first Wasserstein duality. Split the $N$ steps into $\lfloor N^\beta\rfloor$ nearly equal blocks with independent endpoint couplings, filling in conditional paths. In units $\sqrt N$ the expected maximum accumulated endpoint discrepancy is $O(N^{\beta/2-u(1-\beta)})$. The expected maximum excursion within blocks of the centered paths is $O(N^{-\beta(1/2-1/r)})$ by Doob's and Rosenthal's inequalities, summing the $r$th moments across blocks. Both bounds save a power with $\beta=u/(2(1+u))$, so Markov's inequality proves the coupling assertion.

At $n=R^k$ for an integer $R\ge2$ set
$$
 Y_n=(X_n-nm)/\sqrt n,\quad U_n=\mathbb E[f(X_n);\tau>n],\quad
 W_n=F_n\mathbb E[(1+|Y_n|)^p;\tau>n].
$$
Put $\lambda=\min(\eta/2,p/2-1)>0$, independently of $R$. We use
$$
 |U_{Rn}-U_n|\le C_R n^{-\lambda}(W_n+W_{n/R}),\quad k\ge1,
 \qquad W_{Rn}\le B_0 W_n+C_R U_n,                                \tag{11}
$$
the latter for sufficiently large $n$ depending on $R$, with $B_0$ independent of $R$.

For the first inequality condition on an alive start $y=nm+\sqrt n\,v$. On the good coupling event over $(R-1)n$ steps, translated Brownian paths from $y\pm d_n\sqrt n\,e$ bracket the walk in the cone order with $d_n=C_R n^{-\eta}$ sufficiently large in constant. Convexity preserves survival on interpolation. This orders the killed terminal $f$ values, the lower value taken as zero if its start is outside. The killed Brownian expectations equal $f$ at the respective starting points. On the bad event, (9), (10) and the Gaussian moment estimate bound all terminal contributions by $C_R F_n(1+|v|)^p n^{-\lambda}$. This leaves the difference of $f$ at the two translated starting points.

For this nonnegative difference averaged over survivors at $n$, drop the killing between $n/R$ and $n$. Given $Y_{n/R}=w$, couple the new endpoint to its Gaussian version with standardized position $w/\sqrt R+G$, where $G$ has covariance $(1-1/R)\Sigma$. Use (10) on the bad event as above with $w$ in place of $v$. On the good event enlarge the two shifts by another $C_R n^{-\eta}$ in standardized units and apply monotonicity. The Gaussian difference can now be integrated without restricting the event. Move the shifts to the Gaussian density, whose gradient at arguments translated by a bounded amount is at most $C_R(1+|z|)e^{-c_R |z|^2}$. The integral is at most $C_R F_n(1+|w|)^p n^{-\eta}$ by (9). Applying (9) between $n/R$ and $n$ proves the first inequality of (11).

For the second inequality condition on $Y_n=v$ on survival. Without further killing, the $L^p$ norm of $1+|Y_{Rn}|$ is at most $C+|v|/\sqrt R$ by Rosenthal's inequality. When $|v|\ge C\sqrt R$ this gives a contribution at most $2^p C_0 F_n(1+|v|)^p$ by (9). In the remaining range of $v$, if $y$ has clearance at most $\epsilon\sqrt n$, a supporting half-space has inward normal $a$ with $a\cdot y\le\epsilon\sqrt n$ and $0<\sqrt n\,a\cdot m\le C\sqrt R+\epsilon$. The conditional survival probability is bounded by the bad-event probability plus the probability of Brownian survival in that half-space for scaled time $R-1$ from height $\epsilon+O_R(n^{-\eta})$. This tends uniformly to zero as $n\to\infty$ then $\epsilon\downarrow0$ by one-dimensional reflection, since scaled drift is bounded and projected variance bounded away from zero. Using (10) on the survival event, for sufficiently small $\epsilon(R)>0$ and sufficiently large $n$ the weighted contribution is at most $F_n$.

Finally for bounded offsets with clearance at least $\epsilon\sqrt n$, $f(y)\ge c_R F_n$. In scaled units require the centered Brownian fluctuation over one time unit to remain in a thin tube about the segment from zero to $2e-v$. The corresponding position before adding the new drift runs from $y/\sqrt n$ to $\sqrt n\,m+2e$ with clearance uniformly bounded below by convexity. The new drift adds a cone vector, and the endpoint dominates $nm+\sqrt n e$ in original units. The tube has uniformly positive probability by compactness of the displacement set and Brownian full support. Thus this part costs at most $C_R f(y)$. This proves (11) with $B_0=\max(1,2^p C_0)$.

Normalize $U_{R^k},W_{R^k}$ by $\kappa h(m)$ and call the resulting sequences $a_k,b_k$. Choose $R^\lambda>B_0+1=:B$. On every fixed initial range they are uniformly bounded by (9) and the bounded critical moment. With $M_k=1+\max_{i\le k}a_i$, iteration of (11) yields $b_k\le C_R B^k M_k$. Therefore $M_{k+1}\le M_k(1+C_R(B/R^\lambda)^k)$. This product is bounded and the successive changes of $a_k$ are uniformly summable.

At fixed row the strong law gives $X_n/n\to m\in C$. Along an infinitely surviving path the distance to the complement diverges. Hence $f(X_n)\to1$ since a fresh Brownian path with this drift lies in the cone eventually almost surely and the initial compact segment fits after a sufficiently deep translation. Bounded convergence identifies the fixed-row limit of $a_k$ with the normalized probability in (7). Uniform summability finishes its proof.

## 7. Scope and checks

The zero-drift harmonic normalization and fixed covariance are essential inputs to this argument. The larger-class correction has only been established here for $p>2$, for which the centered expected lifetime is finite. The exponent range, tail condition and example should be kept distinct from the original question about uniformly integrable families.

Run `python -I -B -X utf8 check.py` in this directory. The script tests fixed covariances, the discrete harmonic and exit polynomials, the reflection factor and finite-history jump counting. It uses no simulation of an infinite lifetime.
