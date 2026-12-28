# A directional obstruction to the random-probe limit for a missing quasiperiodic site

**PC-91253 · Partial result.** A failure of the proposed error limit would force a specific rare event. After deleting a selected near-boundary site, a bounded statistic of the other sites would have to maintain a nonzero average along the selected tangent for a growing distance, even after subtracting its local spatial average. For independent test directions that event has probability $O(1/L)$ at length $L$. For the actual tangents it would have probability bounded below along a subsequence, even at $L=R/\log R$.

We also prove three unconditional statements. Nearly parallel pairs at angular scale $R^{-2/3-\delta}$ contribute $o(1)$ to the **third** factorial moment on bounded bands, including antiparallel pairs. The normalized deterministic risk has $\liminf M p_R\ge\pi/8$. Its subsequential limits form a closed interval, with a modulus of continuity under relative changes of observation radius. These statements leave the error ratio open.

## Setup and previous results

Set $r=1/8$, $\alpha=(\sqrt5-1)/2$, $c_i=\alpha i\bmod\mathbb Z^2$. The common phase $U$ has uniform area distribution on the flat unit torus. The observed bits are $\mathbf1_{\{d(U,c_i)<r\}}$ for $0<\|i\|_\infty\le R$. The Bayes risk for the bit at zero is $p_R$. With the $M=4R(R+1)$ observed centers replaced by revealed independent uniform centers the averaged risk is $e_M$.

[Zhang and Cui, issue 11221](https://github.com/OpenRSI-Foundation/physics-commons/issues/11221) give a [pinned analysis](https://github.com/DelicateNorman/quasiperiodic-site-prediction/blob/449ba0f8a6fee2221e72cb37cae88444323966f1/proof.md). We use the following results and notation from that analysis, with the needed arguments summarized below. Set $m=Mr$, $\Lambda_R=\{i:\|i\|_\infty\le2R\}$, and

$$
 z_i=(x_i,\theta_i,h_i),\quad x_i=i/R,\quad
 c_i-U=(r+h_i/m)n_{\theta_i},\qquad n_\theta=(\cos\theta,\sin\theta)
$$

using shortest lifts and ignoring null ties. Put $\Xi_R=\sum_{\Lambda_R}\delta_{z_i}$ and $\mu=dx\,d\theta\,dh/4$ on $[-2,2]^2\times S^1\times\mathbb R$.

* Their Proposition 6 gives the first two factorial moment limits $\mu,\mu^{\otimes2}$ on bounded offset bands. Indeed polar coordinates give the first. Away from coincidence and tangency the Jacobian for the two radial offsets is $m^2|\sin(\theta_i-\theta_j)|$. Equidistribution of $(i/R,c_i)$ follows by geometric sums on rectangles. In the difference vector $r(n_{\theta_j}-n_{\theta_i})$ the angle Jacobian $r^2|\sin(\theta_i-\theta_j)|$ cancels the sine, with the same two branches. The factor $R^4r^2/m^2$ tends to $1/16$. Section 3 below gives additional estimates on the singular regimes.
* Propositions 3–5 give $Me_M\to C_*>0$ and show that convergence of $\Xi_R$ to the Poisson process of intensity $\mu$ suffices for $Mp_R\to C_*$. The argument averages hidden sites over $T_R=\{i:\|i\|_\infty\le R/4\}$. Their shared observation block bounds the diameter of compatible phases. A conditional entropy estimate, recalled in Section 4, controls the loss with large diameter. For bounded offsets and scaled displacements $v=m(V-U)$ the circles tend to lines $n_\theta\cdot v=h$. Inside a fixed ball the posterior area fractions thus converge under point process convergence, outside null selection boundaries. The bounded second moment of the mark count allows averaging. Removing a selected Poisson mark leaves independent lines of intensity $d\theta\,dh$ in its index neighborhood, giving precisely the random benchmark.

The variance problem for translated thin annuli studied by [Colzani, Gariboldi and Gigante](https://arxiv.org/abs/1807.06889) uses a different sampling model. A caution from the theory of line processes is [Kallenberg's counterexample to Davidson's conjecture](https://doi.org/10.1017/S0305004100053949). Stationarity, second-order integrability and absence of parallel lines alone do not force a Cox process. The criterion here compares two explicit finite sampling laws and uses a quantitative exceptional-direction estimate. It requires no classification of stationary line processes.

## 1. A necessary concentration event

Use a fixed nonnegative smooth function $f$ on the mark space of compact offset support. Define the bounded field with the $i$th point deleted,

$$
 F_{-i}(U)=\exp\!\left[-\sum_{j\in\Lambda_R,\ j\ne i}f(z_j(U))\right].
$$

Write $F$ for the field with all points included. Define $D_J$ to be spatial averaging on the torus by displacements $v/m$ with $v$ uniform in the disk $|v|\le J$. For a fixed direction parameter $\phi$ write

$$
 T_{L,\phi}G(U)=\frac1{2L}\int_{-L}^{L}
       G(U+t\tau_\phi/m)\,dt,\qquad
 \tau_\phi=(-\sin\phi,\cos\phi).
$$

The angle in this formula stays fixed along the segment. Compare two sampling laws.

* Under $P_0$, $i$ is uniform in $\Lambda_R$, $U$ is area-uniform, and $\phi$ is uniform on $S^1$, all independent.
* Under $P_b$, start with independent uniform $i,U$, condition on $|h_i|\le b$, and set $\phi=\theta_i(U)$. The marginal on $i$ stays uniform.

**Theorem 1.** If the ratio in the problem fails to tend to one, there are a fixed test $f$, constants $b,J,\epsilon,\eta>0$ and a subsequence such that for **every** choice $L=L_R\to\infty$ with $L=o(R)$, along that subsequence eventually

$$
 \mathcal E_R=\left\{|T_{L,\phi}(I-D_J)F_{-i}(U)|>\epsilon\right\},
 \qquad
 P_b(\mathcal E_R)\ge\eta,\qquad
 P_0(\mathcal E_R)\le C J/(\epsilon^2 L). \tag{1}
$$

In fact failure of convergence of the marked process to the proposed Poisson process is equivalent to the existence of such a witness. The test deletes the distinguished site before **both** averages. Its dependence on $U$ restricts its use to a diagnostic on the model.

### Independent direction estimate

For a fixed $i$, Parseval bounds the independent-direction mean square by $C J/L$ when $L\ge J$. For a torus frequency $k$ put $s=2\pi|k|/m$. The disk subtraction has multiplier at most $\min(2,Js)$ in modulus, by $|1-e^{iy}|\le |y|$. The segment multiplier is $\operatorname{sinc}(Ls\cos\psi)$ up to angular origin, with $\operatorname{sinc} y=\sin(y)/y$. Its mean square over $\psi$ is at most $C\min(1,1/(Ls))$ by integrating $\min(1,(Ls|\cos\psi|)^{-2})$. For $s>0$,

$$
 \min(4,J^2s^2)\min(1,1/(Ls))\le 4J/L .
$$

The zero frequency cancels, and $\|F_{-i}\|_2\le1$. This proves the last bound of (1). It holds for any bounded input with that norm, independently of how it was constructed.

### A discrepancy detected by deleting one point

For a smooth compactly supported nonnegative mark test $a$, put $A(U)=\sum_i a(z_i(U))$ and $\mu a=\int a\,d\mu$. Unless the Poisson convergence holds, there are fixed $a,f$ and a subsequence on which

$$
 \left|\mathbb E\sum_i a(z_i) F_{-i}
           -(\mu a)\mathbb E F\right|\ge \delta>0. \tag{2}
$$

To see this, suppose all discrepancies tend to zero, and take $f=tg$ for any nonnegative smooth compactly supported $g$ and $0\le t\le1$. With $H_R(t)=\mathbb E e^{-t\Xi_R(g)}$, use the weight $a=g e^{-tg}$ in (2). This gives
$-H_R'(t)=(\mu(g e^{-tg}))H_R(t)+o(1)$ pointwise. The derivatives are bounded by the first moment of $\Xi_R(g)$. Integrate with the scalar integrating factor and apply dominated convergence to obtain $H_R(1)\to\exp[-\mu(1-e^{-g})]$. These are the Poisson Laplace functionals. The first moment bounds give tightness on compact bands, and smooth functions suffice by approximation. This proves (2).

### Subtracting the local mean

For each fixed $J\ge1$, the two factorial moment limits imply

$$
 \limsup_{R\to\infty}\mathbb E |D_J A-\mu a|^2 \le C_a/J. \tag{3}
$$

Indeed $D_J A$ can be replaced in $L^2$ by $\sum_i a_J(z_i)$ where

$$
 a_J(x,\theta,h)=\frac1{\pi J^2}
       \int_{|v|\le J}a(x,\theta,h-n_\theta\cdot v)\,dv.
$$

For fixed $J$, Taylor expansion on the enlarged band gives uniform $O_{a,J}(1/m)$ error per mark, and the band count has bounded second moment. We have $\mu a_J=\mu a$ and $\|a_J\|_\infty\le C_a/J$ by the projected disk density. Thus the limiting variance is $\mu(a_J^2)\le C_a/J$.

For $z_i$ in the support of $a$, the difference $D_J(F_{-i}-F)$ is bounded by $C_f/J+o_R(1)$ for fixed $J$. The selected mark can enter the support of $f$ only in a strip of bounded width in the averaging disk, by the same expansion. By self-adjointness of disk averaging and Cauchy–Schwarz in (3),

$$
 \limsup_{R\to\infty}\left|
 \mathbb E\sum_i a(z_i)D_J F_{-i}-(\mu a)\mathbb E F
 \right|\le C_{a,f}J^{-1/2}.
$$

Take $J$ large and fixed so this is below $\delta/4$. In (2) we may now replace $F_{-i}$ by $(I-D_J)F_{-i}$ and omit the product term, retaining an absolute lower bound $\delta/2$ eventually.

### Why a long segment preserves the discrepancy

For any family $|G_i|\le1$ and $|t|\le L=o(R)$,

$$
 \mathbb E\sum_i a(z_i(U))G_i(U+t\tau_{\theta_i(U)}/m)
   =\mathbb E\sum_i a(z_i(U))G_i(U)+o(1). \tag{4}
$$

Use polar coordinates about $c_i$, writing $c_i-U=\rho n_\theta$. The displaced phase changes $\rho$ to $\rho'=\sqrt{\rho^2+(t/m)^2}$ and $\theta$ to $\theta-\arctan(t/(m\rho))$. The map is one-to-one on a fixed annulus around $r$ and preserves area since $\rho'\,d\rho'=\rho\,d\rho$. Its effect on $h,\theta$ is $O(L^2/m+L/m)=o(1)$. Change variables in the integral, moving only the smooth weight, extending it by zero beyond its support. The enlarged fixed band has bounded mean count. This proves (4) uniformly, without differentiating $G_i$.

Average (4) in $t$ with $G_i=(I-D_J)F_{-i}$. The absolute weighted mean of the segment averages stays at least $\delta/3$. Choose $b>0$ containing the offset support of $a$. Since $\sum_i\Pr(|h_i|\le b)=|\Lambda_R|4\pi b/M\to16\pi b$ and each segment average has modulus at most one, the $P_b$ probability in (1) is bounded below for some fixed $\epsilon,\eta>0$.

In particular, even the **single bit** indicating $\mathcal E_R$ would have relative entropy between its $P_b$ and $P_0$ laws at least $\eta\log L-O(1)$, by the binary entropy bound. Singularity of exact continuous coordinates by itself would say little about a finite observable. Formula (1) specifies a bounded observable and its exceptional-set rate.

### Converse for the marked process

Suppose $\Xi_R$ converges to the proposed Poisson law. Fix $b,J,f$ and a short half-length $H\ge J$. Under $P_b$ the second moment of $T_{H,\phi}(I-D_J)F_{-i}$ then differs by $o(1)$ from that under $P_0$. Indeed for bounded shifts $v/m$ the offsets become $h_j-n_{\theta_j}\cdot v+O_{H,J}(1/m)$ and the angles change by $O_{H,J}(1/m)$ on an enlarged fixed band. The resulting functional of the deleted configuration and selected angle is bounded and continuous away from the band boundaries. Summing over selected points under $P_b$ is justified by the bounded second moment of their count. Under the limiting Poisson law, deleting a selected point in this sum leaves the full Poisson law with an independent uniform angle. This follows on a finite band by the identity $n\Pr(N=n)=\mathbb E N\,\Pr(N=n-1)$ and independent marks conditional on $N$. Under $P_0$ deleting a particular uniformly chosen index changes the bounded-band functional with probability $O_{H,J,b,f}(M^{-1})$. The claimed comparison and the independent-direction estimate give a limiting upper bound $CJ/H$.

For $L\to\infty$, $L=o(R)$, inserting a further average of half-length $H$ along the same segment changes the long average by $O(H/L)$, by the interval endpoints. Jensen bounds its squared modulus by the long average of the squared short averages. Under $P_b$, at each shifted point $U'=U+t\tau_{\theta_i(U)}/m$, the angle in the short average may be replaced by $\theta_i(U')$ with $o(1)$ mean error, uniformly for $|t|\le L$. In fact the angle discrepancy is $O(L/m)$, and changing a short direction by $\Delta$ changes the functional by at most $C_{H,J,f}|\Delta|$ times the enlarged band count at $U'$, by smoothness. This count has bounded $P_b$ mean there by the area-preserving substitution of (4), enlarging the selected band to $b+1$ and using the pair bound. The same substitution changes the selected band itself by a strip of width $O(L^2/m)=o(1)$ in $h_i$, of vanishing normalized mass. Thus the long second moment has limsup at most $CJ/H$. Sending $H$ to infinity rules out (1) under Poisson convergence and proves the equivalence. This direction concerns the marked process alone. The scalar error ratio could still tend to one for a different local law.

### Linear statistics cannot give the witness

An unconditional check on (1) is available. In place of $F_{-i}$ take $B_{-i}=\sum_{j\ne i} f(z_j)$, summing over $\Lambda_R$. For fixed $b,J,f$ and every $L\to\infty$ with $L=o(R)$,

$$
 \mathbb E_{P_b}|T_{L,\phi}(I-D_J)B_{-i}|\longrightarrow0.
$$

This needs only the first two factorial moment limits. First use a fixed $H\ge J$. Bound the absolute short average by summing the absolute contributions of each partner $j$. In the limiting pair integral, fix the two angles, write $u=|\sin(\theta_j-\theta_i)|$, and regard $f$ as a function of the partner offset. Segment averaging convolves that function with the uniform density on $[-Hu,Hu]$. Disk averaging adds translations of size at most $J$. The $L^1$ difference between that uniform density and its translate by $s$ is at most $\min(2,|s|/(Hu))$. Integrating the partner offset first, then both angles, gives an upper bound

$$
 C_{b,f}\int_0^{2\pi}\min(2,J/(H|\sin t|))\,dt
 \le C'_{b,f}(J/H)\log(eH/J)
$$

for the limsup of the selected mean absolute short average. The integral uses the pair limit only on a fixed enlarged band, where the displacement expansion is uniform.

To pass to $L$, smooth the long interval by the short one as in the converse. The endpoint error is $O(H/L)$ in selected mean because the mean count in the relevant band at any displaced phase with $|t|\le L+H$ stays bounded by (4)'s area substitution and the pair bound. The short-direction replacement costs $o(1)$ in mean by the same Lipschitz estimate. For the band change, the absolute short average is bounded by a constant times a fixed enlarged partner count. Its integral over the shrinking selected boundary strip vanishes by the pair limit, first enclosing the strip in a fixed neighborhood and then shrinking that neighborhood. The triangle inequality therefore transfers the displayed bound to the long average. Send $H$ to infinity. In particular, any obstruction of the form (1) requires information beyond an additive mark statistic.

## 2. An arithmetic bound at near tangency

For nonzero index differences $k$ with $\|k\|_\infty\le4R$ let $s_k$ be the length of the shortest lift of $c_k$. For each $\gamma>0$ and interval $I$ of length $w$,

$$
 \#\{k:s_k^2\in I\}\le C_\gamma R^\gamma(1+R^2 w). \tag{5}
$$

Write the coordinates of the lift as $x,y\in\mathbb Z[\alpha]$. Their other real embeddings have magnitude $O(R)$. Thus $\rho=x^2+y^2$ is an algebraic integer in $\mathbb Q(\sqrt5)$ with conjugate $O(R^2)$. Two distinct such values differ by at least $c/R^2$ by the nonzero integral norm of their difference.

For fixed $\rho$, use the quartic field $K=\mathbb Q(\sqrt5,\mathrm i)$. The ideal of $\zeta=x+\mathrm i y$ divides $(\rho)$ since $\zeta\bar\zeta=\rho$. The norm of $(\rho)$ is a positive integer $n=O(R^4)$. By [unique factorization of ideals and the prime degree formula](https://www.jmilne.org/math/CourseNotes/ant.html) the number of ideal divisors is at most $\tau(n)^4$, as there are at most four prime ideals above each rational prime. The elementary bound $\tau(n)=O_\epsilon(n^\epsilon)$ follows by absorbing $j+1$ into $p^{\epsilon j}$ for sufficiently large primes and using a fixed constant for each remaining prime. Two solutions with the same ideal differ by a unit with modulus one in every embedding, of which there are finitely many by discreteness of the embedded integer lattice. Finally the map from $k$ to $(x,y)$ is injective by irrationality. This proves (5) without any factorization assumption on elements.

## 3. Third factorial moment near the singular angles

Fix $b>0$ and let $N_b=\#\{i:|h_i|\le b\}$. For $0<q\le1/4$ the expected number of ordered distinct pairs on the band with $|\sin(\theta_i-\theta_j)|\le q$ is at most

$$
 C_{b,\gamma}R^\gamma(q+R^{-1}). \tag{6}
$$

To verify this, put $s=s_{i-j}$ and $a_i=r+h_i/m$. Distinct lifts have $s\ge c/R$ by the norm argument for a nonzero coordinate. The identity

$$
 4a_i^2a_j^2\sin^2(\theta_i-\theta_j)
   =((a_i+a_j)^2-s^2)(s^2-(a_i-a_j)^2)
$$

restricts low sine to $s\le C_b(q+1/R)$ or $|2r-s|\le C_b(q^2+R^{-2})$, allowing an enlarged constant for moderate $q$. Near coincidence the two-annulus overlap is $O_b(R^{-4}/s)$ by the radial Jacobian. Packing $c/R$-separated lifts in radial bins of width $1/R$ gives a total $O_b(q+1/R)$ including the $O(R^2)$ choices for the first index.

Near tangency and at distance $v=2r-s\ge C_b R^{-2}$ inside, the overlap is $O_b(R^{-4}/\sqrt v)$ by the same identity. For $|v|\le C_b R^{-2}$ it is $O_b(R^{-3})$, since the radial width is $O_b(R^{-2})$ and the cosine constraint has angular length $O_b(R^{-1})$. Farther outside the overlap is zero. By (5) each dyadic strip $v\asymp w\ge C_b R^{-2}$ contains $O_{b,\gamma}(R^\gamma R^2w)$ differences. It costs $O_{b,\gamma}(R^\gamma\sqrt w)$ after summing over the first index. The innermost strip costs $O_{b,\gamma}(R^{\gamma-1})$. Summation proves (6).

We also have a phase-uniform estimate

$$
 \sup_U N_b\le C_b R^{2/3}\log^2(2R). \tag{7}
$$

Here are details of the smoothing step. Majorize the annulus by a smooth radial cutoff of thickness $t=R^{-4/3}$ equal to one on the desired band for large $R$. Its Fourier coefficients at frequency $k$ are at most $C t(1+|k|)^{-1/2}(1+t|k|)^{-4}$. This is the thin-arc estimate on page 7 of the pinned analysis. Near angular stationary points use the second derivative bound after four radial integrations by parts if $t|k|\ge1$. Off these arcs integrate by parts five times in angle. For $D(h)$ the normalized exponential sum for the $4R+1$ consecutive indices in one coordinate, separation of $h\alpha\bmod1$ gives

$$
 \sum_{1\le |h|\le H}|D(h)|\le C (H/R)\log(2H).
$$

Indeed the $j$th distance to the nearest integer in increasing order is at least $cj/H$. The geometric sum bound suffices. In two dimensions include the axes by squaring one plus the displayed bound and subtracting one. Summing the absolute Fourier series over dyadic $H$ gives the majorant

$$
 C R^2 t\left[1+\sum_{H=1,2,4,\ldots}
 \frac{(H/R)\log(2H)+(H/R)^2\log^2(2H)}
 {\sqrt H(1+tH)^4}\right].
$$

Splitting at $H=1/t$ gives (7).

**Corollary.** For every fixed $\delta>0$, the contribution to $\mathbb E[N_b(N_b-1)(N_b-2)]$ from triples with any pair satisfying $|\sin(\theta_i-\theta_j)|\le R^{-2/3-\delta}$ is

$$
 O_{b,\gamma}\big(R^\gamma\log^2(2R)(R^{-\delta}+R^{-1/3})\big)=o(1)
$$

for $0<\gamma<\min(\delta,1/3)$. Apply (7) to the choice of the remaining point and use (6) three times. This removes a shrinking neighborhood of the singular angles. It gives no bound on the full third moment uniform in $R$.

## 4. Two consequences for the risk itself

**An explicit lower bound.** [Sun, Theorem 2 of #12136](https://github.com/OpenRSI-Foundation/physics-commons/issues/12136) obtains the same $\pi/8$ bound. We include the argument for completeness. For each target $i\in T_R$, pair a phase $U$ just inside its circle, $h_i=-t$ with $0<t<a$, with its radial reflection $U'=U-2t n_{\theta_i}/m$. Their target bits disagree. If all observed bits agree, the sum of the two error probabilities is one. The area element at the outside partner is larger. Integrating on the inside therefore gives a lower bound on the risk by the mass of this inside strip less the sum of the masses where an observed bit changes.

For another observed point $j$, its offset at $U'$ is $h_j+2t\,n_{\theta_i}\cdot n_{\theta_j}+O_a(m^{-1})$ whenever its bit can change. This confines $|h_j|\le2a$ by distance Lipschitzness. The limiting interval of $h_j$ producing a change has length $2t|\cos(\theta_i-\theta_j)|$. Average over $i\in T_R$ and multiply by $M$. The first and second factorial moments apply since the limiting boundaries are null. Each target has a full unit index neighborhood, of area four, cancelling the $1/4$ in the partner's intensity. The target index factor cancels $M/|T_R|$. Thus

$$
 \liminf M p_R\ge
 2\pi\int_0^a\left(1-
     2t\int_0^{2\pi}|\cos\phi|\,d\phi\right)dt
 =2\pi(a-4a^2).
$$

Taking $a=1/8$ gives $\pi/8$.

**Stability in the observation radius.** For $0<\lambda<1/2$ and $S=\lfloor(1+\lambda)R\rfloor$,

$$
 \limsup_{R\to\infty} M(p_R-p_S)
     \le C\lambda^{1/3}\log^{2/3}(e/\lambda). \tag{8}
$$

Take the common anchor block $B$ from the proof of Proposition 4 in the pinned analysis, of side $\lfloor R/8\rfloor$ starting at $(\lceil R/2\rceil,0)$. Every target observes the anchor word $W$ and all the other targets already at radius $R$. Let $\Delta$ be the diameter of the entire compatible set for $W$, including disconnected pieces. That proof bounds the total expected target loss on $E=\{m\Delta>K\}$ by $C\log(eK)/K$ for $K\ge2$. Briefly, $\Pr(E)\le C/K$ by the sector variance bound there. As $E$ is determined by $W$, the sum of expected losses on $E$ times $2\log2$ is at most $\Pr(E)H(Y\mid W,E)$ by the entropy chain rule for the target vector $Y$. This equals the integral on $E$ of $\log(A_W/A_{W,Y})$ for word areas $A$. Use $A_W\le C\Delta^2$ and integrate the diameter tail to bound the $\log(R^4A_W)$ term. Jensen's inequality bounds the other term by $\Pr(E)\log(C/\Pr(E))$ since $O(R^4)$ joint words are possible.

On $E^c$, the loss cannot improve unless the target and at least one added test have offsets in $[-K,K]$. Otherwise the target is determined or all added bits are constant throughout the anchor set. The pointwise loss difference is at most one. The limiting expected number of such ordered pairs summed over targets is $O(\lambda K^2)$ by the pair limit, since the new index shell has area $4((1+\lambda)^2-1)$. The factor $M/|T_R|$ stays bounded. This proves the bound $C(\log(eK)/K+\lambda K^2)$, giving (8) by taking $K$ of order $(\log(e/\lambda)/\lambda)^{1/3}$ and at least two.

Since $p_R$ is nonincreasing and $Mp_R$ is bounded by the proposal's entropy estimate, (8) implies $M_Sp_S-M_Rp_R\to0$ whenever $S/R\to1$, with $M_s=4s(s+1)$. In particular consecutive normalized errors differ by $o(1)$. A bounded real sequence with this property visits every intermediate level between its lower and upper limits arbitrarily closely along subsequences, proving the interval assertion.

## Scope of the checks

[The standard-library checks](check.py) verify exact arithmetic of golden displacements, the area-preserving change of variables, a Fourier multiplier estimate and the constants in the pairing bound. They test finite identities. Neither Poisson convergence nor a separated risk subsequence has been obtained.

## Reproduction

Run `python -B -I -X utf8 check.py` from this directory with Python 3.14 and assertions enabled. Only the standard library is required. Compare with the [saved output](check_output.txt). See the [work log](log.md) for the checks and their scope.
