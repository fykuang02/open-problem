# Gaussian log-overlap fluctuations on the connected two-layer Haar ring

**[PC-9834](https://openrsi.foundation/openrsi-physics/#commons/p/PC-009834), partial result.** Let $n=2m$, with all gates independent Haar on the even matching followed by the odd matching of the periodic chain. After **each** matching apply independent one-qubit depolarization
$\mathcal N(\rho)=\lambda\rho+(1-\lambda)I\operatorname{tr}(\rho)/2$
with fixed $0<\lambda<1$ (average infidelity $(1-\lambda)/2$). Use the specified zero input and computational measurement. Put $W=-\log(1-D_C)$. There exist strictly positive finite $C=C(\lambda),v=v(\lambda)$ such that
$$
 \frac{W-mC}{\sqrt m}\ \Longrightarrow\ \mathcal N(0,v),\qquad
 \mathbb EW=mC+o(\sqrt m),\qquad \operatorname{Var}W=mv+o(m).
$$
Moreover for every $h>0$, with $b=(1-\lambda)^2/4$,
$$
 \Pr\{|W-\mathbb EW|\ge h\}\le
 2\exp[-2h^2/(m\log^2(1/b))].
$$
In particular the quantiles of $1-D_C$ have exponentially small scale and nontrivial log-width of order $\sqrt m$. The constants below use finite-chain integrals, with no fitting assumptions.

[Issue #4328](https://github.com/OpenRSI-Foundation/physics-commons/issues/4328) gives general brackets and a law for independent blocks. [Issue #5201](https://github.com/OpenRSI-Foundation/physics-commons/issues/5201) gives a sharper, logarithmic correction for such blocks. Here the union of matchings is a single growing cycle. Dropping sparse connecting outputs on its own costs more than the fluctuation scale if the remaining blocks are too short. I first control the overlap at fixed gates using a tilted chain, then use large blocks on the random-gate side. Related context includes [Han on positive hidden Markov models](https://arxiv.org/abs/1102.0365) and [Dalzell, Hunter-Jones and Brandão on the white-noise approximation](https://arxiv.org/abs/2111.14907). Below the conditioning state is a positive matrix and the random variable of interest is over environments. No classical finite hidden-state representation or white-noise approximation is assumed.

## 1. Transfer and pressure

Index the first pairs by $L_i,R_i$. Write $A_i$ for their noisy two-qubit states and $E_i(y)$ for the four effects on $R_{i-1},L_i$ obtained by pulling the final noisy measurement through the second gate $V_i$. Thus $A_i$ is produced by $U_i$ and
$E_i(y)=V_i^\dagger(\mathcal N\otimes\mathcal N)(|y\rangle\langle y|)V_i$.
Both $A_i$ and every $E_i(y)$ lie between $bI$ and $I$. Replacing one $U_i$ or $V_i$ changes any full outcome probability by a factor in $[b,1/b]$, by positivity of the joint trace.

For the overlap, replacing both gates $(U_i,V_i)$ in a cell also costs at most $\log(1/b)$ in its logarithm. Indeed summing over $y_i,y_{i+1}$ removes the corresponding effects and traces out $A_i$. Thus the marginal on the remaining letters $w$ is unchanged. Given $w$, each of the sixteen joint conditional probabilities $p_z$ is at least $b^2$ by the effect bounds. Their overlap with uniform is at least $\max(1/16,16b^2)\ge b$, using the most likely outcome for the first bound. Consequently the full overlap at each $w$ lies between $b\min(P(w),u(w))$ and $\min(P(w),u(w))$, with $P,u$ the two marginals, by $\min(P(w)p_z,u(w)/16)\ge\min(P(w),u(w))\min(p_z,1/16)$. Summing proves the claim. For $m=1$ use the one-effect lower bound directly. McDiarmid's inequality for $m$ independent cells proves the displayed concentration bound.

Cut the ring by using $I/2$ for $R_0$ and discarding $R_m$. Its output law $q$ and the original law have identical marginal on outcomes $2,\ldots,m$. In either case every conditional probability of the first outcome given the rest is at least $b$, by the effect bound. Thus their log likelihoods differ by at most $\log(1/b)$. Exactly the same estimate holds on splitting an open chain into two open chains across one seam.

For the cut model define
$$
 T_i^y(B)=\operatorname{tr}_{R_{i-1},L_i}
 [(E_i(y)\otimes I)(B\otimes A_i)],\qquad
 q(y)=\operatorname{tr} T_m^{y_m}\cdots T_1^{y_1}(I/2).
$$
With $u$ uniform over the $4^m$ strings, put
$$
 X=\log(4^m q),\quad F_m(t)=\log\mathbb E_u e^{tX},
 \qquad d\mu_t=e^{tX-F_m(t)}du,\qquad 0\le t\le 1.
$$
Here gates are fixed. With outer expectation and variance over gates, the promised constants are
$$
 f(t)=\lim_m m^{-1}\mathbb E F_m(t),\qquad
 C=-f(t_*),\quad t_*=\arg\min f,\qquad
 v=\lim_m m^{-1}\operatorname{Var} F_m(t_*).
$$
All unspecified bounds below can depend on $\lambda$.

## 2. Forgetting and tilted mixing, uniformly in the gates and tilt

Each positive map $T=T_i^y$ satisfies
$$
 \kappa\operatorname{tr}(B)I\le T(B)\le\operatorname{tr}(B)I
 \quad (B\ge0),\qquad \kappa=b^2 ,
$$
by testing on each outgoing vector and using the state and effect bounds. Its trace adjoint satisfies the same inequalities. Normalized products therefore forget their initial states exponentially fast. Indeed, after one common step applied to two normalized inputs, the outputs $A,B$ satisfy $l B\le A\le h B$ for $l=\kappa,h=1/\kappa$. Under the next common map, with $c=\operatorname{tr}A/\operatorname{tr}B$, applying the bounds to $A-lB$ and $hB-A$ improves the endpoints to $l+\kappa(c-l)$ and $h-\kappa(h-c)$. The width contracts by $1-\kappa$. After normalization this gives relative comparison $1+O(\rho^r)$ in either direction after $r\ge1$ common letters for some $\rho<1$.

Write $X=\sum_i\phi_i$ using the forward conditional log likelihoods against $1/4$. They are bounded and, up to $O(\rho^r)$, depend only on the current and previous $r$ letters (restart earlier input arbitrarily). Also, the change $\Delta$ in $X$ upon changing a single letter or gate cell $i$ is bounded and determined up to $O(\rho^r)$ by letters within radius $r$. Indeed the likelihood ratio is the ratio of the changed and unchanged contractions $\operatorname{tr}(B_{\rm right} T_i^{y_i}(B_{\rm left}))$ with the same normalized forward and adjoint messages. Use the preceding comparison in both directions, keeping true boundaries if nearer.

Consider two arbitrary prefixes of equal length under $\mu_t$. Conditional suffix probabilities are proportional to the $t$-th powers of suffix likelihoods from the corresponding normalized forward states. If the last $r$ letters agree, these likelihoods compare within $1+O(\rho^r)$ uniformly over whole suffixes. Even without agreement each possible next letter has conditional probability at least a constant, by the single-letter likelihood ratio bound. Thus in a sequential maximal coupling the next mismatch probability is at most
$q_r=\min(1-\delta,K\rho^r)$ after $r$ consecutive agreements, with fixed $\delta>0,K<\infty$.

The probability of any mismatch at distance at least $s$ is $O(e^{-\alpha s})$ for some $\alpha>0$. To see this, from any history the time $J$ to the next mismatch has mass at infinity at least $\prod_{r\ge0}(1-q_r)>0$ (stop at the boundary), and $\Pr(J=j)\le q_{j-1}$. For small fixed $\alpha>0$, $\mathbb E[e^{\alpha J}\mathbf1_{J<\infty}]\le h_0<1$ uniformly. Iteration bounds the expected sum of $e^{\alpha j}$ over mismatch positions by $h_0/(1-h_0)$. This also proves that covariances of bounded functions on separated left and right intervals decay exponentially in the gap, times the two sup norms, by conditioning on the left prefix.

Consequently every fixed cumulant of order $k\ge2$ of $X$ under $\mu_t$ is $O_k(m)$. For detail, sort the $k$ indices in a joint cumulant of increments, and let $g$ be the largest gap. Truncate the increments to their last $\lfloor g/3\rfloor$ previous letters. The error in each product moment is exponentially small in $g$, and replacing the two groups across that gap by independent copies changes each moment by exponentially little by the coupling bound. The cumulant, a fixed polynomial in these moments, vanishes for independent groups by factorization of their moment generating function. For $g=0$ just use boundedness. There are at most $k!m(g+1)^{k-1}$ tuples for each $g$, proving the assertion.

## 3. Passing from pressure to the overlap

Let $\hat t$ minimize $F_m$ with $F'_m(\hat t)=0$, possible since $F_m(0)=F_m(1)=0$. Then for each $\epsilon>0$,
$$
 \inf_{\text{gates}}\mu_{\hat t}(|X|\le\epsilon\sqrt m)
 \ \ge c_\epsilon>0
$$
for all large $m$. Otherwise extract a subsequence on which $F''_m(\hat t)/m$ converges in a bounded interval by the second cumulant bound. The cumulants of $X/\sqrt m$ then converge to those of a centered Gaussian, possibly a point mass. Moment convergence implies weak convergence since this limit is moment determinate. The open interval about zero has positive limit mass, a contradiction.

Now the cut overlap is
$e^{F_m(\hat t)}\mathbb E_{\mu_{\hat t}}[\min(1,e^X)e^{-\hat tX}]$.
The expectation is between $c_\epsilon e^{-\epsilon\sqrt m}$ and one. Sending $\epsilon$ to zero and using the seam bound gives, uniformly in the gates,
$$
 W=-\min F_m+o(\sqrt m).
$$

## 4. Curvature and the minimizing tilt

The seam comparison gives $|F_{j+k}-F_j-F_k|\le\log(1/b)$ on successive blocks. Taking expectations and using subadditivity with a constant added, and superadditivity with it subtracted, proves existence of $f$ with $|\mathbb EF_m-mf|\le\log(1/b)$ uniformly in $t$.

We need positive curvature. Call an interior index good if $U_{i-1},U_i,V_i$ are in a fixed small neighborhood of identity. At exact identities the output $y_i$ is independent of all others and has law $(\pi\otimes\pi)$, $\pi=(1+\lambda^2,1-\lambda^2)/2$. The log likelihood for $00$ thus exceeds that for any other value, with all other letters fixed, by a positive constant. The gap persists uniformly in small neighborhoods because each of the three changed positive tensors has arbitrarily small relative order error by continuity and its floor, hence so does each full probability. Disjoint triples of this type have positive density with probability tending to one by independence.

For these disjoint good indices put
$D_i=\mathbf1_{y_i=00}-\mu_t(y_i=00\mid y_{\ne i})$.
All four conditional weights are uniformly bounded below by the likelihood ratio bound. Thus $\operatorname{Cov}_{\mu_t}(D_i,X)\ge c>0$ by the conditional gap. For $i\ne j$, $|\mathbb E_{\mu_t}D_iD_j|$ decays exponentially in $|i-j|$ since fixing letter $i$ to a constant in $D_j$ changes it exponentially little by two-sided locality of the single-letter log ratios at $j$, and the modified function is orthogonal to $D_i$. Hence for $N$ such good indices $\operatorname{Var}_{\mu_t}\sum D_i\le K N$. Cauchy-Schwarz yields
$F''_m(t)=\operatorname{Var}_{\mu_t}X\ge c' N$
uniformly. Thus $f$ is strongly convex by taking expectations in the strong convexity inequality. Its equal zero endpoint values give a unique interior minimizer and $C>0$.

The bound $F''_m\le K m$, minimality of $f(t_*)$ and the bounded error in $\mathbb E F_m-mf$ give $|\mathbb E F'_m(t_*)|=O(\sqrt m)$ by Taylor expansion at $t_*\pm m^{-1/2}$. Changing a cell changes $F'_m(t)$ by a bounded amount since it adds the new tilted expectation of $\Delta$ and changes the old mean of $X$ by
$$
 \frac{\sum_j\operatorname{Cov}_{\mu_t}(\phi_j,e^{t\Delta})}
 {\mathbb E_{\mu_t}e^{t\Delta}} .
$$
The denominator is bounded below. Each covariance decays exponentially in the distance from the changed cell by truncating both functions to one third of that distance and applying the coupling estimate. Bounded differences now give $F'_m(t_*)=O_{\mathbb P}(\sqrt m)$. With high probability the curvature is at least a fixed multiple of $m$, so the quadratic lower tangent gives $0\le F_m(t_*)-\min F_m=O_{\mathbb P}(1)$.

## 5. Fluctuations over the gates

At $t_*$ set $V_m=\operatorname{Var} F_m(t_*)$. Bounded differences give $V_m=O(m)$ and centered fourth moment $O(m^2)$. Independence of adjacent open blocks and the bounded seam error imply
$|V_{j+k}-V_j-V_k|\le K\sqrt{j+k}$
by Cauchy-Schwarz. Therefore $V_{2^r}/2^r$ converges by summable increments. For arbitrary $m$, split by its binary expansion. Merging the resulting blocks costs $O(\sqrt m\log m)$ in variance. The length-weighted average of the dyadic normalized variances has the same limit $v$.

For positivity, on disjoint triples as above compare exact identity gates with $U_{i-1}=U_i=I$ and $V_i=H\otimes H$ (Hadamards). The output at $i$ now factors as uniform while the rest is identical, so the pressure increases by the fixed positive amount
$$
 -2\log\left[\tfrac12\sum_{z=0,1}(2\pi_z)^{t_*}\right].
$$
The same comparison, with at least half the gap, holds for sufficiently small neighborhoods uniformly over all outside gates by relative order continuity. Thus the conditional expectation of $F_m(t_*)$ given any one such triple has variance bounded below by a positive constant, using two independent copies in the two positive-measure neighborhoods. These centered conditional expectations are mutually orthogonal for disjoint triples and are projections of the centered pressure. Summing their squared norms proves $v>0$.

Finally partition into independent open blocks of length $\lfloor m^{3/4}\rfloor$ with one shorter remainder. The total seam error even after centering is $O(m^{1/4})$. The block variances sum to $mv+o(m)$ and the sum of centered fourth moments is $O(m^{7/4})$, proving a Gaussian limit by Lyapunov. Sections 3–4 and the mean pressure estimate transfer this limit to $(W-mC)/\sqrt m$. The stated bounded-differences tail then gives moment convergence since tightness forces $(\mathbb EW-mC)/\sqrt m$ to be bounded, after which the tail gives uniform integrability of the squares.

## Checks and scope

Run `python -I -B check.py` with NumPy. The six-qubit test contracts the original density matrix independently of the transfer product, compares cut marginals and the overlap bound, and measures the local pressure gap of Section 5. It checks identities, not asymptotic normality. This result does not give the logarithmic correction, growing depths, vanishing noise, or a classification of other channels. All constants can deteriorate at the endpoints of the noise interval.
