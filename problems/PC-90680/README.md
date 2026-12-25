# Universal conductance variance for the strip with fixed transverse hopping and broken time reversal

**PC-90680, partial result.** I obtain milestone 4 of [#5292](https://github.com/OpenRSI-Foundation/physics-commons/issues/5292). With $\gamma_N=\pi/(2N)$, for almost every triple $h_1,h_2>0$, $0<|E|<2-2h_1-2h_2$, the iterated limit of the conductance variance in the question is **$1/15$**. More precisely, the proof covers every such triple satisfying (ND) for all $N$. I do not prove milestone 5 (time-reversal invariant fixed hopping).

This uses the fixed-hopping diffusion limit in [Bachmann, Butz and De Roeck (BBDR), Proposition 9](https://arxiv.org/pdf/1204.0823), also supplied as the equivalent formulation on the card. For background see [Beenakker](https://arxiv.org/abs/cond-mat/9612179). The [earlier solution #5561](https://github.com/OpenRSI-Foundation/physics-commons/issues/5561) by Qian and Yu treats milestones 1–3. I use their [reflection-coordinate and low-moment strategy](https://github.com/QingyunQian/OpenProblemHunter/blob/358063b1f162376021cf3083286d018b50eba4d9/problems/PC-090680-result/proof.md), with a different evolution for the fluctuations. In the fixed-hopping model the channel velocities remain in the drift and noise. The trace alone does not close. Here a two-test reflection equation controls the fluctuations. Its limiting dynamics and a second pair of biased channel averages determine the long-time answer.

## 1. Parameters and diffusion

With $\phi_j=\gamma_N+2\pi j/N$, set
$$
 D_{jj}=d_j=\big(4|1+h_2 e^{i\phi_j}|^2-(E-2h_1\cos\phi_j)^2\big)^{-1/2}.
$$
We undo the negative-branch permutation $\Pi$ of BBDR Section 3.2 by block-diagonal unitary conjugation, preserving conductance, so that each block is indexed by its physical transverse channel. These are reciprocal absolute speeds, the same on the two branches by the dispersion relation. They lie in a common interval $[a,b]\subset(0,\infty)$ by the strict energy inequality. Their empirical law converges by Riemann sums. We first treat any such deterministic arrays in the diffusion.

For completeness the simultaneous (ND) set has full measure. The wave numbers modulo $2\pi$ are
$$
 \arg(1+h_2 e^{i\phi_j})\ \pm\
 \arccos\!\left(\frac{E-2h_1\cos\phi_j}{2|1+h_2 e^{i\phi_j}|}\right).
$$
For this flux the cosines are distinct and the $e^{i\phi_j}$ and their conjugates are all distinct. Suppose a signed sum vanishes identically modulo $2\pi$. Continue to $h_2=0$ and differentiate in $E$. The functions $(4-(E-2h_1\cos\phi_j)^2)^{-1/2}$ are linearly independent. For small fixed positive $h_1$ their right singularities are distinct, so approach the first such singularity from the left, eliminate its coefficient, and repeat by real analytic continuation. Thus the signed coefficients at the two branches of each channel must be equal. What remains is a relation among the arguments plus a constant. Expanding the logarithms in $h_2$ yields a linear relation on the vectors $(\sin(k\phi_j))_j$ for every $k\ge1$ with the same coefficients. The Vandermonde matrix at the $2N$ distinct nonzero exponentials and their conjugates forces all coefficients to vanish. This argument applies on either component of the allowed energy domain. Take the countable union of the proper analytic exceptional sets for the nontrivial four-term relations.

Write $A,A'$ for the two anti-Hermitian increments and $B$ for the upper-right increment. The lower-left increment is $B^*$. All complex noises are circular with entry variance $d_i d_j\,dt/N$ for $B$ and above the diagonal for $A,A'$, independent except for the required adjoints. For these calculations we can use independent imaginary diagonal Brownian increments in $A,A'$ of variances $d_i^2dt/N$.

Here is justification of that last simplification, since the physical diagonal noises share a real Brownian motion. The linear transfer equation in Itô form has zero conversion drift to Stratonovich: the squared increment contracts to zero since $A^2=A'^2=-mD\,dt$ and $BB^*=B^*B=mD\,dt$, $m=\operatorname{Tr}(D)/N$, and the mixed blocks vanish. This holds with either diagonal prescription. In Stratonovich form remove the diagonal increments by left multiplication by the inverse of their diagonal unitary flow. All remaining noises are conjugated by that flow. Conditional on the diagonal paths this is a phase rotation of independent circular Brownian drivers, preserving their joint law. Equivalently the rotated Itô drivers have unchanged covariations and zero cross-variation with the diagonal paths, so the Stratonovich equation without diagonal fields has the same law for either choice. The removed left phases do not alter the conductance. They also preserve the diagonal-test observables used below.

Let $(U,V)^t$ denote the first block column (vertical stacking). Put
$$
 r=VU^{-1},\quad X=I-r^*r,\quad T=I-rr^*,\quad g=\operatorname{Tr} X .
$$
Indeed $U^*U-V^*V=I$ by pseudo-unitarity, hence $X=U^{-*}U^{-1}$. In particular $r,X,T$ are contractions and $r(0)=0$. Write $\tau=\operatorname{Tr}/N$, $\nu(f)=\tau f(D)$ at finite $N$, and identify a test $f$ with its diagonal evaluation. Below, $D$ as a test denotes the identity function on $[a,b]$. With time differential suppressed in contractions,
$$
 A C A=A'C A'=-D\tau(DC),\qquad
 B C B^*= B^* C B=D\tau(DC),\qquad B C B=0 .
$$
They follow by pairing the entries, for any adapted matrix $C$ at the start of the increment.

Write $J=r^*Dr$, $q_j=\tau(DX^j)$, $\widetilde q_j=\tau(DT^j)$, $q=q_1$, $\widetilde q=\widetilde q_1$. The martingale increments in $r,X$ and the corresponding drift rates are
$$
\begin{aligned}
 P&=B^*+A'r-rA-rBr, & F_r&=-m(Dr+rD),\\
 H&=AX-XA-r^*B^*X-XBr, &
 F_X&=-m(DX+XD)+q(D+J).
\end{aligned}                                                     \tag{1}
$$
For instance the top multiplier is $I+W$, $W=A+Br$, with $W^2=-mD\,dt$. Multiplying the bottom update by $I-W+W^2$ gives drift $-PW$. The identity for $X$ follows from multiplying it on the two sides by the inverse multiplier and its adjoint.

## 2. A closed reflection equation and the fixed-time limit

Set $R(f,h)=\tau(f r^*h r)$ and
$$
 L_R(f)=\nu(fD)+R(f,D),\qquad K_R(h)=\nu(hD)+R(D,h).
$$
For real tests the equation is
$$
 dR(f,h)=\{-2m[R(fD,h)+R(f,hD)]+L_R(f)K_R(h)\}\,dt+dM(f,h),       \tag{2}
$$
where $dM(f,h)=2\operatorname{Re}\tau(f r^*h P)$. Indeed $P^* h P$ contracts to $(D+J)(\nu(hD)+R(D,h))$. The observable of interest is $g=N(1-R(1,1))$.

We detail the closure argument to justify limits of variances rather than only a formal expansion. On any fixed time interval, normalized traces of all fixed alternating cyclic words in $r^*,r$ interspersed with continuous diagonal tests converge in probability uniformly in time to deterministic values, and in every finite mean power. The statement includes words with either orientation and length zero.

* For any fixed even length bound, drift terms are linear combinations of products of such normalized traces of at most that length **per trace**. In a drift substitution use (1). For two noise substitutions, cyclically cut at the two drivers. An $A,A$ or $A',A'$ contraction cuts on the same side of the rectangular map, inserting $D$ at each cut. The signs come from (1). A $B,B^*$ contraction also closes the two arcs separately. More explicitly a noise substitution for $r$ replaces it by $B^*$ or $-rBr$ for the off-block drivers, and the adjoints give $B$ or $-r^*B^*r^*$. With two length-increasing substitutions the total $r$-length increases by two, but each new arc contains at least the two flanking factors and so neither exceeds the original length. All other pairings do not increase total length. The prescribed domain and range at each cut ensure alternating words. Empty arcs give deterministic diagonal traces. The coefficients and number of terms are uniformly bounded at each length for unit-norm tests.
* The bracket rate of each normalized trace is $O(N^{-2})$: for instance $\mathbb E_t|\operatorname{Tr}(C B)|^2/dt=\tau(CD C^*D)$, bounded for bounded operator norm, and the other drivers have the same absolute second moment. Here $\mathbb E_t$ indicates increment contraction. The cross brackets of $N$ times the martingale parts are normalized traces as well, by the same index pairing. For example $\operatorname{Tr}(C B)$ paired with $\operatorname{Tr}(F B^*)$ gives $\tau(CD F D)$. The new words alternate by the same domain rule, now joining the two original cycles. Their lengths are finite even if a larger cutoff is needed.
* For precision, take a countable dense set of tests closed under multiplication by $D$ and products, with rational linear combinations and constants. Bounded drifts and vanishing martingales by the maximal inequality give subsequential compactness in law on continuous paths for these traces jointly. Every limit satisfies the drift integral equations, with initial data fixed by $r(0)=0$ and the weak limit of the speed law. Multilinearity and the norm bounds extend this to continuous tests. Uniqueness follows by taking the supremum difference over all word lengths up to any fixed even cutoff and all unit tests. Each drift difference is bounded by a constant times this supremum by the first bullet and boundedness, rescaling tests containing $D$. Gronwall applies, with measurability by separability. This proves deterministic convergence and the moment assertion by boundedness.

In what follows the deterministic limits use the same symbols (and $\nu$ now denotes the limiting probability law). In particular $R$ is positive on pairs of nonnegative tests, has marginals dominated by $\nu$, and is symmetric by (2) and uniqueness. Consequently $q=\widetilde q$. We only require equality of the two weighted first moments at this point. The corresponding equality for higher moments follows from exchange of the two blocks for reflection, or from the estimates below as specified there.

Here is the fluctuation consequence of (2). Fix a terminal time $S$. Define $f_u$ on $0\le u\le S$ by
$$
 -\partial_u f_u=\mathcal L_u f_u,\quad f_S=1,\qquad
 \mathcal L_u f=D[-2m f+\nu(fD)+R_u(f,D)].                        \tag{3}
$$
All evolutions of continuous tests in this proof have bounded, continuous operator coefficients on finite intervals, hence exist by Picard iteration. Let $\mathcal B_u(f,h)$ be the limiting instantaneous bracket rate of $N M(f,h)$ from the contraction rule above. Then
$$
 \lim_{N\to\infty}\operatorname{Var} g(S)
       =\int_0^S \mathcal B_u(f_u,f_u)\,du .                       \tag{4}
$$

To see this without needing a convergence rate for the speed law, center (2) by its exact expectation $\bar R_N$. For unit tests the $L^4$ norm of $R_N-\bar R_N$ is $O_S(1/N)$ uniformly over the tests. Indeed partial products in the drift are bounded, the difference of a product from its expectation costs at most a constant times the largest centered-factor norm, and the martingale term has fourth norm $O_S(1/N)$ by the bracket bound and the fourth-moment stochastic integral inequality. Take the supremum of these norms and apply Gronwall, as before. The centered equation for $N(R_N-\bar R_N)$ therefore has a quadratic remainder of $L^2$ norm $O_S(1/N)$. Its linear terms act on its two tests by the operators in (3) with the empirical parameters and the corresponding two marginals of $\bar R_N$, without presuming finite-size symmetry. They converge on each test uniformly on $[0,S]$ by the trace limit, also on the compact family $f_u$ by uniform boundedness. Thus testing both slots against $f_u$ cancels the linear drift up to $o(1)$ in integrated $L^2$, by the centered bound. Initial fluctuations are zero. Itô isometry and bounded convergence of the expected brackets prove (4).

## 3. The long-time bias of the transmission moments

All remaining estimates concern these deterministic limits. Constants can depend on $a,b$. Write $x_k=\tau X^k=\tau T^k$, $x=x_1$. The second assertion is an identity of spectral traces. From (2),
$$
 x'=-q^2,\qquad ax\le q\le bx,\qquad x\asymp(1+t)^{-1}.             \tag{5}
$$
The reflection law need not approach a product. For example substituting $R(f,h)=\nu f\,\nu h$ into the drift of (2) gives the product of the two covariances with $D$, which need not vanish. Instead the following monotone argument identifies all the information needed about the limiting law.

For any $v\ge0$, compare $R_{t+v}$ to $R_t$. Their difference solves exactly the linearized equation with coefficients at the midpoint of the two laws, since the drift is quadratic. Explicitly, for $\Delta_t=R_{t+v}-R_t$ and $\widehat{\mathcal L}_t$ defined by (3) with $R$ replaced by $(R_{t+v}+R_t)/2$,
$$
 \Delta'_t(f,h)=\Delta_t(\widehat{\mathcal L}_t f,h)
                 +\Delta_t(f,\widehat{\mathcal L}_t h).
$$
These test generators preserve positivity in backward evolution. The bounded multiplication loss generates positive multipliers and the gain operator takes nonnegative functions to nonnegative functions, so this follows by iterating variation of constants. Evolving two nonnegative terminal tests back to zero therefore evaluates $\Delta_t$ as $\Delta_0=R_v$ on nonnegative tests. Hence $\Delta_t$ is nonnegative on all such pairs.

For tests bounded in modulus by one, positivity implies $|\Delta_t(f,h)|\le\Delta_t(1,1)=x(t)-x(t+v)$ by splitting real tests into their positive and negative parts and using the triangle inequality. We only need real tests. Consequently $R_t$ approaches a symmetric positive bilinear form $R_\infty$ in this uniform norm with error at most $x(t)$. Both marginals are $\nu$ by domination and total mass one. In particular the limiting generator is
$$
 \mathcal L_\infty f=2mD[\rho(f)-f],\qquad
 \rho(f)=\frac{\nu(fD)+R_\infty(f,D)}{2m}.
$$
The positive functional $\rho$ has mass one, and represents a probability measure on the compact speed interval. This is refreshment at rate $2mD$ to law $\rho$. Its invariant law and average speed weight are
$$
 \pi(f)=d_*\rho(f/D),\qquad d_*=\pi(D)=\frac1{\rho(1/D)}\in[a,b].
$$
Invariance follows by substitution. The oscillation of the semigroup on real tests decays at least as $e^{-2ma t}$, since two starting points can be refreshed together at their first common rate-$2ma$ clock. Residual jumps preserve this coupling once the points agree.

For $k=1,2,3$, define $U_k(f)=\tau(f X^k)$. We claim
$$
 U_k(f)=x_k\pi(f)+o(x),\qquad q_k=d_*x_k+o(x),                       \tag{6}
$$
also with $T$ replacing $X$. The estimates are uniform on unit tests. Here are product-rule details. The contraction of $H X^j H$ is
$$
 Q_j=(D+J)q_{j+2}+XDX(q_j+j_j)-(DX+XD)q_{j+1},\qquad
 j_j=\tau(JX^j)=\widetilde q_j-\widetilde q_{j+1}.
$$
This uses the two $A$ terms in $H$ and the two opposite $B$ terms. The drift of $X^k$ is the sum over single insertions of $F_X$ plus all paired insertions with $j$ separating powers replaced by $Q_j$. For $k=2,3$ the $2m XDX$ part of $Q_0$ cancels the internal losses from adjacent $F_X$ insertions. The only gain not multiplied by at least one exterior $X$ is $(D+J)q_k$ from the outermost pair. All other remaining terms have a scalar coefficient $O(x)$ and contain a factor $X$, hence cost $O(x^2)$ in normalized trace against a unit test by the trace norm. For $k=1$ use (1) directly. Thus
$$
 U_k'(f)=-2m U_k(Df)+q_k[\nu(fD)+R(D,f)]+O(x^2)
         =U_k(\mathcal L_\infty f)+o(x).
$$
The same calculation applies to $r^*$ by interchanging the two spaces. Indeed the adjoint of $P$ is $B+A r^*-r^*A'-r^*B^*r^*$, so swap $A$ and $A'$ and replace $B$ by $B^*$. For tests centered under $\pi$, variation of constants against the limiting semigroup gives an exponentially decaying initial term and the convolution of $o(x)$ with an exponential, again $o(x)$ by (5). Subtracting the centered test proves (6). The adjoint calculation also implies equality of the limiting weighted moments by uniqueness of the trace system under the stated swap.

From (5)–(6), $(1/x)'=d_*^2+o(1)$, so $x\sim1/(d_*^2 t)$ and $q\sim1/(d_* t)$. Cyclic trace of the same product rule now gives exactly
$$
 x_2'=2(q^2-2q q_2),\qquad
 x_3'=3(2q q_2-2q q_3-q_2^2).
$$
For example the drift for $x_3$ is $3\tau(F_X X^2)+3\tau(Q_0 X)$, with $j_j=q_j-q_{j+1}$. In clock $d\theta=d_*^2 x\,dt$ the derivatives of $u=x_2/x$ and $v=x_3/x$ are respectively $2-3u+o(1)$ and $6u-3u^2-5v+o(1)$. The clock diverges, the ratios are bounded, and integration of these stable scalar equations yields
$$
 u\to2/3,\qquad v\to8/15.                                        \tag{7}
$$

## 4. A two-sided moment for the conductance noise

Let $Y=Xr^*$ and $Z(f,h)=\tau(f Y h Y^*)$. The conductance noise comes from $\operatorname{Tr} H=-2\operatorname{Re}\operatorname{Tr}(XBr)$. Thus
$$
 \mathcal B_t(1,1)=2Z(D,D),\qquad Z(1,1)=x_2-x_3.                  \tag{8}
$$
One cannot replace both $D$ factors in this formula using only (6).

In the instantaneous product rule the noise and drift of $Y$ are
$$
 A Y-Y A'-r^*B^*Y-Y B^*r^*+XBT,\qquad
 -m(DY+YD)-q r^*DT-\widetilde q XDr^* .
$$
For the drift add $F_X r^*+X F_r^*$ and the contraction $H P^*$, which is $-qDr^*-q r^*D+(2m-\widetilde q)XDr^*$. In $Z$ the last two terms of the displayed drift cost $O(x^2)$ since $\tau |Y|\le x$ and all remaining factors are bounded. Contracting the noise with its adjoint across test $h$ gives
$$
 (D+J)Z(D,h)+YDY^*K_R(h)
 +\tau(D Y h r)\,r^*D Y^*+\text{adjoint of this last term}
 +XDX\,\tau(D T h T).
$$
Here $h$ is real. The last three terms cost $O(x^2)$ after tracing against $f$, by the same trace-norm bound. Consequently
$$
 Z'(f,h)= Z(\mathcal L_\infty f,h)+ Z(f,\mathcal L_\infty h)+o(x).
$$
We used the uniform limit of $R$, $|Z(f,h)|\le x$ on unit tests and (5). The same exponential convolution argument as for (6), now with two evolving tests of which at least one is centered, yields
$$
 Z(f,h)=\pi(f)\pi(h)(x_2-x_3)+o(x).
$$
Combining with (7)–(8),
$$
 \mathcal B_t(1,1)\sim \frac{4}{15t}.                              \tag{9}
$$

## 5. The terminal-time transport of the two test functions

For (4), let $F(u)=\|f_u\|_\infty$ using the nonnegative solution of (3). In backward time $\mathcal L_u$ refreshes at total rate $D(2m-q)$ and kills at rate $Dq$. In particular
$$
 F(u)\le e^{-a\int_u^S q}\le C[(1+u)/(1+S)]^\zeta
$$
for some $\zeta>0$ by (5), and $F$ is nondecreasing in $u$. We need the relative oscillation estimate $\operatorname{osc}(f_u)\le C F(u)/(1+u)$. The backward jump rate is at least $am$ since $2m-q\ge m$, and the refresh law is independent of the starting site. Extrema of the evolving functions on the compact speed interval are locally Lipschitz, so we can take their derivatives almost everywhere by evaluating at extremizers. Let $\rho=\min f/\max f$ at positive backward time. The maximum is positive by comparison with $e^{-b\int q}$. If the current maximum and minimum are $M_0,m_0$, let $z$ be the refresh average, in $[m_0,M_0]$. At the minimum the backward derivative is at least $am(z-m_0)-bq m_0$, at the maximum it is at most $am(z-M_0)$. Hence
$$
 \frac{d\rho}{d(\text{backward time})}\ge am\,\rho(1-\rho)-bq\rho .
$$
For $u$ larger than a fixed constant the trajectory starting at one stays above $1/2$ because $q=O((1+u)^{-1})$. The resulting inequality for $1-\rho$ has decay rate $am/2$ and forcing $bq$, giving $1-\rho\le C/(1+u)$ uniformly in $S$. Increasing $C$ covers the bounded initial interval in $u$ as well. This proves the relative oscillation bound.

Write $c(u)=\pi(f_u)$. Since $\mathcal L_u-\mathcal L_\infty$ tends to zero in operator norm by monotone convergence of the reflection law, and $(\mathcal L_u-\mathcal L_\infty)1=-q D$, invariance gives
$$
 c'(u)=d_*q(u)c(u)+o(F(u)/(1+u)).
$$
The estimate is uniform in terminal times $S\ge u$. Thus for fixed $0<y\le1$, $f_{Sy}\to y$ uniformly over speeds: divide by $c(u)\sim F(u)$, integrate to $S$, and use $c(S)=1$ and $d_*q(u)\sim 1/u$.

Finally the square root of the bracket is a seminorm on linear combinations of test pairs, by the finite noise formula and passage to the limit. It is bounded by a constant times the product of test norms from Section 2. Therefore
$$
 |\mathcal B_u(f_u,f_u)^{1/2}-c(u)^2\mathcal B_u(1,1)^{1/2}|
 \le C F(u)^2/(1+u).
$$
By (9) after changing variables $u=Sy$ in (4), the integrand tends to $(4/15)y^3$. The part $u\le1$ vanishes by the bound on $F$. For $u\ge1$ the rescaled integrand is bounded by $C y^{4\zeta-1}$, which is integrable. Hence (4) tends to $1/15$. BBDR Proposition 9 transfers the first two moments for each fixed $N,S$ since $0\le g\le N$ and removal of the clean lead phases preserves transmission. This proves the asserted order of limits.

## Checks and limits

Run `python -I -B check.py` with NumPy. It independently sums the real Brownian directions in the fractional-linear update for nonconstant channel weights and checks the drifts, quadratic variations and mixed contractions. A three-atom speed law tests equation (2) numerically, including the nonzero drift at the product measure, the positive increments of reflection and the limiting speed bias. The argument uses the cited diffusion input, not a numerical large-$N$ extrapolation. The time-reversal case would introduce transposed contractions and a different diagonal convention. It is not covered by this proof.
