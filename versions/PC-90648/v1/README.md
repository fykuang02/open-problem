# A high-energy return channel forces zero stationary entropy fluctuation rate in quartic chains

**Negative result for [PC-90648](https://openrsi.foundation/openrsi-physics/commons/p/PC-090648/).** I claim the following for the precise open chain of [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5011). For every fixed $N\ge5$ and every allowed temperature/friction tuple, **if** there is a stationary probability, its path entropy with the stationary endpoint term satisfies

$$
 \lim_{t\to\infty}t^{-1}\log\mathbb E_\mu e^{-\lambda W_t}=0
 \qquad (0\le\lambda\le1).                                      \tag{1}
$$

Consequently the combined assertion in the problem is false. If all its finite-volume prerequisites hold, then $e$ is identically zero, contradicting both nontriviality and the strict slope requirement. If any prerequisite fails, the conjunction already fails. This argument makes no assertion that an invariant probability fails to exist. It leaves stationary existence in general, and the separate fluctuation question for $N=4$, undecided. Neither is needed for this refutation.

**Mechanism.** At a very high energy in one interior oscillator, the neighboring momenta have order-one fast oscillations. At the thermostats, at least two bonds away, the fast momentum response tends to zero. A canonical change of coordinates gives a narrow strip in a corrected central energy, with width on the scale of the tiny noise penetrating to the center. On any preassigned time window this energy, measured in its own small units, has a Brownian limit independent of the two remaining chains. Each remaining chain has one bath, and its heat on a return to a compact set is bounded by an energy difference. There is a probability bounded below, independently of the chosen window length, of returning to the strip and the compact set with bounded heats. Iterating at **fixed** energy scale exploits this return. No quantitative stationary tail estimate is necessary.

The high-energy obstruction and the idea of averaging a fast quartic oscillator originate in [Hairer and Mattingly](https://arxiv.org/pdf/0712.3884). An essential-spectrum statement alone would not prove (1). The points needed here are the endpoint derivatives to arbitrary finite distance, a nondegenerate small-noise return in the corrected coordinate, and the iteration with the actual stationary boundary term.

## 1. Finite-time facts

Let $X=(q,p)$, write $I_*= \{1,N\}$ for the baths and put $\mathcal I(q,p)=(q,-p)$. In the units of the question the Hamiltonian is

$$
 H=\sum_i(p_i^2/2+q_i^4/4)+\tfrac12\sum_{i<N}(q_{i+1}-q_i)^2.
$$

Define heat into the chain from bath $a$ by

$$
 Q_a(t)=\int_0^t p_a\circ(dp_a+\partial_{q_a}H\,ds)
 =\int_0^t \gamma(T_a-p_a^2)\,ds+
       \sqrt{2\gamma T_a}\int_0^t p_a\,dB_a .                      \tag{2}
$$

Then $\Delta H=\sum Q_a$. Stopping at an energy level and taking expectations bounds the probability of reaching it before time $t$ by $(H(X_0)+\gamma\sum_a T_a t)$ divided by that level (the sum multiplies $t$). This proves global dynamics since $H$ is coercive and the coefficients are locally Lipschitz. The argument also applies to a segment with a single end bath and an extra quadratic spring pinning its other end.

Here are details of the transition-law facts used below. For any of these chains, at any fixed positive time, the law from any point is absolutely continuous. For any compact sets $K,K'$ there is $m>0$ such that the transition kernel from $K$ dominates $m$ times Lebesgue measure restricted to $K'$. It suffices to use the noise at one endpoint, called site 1 in this paragraph.

1. As a function of the continuous additive driving paths, the final state depends continuously and differentiably on the drives in a neighborhood of each path for which the solution exists on the full interval. This follows by subtracting the additive drive from the momentum and using the ordinary integral equations on bounded sets. Such neighborhoods cover almost all Brownian paths by nonexplosion.
2. The derivative in smooth control directions at endpoint 1 is onto. In the linearization the forcing enters $p_1$, and the Hessian of the potential is tridiagonal with off-diagonal elements $-1$. An adjoint solution annihilating all controls has first momentum component zero throughout. Its differential equation forces the first position component zero, then the second momentum component zero, and so on. Thus no nonzero terminal covector annihilates the range.
3. For a precise density argument choose a countable collection of smooth driving directions, starting at zero, with derivatives dense in $L^2$. For each full-rank finite choice orthonormalize their derivatives. Brownian motion splits into independent standard normal coefficients on these directions and an independent residual Gaussian path. For each fixed residual the ordinary inverse function theorem gives absolute continuity on the open set of nonsingular coefficients, by covering it by countably many local charts. Taking the countable union proves the assertion, also when there is another independent bath.
4. To obtain a local lower bound near an arbitrary source and target, set the second drive, if any, to zero. Prescribe the trajectory of the farthest site as a smooth function. Its equation expresses the preceding position as its second derivative plus a smooth function of its position and velocity. Continue recursively, using the unit bond coefficients. The jets through order $2N-1$ of the farthest trajectory specify all local positions and momenta at either end of the time interval by a triangular map with unit diagonal (use segment length instead of $N$ on a segment). Polynomial interpolation of the two jets leaves a smooth force at site 1 and realizes the transfer. At this control choose the nonsingular directions just described. The inverse function theorem with parameters gives a common target neighborhood with preimages in a bounded coefficient ball and a common Jacobian upper bound for all sufficiently close residual paths and initial points. Such a residual neighborhood has positive probability. Indeed projection along smooth directions is continuous in the supremum norm by integration by parts, and Brownian motion has full support there. The Gaussian density on the coefficient ball is bounded below. This proves a uniform positive density bound on a product neighborhood. A finite cover of $K\times K'$ suffices, taking the smallest positive bound and partitioning overlapping target neighborhoods for each source.

In particular, if an invariant probability exists, it has a density $\rho$ bounded below almost everywhere on every compact set, by integrating from a compact set of positive probability. It is finite almost everywhere. The one-bath segment has its normalized Gibbs law at the bath temperature. We also use a reference process with both baths at temperature one, noise strengths unchanged and frictions $\gamma_a^0=\gamma T_a$. It has invariant density proportional to $e^{-H}$ and is stationary reversible under momentum reversal. For these standard equilibrium facts one can split into Hamiltonian evolution and independent Ornstein–Uhlenbeck updates of bath momenta. Both preserve the Gibbs law and each adjoint is its conjugate under momentum reversal. The symmetric half-step, full-step, half-step composition has the same properties and converges on each fixed time interval to the diffusion by ordinary splitting on bounded sets and localization. For localization, the expected stopped energy increases by at most a constant times the elapsed bath time also along the split trajectories, so the same energy exit estimate applies.

Relative to that reference law, the changed drift at bath $a$ is $\delta_a p_a$ with $\delta_a=\gamma_a^0-\gamma$. Girsanov's formula on bounded paths gives a log likelihood consisting of the initial log density ratio and

$$
 \sum_{a\in I_*}\frac{\delta_a}{2\gamma T_a}
 \left[Q_a-\gamma T_a t+
  \left(\gamma_a^0-\frac{\delta_a}{2}\right)\int_0^t p_a^2\,ds\right].
$$

This is the Itô formula for the likelihood with (2) substituted. Apply the stopped formula and restrict to paths not exiting the bound, then increase the bound. Nonexplosion and equivalence of initial densities give mutual absolute continuity on finite intervals without a global exponential-moment assumption. Under reversal $Q_a$ changes sign, as is also seen directly from the kinetic-energy increment and $\int p_a\partial_{q_a}H\,ds$. Using reversibility of the reference process and $\Delta H=\sum Q_a$ gives

$$
 W_t=\log\frac{\rho(X_0)}{\rho(\mathcal I X_t)}
                      -\sum_{a\in I_*}Q_a(t)/T_a.                 \tag{3}
$$

## 2. Canonical coordinates at a fast oscillator

Fix a center site with both bath distances $d_1,d_N\ge2$, possible for every $N\ge5$. Write $r=\min(d_1,d_N)$. Index each of the two arms outwards by $j=1,\ldots,d_a$; the original bath label $a$ specifies the arm. Suppress that label when clear. For the center alone put $q_{\rm c}=Q/\epsilon,\ p_{\rm c}=P/\epsilon^2$, where $\epsilon>0$ will tend to zero. The slow variables are called $(q,p)$ in this section. The pure arm Hamiltonian $H_s(q,p)$ is the sum of the two separate chain Hamiltonians including $\tfrac12 q_1^2$ on each inner end. Write $U(q)$ for the sum of their two inner positions. The scaled central Hamiltonian $P^2/2+Q^4/4+\epsilon^2Q^2$ has action and angle $I,\theta$, frequency $\Omega_\epsilon(I)=h_\epsilon'(I)>0$, and coordinate $Q_\epsilon(\theta,I)$, of zero angular average.

For clarity take $I$ to be the area inside an orbit divided by $2\pi$, and take $\theta$ to increase uniformly with the fraction of an orbit since the positive turning point. On a compact interval about $I=1$ this is a smooth symplectic chart on a cylinder, with derivatives bounded uniformly down to $\epsilon=0$. The turning point varies smoothly, and integrating the Hamiltonian flow to a transversal return gives smooth periods. Differentiating the area gives the period, which yields the canonical normalization. Half-period inversion gives the zero mean. Physical symplectic scaling makes the conjugate momentum of $\theta$ equal to $\epsilon^{-3} I$. The total Hamiltonian is

$$
 \epsilon^{-4}h_\epsilon(I)+H_s(q,p)
                -\epsilon^{-1}Q_\epsilon(\theta,I)U(q).
$$

We construct variables $(\vartheta,A,x,y)$, with $\epsilon^{-3}A$ conjugate to $\vartheta$, by the mixed generating function
$\epsilon^{-3}\theta A+q\cdot y+W(\theta,A,q,y)$:
$$
 I=A+\epsilon^3 W_\theta,\quad p=y+W_q,\quad
 \vartheta=\theta+\epsilon^3W_A,\quad x=q+W_y .                   \tag{4}
$$
Here subscripts denote partial derivatives. This map will be used only on fixed compacts of the arms and on action annuli inside the above chart. All asymptotic estimates on such sets hold with any fixed finite number of derivatives. For any prescribed integer $M\ge2r+3$ we obtain
$$
 H=\epsilon^{-4}h_\epsilon(A)+H_s(x,y)+K_0(A)
       +\sum_{n=1}^M\epsilon^n K_n(A,x,y)
       +O(\epsilon^{M+1}),                                       \tag{5}
$$
with bounded smooth coefficients, which may depend smoothly on $\epsilon$. In particular $K_0$ has no arm dependence.

### 2.1. Construction and distance count

We give the recursion to track the first small term at either thermostat. Temporarily regard $h_\epsilon,Q_\epsilon$ as fixed smooth functions $h,Q$ and use an independent formal parameter for the displayed powers of $\epsilon$ in (4) and (5). At the end take the formal parameter equal to $\epsilon$. Set $W=\sum_{n=0}^{M+1}\epsilon^n W_n$ and normalize $W_n$ to zero angular average. Compare the two Hamiltonian expressions in the independent variables $(\theta,A,q,y)$, with $x=q+W_y$. In order $-1$ the equation is
$$
 \Omega (W_0)_\theta=Q(\theta,A)U(q),\qquad W_0=F_0(\theta,A)U(q).
$$
Thus $F_0$ is the zero-mean primitive of $Q/\Omega$. At order zero the remainder before choosing $W_1,K_0$ is
$$
 H_s(q,y+(W_0)_q)-H_s(q,y)=F_0\sum_{\text{arms}}y_1+F_0^2 .
$$
Consequently $K_0=\overline{F_0^2}$, with a bar denoting angular average. Generally, in order $n-1$ for $n\ge1$, write the left side minus the proposed right side as
$$
 \Omega (W_n)_\theta+R_{n-1}(\theta,A,q,y)-K_{n-1}(A,q,y).
$$
All terms in $R_{n-1}$ are known since $(W_0)_y=0$. Take $K_{n-1}=\overline{R_{n-1}}$ and use the periodic zero-mean primitive for $W_n$. Taylor's formula gives (5). Invertibility on slightly smaller compacts follows from (4) being a smooth perturbation of the invertible momentum translation $p=y+(W_0)_q$ with all other variables unchanged. In particular the estimates transfer to the new coordinates.

Assign indices $2j-2$ to $q_j$ and $2j-1$ to $y_j$ on both arms. Define zero-mean periodic functions by
$$
 \Omega \partial_\theta F_n=-F_{n-1}\quad(n\ge1).
$$
Then $W_n$ depends only on arm variables with index at most $n$, and its terms involving index exactly $n$ equal $F_n$ times the sum of the variables at that index. An empty sum is allowed. Also $K_{n-1}$ involves indices at most $n-1$.

To check the induction, nonlinear terms from the fast Hamiltonian start with $\epsilon^2 W_\theta^2$ times smooth factors, and the Taylor remainder from the coupling after its initial term starts with $\epsilon^2 U W_\theta$. They cannot reach index $n$. In the kinetic energy, $y\cdot W_q$ reaches it only through $y_j\partial_{q_j}W_{n-1}$ for $2j-1=n$. The term $|W_q|^2/2$ cannot reach it. In the negative of the arm potential $-V_s(q+W_y)$ the linear term $-\nabla V_s(q)\cdot (W_{n-1})_y$ reaches it only via $+q_{j+1}\partial_{y_j}W_{n-1}$ for $2j=n$, from the unit spring. The onsite term and the inward neighbor have lower index. A higher Taylor term uses at least two positive-order factors from $W_y$. Each differentiated momentum then has index at most $n-2$, and the quadratic springs have constant second derivatives while higher onsite derivatives are local. Finally, expanding an earlier $K_i(A,q+W_y,y)$ uses variables of index at most $i$ and factors of order at most $n-1-i$. Thus the top term of $R_{n-1}$ is exactly $F_{n-1}$ times the sum at index $n$. Its angular mean is zero. This proves the induction, including the sign.

### 2.2. Derivatives at the baths

Let $E=\epsilon^{-4}h_\epsilon(A)$ and $k=2r-2\ge2$. Holding original variables other than the differentiated momentum fixed, we have
$$
 \partial_{p_a}E=\epsilon^k{\bf1}_{d_a=r}
                   F_k(\vartheta,A)+O(\epsilon^{k+1}),\qquad
 \partial^2_{p_a}E=O(\epsilon^{k+1}).                            \tag{6}
$$
In fact the endpoint momentum variable in $W$ has index at least $k+1$, and its first occurrence at that order, if present, has coefficient independent of the arms. Differentiate the first two equations in (4) in $p_a$ at fixed $\theta,I,q$. Put $D_a=\partial_{p_a}$ and let $e_a$ be the unit vector in the endpoint momentum direction. Then
$$
 (1+\epsilon^3W_{\theta A})D_a A=-\epsilon^3 W_{\theta y}D_a y,\qquad
 (1+W_{qy})(D_a y-e_a)=-W_{qA}D_a A-W_{qy}e_a .
$$
Here $W_{\theta y}=O(\epsilon)$, $W_{qy}=O(\epsilon)$, $W_{qy}e_a=O(\epsilon^{k+2})$, and
$W_{\theta y}e_a=\epsilon^{k+1}{\bf1}_{d_a=r}\partial_\theta F_{k+1}+O(\epsilon^{k+2})$.
It follows that $D_a A=O(\epsilon^{k+4})$ and $D_a y-e_a=O(\epsilon^{k+2})$. Substitution into $D_a E=\epsilon^{-4}\Omega D_a A$ gives (6) by the primitive recursion. The second derivative follows by smooth differentiation of the same expansions, first in the original variables where the leading coefficient can be taken at $(\theta,I)$, independent of $p_a$. By (5) the Hamiltonian drift of $E$ is $O(\epsilon^M)$ since its Poisson bracket with the remainder costs a factor $\epsilon^{-1}$. The function $F_k$ has zero mean and strictly positive mean square at $\epsilon=0,A=1$, since repeated derivatives recover a nonzero multiple of $Q$.

## 3. A fixed-window limit with heats

Fix $t_0>0$. Take initial conditions with $(x,y)$ in a fixed compact converging to a limit, arbitrary angular phases, and
$$
 Z(0)=\frac{E(0)-\epsilon^{-4}h_\epsilon(1)}{\epsilon^k}\longrightarrow z .
$$
Use $Z(t)$ for the same corrected and rescaled energy. This implies $A(0)=1+O(\epsilon^{k+4})$. On $[0,t_0]$ the joint limit as $\epsilon\downarrow0$ is as follows.

* $(x,y)$ tends to the two isolated arms for $H_s$, with the actual noise and friction at their outer ends only.
* $Q_a$ tends to the corresponding isolated-arm Hamiltonian increment.
* $Z$ tends to $z+\sigma B_*$, where $B_*$ is a Brownian motion independent of both arms and
$$
 \sigma^2=\sum_{a:d_a=r}2\gamma T_a
    \int_0^{2\pi} F_k(\vartheta,1;0)^2\,\frac{d\vartheta}{2\pi}>0.   \tag{7}
$$

The chart need only be used until exit from a slightly enlarged action annulus or a sufficiently large compact in the slow variables. In the following statements the probability of such exits can be made arbitrarily small, in the limit, by enlarging the slow compact. In particular no global change of coordinates is assumed.

To prove the limit, (4)–(5) in the new variables give the arm Hamiltonian vector field up to bounded $O(\epsilon)$ errors on fixed compacts. The baths are at distances at least two, so $p_a=y_a+O(\epsilon)$, $D_a(x,y)=(0,e_a)+O(\epsilon)$ and $D_a^2(x,y)=O(\epsilon)$. Thus the arm drift and diffusion converge to those stated, with smooth local error $O(\epsilon)$. For the angle the Hamiltonian drift is $\Omega_\epsilon(A)/\epsilon+O(\epsilon^3)$ and the bath terms are bounded. For the scaled energy Itô's formula gives
$$
 dZ=\sum_{a:d_a=r} F_k(\vartheta,A;\epsilon)
         [-\gamma p_a\,dt+\sqrt{2\gamma T_a}\,dB_a]+dR_\epsilon ,  \tag{8}
$$
where the drift and diffusion coefficients in the remainder are bounded by $C\epsilon$ by (6). In particular the stopped $Z$ has bounded expected squared supremum for fixed $t_0$ and compact, uniformly for the specified initial data. As long as the action is in the chart, $|A-1|\le C\epsilon^{k+4}|Z|$. Exit through the action boundary before the slow exit has vanishing probability. Coupling the slow variables with the isolated arms driven by the same Brownian motions gives convergence uniformly in probability on the stopped interval by the local Lipschitz estimate and the stochastic maximal inequality. The same argument using (2) gives convergence of the heats, with the limiting expression equal to the arm energy difference by Itô's formula. Nonexplosion of the isolated arms and the stopped comparison remove the slow cutoff, first sending $\epsilon$ to zero and then the compact radius to infinity.

For completeness consider angular averages before either exit. Replacing $A$ by 1 in (8) changes the stopped integrals by a vanishing term. For a smooth periodic mean-zero function $f_\epsilon$ with uniformly bounded derivatives, take the periodic primitive divided by $\Omega_\epsilon(1)$. Itô's formula applied to $\epsilon$ times this primitive at $\vartheta$, multiplied by $1$ or $y_a$, shows
$$
 \int_0^{t\wedge\mathrm{exit}} f_\epsilon(\vartheta_s)
                          g_s\,ds\longrightarrow0,\qquad g=1,\ y_a ,
$$
uniformly in probability for $0\le t\le t_0$. Indeed the leading drift gives the integral times $\Omega_\epsilon(A)/\Omega_\epsilon(1)$, whose ratio tends to one. All remaining terms carry $\epsilon$ times bounded drift or diffusion coefficients, including the quadratic covariations. This proves disappearance of the friction integral in (8). The martingale there has quadratic variation converging to $\sigma^2 t$ by applying the same estimate with $F_k^2-\overline{F_k^2}$. Its covariations with both bath Brownian motions tend to zero by the estimate with $F_k$ itself.

These conclusions extend after removing the cutoffs as above. More explicitly one can stop the added martingale at the chart boundary or an increasing slow radius chosen diagonally so the exit probability vanishes and the foregoing stopped errors vanish. Its leading integrands $F_k(\vartheta,1;\epsilon)$ are uniformly bounded. The joint vector of this martingale and the two unstopped bath Brownian motions is tight in continuous path space by the fourth moment estimate for bounded integrands. Bounded fourth moments also allow passage of the martingale and product-minus-bracket identities to subsequential limits, testing against bounded continuous functions of the paths up to an earlier time. The deterministic limiting bracket matrix and Lévy characterization give the claimed independent Brownian limit. The isolated arms are continuous functionals of the bath Brownian paths at every bounded solution on the interval, by additivity of the noise. Their energy changes are then continuous functionals as well. This proves the full joint assertion.

## 4. Return blocks, with the order of limits made explicit

Fix a compact box $K$ in isolated-arm phase space with nonempty interior. Denote the product Gibbs law of the two isolated arms by $\pi$. There is $p>0$ such that for every $\tau\ge1$ the probability of ending in $K^\circ$ at time $\tau$, starting anywhere in $K$, is at least $p$. Indeed take another compact $K'$ with $\pi((K')^c)<\pi(K^\circ)/2$. The one-step kernels at time one from $K$ dominate a constant multiple of $\pi$ restricted to $K'$ by Section 1 applied to both arms. Integrating the remaining time against this restriction and using invariance proves the assertion. Let $B$ exceed by one the larger of the oscillations of the two arm energies over $K$. An isolated-arm return automatically gives $|Q_a|<B$ for both baths.

Now choose **any** $\tau\ge1$. For sufficiently small $\epsilon$ let $\mathcal C_{\epsilon,\tau}$ be the closed set
$$
 (x,y)\in K,\qquad |Z|\le\sqrt{\tau},\qquad
 \vartheta\text{ arbitrary},
$$
in the chart about $A=1$. For each such fixed $\epsilon$ this is a compact set with nonempty interior in the original phase space. For all sufficiently small $\epsilon$ (depending on $\tau$), uniformly over starts in this set,
$$
 \mathbb P\{X_\tau\in\mathcal C_{\epsilon,\tau},\
                |Q_1(\tau)|<B,\ |Q_N(\tau)|<B\}
                  \ \ge\ p_*>0,                                  \tag{9}
$$
where $p_*$ can be fixed independently of $\tau$.

Indeed take any convergent subsequence of the initial arm states and rescaled energy, extracting one by compactness if necessary. Section 3 applies independently of the initial phase. The limiting Brownian return into the open energy interval has probability at least
$$
 p'=\inf_{|u|\le1}\mathbb P\{|u+\sigma G|<1\}>0,\qquad
 G\sim\mathcal N(0,1).
$$
It is independent of the isolated-arm return, so the lower limit for the event with strict inequalities is at least $pp'$ by weak convergence. Chart failures before time $\tau$ have vanishing probability as detailed above, or one can first restrict the limiting arm paths to a sufficiently large open bounded tube and then increase its radius. Taking $p_*=pp'/2$ and arguing by subsequences proves (9).

Assume now that a stationary law exists. For this fixed $\tau$ choose **one** sufficiently small $\epsilon$ for (9), and write $\mathcal C=\mathcal C_{\epsilon,\tau}$. By Section 1 there is a positive stationary mass $m$ inside $\mathcal C$ where $\rho$ is bounded above by some finite $b_1$. Also $\rho$ is bounded below almost everywhere on $\mathcal I\mathcal C$ by some $b_2>0$. These constants can deteriorate arbitrarily as $\epsilon$ decreases. For any integer $n$ the probability of starting in that first subset and satisfying (9) for every successive block is at least $m p_*^n$ by the Markov property. The total heats are additive and the density term in (3) uses only the two endpoints of the entire run. Thus on this event, up to a null set,
$$
 W_{n\tau}\le \log(b_1/b_2)+n B(1/T_1+1/T_N).
$$
Consequently
$$
 \liminf_{n\to\infty}\frac1{n\tau}
   \log\mathbb E_\mu e^{-\lambda W_{n\tau}}
 \ge \frac{\log p_*-\lambda B(1/T_1+1/T_N)}{\tau}.                 \tag{10}
$$

For $0\le\lambda\le1$ the expectation is at most 1 by concavity applied to the reversed-to-forward likelihood. It is nonincreasing in time. In fact both the forward and the reversed stationary path laws restrict consistently to shorter intervals, so the shorter likelihood is a conditional expectation of the longer one, and the same concavity applies. Hence the bound (10) extends to the lower limit over all times, by bounding the expectation from below by that at the next multiple of $\tau$. Finally send $\tau$ to infinity. This proves (1), including the endpoints. At no point is a high-energy parameter scaled with the long observation time inside the limit.

## 5. Context and reproduction

The earlier [proposal #5011](https://github.com/OpenRSI-Foundation/physics-commons/issues/5011) distinguishes this model from the [anharmonic-reservoir fluctuation theorem](https://arxiv.org/abs/math-ph/0110025) and from hypotheses in the [network stationary-state paper](https://arxiv.org/abs/1712.09413). We use neither theorem. The equilibrium reference calculation is finite-time, and the long-time lower bound uses rare paths in the exact specified generator. The argument gives no bound on the stationary mean heat current from a derivative of finite-time generating functions. Interchanging the derivative and the long-time limit at zero would require additional justification.

There is no project checker for this problem. The proof is analytic. [check.py](check.py) checks two ingredients independently in the harmonic fast-oscillator test case and in the quartic orbit equation, with [recorded output](check_output.txt). See the [work log](log.md) for the proof development. No numerical calculation establishes the limiting claim.
