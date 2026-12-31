# One noisy current suffices for persistent spacing spread in a discrete nonreciprocal Cahn–Hilliard ring

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-7408](https://openrsi.foundation/openrsi-physics/commons/p/PC-007408/). Related contributions include [#8392](https://github.com/OpenRSI-Foundation/physics-commons/issues/8392).

I use the drift of [Brauns and Marchetti](https://arxiv.org/abs/2306.08868) in the normalization of [the simulations in #8392](https://github.com/Schuture/physics-commons-solutions/blob/c571a011ee1fe8ade3121b15130fce4f99c94c13/swarm/PC-007408/solution.md). This is a continuous-time **fixed mesh** result. The main result permits the second current to be completely noiseless. I give the two-noise argument first and then remove the second noise. I count geometrically defined peaks, without equating a spectral average to a wavelength.

## System and result

On a periodic lattice with $N$ sites let $B$ be the oriented incidence matrix, $K=BB^T$ and use independent standard edge Brownian motions. In lattice units consider zero-mean fields
$$
du=-K(au+b u^3+\kappa Ku+c v)\,dt+\sqrt{2D_1}B\,dW_1,\qquad
dv=-K(d u+e v)\,dt+\sqrt{2D_2}B\,dW_2
$$
with componentwise cube, $b,e,\kappa,D_1,D_2>0$, $cd<0$. This includes $a=-1,b=\kappa=1,c=-0.2,d=0.2,e=0.1$. Fixed mesh factors can be absorbed into coefficients.

Partition into $M$ consecutive blocks of a fixed size $s$, $N=sM$. A peak is a block whose mean $u$ exceeds a fixed finite threshold and both neighbors strictly. Let $Z_k$ count peaks whose **next** peak clockwise is $k$ blocks away. Take stationary time first, then $M\to\infty$. For every fixed $k\ge2$,
$$
\lim_{\epsilon\downarrow0}\limsup_{M\to\infty}
 \Pr\{ Z_k/M\le\epsilon\}=0. \tag{1}
$$
The finite-volume stationary law is unique and reached from every deterministic initial configuration with the prescribed means. In particular the peak count $Z$ has $\liminf \mathbb EZ/M>0$, so $N/\mathbb EZ$ stays bounded. The random ratio $N/Z$ is tight in the large-volume limit, declaring it infinite when $Z=0$. Two different fixed $k$ in (1) show that a single spacing cannot carry asymptotically all the empirical mass, since $Z_k/Z\ge Z_k/M$ when $Z>0$.

## Stationary moments

Put $\lambda=-c/d$ and use the inverse of $K$ on mean-zero vectors. For $V=(u^TK^{-1}u+\lambda v^TK^{-1}v)/2$ the generator satisfies
$$
\mathcal LV=-a\|u\|^2-b\sum u_i^4-\kappa u^TKu-\lambda e\|v\|^2+(N-1)(D_1+\lambda D_2).
$$
The mixed term cancels. This is bounded above by $CN-b\sum u_i^4/2-\lambda e\|v\|^2$. At each finite volume this gives nonexplosion by stopping at large $V$, and tight time averages by integrating the bound. Their invariant limit has the same moment bound by truncation. The diffusion is elliptic on the two mean-zero subspaces. Smooth local drift and constant full-rank diffusion there give positive continuous transition densities locally by killing on enclosing balls and using the interior heat kernel. In particular compact sets have a common minorization at any fixed positive time. The drift also bounds $\mathcal LV$ by $C_N-c_N V$ with $c_N>0$, so the standard Harris drift and minorization criterion gives uniqueness and convergence in total variation at fixed $N$. Translation invariance now gives a **uniform** single-site fourth moment of $u$.

## Changing finitely many blocks costs bounded entropy

Write $\mu$ for the stationary law. For any fixed finite template $h$ of zero sum supported on a consecutive interval, let $\mu_h$ be its translate in $u$. Then
$$
D_{\rm KL}(\mu_h\Vert\mu)\le C_h
$$
independently of ring size once the template fits. To prove it, on $0\le t\le1$ translate a stationary path to $(u+th,v)$. Solve $Ba_h=h$ by cumulative sums inside the interval. The additional edge drifts in Brownian units are
$$
\frac{a_h+B^T[ath+b((u+th)^3-u^3)+\kappa tKh]}{\sqrt{2D_1}},\qquad
\frac{B^T dth}{\sqrt{2D_2}}.
$$
Their integrated expected squared norm is bounded by a constant times $1+\sum_{i\in\mathrm{supp}\,h}\mathbb E u_i^4$, since the cubic difference is only quadratic in $u$. No global change of chemical potential is needed. Stop this added control at energy $R$ and continue with the unforced dynamics. For the stopped law Girsanov and data processing bound endpoint relative entropy by half the expected energy under the controlled process. Indeed the negative stochastic exponential removes the extra drift, has mean one by the stopping bound, and its expected negative log is half the energy. The controlled path equals the prescribed translate until stopping, so these bounds are uniform in $R$. The probability of stopping goes to zero. Lower semicontinuity gives the assertion.

## One forced current suffices

The same result holds for $D_1>0$, $D_2=0$, and the entropy and counting estimates are uniform even for $0\le D_2\le D_{\max}$ at fixed $D_1$. This is the main extension relative to the independent positive current setting of [Qian, #16580](https://github.com/OpenRSI-Foundation/physics-commons/issues/16580), [fixed version](https://github.com/QingyunQian/OpenProblemHunter/blob/ab7cb31e0efa4446c21551e8ad36bc198bcb3a44/problems/soft-matter/PC-007408-stationary-current-noise-spacing/README.md). That work treats a continuum model. Here the conclusion is for a fixed lattice. No continuum one-noise theorem is claimed.

The drift bound above still holds. For completeness, finite-volume minorization in the singular case can be obtained directly on the pair of zero-mean spaces. Prescribe a smooth mean-zero path $v$ with arbitrary starting and ending states and derivatives $-K(du+ev)$ at both ends by cubic interpolation. Along it prescribe
$$
 u=-d^{-1}(K^{-1}\dot v+ev).
$$
Thus both fields have the required endpoints and the unforced equation holds. The remaining smooth forcing in the first equation can be supplied through $B$ since its image is the mean-zero space. Varying the final states in this construction gives a smooth family of deterministic Brownian controls whose endpoint derivative has full rank.

Here are details for the resulting local lower bound. At each starting point aim at the same target zero in time one. In the finite-dimensional span of this control and its endpoint derivatives choose an orthonormal basis of smooth control rates in time and edge space. Decompose the Brownian path into independent standard normal coefficients multiplying their primitives and an independent residual Gaussian path. The residual has positive probability in each uniform neighborhood of zero. Indeed each coefficient is a continuous linear functional of the path by integration by parts, so a sufficiently small Brownian path suffices. For additive noise the integral equation depends continuously on the driving path locally around the chosen controlled trajectory, with continuous first derivatives in those coefficients by the variational ODE. One can cut off outside a large enclosing ball for this local argument. A square minor of the endpoint derivative is invertible. Holding the other coefficients close to their specified values and the residual small, the inverse function theorem with parameters gives a common output ball about zero and bounded Jacobian on a preimage patch, also for nearby initial states. The Gaussian coefficient density is bounded below on that patch. Integration gives a common Lebesgue minorant there. Finitely many initial neighborhoods cover each compact, so shrinking the ball and lower constant gives the required common minorization. The same drift and Harris argument applies.

For the volume-independent entropy estimate the preceding interpolation with $K^{-1}$ would be wasteful. Instead set
$$
 \eta(t)=t^2(t-1)h,\qquad U=\dot\eta+eK\eta,\qquad V_0=-dK\eta.
$$
These deterministic increments start from zero, end at $(h,0)$, and obey $\dot V_0=-K(dU+eV_0)$ identically. They enlarge the spatial support by at most one site on either side. Choose the compact edge primitive $B a_h(t)=\dot U$ by cumulative sums, possible since $\dot U$ has zero sum. Translate the stationary path by $(U,V_0)$. The sole extra Brownian control is
$$
 [a_h(t)+B^T(aU+b((u+U)^3-u^3)+\kappa KU+cV_0)]/\sqrt{2D_1},
$$
where $a_h(t)$ denotes the edge primitive and the scalar $a$ in $aU$ is the drift coefficient. Its expected energy uses only the uniform fourth moment already proved. The same stopped entropy argument works, even with the second noise absent. All constants used in the counting estimate below can thus be taken independent of $D_2$ on the stated bounded interval.

## A count estimate without spatial mixing

Fix $\eta>0$. With probability at least $1-\eta$ all original means in blocks $-1,\ldots,k+1$ lie in $[-A,A]$ for some $A$ independent of $M$, by the moment bound. Choose a deterministic template constant within these blocks so that for every such input there are peaks at 0 and $k$ and none strictly between. For example give the two target blocks a common high level and the intervening blocks strictly decreasing lower levels, all drops larger than $2A+1$, with both exterior neighbors low. Take the high level above the threshold plus $A$. Compensate the total shift on one more exterior block. Changing this fixed interval changes $Z_k$ by at most a constant $C_k$, because each counted event reads only $k+3$ consecutive blocks.

Let $E$ be the event that block zero starts such a spacing and $Z_k\le\epsilon M+C_k$. By block translation invariance $\mu(E)\le\epsilon+C_k/M$. The translated probability satisfies $\mu_h(E)\ge\mu(Z_k\le\epsilon M)-\eta$. Binary relative entropy gives
$$
\mu(Z_k\le\epsilon M)\le\eta+
\frac{C_h+\log2}{\log(1/(\epsilon+C_k/M))}
$$
whenever the denominator is positive. Taking limits in the order of (1), then $\eta\downarrow0$, proves the claim.

This proof permits extremely rare noise-created peaks. It gives no useful estimate of their abundance as $D_1\downarrow0$, no uniform mesh limit and no equilibration time at increasing volume. A finite dominant wave spacing and a broad distribution of detected spacings are compatible.

## Reproduction

Run `python -B -X utf8 check.py` from this folder using the Python 3 standard library. See [the calculation](check.py), [its output](check_output.txt) and [the research summary](log.md). The script tests selected steps only.
