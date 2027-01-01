# PC-8149 · Integer response modes and a two-step large-activity bound for a compact flock

**Partial result.** I construct a time-discrete periodic model with a tunable plaquette weight, eliminate its angles in favor of integers, and prove suppression of every nonuniform outgoing response mode after two steps. The bound is at fixed cutoff and positive noise. Taking bare activity to infinity in one discrete update is a different limit from following the infrared renormalization flow. No continuum duality is inferred.

## Choice of microscopic rule

Use a square torus of side at least three with unit lattice spacing, $N$ sites, normalized angular Haar measure, and step $h>0$. Use the lab-frame divergence in [Large Spin-Wave Fluctuations Suppress Activity in Malthusian Flocks, supplementary derivation](https://arxiv.org/pdf/2608.05805#page=11). For smooth fields, $\partial_x\sin\theta-\partial_y\cos\theta$ equals advection along the heading. Subtracting uniform advection by a change of frame in the smooth continuum gives the interaction in [the corrected question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008149/). We do not identify that change of frame with a fractional translation on the lattice. The sign of the activity can be absorbed in $\lambda$.

Let $D^-_a f_i=f_i-f_{i-e_a}$. Define
$$
 B_i(\theta)=\sum_{j\sim i}\sin(\theta_j-\theta_i),\qquad
 A_i(\theta)=D^-_x\sin\theta_i-D^-_y\cos\theta_i,
 \qquad u=\theta+h\kappa B+h\lambda A+h f .
$$
Here $f$ is a deterministic torque. The sine Laplacian and backward fluxes give one periodic regularization, not a unique prescription for defect cores. The unit-spacing rule need only approximate the smooth derivatives at long wavelengths. Write
$$
 W_D(z)=\sum_{k\in\mathbb Z^N} e^{-D\|k\|_2^2}e^{-ik\cdot z},\qquad D=h\Delta>0 .
$$
This is the product wrapped normal with pre-wrapping variance $2h\Delta$ per angle, consistent with [correction #7656](https://github.com/OpenRSI-Foundation/physics-commons/issues/7656).

Let $d_{ij}$ be the principal difference $\operatorname{Arg}e^{i(\theta_j-\theta_i)}$. Use oriented edges with antisymmetric tie breaking. Write $q_p=\sum_{\partial p} d_{ij}/(2\pi)$ for a counterclockwise plaquette. Almost everywhere $q_p=0,\pm1$. For $0<y\le1$ set
$$
 V_y(z)=\prod_p [1+(y-1)q_p(z)^2],\quad
 G(u)=\int W_D(z-u)V_y(z)\,dz,\quad
 K_y(\theta,dz)=\frac{W_D(z-u)V_y(z)}{G(u)}\,dz.
$$
Each newly sampled slice pays one factor $y$ per unit vortex. This is a defect occupancy weight per update, including persistence. It is not a separate Poisson rate for nucleation. At $y=1$ the process is exactly the wrapped Euler update. At other $y$ the rule changes the process, with normalization at **each** step. In particular a vortex weight added without the denominator would reweight the initial history as well.

## An angle-free expansion

Use $\widehat V_j=\int V_y(z)e^{-ij\cdot z}\,dz$, and the same convention for $b_l=\widehat{(1/G)}_l$. First compute the following purely integer data.

* Replace each principal difference by its Fejér series in the edge angle. At cutoff $M$, the coefficient for $0<|a|\le M$ is $(1-|a|/(M+1))\,i(-1)^a/a$ and the constant is zero. Form the plaquette polynomials and multiply. A link index $a$ contributes $-a,+a$ to its endpoints. Keep the terms with total site indices $j$. The limit is $\widehat V_j$ by bounded convergence, since each Fejér mean is bounded by $\pi$ and converges off the branch cuts. Take the coefficient limit before the next operation.
* The coefficients of $G$ are $e^{-D\|j\|^2}\widehat V_j$. The reciprocal coefficients follow by convolution from $\sum_{a\ge0}(1-G)^a$. Indeed $y^N\le G\le1$, so the series converges uniformly. The reciprocal is smooth, hence $\sum_l(1+\|l\|)^s|b_l|<\infty$ for every fixed $s$. This uses smoothness of the Gaussian convolution, with no assertion of smoothness for the vortex count.

Each time edge now carries two integer vectors $k,m$ with factor
$$
 e^{-D\|k\|^2} b_{m-k}\exp(ihm\cdot f).
$$
It inserts $V_y(z)e^{-ik\cdot z}$ at its destination and $\exp(im\cdot\theta+ihm\cdot(\kappa B+\lambda A))$ at its origin. For fixed $m$ the latter interaction has a product Fourier expansion.

1. For every unoriented bond choose orientation $i\to j$. Assign integer $a$ with factor $J_a(h\kappa(m_i-m_j))$ and angle factor $e^{ia(\theta_j-\theta_i)}$.
2. At site $i$ put $c_i=m_i-m_{i+e_x}$ and $d_i=m_{i+e_y}-m_i$. Write $c_i\sin t+d_i\cos t=R_i\sin(t+\alpha_i)$. Give the site integer $b$ the factor $J_b(h\lambda R_i)e^{ib\alpha_i}$ and angle factor $e^{ib\theta_i}$. A zero radius permits only zero index.

These are the Fourier coefficients of the exponential of a sine. At every internal slice sum the incoming index $-k$, outgoing $m$, incident signed bond indices, site indices and any angular observable index into $w$. Integration yields $\widehat V_{-w}$. At the terminal slice omit outgoing factors. The initial state can be fixed, or integrated using its given characteristic coefficients with no incoming factor. Thus angle correlations follow by integer insertions. A derivative in a chosen torque component inserts $ihm_i$, **including** the normalization response. This proves equality on any finite history. For convergence first sum the inner expansions at fixed time-edge indices, where they converge absolutely. Then sum those indices using the Gaussian and reciprocal bounds and unit modulus before expansion. A finite number of source derivatives is allowed.

## Why two steps give a small parameter

Let the torque vary between steps. In the second kernel retain only $m$ constant across the sites. Call this kernel $Q_y$. Equivalently, average its **proposal center** $u$ over all shifts in the subgroup $\{\delta: \sum_i\delta_i=0\bmod 2\pi\}$, since its annihilator consists of the constant integer vectors. This proves positivity and normalization of $Q_y$. It depends on the entering configuration only via its total angle since both drifts sum to zero.

For any fixed finite derivative order in the two torques, with $P_1,P_2$ the two original kernels acting on bounded functions, one has
$$
 \left\|\partial_f^\beta(P_1 P_2-P_1 Q_y)\right\|_{\infty\to\infty}
 \le C_{\beta,N,D,h,\kappa,y}(h|\lambda|)^{-1/2},\qquad h|\lambda|\ge1 .
$$
The bound is uniform in the starting configuration and torques. To prove it take a discarded $m$. Connectivity implies $R_i\ge1$ somewhere. Hold every middle angle except $\theta_i$ fixed. The active factor there is $e^{ih\lambda R_i\sin(\theta_i+\alpha_i)}$. The rest of the middle-slice weight has supremum plus total variation bounded by $C(1+\|m\|_1)$ uniformly in the first proposal center. Indeed the first wrapped noise and its torque derivatives are smooth with bounded derivatives in the sampled angle. The first denominator is independent of that angle. The vortex factor is piecewise constant with jumps only where an incident difference crosses the cut. Finally the linear phase and the diffusion phase have derivatives bounded by $C(1+h|\kappa|)\|m\|_1$. The bounded terminal test function has already been integrated against $V_y(z)e^{-ik\cdot z}$.

For amplitude of bounded variation and frequency $a\ge1$, delete intervals of radius $a^{-1/2}$ around the stationary points of the sine. The loss is at most a constant times $a^{-1/2}$ times the supremum. On each remaining monotonicity interval of the cosine, integration by parts against the phase costs at most a constant times $a^{-1/2}$ times the variation plus supremum. Apply this with $a=h|\lambda|R_i$. The remaining sum is bounded by a constant times
$$
 \sum_{k,m}e^{-D\|k\|^2}|b_{m-k}|(1+\|m\|_1)^{1+|\beta|}<\infty .
$$
The derivative estimate uses independent external torques at the two updates. It does not differentiate an initial measure that depends on the drive.

For $y=1$ let $E$ average a configuration over its fixed-total subgroup. Then $Q_y=P_2 E$. Every update preserves the space of functions of the total angle alone, convolving this angle with a wrapped Gaussian of parameter $ND$ and translating by $h\sum f_i$. Two steps therefore have norm at most $C(h|\lambda|)^{-1/2}$ on bounded functions modulo total-angle functions. Indeed subtract any such function before applying the difference and take the infimum over subtractions. There is a caveat for $0<y<1$. $V_y$ is invariant under **common rotations**, but that alone need not preserve functions of the total angle under the normalized update. We therefore restrict the iterated contraction to $y=1$.

The two-step estimate illustrates how integer gradients suppress nonuniform response modes despite the derivative coupling. The compact KPZ dual of [Sieberer et al.](https://arxiv.org/abs/1604.01043) motivates a lattice analysis but concerns a different nonlinearity. Here the reciprocal weight, bond factors and active factors all follow from the stated flock update. The constants can deteriorate as noise decreases, the lattice grows or the core weight vanishes. In particular taking $h$ small at fixed bare activity lies outside this expansion. I have neither obtained the required Lifshitz scaling nor related a weak dual limit to the continuum strong-coupling flow.

## Improvement using two distinct integration sites

For a nonconstant integer vector $m$ mark all sites $i$ with $R_i>0$. Two marked sites can always be chosen which are **not** nearest neighbors. In any row which varies in $x$ at least two sites are marked by the forward horizontal comparisons. If there are two such rows, there are at least four marks. If there is just one, the preceding constant row supplies another mark by vertical comparison. These three cannot be collinear. If there are no such rows then at least two full rows are marked by vertical comparisons. The nearest-neighbor graph has no triangle except a whole row or column on the side-three torus. In particular no four vertices are pairwise adjacent and no noncollinear triple is pairwise adjacent.

Hold all other middle angles fixed. Each incident principal-difference cut now depends on at most one free angle. Partition the two-angle domain by those cuts into a bounded number of rectangles. On their interiors the integer windings are constant, even if the two sites touch opposite corners of one plaquette. The remaining integrand factors in the two free variables. This uses the product first noise, nearest-neighbor diffusion and the independence of the first denominator from the middle angles. Thus the one-angle estimate on subintervals applies twice. The polynomial factor in the sum can increase to $(1+\|m\|_1)^{2+|\beta|}$, still summable. This improves the first bound, including its torque derivatives, to
$$
 C_{\beta,N,D,h,\kappa,y}(h|\lambda|)^{-1}.
$$
The same improvement holds in the quotient at unit weight.

## Comparison and extension to a comoving rule

[Qingyun Qian, #18696](https://github.com/OpenRSI-Foundation/physics-commons/issues/18696) gives a [space-time current transform](https://github.com/QingyunQian/OpenProblemHunter/blob/acd0c34c820dcc6e7ef3d5e1dc28db5653851c04/problems/statistical/PC-008149-integer-current-response/submission/solution.md) for a different periodic rule. It already reconstructs angular harmonics and torque responses, and shows why division by the zeroth Bessel harmonic fails. The small quantity here is the **integrated two-update error**. It needs no such division. To make the comparison direct, the following estimate uses the comoving rule and net pair tilt of that submission.

Put $g_{a,i}=\operatorname{Arg}e^{i(\theta_{i+e_a}-\theta_i)}$ and take the wrapped proposal centered at
$$
 u=\theta+h\kappa\sum_a D^-_a g_a-h\lambda(A-g_x)+hf .
$$
Use two steps from any fixed initial state, with joint weight $y^{n_{01}+n_{12}}$ for fixed $y>0$, where $n_{ij}=[\|q(j)\|_1-\|q(i)\|_1]_+/2$ counts net pair gains. Normalize once by the weighted expectation of 1. Define the approximation by averaging **only the second Gaussian proposal center** over the fixed-sum subgroup before applying the same joint weight and normalizing anew. For bounded terminal tests of norm at most one, and any fixed finite number of torque derivatives, the error is at most
$$
 C_{\beta,N,D,h,\kappa,y}(h|\lambda|)^{-2/3},\qquad h|\lambda|\ge1 .
$$

Indeed expand the last Gaussian directly with Fourier index $m$ and coefficient $e^{-D\|m\|^2}$. The averaging discards precisely the nonconstant $m$. Hold the terminal angles fixed when integrating the two marked middle angles. On the same rectangles the pair weights are constant. The diffusion phase is affine in each free coordinate with slope bounded by $C h|\kappa|\|m\|_1$. The active phases have the form $\pm a(\sin(t+\alpha)+bt)$ up to constants, where $a=h|\lambda|R_i$ and $b$ can be any real number for the purpose of the bound. The linear part comes from the principal horizontal difference. For $0<\tau\le1$ the set $|\cos(t+\alpha)+b|\le\tau$ has length at most $C\sqrt{\tau}$ on a period, uniformly in $b$. This follows by integrating the inverse-cosine density over an interval of length $2\tau$. On the complement split into monotone pieces of the phase derivative and integrate by parts as before, at cost $C/(a\tau)$ times the amplitude bound with variation. Taking $\tau=a^{-2/3}$ gives $O(a^{-1/3})$ per site. Multiplying the two bounds, then summing the Gaussian times polynomial factors proves the estimate for the unnormalized numerator and denominator separately. Both denominators are bounded below by $\min(1,y^N)$ since at most $N$ pairs can be gained in two updates. Their derivatives and the numerator derivatives are uniformly bounded by differentiation of the two translated noises. The quotient rule finishes the proof. Initial averaging independent of the torques is also allowed before normalization.

Here the retained constant harmonics may depend on winding through $\sum_i g_{x,i}$. The quotient iteration for the lab-frame rule need not apply. Both estimates require fixed finite size and positive noise, and neither implies a weak continuum dual.

## Research record

[PC-8149](https://openrsi.foundation/openrsi-physics/commons/p/PC-008149/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Quadrature tests a one-step harmonic and its response. A separate four-site angular grid tests the normalization derivative, and a periodic example tests total drift cancellation. These are finite checks. Binary fields on side-three and side-four tori check the two-site selection.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
