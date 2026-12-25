# First-order tests for the full damped-chain optimum, including contact switches

**PC-90021 · partial result towards part (c), both damping values.** On the feasible polytope the continuous whole-event objective is Lipschitz and Hadamard directionally differentiable. Below I give its derivative by a finite-window evolution and the resulting necessary condition on every locally optimal vector of radii. No transversality, bounded switch count, isolation of peaks or event termination hypothesis is needed. The proof includes a uniform $O(t^{-2})$ shifted-energy estimate, $O(t^{-6/5})$ wall-force tail and a reduction of the universal peak horizon from 65536 to **11000**.

The continuous bounds and existence results are from [#654](https://github.com/OpenRSI-Foundation/physics-commons/issues/654), see the [existence proof](https://github.com/abnormalphty/pc-90021/blob/351c85f81a4ab109561703f5d45c5909473ebc0b/paper/existence.tex) and [review #2033](https://github.com/OpenRSI-Foundation/physics-commons/issues/2033). I use the shifted energy of [#723](https://github.com/OpenRSI-Foundation/physics-commons/issues/723) with a different time-weighted impulse bound. These results concern the continuum in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/475). There is no new design score, value of the optimum or lower-bound record. For physical context see [granular protectors](https://arxiv.org/abs/0802.1451) and [dissipative chains](https://arxiv.org/abs/1504.04344).

## 1. A weighted impulse estimate

Number the striker and moving beads $0,\ldots,19$, wall 20. Write $d_i=u_{i-1}-u_i$, $q_i=v_{i-1}-v_i$, $x_i=(d_i)_+$, $u_{20}=v_{20}=0$. Write $A\in\{0.07036,0.2508\}$ and
$$
 F_i=\kappa_i\sqrt{x_i}(d_i+Aq_i)_+,\quad
 V=\frac25\sum_{i=1}^{20}\kappa_i x_i^{5/2},\quad
 E=\tfrac12\sum_jm_j v_j^2+V.
$$
Use the stated masses, contact coefficients and initial conditions. Each term $(\kappa_i x_i^{3/2}-F_i)q_i$ of $E'$ is nonpositive, also on clamped unloading. Hence $E\le1/2$. Continuity gives existence and the velocity bounds give continuation. See also the uniqueness estimate below.

Set $b=0.135$. The mass bounds
$$
 \sum_jm_j<7.05,\qquad \sum_j (20-j)^2 m_j<45.4^2
$$
follow by filling earlier radii first, giving the striker, six unit beads, one radius $0.26$ and twelve $b$'s. Indeed sorting in decreasing order can only increase either sum. The filled vector dominates every prefix sum of sorted radii, including in any fixed initial segment. This also holds for their cubes by integrating the inequalities on sums of $(r_j-z)_+$ against $6z\,dz$, since each such sum is the maximum of prefix sums less prefix length times $z$. Summation by parts gives the weighted claim. Also $x_i\le(5/(4\kappa_i))^{2/5}<1.88$ since $\kappa_i\ge\sqrt{b/2}$.

By prefix momentum, $\sum_i\int_0^t F_i \le 20(1+\sqrt{7.05})<74$. As $\sum_i x_iF_i\ge (5/2)V+A V'$, we get $(4/5)A\int_0^t V<12$. Now put
$$
 B_j=t v_j-u_j,\qquad Z=\tfrac12\sum_j m_jB_j^2+t^2V+\tfrac45 AtV.
$$
Using $B'_j=t\dot v_j$, summation by parts and the preceding inequality give
$$
 Z'= t^2E'+2tV+t\sum_i x_i F_i+\tfrac45 A(tV'+V)
 \le\tfrac95 t\sum_i x_iF_i+\tfrac45 AV.
$$
Instead of dropping the time factor or using a power of $Z$ inside the integral, use the **same** $B_j$ in every prefix. Exactly
$$
 \sum_i\int_0^t s F_i(s)\,ds
 =-\sum_j (20-j)m_j B_j(t)\le45.4\sqrt{2 Z(t)}.
$$
Thus $Z(t)\le12+218\sqrt{Z(t)}$, whence $\sqrt Z<219$. In particular $H=\tfrac12\sum_jm_j(v_j-u_j/t)^2+V\le(219/t)^2$.

For $t\ge T$ put $H_0=(219/T)^2$, and denote the potential energy at the wall by $aH_0$, $0\le a\le1$. With $r=r_{19}$,
$$
 F_{20}(t)\le
 (1+A/T)(4r)^{1/5}(5aH_0/2)^{3/5}
 +A(4r)^{2/5}(5aH_0/2)^{1/5}
   \sqrt{2(1-a)H_0/r^3}.
$$
Indeed at contact $v_{19}\le x_{20}/T+\sqrt{2(1-a)H_0/r^3}$. This gives the stated tail rate. The right side is convex in $\log r$, hence bounded by its endpoint maximum. Split $a$ into 100 equal bins, using upper endpoints for $a$ and lower for the subtraction. The accompanying rational check gives $F_{20}<0.0287$ from $T=11000$ and $F_{20}<0.016$ from $T=19000$ at both damping values. The first bound is below the proven whole-event force floors $0.02953,0.02873$ of #654. Alternatively #723's elementary early-time estimate suffices with 19000. We may therefore work on a common compact interval $[0,T]$.

## 2. State regularity

On this interval all overlaps and velocities are uniformly bounded. The velocities have uniformly bounded derivatives by the equations. This holds locally also on a slightly larger box of positive radii. For one contact write $d$ for its overlap and $q=d'$. The function $a_d=\mathbf1_{\{d>0\}}|q|/\sqrt{d}$ (zero elsewhere) has uniformly bounded integral. Indeed on every component of $\{d>0,\ q\ne0\}$ its integral is twice the absolute change in $\sqrt d$. Except at most two end components, one endpoint has $q=0$, since a positive monotone arc cannot have zero overlap at both ends. The change in $d$ is then bounded by a common constant times the squared component length. This is the integrability argument of #654.

Put $f(d,q)=\sqrt{d_+}(d+Aq)_+$. For two trajectories on the box,
$$
 |f(d,q)-f(\tilde d,\tilde q)|
 \le C\big((1+a_d+a_{\tilde d})|d-\tilde d|+|q-\tilde q|\big).
$$
To see this, assign the larger positive overlap to the factor multiplying the square-root difference and use $|\sqrt d-\sqrt{\tilde d_+}|\le |d-\tilde d|/\sqrt d$ when $d$ is the larger. When both are nonpositive the difference vanishes. The coefficients $m_j^{-1},\kappa_i$ are smooth in radii. Gronwall's inequality thus gives uniqueness and a **uniform Lipschitz estimate into continuous state paths**, also for nearby radii.

## 3. Directional derivative through switches

For any fixed design $r$ and radius direction $\ell$ ($\ell_0=0$), evolve the displacement and velocity variations $U,W$. Set $U_{20}=W_{20}=0$, $U(0)=W(0)=0$, $D_i=U_{i-1}-U_i$, $B_i^*=W_{i-1}-W_i$. Define
$$
 \mathcal P(z;c)=
 \begin{cases} c&z>0,\\c_+&z=0,\\0&z<0,\end{cases}
$$
and for $d>0$ put
$$
 \mathcal F(d,q;D,B^*)=
 \frac{(d+Aq)_+D}{2\sqrt d}
 +\sqrt d\,\mathcal P(d+Aq;D+AB^*).
$$
Use zero for $d\le0$. With $F_0=G_0=0$,
$$
 G_i=\partial_\ell\kappa_i\,f(d_i,q_i)
       +\kappa_i\mathcal F(d_i,q_i;D_i,B_i^*),\qquad
 U'_j=W_j,\qquad
 m_j W'_j=G_j-G_{j+1}-3r_j^2\ell_j\dot v_j .                   \tag{1}
$$
All coefficients refer to the reference trajectory. These equations hold almost everywhere. Their right side is measurable and Lipschitz in the variations with an integrable Lipschitz bound by Section 2. Picard iteration of the integral equations with this bound gives a unique absolutely continuous solution. The positive-part term may make the map of directions nonlinear.

Here are details ensuring (1) is the actual derivative, particularly at touchdown. Let $\eta\downarrow0$, $\ell_\eta\to\ell$. The state perturbations at $r+\eta\ell_\eta$ are uniformly $O(\eta)$. In the difference quotient of $f$, split as
$$
 \frac{\sqrt{\tilde d_+}-\sqrt{d_+}}{\eta}(d+Aq)_+
 +\sqrt{\tilde d_+}\frac{(\tilde d+A\tilde q)_+-(d+Aq)_+}{\eta}.
$$
The second term is uniformly bounded. On $d>0$ the first is bounded by $C(1+a_d)$ using the **reference** denominator. On $d\le0$ its absolute integral is at most
$$
 C\eta^{-1/2}\int_{\{-C\eta\le d\le0\}}|q|\,dt=o(1).
$$
Indeed on each component $I$ of $\{q\ne0\}$ the integral before rescaling is at most $\min(C\eta,C'|I|^2)$ by monotonicity and a stationary endpoint, with at most two exceptions contributing $O(\eta)$. After division by $\sqrt\eta$ each term tends to zero and is bounded by a multiple of $|I|$. This proves the claim by dominated convergence over the components.

Consequently the quotients evaluated at the fixed predicted state increment $(U,W)$ converge in $L^1$ to (1), by pointwise differentiation on $d>0$ and the strip estimate elsewhere. Replacing that increment by the unknown actual difference quotient changes the right side in $L^1$-integral estimates by at most the integral of $C(1+\sum a_{d_i})$ times the running state-quotient error, plus $o(1)$. Explicitly in the first term compare either square root to the reference: on $d>C_1\eta$ with $C_1$ sufficiently large both perturbed overlaps are at least $d/2$, giving the asserted Lipschitz estimate. On $0<d\le C_1\eta$ the two separately dominated terms have integral tending to zero, and on $d\le0$ apply the strip estimate twice. In the second term the factor $\sqrt{\tilde d_+}$ changes by $O(\sqrt\eta)$ and the other factor is uniformly Lipschitz in the state quotient. Smooth radius factors preserve these estimates. Gronwall now proves uniform convergence of the state quotient to $(U,W)$.

## 4. A whole-event optimality condition

Let $\mathcal T(r)$ be the compact set of maximizing times in $[0,11000]$. Every such time has $d_{20}>0$ and $d_{20}+Aq_{20}>0$ by the positive peak. Near this compact set the wall law is smooth, so the force difference quotient converges uniformly there to $G_{20}$. By uniform continuity of forces, perturbed maximizers approach this set. Hence
$$
 J'(r;\ell)=\frac{1}{F_{\rm ref}}\max_{t\in\mathcal T(r)}G_{20}(t).
$$
For the lower bound evaluate at each reference maximizer. For the upper bound evaluate at perturbed maximizers and take convergent subsequences. These arguments apply along feasible sequences. They give local Lipschitz continuity as well, since only times in the smooth neighborhood can be active and paths are Lipschitz in radii. Compactness and convexity give global Lipschitz continuity on the design polytope by subdivision of segments.

Every local minimizer must therefore have $\max_{\mathcal T}G_{20}\ge0$ for every direction allowed by the active linear constraints. If the times where $d_i>0$ and $d_i+Aq_i=0$ have measure zero for every contact, (1) is linear in the direction. In that case the convex hull of the active force gradients must meet the negative normal cone (outward normal convention), by separation from that closed cone. At most twenty active times suffice by Carathéodory's theorem in nineteen dimensions. The directional test above requires no such measure-zero hypothesis.

Run `python -I -B check.py` for the scalar certificates. It uses standard Python integer and fraction operations.
