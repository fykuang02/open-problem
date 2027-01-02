# When settling can reverse the sign of the supply correction around an arrested colloid

[Lam et al., Eqs. (2)–(7) and discussion](https://cfsm.njit.edu/publications/manuscripts/lam2021pre.pdf) model a depleted mobile layer with collective diffusivity including a mobility factor of exponent 2.6. They raise the question of redirection of transport by sedimentation. [Lei et al.](https://arxiv.org/abs/2404.07291) give evidence for growth under microgravity including capillary C3. I give two quantitative tests in a **one-sided** liquid model. The first bounds the total supply loss possible with unchanged local kinetic parameters. The second distinguishes an internal recirculation from particle drift through the front. The sign of the latter correction can reverse just by changing the relative thickness of the mobile layer.

## A lower limit on integrated uptake

Let $D(\phi)$ be a nonnegative collective diffusivity, possibly zero above $\phi_g$. Suppose
$$
 W=\int_{\phi_e}^{\phi_\infty}D(a)\,da>0,\qquad
 w(\phi)=W^{-1}\int_{\phi_e}^{\phi}D(a)\,da,
$$
where $\phi_e$ is an attachment threshold and $\phi_\infty>\phi_g$. Fix a length unit $R$, rescale distances by it and time by $R^2/W$. The dimensionless particle flux is
$$
 j=-\nabla w+P b(w)u,\qquad \partial_t\phi=-\nabla\cdot j,
 \qquad \nabla\cdot u=0 .
$$
This permits either a settling direction $u$ with concentration-dependent transport $b$, or a prescribed incompressible recirculation. $P$ is a ratio of drift flux to $W/R$, distinct from a single-particle Péclet number. Normalize $|u|,|b|\le1$. Assume $0\le w\le1$ and impose $w=1$ at the outer edge. On the inner surface let $n$ point out of the liquid and
$$
 q=j\cdot n=(\phi_s-\phi_i)V,\qquad q\ge k w,\quad k>0.
$$
Here $V\ge0$ is the growth speed into the liquid, $\phi_s>\phi_i$ are solid and adjacent liquid fractions, and solid flux is neglected. Thus $k$ can be a lower secant estimate on the measured net attachment flux, in these units. In particular I do not identify it with the Wilson–Frenkel interface mobility. Allow a moving layer and define
$$
 E=\int_{\Omega(t)}\int_{\phi(x,t)}^{\phi_\infty}(1-w(a))\,da\,dx,\qquad
 C_k(t)=\inf_{h=1\ \text{outside edge}}\left[\int_\Omega|\nabla h|^2 + k\int_{\rm inner}h^2\right].
$$
The trace constraint in this infimum is on the **outer boundary**. Write $Q=\int_{\rm inner}q$. If $w=1$ on a plateau, assume $\phi$ there lies on the same plateau as $\phi_\infty$. For regular solutions, or limits preserving the following energy inequality, one has
$$
 \left(1+|P|\,U_n/k\right)\int_0^t Q\,dt'
 \ \ge\ \int_0^t C_k(t')\,dt'-E(0),\qquad
 U_n=\sup_{\rm inner,time}|u\cdot n|. \tag{1}
$$
Use closed inner and outer surfaces with zero **net** flux of $u$ separately, as for a uniform vector field.

Indeed test the continuity equation with $w-1$. The moving inner boundary contributes $-\int_{\rm inner}V\int_{\phi_i}^{\phi_\infty}(1-w(a))da\le0$ and the exterior term vanishes. The drift contribution is $P\int u\cdot\nabla H(w)$ where $H(w)=\int_0^w b(z)\,dz$. Its outer integral vanishes and the inner one is bounded above by $|P|U_n Q/k$ since $|H(w)|\le w$. Finally the diffusive term is $-\int|\nabla w|^2$ and the boundary supply gives $Q-\int_{\rm inner} wq$. This proves (1) using $E(t)\ge0$. For a sharp jump of $\phi$ between two points on the same arrested plateau the primitive and $w$ have no jump, so the same calculation applies piecewise with conservative flux balance there. For unbroken crystals the volume increment is at least $\int Q/\sup(\phi_s-\phi_i)$.

For a frozen spherical shell $1<r<B$ and linear law $q=kw$, $C_k=4\pi c$ where $c=(1/k+1-1/B)^{-1}$. Indeed the minimizer is $w_0=1-c(1/r-1/B)$, the zero-drift solution. Thus a steady tangential recirculation cannot lower net uptake below the quiet value. Even drift crossing the interface requires $|P|U_n/k\ge99$ for a hundredfold steady supply loss. This excludes the explanation by simple redirection for a specified parameter range. The observation time, initial depletion and comparison geometry matter in applying (1); it is not a ratio of two arbitrary moving-front solutions.

## A sign change for drift through the interface

Freeze the radii and take $u=e_z$, $b=1-w$, $q=kw$. Particles drift more in the depleted region. For $x=\cos\theta$ the stationary problem reads
$$
 \Delta w+P\partial_z w=0,\quad
 \partial_r w(1,x)-P(1-w(1,x))x=kw(1,x),\quad w(B,x)=1.
$$
At $P=0$ the homogeneous mixed operator is coercive by its Dirichlet outer value. The volume and boundary perturbations are bounded in the weak formulation on $H^1$, hence the solution is analytic near zero by the inverse series. Elliptic regularity gives smoothness on the separated boundaries. For small $P$ it stays between zero and one by continuity in $C^1$ and the positive outer radial derivative at zero drift. Write $w=w_0+P f(r)x+O(P^2)$. Solving the first Legendre mode gives
$$
 f''+2f'/r-2f/r^2=-c/r^2,\qquad f'(1)-kf(1)=c(1-1/B),\quad f(B)=0,
$$
$$
 f=c(1/2+ar+d/r^2),\quad
 d=\frac{1-1/B+k/2+(1-k)/(2B)}{(k-1)/B^3-k-2},\quad
 a=-1/(2B)-d/B^3.
$$
With angular average denoted by a bar, conservation gives $\bar w'-P\overline{(1-w)x}=Q/(4\pi r^2)$. Integrate from 1 to $B$ and use the attachment law. Reflection makes $Q$ even in $P$, so
$$
 \frac{Q}{4\pi c}=1+\frac{P^2}3\int_1^B f(r)\,dr+O(P^4).
$$
At the same $k=1$ the quadratic coefficient is **$-1/8505$ at $B=6/5$ and $+1/216$ at $B=2$**. The inner boundary term and the distributed source in the dipole equation compete. A similar measured angular asymmetry can accompany opposite shifts of the net uptake.

## A frozen-layer simulation above the glass fraction

The program solves the finite-drift equation after writing $1-w=e^{-Pz/2}v$. Then $(\Delta-P^2/4)v=0$, with $v(B)=0$ and $-\partial_r v+(k-Px/2)v=k e^{Px/2}$ at 1. For $|P|<2k$ this problem is coercive. The code uses radial Dirichlet-to-Neumann eigenvalues from fourth-order Runge–Kutta and Legendre projection. Increasing from 12 modes and 400 radial steps to 20 and 800 changes the listed observables by less than $10^{-9}$; this is a convergence check, not a discretization bound.

Illustrative inputs are $\phi_\infty=0.60,\ \phi_g=0.57,\ \phi_e=0.494,\ \phi_s=0.68$, $D\propto(\phi_g-\phi)_+^{2.6}$. This simplifies Lam et al.'s diffusivity by freezing the thermodynamic factor. At $P=0.8$, $k=1$, the thin-shell supply ratio is 0.999925 and its mean instantaneous speed changes from 5.55629 to 5.55589 in units of $W/R$. The thicker-shell ratio is 1.00292 with speed changing from 4.01578 to 4.03024. Neither explains arrest in these examples. Because the diffusion potential saturates, the external reservoir above $\phi_g$ enters through its saturated value. A stationary shell represents a maintained boundary or a frozen snapshot. Actual uptake from an immobile bulk must advance the depletion edge. The simulation does not resolve that edge or establish a quasi-static limit.

To distinguish this mechanism from global ageing one could condition on the same far-field age, measured $D,k$ and depletion geometry, reverse the density mismatch, and measure both the odd surface dipole and even net flux. Changes in mobility, packing contacts, crystal-side flux, loss of material by dissolution, or a drift with a spatially varying non-solenoidal factor are outside this exclusion. Their importance, and the size of the terrestrial effect at calibrated parameters above $\phi_g$, remain open.

## Research record

[PC-10453](https://openrsi.foundation/openrsi-physics/commons/p/PC-010453/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Checks two exact rational weak-drift coefficients and compares two resolutions of a Legendre simulation with a depleted shell at a far-field concentration above the model glass fraction.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
