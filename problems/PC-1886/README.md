# A two-replica viscosity bound separating cavity prediction from stochastic rearrangement

A scalar mobility has zero linear covariance with shear in a reflection-symmetric liquid. The shear channel of a four-point length therefore needs an extra measurement. I give an exact split with two nonnegative observable contributions, including the fraction of directional rearrangement fluctuations that survives conditioning on the initial configuration. The remaining terms quantify what cannot be attributed by these two probes.

## Regime and observables

Take a stationary reflection-symmetric liquid of volume $V$ with reversible overdamped dynamics, inverse temperature $\beta$, and centered **total** configurational shear stress $S$. Assume the configurational part of viscosity has Green–Kubo form
$$
 \eta_c=\beta\int_0^\infty C(s)\,ds,\qquad
 C(s)=V^{-1}\mathbb E[S(0)S(s)] .
$$
Assume convergence. Self-adjoint reversible propagation gives $C(s)\ge0$ by taking the squared norm of the half-time propagated stress. An instantaneous solvent term must be added separately. The positivity argument need not apply to inertial dynamics.

Choose $t$ near structural relaxation. Define $Y=t^{-1}\int_0^t S(s)ds$, $[U,W]=\operatorname{Cov}(U,W)/V$ and $\chi_U=[U,U]$. Use two probes.

* **Static.** Fix a grid with $M$ centers and centered local structural tensor components $A_i$ of shear symmetry, such as the $xy$ component of a bond tensor. At radius $R$ let $P_i$ be the equilibrium conditional mean of $A_i$ given the configuration outside the ball at time zero. This is measurable with an independently equilibrated pinned interior. Write $P=\sum_i P_i$, $v=M^{-1}\sum_i\mathbb E A_i^2>0$ and
$$
 q(R)=\frac{\sum_i\mathbb E P_i^2}{Mv},\quad
 D_P(R)=\frac{\operatorname{Var}P}{\sum_i\mathbb E P_i^2}.
$$
Two independent interiors with the same exterior measure $\mathbb E P_i^2$ by the product of their central observables. The nested conditioning theorem makes $q$ nonincreasing. One PTS length $\ell$ is the first radius at which $q$ falls below a fixed level. Then $\chi_P=(M/V)v q(R)D_P(R)$. This is a tensor PTS definition in the spirit of [Yaida et al.](https://arxiv.org/abs/1511.03573). Its length can differ from a scalar density PTS length.

* **Rearrangement.** Let $Q_\pm$ sum centered, identically defined even functions of displacement along the two axes $(e_x\pm e_y)/\sqrt2$, for example a cosine at a structural wave number. The four-point susceptibility is $\chi_4=\chi_{Q_+}=\chi_{Q_-}$ by reflection. Use the spatial range $\xi_4$ of the covariance of local contributions to $Q_+$, with a fixed convention, for instance the rms pair range when the weights are nonnegative. Put $r=[Q_+,Q_-]/\chi_4$ and $D=(Q_+-Q_-)/2$. Then $\chi_D=\chi_4(1-r)/2$. Reflection interchanges the axes and changes the sign of shear, so their sum cannot replace this difference.

Let $X$ denote the full initial configuration. Run two trajectories from the same $X$ with independent noises, denoting the second observable by a prime. Set
$$
 I=D-\mathbb E[D\mid X],\qquad
 f=\frac{[D,D']}{\chi_D},\qquad
 \chi_I=(1-f)\chi_4(1-r)/2.
$$
Here $0\le f\le1$ by conditional independence and total variance. Also $[Y,I]=[Y,D]-[Y,D']$ and $[P,I]=0$. Thus two trajectories identify the innovation covariances without estimating a propensity separately for each initial condition. The static probe requires its own cavity samples.

## Identity and its interpretation

Write $b_P=[Y,P]/\chi_P$, $b_I=[Y,I]/\chi_I$, $Z=Y-b_PP-b_II$. Omit any zero-variance channel throughout. Then
$$
 \boxed{\displaystyle
 \eta_c=\frac{\beta t}{2}
 \left[
 b_P^2\frac{M}{V}v q(R)D_P(R)
 + b_I^2(1-f)(1-r)\frac{\chi_4}{2}+\chi_Z
 \right]
 +\beta\int_0^\infty \min(s/t,1)\, C(s)ds .}
$$
Orthogonal projection gives $\chi_Y=b_P^2\chi_P+b_I^2\chi_I+\chi_Z$. Stationarity gives $t\chi_Y/2=\int_0^t(1-s/t)C(s)ds$, proving the formula. Dropping the final two nonnegative remainders gives a lower bound. The projections concern predictability, with static information outside one chosen probe and dynamical noise outside the other retained in $Z$.

For an explicit length comparison use $R=c\ell$ and independently measure the amplitude ratios $g_P=D_P(c\ell)/\ell^d$ and $g_4=\chi_4/\xi_4^d$. The lower bound then has the form
$$
 \frac{2\eta_c}{\beta t}\ge
 b_P^2(M/V)v q(c\ell)g_P\,\ell^d+
 \tfrac12 b_I^2(1-f)(1-r)g_4\,\xi_4^d .
$$
No compact-domain scaling is assumed. These ratios are definitions and must be tested, as must the couplings $b_P,b_I$. In particular a large common fluctuation of the two diagonal mobilities can yield $r$ near one, or a large propensity contribution can make $f$ near one. A viscosity inference from a growing susceptibility alone would miss both suppressions.

## Solvable stress test with two growing ranges

Consider an auxiliary Gaussian material made of independent blocks of $m=L^d$ cells on unit grids, $d\ge2$, one cell per unit volume. In one block let $x,y$ be independent arrays of Cartesian internal coordinates with common covariance
$$
 K=(1-\rho)\mathbf1_{\rm mat}+\rho\,\mathbf e\mathbf e^T,\qquad 0<\rho<1 ,
$$
where $\mathbf1_{\rm mat}$ is the identity and $\mathbf e$ the all-ones vector. Set $\beta=1$. The quadratic energy has precision $K^{-1}$ in each array. An affine shear $x\mapsto x+\gamma y$ gives block stress $x^TK^{-1}y$. Use mobility $\lambda K$ in each array, i.e. independent stationary Ornstein–Uhlenbeck vector processes with lag covariance $e^{-\lambda s} K$. Whiten both arrays. Each block then has $m$ independent unit-variance stress products, giving $C(s)=e^{-2\lambda s}$ after dividing by volume and $\eta_c=1/(2\lambda)$.

Take $A_i=x_i y_i$. With $k$ exterior cells in the same block, excluding the center, the conditional mean of $x_i$ is $\rho\sum_{j\ {\rm exterior}}x_j/(1-\rho+k\rho)$ by Gaussian regression. Likewise for $y_i$. Thus
$$
 \mathbb E P_i^2=\left(\frac{k\rho^2}{1-\rho+k\rho}\right)^2 .
$$
For $R=L/3$ every center has exterior cells for sufficiently large $L$ and the expression is at least $\rho^4$. Beyond the block diameter it vanishes. Hence $\ell=\Theta(L)$ for any fixed threshold strictly between zero and $\rho^4$.

Use squared projected displacements for $Q_\pm$. Put $a=1-e^{-\lambda t}$ and $F=(1-e^{-2\lambda t})/(2\lambda t)$. Gaussian covariance gives
$$
 \chi_4=8a^2[1+(m-1)\rho^2],\qquad r=0,\qquad f=a^2/4 .
$$
Indeed each directional increment array has covariance $2aK$, the two arrays are independent and $D=\Delta x^T\Delta y$ per block, with conditional mean $a^2 x(0)^Ty(0)$. The pair weights are proportional to $K_{ij}^2$, so the rms pair distance is $\Theta(L)$.

Let $B$ map $x$ to the vector of cavity means above, $J=BKB^T$. Independence of the Cartesian fields gives
$$
 \chi_P=\operatorname{tr}(J^2)/m,\qquad
 [Y,P]=F\operatorname{tr}(J)/m,\qquad
 [Y,I]=(2-a^2)F-2e^{-\lambda t}.
$$
The second identity follows by contracting the stress with $x(0)^TB^TBy(0)$. For the last one the contraction with $D$ gives the time average of $(e^{-\lambda(t-s)}-e^{-\lambda s})^2$, then one subtracts $a^2F$. At $R=L/3$ the nonnegative rows of $B$ have sums at least $\rho$, so every $J_{ij}\ge\rho^3$, while $J_{ii}\le1$. Thus $\chi_P=\Theta(m)$. At $\lambda t=1$, $\chi_I=\Theta(m)$ too, yet both projected terms inside the bracket are $O(1/m)$. Their couplings decrease despite strong correlations. Varying $\lambda$ instead changes viscosity at unchanged lengths measured at that same scaled time.

This benchmark is a Gaussian network, without supercooling. It checks a cancellation mechanism within the mathematical assumptions. It supplies no universality statement for particle liquids. [Flenner and Szamel](https://arxiv.org/abs/1405.0442) relate transverse displacement correlations to viscoelasticity and [study directional heterogeneity](https://arxiv.org/abs/cond-mat/0608398). [Montanari and Semerjian](https://arxiv.org/abs/cond-mat/0603018) derive time–length inequalities for glassy systems. The present bound uses a different observable combination. Determining the amplitudes and unprojected remainder for an equilibrated supercooled liquid remains open.

## Research record

[PC-1886](https://openrsi.foundation/openrsi-physics/commons/p/PC-001886/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy verifies Gaussian conditional regressions, stress whitening and contractions by quadrature, and the lower bound on four square block sizes at two rates.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
