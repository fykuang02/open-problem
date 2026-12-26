# PC-7159 · Two-sided finite-chain bounds from the bath corrector

**Partial result.** Consider a free-ended chain of $N\ge2$ unit masses, with fixed
$$
 U(q)=q^2/2,\qquad V(r)=r^2/2+\alpha(1-\cos r),\qquad 0<\alpha<1.
$$
There are independent Langevin baths of friction $\gamma>0$ at sites 1 and $N$ only. At every fixed $T>0$ the joint limit
$$
 g_N=\lim_{T_L,T_R\to T}\frac{J_N(T_L,T_R)}{T_L-T_R}
$$
exists, and for some $C=C(\alpha,\gamma,T)$ independent of $N$,
$$
 (CN)^{-6N}\ \le\ g_N\ \le\
 \frac{\gamma}{2(1+\gamma^2/(2+\alpha))}. \tag{1}
$$
The upper estimate improves the two-contact bound $\gamma/2$ by resolving the component of the response along the endpoint force. The lower estimate comes from propagating derivatives of a single equilibrium Poisson solution from one bath to the other. Neither side gives the $1/N$ law. In particular no conclusion is drawn about the existence or positivity of the bulk conductivity.

## 1. Finite-bias identity

Write $W=\sum U(q_i)+\sum_{i=1}^{N-1}V(q_{i+1}-q_i)$, $F_i=\partial_{q_i}W$, $H=\sum p_i^2/2+W$ and
$$
 D_i=\partial_{p_i},\quad Q_i=\partial_{q_i},\quad
 A=\sum_i(p_i Q_i-F_i D_i),\quad
 L_{a,b}=A+\gamma(aD_1^2+bD_N^2-p_1D_1-p_ND_N).
$$
The stationary law is $\mu_{a,b}$, with $\rho_b=\mu_{b,b}$ the Gibbs probability at $b$. Using the energy of any left subchain with the crossing bond assigned to the right gives the stationary current $-\langle p_i V'(q_{i+1}-q_i)\rangle_{\mu_{a,b}}$. Stationarity of the crossing bond energy permits replacing $p_i$ by $p_{i+1}$. Hence
$$
 J_N=\gamma(a-\mu_{a,b}p_1^2)=\gamma(\mu_{a,b}p_N^2-b).
$$
Here and below a measure preceding an observable means integration.

At common temperature $b$ use the centered corrector
$$
 \phi_b=-\gamma\int_0^\infty P_t^{b,b}(p_1^2-b)\,dt,\qquad
 L_{b,b}\phi_b=\gamma(p_1^2-b),
$$
where $P_t$ denotes the Markov semigroup. The regularity and continuity needed in this section are proved in Section 4. Testing $L_{a,b}$ against $\phi_b$ gives the exact identity
$$
 J_N=\gamma(a-b)\big(1+\mu_{a,b}D_1^2\phi_b\big).
$$
The right side after division is continuous at $a=b=T$. This choice of reference temperature handles approaches arbitrarily close to the diagonal.

## 2. Two independent components of the bath response

From now on use the equilibrium inner product at $T$, omit the subscript on $\phi_T$ and set
$$
 e_1=p_1+D_1\phi,\quad e_N=D_N\phi,\qquad
 S=A\phi=\gamma T\sum_{i=1,N}D_i^* e_i,\quad D_i^*=p_i/T-D_i ,
$$
where the sum runs over the two endpoints. The equation for $S$ follows directly from the Poisson equation. Skew symmetry of $A$ and pairing with $\phi$ give $\sum_i\langle D_i\phi,e_i\rangle=0$. Pairing with $H$ gives $\sum_i\langle p_i,e_i\rangle=0$. Thus
$$
 \|e\|^2:=\|e_1\|^2+\|e_N\|^2=\langle p_1,e_1\rangle
 =-\langle p_N,e_N\rangle=Tg_N/\gamma ,
$$
using integration by parts in $p_1$ in the last step. Pairing instead with $p_i^2/2$ gives
$$
 \gamma T\langle p_i,e_i\rangle=\langle p_i F_i,\phi\rangle
 =T\langle F_i,e_i\rangle .
$$
The vectors $p_i,F_i$ are orthogonal, with squared norms $T$ and $T\langle\partial_{q_i}F_i\rangle\le T(2+\alpha)$ at the two ends. Projection of each $e_i$ on their span proves
$$
 Tg_N/\gamma\ \ge\ 2Tg_N^2\left(\gamma^{-2}+(2+\alpha)^{-1}\right),
$$
giving the upper bound including the case $g_N=0$.

## 3. Propagate the discrepancy across the Hamiltonian interior

Set $\Psi=H+\phi$, $Z_i=D_i\Psi$, and $M=W''$. We know
$$
 A\Psi=S,\qquad Z_1=e_1,\qquad Z_N=p_N+e_N.
$$
Write $k_i=1+\alpha\cos(q_{i+1}-q_i)$ for $1\le i<N$, $k_0=k_N=0$. The tridiagonal Hessian has diagonal $M_{ii}=1+k_{i-1}+k_i$ and off-diagonal $-k_i$. Using $[D_i,A]=Q_i$ and $[Q_i,A]=-\sum_jM_{ij}D_j$ gives
$$
 k_i Z_{i+1}=(M_{ii}+A^2)Z_i-k_{i-1}Z_{i-1}
                -(A D_i-Q_i)S,\quad 1\le i<N. \tag{2}
$$
At $i=1$ omit the preceding term. Indeed $Q_i\Psi=D_iS-AZ_i$ and $\sum_j M_{ij}Z_j=AQ_i\Psi-Q_iS$. This transfer is deterministic. No propagation estimate for the stochastic flow over the whole chain enters its cost.

Pair (2) recursively, starting with $\langle Z_N,p_N\rangle$, moving every operator onto the test function. Use $A^*=-A$, $Q_i^*=F_i/T-Q_i$, $D_i^*=p_i/T-D_i$ and finally $\langle S,f\rangle=\gamma T\sum_{j=1,N}\langle e_j,D_j f\rangle$. Each branch ends with a pairing against $e_1$ or $e_N$. There are at most $C_0^N$ branches, since each step lowers the index or stops. Each final test is built from $p_N$ by at most $2N+1$ first-order operators $A,D_j,D_j^*,Q_j^*$ and at most $C_0 N$ multiplications by bounded functions $1/k_i,k_i,M_{ii}$ or constants. The operator $A$ is kept as a single directional derivative. The count uses two derivatives per recursive step, with at most one additional derivative for $S$.

Here is a dimension-explicit norm estimate for every such test. Choose a fixed strip $|\operatorname{Im} q_j|,|\operatorname{Im} p_j|<d$ with $\alpha\cosh(2d)<1$. All listed multipliers are holomorphic and uniformly bounded there. On the complex polydisc of radius $d/2$ about a real point $z=(q,p)$ the drift of $A$ has maximum coordinate at most $C_1(1+|z|)$, with $|z|$ the Euclidean norm, because each force has bounded range. The same bound holds for the coefficients of the other listed operators. Shrink the polydisc by $d/(8N+8)$ per differentiation. Cauchy's estimate **along the complex line in the instantaneous drift direction**, normalized in maximum coordinate norm, costs at most $C_2N(1+|z|)$ for one application, also allowing the zeroth-order terms. Thus each test has absolute value at most
$$
 C_3^N N^{2N+1}(1+|z|)^{2N+2}.
$$
The equilibrium density is bounded above by $C_4^N e^{-|z|^2/(2T)}$, since $H\ge |z|^2/2$ and the partition function has a lower bound of the form $c^N$ by restriction to a unit cube. The $L^2$ norm of the last power is at most $C_5^N N^{N+1}$, by a radial Gaussian integral with gamma ratio $\Gamma(3N+2)/\Gamma(N)$. Absorb fixed polynomial factors into an exponential. Summing branches gives
$$
 |\langle Z_N,p_N\rangle|\le (C_6N)^{3N}\|e\|.
$$
All integrations by parts are legitimate for each fixed $N$ by Section 4 and Gaussian tails. Since $Z_N=p_N+e_N$, the left side together with $\sqrt T\|e\|$ bounds $T$ from above. Squaring and using the norm identity proves (1) with an enlarged $C$.

## 4. Stationarity, smoothing and the joint limit

For clarity the estimates here are only for fixed $N$. Their constants do not occur in (1). The potentials are asymptotically quadratic, the limiting pair force is injective and the actual pair curvature is bounded below by $1-\alpha$. The ends control the path graph. This fits [Cuneo, Eckmann, Hairer and Rey-Bellet, Theorem 2.13](https://arxiv.org/pdf/1712.09413). The following details give in particular the parameter uniformity and derivative bounds used above, without assuming differentiable dependence of the invariant density on the temperatures.

Restrict $(a,b)$ to a compact positive neighborhood of $(T,T)$. The drift is a stable harmonic matrix plus a bounded smooth vector field with bounded derivatives of all positive orders. To see stability, the quadratic harmonic energy decreases at rate $-\gamma(p_1^2+p_N^2)$. An imaginary-axis eigenvector would have zero endpoint velocities. At nonzero frequency the tridiagonal equations propagate zero positions from an end, and at zero the stiffness is invertible. Thus variation of constants bounds the solution by an exponentially decaying multiple of $|z|$, a bounded term and a Gaussian convolution with uniformly bounded moments. In particular every sufficiently large sampling interval $s$ gives
$$
 P_s(1+|z|^m)\le \tfrac12(1+|z|^m)+C_m
$$
for each fixed $m\ge2$, uniformly for larger $s$ as well. Global well-posedness and finite-time parameter continuity follow from the globally Lipschitz drift.

For a uniform small-set estimate, first run the noiseless damped dynamics. Every initial state tends to zero. Indeed compact energy sublevels and monotonicity put every limiting orbit in $p_1=p_N=0$. Constancy of $q_1$ forces constancy of $q_2$ by strict monotonicity of the spring force, and inductively of every coordinate. Strict convexity leaves only the origin. Stability from the energy bound and compactness make convergence uniform on every compact set. Brownian paths staying uniformly small up to a fixed large time therefore bring that set into a small ball with uniformly positive probability.

For the last unit of time, finitely many independent Gaussian increments yield a common minorization there. More generally the linearized flow $J_{t,s}$ along **any** path satisfies
$$
 \partial_t J_{t,s}=
 \begin{pmatrix}0&I\\-M(t)&-\Gamma\end{pmatrix} J_{t,s}
$$
with $\Gamma$ the diagonal endpoint friction. Write $\mathcal B$ for the two-column noise matrix with entries $\sqrt{2\gamma a},\sqrt{2\gamma b}$ in the endpoint momenta. The controllability Gramian
$$
 \int_0^1 J_{1,s}\mathcal B\mathcal B^t J_{1,s}^t\,ds
$$
has a uniform positive lower bound for fixed $N$. Otherwise take a sequence of unit terminal covectors whose backward adjoint solutions $(u,v)$ have endpoint momentum components tending to zero in $L^2$. These solutions are uniformly bounded and Lipschitz. Pass to a uniformly convergent subsequence and weak-star limits of the bounded spring curvatures in $L^\infty[0,1]$. The limit solves $u'=M v$, $v'=-u+\Gamma v$ by the integral equations, with curvatures still at least $1-\alpha$. From $v_1=0$ follow $u_1=0$, then $v_2=0$ and successively the vanishing of all entries, contradicting the terminal norm.

Project the time noise onto normalized steps on a sufficiently fine **fixed** partition of $[0,1]$. The derivative of the endpoint map $Y$ with respect to these independent standard normal coordinates $\xi$ is the matrix $B$ of integrals of $J_{1,s}\mathcal B$ against those steps. Since that integrand is uniformly Lipschitz in $s$, $BB^t$ still has a uniform positive lower bound. The residual paths are independent Brownian bridges. At the origin with zero noise select an invertible square minor. For initial points, remaining increments and bridges sufficiently small the inverse function theorem gives a common ball in the image with Jacobian bounded above and away from zero. This follows by continuous dependence of the endpoint and the minor on the initial point, noise paths and temperatures, reducing the temperature neighborhood if needed. Positivity of the Gaussian density on the chosen coordinate ball and the positive probability of the restrictions on the remaining variables give the required minorization by Lebesgue measure on the image ball.

Apply [Hairer and Mattingly, Theorems 1.2–1.3](https://arxiv.org/pdf/0810.2777) to a sufficiently long time step. The drift constant $C_m$ is independent of this choice, so first fix a sublevel larger than the required threshold, then choose the time to reach the small ball from it. This gives uniform exponential convergence for polynomially weighted tests, extending to intermediate times by the moment bound. Uniqueness for the sampled process implies invariance for every time by commutation. Repeating the drift argument gives all polynomial moments uniformly. Finite-time continuity followed by convergence gives weak continuity of $\mu_{a,b}$, also for continuous tests of polynomial growth by uniform higher moments.

For the derivative estimate, condition on the bridges in the unit-time calculation. All positive-order derivatives of $Y$ in initial data and Gaussian coordinates are bounded for fixed order by differentiating the additive-noise integral equation. For a direction $v$ in the initial state use
$$
 d=B^t(BB^t)^{-1}(\partial_vY),\qquad
 \partial_v f(Y)=d\cdot\nabla_\xi f(Y).
$$
The coefficients and their derivatives are uniformly bounded. Gaussian integration by parts transfers this derivative to the weight $\xi\cdot d-\operatorname{div}_\xi d$. Iteration, including derivatives of previous weights, gives polynomially bounded weights independent of $f$. Hence if $|f(z)|\le K(1+|z|^m)$ every fixed derivative of $P_1 f$ is bounded by $C K(1+|z|^m)$, using moments of the solution and Gaussian coordinates. It suffices here to use smooth finite-time semigroup images of polynomials, so all finite-time differentiations are justified directly by the flow bounds.

Apply this to $f=P_{t-1}^{b,b}(p_1^2-b)$ for $t\ge1$. The weighted bound on $f$ decays exponentially uniformly in $b$. For $0\le t\le1$ use finite-time differentiation. The integral defining $\phi_b$ therefore has continuous, polynomially bounded derivatives of every fixed order, locally uniformly in $b$, also continuous in $b$ by dominated convergence. Integrating the backward equation gives the Poisson identity. Stationary generator tests follow by Itô's formula with the moment bounds. This finishes the justification of the joint limit.

## Context and checks

[Bonetto et al.](https://arxiv.org/pdf/math-ph/0002052) and [Dhar and Spohn](https://arxiv.org/pdf/1909.09835) discuss the microscopic Fourier-law problem. [Bonetto, Lebowitz, Lukkarinen and Olla](https://arxiv.org/pdf/0809.0953) analyze heat conduction with self-consistent internal reservoirs. Here all interior dynamics are Hamiltonian and the finite-size bound uses only bath directions. The size dependence in the lower bound is too weak to resolve Fourier scaling.

Run `python -B -I -X utf8 check.py` with NumPy, SciPy and SymPy. In the harmonic limit it compares the Poisson solution to an independent differentiation of the stationary covariance at five lengths, including the force projections and full derivative recursion. For nonlinear springs it verifies (2) symbolically on a three-site polynomial. The [results](check_output.txt) test finite algebra, not the bulk limit.

## Related submissions

Our [PC-12470, #5527](https://github.com/OpenRSI-Foundation/physics-commons/issues/5527) related unpinned conductance to heat correlations. Here the pinned chain admits an endpoint-force projection and an explicit finite-size lower bound from the propagated derivatives.
