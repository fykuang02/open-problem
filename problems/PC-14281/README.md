# PC-14281 · A nondecaying spatial moment and a two-preparation test for harmonically trapped hard rods

**Partial result.** For a fixed-number Bragg-split preparation I obtain an exact undamped moment of the connected density covariance at every time. Its weight vanishes on the diagonal. Under a stated nonconcentration condition, this forces persistence at separated macroscopic positions. I also give a second test requiring no such condition: two preparations with the same relative trajectories cannot both lose all their separated density covariances, even along arbitrarily late quarter-period subsequences. The associated response formula applies to the kinetic-energy density too.

The subject is [PC-14281](https://openrsi.foundation/openrsi-physics/commons/p/PC-014281/). [Urilyon et al., Fig. 4 and Eq. (44)](https://arxiv.org/pdf/2505.21000) motivate the preparation and measurements. Their figure uses an average particle count. Here the number is fixed and the beam labels are sampled independently. These choices matter at the order being measured. The center oscillator itself is known, see for instance [Singh, Dhar and Moudgalya](https://arxiv.org/abs/2607.18872). I use its fluctuations to constrain **separated** covariances. I do not infer an additional integral of motion, or claim to explain the entire observed signal.

## 1. A centered trap with a spatially homogeneous launch

Let the mass be 1, rod length $a>0$, $N/\ell\to\rho$ with $0<a\rho<1$, and trap frequency $\omega_0/\ell$. Write $X_i=x_i/\ell$, $v_i=\dot x_i$, $\theta=\omega_0 t/\ell$. Initially sample the ordered centers uniformly in $[-1/2,1/2]$ with gaps at least $a/\ell$. Take velocities independent of positions,

$$
v_i(0)=s_i u+\eta_i,\quad
\mathbb P(s_i=\pm1)=1/2,\quad
\eta_i\sim{\cal N}(0,T),
$$

with $u,T>0$ and all variables independent. Use the empirical probability measure $\mu=N^{-1}\sum_i\delta_{X_i}$ and $\kappa=N^{-1}\sum_i(v_i^2/2)\delta_{X_i}$. For either $m=\mu$ or $m=\kappa$ write

$$
K_m(f,g)=N\operatorname{Cov}(m(f),m(g)).
$$

The corresponding signed measure is $N(\mathbb E[m\otimes m]-\mathbb E m\otimes\mathbb E m)$. Multiplication of each field by $N/\ell$ changes to particle density per unit physical length. Thus an order-one $K$ corresponds to an order-$1/\ell$ covariance tested on the macroscopic scale. All separated tests below have disjoint supports. The squared-distance weight in Section 2 also kills any contact measure supported on the diagonal.

## 2. Exact obstruction for the initial ensemble

Equal-mass velocity exchanges preserve the center velocity. The center $\bar X=\mu(X)$ evolves as
$\bar X(t)=\bar X(0)\cos\theta+\bar v(0)\sin\theta/\omega_0$.
Subtracting $(i-1)a/\ell$ from each initial ordered $X_i$ makes them the order statistics of independent uniforms on an interval of length $b_N=1-(N-1)a/\ell$, by a unit-Jacobian translation of the ordered simplex. Their sum is unchanged by sorting. Hence

$$
D_N(t):=N\operatorname{Var}\bar X(t)
=\frac{b_N^2}{12}\cos^2\theta
+\frac{u^2+T}{\omega_0^2}\sin^2\theta .
$$

The signed covariance has zero marginals because $\mu(1)=1$ identically. Expanding the square gives the exact sum rule

$$
\int (x-y)^2\,K_\mu(dx,dy)=-2D_N(t).
$$

It stays bounded away from zero in magnitude uniformly in time. At $\rho=1/2$, $a=u=1$, $T=1/10$, $\omega_0^2=50$ the two limiting values of $D_N$ at integer and quarter periods are $1/48$ and $11/500$, differing by $7/6000$. This predicts a phase-resolved difference however many periods have elapsed. At a sequence of desired late times much larger than $\ell^2$, rounding to those phases changes the time by at most one period, of order $\ell$.

For precision, along a chosen sequence of times assume the following condition on the off-diagonal total variation:

$$
\lim_{\epsilon\downarrow0,\ R\uparrow\infty}\limsup_{N\to\infty}
\int_{\{|x-y|<\epsilon\}\,\cup\,\{\max(|x|,|y|)>R\}}
(x-y)^2\,|K_\mu|(dx,dy)=0.
$$

This is a condition on near-contact concentration and far tails only. It holds, for example, under uniform integrable domination of the squared-distance weighted absolute off-diagonal densities. Let $d=\min\{(1-a\rho)^2/12,(u^2+T)/\omega_0^2\}>0$. Choose a smooth cutoff between zero and one, equal to one away from these two discarded regions, supported on $\max(|x|,|y|)\le 2R$ and $|x-y|\ge\epsilon/2$. The squared-distance integral with this cutoff then has magnitude at least $d$ for all large $N$. Thus decay to zero against every smooth off-diagonal test is impossible under this condition. Without it the sum rule leaves open concentration in a narrowing layer or escape to the tails. Fixed particle number alone can create long-range backgrounds. The oscillating moment distinguishes the two trap phases even in their presence.

## 3. A disjoint-window result without a covariance regularity hypothesis

Compare two preparations. In both, retain the beam labels and replace the Gaussian noise by
$$
\eta_i-\bar\eta+\frac{\sigma Z}{\sqrt N},\qquad Z\sim {\cal N}(0,1)
$$
with an independent common $Z$. Use $\sigma=0$ and $\sigma=\sqrt T$. The latter has exactly the original iid joint law by Gaussian orthogonal projection. The former removes only the Gaussian center velocity. They have identical relative initial data and the same limiting one-particle launch profile.

The harmonic force is linear and collisions depend only on relative motion, so the added kick translates **every** position by $\sigma Z\sin\theta/(\omega_0\sqrt N)$ in scaled coordinates and every velocity by $\sigma Z\cos\theta/\sqrt N$ at time $t$. This exact relation holds for all ordinary binary-collision histories, with the same collision times. It also holds if a simultaneous collision is resolved using a common translation-invariant rule. At quarter periods $\theta=\pi/2+2\pi k$ even kinetic weights are unchanged.

Let $m$ denote either field under the zero-kick preparation, and set $d_\sigma=\sigma/\omega_0$. For fixed compactly supported smooth $f,g$ at such times the difference between scaled covariances obeys

$$
\begin{aligned}
K_m^\sigma(f,g)-K_m^0(f,g)
=d_\sigma^2\big[&
\mathbb E(m(f')m(g'))
+\tfrac12\operatorname{Cov}(m(f''),m(g))\\
&+\tfrac12\operatorname{Cov}(m(f),m(g''))\big]+O(N^{-1}).
\end{aligned}
$$

Indeed, replace $f(x),g(x)$ by $f(x+h),g(x+h)$ in the zero-kick sample, with $h=d_\sigma Z/\sqrt N$. Expand the joint product and the two means through degree three, use independence, $\mathbb E h^2=d_\sigma^2/N$ and zero odd moments. The fourth-order remainder after multiplying by $N$ is uniformly $O(N^{-1})$ by bounded derivatives and the uniform bound on $\mathbb E[m(1)^2]$. For $\kappa$ this follows from energy conservation and the bounded initial second moment of energy per particle. This calculation does not assume decorrelation of relative coordinates.

Here is an explicit implication for **density**. Choose $0<\delta<a\rho/32$. Let $B$ bound $\mathbb E\mu(X^2)$ uniformly under the zero-kick law, for example $B=1/4+(u^2+T)/\omega_0^2$ by the trap energy. Choose $R>4\delta$ with $B/R^2<1/32$. Take smooth $f$ supported in $[-4R,-\delta]$ such that $f'=1$ on $[-R,-2\delta]$, $f'\ge0$ on $[-R,-\delta]$, and $|f'|\le 1$ everywhere. It exists by smoothing the ends of the positive derivative plateau and balancing its area by a negative bump in $[-4R,-R]$. Set $g(x)=-f(-x)$. These are two fixed separated probes.

Reflection symmetry gives expected mass $1/2$ on the negative half-line, up to at most $1/N$ from an atom at zero. Hard-core packing gives mass at most $2\delta\ell/(aN)+1/N$ between $-2\delta$ and 0. The tail beyond $R$ costs at most $B/R^2$ in mass by the second moment. Counting this tail twice to allow the negative derivative,

$$
\mathbb E\mu(f'),\ \mathbb E\mu(g')
\ \ge\ 1/2-2\delta\ell/(aN)-2/N-2B/R^2\ >\ 1/4
$$

for all sufficiently large $N$, uniformly in time.

Write $M_N$ for the maximum absolute value of the following **five** separated scaled density covariances:
$$
K_\mu^{\sqrt T}(f,g),\quad K_\mu^0(f,g),\quad K_\mu^0(f',g'),\quad
K_\mu^0(f'',g),\quad K_\mu^0(f,g'').
$$
At every sequence of quarter periods, however late,

$$
\liminf M_N\ \ge\ \frac{T}{32\omega_0^2}.
$$

Indeed on any subsequence with $M_N$ bounded, all three *unscaled* derivative covariances in the expansion are $O(1/N)$, including the connected part of the first term. The difference therefore has liminf at least $T/(16\omega_0^2)$, and its absolute value is at most $2M_N$. This proves the assertion by taking a subsequence realizing the liminf if finite. For the parameters above the bound is $1/16000$.

The same response formula supplies a kinetic-energy contrast if separated derivative covariances are bounded after scaling and mean kinetic probe slopes stay nonzero. I have not proved those kinetic conditions. The five-probe theorem does not identify which of the two density preparations supplies the signal. The sum rule is specific to the original fixed-number ensemble, and its off-diagonal corollary needs the displayed nonconcentration assumption. Neither argument determines the signal at the particular slice $y=0$ or the lifetime of correlations after subtracting the center motion.

## Reproduce

Run `python -B check.py` using the standard library. The [exact checks](check.py) evaluate the weighted sum rule in a finite example, check Gaussian translation algebra through the next order for quadratic tests of both fields, and reproduce the quoted phase and two-preparation constants. [Output](check_output.txt). These are checks of identities, with no numerical extrapolation in time.
