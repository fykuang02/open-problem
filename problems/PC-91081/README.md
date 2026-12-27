# PC-91081 · A first-order capture law for a quantile Dicke receiver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091081/) · Partial result using the quantile construction in [proposal #9374](https://github.com/OpenRSI-Foundation/physics-commons/issues/9374), referred to below as [the note](https://github.com/DelicateNorman/dicke-burst-storage/blob/2ca2e70303175bf5a0ef017630a41854fb52c686/proof.tex). I compute its full-state capture probability through order $1/d$ at the proposed scale. This gives an explicit achievable constant. I have no matching converse for arbitrary receiver subspaces.

## Statement

Write

$$
 M(L)=(1-e^{-L})\exp[-L/(e^L-1)],\qquad
 \gamma(L)=\pi K(e^{-L/2})/K(\sqrt{1-e^{-L}}).
$$

Use stars for evaluation at $M(L_*)=1/2$, so $2\gamma_*=1/c$. Fix $b>0$ and real $s$. Put

$$
 N=\lfloor b e^{2d\gamma_*}/d\rfloor,\qquad a=\log N,\qquad
 L=L_*+s/d.
$$

Let $I$ be the length-$L$ interval maximizing the standard Gumbel mass. Its right endpoint is $-\log[L/(e^L-1)]$. Take shifts $z_j$ at the $d$ midpoint quantiles of the equilibrium measure of §5 of the note on $I$. Explicitly the pushforward by $t=e^{z/2}$ has density proportional to $[(t^2-A^2)(B^2-t^2)]^{-1/2}$ on $[A,B]=e^{I/2}$. Use the span $S$ of the restrictions to $x\ge0$ of

$$
 u_{a+z_j}(x)=1/[2\cosh((x-a-z_j)/2)] .
$$

Then for $P=\Pi_S^{\otimes N}$,

$$
 \boxed{\displaystyle
 \|P\Psi_N\|^2=\frac12+
 \frac{s M'_*-\frac\pi2 b\, e^{-2s\gamma'_*}}{d}
 +o(d^{-1}).}
 \tag{1}
$$

Both derivatives exist, with $M'_* >0$ and $\gamma'_*<0$ by the formulas above. At $s=-1/(2\gamma'_*)$, (1) exceeds $1/2$ for all large $d$ whenever $b<M'_*/(\pi e|\gamma'_*|)$. Hence

$$
 \liminf_{d\to\infty} d e^{-d/c}N_d\ \ge\
 \frac{M'_*}{\pi e|\gamma'_*|}\ \simeq\ 0.05000969479.
$$

This uses no monotonicity in $N$. The note already establishes finiteness and positive boundedness of the scaled sequence. The additional ingredients here are the sharp one-body factor, control of simultaneous projection failures, and a thinner delay boundary strip.

## 1. Resolving the one-body factor

Put $\epsilon=e^{-d\gamma(L)}$. First compare whole-line translates, removing the common shift $a$. Write $b_z=\tanh(z/4)$ and let $k_z$ be the normalized Hardy kernel $\sqrt{1-b_z^2}/(1-b_z\zeta)$ on the disk. The inner products are $\operatorname{sech}((z-y)/4)$. Let

$$
 \mathcal B(\zeta)=\prod_{j=1}^d\frac{\zeta-b_{z_j}}{1-b_{z_j}\zeta}.
$$

As in §§6–7 of the note, the residual of $k_z$ off the kernel span is $\mathcal B(b_z)\mathcal B k_z$, by the reproducing formula on $\mathcal B H^2$. We need the exact asymptotic change of metric to pulses.

Identify the kernels isometrically with translates whose Fourier transforms are $e^{-i\omega z}\sqrt{4\pi\operatorname{sech}(2\pi\omega)}$, with norm measured using $d\omega/(2\pi)$. This follows by the Fourier transform of their inner product. The kernels are total by analytic continuation and the translates are total by Fourier uniqueness since the amplitude never vanishes. Under this identification the map $U:k_z\mapsto u_z$ is bounded and invertible, since the pulse Fourier transform is $\pi e^{-i\omega z}\operatorname{sech}(\pi\omega)$. The metric $A_0=U^*U$ satisfies

$$
 A_0^{-1}=\frac2\pi(1+\operatorname{sech}(2\pi\omega)),\qquad
 A_0\le\frac\pi2\,\mathrm{Id}.
$$

Take $h=\mathcal B k_z$, a unit vector orthogonal to the kernel span. Plancherel in the translation variable gives

$$
 \langle h,A_0^{-1}h\rangle
 =\frac2\pi\left(1+\frac1{4\pi}
 \int_{\mathbb R} |\mathcal B(b_t)|^2
           \operatorname{sech}^2((z-t)/4)\,dt\right)
 =\frac2\pi(1+O(1/d)).
$$

Indeed the nodes and $z\in I$ are in a fixed compact interval. Each squared Blaschke factor at $b_t$ is at most $1-c_1 e^{-|t|/2}$ for some $c_1>0$, and the other factor is at most $C e^{-|t|/2}$. Integrating gives the stated rate. Testing any residual against $h$ by weighted Cauchy–Schwarz gives a lower bound $|\mathcal B(b_z)|^2/\langle h,A_0^{-1}h\rangle$ on squared pulse distance. Applying $U$ to the Hardy residual gives the matching upper bound $\tfrac\pi2|\mathcal B(b_z)|^2$.

Write $Q=\mathrm{Id}-\Pi_S$ on the half-line. The restriction estimate of §12 of the note removes at most $O(a^5/N)$ of squared norm uniformly on combinations of these $d+1$ pulses. In particular the comparison passes to the infimum over coefficients. For $R(z)=Q u_{a+z}$, using unnormalized restrictions,

$$
 \|R(z)\|^2=\tfrac{\pi}{2}|\mathcal B(b_z)|^2(1+O(d^{-1})).
 \tag{2}
$$

Let $z=z(v)$ be the equilibrium quantile map. The smooth remainder argument of §6 of the note gives

$$
 \mathcal B(b_{z(v)})=(-1)^d\,2\epsilon\cos(d\pi v)\exp(O(1/d)).
 \tag{3}
$$

Indeed after removing $\log|-\cos(\pi v)+\cos(\pi w)|$ the remainder is smooth as a function of $-\cos(\pi v)$ and $w$ including the ends, by the divided difference of the smooth quantile map in cosine coordinates. The midpoint error of its sum relative to $d$ times its integral is $O(1/d)$, also after one derivative in the first cosine coordinate. The singular product is the monic Chebyshev polynomial, giving (3) including the sign. The constant potential supplies $\gamma(L)$. The bounds are uniform near $L_*$. The derivative bound for the Chebyshev polynomial is $d^2$ on $[-1,1]$, and the inverse cosine-coordinate map from $z$ is smooth. Hence the product derivative in $z$ is $O(d^2\epsilon)$. Apply $U$, translation, restriction and $Q$ to the Hardy residual, which gives precisely $R(z)$ since the removed terms are in $S$. The kernels and their derivatives have bounded norm on the fixed compact set. Thus

$$
 \sup_I\|R\|=O(\epsilon),\qquad \sup_I\|R'\|=O(d^2\epsilon).
 \tag{4}
$$

## 2. A masked state and its expected number of misses

All random times below use $|\Psi_N|^2$. Write $T$ for the full mean, $m_i$ for the mean excluding coordinate $i$ and $z_i'=m_i-a$. From §2 of the note, $T-a$ has total variation distance $O(1/N)$ to the Gumbel distribution with density $f$, and $\mathbb E(x_i-T)^2=O(1)$. Hence $m_i-T=O_{L^2}(1/N)$. The same common independent exponential shift argument of §2 gives Gumbel total variation error $O(1/N)$ for $z_i'$.

Use taper width $\delta=d^{-3/2}$ and let $\chi$ be one on $I$ except for linear tapering to zero on its inside endpoint strips of width $\delta$, zero outside. Set $Y=\chi(T-a)\Psi_N$. Then $\|Y\|^2=M(L)+o(d^{-1})$.

Here are the precise slice inputs from §§9–10 of the note. Writing $y=x_{\ne i}$, on $z=z_i'\in I$ one has

$$
 \Psi_N(\cdot,y)=h_0(y)u_{a+z}+E_i(\cdot,y),\qquad
 \|\mathbf1_I(z)E_i\|=O(N^{-1/2}),\qquad
 \|\mathbf1_I(z)Q_i E_i\|=O(N^{-1/2}/d).
$$

These are full-coordinate norms. In the notation of §10, the ratio minus its midpoint value $h_0$ has integrated squared $H^1$ norm $O(1/N)$ by (10). Multiplying by the bounded smooth pulse ratio and using the fluctuation estimate of (9) yields the second bound. The same section gives $\|\mathbf1_I h_0\|=O(1)$.

For a later comparison use a fixed slice contraction

$$
 g_i(y)=\langle u_a,\Psi_N(\cdot,y)\rangle,\quad
 H(z)=\langle u_a,u_{a+z}\rangle,\quad
 K(z)=\chi(z)R(z)/H(z)
$$

with $K=0$ off $I$. The half-line overlap $H$ is uniformly bounded away from zero on $I$ and has bounded derivative. Thus $g_i/H(z)$ differs from $h_0$ by $O(N^{-1/2})$ in the restricted norm. By (4), $K$ has supremum norm $O(\epsilon)$ and global Lipschitz constant $O(d^2\epsilon)$.

Let $V_i=K(z_i')g_i(y)$, placing the vector value in slot $i$. Replacing the mask of $Y$ by $\chi(z_i')$ costs $O(d^{3/2}/N)$ in norm. The slice estimates then give

$$
 \|Q_iY-V_i\|=O(d^{3/2}/N+N^{-1/2}/d+\epsilon N^{-1/2}).
 \tag{5}
$$

In particular the sum of squared errors over $i$ is $O(d^{-2})$. For $\|V_i\|^2$, the measure $|g_i/H(z_i')|^2dy$ on $z_i'\in I$ can be replaced by the marginal of $|\Psi_N|^2$ with total variation cost $O(N^{-1/2})$. This follows by the slice approximation and Cauchy–Schwarz since $\|u_{a+z}\|^2=1+O(1/N)$ on $I$. The integrand is $O(\epsilon^2)$. Consequently

$$
 \sum_i\|V_i\|^2
 =N\int_I\chi^2(z)\|R(z)\|^2 f(z)\,dz+O(\sqrt N\epsilon^2)
 =N\pi\epsilon^2 M(L)+o(d^{-1}).
$$

Here $N\epsilon^2=O(1/d)$. In (2)–(3) the squared cosine averages to $1/2$ by integration in $v$, since $f(z(v))z'(v)$ has uniformly bounded first derivative and the taper alters mass by $O(\delta)$. Estimate (5) and Cauchy–Schwarz give the same formula for $\sum_i\|Q_iY\|^2$.

## 3. Why multiple misses do not change the coefficient

Write $P_{\ne i}$ for the product of all retained projections except slot $i$. Diagonalizing the commuting projections, one finds

$$
 0\le\sum_i\|Q_iY\|^2-\|(\mathrm{Id}-P)Y\|^2
 \le\sum_i\|(\mathrm{Id}-P_{\ne i})Q_iY\|^2 .
$$

On a joint eigenspace with $k\ge2$ misses the left difference counts $k-1$ and the last sum counts $k$. By (5) it suffices to bound $\sum_i\sum_{j\ne i}\|Q_jV_i\|^2$, accounting for the squared errors in (5) only once per $i$ before the second union bound.

Inside the defining contraction of $V_i$ over slot $i$, replace $K(z_i')$ by $K(z_j')$. This costs $O(d^2\epsilon/N)$ in norm by Cauchy–Schwarz, (4), and $\|m_i-m_j\|_{L^2}=O(1/N)$. The new vector multiplier, still taking values in a fresh copy of slot $i$, is independent of $x_j$. Thus $Q_j$ acts only on the wavefunction before contraction. Since $\|u_a\|\le1$, the resulting norm is at most

$$
 C\epsilon\|\mathbf1_I(z_j')Q_j\Psi_N\|
 \le C'\epsilon(\epsilon+N^{-1/2}/d)
$$

by the slice bounds. After squaring and summing, $N^2\epsilon^4=O(d^{-2})$ and the other contributions are smaller. This proves

$$
 \|PY\|^2=M(L)-N\pi\epsilon^2 M(L)+o(d^{-1}).
 \tag{6}
$$

## 4. Restoring the full burst

Let $m$ be the mean over the first half of the labels as in §§2,4 of the note. Then $\|m-T\|_{L^2}=O(N^{-1/2})$ and $m-a$ has Gumbel total variation error $O(N^{-1/2})$. For shifts $|z|\le 4\log a$ outside $I$ at distance at least $2\delta$, the normalized restricted pulse has distance from $S$ greater than $d^2/\sqrt N$ for large $d$. To check this variant of §20, the endpoint product is at least $c_2\epsilon$ by (3). At least $c_3d\sqrt{\delta}$ nodes lie within $\delta$ of that endpoint by the inverse square-root density. Moving out by $2\delta$ increases their factors by at least two, with all other factors nondecreasing. The resulting gain is exponential in $d^{1/4}$. The Hardy lower comparison by $\pi/4$ in squared norm is global. The restriction proof of §12 also works up to $4\log a$. The common rational denominator in the logistic coordinate then has log derivative $O(a^5)$, so on an interval of length $a^{-5}$ its ratio is bounded. The polynomial evaluation bound there gives lost squared fraction $O(a^7/N)$.

Let $H_{\rm out}$ be the event that $m-a$ is outside $I$ by at least $2\delta$. The conditional inverse-number estimate in §4 of the note, dropping projections on the sampled coordinates, gives $\|P\mathbf1_{H_{\rm out}}\Psi_N\|=O(d^{-2})$. Indeed the squared bound on the central range is $C/d^4$ by that distance test, and the Gumbel tail outside $4\log a$ is $O(a^{-4})$.

Split $Z=\Psi_N-Y$ using $m-a$ as in §21 of the note. On $H_{\rm out}$ the projected part has norm $O(d^{-2}+1/(\delta\sqrt N))$, because $Y$ there requires $|m-T|\ge\delta$. Inside $I$ farther than $2\delta$ from both ends the unprojected part of $Z$ already has norm $O(1/(\delta\sqrt N))$. The remaining near-boundary piece $Z_0$ has squared norm $O(\delta+N^{-1/2})$. Its projected cross term satisfies

$$
 |\langle PY,PZ_0\rangle|
 \le |\langle Y,Z_0\rangle|+\|(\mathrm{Id}-P)Y\|\|Z_0\|
 =o(d^{-1}),
$$

because the unprojected overlap is bounded by the near-boundary probability and the miss norm is $O(d^{-1/2})$. Therefore (6) holds also for the full $\Psi_N$. Finally expand $M(L)$ and $N\epsilon^2=b e^{-2s\gamma'_*}/d+o(d^{-1})$ to obtain (1).

The [finite-mode study](https://arxiv.org/abs/1910.03323) and [radiation eigenmodes](https://arxiv.org/abs/2009.11687) provide context for distinguishing full-state capture from mean populations. Run `python -I -B -X utf8 check.py` with mpmath for [diagnostics](check_output.txt) of the elliptic constants and Schur-complement distances computed independently from $\langle u_x,u_y\rangle=h/\sinh h$ with $h=(x-y)/2$. These are one-body checks. The many-body conclusion uses the stated estimates of the pinned note. Neither optimality of the quantile family nor convergence for the optimal receiver is proved.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, mpmath 1.3.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
