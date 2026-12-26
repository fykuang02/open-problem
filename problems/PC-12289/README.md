# PC-12289 · A density coexistence criterion at length scale $\gamma^{-2}$

**Partial theorem for [the asymmetric Kac question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012289/).** At a chemical potential within $O(\gamma)$ of the double tangent, either there are two translation-invariant equilibrium states of different densities or even the spatially ergodic states there have order-one density fluctuations in cubes of side $c\gamma^{-2}$. A uniform decay assumption on those fluctuations gives coexistence and convergence of both endpoint densities. The fluctuation estimate itself needs no mixing assumption, reference uniqueness or particle-hole symmetry.

The scale exceeds the interaction range by a factor of order $\gamma^{-1}$. The argument uses an average of **several block sizes**. This removes the zeros of a single block's Fourier transform while keeping the expected surface error $O(\gamma)$.

## 1. Scope and statement

Take binary occupations, $d\ge2$, $T>0$ and a bounded translation-invariant finite-range reference interaction on allowed configurations. We permit finite-range hard constraints that remain satisfied on deleting particles, including nearest-neighbour exclusion. Arbitrary bounded many-body terms on this space are allowed. Assume $\phi\in C_c^2(\mathbb R^d)$ is nonnegative, radial and of integral one. Use pressure in energy units, with $k_B=1$.

Write $a_0(\mu)=u_v(\mu)-T s(\mu)$ for the reference free energy of a translation-invariant law, where $s$ is entropy per site. Use the standard Gibbs variational principle, so $f_0(r)$ is the minimum of $a_0$ at density $r$. In this finite-alphabet setting the feasible densities form a compact interval. Entropy is upper semicontinuous by subadditivity. Thus the minima exist and $f_0$ is lower semicontinuous. The safe empty symbol permits clearing a fixed-width boundary layer when joining legal blocks. Equilibrium laws and translation-invariant Gibbs laws coincide by the finite-range variational principle on this space.

Assume the supporting line has **exactly** two contact points $r_-<r_+$. Thus for some $p_*$,
$$
 W(r)=f_0(r)-\alpha r^2/2-\lambda^*r+p_*\ge0,\qquad
 \{W=0\}=\{r_-,r_+\}.
$$
No quadratic separation or differentiability of $f_0$ is required. Write $\Delta=r_+-r_-$ and $r_c=(r_-+r_+)/2$. At each small $\gamma$, choose any $\lambda_\gamma$ where the subgradient of pressure contains $r_c$. Such a point exists by minimizing $p_\gamma(\lambda)-\lambda r_c$. The lines of slopes $r_-,r_+$ from fixed trial measures make this coercive uniformly in $\gamma$, since the attraction per site is uniformly bounded. In particular $|\lambda_\gamma|$ is bounded. The subgradient is the interval of equilibrium densities, by compactness, affinity and the variational principle, so an equilibrium of density $r_c$ exists.

We prove $|\lambda_\gamma-\lambda^*|\le C\gamma$. For **every** equilibrium $\mu$ there, with density $\rho$, and every integer side $L\ge1$, the occupation average $R_L$ in an $L$-cube satisfies
$$
 \operatorname{Var}_\mu(R_L)\ \ge\
 (\rho-r_-)(r_+-\rho)-o(1)-C\gamma^2 L. \tag{1}
$$
The $o(1)$ is uniform in the states and side lengths. In addition every such $\rho$ lies in $[r_-,r_+]$ up to $o(1)$.

Consequently, in the absence of a density jump all equilibrium states have density $r_c$ and variance at least $\Delta^2/8$ for $L\le c\gamma^{-2}$, with a fixed small $c>0$ and small enough $\gamma$. Conversely, suppose at some sides $L_\gamma\to\infty$ with $\gamma^2L_\gamma\to0$ the variances tend uniformly to zero in the **translation-ergodic** equilibrium states at $\lambda_\gamma$. Then the minimum and maximum equilibrium densities converge respectively to $r_-$ and $r_+$, and are distinct for all sufficiently small $\gamma$. Indeed both extremes are attained by ergodic states by ergodic decomposition. They bracket $r_c$ and (1) forces them to the two endpoints.

## 2. A multiscale Fourier inequality

Use the normalized kernel $K(z)=\gamma^d\phi(\gamma z)/Z_\gamma$, $Z_\gamma=\sum_z\gamma^d\phi(\gamma z)=1+O(\gamma^2)$ by midpoint quadrature. Including $z=0$ and normalizing together change the pressure functional uniformly by $O(\gamma^2)$ since $d\ge2$. We keep this error throughout, so the states are those of the original interaction.

Let $h_l$ be uniform on $\{0,\ldots,l-1\}^d$ and $R_l(x)=\sum_u h_l(u)\eta_{x+u}$. Set $M$ to the largest power of two at most $\varepsilon/\gamma$ for a small fixed $\varepsilon>0$. On $l=1,2,4,\ldots,M$ take probabilities $\pi_l$ proportional to $(l/M)^{3/2}$. Then
$$
 \pi_M\ge c_0>0,\qquad \sum_l\pi_l/l\le C/M,\qquad
 H(k)=\sum_l\pi_l|\widehat h_l(k)|^2.
$$
For $k\in[-\pi,\pi]^d$ write $q=|k|/\gamma$ and $w(k)=\min(q^2,1)$. For sufficiently small fixed $\varepsilon$ there is $a>0$ such that uniformly at small $\gamma$,
$$
 |\widehat K(k)|\le (1-a w(k))H(k). \tag{2}
$$

Here are details of the uniformity. First, $H\ge1-C M^2|k|^2$ by averaging the cosine of the difference of two independent uniform points. Also $H\ge c(1+M|k|)^{-3/2}$. To see this, use the largest available dyadic side satisfying $l|k|\le c_d$ for $c_d$ small. Its squared transform is at least $1/2$, and its weight gives the bound. If none is available, $h_1$ has transform one and its weight suffices.

Second, summing by parts twice along a largest coordinate of $k$ gives $|\widehat K|\le C q^{-2}$ for $q>0$. The second difference of $K$ has $\ell^1$ norm $O(\gamma^2)$ by compact support and two derivatives, and the Fourier multiplier has modulus at least $c_d|k|^2$. Hence for $\varepsilon\le1$ the ratio $|\widehat K|/H\le C q^{-1/2}$ for $q\ge1$. Choose a fixed $Q$ so the ratio is at most $1/2$ for $q\ge Q$.

For $q\le Q$ one has $|\widehat K|\le1-a_1 w$ with $a_1>0$. Near zero the transform is positive and the cosine deficit bounds a constant times $q^2$, by the nondegenerate limiting second moment matrix and bounded rescaled support. On compact annuli in $k/\gamma$, the Riemann sums converge uniformly to the continuum transform, of modulus strictly below one since $\phi$ is positive on an open set. Finally choose $\varepsilon$ so $C\varepsilon^2 q^2\le a_1 w/2$ on $q\le Q$. The first lower bound on $H$ now gives (2), taking $a\le\min(1/2,a_1/2)$.

For any stationary law write $S$ for the positive spectral measure of $\mathbb E\eta_0\eta_z$, including the atom from the mean. Equivalently one obtains it by taking weak limits of expected squared Fourier sums over cubes divided by volume, with normalized Fourier measure. Each fixed Fourier coefficient converges by stationarity. In particular,
$$
 \int H\,dS=\sum_l\pi_l\mathbb E R_l^2,\qquad
 \sum_z K(z)\mathbb E\eta_0\eta_z
 \le\sum_l\pi_l\mathbb E R_l^2-a\int wH\,dS. \tag{3}
$$

## 3. Entropy, reference trials and the location of the field

Clear the sites in a boundary layer of the $l$-cube of fixed width larger than all reference ranges. Denote its density after clearing, with the original volume denominator, by $D_l$. Then $|D_l-R_l|\le C/l$, and
$$
 a_0(\mu)\ge\mathbb E_\mu f_0(D_l)-C/l. \tag{4}
$$
Indeed the block entropy bounds $l^d s(\mu)$ from above. Clearing costs at most the number of layer sites times $\log2$ in entropy, and conditioning the cleared law on the count costs at most $\log(l^d+1)$. For each count paste independent copies of that conditional cleared block and average over the $l^d$ possible shifts. The law is legal by the deletion property and empty separating layers. Its entropy per site is at least the conditional block entropy divided by volume. Its density is exactly the conditioned value of $D_l$. Averaged over counts its reference energy differs from the original by at most $C/l$ since only terms near boundaries change. This proves (4), absorbing the count entropy since $d\ge2$. It also avoids evaluating $f_0$ at a finite-box density outside the infinite-volume feasible interval.

For each $r_o\in\{r_-,r_+\}$ take a stationary reference minimizer at that density. The supporting line gives the global inequality
$$
 f_0(t)\ge f_0(r_o)+(\lambda^*+\alpha r_o)(t-r_o)
                   +\alpha(t-r_o)^2/2.
$$
Insert it in (4) and use $|\mathbb E D_l-r_o|\le C/l$. It follows that $\mathbb E(R_l-r_o)^2\le C/l$. Thus for the spectral measure of the **centered** occupation, the integral of $H$ is at most $C/M$. By the absolute bound in (2), the attraction in this trial differs from $\alpha r_o^2/2$ by $O(\gamma)$. This justifies the lower comparison even for kernels with negative Fourier lobes and references lacking a correlation sign. For $\delta=\lambda-\lambda^*$ it gives
$$
 p_\gamma(\lambda)\ge p_*+\max(\delta r_-,\delta r_+)-C\gamma. \tag{5}
$$

Conversely, at bounded $\lambda$ apply (4) averaged with $\pi_l$ and then (3) in the pressure of any equilibrium law of density $\rho$. Replace $R_l^2$ by $D_l^2$ and the mean of $D_l$ by $\rho$ at cost $O(1/M)$. This gives
$$
 p_\gamma(\lambda)\le p_*+\delta\rho
  -\sum_l\pi_l\mathbb E W(D_l)-\frac{\alpha a}{2}\int wH\,dS+C\gamma. \tag{6}
$$
At $\lambda_\gamma$ use the midpoint state in (5)–(6). The difference of slopes costs $|\delta|\Delta/2$, proving the $O(\gamma)$ location estimate. Returning to every equilibrium there we obtain
$$
 \mathbb E W(D_M)+\int wH\,dS\le C\gamma. \tag{7}
$$

## 4. From the block estimate to (1)

Let $Y(x)$ be the nearer contact density to $R_M(x)$, resolving ties toward the lower one. Compactness and lower semicontinuity give a strictly positive minimum of $W$ away from any fixed neighbourhood of its two zeros. Thus (7) implies $\mathbb E|R_M-Y|^2=o(1)$ uniformly, and the probability of an error greater than $\Delta/4$ is $O(\gamma)$, since clearing costs $O(1/M)$. In particular $\rho$ lies within $o(1)$ of the contact interval.

For $|z|\le\gamma^{-1}$,
$$
 \mathbb E|R_M(z)-R_M(0)|^2
 =\int |e^{ik\cdot z}-1|^2|\widehat h_M(k)|^2\,dS
 \le C\int wH\,dS\le C\gamma.
$$
Unless either endpoint has error greater than $\Delta/4$, different labels require a block difference of at least $\Delta/2$. Markov's inequality therefore gives $\mathbb P(Y(z)\ne Y(0))\le C\gamma$. Break an arbitrary lattice displacement into at most $C_d(1+\gamma |z|)$ such steps. A union bound and stationarity give
$$
 \mathbb P(Y(z)\ne Y(0))\le C(\gamma+\gamma^2|z|).
$$
The linear accumulation is for a discrete change of phase label. Summing squared density errors along the path would lose this scale.

Average $Y$ over the $L$-cube. Its variance equals $\operatorname{Var}(Y(0))$ minus half the average over all pairs of their expected squared differences. The subtraction is at most $C(\gamma+\gamma^2 L)$. Since $Y$ is two-valued and has mean $\rho+o(1)$, its one-site variance is $(\rho-r_-)(r_+-\rho)+o(1)$. Replacing the averaged labels by the corresponding average of $R_M$ changes the variance by $o(1)$ by Jensen and boundedness. The latter spatial average is itself an average of translates of $R_L$, hence has variance at most $\operatorname{Var}(R_L)$. This proves (1), including for $L<M$.

## Checks and remaining issue

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with NumPy. For the radial planar kernel $4(1-|x|^2)_+^3/\pi$ the finite frequency checks exhibit positive kernel transform at zeros of a single block filter. They stress-test (2) for a dyadic mixture, including low frequencies off the torus grid. These samples are separate from the uniform proof.

The [source paper](https://doi.org/10.1007/s00220-026-05735-w) studies a modified continuum interaction. Its [preprint](https://arxiv.org/abs/2510.24825) supplies context for the symmetry issue. The present argument concerns the lattice and the original pair attraction. It leaves open whether an ergodic intermediate-density state with such large fluctuations can persist for small positive $\gamma$. Ordinary ergodicity at each fixed $\gamma$ supplies no uniform rate at the scales in (1).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
