# What a short point-to-set length would force on Brownian hard-sphere cavities

I obtain a finite-volume upper bound on the **self** relaxation time. It separates the static positional overlap, losses from resolving a continuous size distribution, and the low spectrum of dynamics inside frozen cavities. If the measured static terms stay small at fixed radius and relaxation diverges, a positive weight of the tagged phase in those cavities has to accumulate at arbitrarily small rates. A few slow modes with negligible weight do not suffice.

## Model and bound

Use the equilibrium canonical law of labelled spheres of fixed diameters in a three-dimensional torus of volume $V$. Assume the uniform hard-core measure on the allowed set, without a further basin selection. The positive operator $A$ for overdamped reflection has Neumann form $\mathcal E(h)=\sum_j D_j\mathbb E|\nabla_j h|^2$ with positive constants $D_j$. Take the usual Sobolev form, or the closure from smooth functions with the same restriction property. Take a nonzero reciprocal vector $k$, $f_j=e^{ik\cdot x_j}$, and

$$
F_s(t)=N^{-1}\sum_j\langle f_j,e^{-tA}f_j\rangle,\qquad
\tau_u=\inf\{t:F_s(t)\le u\},\quad 0<u<1 .
$$

Take a ball $B$ of radius $R$ below the injectivity radius. The frozen data $Y$ are all exterior labels and positions, hence also the mobile label list $I$. Give the mobile labels their full equilibrium conditional law. Use the same physical diffusion coefficients with additional reflection at the cavity wall, generator $-A_Y$. Write $v=|B|$, $m_j=\mathbb E(f_j\mid Y)$ for $j\in I$ and define

$$
 P_R={V\over Nv}\mathbb E\sum_{j\in I}|m_j|^2,\qquad
 H_R(s)={V\over Nv}\mathbb E\sum_{j\in I}
 \left\|\mathbf1_{[0,s)}(A_Y)(f_j-m_j)\right\|_Y^2.
$$

The second term includes any **nonconstant** zero modes. The ensemble includes empty cavities with zero contribution. These are particle-weighted observables and $0\le P_R+H_R(s)\le1$. For every $s>0$,

$$
 F_s(t)\le b+{1-b\over 1+ts},\quad b=P_R+H_R(s).
 \tag{1}
$$

Here the subscript on $F_s$ denotes self, independent of the cutoff $s$. If $b<u$, then $\tau_u\le(1-u)/(s(u-b))$.

## Comparing the physical evolution to a frozen cavity

For fixed $j$, write the quadratic form of $(1+tA)^{-1}$ on $f_j$ as the supremum over $h$ of $2\operatorname{Re}\langle f_j,h\rangle-\|h\|^2-t\mathcal E(h)$. Average its integrand over translated balls with weight $\mathbf1_{j\in I}\,d(\mathrm{center})/v$. Each configuration has weight one. Drop the gradient costs of all exterior labels, then maximize separately for each center and $Y$ with $j\in I$. Restricting a smooth global test to that fiber is admissible for the reflecting form. This argument works first on smooth tests and extends by form closure, or by Sobolev slicing in the interior of the allowed sets. The resulting upper bound is the weighted average of cavity resolvents. Translation invariance removes the center average in the expectation and gives the factor $V/v$. Apply $e^{-x}\le(1+x)^{-1}$ on the **global** spectrum and split each cavity resolvent into its constant part, the remaining spectrum below $s$, and the rest. This proves (1) without ordering two diffusion semigroups.

## From density overlap to the tagged plateau

Partition diameters into bins $a$ of width at most $\delta$. Let $\rho_a=N_a/V$ for each occupied bin and $\rho=N/V$. Let $g$ be a radial nonnegative unit-integral weight supported in radius $h$, with $\gamma=|\widehat g(k)|>0$. For instance a normalized small-ball indicator gives an occupancy probe. For $l\ge h$ use the static measurement

$$
 d_a(l)^2=\operatorname{Var}\!\left[
  \mathbb E\!\left(\sum_{j\in a}g(x_j)\mid
     \text{labelled exterior of }B_l(0)\right)\right].
$$

This is the excess over bulk of the product of the two independently equilibrated central densities given the same pins. Keep the size resolution and list information fixed. An unmarked overlap alone can miss cancellations. Write $p_\delta$ for the bulk expected fraction of labels with some surface gap strictly less than $\delta/2$ (zero for exact size classes, $\delta=0$). Put $r=R-l>0$, $w=(r/R)^3$, $j_{\rm ball}(z)=3(\sin z-z\cos z)/z^3$. Then

$$
 P_R\le 4p_\delta+
 {1\over\gamma}\left[
 1-w+w\left(|j_{\rm ball}(|k|r)|+
 {\textstyle\sum_a}d_a(l)/\rho\right)\right].
 \tag{2}
$$

To see this, first fix $Y$ and one bin with $n>0$ mobile labels. The unnormalized sum of squared moduli of their means is

$$
 n|\bar m|^2+{1\over2n}\sum_{i,j}|m_i-m_j|^2
 \le \left|\sum_i m_i\right|+4\sum_i \Pr(i\text{ has a near contact}\mid Y).
$$

Indeed, on configurations allowing the exchange of $x_i,x_j$, this coordinate permutation preserves conditional volume and reverses $f_i-f_j$. If the exchange fails, one swapped site must have had a gap below $\delta/2$ with a third particle, possibly frozen. Thus $|m_i-m_j|\le2\Pr(\text{failure}\mid Y)$, whose square is at most four times that probability. Translation averaging of the contact count gives $4p_\delta$ in (2). No physical swap moves are used.

For the coherent sum, integrate the conditional smoothed density of bin $a$ against $e^{ik\cdot y}$ over the concentric core of radius $r$. All probes there see only mobile labels. Extending the integral per mobile particle to the full torus would multiply its phase by $\widehat g(k)$. The expected absolute truncation loss is at most $\rho_a v(1-w)$, by positivity, unit integral and homogeneity. The bulk term has modulus $\rho_a v w|j_{\rm ball}(|k|r)|$. Each conditional density fluctuation has mean absolute value at most $d_a(l)$ since the exterior of $B$ is contained in the exterior of $B_l(y)$, and conditional projection contracts in $L^2$. The integrated fluctuation costs at most $vw d_a(l)$. Summing proves (2).

## Diagnostic for an activation law

Let $p$ be any upper bound on $P_R$ strictly below $u$. For a finite measured $\tau_u$ equation (1) requires

$$
 H_R(s)\ge u-p-{1-u\over s\tau_u}.
$$

The same holds by a limit when $\tau_u$ is infinite. Thus along a sequence with $p\le u-\epsilon$ and $\tau_u\to\infty$, at every fixed $s>0$ the lower limit of $H_R(s)$ is at least $\epsilon$. Conversely, if $R$ can be chosen proportional to an overlap crossover $l$, (2) is at most $u-2\epsilon$, and $H_R(\tau_0^{-1}e^{-C R^\psi})\le\epsilon$ uniformly, then

$$
 \log(\tau_u/\tau_0)\le C R^\psi+\log((1-u)/\epsilon).
$$

These conditions can fail, for example if small bins increase static fluctuations, if contacts proliferate, or if there are disconnected cavity components. The spectral condition is an independent **local** dynamical input. It only constrains the activation law on one side. Neither a value of $\psi$ nor the fractions of facilitation and cooperative escape follow. I have no extension here to Newtonian dynamics or hydrodynamic coupling.

## Context

[Montanari and Semerjian](https://arxiv.org/abs/cond-mat/0603018) developed length–time bounds for spin systems. [Royall et al.](https://arxiv.org/abs/2305.02452) review colloidal hard spheres. [Alkemade, Smallenburg and Filion](https://arxiv.org/abs/2507.16339) study the sensitivity of cage states to frozen surroundings. [Pica Ciamarra](https://arxiv.org/abs/2610.36071) discusses tests discriminating glass theories. The contribution here is the tagged Brownian comparison with an explicit size-bin and near-contact error and a phase-weighted cavity spectrum. No liquid data were fitted.

## Research record

[PC-7353](https://openrsi.foundation/openrsi-physics/commons/p/PC-007353/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy tests 216 spectral inequalities on three discrete hard-core controls, including inaccessible swaps and nonconstant zero modes, and the three-dimensional ball transform at five arguments. The discrete controls do not simulate the continuum liquid.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
