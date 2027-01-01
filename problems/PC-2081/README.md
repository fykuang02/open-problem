# PC-2081 · An obstruction to concentration at fixed source and fixed disorder strength

## Which limit is obstructed?

The [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002081/) asks about spatial testing without fully specifying the mode of convergence. Consider the version with one source, spatial summation over targets and convergence in probability to a deterministic limit. This is the fixed-disorder analogue of the test in [Fu, Theorem 1.5](https://arxiv.org/pdf/2611.00598#page=8), after changing conventions. Compare [Black, Drogin and Hernández](https://arxiv.org/abs/2506.06468) on the weak-disorder limit and [Gao](https://arxiv.org/abs/2612.44282) on random spectral weights for time evolution with uniform disorder.

I prove a negative result for this version. Spatial testing alone cannot yield a nonzero deterministic intensity at fixed disorder strength. The estimate is uniform in the broadening and works for any bounded number of sources. It also gives a precision restriction for growing numbers of sources. It needs no delocalization input. This leaves open a diffusion law for the disorder expectation, a random multiple of a deterministic profile, or a law after normalization by the local spectral density.

## Statement

Use the question's adjacency operator plus independent standard Gaussian site values times $\lambda$, $0<\lambda\le1$. Write $z=E+i\eta$, $|E|\le2d$, $0<\eta\le1$, and $R=(H-z)^{-1}$. Fix a deterministic set $S$ of $k\ge1$ source sites. Let each $F_x$ be a bounded self-adjoint test operator, for instance multiplication by a real function of the scaled target position including any desired deterministic prefactor. Bounds need not be uniform in the parameters. Put
$$
 X=\sum_{x\in S}\langle R\delta_x,F_x R\delta_x\rangle.
$$
For any real $c\ne0$ and $0<\varepsilon<1/2$, set
$$
 u=\lambda^{-2}\sqrt k\,\varepsilon^{1/(2k)} .
$$
Then
$$
 \Pr\{|X-c|\le\varepsilon|c|\}
 \le C_d\min\{1,u(1+\log_+(1/u))\}.
 \tag{1}
$$
For $k=1$ the right side improves to $C_d\min\{1,\lambda^{-2}\sqrt\varepsilon\}$. The estimates hold even if the tests and target $c$ depend on the environment excluding the common average of the potentials on $S$, provided $c\ne0$ almost surely. In particular for fixed $\lambda$, any bounded source count and arbitrary deterministic normalizations, convergence in probability to a nonzero deterministic number is impossible. Indeed choose a sufficiently small constant $\varepsilon$ and use (1) at every height. For $k\to\infty$ the probability in (1) tends to zero whenever $\log(1/\varepsilon)-k\log k$ divided by $k$ tends to $+\infty$ at fixed $\lambda$.

For the proposed elliptic scaling one may take $k=1$, $x=0$ and
$$
 F_0(y)=\frac{f(y/r)}{\lambda^2 r^2},\qquad
 \lambda^{-2}\ll r\ll\lambda^{-1}\eta^{-1/2},
$$
with nonzero nonnegative smooth $f$ supported in a fixed annulus. A positive deterministic Laplace coefficient would give precisely a forbidden limit.

## Resolvent dependence and a uniform cavity bound

Write $s$ for the average of the actual site potentials $\lambda V_i$ on $S$. It is Gaussian of standard deviation $\sigma=\lambda/\sqrt k$ and independent of all deviations from that average and of the exterior. Let $A$ be the internal Hamiltonian minus $sI$, $B$ the hopping from $S$ to the exterior and $H_C$ the exterior restriction. Set
$$
 G=(H_C-z)^{-1},\quad M=B^*GB,\quad D=zI-A+M .
$$
By block elimination, for $x\in S$
$$
 R\delta_x=\binom{I}{-GB}(sI-D)^{-1}\delta_x.
$$
Here $\operatorname{Im}D\succeq\eta I$. Thus $X=P(s)/|\det(sI-D)|^2$ with $P$ a polynomial of degree at most $2k-2$ by the adjugate formula. In particular
$$
 p(s)=|\det(sI-D)|^2-P(s)/c
$$
is real monic of degree $2k$.

We need a tail estimate uniform as $\eta$ decreases. Put $U=\det(I+M^*M)^{1/(2k)}$. I claim
$$
 \Pr\{U>e t\}\le C_d/(\lambda t),\qquad t\ge1 .
 \tag{2}
$$
Indeed, for $a\ge0$,
$$
 \frac{d}{da}\log|\det(I-iaM)|
 =\operatorname{Tr}\operatorname{Im}\big[B^*(H_C-z-iaBB^*)^{-1}B\big].
$$
The derivative identity follows by differentiating the determinant and multiplying out the finite-rank resolvent formula. The trace is nonnegative because the imaginary part of the inverse is positive. Write $T$ for that inverse. Since $\|B\|\le 2d$ and its range is supported on at most $2dk$ exterior sites, the trace is bounded by $(2d)^2$ times the sum of their diagonal imaginary parts. Conditional on the other potentials, $T_{jj}=(\lambda V_j-\zeta)^{-1}$ with $\operatorname{Im}\zeta\ge\eta$. In fact the complementary block has negative imaginary part bounded above by $-\eta I$, and evaluating the full quadratic form on the vector with $j$th coordinate one and all complementary output coordinates zero proves the same upper bound for the scalar Schur complement. This works on the infinite lattice since the diagonal potential is self-adjoint and the bounded dissipative perturbation retains an inverse of norm at most $1/\eta$ (the operator and its adjoint are both bounded below). Integration of the scalar Poisson kernel against a density bounded by $1/(\lambda\sqrt{2\pi})$ gives $\mathbb E\operatorname{Im}T_{jj}\le C/\lambda$. Thus
$$
 \mathbb E\log|\det(I-iM/t)|\le C_d k/(\lambda t).
$$
Because $(I-iM/t)^*(I-iM/t)\succeq I+M^*M/t^2\succeq (I+M^*M)/t^2$, the nonnegative logarithm exceeds $k$ on the event in (2). This proves (2). We also obtained $\mathbb E\operatorname{Tr}\operatorname{Im}M\le C_d k/\lambda$ by taking $a=0$.

## Real polynomial sublevel estimates

Every monic degree-$l$ polynomial has sublevel set $\{|p|\le b^l\}$ of length at most $2eb$. Indeed if the length is $m>0$, choose $l+1$ points at its measure quantiles $j/l$ including the two extreme points. Successive spacings are at least $m/l$. Comparing leading coefficients in Lagrange interpolation gives $1\le b^l(l/m)^l 2^l/l!$.

Define $Z=\det(I+(zI-A)^*(zI-A))^{1/(2k)}$. It is independent of $U$, and $\mathbb E Z\le C_d$ by arithmetic-geometric mean and the expected squared Hilbert–Schmidt norm of $zI-A$. On $j\sigma\le|s|\le(j+1)\sigma$ for $j=0,1,\ldots$,
$$
 |\det(sI-D)|^{1/k}\le C(1+j) ZU .
$$
To see this, bound $(sI-D)^*(sI-D)$ above by three times the sum of the squares of its three parts, then use $\det(I+L+K)\le\det(I+L)\det(I+K)$ for positive semidefinite matrices. The latter follows by factoring out $I+L$ and using $K^{1/2}(I+L)^{-1}K^{1/2}\preceq K$.

On the target event $|p(s)|\le\varepsilon|\det(sI-D)|^2$. The sublevel estimate and the Gaussian density on each shell, summed over $j$, bound its conditional probability by
$$
 \min\{1,C\sigma^{-1}\varepsilon^{1/(2k)}ZU\}.
$$
First integrate $Z$ by concavity and independence. Then integrate the tail (2), splitting the resulting integral at $C_d/\lambda$ or at the truncation point if smaller. This gives (1).

## Removing the logarithm for a single source

Here $X=M_0/((s-a)^2+b^2)$ with $a+ib=D$, $b>0$ and $M_0$ independent of $s$. Only $q=M_0/c>0$ matters. The allowed squared denominator is between $q/(1+\varepsilon)$ and $q/(1-\varepsilon)$. If $q\le2b^2$, the allowed set has length at most $C b\sqrt\varepsilon$ by taking square roots. Since $\mathbb E b\le C_d/\lambda$, this case has the claimed bound. If $q>2b^2$, then $|s-a|\ge\sqrt{q/6}$ on the event, so the length is at most $C\varepsilon\sqrt q$. In any shell meeting the event, $\sqrt q\le C((j+1)\lambda+|a|)$. The conditional bound is therefore $\min(1,C\varepsilon(1+|a|/\lambda))$. Use (2) and $|a|\le 2d+|M|$ to get a bound $C_d\lambda^{-2}\varepsilon(1+\log(1/\varepsilon))$, which also suffices.

The one-source calculation exhibits the remaining possibility explicitly. Dividing by $\operatorname{Im}R_{xx}=b/((s-a)^2+b^2)$ removes the source random variable exactly. This leaves the random exterior, whose diffusion at fixed $\lambda$ is not settled by the estimate.

## Research record

[PC-2081](https://openrsi.foundation/openrsi-physics/commons/p/PC-002081/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy tests 108 source shifts and 48 cavity identities on a three-dimensional torus. It checks the cancellation under single-source normalization at three broadenings.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
