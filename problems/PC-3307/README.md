# An isotropy test for spin-transfer laws built from independent scalar currents

[PC-3307](https://openrsi.foundation/openrsi-physics/commons/p/PC-003307/) · Partial result

## Scope

The spin current in [the review, equations (11)–(12)](https://arxiv.org/pdf/2305.15463) is vector-valued. The decoupled scalar calculation of [De Nardis, Gopalakrishnan and Vasseur](https://arxiv.org/pdf/2212.03696) gives a difference of independent stationary KPZ currents for one component. I ask when a reduction to independent scalar currents can hold for a common set of vector modes. The distinction between a common linear map and a separate reduction after choosing an axis is essential.

* If the normalized vector current is approximated by a deterministic linear superposition of independent copies of one non-Gaussian scalar law with an exponential moment, and all projections tend to the same law, the limiting law is standard normal. Its excess kurtosis is zero. This allows arbitrarily many channels, unequal strengths, arbitrary signs and an independent Gaussian background.
* At fourth order alone, a nonzero isotropic fourth cumulant requires at least six scalar channels. With identity covariance and no Gaussian background the absolute excess is at least $9/(5N)$ times the absolute scalar excess for $N$ channels. The constant is attained for six lines.
* A separate axis-by-axis independent-pair ansatz with a common scalar partner has a different exact consistency test, log-concavity of the one-channel density. There is no general Gaussian conclusion in this class.

These results restrict candidate explanations of a KPZ two-point function. The nonlinear vector equations need not decouple. No dynamical assumption on their late-time fixed point is proved here.

## 1. Why isotropic projections are the microscopic test

Use two projective measurements at infinite temperature on a finite open chain. Let $Q$ denote the change of $S^z$ on the right half and $U$ the evolution. Regard $U$ as a unit vector in the normalized Hilbert–Schmidt space. Rotations on the right by conjugation form a unitary representation with integer spins, since the central element acts trivially. Its $z$-weight distribution in this vector is the transfer distribution, by the matrix elements of $U$ in the measurement basis.

The vector $U$ is invariant under simultaneous left and right conjugations by a common spin rotation. Tracing out the left operator space leaves an invariant state on the right. Write $w_j$ for its total weight in spin $j$, including all multiplicities. By Schur's lemma,
$$
 p_m=\mathbb P(Q=m)=\sum_{j\ge|m|}\frac{w_j}{2j+1},
 \qquad w_j=(2j+1)(p_j-p_{j+1}).
$$
In particular the probabilities are symmetric and unimodal. With $C=j(j+1)$ as a random variable of law $w$, elementary power sums yield
$$
 v=\mathbb E Q^2=\mathbb E C/3,\quad
 \mathbb E Q^4=\mathbb E[C(3C-1)]/15,\quad
 \gamma_4=\frac95\frac{\operatorname{Var}C}{(\mathbb E C)^2}-\frac65-\frac1{5v}. \tag{1}
$$
For instance zero limiting excess at diverging variance requires relative Casimir variance tending to $2/3$. This supplies a sector test for tensor-network calculations.

One can use these identities in the thermodynamic order of limits. For a finite-range Hamiltonian the generating function is a tracial expectation of a relative evolution with the crossing bond twisted by $e^{zS^z_R}$. All other bonds are unchanged. In the untwisted interaction picture the perturbation has norm bounded independently of length on each compact complex $z$ set. Its time-ordered series converges absolutely, bounded by an exponential in time. Each finite-order term converges by finite-range locality applied to the local twisted bond, then the series does by domination. This gives convergence of generating functions and their derivatives at fixed time. The sector formula alternatively passes to the limit by tightness from its second moment.

There is an exact classical interpolation. Spread each atom $m$ uniformly on $[m-1/2,m+1/2]$. Conditional on $j$, the result is uniform on $[-j-1/2,j+1/2]$, precisely the projection of a uniform three-dimensional sphere of radius $j+1/2$. For $v\to\infty$ the interpolation error normalized by $\sqrt v$ tends to zero deterministically. The radius divided by $\sqrt v$ is tight, since its square has mean $3+1/(4v)$. Thus any limiting normalized transfer law can be tested as a projection of a rotation-invariant vector. There is no assumption of simultaneous projective measurements of incompatible spin components. In a classical isotropic chain the vector already exists.

## 2. The all-orders obstruction

Let $X$ be a fixed centered real random variable of unit variance with $\mathbb E e^{c|X|}<\infty$ for some $c>0$. For a sequence of observation times suppose the candidate vector after normalization is
$$
 Y_n=G_n+\sum_i a_{ni} X_{ni},\quad
 \operatorname{Cov}G_n+\sum_i a_{ni}a_{ni}^\top=I_3 .
$$
Here $G_n$ is centered Gaussian, the $X_{ni}$ are copies of $X$, all independent within a row, and the loadings $a_{ni}$ are deterministic real three-vectors. An infinite sum is taken in mean square. Suppose all unit projections converge in distribution to one common law. The same conclusions apply to a microscopic approximation with negligible errors in probability for the weak limit, and negligible fourth-norm errors for the kurtosis.

If $X$ is Gaussian there is nothing to prove. Otherwise $X$ has nonzero even cumulants of unbounded orders. Indeed the cumulant generating function of $X-X'$ for an independent copy would otherwise be a polynomial near zero. By analyticity on a strip its characteristic function would be the exponential of a polynomial everywhere. [Marcinkiewicz's theorem](https://arxiv.org/abs/2107.08469) makes that difference Gaussian, and Cramér's decomposition theorem then makes $X$ Gaussian.

Each $|a_{ni}|\le1$ and their squared lengths sum to at most three. Since $\log\mathbb E e^{sX}=O(s^2)$ uniformly near zero, the projections have a common two-sided exponential moment. The conclusion for infinite sums follows by Fatou. Thus moments of every fixed order converge and the cumulants are additive, including for each countable row by the same bound.

Order loadings by decreasing length and pad by zeros. On any subsequence extract pointwise limits $a_i$ by diagonal compactness. For $p>2$ the sum of $p$th powers beyond index $m$ is uniformly at most $3(3/(m+1))^{(p-2)/2}$. Consequently for every even $p>2$ with $\kappa_p(X)\ne0$,
$$
 \sum_i |a_i\cdot e|^p
$$
is constant over the unit sphere, by equality of projection cumulants. Taking roots and sending $p$ through the unbounded sequence shows that $\max_i |a_i\cdot e|$ is constant. If $a_1\ne0$, its value at $e=a_1/|a_1|$ is $|a_1|$. Only finitely many vectors can have that length, and their parallel directions cannot cover the sphere. This contradiction forces $a_1=0$. By the subsequence argument $\max_i|a_{ni}|\to0$.

The uniform small-argument expansion of the scalar characteristic function now gives the Gaussian limit. The log characteristic error at a fixed argument is bounded by a constant times $\sum_i|a_{ni}|^3$, which vanishes. In particular the connected fourth moment vanishes. The proof permits matching any chosen two-point shape separately. It rules out a common linear independent-channel mechanism retaining a nonzero standardized fourth cumulant, of either sign.

## 3. Finite-order version and sharp example

For a single row assume projection fourth cumulants are equal and nonzero. Remove the row index. Then $\sum_i(a_i\cdot e)^4=c|e|^4$ with $c>0$. Averaging on the sphere gives $c=\sum_i|a_i|^4/5$. Polarizing shows that for every real symmetric $3\times3$ matrix $M$,
$$
 \sum_i(a_i^\top M a_i)^2
 =\frac c3\left[(\operatorname{tr}M)^2+2\operatorname{tr}(M^2)\right].
$$
The right side has rank six as a quadratic form. At least six channels are necessary. Without the Gaussian part, $\sum_i |a_i|^2=3$, so Cauchy–Schwarz gives $c\ge9/(5N)$ and excess $c\,\kappa_4(X)$. For example a positive scalar excess cannot yield a negative one.

Let $\varphi=(1+\sqrt5)/2$. Use the cyclic shifts of $(0,1,\pm\varphi)/\sqrt{2(1+\varphi^2)}$. Their covariance sum is $I_3$. Expanding fourth powers, the $e_1^4$ coefficient is $2(1+\varphi^4)/[4(1+\varphi^2)^2]=3/10$, and the $e_1^2 e_2^2$ coefficient is twice this. All odd powers cancel. This attains the bound. The sixth-power sum is $1/10$ on a coordinate axis and $13/100$ on one of the six directions. For symmetry through odd orders one may use symmetric scalar inputs or pair opposite directions.

## 4. What changes if the scalar decomposition depends on the axis?

Let $H$ be a scalar, $V$ an isotropic three-vector jointly invariant with $H$. Ask that $H+e\cdot V,H-e\cdot V$ be independent with a common strictly positive smooth density $f$ for every unit $e$. The joint density of $(H,e\cdot V)$ must be $g(h,x)=2f(h+x)f(h-x)$. For fixed $h$ it must be nonincreasing on $x>0$ because of the uniform-projection representation. Equivalently $(\log f)'(h+x)\le(\log f)'(h-x)$ for all such $h,x$, exactly log-concavity.

Conversely, if $f$ is log-concave, use the joint density $-2r\partial_r g(h,r)$ on $(h,r)$ for $r>0$ and independent uniform direction for $V$ at radius $r$. Integration by parts normalizes this measure and its projection has joint density $g$. Thus the criterion is exact. For unit-variance $f$, the normalized projection has the difference law $(X-X')/\sqrt2$ and excess $\kappa_4(X)/2$. Existence of such an equal-time coupling alone says nothing about the dynamics at several times.

## Limits and reproduction

The scalar pair prediction already appears in the 2023 work cited above. The new restrictions concern its possible vector realization. These tests do not decide whether the nonlinear pair of fields itself gives KPZ scaling or what limiting excess the microscopic system actually selects. Finite-time evidence and more recent hydrodynamic calculations are discussed in [arXiv:2409.14442](https://arxiv.org/pdf/2409.14442) and [arXiv:2611.33274](https://arxiv.org/pdf/2611.33274).

Run `python -I -B check.py` with NumPy and SciPy. The [output](output.txt) checks the sector formulas on open XXX chains and the fourth- and sixth-order tensors. [Log](log.md).
