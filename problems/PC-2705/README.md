# A finite-range obstruction for the reversible Néel tower

**Partial result for [PC-2705](https://openrsi.foundation/openrsi-physics/commons/p/PC-002705/).** [The reversible construction #7370](https://github.com/OpenRSI-Foundation/physics-commons/issues/7370) gives an exact exponentially local deformation of PXP. Does the same tower admit finite-range replacement? Even its midpoint cannot be reached with nonvanishing global fidelity in bounded time at fixed range, uniformly bounded local strength and increasing volume. This holds for arbitrary spatially varying, time-dependent Hamiltonians on the spin chain. I also bound the growth of the necessary range and give a sufficient truncation scale.

## Statement

Let $N=2m$ on a ring. Start in the Néel product with sublattice $A$ excited. Denote by $\psi$ the midpoint between the two Néel endpoints on the exact tower of the [reversible prescription](https://github.com/QingyunQian/OpenProblemHunter/blob/f9a5fd8c3c2104090384e31d24650061613bf3e8/problems/PC-002705-result/proof.md), namely time $\pi/(2\sqrt 2)$ under $H=\sqrt2 S^x$. The conclusions also hold for arbitrary phases in the configuration basis if only the target probabilities are kept. Let $\phi$ come from the initial product by evolution for time at most $T_0$ under $\sum_X h_X(t)$ with

$$
\operatorname{diam}X\le R,\qquad \sup_{i,t}\sum_{X\ni i}|X|\,\|h_X(t)\|\le J.
$$

Use physical site distances. $T_0,J$ are independent of $N$. For fixed $R$, $|\langle\phi|\psi\rangle|^2=O(1/N)$. Even for growing $R$ the fidelity tends to zero if

$$
\limsup_{N\to\infty}\frac{R}{\log\log N}<\frac1{\log 9}.
$$

Here and below logarithms are natural. Conversely the reversible generator truncated to diameter $O(\log N)$ suffices for fidelity tending to one along the entire fixed-time arc. No optimality between the two scales is claimed.

## Classical distribution at the midpoint

Use the partial order $A<B$ on neighboring sites. An ideal $I$ is a set of flipped sites. Write $e(U)$ for the number of linear extensions on the induced subset and $V$ for all sites. The rank $k$ tower state has probability $e(I)e(V\setminus I)/e(V)$ on each ideal of size $k$. This is the prefix law of a uniform linear extension. At the midpoint the spin rotation supplies the binomial rank law with parameter $1/2$.

Equivalently assign each site an independent uniform time in $[0,1]$, condition on every order constraint, and flip all times at most $1/2$. Indeed the sorted list is independent of its ordering permutation. For the $A$ times $u_i$, integrating out the intervening $B$ times gives density proportional to

$$
\prod_{i=1}^m K(u_i,u_{i+1}),\qquad K(u,v)=1-\max(u,v).
$$

With $u_{m+1}=u_1$, the normalizer is $\operatorname{Tr}K^m$. The measured excitation on $A$ is $P_i=f(u_i)$, $f(u)=\mathbf1_{u>1/2}$.

The normalized eigenfunctions are $v_j(u)=\sqrt2\cos((j+1/2)\pi u)$ with eigenvalues $\lambda_j=4/(\pi^2(2j+1)^2)$ for $j\ge0$. This follows by differentiating twice with Neumann condition at zero and Dirichlet condition at one. Set $L=K/\lambda_0$, $\Pi=|v_0\rangle\langle v_0|$. For integers $l\ge1$,

$$
\|L^l-\Pi\|_1=\sum_{j\ge1}(2j+1)^{-2l}\le C 9^{-l}.
$$

Multiplication by $f$ has norm one. In $\operatorname{Tr}(fL^dfL^{m-d})/\operatorname{Tr}L^m$, replace the longer link by $\Pi$ and subtract the squared one-point function $p_m^2$ where $p_m=\langle P_i\rangle_\psi$. For $1\le d\le m/2$ this gives

$$
\operatorname{Cov}_\psi(P_i,P_{i+d})
=\sum_{j\ge1}|\langle v_0,fv_j\rangle|^2(2j+1)^{-2d}+O(9^{-(m-d)}).
$$

In particular $\langle v_0,fv_1\rangle=-1/\pi$. For $d=o(m)$ the covariance is at least $9^{-d}/(2\pi^2)$ for sufficiently large rings. Also, bounded products of at most two such variables in each of two disjoint blocks with both intervening link lengths at least $l\ge1$ have covariance $O(9^{-l})$. Insert $\Pi$ on the two links to factor the trace, bounding each replacement in trace norm. This holds as well for factors $P_i-p_m$, by the same contraction bound.

## Finite-time product dynamics

For any fixed $a>0$, an evolved one-site observable of norm at most one has a norm-one-or-less approximation in its radius $l$ ball with error

$$
C_a\exp[-al+C J T_0 e^{aR}].
$$

This form of [Lieb–Robinson localization](https://arxiv.org/abs/quant-ph/0603121) follows by iterating the commutator inequality: the $n$-step sum over interacting paths, counting the next intersection site, costs at most $(2J T_0)^n/n!$, and a path to $y$ must have $nR\ge\mathrm{dist}(i,y)$. Weight by $e^{a(nR-\mathrm{dist}(i,y))}$ and sum over $n$. Twirl over each exterior site, bounding the change by the corresponding commutator and summing the geometric tail. This uses the full tensor product of the physical spins, including when local projectors implement blockade.

Thus $\operatorname{Cov}_\phi(P_i,P_{i+d})$ is at most $C_a\exp[-a(d-1)+CJT_0e^{aR}]$ in absolute value by taking disjoint radius $d-1$ balls and using initial product structure. Choose $a>\log9$. At fixed range choose a sufficiently large **constant** $d$. In the growing case choose $a$ close enough to $\log9$ that $e^{aR}=o(\log m)$, and take $d=\lfloor b\log m\rfloor$, $0<b<1/(2\log 9)$. In both cases for large $m$ the finite-time covariance has magnitude at most $s/4$, where $s=9^{-d}/(2\pi^2)$.

## Distinguishing the two states

Spatial variations in the one-point functions cannot hide the discrepancy. Write $e_i=\langle P_i\rangle_\phi-p_m$.

- If $m^{-1}\sum_i |e_i|>s/4$, the mean of $\operatorname{sign}(e_i)(P_i-p_m)$ averaged over $i$ differs by at least $s/4$ between the two states.
- Otherwise average $(P_i-p_m)(P_{i+d}-p_m)$. Its target mean is at least $s$, and its mean in $\phi$ is at most $s/4+m^{-1}\sum_i |e_i|\le s/2$.

Both spatial averages have variance $O((d+1+e^{aR})/m)$ in either state. For each starting index, charge overlapping intervals and separations within $O(d+1+e^{aR})$ in full. Beyond this use the trace bound above for the target. In $\phi$, approximate all evolved factors on balls of radius the shorter intervening gap in sublattice steps minus one. Supports of the two products are now disjoint, and beyond a sufficiently large multiple of $1+e^{aR}$ the error sums geometrically. Bounded deterministic coefficients do not affect these estimates.

Measure the selected average and split at the midpoint of its two means. By Chebyshev the two error probabilities are each $O((d+1+e^{aR})/(ms^2))$. Splitting the overlap into these two events and applying Cauchy–Schwarz bounds squared fidelity by twice their sum. This proves both assertions. In particular no uniformly bounded fixed-range Hamiltonian can realize this same ladder and coherent rotation at the stated speed for all system sizes.

## Sufficient truncation

The reversible prescription uses an amplitude $\sqrt{z_r z_s/z_{r+s}}$ with $z_j=\sum_{k\ge0}(2k+1)^{-2j}$ and $z_\infty=1$. Here $r,s$ count same-sublattice steps to gaps in either direction. Search only $l$ steps, replacing unresolved distances by infinity. Since $z_j-1=O(9^{-j})$, this changes each controlled flip by $O(9^{-l})$ in norm, at diameter at most $4l+2$. Successive increments have the same exponential bound so the weighted local strength in the statement stays bounded (sum the norm times a quadratic polynomial in $l$). The global vector error is $O(T_0 N9^{-l})$ by Duhamel. Taking $l=\lceil(1+\epsilon)\log N/\log9\rceil$ suffices.

The original [broken-algebra question](https://arxiv.org/abs/2001.08232) allows different exact towers. The obstruction here concerns the specific reversible tower, and does not exclude endpoint transfer via a different path or prove convergence of an optimization rule. [#7975](https://github.com/OpenRSI-Foundation/physics-commons/issues/7975) concerns local conserved charges in another deformation. The argument here uses probabilities of the evolving state. The [check](check.py) compares exact prefix counts with the transfer calculation.
