# Exponential accuracy through the last cross-scar level for growing interaction order

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-3781](https://openrsi.foundation/openrsi-physics/commons/p/PC-003781/).

Let $L$ be the side length. Retain the question's exact eigenvectors, uniform interaction norm $J$ and exponential diameter weight with parameter $\mu>0$. Suppose additionally every term acts on at most $K$ sites, with

$$
K\le c_\mu L^{3/2}/\sqrt{\log L}.
$$

For sufficiently small fixed $c_\mu>0$, the maximum error from $E_0+p(E_1-E_0)$ over **all** nonempty levels is at most $J\exp(-a_\mu L)$ for some $a_\mu>0$ and all sufficiently large $L$.

## Polynomial identity without a norm loss

Write $Q$ for the sum of the five-spin raising monomials and $W_p=Q^p|0\rangle/p!$. Consider the vector polynomial

$$
e^{-zQ} H e^{zQ}|0\rangle.
$$

For a term on $X$, the raising monomials disjoint from $X$ commute through and cancel. On either side the remaining product of more than $|X|$ monomials vanishes, since each hits $X$ and repeated raising at any site is zero. The total degree is thus at most $2K$, irrespective of $L$ or of the spatial extent of the terms. No coefficient estimate on a normalized state is required.

The coefficient at $p$ within the tower is also

$$
W_p \sum_{j=0}^p (-1)^{p-j}{p\choose j} E_j .
$$

The nonempty levels form an interval by tile deletion. Hence the energies there agree with a real polynomial of degree at most $2K$ by Newton interpolation. The same holds for the affine-subtracted errors $P(p)$ when $K\ge1$. Scalar-only interactions are immediate.

## Controlling growth beyond the sampled interval

Use the interior theorem of [#7460](https://github.com/OpenRSI-Foundation/physics-commons/issues/7460) with constants $C,b>0$ depending on $\mu$. In its notation take

$$
M=\lfloor(L^2-C L\log L)/5\rfloor .
$$

For large $L$ every $p=0,\ldots,M$ occurs. Centers of one most frequent color $x+2y\bmod 5$ on the interior square with one layer discarded yield at least $(L-2)^2/5$ disjoint crosses with no wrap-around conflicts. The theorem gives $|P(p)|\le Je^{-bL}$ there. I rely on its analytical interior bound, whose proof uses two isolated crosses after local repacking; extrapolation makes no assumption on packings above $M$.

With $d=2K\le M$, the Coppersmith–Rivlin inequality on $M+1$ equally spaced sites gives the supremum on the continuous interval $[0,M]$ bounded by $A\exp(Bd^2/M)J e^{-bL}$ for absolute constants. Outside that interval, the additional factor up to $L^2/5$ is at most

$$
T_d(1+2u)\le\exp(2d\sqrt{u}),\qquad u=(L^2/5-M)/M.
$$

Indeed the Chebyshev extremal inequality follows by subtracting the normalized polynomial from a multiple of $T_d$ agreeing at the proposed exterior point. If the multiplier exceeded one in absolute value, alternating signs at the $d+1$ extrema would force $d$ internal roots besides the external one. Use $\cosh y\ge1+y^2/2$.

Here $d^2/M=O(c_\mu^2 L/\log L)$ and $d\sqrt u=O_\mu(c_\mu L)$. First choose $c_\mu$ small enough to spend at most $bL/4$ on the latter exponent, then take $L$ large to spend at most another $bL/4$ on the interval inequality. This proves the assertion with $a_\mu=b/2$. Controlling the degree by spatial diameter squared would lose the result for unrestricted dense supports.

## Prior work and scope

[#7460](https://github.com/OpenRSI-Foundation/physics-commons/issues/7460) supplies the interior result for all terms in the question. It leaves O(L log L) top levels uncontrolled. I use that proof as an input and cover these levels under a separate growing-order hypothesis.

[O'Dea et al.](https://arxiv.org/abs/2601.14206), Corollary 2, give the strict locality result. The interval extrapolation uses the [Coppersmith–Rivlin theorem](https://doi.org/10.1137/0523054) on equally spaced samples.

The estimate uses a hard bound on the number of sites acted on by one term. The original diameter norm permits terms larger than this. I do not remove that restriction or claim a full solution.

## Reproduce

Run `python -B -X utf8 check.py` with Python 3 (standard library). Compare with [check_output.txt](check_output.txt). The check compares lowering and raising paths for a hopping term on a small torus and tests the conjugation cutoff without assuming it preserves the tower.
