# PC-3774 · The negative spectrum of the shortest-distance reflection matrix

**Lean supplement.** See the [proved components and remaining hypotheses](../../research-notes/chains-20261231/lean/README.md) and [comparison with the full question](../../research-notes/chains-20261231/lean/SCOPE.md). The full task remains open here.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

Analytical research note. No Lean verification is claimed.

Partial method result for [PC-3774](https://openrsi.foundation/openrsi-physics/commons/p/PC-003774/). The [upper bound on the shortest-distance ring](https://openrsi.foundation/openrsi-physics/commons/r/PCR-5214/) and [conditional lower bound for a positive reflection matrix](https://openrsi.foundation/openrsi-physics/commons/r/PCR-7084/) leave a mismatch. This note quantifies the failure of the latter hypothesis for the actual pure power on the ring.

Let $L=2m$ and $0<\alpha\le1$. With $0\le i,j<m$ set
$$F_{ij}=\min(i+j+1,2m-i-j-1)^{-\alpha}.$$
Write $\nu_k$ for the $k$th largest magnitude among negative eigenvalues, padded with zeros. For all sufficiently large $m$,
$$
 c_\alpha m^{1-\alpha}/k^2\le \nu_k\le C_\alpha m^{1-\alpha}/k^2,\qquad
 1\le k\le\lfloor m/32\rfloor.
$$
The upper bound holds at all indices. In particular any additive repair to positive semidefiniteness needs rank at least $\lfloor m/32\rfloor$ and operator norm of order at least $m^{1-\alpha}$, which stays bounded away from zero even at the endpoint. This rules out a low-rank or vanishing-norm correction of the reflection hypothesis. It is not a bound on the splitting itself.

## Lower bound

Let $J$ reverse the $m$ coordinates. $FJ$ is Toeplitz with kernel $g(h)=(m-|h|)^{-\alpha}$. On a centered block of length $p\in[m/8,m/8+2]$ of the same parity as $m$, use zero-sum even vectors $v$ supported there. In block coordinates $1\le i\le p$, put $v_i=u_i-u_{i-1}$ with $u_0=u_p=0$ and $u_{p-i}=-u_i$. Then $Jv=v$ and twice summing by parts gives
$$ v^\top Fv=-\sum_{i,j=1}^{p-1}u_i u_j\,\Delta^2g(i-j),\qquad
 \Delta^2 g(h)=g(h+1)-2g(h)+g(h-1). $$
The diagonal is at least $2\alpha m^{-1-\alpha}$. The off-diagonal absolute row sum is bounded by
$p\alpha(1+\alpha)(m-p)^{-2-\alpha}\le\alpha m^{-1-\alpha}$
for large $m$, by the second-derivative bound on the positive half line. Thus $-v^\top Fv\ge\alpha m^{-1-\alpha}\|u\|^2$. Use the span of the first $k$ even-index sine modes $\sin(2\pi j i/p)$, $1\le j\le k$, for $u$. Their differences satisfy $\|v\|\le (2\pi k/p)\|u\|$. The variational principle gives the stated lower estimate.

## Upper bound

The matrix
$$ P_{ij}=(i+j+1)^{-\alpha}+(2m-i-j-1)^{-\alpha} $$
is positive semidefinite, by the Laplace representation of the powers and reversal. Then $F=P-KJ$ with Toeplitz $K_{ij}=(m+|i-j|)^{-\alpha}$. The first eigenvalue magnitude of $K$ is at most $m^{1-\alpha}$. For $k\ge2$ divide the coordinate interval into $k-1$ consecutive intervals as equal as possible and restrict to vectors of sum zero on each. This subspace is reversal invariant if lengths are symmetric, which is unnecessary. The cumulative sum $u$ of $v$ returns to zero at each boundary and satisfies $\|u\|\le\lceil m/(k-1)\rceil\|v\|$. The cumulative sum of $Jv$ has the same norm by reversal and total sum zero. Apply the preceding summation by parts bilinearly to $v^\top KJv$. The absolute row sums of the second differences of $(m+|h|)^{-\alpha}$ are $O_\alpha(m^{-1-\alpha})$ by the diagonal first-difference and off-diagonal second-derivative estimates. This gives the required upper bound on the codimension $k-1$ subspace by min–max.

Run `python -I -B check.py` for a numerical check of the identity and a sample of scaled eigenvalues. No finite-size extrapolation is used in the proof.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
