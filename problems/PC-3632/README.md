# PC-3632 · A certified exclusion ball around the XZ-deformed PXP chain

[Physics Commons PC-3632](https://openrsi.foundation/openrsi-physics/commons/p/PC-003632/) · Partial result

Use even periodic rings, blockade projector $P$, and $Z=+1$ on an excitation. Set

$$
H_*=H(-1/50)=P\sum_i X_i\left[1-\frac{Z_{i-2}+Z_{i+2}}{50}\right]P
$$

on the constrained space. A **projected span** of $r$ permits a completely arbitrary operator on $r$ consecutive sites before compression by $P$. A period-two sum allows different densities on even and odd translates, including uniform and staggered sums. Densities are fixed across sizes.

**Exclusion theorem.** Add any Hermitian period-two sum $V$ of projected span at most seven to $H_*$. Suppose its even and odd densities each have operator norm strictly below $1/4000$ before projection. Then on all sufficiently large even rings, a commuting period-two sum of projected span at most eight must belong to the linear span of the identity and $H_*+V$. In fact it is enough that the commutation holds on one sufficiently large even ring. No extra reality, reflection, excitation parity or single-flip assumption is imposed on $V$ or the charge.

In particular at a shifted coupling $h$, further terms with density norm at most $\epsilon$ are covered if $2|h+1/50|+\epsilon<1/4000$. This is a small rigorous open set in all the indicated directions. It gives no obstruction to an integrable parent with only longer independent charges, a different periodicity, general quasi-local tails, or couplings outside the ball.

## 1. The finite witness and its robustness

On the 16-site ring write $\|Q\|_2^2=\operatorname{Tr}(Q^\dagger Q)$ on the constrained space. Take a period-two additive $Q$ of projected span at most eight with $\operatorname{Tr}Q=\operatorname{Tr}(H_*Q)=0$. The exact certificate in Section 3 gives

$$
\|[H_*,Q]\|_2>\frac1{125}\|Q\|_2\qquad(Q\ne0).
$$

In the pure staggered sector the stronger constant is $7/25$. Here parity means conjugation by $(-1)^{\#\text{ excitations}}$. Translation eigenvalues $+1,-1$ remain unchanged under commutation with $H_*$, whereas parity reverses. Thus the images of the four sectors remain mutually orthogonal.

For **any** Hermitian change on this ring with $\|V\|_{\rm op}<1/250$, the first bound precludes a third linearly independent commuting operator in the indicated space, since a three-dimensional kernel would contain a nonzero $Q$ orthogonal to both $I,H_*$. Indeed $\|[V,Q]\|_2\le 2\|V\|_{\rm op}\|Q\|_2$. For the density bound in the theorem, $\|V\|_{\rm op}\le 16\max_j\|v_j\|_{\rm op}<1/250$. Both $I$ and $H_*+V$ belong to the space and are independent, as seen already on a vacuum to one-excitation matrix element. A pure staggered charge alone is excluded even for $\|V\|_{\rm op}<7/50$.

## 2. Why a single ring suffices

There are two separate issues in transferring the witness.

**Commutation descends.** Expand the commutator of two projected sums of widths seven and eight by relative displacement. Terms with disjoint supports separated by at least one site on both sides commute. They can share only diagonal tests of unchanged spectator occupations. For intersecting or adjacent supports the commutator is compression of a finite matrix on their union with, if necessary, a one-site spectator at a shared outer endpoint. To see this, sum over intermediate configurations in either product. Interior blockade tests are local to the union. At an outer endpoint touched by only one factor, the intermediate bit there agrees with the initial or final bit, so the corresponding outside test is automatic. A shared endpoint can use its outside neighbor as a diagonal control. The resulting width is at most 15. Adjacent disjoint intervals need no padding, overlap saves at least one site, and identical endpoints on both sides imply union width at most seven. The same local expansion applies at length 16, since no two such interacting intervals also touch across the opposite side of the ring.

For clarity, reduce any such additive operator of width $w$ to tensor words in $I,n=|1\rangle\langle1|,\sigma^+,\sigma^-$. Discard terms whose specified input or output already violates the blockade. Trim leading and trailing identities and collect translated copies separately for each starting parity. At even lengths $L>2w$ these words, summed over translates with fixed starting parity, are linearly independent apart from the scalar convention. In fact select the changed bits and the common occupied spectator bits of a word, setting all others empty. The corresponding matrix entry receives contributions only from words with those same changes and subsets of those spectators. Induct on the spectator count, beginning with the vacuum for diagonal entries. A nonempty specified set has unique anchoring since the gap around the back of the ring exceeds half its length, with the singleton case immediate. Thus if the operator vanishes on one such ring all collected coefficients vanish, including the scalar per cell. The same expression vanishes on the 16-ring, even though the width-15 words there need not be independent.

**Relations lift.** For charges of width eight or less use the basis below. Its independence on 16 sites follows from the positive matrices in Section 3. Consequently, the scalar-plus-Hamiltonian relation on 16 sites is an identity of additive coefficients. Scalar terms are counted per cell when extending to other sizes. Together these observations prove the theorem, for example at every even $L>30$.

## 3. Integer certificate

For each sign $\sigma=\pm1$ use the columns

$$
Q_{ab}= \sum_{j=0}^{15}\sigma^j P T^j
 (|a\rangle\langle b|\otimes I)T^{-j}P .
$$

Here $T$ translates by one site. In addition include the separate column $4I$ in the uniform even block. Both $a,b$ are internally allowed eight-bit words. Their first bits cannot both be zero. This is a spanning set together with the uniform scalar. Whenever the first factor is $|0\rangle\langle0|$, replace it by $I-n$, shorten the identity branch and translate it, then pad on the right by identities and expand. The nonscalar columns have zero vacuum diagonal. There are $55^2-34^2=1869$ columns for each sign before including the scalar.

Put $D=50H_*$. In the allowed bit basis each flippable site has matrix entry $52-2d$, where $d$ counts excitations at the two next-nearest sites. Use the following real integer arrays with columns indexed as above.

* $G$ is the Gram matrix of $Q_{ab}$ and $B$ that of $[D,Q_{ab}]$, each divided by 16.
* $s,e$ are the traces against $I,D$ divided respectively by 4 and 16. Thus the scalar column has $s=2207$, the dimension of the constrained ring. In the code the array `s` initially stores traces divided by 16 and `sl` applies the factor of four.

[The script](check.py) constructs each local matrix unit on all legal backgrounds. In a commutator with the unit on sites 0 through 7, only flips at $-2,\ldots,9$ enter. Each flip acts once on the output row and with opposite sign on the input column. For the Gram calculation canonicalize a pair of bit strings by the smallest joint cyclic representative and keep the sign of that shift. A pair of orbit length $\ell$ contributes squared norm divided by 16 equal to $16/\ell$, since each orbit member occurs $16/\ell$ times. For $\sigma=-1$ odd orbit lengths cancel instead. Accumulate coefficients before taking the weighted Gram.

With $a$ now denoting flip parity, the script certifies strict positive definiteness of the following blocks.

| Translation | $a$ | Size | Matrix |
|---|---|---:|---|
| uniform | 0 | 936 | $25B-4G+ss^T+ee^T$ |
| uniform | 1 | 934 | $25B-4G+ss^T+ee^T$ |
| staggered | 0 | 935 | $B-196G$ |
| staggered | 1 | 934 | $B-196G$ |

This proves column independence since a zero combination would give zero for every term of the quadratic form. On the orthogonal complement of $I,H_*$ the last two penalties vanish, giving the claimed bounds after dividing out the factor of 50 in $D$. The certificate includes the scalar column so the trace constraint permits arbitrary centering of the other columns.

For each matrix $M$, floating-point inverse Cholesky merely proposes an integer square matrix $X$ after rounding with scale $t=4{,}000{,}000$. The script tests with integer arithmetic

$$
4\sum_{ij} [(X^T M X-t^2 I)_{ij}]^2<t^4 .
$$

This bounds the operator-norm error by less than half $t^2$. Consequently $X^TMX$ is positive definite, forcing $X$ invertible and $M$ positive definite. The orbit sums are safe in signed 64-bit arithmetic. Each nonscalar column starts from at most 55 backgrounds contributing at most $24$ signed flips each of magnitude at most 52. Thus the absolute Gram contributions per entry, even including the factor 25, are bounded by $25\cdot16(55\cdot24\cdot52)^2$ for the commutator part, with the other terms smaller. The script checks intermediate bounds before the dense products and computes the final sum of squares with arbitrary-precision integers.

## Reproduction and relation to earlier work

Run `python -B -I -X utf8 check.py` with NumPy and SciPy and compare [the output](check_output.txt). The test uses no spectral fitting or spacing criterion. [Research log](log.md).

* [Khemani, Laumann and Chandran](https://arxiv.org/pdf/1807.02108) motivate proximity by statistics and dynamics. [Chandran et al.](https://arxiv.org/abs/2206.11528) give broader scar context.
* [Park and Lee](https://arxiv.org/abs/2403.02335) treat the undeformed model with unrestricted finite charge length. [Corcoran, de Leeuw and Pozsgay, Section 8.3](https://arxiv.org/pdf/2405.15848#page=34) already exclude the XZ direction by their integrability test and study other nearby short-range candidates.
* [Qingyun Qian, PC-1380, issue 7378](https://github.com/OpenRSI-Foundation/physics-commons/issues/7378) gives a parameter-continuum exclusion for real, reflection-symmetric, parity-odd, uniform projected-span-three parents with a bare flip and uniform charges through span seven. The present argument is local in coupling space. Its additional content is a certified commutator gap, a norm ball allowing arbitrary width-seven changes, and both uniform and staggered charges through width eight. [PC-2705, issue 7370](https://github.com/OpenRSI-Foundation/physics-commons/issues/7370) concerns a quasi-local deformation with an exact scar tower. A tower on one subspace does not in itself supply an independent local conservation law on the full constrained space.
