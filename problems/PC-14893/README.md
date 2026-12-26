# PC-14893 · Cubic jellium just above a compatible particle number

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014893/) · [Muratov and Simon, Section 1](https://arxiv.org/pdf/2612.00414#page=2)

**Proposed answer.** The second alternative holds. Write $N=2n^3+k$ with $1\le k=o(n)$. For all sufficiently large $n$, **no minimizer lies in a fixed neighbourhood of BCC strain**, allowing arbitrary translations and rotations. In particular $k=1$ suffices. The proof below needs only local stability, with its own small rational certificate. Using the global Bravais theorem of [Muratov and Novaga, Theorem 1](https://arxiv.org/pdf/2610.29732#page=4), one can exclude *all* Bravais minimizers along these sequences. No classification of the other particle numbers, defect description or crystallization theorem on compatible boxes is claimed.

The mechanism depends on the **sign** of the change in particle number. The squared lengths of the three periods pulled back to BCC have a quantized sum. Just above a compatible size the next allowed sum costs order $n$ in total elastic energy. Adding $k$ independent points to a slightly expanded compatible crystal costs at most order $k$ relative to the same baseline.

## 1. The energy comparison

Use $-\Delta G_\Lambda=4\pi(\delta_0-1/\operatorname{vol}\Lambda)$ on a periodic cell with period lattice $\Lambda$, with integral zero. Define $R(\Lambda)$ as its regular part at the origin, subtracting $1/|x|$. Write
$$
 B=2^{1/3}\big(\mathbb Z^3\cup(\mathbb Z+1/2)^3\big),
 \qquad L=N^{1/3},\qquad Q=L\mathbb Z^3 .
$$
If $Q\subset\Lambda$, summing $G_Q$ over the cosets $\Lambda/Q$ gives $G_\Lambda$ by the Poisson equation and the mean. Hence the energy of these $p=[\Lambda:Q]$ points on the original torus, with the pair kernel $G_Q$, is
$$
 \frac p2\big[R(\Lambda)-R(Q)\big].
 \tag{1}
$$
This identity also applies when $p\ne N$. Put $F_N=N[R(B)-R(Q)]/2$, a comparison value that need not be attained.

Let $M=2n^3$ and $\sigma=(N/M)^{1/3}$. The lattice $\sigma B$ contains $Q$ and supplies $M$ points. Add $k$ independent uniform points on the torus. Their expected interaction with every old point and one another vanishes by the zero mean, with integrable singularities and almost surely no collisions. The original point energy in this construction uses $G_Q$ throughout. Since $R(\sigma B)=\sigma^{-1}R(B)$ and $R(Q)=L^{-1}R(\mathbb Z^3)$, (1) yields
$$
 \min E_N\ \le\ \frac M2[\sigma^{-1}R(B)-R(Q)]
 \ \le\ F_N+Ck .
 \tag{2}
$$
Indeed $|N-M/\sigma|\le 4k/3$. The minimum exists by compactness with infinite cost at collisions.

## 2. The integer obstruction

Take a periodic competitor $AB$ with $\det A=1$. Translations do not affect the energy. In the polar decomposition write $A=O\exp S$ with $S$ symmetric traceless and $O\in SO(3)$. Put $t=(N/2)^{1/3}$. The three vectors $t A^{-1}e_i$ belong to the conventional BCC set $2^{-1/3}B$, so
$$
 t^2\operatorname{tr}(e^{-2S})
 =\sum_i |t A^{-1}e_i|^2\in\tfrac14\mathbb Z .
 \tag{3}
$$
This is at least $3t^2$ by the determinant constraint. Concavity gives
$$
 3n^2<3t^2\le3n^2+k/n<3n^2+1/8
$$
eventually. Thus (3) is at least $3n^2+1/4$. On a fixed small ball in the Frobenius norm, Taylor's theorem and $\operatorname{tr}S=0$ give
$$
 C t^2\|S\|^2\ge t^2(\operatorname{tr}e^{-2S}-3)\ge1/8.
$$
By the local estimate proved below, $R(AB)-R(B)\ge c\|S\|^2$ on such a ball. By (1) the competitor costs at least $F_N+c' N/t^2\ge F_N+c''n$. This contradicts (2) for any minimizer. In particular, no sequence of affine maps approaching the rotation group can give minimizers on these boxes.

For the stronger Bravais exclusion, the global theorem cited above gives uniqueness of BCC up to rotation among all unit-covolume lattices minimizing $R$. Its normalization agrees with (4) below. A Bravais minimizer of the torus problem would by (1)–(2) satisfy $R(\Lambda)\le R(B)+O(k/N)$. Sublevel sets are compact modulo basis choices by Mahler compactness, since the first positive sum in (4) diverges as the shortest vector tends to zero. Thus any such sequence has a subsequence converging to a rotated BCC lattice. Choosing convergent bases would put it in the excluded ball. This last strengthening uses the cited computer-assisted global theorem.

## 3. Independent local bound

The local-minimum property is known. Here is a self-contained calculation of a positive quadratic bound to specify exactly what the arithmetic argument needs. For unit covolume, use the Ewald formula, equivalently [Muratov and Novaga, (12)](https://arxiv.org/pdf/2610.29732#page=4),
$$
 R(\Lambda)=-3+
 \sum_{p\in\Lambda\setminus\{0\}}\int_1^\infty t^{-1/2}e^{-\pi t|p|^2}\,dt
 +\sum_{p\in\Lambda^*\setminus\{0\}}\int_1^\infty e^{-\pi t|p|^2}\,dt .
 \tag{4}
$$
Indeed integrate the periodized Gaussian $t^{-1/2}\sum_p e^{-\pi t|x-p|^2}$ minus its mean $t^{-2}$ over $t>0$. By Poisson summation the nonzero Fourier coefficients integrate to $1/(\pi|q|^2)$. Below $t=1$ use the reciprocal sum and change $t$ to $1/t$. In the direct part subtract the singularity, contributing $-2$ from the omitted interval and $-1$ from the mean. Derivatives along bounded small strains are dominated by Gaussian tails.

The first derivative in traceless symmetric directions vanishes by signed permutations. The Hessian is diagonal between the diagonal and off-diagonal sectors and scalar on each with respect to Frobenius norm. Sign changes eliminate all cross terms involving distinct off-diagonal entries, and permutation invariance leaves only the sum of squares on traceless diagonals. Test
$$
 S_1=\operatorname{diag}(1,-1,0),\qquad S_2=e_1e_2^\top+e_2e_1^\top .
$$
For the second derivative of $R(e^{sS_i}B)$ at zero divided by four, write a direct lattice vector as $2^{-2/3}(x,y,z)$ with integer coordinates of equal parity, and a reciprocal one as $2^{-1/3}(x,y,z)$ with even sum. Put $j=x^2+y^2+z^2>0$, $b=x^2+y^2$, and $p=x^2-y^2$ or $2xy$ respectively for the two directions. Set $q=\pi/2^{4/3}$ in the direct sum and $q=\pi/2^{2/3}$ in the reciprocal sum. Each integrand is the weight in (4) times
$$
 q^2p^2t^2-qbt .
$$
The inverse strain on reciprocal vectors gives the same signs. In the direct integral use $t^{3/2}\ge 1+3(t-1)/2$ and $t^{1/2}\le1+(t-1)/2$. The following are a lower bound for the direct term and the exact reciprocal term, respectively:
$$
 \frac{e^{-qj}}j\left[p^2\left(q+\frac{3}{2j}\right)-b\left(1+\frac{1}{2qj}\right)\right],
 \qquad
 \frac{e^{-qj}}j\left[p^2\left(q+\frac2j+\frac{2}{qj^2}\right)-b\left(1+\frac1{qj}\right)\right].
$$
For $j\le16$ use outward intervals for $(q,e^{-q})$ of $[1.246,1.247]\times[.287,.288]$ and $[1.979,1.980]\times[.138,.139]$. Sum positive and negative parts with the appropriate endpoints. The direct plus reciprocal finite lower sums exceed $0.067$ and $0.565$ for $S_1,S_2$. The total negative loss from the rest is below $10^{-4}$ since each of the two sets has at most $27j^2$ points on shell $j$, each costing at most $2(3/10)^j$ in the negative part. The first omitted term of $108\sum_{j\ge17}j^2(3/10)^j$ and ratio bound $(3/10)(18/17)^2$ suffice. Positivity of both second derivatives proves the claimed local estimate.

[Exact certificate](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` with the Python standard library.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
