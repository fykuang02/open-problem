# Two rank obstructions to full Schmidt number in dimensions five and above

**[PC-13810](https://openrsi.foundation/openrsi-physics/commons/p/PC-013810/) · Partial result.** We exclude full Schmidt number for classes of states in arbitrary dimensions. The tests use one matrix reshaping and a singular-value tail. They apply in particular to PPT states and do not require partial-transpose invariance. A full-rank PPT entangled $5\times5$ example with maximal realignment rank passes the quantitative test.

## Result

Write a positive operator $\rho$ on $\mathbb C^d\otimes\mathbb C^d$ in blocks $R_{ij}$ on the second factor. Normalization is unnecessary. Define the real-linear map
$$
 G:\operatorname{Herm}(d)\to\operatorname{Herm}(d),\qquad
 G(X)=\operatorname{Tr}_A((X\otimes I)\rho),
$$
and let $D$ denote its restriction to the purely imaginary skew-symmetric Hermitian matrices, using the Hilbert–Schmidt scalar product on both real spaces. Its columns in an orthonormal input basis are $i(R_{ji}-R_{ij})/\sqrt2$, $i<j$. The rank of $G$ is the operator Schmidt rank of $\rho$, equivalently its realignment rank, by complexification. The rank of $D$ is the operator Schmidt rank of $\rho-\rho^{\Gamma_A}$, since the associated linear map is $X\mapsto G(X-X^T)$.

Let $m=2^k+1\le d$ with $k\ge1$, and let $s_j$ be the $j$-th decreasing singular value with zeros appended. Any one of the following is sufficient for $\operatorname{SN}(\rho)\le d-1$.
$$
s_{2m-3}(D)\le \lambda_{\min}(\rho)/\sqrt 2,\tag{A}
$$
$$
\operatorname{rank}G\le4m-5,\tag{B}
$$
$$
s_{4m-5}(G)\le\lambda_{\min}(\rho)/\sqrt 2 .\tag{C}
$$
In particular rank $D\le2m-4$ suffices even at a singular state. The tests may be applied after invertible local filters, including changes of basis. One can also swap the two parties. At $d=5$ any counterexample to the PPT conjecture must thus have realignment rank at least 16 and partial-transpose difference rank at least 7 **in operator Schmidt rank**, on either side after every invertible local filtering. Test (A) also constrains the seventh singular value when the state has full rank.

## 1. The compression and its tolerance

A separable compression to a two-plane on Alice's side suffices. To see this, factor $\rho=XX^\dagger$, let $P$ denote the local projection on the full tensor product and decompose $P\rho P=CC^\dagger$ into product columns. Pad $X$ or $C$ with zero columns. Since $PX$ and $C$ have the same row Gram matrix, there is a unitary $V$ with $PXV=C$. Every column of $XV$ has Schmidt rank at most $1+(d-2)$. This includes the case of zero compression. The argument also works with a nonorthogonal basis of the two-plane by undoing its invertible two-dimensional coordinate change.

First, every positive matrix
$$
 H=\begin{pmatrix}A&F\\F^\dagger&B\end{pmatrix}
$$
with $F=F^\dagger$ is separable. Add $\epsilon I$ to ensure invertibility, normalize the top diagonal block to $I$ by a congruence on Bob and write the resulting off-diagonal block as $C=C^\dagger$. The bottom block dominates $C^2$ by the Schur complement. With the bottom block replaced by $C^2$, the spectral decomposition of $C$ gives a sum of product matrices with first factor $(1,c)^T(1,c)$ for each real eigenvalue $c$. The excess bottom term is also separable. Use closedness to let $\epsilon$ decrease to zero.

For a general $F$, put $K=(F-F^\dagger)/(2i)$ and $Y=\left(\begin{smallmatrix}0&-i\\i&0\end{smallmatrix}\right)$. If $H\ge\lambda I$ and $2\|K\|_{\rm op}\le\lambda$, subtract the separable matrix
$$
 I\otimes |K|-Y\otimes K .
$$
It is separable by diagonalizing $K$, has norm at most $2\|K\|_{\rm op}$ and leaves a positive remainder with Hermitian off-diagonal. Consequently the original compression is separable. For an orthonormal basis $u,v$ of its plane let $T=i(uv^\dagger-vu^\dagger)/\sqrt2$. Then $G(T)=\sqrt2 K$. Thus $\|G(T)\|_{\rm HS}\le\lambda_{\min}(\rho)/\sqrt2$ suffices. Every traceless rank-two Hermitian matrix of Hilbert–Schmidt norm one has this form, by matching the two nonzero eigenvalues.

## 2. Real sections of odd degree

We use a standard elementary consequence of projective degree. If a complex projective variety of dimension $a$ defined over the reals has odd degree, any $a$ real linear equations have a common real point on it. For generic real equations the intersection consists of the degree number of distinct points, with non-real points paired by conjugation. For special equations take limits by compactness of real projective space. Generic real tuples are dense because the exceptional algebraic set of tuples is proper. Fewer equations can be padded.

For (A), inside the first $m$ coordinates consider the projective Grassmannian of two-planes in its Plücker embedding. Its dimension is $2m-4$ and its degree is the Catalan number $C_{m-2}$ by [Corollary 1.11 here](https://www.math.nagoya-u.ac.jp/~mukai/paper/inha.pdf#page=9). The degree is odd since $m-2=2^k-1$ and the two-adic valuation of $\binom{2(m-2)}{m-2}$ is $k$ by the factorial formula. Apply $2m-4$ equations of orthogonality to the leading right singular vectors of $D$, using the real-linear identification of a bivector $u\wedge v$ with $i(uv^T-vu^T)$. A real Plücker point gives a real two-plane and hence a normalized $T$ as in Section 1. Then $\|G(T)\|_{\rm HS}\le s_{2m-3}(D)$, proving (A).

For (B) and (C) use the rank-at-most-two determinantal variety inside the complexification of $\operatorname{Herm}(m)$. The real structure here is adjoint, so its real points have Hermitian representatives. The dimension is $4m-5$ projectively. Its degree is
$$
 \binom{2m-3}{m-2}\frac{\binom{2m-4}{m-2}}{m-1}
 =\binom{2m-3}{m-2} C_{m-2},
$$
the rank-two determinantal degree used in [Conca et al., Proposition 5.4 and its proof](https://arxiv.org/pdf/1312.0158#page=8). The binomial factor is odd by $2m-3=2^{k+1}-1$. Regard the Hermitian representatives as supported on the first $m$ coordinates of Alice.

Under (B) the equations $G(X)=0$ have rank at most $4m-5$ and admit such a nonzero $X$. If the Alice marginal is singular, the local support already proves the result. Otherwise $\operatorname{Tr}(\rho_A X)=0$ forces $X$ indefinite. An invertible change of basis on its support by congruence brings it to the skew form used in Section 1. Concretely, for eigenvalues $a,-b$ and corresponding orthonormal vectors $p,q$, take
$$
 u=(\sqrt a\,p+\sqrt b\,q)/\sqrt2,\qquad
 v=i(\sqrt a\,p-\sqrt b\,q)/\sqrt2 .
$$
Then $i(uv^\dagger-vu^\dagger)=X$. The two-plane compression in the basis $u,v$ has Hermitian off-diagonal.

For (C), impose instead tracelessness and orthogonality to the first $4m-6$ right singular vectors of $G$. A nonzero solution on the variety necessarily has rank two. Normalize it to unit Hilbert–Schmidt norm and use Section 1. This proves all three tests.

## 3. A rational full-rank family at the first remaining dimension

Write $E_{ij}=|i\rangle\langle j|$, $0\le i,j<5$. Let $\mathcal S$ be the 15 matrices $E_{ii}$ and $E_{ij}+E_{ji}$ for $i<j$. Let $A_1,\ldots,A_{10}$ be the $E_{ij}-E_{ji}$ in lexicographic order. On the first three coordinates of each party embed the [Tiles unextendible product basis](https://arxiv.org/pdf/quant-ph/9808030#page=1), with projector $P$ onto those five orthogonal products and $J$ the embedded $3\times3$ identity on both parties together. Define
$$
 \rho_b=J-P+10^{-10}\left(30I_{25}+
 \sum_{S\in\mathcal S} S\otimes S+
 \sum_{\ell=1}^{10} b_\ell A_\ell\otimes A_\ell\right),
$$
where the first six weights are one and the other four are all $b=0$ or $b=1/100$. The product terms have norm one and retain that norm after partial transpose. Since $J-P$ is positive and invariant under either partial transpose, both $\rho_b$ and $\rho_b^{\Gamma_A}$ dominate $5\cdot10^{-10} I$. The squared singular values of $D$ are $4\cdot10^{-20} b_\ell^2$ by orthogonality. Thus (A) applies for both choices. The ranks of $G$ are respectively 21 and 25 as checked with rational elimination.

Both examples are entangled. For the five normalized local Tiles vectors on either side, every triple has sum of projectors with determinant at least $1/6$ on the three-space, by the ten exact tests in [check.py](check.py). Its trace is three, so the smallest eigenvalue is at least $1/54$ by bounding the product of the other two by nine. For any unit vector in that space at least three of the five squared overlaps are at least $1/162$. The two sets of three indices intersect. Consequently $W=P-J/26244$ is nonnegative on all product vectors by local projection and homogeneity. The exact trace $\operatorname{Tr}(W\rho_b)$ is negative in both cases. Divide by the trace of $\rho_b$ for normalized states.

## Scope and checks

[Huber et al.](https://arxiv.org/abs/1802.04975) rule out maximal Schmidt number under partial-transpose invariance. The one-plane strategy also appears in [the two-ququart proof](https://arxiv.org/pdf/2612.11228) and [the lifting approach](https://arxiv.org/pdf/2612.24949). These recent works settle $d=4$. Here the odd-degree argument and singular tails allow partial-transpose asymmetry in higher dimensions, including the $5\times5$ examples. They give no conclusion for a generic state failing all three sufficient tests.

The project supplies no checking program. Run `python -I -B check.py` with SymPy. [Recorded output](output.txt) checks the examples and degrees. [Research log](log.md).
