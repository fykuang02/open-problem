# All-sector support bounds for the second and third harmonics in the Haldane–Shastry ring

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-2165](https://openrsi.foundation/openrsi-physics/commons/p/PC-002165/). Related discussions include [#6485](https://github.com/OpenRSI-Foundation/physics-commons/issues/6485) · [#7153](https://github.com/OpenRSI-Foundation/physics-commons/issues/7153) · [#13638](https://github.com/OpenRSI-Foundation/physics-commons/issues/13638) · [#12197](https://github.com/OpenRSI-Foundation/physics-commons/issues/12197).

In units of $J(\pi/L)^2$, the longitudinal structure factor at harmonic $r=2,3$ ($r<L$) is supported on
$$
\{-r(L-r),-r(L-r)+2,\ldots,r(L-r)\}
$$
for **every** $L$ and all magnetization sectors. The same inclusion holds for any one-site matrix Fourier probe in the multicolor swap model in the normalization below. In the spin-half full trace, for $r=2$ all indicated lines occur, using the two-magnon positivity statement of [#13638](https://github.com/xiaohuang-6/pc-2165-haldane-shastry-higher-momenta/blob/6e755867127399a9b476e845e040885de5a9e183/proof.md) for $L\ge5$. At $L=4$ the one-magnon sector supplies the zero line and both endpoints. At $L=3$ use reflection of the first harmonic. For $r=3$ I assert only inclusion.

The requested first harmonic has been treated in [our earlier work](https://github.com/fykuang02/PC-10574/tree/v1) and [#7153](https://github.com/QingyunQian/OpenProblemHunter/blob/6048c89288100183a91ad06e5d37b25969557da1/problems/PC-002165-result/proof.md). The new step is to use a Möbius deformation as a constant-spectrum **matrix pencil** to prohibit consecutive frequency repeats. This avoids restricting the particle number.

## A polynomial identity on assignments

Write $n=L$. As in #7153 let $x_i$ be multiplication by the root assigned to particle $i$ on the $n!$ assignments of distinct nonzero values, and $K_{ij}$ interchange those assignments. First allow arbitrary distinct nonzero complex numbers. Define
$$
D_i=\sum_{j\ne i}\frac{x_j}{x_i-x_j}(K_{ij}-I),\qquad
Y_i=D_i+\sum_{j<i}K_{ij}.
$$
Then $D_1$ is annihilated by $p(u)=\prod_{j=0}^{n-1}(u-j)$.

Here are details ensuring the identity, rather than just constancy of traces. The $Y_i$ commute. To see this set $A_{ij}=\frac{x_j}{x_i-x_j}(K_{ij}-I)$. Then $A_{ij}+A_{ji}=I-K_{ij}$, and
$$
Y_i=(i-1)I+\sum_{j>i} A_{ij}-\sum_{j<i} A_{ji}.
$$
On any three ordered indices $a<b<c$,
$$[A_{ab},A_{ac}]+[A_{ab},A_{bc}]+[A_{ac},A_{bc}]=0.$$
This follows by expanding with $Kf(x)=f(Kx)K$ for each transposition. For instance, writing $u=x_b/(x_a-x_b),v=x_c/(x_a-x_c),w=x_c/(x_b-x_c)$, the three-cycle terms reduce to $uw=v(1+u+w)$ and the transposition terms cancel. The triple identity and disjoint commutation give the assertion.

The adjacent swap $s_i=K_{i,i+1}$ satisfies $s_iY_i=Y_{i+1}s_i-I$ and $s_iY_{i+1}=Y_i s_i+I$ by covariance of $D_i$, commuting with other $Y$'s. Thus the polynomial $\prod_i(u-Y_i)$ commutes with all label permutations, by grouping adjacent factors. It also commutes with $x_1$. Indeed $x_1D_1x_1^{-1}=D_1+\sum_{j>1}K_{1j}$, and in $x_1Y_ix_1^{-1}$ for $i>1$ just the summand $K_{i1}$ drops from the added sum. These are the same operators defined using the order $2,\ldots,n,1$, a permutation conjugate of the original family. It follows that the polynomial commutes with every coordinate multiplier. On the constant function its value is $p(u)$, since $D_i1=0$. Multiplying by coordinate polynomials spans all functions by interpolation. Thus $\prod_i(u-Y_i)=p(u)I$, and substituting $Y_1$ gives the identity.

## Selection by a pencil

Now use the $n$th roots of unity and write $X=x_1$, $D=D_1$, $d=(n-1)/2$. Here $D$ is Hermitian since the diagonal part is $dI$ and swapping the two assigned roots conjugates the off-diagonal coefficient. Denote its orthogonal spectral projections by $P_j$ at $0\le j<n$. The physical-root exchange identities of #7153 give
$$
 H_0=\sum_{i<j}\frac{-x_i x_j}{(x_i-x_j)^2}K_{ij},\qquad
 [H_0,D]=0,\qquad [H_0,X]=X(D-d).
$$
Indeed the subtracted diagonal in $D$ is constant at the roots. The physical spin Hamiltonian is $2H_0$ plus a scalar in the chosen units, after simultaneous coordinate and spin symmetrization.

Replace each assigned value $x$ by $x/(1-sx)$ for small complex $s$. The new $D_1$ is exactly $(I-sX)D$. It is annihilated by the same simple-root polynomial proved above. Thus its rank of the $j$-eigenspace is locally constant by the continuous polynomial spectral projectors. In the splitting $P_j\oplus (I-P_j)$ the second diagonal block of $jI-D+sXD$ is invertible for small $s$. The Schur complement vanishes identically by that constant nullity. Its first and second coefficients give, for $j>0$,
$$
P_j X P_j=0,\qquad
\sum_{k\ne j}\frac{k}{j-k}P_j X P_k X P_j=0 .
$$
The terms in the second identity are eigenoperators of $[H_0,\cdot]$ at the distinct frequencies $j+k-2d$. Hence **each** vanishes separately for $k>0$, $k\ne j$.

## Applying the selection

The evolution of $X^r$ is the $r$th power of the evolution of $X$. Each term
$$X P_{j_1}X P_{j_2}\cdots X P_{j_r}$$
has frequency $2\sum_i(j_i-d)$ for $2H_0$, with the claimed parity. For $r=2$ and $r=3$, if the labels are distinct their sum is at most that of the $r$ largest labels, giving the asserted upper endpoint. Any repeated positive label kills the term by the two identities above. Repeating zero already puts the sum below the bound. The unitary inversion of all assigned roots commutes with $H_0$ and maps $X^r$ to its adjoint, so the frequency set is symmetric.

By relabeling the same holds at each particle. Multiplication by a color matrix on its slot does not change any frequency. Summing over slots and restricting to the simultaneous-symmetry subspace gives the physical Fourier probe as in Section 1 of #7153. Taking a sector trace cannot add spectral lines. The proof does not justify excluding longer returns in the label sequence, which would be needed to apply the same distinctness argument at higher harmonics.

## Reproduction

Run **python -B -X utf8 check.py** with Python 3 and the standard library in this directory. See the [check](check.py), [output](check_output.txt) and [redacted research summary](log.md). The check covers selected steps only.
