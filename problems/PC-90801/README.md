# Exact onset of the cylinder shift of the four-by-four Hubbard pair ratio

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90801](https://openrsi.foundation/openrsi-physics/commons/p/PC-090801/). Related threads include [#4415](https://github.com/OpenRSI-Foundation/physics-commons/issues/4415) · [#7381](https://github.com/OpenRSI-Foundation/physics-commons/issues/7381).

## Scope and results

This is a companion high-temperature calculation. [Qingyun Qian, #7381](https://github.com/QingyunQian/OpenProblemHunter/blob/03183464aae8466e8d119e29387acc0ca4d29a06/problems/PC-090801-hubbard-4x4-pdw-ratio/proof.md) already reports all 48 points requested in [#4415](https://github.com/wjw12/openrsi-hubbard-4x4-pdw-ratio/blob/57b9b62fec3b565a7150e3bab231fc05d3b590a6/README.md), and §8.1 gives the infinite-temperature identity. I work away from those points, using an integer trace method instead of thermal typicality. I make no new decision on the requested temperature grid.

In the card's canonical $N_\uparrow=N_\downarrow=n$ sectors at $U=8,t=1$, write
$$
 R=1+a\beta^2+b\beta^3+O(\beta^4).
$$
The following entries are exact.

| $n$ | $t'$ | lattice | $a$ | $b$ |
|---|---|---|---|---|
| 7 | $-1/5$ | torus | $-46008/40625$ | $-36086736/66015625$ |
| 7 | $-1/5$ | cylinder | $-45156/40625$ | $-44807352/66015625$ |
| 7 | $1/5$ | torus | $-46008/40625$ | $-101126736/66015625$ |
| 7 | $1/5$ | cylinder | $-45156/40625$ | $-93587352/66015625$ |
| 8 | 0 | both | $-256/225$ | $-776704/658125$ |

Thus the first boundary correction and the first sensitivity to the sign of the diagonal hopping occur at different orders in the doped sectors. The cylinder-minus-torus shift $D$ has
$$
 D=\begin{cases}
 (852/40625)\beta^2+O(\beta^3)& n=7,\\
 -(551936/658125)\beta^4+O(\beta^5)& n=8 .
 \end{cases}
$$
In particular the initial shift reverses sign on changing filling and hopping to the half-filled control. These leading signs are rigorous. **Conditional on** the finite-temperature signs reported within the numerical errors in #7381 §6, analyticity forces at least two shift sign changes for negative diagonal hopping (before $\beta=2$ and between 2 and 4), one before 4 for positive hopping and one before 6 for the half-filled control. The conditional deductions do not turn statistical error bars into rigorous inequalities.

## Operator reduction

Let $A$ be the symmetric adjacency of vertical bonds, with entries one or the sign $(-1)^y$ at the starting site of the oriented upward bond, for the two momenta respectively. The same sign is placed on both entries of an undirected bond. Put $X_{ik}=c_i^\dagger c_k-\delta_{ik}/2$ on one spin. The two-spin observable is
$$
 M_A=\tfrac14 I+\tfrac1{32}\sum_{i,j,k,l} A_{ij}A_{kl}\,X_{ik}\otimes X_{jl}.
$$
Indeed summing the singlet over vertical bonds yields $\sum A_{ij}c_{i\uparrow}c_{j\downarrow}/\sqrt2$. In the symmetrized product the two terms are a product of bilinears and the product of their complements after relabeling. The constant uses $\sum A_{ij}^2=32$. Write $M_+,M_-$ for uniform and alternating. Their difference contains only opposite-parity pairs of vertical bonds, weighted by $-2$ in the sum.

There is also a simultaneous spectrum check. In each column the two adjacency matrices have orthogonal ranges, the uniform adjacency supported on vectors periodic under translation by two sites and the alternating adjacency on antiperiodic ones. Each has nonzero singular values 2, twice per column. Separate real orbital rotations for the spins put the pair operators in the form $\sqrt2\sum_{i=1}^8 d_{i\uparrow}d_{i\downarrow}$ on disjoint blocks. The two observables commute, although neither need commute with $H$. In each block the empty and doubly occupied states form a pseudospin doublet per orbital pair and single occupation has spin zero. With the usual raising and lowering sums the structure operator is $(J^2-J_z^2)/8$, hence $0\le M_\pm\le 5I/2$.

## Exact trace computation

Use $\tau$ for the normalized trace in the two-spin sector and $s_0=[n^2+(16-n)^2]/512=\tau M_\pm$. Define
$$
 d_j=\frac{(-1)^j\tau(M_+ H^j)}{s_0j!},\qquad
 a_j=\frac{(-1)^j\tau((M_--M_+)H^j)}{s_0j!}.
$$
Then $R-1=(\sum a_j\beta^j)/(\sum d_j\beta^j)$. In the difference a diagonal word vanishes, and a word with only one hop vanishes too. The opposite-parity bonds must share a site to close with one hop. Their other endpoints would then be two vertical steps apart, which is not a hopping bond. Thus $a_0=a_1=0$, $a=a_2$ uses two hops, and $b=a_3-d_1a_2$ uses three hops or two hops with one interaction, together with the denominator correction. The kinetic contribution to $d_1$ vanishes by the same argument, including identical bonds. For the interaction use the single-spin canonical covariance $\tau_n((n_i-n/16)n_k)=q(\delta_{ik}-1/16)$ where $q=n(16-n)/(16\cdot15)$. Contracting distinct endpoints gives $d_1=-8n^2/16+8q^2/(16s_0)$.

In the control case, staggering both spins on the bipartite lattice preserves $M_\pm$ and the interaction and reverses every hop. Therefore the fourth numerator coefficient needs only four hops and all orders of two hops and two interactions. Since $d_1,a,b$ agree on the two lattices, only the difference of $a_4-a d_2$ is needed. For $d_2$ the pure interaction part is identical on both geometries. The kinetic constant term uses
$\tau(H_{\rm kin}^2)=2q\operatorname{tr}(K^2)$ for the one-particle hopping $K$, by diagonalizing it and using the same covariance. The code prints the intermediate fourth entries with the common terms omitted. Only their difference is the claimed fourth coefficient.

### Single-spin formula implemented in the script

Each hopping insertion acts on one of the two spin factors. Each interaction insertion has the same rank-one site projector in both factors, summed over sites. Within each spin we need
$$
 \operatorname{Tr}_n\left[X_{ik}\,d\Gamma(M_1)\cdots d\Gamma(M_{m-1})\right].
$$
First replace $X_{ik}$ by the uncentered bilinear with $M_0=|i\rangle\langle k|$. In the grand trace with fugacity $x$ the occupations are independent with probability $p=x/(1+x)$. Wick pairing creation $r$ to annihilation $\pi(r)$ gives a permutation sign and one factor $p$ if $r\le\pi(r)$ or $p-1$ otherwise. This sign follows by grouping creators and annihilators first, moving the reversed contractions back with their CAR contact terms. Equivalently the ordered contraction determinant has diagonal $p$, forward entries $p$ and reversed entries $-(1-p)$ times the index deltas, by the Wick Pfaffian in alternating order. The index sums run around each cycle in reverse order of the permutation, with a matrix entry rather than a trace for the cycle containing $M_0$. Centering changes the fixed-point factor for index zero alone to $p-1/2$.

For $b'$ reversed contractions extract $[x^n]$ after multiplying by $(1+x)^{16}$. Before centering the coefficient is
$$
 \operatorname{sgn}(\pi)(-1)^{b'}\binom{16-m}{n-m+b'}.
$$
When zero is fixed subtract half the analogous coefficient with $m$ replaced by $m-1$. The program computes twice the trace for each spin and scales the hopping matrix by five, restoring the factors in the final rational sums. It includes all time orderings of the interactions. No symmetry-sector degeneracy assumption enters.

## Explicit small-temperature-parameter interval

For a conservative interval take $0<\beta\le10^{-12}$. The operator norm of $H$ is at most $144$ by summing the bond norms in both spins and using at most eight double occupations. For $D$ cross multiply the two ratios using $\tau(M_\pm e^{-\beta H})/s_0$. Each normalized trace has constant one and absolute coefficients bounded by $144^j/j!$ by positivity of $M_\pm$. Thus after the first nonzero order $k=2$ or 4 the cross-product difference has tail at most
$$
 2e^{288\beta}\frac{(288\beta)^{k+1}}{(k+1)!}.
$$
This is smaller than the leading term throughout that interval. The denominators stay positive. This interval only certifies the sign near the origin. The expansion is not extrapolated to the listed temperatures.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). The finite examples test selected identities only.
