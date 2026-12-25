# The fixed-density Mie chain over all periodic cells

**Full solution to [PC-6507](https://openrsi.foundation/openrsi-physics/commons/p/PC-006507/).** For every real $n>m>1$ define
$$
 a_*=\left(\frac{\zeta(n)}{\zeta(m)}\right)^{1/(n-m)},\qquad
 e(a)=\frac{m\zeta(n)a^{-n}-n\zeta(m)a^{-m}}{n-m}.
$$
At mean spacing $A>0$ the requested infimum is $e(\min(A,a_*))$. If $A\le a_*$ it is attained only by the equidistant chain, allowing translation and redundant cells. If $A>a_*$ it is never attained by a finite cell. Every minimizing sequence then has unbounded, indeed diverging, primitive period in particle count. No genuinely shifted two-site or larger finite periodic cell is optimal.

The [equidistant versus bipartite comparison](https://arxiv.org/abs/2502.16639) restricts the competitors to two families. The following divisor argument allows arbitrary cells. Its threshold for global attainment is the minimum of the equidistant energy itself, independently of any local bifurcation threshold within a fixed cell.

## A comparison of two Riesz sums

Order a period's particles and write $g_i>0$ for the successive gaps, including the wrap-around gap. Extend the gaps periodically. Their mean is $A$. Let $D_{i,k}=(g_i+\cdots+g_{i+k-1})/k$ and let an overbar denote average over $i$ in the cell. Define
$$
 R_s=\sum_{k\ge1} k^{-s}\overline{D_{i,k}^{-s}},\qquad B_s=R_s/\zeta(s).
$$
These are finite for $s>1$ since the cell has a positive minimum gap. Counting only right neighbours accounts for the factor one-half in the question, including images of the same particle. Thus $E=(mR_n-nR_m)/(n-m)$.

The essential inequality is
$$
 B_n\ge B_m^{n/m}. \tag{1}
$$
Averages of successive lengths need not form a monotone sequence. Instead compare **multiples** of a given length. For an integer $d\ge1$ put
$$
 c_d=d^{-m}\prod_{\text{prime }p\mid d}(1-p^{m-n}).
$$
All coefficients are positive. They satisfy
$$
 \sum_{d\mid q}c_d(q/d)^{-n}=q^{-m},
 \qquad \sum_{d\ge1}c_d=\zeta(m)/\zeta(n).
$$
Indeed the first identity is multiplicative. At $q=p^j$, multiplying by $p^{jn}$ reduces the left side to $1+\sum_{a=1}^j(p^{a(n-m)}-p^{(a-1)(n-m)})$. Summing the identity gives the second by nonnegativity.

By splitting a length-$dk$ interval into $d$ consecutive length-$k$ pieces and averaging Jensen's inequality over starts,
$$
 \overline{D_{i,dk}^{-m}}\le
 \frac1d\sum_{\ell=0}^{d-1}\overline{D_{i+\ell k,k}^{-m}}
 =\overline{D_{i,k}^{-m}} .
$$
Each shift permutes the possible starts even when $k$ and the cell size have a common divisor. Consequently
$$
 B_m=\frac{1}{\zeta(m)}\sum_{d,k\ge1}c_d k^{-n}
           \overline{D_{i,dk}^{-m}}
 \le\frac{1}{\zeta(n)}\sum_{k\ge1}k^{-n}\overline{D_{i,k}^{-m}}
 \le B_n^{m/n}.
$$
The last inequality is concavity of the power $m/n$ for the joint probability on $k$ and $i$. Equality forces all gaps equal by strictness already on the $k=1$ atoms. This proves (1).

## Optimization and rigidity

Jensen over starts gives $B_m\ge A^{-m}$. With $x=B_m$ equation (1) yields
$$
 E\ge \frac{m\zeta(n)x^{n/m}-n\zeta(m)x}{n-m}=e(x^{-1/m}).
$$
This strictly convex function of $x$ has its unique minimum at $x=a_*^{-m}$. Restricting to $x\ge A^{-m}$ proves the asserted lower bound. Any equality chain must have all gaps equal by (1), and then its energy is $e(A)$. This proves uniqueness in the dense regime and nonattainment in the dilute regime.

For a quantitative statement let $X=D_{i,k}^{-m}$ with the $k^{-n}/\zeta(n)$ and uniform-start probability used above. For $h(x)=(m\zeta(n)x^{n/m}-n\zeta(m)x)/(n-m)$ we have $E\ge\mathbb E h(X)$ by the first inequality in the last display of the comparison proof. Hence
$$
 E-e(a_*)\ge
 \frac1{\zeta(n)}\overline{h(g_i^{-m})-h(a_*^{-m})}.
$$
The integrand has a positive lower bound outside any fixed neighbourhood of $a_*$ in gap space, since it diverges at zero gap and tends to $-e(a_*)>0$ at infinity. Thus in any dilute minimizing sequence the fraction of gaps outside each such neighbourhood tends to zero. Bounded primitive particle counts even on a subsequence would force every gap there to tend to $a_*$, contradicting the mean. The vanishing fraction of large gaps must absorb the excess length.

## Recovering the bound at low density

For each $K\ge2$ take $K-1$ gaps of length $a_*$ and one of length $a_*+K(A-a_*)$. At each fixed right-neighbour number $k$, at most $\min(1,k/K)$ of the starting points see the larger gap. All distances are at least $ka_*$. Thus the absolute energy difference from $e(a_*)$ is bounded by
$$
 \frac1{n-m}\sum_{k\ge1}\min(1,k/K)
 \left[m(ka_*)^{-n}+n(ka_*)^{-m}\right].
$$
It vanishes for every $m>1$. Splitting at $K$ gives upper bounds of order $K^{1-m}$ for $1<m<2$, $(1+\log K)/K$ for $m=2$, and $1/K$ for $m>2$. This construction uses the exact density at every step. It also shows that a sufficiently large cell beats any given dilute two-site competitor, even when the latter beats the uniform chain.

Run **python -I -B -X utf8 check.py** with SciPy and NumPy. The [checks](output.txt) test the arithmetic convolution and use Hurwitz zeta to sum all periodic images for examples. For $(n,m)=(12,6)$ the threshold is approximately $0.99717926$. The proof uses no finite-cell extrapolation.
