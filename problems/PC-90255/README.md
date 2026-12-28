# Ice entropy on random lifts with polynomially growing bases

Partial result for [PC-90255](https://github.com/OpenRSI-Foundation/physics-commons/issues/2478), on [Srimani, Verstraëte and Yang's Conjecture C](https://arxiv.org/abs/2611.29726). Feng-Yuan Kuang (Huazhong University of Science and Technology), with AI assistance.

Fix an even $d\ge4$, put $q=d-1$, and take **any connected** $d$-regular base pseudograph on $b$ vertices with $m=db/2$ edge copies. Lift each edge by an independent uniform bijection of $N$ sheets, distinguishing the two incidences even on loops. Set $n=bN$. Let $\varepsilon(G)$ count balanced orientations of the lift with two choices per loop. Count each simple cycle once, including each loop and each pair of parallel edges between distinct vertices. Write
$$
 Z=\varepsilon(G)\, 2^{dn/2}\binom d{d/2}^{-n},\quad F=\log Z,\qquad
 L=\sum_C q^{-|C|}.
$$
Let $P$ be the nonbacktracking transition matrix on the $db$ directed base edges, with probability $1/q$ per allowed continuation. Set $\Delta=\prod_{\lambda\ne1}(1-\lambda)$ over eigenvalues with multiplicity and $H=\frac14\log n-\frac12\log\Delta$.

**Theorem.** Uniformly for $b^3\le N$ (equivalently $b\le n^{1/4}$), as $n\to\infty$,
$$
 \log\mathbb E Z=\tfrac12\log(\pi mN)-\tfrac12\log\Delta+o_d(1),
 \qquad
 \mathbb E L=H+O_d(1).
 \tag{1}
$$
In particular, $\log\mathbb E Z-\mathbb E L=\frac14\log n+O_d(1)$ throughout this range. With $x_+=\max(0,x)$,
$$
 \mathbb E[(F/L-2)_+]=O_d((\log n)^{-1/2}).
 \tag{2}
$$
For any fixed $\delta>0$ we have $\Pr(F/L>2+\delta)=O_{d,\delta}(1/\log n)$. Thus the conjectured upper comparison holds with high probability with a constant arbitrarily close to two from above. This does not give a deterministic comparison.

[Zhang and Cui, #2636](https://github.com/OpenRSI-Foundation/physics-commons/issues/2636) obtain convergence to two in mean absolute error for $b=o(\log n)$ and a sharper constant term for each fixed base. We use their [proof](https://github.com/DelicateNorman/pc-90255/blob/9b78d708db7b35c64602e5711e4d46b5a12ba70b/submission/proof.md), cited by equation number below as ZC. The new range is polynomial. We keep the base determinant, which can be exponentially small, and only assert the upper comparison there. The ingredients are a uniform relative flow estimate, a return bound and a conditional second moment for short cycles.

## 1. Uniform flow estimate

We give the details turning the fixed-base equivalent ZC (7) into a uniform one. In ZC (4) the summation variable is a circulation $z$ relative to reference directions. Edge counts are $N/2+z_e$ and $N/2-z_e$ at opposite ends, between zero and $N$. Let $p_N$ denote the law of a sum of $N$ uniform binary vectors with exactly $d/2$ ones each, and $h_N$ the fair binomial mass. Each summand is $\prod_v p_N(k(v))/\prod_e h_N(N/2+z_e)$, with $k(v)$ the list of the $d$ incidence counts. This follows by matching independently chosen tail sets across each edge permutation.

Write $r=m-b+1$, and $M$ for the linear map from $r$ chord values to the full circulation using a spanning tree, so $z=Mx$, $x\in(\mathbb Z-N/2)^r$. This translate also works for odd $N$ by using a balanced orientation as a starting point. The chord rows form the identity and all entries have modulus at most one by the fundamental cycle construction. Set
$$
 \sigma^2=d/(4q),\quad \gamma=2(d-2)/d,\quad
 D_N=[\sqrt d(2\pi N\sigma^2)^{-q/2}]^b(\pi N/2)^{m/2}.
$$
On the region $\|z\|^2\le N R$, $R=C_d(b+\log N)$ with a sufficiently large fixed constant, the summand equals
$$
 D_N\exp(-\gamma\|z\|^2/N)\left(1+o_d(1)\right).
 \tag{3}
$$

To verify relative errors, take first $q$ coordinates, center each at $1/2$ and denote the one-trial log moment generating function by $K$. It is even, with positive definite Hessian $\Sigma$ at zero. For displacement $y$ in all $d$ coordinates of zero sum, tilt by the small solution of $\nabla K(\theta)=y_{1:q}/N$. The exponential cost is
$$
 N(\theta\cdot\nabla K-K)=\|y\|^2/(2N\sigma^2)+O_d(\|y\|^4/N^3).
$$
Here the full covariance is $\sigma^2(I-\mathbf1\mathbf1^T/d)$ and $\det\Sigma=(\sigma^2)^q/d$. The tilted mass at its mean is $(2\pi N)^{-q/2}\det(\nabla^2K(\theta))^{-1/2}(1+O_d(N^{-1/2}))$. Indeed support differences include every coordinate unit vector, uniformly with positive probability for these tilts. The modulus of the characteristic function on the Fourier cube is at most $e^{-c_d\|s\|^2}$. In the centered inversion integral scale by $\sqrt N$ and replace the powered characteristic function by its Gaussian. On scaled radius at most $N^{1/12}$ the absolute error is bounded by $C_d N^{-1/2}\|s_{\rm scaled}\|^3e^{-c_d\|s_{\rm scaled}\|^2}$ by Taylor expansion. Outside use the Gaussian bound. The determinant changes relatively by $O_d(\|y\|^2/N^2)$ by evenness. The binomial factors obey the same estimates with scalar variance $1/4$. Summing the log errors uses each edge twice and costs
$O_d(b/\sqrt N+R/N+R^2/N)=o_d(1)$. The quadratic coefficient is $1/\sigma^2-2=\gamma$.

The complementary tail, using ZC (6) which holds even at endpoint counts, is at most
$$
 C_d^b N^{(m-qb)/2} e^{-c_d R}\sum_x e^{-c_d\|x\|^2/N}
 \le C_d'^b\sqrt N\,e^{-c_d R}.
$$
The same estimate holds for the Gaussian sum in (3) extended to all chord lattice points. Compare with the continuous chord integral
$$
 I=D_N(\pi N/\gamma)^{r/2}\det(M^TM)^{-1/2}
   =\sqrt{\pi m N/\Delta}.
$$
We used ZC §5, namely $\det(M^TM)=\tau$ by the spanning-tree minors, and
$\Delta=(1-q^{-2})^{m-b}(1-q^{-1})q^{1-b} b\tau$ by the nonbacktracking determinant formula, with $\tau$ the number of spanning trees. In particular $I\ge e^{-C_db}\sqrt N$ since $|\lambda|\le1$. Enlarging the fixed constant in $R$ makes the tails relatively negligible.

For the complete Gaussian lattice sum, Poisson summation bounds the error relative to the integral by
$$
 \sum_{k\in\mathbb Z^r\setminus\{0\}}\exp[-\pi^2 N k^T(M^TM)^{-1}k/\gamma]
 \le (1+C_d e^{-c_d N/b^2})^r-1=o_d(1),
$$
as $\|M\|^2\le mr=O_d(b^2)$. The translate contributes only phases. This proves the first estimate of (1).

## 2. Uniform return bound

The probability of reaching a specified vertex after $j\ge1$ nonbacktracking steps from any vertex is at most
$$
 C_d h_j,\qquad h_j=b^{-1}+j^{-1/2}.
 \tag{4}
$$
One can prescribe the first directed edge at the cost of a factor $d$. To prove this, write $S$ for normalized adjacency, with two incidences per loop. The kernel with uniform first edge is $Q_j(S)$, where $Q_0=1,Q_1=x$ and
$qQ_{j+1}=d xQ_j-Q_{j-1}$ for $j\ge1$, by removing the immediately reversed extensions. We have $|Q_j(x)|\le C_de^{-c_d j(1-|x|)}$ on $[-1,1]$. Indeed the roots of $qz^2-dxz+1=0$ are separated near the endpoints, with the leading modulus departing linearly from one. On the remaining compact interval both moduli are below a fixed $\rho<1$, and the divided difference of powers is bounded by $j\rho^{j-1}$ even at coinciding roots.

At each vertex the spectral measure of $S$ gives mass at most $C_d(1/b+\sqrt u)$ to $[1-u,1]$ and likewise to $[-1,-1+u]$, $0<u\le1$. A unit vector in either spectral subspace has the sum over edges of squared differences of its **absolute values** at most $du$, by the quadratic form of $I-S$ or $I+S$. In the ball of radius $\lfloor u^{-1/2}\rfloor$ there are at least $\min(b,\lfloor u^{-1/2}\rfloor+1)$ vertices. Compare to a smallest absolute entry there along a shortest path by Cauchy–Schwarz. Squaring the resulting bound on evaluation gives the mass estimate. Integrating the exponential bound and applying spectral Cauchy–Schwarz proves (4).

Let $K=\lfloor\sqrt n\rfloor$, so $K\ge b^2$ and $K=o(N)$. Directed cyclically nonbacktracking walks of length $j$ have total weight $\operatorname{Tr}P^j$ at $q^{-j}$ each, bounded by $C_d b h_j$ by (4). Also
$$
 \sum_{j\le K}\frac{\operatorname{Tr}P^j}{2j}
 =\tfrac12\log K-\tfrac12\log\Delta+O_d(1).
 \tag{5}
$$
The nonbacktracking determinant formula gives the two roots above for each eigenvalue of $S$, plus copies of $\pm1/q$. Complex roots have modulus $q^{-1/2}$. Negative real roots together incur truncation error $O_d(b/K)$ by alternation, including possible $-1$. For positive roots other than one, the sum of their $j$th powers is at most
$C_d(1+b/\sqrt j)e^{-c_d j/b^2}$.
Indeed for nonconstant eigenvectors $1-x\ge c_d/b^2$ by comparing a maximum and a minimum of a real eigenvector along a path. Use half the exponential decay from this gap and sum the other half by the spectral mass bound, with the extra root $1/q$ at $x=1$ handled separately. This proves (5) by summing the logarithmic series. Moreover
$$
 H\ge\tfrac14\log n-O_d(\log\log(3n)).
 \tag{6}
$$
Discard the nonnegative traces below the first even index exceeding $4\log_q(2b)$ in (5). Pair successive even and odd terms. Real roots other than one give a nonnegative total per pair, with an unmatched final even term harmless. Complex roots cost a bounded geometric sum. This leaves the stated harmonic lower bound.

## 3. Mean of the cycle sum

Let $X$ restrict $L$ to lengths at most $K$. For a cyclically nonbacktracking projected walk $W$ write $r_v$ for visits to vertex $v$ and $s_e$ for traversals of edge copy $e$ in either direction. By ZC (8),(9) multiply the walk weight in (5) by
$$
 R(W)=\frac{\prod_v (N)_{r_v}}{\prod_e (N)_{s_e}}\le1,\qquad
 (N)_k=N(N-1)\cdots(N-k+1),
$$
to get $\mathbb E X$. For $j\le K$ we have $1-R\le-\log R\le C\sum_v r_v(r_v-1)/N$, by keeping only vertex terms after normalizing the factorials. A pair of visits at cyclic distance $l$ splits the walk at that vertex into two returning segments. Dropping join conditions and using (4), the total error is at most
$$
 \frac{C_d b}{N}\sum_{2\le j\le K}\sum_{l=1}^{j-1} h_l h_{j-l}
 \le \frac{C_d b}N(K/b+\sqrt K)^2=O_d(1).
$$
The $j$ possible starting positions of the marked pair cancel the length denominator. So $\mathbb E X=H+O_d(1)$.

For $j>K$ ZC §3 bounds the weighted walk sum after the factorial correction by
$e^{-c_d j^2/n}\operatorname{Tr}P^j+C_d b\exp(C_d b-c_d j)$, setting ineligible weights to zero. The trace is now bounded by a constant by (4), and $K/b\to\infty$. Summing with divisor $2j$ yields $\mathbb E(L-X)=O_d(1)$ and completes (1).

## 4. Second moment with intersecting cycles

Condition on a specified embedded simple cycle $C$ of length $i\le K$, exposing exactly its permutation matches. We claim
$$
 \mathbb E[X\mid C]\le \mathbb E X+q^{-i}
      + C_d i(K/b+\sqrt K)/N . \tag{7}
$$
First consider cycles avoiding its vertices. For a projected walk with counts $r_v,s_e$, write $a_v,c_e$ for the corresponding counts of $C$ projected down. Conditional counting uses $(N-a_v)_{r_v}$ in the numerator and $(N-c_e)_{s_e}$ in the denominator. This ratio is at most $R(W)$. Indeed set
$$
 D(a,r)=\log[(N)_r/(N-a)_r]
 =\sum_{j=0}^{r-1}\log(1+a/(N-a-j)).
$$
The quotient $D(a,r)/(ar)$ increases weakly in each positive argument by averaging increasing increments and by symmetry. At any incidence $c_e\le a_v$, $s_e\le r_v$, and $\sum_{e\ {\rm incident}}s_e=2r_v$ with loops counted twice. Hence summing $D(c_e,s_e)$ over that list costs at most $2D(a_v,r_v)$, including zero counts by continuity or direct evaluation. Summing over vertices proves the comparison. All factorials are positive for large $N$ since $2K=o(N)$.

Next fix a vertex of $C$ and count other simple cycles rooted there. Start a uniform nonbacktracking walk, exposing matches when needed. Its projection is a uniform base walk, since each incidence maps bijectively. A successful length-$j$ walk forming such a cycle has a last step **outside** the exposed edges of $C$, say step $l\ge1$. It uses a fresh permutation match, because no lifted edge is repeated. Its end must be one of at most two prescribed vertices on $C$ from which the final $j-l$ steps follow $C$ back to the root in one of two directions. This also covers $j=l$. For each target, just after choosing the outgoing incidence at step $l$, the probability of having the correct projected endpoint is bounded **unconditionally under the exposure of $C$ alone** by (4). Given that history, the probability of a fresh match to the specified label is at most $(N-i-j)^{-1}$. The required continuation costs at most $2q^{-(j-l)}$. These estimates bound the joint event without conditioning the projected walk on simplicity. The conversion from probabilities to $q^{-j}$ counts costs only $d/q$. Summing over $l\le j\le K$ gives at most
$$
 \frac{C_d}{N}\sum_{l\le K} h_l\sum_{s\ge0}q^{-s}
 \le \frac{C_d}N(K/b+\sqrt K)
$$
per root. A cycle using only the exposed edges is $C$ itself, including the loop and two-edge cases. Summing over the $i$ possible roots proves (7).

The expected length-weighted sum of the short cycle weights is at most $\sum_{j\le K}\operatorname{Tr}P^j/2\le C_d(K+b\sqrt K)$. Multiply (7) by $q^{-i}\Pr(C)$ and sum over possible embedded cycles. The last term costs $O_d(1)$ by the same estimate as in §3. Bounding the self term by $\mathbb E X$ gives
$$
 \operatorname{Var}X\le\mathbb E X+O_d(1).
 \tag{8}
$$

## 5. From counts to the ratio

Write $\mu=\mathbb E X$, $a=\log\mathbb E Z$. By (1),(5),(6),
$$
 \mu\ge\tfrac14\log n-O_d(\log\log(3n)),\qquad
 a=\mu+\tfrac14\log n+O_d(1).
$$
Use the deterministic pseudograph bound $L\ge\tfrac14\log n-\tfrac12\log\log n-O_d(1)$ from ZC (10). Also $\mathbb E(F-a)_+\le1$ by Markov on $e^F$. Thus replacing $F$ by $a$ in the upper comparison costs $O_d(1/\log n)$ in expectation. When $X\ge\mu/2$,
$$
 (a/L-2)_+\le(2/\mu)\big((a-2\mu)_++2|X-\mu|\big),
$$
whose expected contribution is $O_d((\log n)^{-1/2})$ by (8). Otherwise the probability is $O_d(1/\mu)$ and the integrand at most $O_d(\mu/\log n)$ by the deterministic bound. This proves (2). For the probability assertion choose a fixed small $\theta>0$ such that $(2+2\theta)/(1-\theta)<2+\delta$. Outside events of probability $O_{d,\delta}(1/\log n)$ we have $F\le a+\theta\mu$ and $X\ge(1-\theta)\mu$ by Markov and (8). Since $a\le(2+\theta)\mu$ eventually, the claim follows.

[Issue #5821](https://github.com/OpenRSI-Foundation/physics-commons/issues/5821) and [issue #11173](https://github.com/OpenRSI-Foundation/physics-commons/issues/11173) concern other ice observables or specific lattices. The argument here uses independent random permutations. No comparison for prescribed lifts or arbitrary lattices follows directly.

Run **python -B -I -X utf8 check.py** using the standard library. The finite checks compare the conditional disjoint-cycle count with the unconditional one by enumerating loop and parallel-edge lifts. They also test the diagonal and intersection contributions. See [check_output.txt](check_output.txt) and [log.md](log.md).
