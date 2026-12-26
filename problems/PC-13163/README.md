# PC-13163 · A square-root window law for random Ising boundaries in two dimensions

Let $m(\eta)=\langle\sigma_0\rangle_N^\eta$ in $[-N,N]^2$ at fixed finite inverse temperature $\beta$, with unit nearest-neighbor coupling and independent fair boundary signs. Write $m_*=\mu_+(\sigma_0)$ and $n=8N+4$ for the number of exterior signs interacting with the square.

**Two-dimensional result.** At all sufficiently large fixed $\beta$, for each nonempty open interval $I$ with closure inside $(-m_*,m_*)$ there are $0<c_I<C_I<\infty$ such that for all sufficiently large $N$,
$$
  c_I n^{-1/2}\ \le\ \mathbb P\{m(\eta)\in I\}\ \le\ C_I n^{-1/2}. \tag{1}
$$
Consequently, with one fixed random field, the full almost-sure set of subsequential local limits is exactly
$$
 \{\alpha\mu_++(1-\alpha)\mu_-:0\le\alpha\le1\}.
$$
This concerns the spin expectation in the quenched finite-volume law. Constants need not be uniform as the interval shrinks. This local research argument leaves the **three-dimensional** question open.

[Van Enter, Netočný and Schaap, Proposition 3.5 and Remark 3.6](https://arxiv.org/pdf/math-ph/0408024) discuss an upper estimate with exponent loss, the sparse-sequence theorem and the difficulty of a lower bound. The route here uses a direct geometric estimate at a *fixed depth*, propagation of positive spin covariances, wetting along uniform boundary runs, and counting on the boundary cube. It does not require the conditioned characteristic-function expansion of that paper.

## 1. Single flips, pure endpoints and small moves

The [Aizenman–Higuchi theorem, e.g. Coquille and Velenik, Corollary 1.1](https://arxiv.org/pdf/1003.6034) identifies every plane Gibbs state as a mixture of the two pure states. By the DLR equations and compactness this applies to all subsequential limits, even with arbitrarily selected boundary conditions. The center expectation determines the mixture.

Fix $t\in(-m_*,m_*)$ and $f=1_{\{m\ge t\}}$. Write $\eta^i$ for the configuration with exterior sign $i$ flipped. If $f(\eta)\ne f(\eta^i)$ then **both** expectations are in a fixed compact subinterval $K_t\subset(-m_*,m_*)$ for all large $N$. Otherwise along a subsequence one endpoint would tend locally to a pure state. The laws on interior spins have likelihood ratio between $e^{-4\beta}$ and $e^{4\beta}$, since only one interior bond is involved. Joint subsequential limits inherit this domination on every cylinder. A Gibbs state dominated by a constant times an extremal Gibbs state equals it, by convex decomposition using their positive difference after scaling. Both endpoints would then tend to the same pure state, which cannot straddle $t$.

Let $x_i$ denote the interior neighbor of sign $i$. With $\tau=\tanh(2\beta)$, reweighting by $\exp(-2\beta\eta_i\sigma_{x_i})$ gives
$$
 b_i(\eta):=|m(\eta^i)-m(\eta)|
  =\frac{\tau\,\operatorname{Cov}(\sigma_0,\sigma_{x_i})}
              {1-\eta_i\tau\langle\sigma_{x_i}\rangle}. \tag{2}
$$
All covariances below are thermal at fixed boundary. They are nonnegative by ferromagnetic association, even with mixed external fields. For neighbors $x,y$ and any $z\ne y$,
$$
 \operatorname{Cov}(\sigma_z,\sigma_y)\ge
 u\,\operatorname{Cov}(\sigma_z,\sigma_x) \tag{3}
$$
for a constant $0<u<1$ depending only on temperature. Indeed couple the laws conditioned on $\sigma_z=+$ and $-$ in increasing order. The conditional mean at $y$ given its neighbors is the hyperbolic tangent of $\beta$ times their sum. If the neighbor at $x$ differs, this mean increases by a uniformly positive amount. Take half the minimum such increment over the other three signs for $u$. The difference of the two expectations of a spin equals twice its covariance with $\sigma_z$ divided by $1-\langle\sigma_z\rangle^2$. This proves (3).

For every $h>0$ there is a fixed odd length $\ell$ such that flipping the middle sign in a uniform run of length $\ell$ on a straight side changes $m$ by less than $h$, uniformly in all other signs for all large $N$. Use runs at least $\ell$ sites from the corners. Indeed the half-plane with a uniform wall of strength one has a unique Gibbs state by complete wetting, see [Pfister and Velenik, §3, (3.17) and (3.22)–(3.26)](https://www.unige.ch/~velenik/papers/PV96.pdf) and spin reversal. In a growing half-square against such a wall the two extreme boundary conditions on the three other sides thus give expectations at the site just inside its midpoint differing by $o(1)$, by compactness. They bound the expectations there conditional on either sign at the box center, outside the half-square. If the extreme-wall expectation gap is $g$, the conditioning identity above bounds the covariance by $g/2$, hence $b_i\le\tau g/[2(1-\tau)]$. No rate for the wetting limit is needed.

## 2. Control of the interfaces that reach a fixed depth

I use $\varepsilon=1/16$. There exists an integer $r$, independent of $N$, such that outside a set of boundary assignments of probability at most $C e^{-cN}$ the following holds. The thermal probability that open contours of length at least $r$ have total length at least $\varepsilon N$ is at most $C e^{-cN}$. Here and below positive constants in exponential estimates may change between formulas.

**Cuts and endpoints.** Draw a dual edge across each disagreeing bond between two spins inside the square. The interior dual vertices correspond to unit faces and have even degree. The $8N$ perimeter bonds have distinct terminal stubs on their exterior side. Resolve the edges deterministically into edge-disjoint simple closed polygons and simple paths between stubs, splitting off loops at repeated vertices. Intersections at vertices are harmless.

Any selected subfamily of total length $k$ is a cut on the primal graph. Its indicator has even sum around every unit face and hence around every cycle. Integrating modulo two gives the set of spins to flip, up to complement. Restricted to the perimeter, the flip bit changes precisely at the selected terminal edges. The induced subset $A$ of exterior signs to reverse is therefore determined up to complement by those endpoints. Both exterior neighbors of an interior corner are reversed together if its vertex is flipped. The partition functions for $A$ and its complement agree by spin reversal. For a fixed prescribed subfamily the injection that flips the cut, comparing to boundary $\eta^A$, gives
$$
 \mathbb P_N^\eta\{\text{prescribed subfamily is present}\}
 \le e^{-2\beta k}\,\frac{Z_N(\eta^A)}{Z_N(\eta)}. \tag{4}
$$
All its crossed bonds become satisfied, other interior bonds are unchanged in energy and the exterior energy is preserved. The map is injective because the cut is fixed. For closed polygons alone the ratio is exactly one.

**Few long paths.** For any fixed $A$ the log of the ratio has mean zero over the signs and changes by at most $4\beta$ on flipping one sign. The bounded-differences inequality gives
$$
 \mathbb P\{\log[Z_N(\eta^A)/Z_N(\eta)]>\beta\varepsilon N\}
 \le \exp(-\varepsilon^2 N/96)
$$
using $n\le12N$. Choose $r$ so large that, for $m_0=\lfloor\varepsilon N/r\rfloor+1$ and all sufficiently large $N$,
$$
 \sum_{j\le 2m_0}\binom{8N}{j}\le e^{\varepsilon^2 N/192}.
$$
Such an $r$ exists by the elementary binomial entropy bound. Outside an exponentially small exceptional set we have the log bound simultaneously for all selections with at most $m_0$ paths.

If the total long length reaches $\varepsilon N$, take long paths one by one just until the sum reaches this threshold. At most $m_0$ paths were selected. For $m$ paths totaling $k$ the count is at most $\binom{8N}{m} 2^k4^k$, by choosing one starting stub per path, ordering the starts, encoding lengths by a composition, then taking walks. Sum (4) with $k\ge\varepsilon N$ and $m\le m_0$. The resulting bound
$$
 e^{\varepsilon^2N/192+\beta\varepsilon N}
 \sum_{k\ge\varepsilon N}8^k e^{-2\beta k}
$$
is exponentially small at all sufficiently large $\beta$. This proves the stated estimate. Importantly, the ratio bound paid for subsets of endpoints, not for the shapes of the paths.

**Closed polygons.** For a central square $R$ of odd side $B$ put $\lambda=1/B$. For a horizontal segment $R$ put $\lambda=1$. Let $c_\gamma$ count sites of $R$ inside polygon $\gamma$ of length $k$, and $I_\gamma$ indicate its presence in the decomposition. Then $\lambda c_\gamma\le k$, using $c_\gamma\le\min(B^2,k^2)$ on the square or $c_\gamma\le k$ on the segment. Also $\sum_{|\gamma|=k} c_\gamma\le |R|C k4^k$ by counting loops enclosing a given site via a crossing of its rightward ray within distance $k$. Expand the exponential as a product of $1+(e^{\lambda c_\gamma}-1)I_\gamma$. Simultaneously present loops have joint bound (4) with ratio one. Incompatible families have probability zero. Hence
$$
 \mathbb E_N^\eta e^{\lambda\sum_\gamma c_\gamma I_\gamma}
 \le\exp\left(\lambda |R|\sum_{k\ge4} C k4^k e^{-(2\beta-1)k}\right)
 \le e^{\lambda|R|/16}
$$
for a sufficiently large fixed $\beta$, uniformly in the boundary. Coverage counting multiplicity is thus below $|R|/8$ except with probability at most $e^{-\lambda|R|/16}$.

## 3. An interior center expectation forces many responsive signs

Let $K$ be any compact subinterval of $(-m_*,m_*)$. Write $X$ for the empirical spin average on the central square of side $B$, $Y=\operatorname{sign}X$, and $L$ for the average along the segment at height $N-r$ with $|x_1|\le\lfloor N/2\rfloor$. Its length is at least $N$. First choose $B$ large but fixed and then $N$ large. Outside the exceptional disorder set of §2 we have
$$
 \mathbb P_N^\eta\{YL<1/2\}\le e^{-B/16}+e^{-N/16}+C e^{-cN}. \tag{5}
$$
Indeed undo the closed polygons by flipping their interiors modulo two. Only the open paths remain as disagreements. A short open path cannot reach the central square, the relevant portion of the horizontal center line or the vertical lines from there up to height $N-r$. A long path reaching the central region or that center line portion would require length at least $N/2-O(B)$, excluded by the total-length bound. Thus after undoing polygons the central square and center line portion agree. At most $\varepsilon N$ vertical lines to the segment can cross a remaining open path, since each such crossing costs an edge. Reinstating the closed polygons can spoil at most one eighth of either region on the coverage event. This proves (5).

For any $\zeta>0$ we can choose $B$, then $N$, so that uniformly in the boundary
$$
 \langle|X-m_*Y|\rangle\le\zeta,\qquad
 |\langle X\rangle-m(\eta)|\le\zeta .
$$
In the two pure phases the first bound follows in the limit $B\to\infty$ by translation ergodicity. For fixed $B$ both statements pass to all sufficiently large boxes by compactness and the mixture theorem of §1, since the pure phases are translation invariant. If $m\in K$, take $d_K$ to be the distance to the pure endpoints and $\delta=d_K/(4m_*)$. For $\zeta<d_K/4$ both signs of $Y$ have probability at least $\delta$. Take the right hand side of (5) below $\delta/12$. The conditional means of $L$ given the two signs are then respectively at least $3/8$ and at most $-3/8$. Therefore
$$
 \operatorname{Cov}(X,L)\ge m_*\operatorname{Cov}(Y,L)-2\zeta
 \ge (3/2)m_*\delta^2-2\zeta>0
$$
by taking $\zeta$ small enough.

Apply (3) first from each central site toward the origin with the segment site fixed, and then from each segment site to the top row with the origin fixed. The cost is at most a fixed factor $u^{-(2B+r)}$. Averaging and using (2) gives a constant $a_K>0$ such that for **every** nonexceptional assignment with $m\in K$,
$$
 \sum_{i\ \text{on top side}} b_i(\eta)\ge a_K n . \tag{6}
$$
In particular at least $\kappa n$ top signs have $b_i\ge\kappa$ for a fixed $\kappa>0$, since $b_i\le2$.

Monotonicity under increasing a sign and fairness give
$$
 \mathbb E_\eta\sum_i b_i(\eta)
 =2\mathbb E_\eta\left[m(\eta)\sum_i\eta_i\right]\le2\sqrt n .
$$
Together with (6) this proves the upper half of (1) for any such $K$.

## 4. From a coarse threshold to a prescribed interval

Take $I=(t-h,t+h)$ and enlarge $K_t$ within the interior to a compact interval $K$ also containing $\overline I$. Let $P$ count signs pivotal for $f$. By symmetry and the upper bound of §3, $\operatorname{Var}(f)$ tends to $1/4$. For any Boolean function on the fair cube,
$$
 \operatorname{Var}(f)\le\frac{\pi}{4}\mathbb E\sqrt{P} . \tag{7}
$$
For completeness let $D_i^0g=(g(\eta)-g(\eta^i))/2$ and $T_sg$ average over conditionally independent signs $\xi_i$ with mean $s\eta_i$. Integrating the nonconstant Walsh monomials gives
$$
 \operatorname{Var}(f)=\int_0^1\sum_i\mathbb E[D_i^0 f\,D_i^0 T_s f]\,\frac{ds}{s}.
$$
At fixed $\eta$, $D_i^0T_sf$ equals $s/\sqrt{1-s^2}$ times the conditional inner product of $f(\xi)$ with $(\eta_i\xi_i-s)/\sqrt{1-s^2}$. These latter variables are orthonormal. Apply Bessel, Cauchy–Schwarz and $\|D^0 f\|_2=\sqrt P/2$ pointwise. This proves (7).

Since $P\le n$ and every pivotal endpoint belongs to $K$, (7) implies
$$
 \mathbb P\{m\in K\}\ge\mathbb P\{P>0\}\ge c n^{-1/2}. \tag{8}
$$

Choose $\ell$ as in §1 for $h$ and divide the top side away from the corners into disjoint blocks of length $\ell$. Fix $R$ sufficiently large but independent of $N$. Except with probability $C e^{-cN}$, all but at most $\kappa n/2$ top signs have **both** a completely positive block and a completely negative block within distance $R$ of their position, measuring distance to the midpoint. Indeed the probability of missing either type away from the ends is at most $2(1-2^{-\ell})^{\lfloor R/(2\ell)\rfloor}$ for large $R$. Choose this below $\kappa/8$ and ignore $O(R+\ell)$ end positions. The number of failures has bounded differences of at most $2R+1$ under one sign change, so the stated estimate follows. All constants are allowed to depend on $I,\beta$.

Let $\mathcal E$ combine the failure events of this block property and §2. At a configuration outside $\mathcal E$ with $m\in K\setminus I$, take the at least $\kappa n/2$ responsive positions of §3 having both blocks nearby. If $m<t$ use negative blocks, and if $m>t$ use positive blocks. Each distinct midpoint can account for at most $2R+1$ positions. By (2)–(3) and the small move estimate, there are at least $\rho n$ distinct single-sign flips toward $t$ with
$$
 0<s:=\kappa u^R\frac{1-\tau}{1+\tau}\le b_j<h,\qquad
 \rho=\frac{\kappa}{2(2R+1)} .
$$
Thus each such flip stays in $K$ and reduces the distance to $t$ by at least $s$ until $I$ is reached. The uniform block need not survive the move.

For clarity one can now simply double count edges. Write $T_j=\{\eta:m\in K,\ |m-t|<h+js\}$ for $j\ge0$. Each point of $(T_{j+1}\setminus T_j)\setminus\mathcal E$ has at least $\rho n$ neighbors in $T_j$. Any target has at most $n$ incoming edges. Therefore
$$
 \mathbb P(T_{j+1})\le (1+\rho^{-1})\mathbb P(T_j)+\mathbb P(\mathcal E).
$$
Here $T_0=\{m\in I\}$. A fixed number of iterations greater than $2/s$ covers all of $K$. Since the cost of the exceptional sets is exponentially small, (8) proves the other half of (1).

## 5. One random field and the limits of the argument

The exterior signs that actually interact with successive squares lie in disjoint shells. Hence the events of (1) are independent under one fixed field. Their probabilities have divergent sum. Apply the second Borel–Cantelli lemma to a countable interval basis. Almost surely every interior expectation and, by closedness, both endpoints occur as subsequential limits. Compactness and §1 identify the corresponding local limits simultaneously on all finite sets. Frequencies of visits to a fixed interior interval can vanish despite recurrence, consistent with the sparse-sequence results.

The parameters $r,B,\ell,R$ are chosen before sending $N$ to infinity. The two-dimensional mixture theorem and the complete-wetting fact are separate inputs. In three dimensions the identification of all limits by one scalar is not available by this argument, and the planar counting used here is specific to lines of disagreement. The proof also does not address criticality, nonuniform boundary coupling, or windows shrinking with $N$.

## Reproduction

Run `python -B -I -X utf8 check.py` with the standard library. It enumerates all boundary conditions of a small square, verifies reweighting, covariance propagation, the Boolean estimate, the cut injection and endpoint dependence, and the elementary counting bound for moves. The tests concern finite identities only. The large fixed lengths from wetting and concentration are not estimated numerically. [Output](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
