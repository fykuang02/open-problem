# Existence of the leading surface term in the example

The obstruction (S1) in [smooth.md](smooth.md) does not require a prior surface expansion. Here we prove that it can occur even when the leading surface coefficient exists and is fixed by a thermodynamic limit. The remainder can be $o(n)$ and still swamp $\log n$ along subsequences.

Take a translation-invariant finite-range ferromagnetic **pair** model containing the two nearest-neighbor directions. Include inverse temperature in its couplings $J_e\ge0$, and write $tJ$ for the uniformly scaled interaction. Assume that at $t=1$ the full-lattice plus state has zero spontaneous magnetization. Under this hypothesis, for each of the domains constructed above,
$$
 S_\Omega=\lim_{n\to\infty}
 \frac{\log Z(D_n;1)-p(1)|D_n|}{n}
 \quad\text{exists and is finite}.                              \tag{S5}
$$
Here $p(t)$ is the bulk pressure. The result holds for real $n\to\infty$, though the obstruction only needs a subsequence of integer $n$.

## 1. Local pattern limits for these domains

For each fixed finite window, the counts of all patterns having at least one occupied and one empty site, divided by $n$, converge. We supply the geometric argument since smoothness by itself need not justify replacing a lattice sum with a continuum integral to logarithmic accuracy.

Cover the boundary by finitely many graph charts with bounded first derivative, using coordinate exchanges and reflections of the grid. Such charts also give a bound $C_\Omega (j+1)n$ for the number of sites at lattice distance at most $j$ from the boundary for $0\le j\le C_\Omega n$, where constants can depend on the upper multiple of $n$. Indeed the tubular neighborhood of a rectifiable curve can be covered by $O(1+n/(j+1))$ squares of radius $O(j+1)$, by walking along the curve. This argument on subarcs bounds the contribution from arcs of total length $\epsilon$, for a fixed window and finitely many discarded arcs, by $O(\epsilon n)+O_\epsilon(1)$. A pattern with both signs must hit a bounded-width neighborhood of the boundary. Subdivide into graph arcs, counting centers by projection to their base interval. At division points an ambiguity of boundedly many columns near each end affects only $O(1)$ centers per endpoint for a fixed window. Equivalently one may first discard short open neighborhoods of the division points.

In our construction the infinite tail of intervals accumulating at zero lies in an arbitrarily short graph arc, by the bounded derivative. After deleting that arc the boundary consists of finitely many analytic pieces and straight segments, with possible nonanalyticity at joining points. Trim arbitrarily short neighborhoods of those points. On a remaining arc write the domain locally as $y<f(x)$ with integer offsets $(a_i,b_i)$ in the chosen window. At center column $l$ write
$$
 T_i(l)=n f((l+a_i)/n)-b_i .
$$
The exact number of center rows for a given occupied set $P$ and empty set $Q$ of offsets is
$$
 \left[\min_{i\in P}\lceil T_i(l)\rceil
        -\max_{j\in Q}\lceil T_j(l)\rceil\right]_+.              \tag{S6}
$$
This uses the open-domain convention, even when a sample is exactly on the boundary. Each column contributes a bounded number.

The ordering of the $T_i$ is determined away from ties, for large $n$, by the ordering of $a_i f'(l/n)-b_i$. On each compact analytic piece there are only finitely many tie locations for distinct offsets unless the arc is a line, since the analytic extension exists across the trimmed endpoints. Delete arbitrarily small neighborhoods of those finitely many points. For a line the ordering, including any ties, is already exact. We are left with finitely many intervals on each of which (S6) is either zero or a fixed difference of two ceilings, by monotonicity of rounding. Summing that difference contributes a constant integer per column from the $b_i$ and a sum of two translates of $\lceil nf(l/n)\rceil$ with opposite signs. The latter telescopes to a bounded number of endpoint values, each of which, divided by $n$, converges. The trimmed sums therefore converge after normalization. The discarded arcs and column sets have arbitrarily small upper normalized counts. This proves the asserted pattern limits.

## 2. The subcritical surface deficit

For a finite set $A$ put
$$
 D_A(t)=|A|p(t)-\log Z(A;t).
$$
At zero coupling this is zero. In the zero-field model write $m_{\infty,e}(t)$ and $m_{A,e}(t)$ for the free infinite- and finite-volume correlations of the endpoints of a bond. For an internal bond $e\subset A$, $m_{\infty,e}\ge m_{A,e}$ by (S3) and exhaustion. The pressure exists by standard tiling with a bounded cost per cut bond. The fundamental formula for $D_A(t)$ is the integral from $0$ to $t$ of
$$
 \sum_{e\subset A} J_e\big(m_{\infty,e}(v)-m_{A,e}(v)\big)
       +\tfrac12\sum_{e\text{ crossing }A}J_e m_{\infty,e}(v).
                                                                 \tag{S7}
$$
A crossing bond has exactly one endpoint in $A$. To justify the bulk part, differentiate a finite free-box pressure, integrate in $v$, then take the thermodynamic limit. Spatial averages of bounded correlations tend to the infinite-volume free correlations by exhaustion and monotonicity, and bounded convergence applies. Half of each incident bond is thus charged to a site. No derivative of the limiting pressure at the endpoint is needed.

For $t<1$ all $0\le v\le t$ are strictly subcritical. Indeed the zero-magnetization hypothesis and monotonicity imply the critical factor is at least one. By [Duminil-Copin and Tassion, Theorem 2.1](https://arxiv.org/pdf/1502.03050#page=9) the full zero-field two-spin function has an exponential bound at $t$, hence uniformly below $t$. The following elementary comparison explains how this bound is used even in sets with arbitrary free edges.

In a square of lattice radius $R$ centered at a site, with any subgraph of the original bonds and couplings weakened to values between zero and $vJ_e$, a plus exterior induces nonnegative fields $b_y$ of bounded size supported in a layer of fixed width. A minus exterior gives the reversed fields. The center magnetization in the positive case is bounded by
$$
 \sum_y b_y\,m_{\infty,\{0,y\}}(t)\le C_t e^{-c_t R}.
$$
Integrate the field derivative and apply [Ding, Song and Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2) to bound the covariance by the zero-field two-spin function of the finite graph. This is at most its full-lattice value by (S3). The same estimate applies within a fixed distance of the center. Ferromagnetic monotonicity couples arbitrary exterior conditions between the extreme ones. Hence fixed local expectations in the center vary by at most $C_t e^{-c_tR}$ under exterior changes. This includes leaving bonds out by modeling absent vertices as isolated spins. A free cut is also bounded by the two field extremes.

For $A=D_n$, the first summands of (S7) at depth $j$ from the boundary are therefore exponentially small in $j$, uniformly in $v\le t$. The layer count in Section 1 bounds the total discarded beyond depth $R$, divided by $n$, by $C_t\sum_{j\ge R}(j+1)e^{-c_tj}$. One can measure depth by distance to the nearest missing lattice site, a local test up to any fixed threshold. For internal bonds use the smaller endpoint depth. Such a shallow layer lies within a comparable distance of the continuous curve, as used in the count. For the retained bonds approximate $m_{A,e}$ by the corresponding free kernel in a large fixed window. The error per term is uniformly exponentially small in that window's radius. At fixed depth threshold the number of retained terms is $O_R(n)$. The approximating expression, including the crossing contribution, is a fixed finite linear combination of mixed pattern counts after integration in $v$. Thus $D_{D_n}(t)/n$ has a finite limit, by first taking $n$ large, then removing the window approximation and depth cutoff.

## 3. Passing to the critical endpoint by gluing

A subcritical correlation length that diverges as $t\uparrow1$ would be unsuitable for a direct summation at criticality. Instead take a large finite free box $B$ containing $A$ and its range neighborhood and define the gluing gain
$$
 G_B(t)=\log Z(B;t)-\log Z(A;t)-\log Z(B\setminus A;t).
$$
For $0\le t<1$ we have
$$
 0\le D_A(1)-D_A(t)\le
             \liminf_{B\uparrow\mathbb Z^2}(G_B(1)-G_B(t)).
                                                                 \tag{S8}
$$
Indeed differentiate the three **finite-volume** terms in $G_B$. Every bond internal to either piece contributes a nonnegative correlation difference by (S3). Omit the terms internal to the complement. Retain all internal differences for $A$ and all crossing contributions with coefficient one. Integrate from $t$ to one and only then send $B$ to the plane for fixed $A$. This dominates (S7), which has coefficient one half on crossing bonds.

On the other hand, give all crossing bonds an extra factor $u\in[0,1]$. Integration in $u$ gives
$$
 G_B(t)= t\sum_{e\text{ crossing } A} J_e
                \int_0^1 m_{B,e}(t,u)\,du .
$$
The local correlations in this expression are uniformly continuous in $t$ at one, **uniformly** in $A,B,u,e$. For every such model the influence on a fixed pair of any spins outside a radius-$R$ square is bounded by a constant times the plus magnetization near its center for the full critical model in that square. This follows from the same extreme exterior coupling, then increasing all nonnegative couplings and positive boundary fields to the full model values by (S3), or by adjoining one ghost for the fields. At the endpoint this bound tends to zero by the hypothesis, without a specified rate. On the remaining fixed square, the variation of correlations is bounded by $C_R|1-t|$ from differentiation, uniformly over all weakened couplings. First choose $R$ large and then $t$ close to one.

The number of crossing bonds for $D_n$ is $O(n)$. It follows from (S8) that
$$
 0\le (D_{D_n}(1)-D_{D_n}(t))/n\le \omega(t),\qquad
                  \omega(t)\to0\quad(t\uparrow1).
$$
Thus the already established limits below one imply (S5).

## 4. Application and dependency

For the nearest-neighbor critical square lattice the vanishing of the plus magnetization is classical. It also follows from critical FK annular crossings with arbitrary wiring in [Duminil-Copin, Hongler and Nolin](https://arxiv.org/pdf/0912.4253), since independent-of-wiring lower bounds on separating dual circuits across successive annuli make the wired one-arm probability tend to zero. Hence the example has an actual surface coefficient there.

For the isotropic square lattice with a sufficiently weak **equal positive pair coupling along both diagonals**, the zero-magnetization hypothesis on the massless branch also follows using [OpenAI, Theorem 1.1](https://github.com/openai/math/blob/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/Conformal-universality-of-bulk-Ising-correlations-under-weak-interactions-September-23-2026/paper.pdf), with the preprint qualification in the [overview](README.md). Apply its one-spin result at the center of a disk with plus exterior. The unscaled center mean tends to zero, bounding the infinite-volume plus mean from above. The upper and lower states then coincide by monotone coupling, so the periodic plane state agrees with the free and plus states. The plane two-spin result gives a nonzero power-law amplitude, excluding strict subcriticality by the exponential estimate cited above. Thus this branch is critical in the thermodynamic sense for these pair interactions. This last use of the preprint serves to establish existence of the first-order coefficient at the nonplanar critical point. **The obstruction (S1) for positive diagonal pairs already holds at every finite positive temperature independently of this input.**

In particular a lattice boundary with a well-defined leading contribution can still have an unbounded remainder on scales much greater than logarithmic. The result concerns the ordinary expansion after subtraction of that leading term. It does not preclude a logarithmic anomaly after a more detailed prescription of mesh-dependent corrections.
