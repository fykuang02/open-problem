# A direct Itô proof of the Brownian spectral light cone

Feng-Yuan Kuang (Huazhong University of Science and Technology)
[PC-015928](https://openrsi.foundation/openrsi-physics/commons/p/PC-015928/) · OpenAI Codex assisted with research, proofs, writing and checks.

[Qian, #7396](https://github.com/OpenRSI-Foundation/physics-commons/issues/7396) introduced the swap argument and the connected supports used below. Its [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/fdd01d1dadd3a5cbd043b6deb0dbdc8b3362a9a9/problems/PC-015928-result/proof.md) treats gates and sketches convergence to Brownian motion. Here is a continuous proof including predictable noise amplitudes and a tail bound in any prescribed moment of order at least two. The latter uses a higher power of the Schatten norm. See [Chen](https://arxiv.org/abs/2103.09186) for the moment method.

## Theorem

On any finite graph of maximum degree $\Delta$, let local dimensions be at most $D\ge2$. Each support $e$ has size at most $b\ge2$ and diameter at most $R\ge1$. Let $B_{ea}$ be independent real Brownian motions (finitely many). For predictable bounded Hermitian $H_{ea}(t)$ supported on $e$ take

$$
dU=-i\sum_{e,a}H_{ea} U\,dB_{ea}
-\tfrac12\sum_{e,a}H_{ea}^2U\,dt,\qquad U(0)=I .
$$

This linear Itô equation has a unique continuous solution by bounded-coefficient Picard iteration, and the product rule gives $d(U^*U)=0$. For constant matrices it is exactly the unitary Stratonovich evolution. For adaptive matrices the Itô equation defines the model. Assume deterministic integrable bounds
$$
 {\bf E}_g\|\sum_a g_a H_{ea}(t)\|_\infty^2\le v_e(t),\qquad
 V=\int_0^T\max_i\sum_{e\ni i}v_e(t)\,dt<\infty
$$
a.s. almost everywhere, using fresh independent standard normals. Write $Z$ for the supremum of $\|[U(t)^*O_x U(t),A_y]\|_\infty$ over $0\le t\le T$, all $y$ at distance at least $r$ from fixed $x$, and both single-site operator unit balls. For $q\ge2,\mu>0$,

$$
 \|Z\|_{L^q}\le C\exp\{C(q+\log D)V-\mu r\},
$$

where $C$ depends only on $b,R,\Delta,\mu$. Thus multiplying the bound by $\delta^{-1/q}$ suffices outside probability $\delta$. Intensity proportional to $\eta^2$ gives speed $O((1+\log D)\eta^2)$ at fixed $q$. All constants are volume independent. No infinite-volume flow construction is needed here.

## Continuous support equations

Choose an even $p\in[\max(2,\log D),\max(2,\log D)+2]$, and integer $l=\lceil q\rceil+1$. Work conditionally from a deterministic block start with fresh propagator $W$ starting at identity. Add a spectator copy of site $i$ and start with its swap $S_i$. For each label $S\ni i$ put $Y_S(0)=1_{S=\{i\}}S_i$ in block time. Set

$$
 B_{S,e}=\sum_{F\ni i,\ F\cup e=S,\ F\cap e\ne\emptyset}Y_F,
 \qquad L_H X=-i[H,X].
$$

For $e\subset S$ including equality add to $dY_S$ the terms
$$
 \sum_a L_{H_{ea}}B_{S,e}\,dB_{ea}
 +\tfrac12\sum_a L_{H_{ea}}^2 B_{S,e}\,dt .
$$
(The Brownian motions have indices $ea$, with no set $S$.) This finite linear system preserves Hermiticity and support on $S$ plus the spectator. Summation over $S$ gives the Itô equation of $W S_i W^*$ since disjoint commutators vanish. Uniqueness proves equality. Only connected labels in the distance-$R$ graph occur by triangularity.

Use normalized trace Schatten norms. At nonzero Hermitian $Y$, for $f(Y)=\|Y\|_p^l$,
$$
 |Df[Z]|\le l\|Y\|_p^{l-1}\|Z\|_p,\qquad
 D^2f[Z,Z]\le l(p+l)\|Y\|_p^{l-2}\|Z\|_p^2 .
$$
Differentiate $(\operatorname{tr}Y^p)^{l/p}$. The first and second inner derivatives have respectively $p$ and $p(p-1)$ terms bounded by trace Hölder. Drop the outer second derivative if negative. At zero the function extends $C^2$ by homogeneity since $l>2$. This also avoids any regularization limit.

For one support the drift and Hessian contractions in Itô's formula can each be averaged using a **single** $H=\sum g_aH_{ea}$, by bilinearity. They are bounded above in sum by
$$
 2l v_e\|Y_S\|_p^{l-1}\|B_{S,e}\|_p+
 2l(p+l)v_e\|Y_S\|_p^{l-2}\|B_{S,e}\|_p^2 .
$$
To avoid raising the predecessor count to $l$, use the following normalization. For $x_S={\bf E}_{start}\|Y_S\|_p^l$, write $a_S=x_S^{2/l}$. Hölder in probability and Minkowski bound the two terms in $x'_S$ by replacing each norm by its $L^l$ norm. Differentiate $(x_S+\epsilon)^{2/l}$, use $2uv\le u^2+v^2$ and $(\sum u_j)^2\le 2^b\sum u_j^2$ for these predecessors. Integration and $\epsilon\downarrow0$ give the integral comparison
$$
 a_S(t)\le a_S(0)+C_b(p+l)\int_0^t\sum_{e\subseteq S}v_e(s)
 \sum_{F\ {\rm in}\ B_{S,e}} a_F(s)\,ds ,
 \qquad C_b=16\cdot 2^b .
$$
Finite-dimensional linear equations with bounded coefficients have all finite moments on finite intervals (apply Itô to even powers of the Euclidean norm up to first exit and use Gronwall). Hence the martingale terms have zero expectation. All comparisons persist if every coefficient is stopped at a common hitting time.

## Ordered integrals and maxima

Take blocks with $(p+l)\int\max_i\sum_{e\ni i}v_e\le u$ for a small fixed $u$. Iterate the positive comparison by variation of constants. For $s=|S|$ diagonal exponentials cost at most $e^{C_bsu}$ over the successive disjoint time segments, since all labels are subsets of $S$. Each strict step removes 1 through $b-1$ sites backwards, with at most $2^b$ choices for each $e$. Bounding all support sums by those in $S$, the ordered integral is a simplex integral of a product of the same scalar function, giving
$$
 a_S(t)\le M_s=e^{C_bsu}
 \sum_{k=\lceil(s-1)/(b-1)\rceil}^{s-1}
 \frac{(2^b C_b s u)^k}{k!}.
$$
Stopping at first passage of $\|Y_S\|_p$ above $z$ gives probability at most $\min(1,M_s^{l/2}z^{-l})$. Integration gives an $L^q$ maximum at most $(l/(l-q))^{1/q}\sqrt{M_s}\le 3\sqrt{M_s}$. Conversion to operator norm costs $D^{(s+1)/p}\le e^{s+1}$.

Let $\nu=\mu+\log(\Delta+2)$ and
$K_{ij}=2\sum_{S\ni i,j}\sup_t\|Y_S(t)\|_\infty$ in this block. The weighted row sum of $I+K$ has conditional $L^q$ norm bounded by a fixed $B$. Indeed a rooted tree walk counts at most $K_0^{s-1}$ connected sets of size $s$ for fixed $K_0$ depending on the enlarged degree. Multiply the maximum bound by $2s K_0^{s-1}e^{\nu R(s-1)}$ and sum. For $s>1$, $s/k\le2(b-1)$ and $k!\ge(k/e)^k$, so the series converges uniformly by decreasing $u$.

## Composition

Write $\delta_i(X)=\|[X\otimes I,S_i]\|_\infty$. Replacing site $i$ by normalized trace costs at most $\delta_i(X)$ by tracing out the spectator after swapping. Erasing $S$ costs at most $\sum_{j\in S}\delta_j(X)$ by telescoping. The erased operator commutes with $Y_S$, giving $\delta_i(W^*XW)\le\sum_j K_{ij}\delta_j(X)$. Thus $Z$ is at most four times the sum of the distant $(y,x)$ entries of the chronological product of $I+K$ (identity permits skipped blocks). This uses $\delta_j(O_x)\le2\,1_{j=x}$ and erasing $y$.

For each row of the product, condition on the start of its last block. The triangle inequality for distances bounds its weighted sum by the preceding weighted entries times the respective last weighted row sums, summed over intermediate sites. Conditional Minkowski then costs at most $B$ times the preceding weighted row sum. Iterating bounds the row norm by $B^m$ with $m\le1+(p+l)V/u$. Sum $4B^m e^{-\nu d(y,x)}$ over distant sites to conclude.

The finite check tests both Itô contractions for noncommuting noise and the support bookkeeping, using NumPy.

## Verification

Run `python -B check.py` with Python 3 and assertions enabled. [Recorded output](check_output.txt) · [Research log](log.md).
