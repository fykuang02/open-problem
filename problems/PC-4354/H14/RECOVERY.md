# H14 · Recovering exact particle counts and controlling long wavelengths

## Statement

Use the periodic square with $6\mid L$, $V=L^2$, hopping one, nearest neighbors only and $U=4$. Write $E=H/V$, $r=5/12$, and
$$
 \Delta_x=\frac1{4\sqrt2}\sum_{|u|=1}\eta_u
 (c_{x\uparrow}c_{x+u,\downarrow}-c_{x\downarrow}c_{x+u,\uparrow}),
 \qquad B_q=\frac1V\sum_x e^{iq\cdot x}\Delta_x,\qquad B=B_0 .
$$
Here $\eta$ is $+1$ on horizontal steps and $-1$ on vertical steps. We use $\|\Delta_x\|\le1$, obtained by writing the neighbor sum for each spin as twice a normalized annihilator. Each $\Delta_x$ is even in fermion parity, is supported on at most five sites and lowers each spin count by one.

Let $(a,b)\in\mathcal K$ be a limit of $(\langle E\rangle,\langle B\rangle)$ in periodic states with each **mean** spin density equal to $r$. No concentration of their counts is assumed. For any positive integers $k=k(L)$ with $k=o(L)$, including constant $k$, there are states on every sufficiently large admissible torus with **exact** $N_\uparrow=N_\downarrow=rV$ satisfying
$$
\begin{aligned}
 |\langle E\rangle-a|&=O(k/L),\\
 |b|^2-O(k/L)\ \le\ P=\langle B^\dagger B\rangle
 &\le |b|^2+O(k/L+1/k^2),\\
 R=\sum_{j\in\mathbb Z^2\setminus\{0\}}\frac{2^{-\|j\|_1}}8
       \langle B_{2\pi j/L}^\dagger B_{2\pi j/L}\rangle
 &=O(k/L+1/k^2).
\end{aligned} \tag{1}
$$
All constants are uniform in $(a,b)$ and $k$. The sum includes indices that fold back to zero momentum. The recovered states may be mixed. The construction makes no assertion that they are finite-volume ground states.

## 1. Local input

Average the defining sequence over translations and total fermion parity. These operations preserve the two means and $(\langle E\rangle,\langle B\rangle)$. Taking a diagonal subsequence on finite sets gives a translation-invariant even state with spin densities $r$, $\langle\Delta_x\rangle=b$, and $\langle h_x\rangle=a$ for
$$
 h_x=4n_{x\uparrow}n_{x\downarrow}
 -\sum_{u\in\{(1,0),(0,1)\},\sigma}
 (c_{x\sigma}^\dagger c_{x+u,\sigma}+c_{x+u,\sigma}^\dagger c_{x\sigma}).
$$
Indeed, finite-region density matrices form compact sets and the restriction identities persist in the limit. We use only these local marginals, with no assumption of clustering.

For a rectangle $S$ of longest side $d$ let $H_S$ include all sites of $S$ and only its internal bonds. Let $D_S$ be the sum of $\Delta_x$ over centers $x$ whose full five-site support lies in $S$. For its initial marginal,
$$
 \big|\langle H_S\rangle-a\,|S|\big|\le4d,\qquad
 \big|\langle D_S\rangle-b\,|S|\big|\le4d .
$$
In these expressions $|S|$ denotes the number of sites. At most $2d$ forward bonds leave the rectangle, each of norm at most two after summing spins. At most $4d$ centers are omitted. The spin means are exactly $r|S|$.

## 2. A rectangle with a narrow range of counts

We construct an even state on $S$ with the following properties.
$$
\begin{aligned}
 \big|\langle H_S\rangle-a\,|S|\big|&\le1000d,\qquad
 \big|\langle D_S\rangle-b\,|S|\big|\le1000d,\\
 \langle N_{S,\sigma}\rangle&=r|S|,\qquad
 \big|N_{S,\sigma}-r\,|S|\big|\le80d \quad\text{on the occupied count sectors}.
\end{aligned} \tag{2}
$$
The last bound concerns the support of the state, including when there are coherences between its count sectors.

**A coarse measurement.** For any active rectangle $T$ let $s$ be its longest side. For each spin independently, partition the integers into intervals of $s$ consecutive integers with origin chosen uniformly modulo $s$. Project onto the two count intervals and retain the two origins and the two outcomes as labels. Each conditional state of positive probability has spin counts supported in intervals of width at most $s-1$. The nonselective operation preserves both means and $\langle H_T\rangle$. It multiplies $\langle D_T\rangle$ by exactly $(1-1/s)^2$. Indeed the only blocks seen by $D_T$ differ by one in **each** spin count, and each offset separates such a pair with probability $1/s$. We use the full integer partitions also near zero and full occupancy. The change in the expectation of $D_T$ is bounded by $2|T|/s\le2s$. Parity is preserved.

**Reducing the number of unresolved rectangles.** At a given stage use these measurements on all active rectangles inside the one original $S$. The initial weights for each rectangle are its measurement probabilities. Vary the weights of the conditional states with one normalization per active rectangle, preserving just five more real numbers summed across the active rectangles.
$$
 \sum_T\langle H_T\rangle,\quad
 \operatorname{Re}\sum_T\langle D_T\rangle,\quad
 \operatorname{Im}\sum_T\langle D_T\rangle,\quad
 \sum_T\langle N_{T,\uparrow}\rangle,\quad
 \sum_T\langle N_{T,\downarrow}\rangle.
$$
Use the values **after** the coarse measurements. There is a feasible point by construction. With $p$ active rectangles, an extreme point of this bounded polytope has at most $p+5$ positive weights. Otherwise the corresponding columns of the equality matrix are linearly dependent, permitting a small perturbation of either sign. Each rectangle needs at least one positive weight. Hence at most five rectangles retain more than one positive weight. Keep the resulting mixtures independently on the rectangles. All quantities just constrained are sums of single-rectangle expectations.

Freeze the rectangles with a single positive weight. For each remaining rectangle that is larger than a single site, split each nonsingleton side as evenly as possible and start the next stage with the child marginals of its mixture. Replace the children by their product, keeping the previously frozen rectangles unchanged. A remaining single site is frozen in its mixture, with count width at most one. At every split the two counts add exactly. At most $2s$ internal bonds are cut, and at most $4s$ previously retained pair centers are lost. Thus changing from the parent's observables to the sums of child observables costs at most $4s$ each for $H$ and $D$. Restoring these terms in the final state costs at most the same amount again. Only uniform norm bounds on the cut terms are used. Even states on disjoint regions admit a fermionic product state, and even observables in separate regions factorize there.

**Accounting.** Begin with $S$ and continue until all rectangles are frozen. At each positive depth there are at most $5\cdot4=20$ active rectangles. A rectangle at depth $j$ has longest side at most $\lceil d/2^j\rceil$. The sum of all active longest sides over the recursion is at most
$$
 20\sum_{j=0}^{\lceil\log_2 d\rceil}\lceil d/2^j\rceil\le80d .
$$
Here the geometric sum before rounding is at most $2d$, and the number of summands is at most $2d$. The accumulated errors for $H,D$ are bounded by $4d+(4+4+2)80d<1000d$ each. Every frozen rectangle has a count interval for each spin of width at most its longest side. The product has total width at most $80d$ in each spin, and its preserved mean lies in that interval. This proves (2). Only the total means on $S$ are preserved. Individual frozen pieces need not have density $r$.

## 3. Product on the torus

Divide each coordinate of the torus into $k$ consecutive intervals of lengths $\lfloor L/k\rfloor$ or $\lceil L/k\rceil$. Take the independent product $\omega$ of the states in (2) on the resulting $k^2$ rectangles $S$. Each longest side $d_S$ is at most $2L/k$ and their sum is at most $2kL$. At most $2kL$ seam bonds need to be restored, including the periodic seams, and at most $4kL$ omitted pair centers. Thus
$$
 |\omega(E)-a|,\ |\omega(B)-b|\le2004\,k/L,\qquad
 |N_\sigma-rV|\le160kL
 \quad\text{on the occupied count sectors}. \tag{3}
$$

Put $q=2\pi j/L$ and $C_q=V^{-1}\sum_S D_{S,q}$, where $D_{S,q}$ uses the same centers as $D_S$ with phase $e^{iq\cdot x}$. Then $\|C_q-B_q\|\le4k/L$, and both norms are at most one. Independence of the rectangles and disjoint even supports give
$$
 0\le\omega(C_q^\dagger C_q)-|\omega(C_q)|^2
 \le\sum_S |S|^2/V^2\le4/k^2 . \tag{4}
$$
Consequently $\omega(B^\dagger B)\ge|\omega(B)|^2\ge|b|^2-4008k/L$. Its upper bound in (1) follows from (3)–(4) and the norm estimate for the omitted centers.

For $j\notin L\mathbb Z^2$ the sum of the phases on the full torus is zero. In each rectangle replace the phase by its value at a chosen site of that rectangle. The pointwise error is at most $4\pi\|j\|_1/k$, using coordinates in the consecutive intervals. Make this replacement both for $\omega(D_{S,q})$ and for the scalar comparison $b\sum_{x\in S}e^{iq\cdot x}$. By (2),
$$
 |\omega(C_q)|\le 2000 k/L+8\pi\|j\|_1/k .
$$
For nonzero $j\in L\mathbb Z^2$ this same bound holds by $\|C_q\|\le1$ and $\|j\|_1\ge L$. For $0\le z\le1$ and $z\le u+v$ with $u,v\ge0$ one has $z^2\le u+vz\le u+(z^2+v^2)/2$. Apply this with $z=|\omega(C_q)|$, then restore the omitted centers in (4) at cost at most $8k/L$. Uniformly for every $j\ne0$,
$$
 \omega(B_q^\dagger B_q)\le 4008\,k/L+(4+128\pi^2\|j\|_1^2)/k^2. \tag{5}
$$
For $t=0,1,2$ the one-dimensional sums $\sum_{n\in\mathbb Z} |n|^t 2^{-|n|}$ are $3,4,12$, respectively, with $0^0=1$. The weights in $R$ therefore sum to $(3^2-1)/8=1$ and their $\|j\|_1^2$ moment is $(2\cdot12\cdot3+2\cdot4^2)/8=13$. This proves the estimate for $R$ in the product state. No limit has been exchanged with an uncontrolled set of momenta.

## 4. Restoring both particle counts

Measure the two total counts and average over all outcomes. This leaves $E$ and every $B_q^\dagger B_q$ unchanged in expectation. In each outcome correct the spin counts one particle at a time. On a set of $M$ sites, for a density matrix $\rho$ of definite spin count $n=n_\sigma$ use
$$
 \mathcal T^-_\sigma(\rho)=\frac1n\sum_x c_{x\sigma}\rho c_{x\sigma}^\dagger,\qquad
 \mathcal T^+_\sigma(\rho)=\frac1{M-n}\sum_x c_{x\sigma}^\dagger\rho c_{x\sigma}.
$$
These trace-preserving operations on the indicated sector decrease or increase the selected count by one and preserve the other count. For an even observable $A$ supported on at most $s$ sites the change of expectation is bounded by $2s\|A\|$ divided by the relevant denominator. In the removal case subtract the old expectation by using $\sum_x n_{x\sigma}=n$ on the initial sector. The difference is the expectation of $\sum_x c_{x\sigma}^\dagger[A,c_{x\sigma}]/n$. All terms outside the support vanish. For addition use the vacancy number in the same calculation.

Here $M=V$. Throughout the correction both denominators are at least $V/3$ for sufficiently large $L$, by (3) and $k=o(L)$. Each step changes $\langle E\rangle$ by at most $72/V$ by summing its on-site and two-site terms. Each $\Delta_x^\dagger\Delta_y$ has norm at most one and support on at most ten sites. Thus each step changes every $\langle B_q^\dagger B_q\rangle$ by at most $60/V$, including for momenta that depend on $L$. The number of steps in any outcome is bounded by $320kL$. Mixing the corrected outcomes gives an exact-count state with all assertions of (1). The mean of $B$ itself vanishes after projection. Its role in (3) was to lower-bound a count-preserving observable **before** projection.

For clarity, once $k/L\le1/1920$, the denominator condition follows directly from (3). One choice of explicit constants after correction is
$$
\begin{aligned}
 |\langle E\rangle-a|&\le25044\,k/L,\\
 |b|^2-23208\,k/L&\le P\le |b|^2+23208\,k/L+4/k^2,\\
 R&\le23208\,k/L+(4+1664\pi^2)/k^2 .
\end{aligned}
$$
For the upper estimate on $P$, use $|\omega(C_0)-b|\le 2000k/L$ and the bound $8k/L$ for restoring the missing centers. For $R$ use (5) and the second moment 13. The two channel costs per step are multiplied by $320kL$.

## 5. Energy limit

Write $e=\min_{(a,b)\in\mathcal K}a$ and let $e_L$ be the minimum of $E$ with both counts fixed at $rV$. The set $\mathcal K$ is nonempty and compact by the uniform bounds on both coordinates and a diagonal choice from the sequences realizing their limit points. Applying (1) at $k=1$ and a minimizing point gives $e_L\le e+O(1/L)$. For the other direction tile arbitrarily large square tori by identical copies of the even density matrix of a minimizing $L$-square. Removing periodic bonds within each square and adding the bonds between squares costs at most $8L$ per square, since each set has $2L$ bonds of norm at most two. The means are exactly preserved. At least one limit point of the resulting energy and pair expectation lies in $\mathcal K$, with energy at most $e_L+8/L$. Thus $e_L=e+O(1/L)$. This argument requires neither density differentiability nor an equivalence-of-ensembles assumption.
