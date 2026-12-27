# H17 · An explicit upper bound on the coexistence endpoint

This is an independent upper bound for the thermodynamic definition in [CRITERION.md](CRITERION.md). It allows $d_*=0$. The proof is independent of Goel’s phase separation argument. The logarithmic loss below makes the asymptotic bound weaker than the endpoint asymptotics reported in [Goel's fixed-coupling preprint](https://github.com/david44hello/paper_hubbard-model-phase-separation-from-zero-doping/blob/f9bb806dab733fc60dcda32fc591174e9c293ae1/paper/hubbard_model_undoped_and_hole_rich_v1.tex#L116-L123). We obtain explicit finite thresholds.

## 1. Bounds

Set $t=1$, $U\ge16$, $z=U/2$. Use the [centered Hamiltonian](CRITERION.md) $H^c$ and fixed total deficit $h\ge0$ on an even square torus of side $L\ge4$, $V=L^2$, with unrestricted spin. First take the thermodynamic limit at fixed $U$ and fixed net hole density $d$. Let $e$ be the resulting centered energy per site and $d_*$ the right endpoint of the maximal affine interval from zero, taking $d_*=0$ if there is no such positive interval. Define
$$
 w=U-9,\quad C=5/w,\quad
 \lambda=2\sqrt{10\pi/w}+7/w,\quad
 H_j=\sum_{k=1}^j k^{-1},\qquad A_l=1+\frac{2}{\pi}H_{l-1}.
$$
For **every** $0<d\le d_*$ and each integer $l\ge2$ we obtain
$$
 \boxed{\max\left\{4\left(1-\frac{\sin(\pi d)}{\pi d}\right),
 \ \frac{1-1/(l^2d)}{A_l l^2}\right\}\le
 \lambda(d):=2\sqrt{10\pi/w}+\frac{\min(7,2/d-3,4/d-9)}{w}\le\lambda .}
 \tag{E1}
$$
In particular $d_*=O((\log U)/\sqrt U)$ as $U\to\infty$. Indeed when $0<\lambda\le1$, either $d_*\le\lambda$ or, taking $l=\lceil\sqrt{2/d_*}\rceil$ so $2/d_*\le l^2\le6/d_*$, we get
$$
 d_*\le12\lambda\left(1+\frac2\pi+\frac1\pi\log(2/\lambda)\right)
 \tag{E2}
$$
by $H_{l-1}\le1+\log(l-1)$. The displayed bound also holds in the first case. The first term in (E1) gives the first twelve rows below. The last three use the second term with $l=12,34,100$, respectively. All are verified by [the rational certificate](check_endpoint.py).

| $U$ at least | Strict upper bound for $d_*$ |
|---:|---:|
| 16 | $91/100$ |
| 18 | $21/25$ |
| 24 | $29/40$ |
| 32 | $161/250$ |
| 64 | $127/250$ |
| 68 | $1/2$ |
| 144 | $2/5$ |
| 825 | $1/4$ |
| 1951 | $1/5$ |
| 12220 | $1/8$ |
| 29537 | $1/10$ |
| 466431 | $1/20$ |
| $10^8$ | $7/500$ |
| $10^{10}$ | $17/10000$ |
| $10^{12}$ | $97/500000$ |

These are exclusion bounds on the length of an interval starting at half filling. They put no restriction on possible affine intervals starting at a positive density. In particular the row at one eighth says nothing at $U=8$.

## 2. A comparison with hard-core hopping

Let $D$ count the doubly occupied sites. There are $h+D$ empty sites. Call a site active when it is empty or doubly occupied, and put $J=h+2D$. The centered potential is $zh+UD$. Split the hopping into moves preserving $D$ and moves changing it by one.

### Creation and removal of a double and an empty site

Fix a normalized vector. In this paragraph expectations denote its quadratic forms. Split the vector by the entire occupation pattern of singles, doubles and empty sites, retaining all spins and their phases. For each ordered neighboring pair $x,y$, the part of the hop from two singles to a double at $x$ and an empty site at $y$ has square modulus operator $2S_{xy}$ on that input pattern, where $S_{xy}$ is the two-spin singlet projector. Indeed the two antiparallel spin states map to the same final state with opposite signs and unit coefficients, up to a common fermionic sign. Aligned spins are blocked. The sign is common up to this relative minus by ordering both sites first. Take $S_{xy}=0$ outside the two-single subspace.

Let $r_x$ denote the number of empty neighbors of $x$ in the source pattern. In the target pattern the number $k_x$ of such neighbors is $1+r_x$. For a specified target, $x,y$ determine the input pattern uniquely. Summing the squared target norms with weight $1/k_x$ over incoming pairs therefore costs at most $\langle D\rangle$, since each such double at $x$ has $k_x$ choices of empty neighbor. Applying Cauchy with the reciprocal weight $1+r_x$ on the source singlet norms yields, **including the reverse directions**,
$$
 |\langle T_{\rm change}\rangle|
 \le 2\sqrt{2}\sqrt{\mathcal A\langle D\rangle}
 \le w\langle D\rangle+2\mathcal A/w,\qquad
 \mathcal A=\sum_x\sum_{y\sim x}\langle (1+r_x)S_{xy}\rangle .
$$

For each single center $x$ with $s$ single neighbors, the sum of its singlet projectors is at most $(s+1)/2$. In fact it is $s/4-\boldsymbol S_x\cdot\boldsymbol J$ for neighbor spin $\boldsymbol J$. In a sector of total neighbor spin $j\le s/2$, coupling to spin $1/2$ gives $\boldsymbol S_x\cdot\boldsymbol J\ge-(j+1)/2$ by expanding the square of the total spin. One can also see the same bound directly. For distinct bonds at the same center their singlet projectors obey $P_iP_jP_i=P_i/4$ by contracting two normalized singlets, so $\|P_iP_j\|=1/2$. For $Fv=(P_i v)_i$ the block norm row sum of $FF^\dagger$ is at most $1+(s-1)/2$ when $s\ge1$, and $F^\dagger F=\sum_i P_i$. The case $s=0$ has zero projector sum. As $s\le4-r_x$ and $r_x$ is integral,
$$
 (1+r_x)(5-r_x)\le\min(5+3r_x,\ 7+r_x,\ 9).
$$
Sum the three bounds separately over the $V-J$ single centers and use $\sum_{x\ {\rm single}}r_x\le4(h+D)$. This gives
$$
 2\mathcal A\le\min\{5V+7h+2\langle D\rangle,\
  7V-3h-10\langle D\rangle,\ 9V-9h-18\langle D\rangle\}.
$$
In particular the conversion cost is at most
$$
 (U-8)\langle D\rangle+V B(h/V),\qquad
 B(d)=\min(5+7d,7-3d,9-9d)/w ,
$$
since $w+2/w\le U-8$. These bounds make no assumption of independence of the spin state and the charge pattern.

### Movement of the active sites

At fixed $J$ a preserving move exchanges an active site and a single neighbor. Group amplitudes by the active set $S$ of size $J$, writing $u(S)$ for the Euclidean norm of all amplitudes in the group. On a given exchange bond the map of basis configurations is a signed bijection. An empty site takes the electron of its neighbor. A double transfers the only allowed spin to the single site. The reverse move recovers the original configuration. Hence the hopping quadratic form is bounded below by $-\langle u,T_Ju\rangle$, where $T_J$ is the adjacency matrix on size-$J$ subsets with moves to vacant neighbors. This step discards signs only through a lower bound.

Write $P_L(J)=\min\operatorname{spec}(4J-T_J)$. The scalar $4J$ also denotes the corresponding multiple of the identity. Since $4J=4h+8D$, collecting the estimates yields
$$
 E_L(h)\ \ge\ (z-4)h-V B(h/V)+\min_{J\ge h}P_L(J)
 \tag{E3}
$$
with $J\le V$. The actual parity restriction may be dropped in this lower bound. The kinetic correction $P_L(J)$ is nonnegative by the maximum row count. In particular $e(0)\ge-C$.

## 3. Two lower bounds on the correction

**Rows and columns.** Remove the $L$ seam bonds from the horizontal part of $T_J$, at operator norm cost at most $L$ because a single hard-core bond has norm one. On an open row with $j$ particles the largest eigenvalue is $\sum_{k=1}^j 2\cos(\pi k/(L+1))$. In increasing order of positions the exterior-power basis of $j$ fermions has positive matrix elements for adjacent moves to unoccupied sites, since no position is passed. Thus this is the sum of the largest one-body eigenvalues, whose sine eigenvectors satisfy the open boundary conditions. The sum differs from $(2L/\pi)\sin(\pi j/L)$ by $O(1)$ uniformly in $j$ by the Lipschitz Riemann sum estimate. The row counts are conserved for horizontal motion. Concavity of $\sin(\pi x)$ on $[0,1]$ bounds the sum over rows by $(2V/\pi)\sin(\pi J/V)+O(L)$. The vertical part obeys the same bound independently. The resulting lower bound
$$
 P_L(J)\ge 4J-(4V/\pi)\sin(\pi J/V)-O(L)
 \tag{E4}
$$
has a nondecreasing main term in $J$.

**Two-dimensional exclusion.** We use a point constraint on the open $l$ by $l$ square. If $f$ vanishes at some site $w$, then
$$
 \sum_x|f(x)|^2\le A_l l^2\sum_{\langle xy\rangle}|f(x)-f(y)|^2 .
 \tag{E5}
$$
To see this, use the orthonormal cosine eigenvectors for the open graph Laplacian. In one coordinate $x=0,\ldots,l-1$ they are the constant $1/\sqrt l$ and $\sqrt{2/l}\cos(\pi p(x+1/2)/l)$ for $1\le p<l$, by direct substitution and cosine orthogonality. Denote the products by $\phi_{pq}$, the coefficients by $a_{pq}$, and the eigenvalues by
$$
\nu_{pq}=4\sin^2(\pi p/(2l))+4\sin^2(\pi q/(2l)).
$$
Write $\mathcal E$ for the gradient sum in (E5). Nonconstant coefficients contribute at most $l^2\mathcal E/4$ to the squared norm by $\sin t\ge2t/\pi$ on $[0,\pi/2]$. Using $f(w)=0$ and Cauchy gives
$$
 |a_{00}|^2\le l^2\mathcal E\sum_{(p,q)\ne(0,0)}\frac{|\phi_{pq}(w)|^2}{\nu_{pq}} .
$$
For nonzero indices,
$$
\nu_{pq}^{-1}\le \frac{l^2}{\pi^2(p^2+q^2)}+\frac14 .
$$
Indeed $\tan t\ge t$ implies $\sin^2 t\ge t^2/(1+t^2)$, and one may enlarge both denominators to $1+(\pi/(2l))^2(p^2+q^2)$. The last $1/4$ costs at most $1/4$ by completeness. For the first term sum by $k=\max(p,q)$. Squared eigenfunctions are at most $2/l^2$ on the two index axes and $4/l^2$ otherwise. Counting the corner once gives at most
$$
 \frac4{\pi^2}\left(\frac1{k^2}+2\sum_{j=1}^k\frac1{k^2+j^2}-\frac1{2k^2}\right)
 \le \frac2{\pi k}+\frac2{\pi^2 k^2}
$$
per shell by comparison with the integral from zero to $k$. Since $\sum_{k\ge1}1/k^2\le2$ and $1/4+1/4+4/\pi^2<1$, this proves (E5).

Now use $L$ a multiple of $l$ and tile by these squares. Represent a normalized subset vector by the symmetric function $u(\{x_1,\ldots,x_J\})/\sqrt{J!}$ on ordered tuples with distinct coordinates, extended by zero to collisions. The form of $4J-T_J$ is exactly the sum of the one-coordinate gradient forms on the full torus over all coordinates and all fixed choices of the other coordinates. The diagonal counts four neighbors per coordinate including forbidden hops, and the off-diagonal sum preserves the subset adjacency with the normalization shown. Drop gradients across tile boundaries. For each moving coordinate apply (E5) on every tile containing another coordinate, since collision there forces a zero. For every collision-free tuple, at most $V/l^2$ coordinates are alone in their tile. Summing gives
$$
 P_L(J)\ge\frac{J-V/l^2}{A_l l^2}.
 \tag{E6}
$$
This bound, too, is nondecreasing on the right. The thermodynamic energy exists through all even sizes by [the tiling proof](CRITERION.md), so each fixed $l$ may use its own subsequence.

## 4. Cancellation of the unknown half-filled energy

For any $0<x\le\pi/4$, a completely spin-polarized trial has
$$
 e(x)\le (z-4)x+2\pi x^2 .
 \tag{E7}
$$
Fill the up-spin band except for a disk of missing momenta about $(\pi,\pi)$, with periodic distance and radius $\sqrt{4\pi x}\le\pi$. The filled band has kinetic energy zero. Each removed mode at displacement $k$ costs $-2(\cos k_1+\cos k_2)\le-4+|k|^2$. The disk has normalized area $x$ and normalized integral of $|k|^2$ equal to $2\pi x^2$. Riemann sums suffice since its boundary has area zero. No double occupation occurs.

Write $P(d)$ for the maximum of the two per-site lower bounds from (E4) and (E6) at $J/V=d$. By (E3),
$$
 e(d)\ge(z-4)d-B(d)+P(d).
$$
Set $x=\sqrt{C/(2\pi)}\le\pi/4$ for $U\ge16$ (in fact $x<4/9$ since $\pi>3$). If $x\le d\le d_*$ then
$$
 e(d)=(1-d/x)e(0)+(d/x)e(x)
 \le (z-4)d+C(d/x-1)+2\pi dx .
$$
The negative coefficient of $e(0)$ permits its lower bound $-C$. Combining the two inequalities cancels the constant term and gives $P(d)/d\le C/x+2\pi x+(B(d)-C)/d=\lambda(d)$.

If $0<d<x$, the first term of (E1) is at most $2\pi^2 d^2/3\le2\pi d$ by $\sin v\ge v-v^3/6$ and $x\le\pi/4<3/\pi$. The second is nonpositive or at most $1/l^2<d$. Finally $2\pi x\le\lambda(d)$ since $d<x<4/9$ makes the minimum in its numerator nonnegative. This proves (E1) for the whole interval. At fixed $d$ the function $\lambda(d)$ decreases with $U$, since $\sqrt{10\pi w}>5$ and the minimum in its numerator is at least $-5$. A strict violation at a proposed density excludes it from $[0,d_*]$ for all larger couplings.

## 5. Finite certificate

The checker encloses $\pi$ by the two adjacent rationals $p=3141592653589793/10^{15}$ and $q=p+10^{-15}$ using alternating arctangent sums and Machin's identity. The function $\sin t/t$ decreases on $(0,\pi]$ since $\sin t-t\cos t$ has derivative $t\sin t\ge0$. For the rows bound use the degree 20 upper Taylor truncation of $\sin(pd)/(pd)$, valid by the alternating tail. For the tile bound replace $\pi$ in $A_l$ by $p$ after checking a positive numerator. If $v$ denotes either resulting rational lower bound on the left of (E1), set $y=v-\min(7,2/d-3,4/d-9)/w$. Checking $y>0$ and $y^2>40q/w$ proves the strict violation by integer comparisons. The numerical rows use no estimate from a phase separation preprint.

## 6. An explicit exclusion at every fixed density below one eighth

For $U\ge12220$ put $r=1/8$, $x=1/124$ and let
$$
 J(\delta)=(1-\delta/r)e(0)+(\delta/r)e(r)-e(\delta),
 \qquad 0<\delta<r .
$$
In this argument there is no assumption of affinity. At $x$ use $e(0)\ge-C$, the lower bound (E3)–(E4) at $r$, and the **upper** trial (E7) at $x$. Since $B(r)=(5+7r)/w$, the result is
$$
 \frac{J(x)}{x}\ge
 4\left(1-\frac{\sin(\pi r)}{\pi r}\right)
 -2\pi x-\frac{5/x+7}{U-9}>\frac{1}{2000000}.
$$
The last step is checked at $U=12220$ by the same rational sine bound as in Section 5, and the subtracted fraction decreases with $U$. The concave function $J$ vanishes at $0$ and $r$. Interpolating on either side of $x$ gives the uniform lower bound
$$
 \boxed{J(\delta)>
 \frac1{2000000}\min\!\left(\delta,\frac{2}{29}(1/8-\delta)\right).}
 \tag{E8}
$$
Here $x/(r-x)=2/29$. Let $a$ be the right side of (E8). For any fixed finite $U\ge12220$ and fixed $0<\delta<1/8$, take $h/V\to\delta$ and a square of side nearest to $\sqrt{8h}$. By [the fixed-density theorem (F2)](FIXED.md), in **every** state spectrally supported within $aV$ of the fixed-count minimum, the probability that some translate of this square contains at least $(1-\epsilon)h$ net holes is at most $4V e^{-cL^3}$ for suitable $c,\epsilon>0$ and all sufficiently large $L$. Indeed its deficit density would be at least $(1-\epsilon)/8+o(1)$, above the threshold in (F2) for small fixed $\epsilon$. This includes every ground state. It excludes concentration at the prescribed density, while leaving open coexistence with a more dilute hole-rich phase.
