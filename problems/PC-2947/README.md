# PC-2947 · Replica tree counting for the window cumulants of the intergroup field

**Partial result in perturbation theory.** At the continuous zero-field saddle of the truncated RSB theory, I bound a family of interacting diagrams at *every fixed order*, including momentum regions with widely separated scales. Use the intergroup propagator on every line and local even vertices of valence at least four with replica equality tensors. Exclude subgraphs with just two exiting legs. Then for $d>6$ every connected diagram with $2k\ge4$ window legs, divided by the $k$th power of the Gaussian window variance, is
$$
 O_G(W^{6-d}).
$$
The subscript allows dependence on the diagram. The one-vertex quartic contribution attains this order. The two-vertex loop with two parallel internal lines also attains it, through the region where its vertices are close together. The replica sums are essential. Assigning $p^{-4}$ independently to every line of the quartic star would instead suggest $W^{12-d}$.

This addresses a subset of the correction problem in [Read, Sec. III.5, especially pp. 20–21](https://arxiv.org/pdf/1407.4136) and [the later discussion](https://arxiv.org/pdf/2204.10345). See [De Dominicis, Kondor and Temesvári](https://arxiv.org/pdf/cond-mat/9705215) for the fluctuation theory. The full problem includes **intragroup exchange through cubic vertices** and the stability of the two-point function under self-energy insertions. I do not control those contributions. In particular the bound below is not a Gaussianity theorem for the Edwards–Anderson model.

## 1. Two replica trees for a line

Use two replica groups, independent in their choice of state at fixed inner disorder, and one fixed replica in each for *all* the external fields. This implements a single window overlap in the metastate-averaged state, with disorder averaging outside its moments. In the quadratic intergroup block the inverse propagator has the tensor-sum form
$$
 p^2 I+M\otimes I+I\otimes M,\qquad
 M=w\int_0^1 (zI-B_z)\,dq(z).
$$
Here $B_z$ indicates membership in the same block at level $z$, with continued block size $z$, and $B_1=I$. Small $z$ is coarse. Take $q(0)=0$, $q$ continuous nondecreasing, linear with positive slope near zero and constant above a breakpoint in $(0,1)$, as in the truncated theory. To check the normalization, the off-diagonal saddle matrix with zero diagonal is $Q=\int (B_z-I)dq(z)$. Thus $M=-w(Q+\bar q I)$ with $\bar q=\int_0^1 q(x)dx$. The cubic Hessian on a cross component is $-w(Q\otimes I+I\otimes Q)$, the quadratic term is $-2\tau I$ and the entrywise quartic gives zero there. Marginality $\tau=w\bar q$ gives the formula.

The normalized block averages $P_z=B_z/z$ obey $P_zP_y=P_{\min(z,y)}$. Put $\lambda(z)=w\int_0^z y\,dq(y)$. Then
$$
 e^{-tM}=\int P_z\,\nu_t(dz),\qquad
 \nu_t=e^{-t\lambda(1)}\delta_1+t e^{-t\lambda(z)}d\lambda(z).
$$
Indeed each exponential of a projection difference on a finite hierarchy is a mixture of the identity and that projection. The product selects the coarsest active projection. In the continuum the least active level has survival probability $e^{-t\lambda(z)}$ below 1, with the no-event case placed at 1. This is an algebraic continuation of the nested projection formula. Probabilities in this representation concern auxiliary levels, with no positivity assumption on a continued replica Hilbert space.

Use a heat cutoff $t\ge1$ in the continuum. A line at displacement $x$ is the integral against $dt$ of
$$
 (4\pi t)^{-d/2} e^{-|x|^2/(4t)}
   \left(\int B_z\,\nu_t(dz)/z\right)^{\otimes 2}.
$$
For $t\asymp r^2\ge1$, $D(t)=\int\nu_t(dz)/z\asymp r$ since $\lambda(z)\propto z^2$ near zero. In particular the fixed-pair diagonal line is comparable at large distance to $|x|^{4-d}$. Averaging twice over a cube of side $W$ gives variance $\asymp W^{4-d}$ by direct radial integration and by restricting to two separated subcubes. This calculation uses the same replica pair at the two ends.

## 2. The root and the replica sums

Start with a connected graph of $V$ interaction vertices, $I$ internal edges and $2k$ external lines. Join the external endpoints to a single root **for graph counting**. They still have separate positions in the cube. The simplest vertex identifies all its first-group labels and all its second-group labels, as for $\sum_{ab}Q_{ab}^4$ on cross components. More generally allow finite linear combinations of partitions into equality classes for each group, with fixed bounded coefficients. This includes inequality exclusions by subtraction.

Consider a single group first. Split each interaction vertex into its equality classes, keeping the root fixed. For fixed edge levels $z_e$ the sum of the products of $B_{z_e}$ is zero in the replica limit if any component lacks the root. Otherwise it is the product of $z_e$ on a spanning tree obtained by accepting the **finest** constraints first, skipping cycles.

To verify this, work at finite hierarchy depth and integer block sizes. Every skipped constraint follows from the tree path of at least equally fine constraints because blocks are nested. Sum from the leaves of the tree inward, getting a factor equal to the specified block size on each tree edge. A component with no fixed root also contributes a free replica count, which vanishes at zero group size. Continue this polynomial by depth order before passing to the continuous hierarchy. In an integer hierarchy fine blocks have smaller sizes. In the continued convention fine blocks have **larger** $z$. Hence the continued product is the maximum over spanning trees, bounded above by the **sum** of their products. A bound by one arbitrarily chosen tree would be incorrect. The free-component rule can be applied with finite heat cutoffs before the limits of the integrals.

After integrating the edge levels, for each of the two groups we have a sum of bounds
$$
 \prod_{e\notin T} D(t_e).
$$
Indeed a tree factor $z_e$ cancels the $1/z_e$ and leaves integral 1. Each tree of the split graph contains a spanning tree after identifying split vertices again, since its image is connected. Keep only the latter tree factors for an upper bound, using $D(t)\ge1$. Thus both trees can be taken on the original rooted graph. They can differ from one another and from the spatial integration tree.

## 3. A spatial and replica scale bound

Assume that every nonempty subset of interaction vertices has at least four exiting lines, counting the external legs. This is the skeleton condition used here. In an even connected graph with at least four external legs it excludes precisely a two-leg cut. Write $2q_v$ for the valence at $v$ and $\Delta=\sum_v(q_v-2)\ge0$, so $I=2V+\Delta-k$. For an edge set $C$ write $\rho(C)$ for its graphic rank, the number of edges in a maximal forest on the $V+1$ vertices including the root, and $\ell(C)=|C|-\rho(C)$. For the full set $E$, $\ell(E)=V+\Delta+k$.

Use dyadic lengths $r_e=2^{j_e}$ with $t_e\in[r_e^2,4r_e^2)$, $j_e\ge0$. Take $W=2^J$ for now. Each edge costs at most a constant times $r_e^4$ before spatial integration, one power from each diagonal factor and two from $dt$. Each tree that includes it reduces this by one power. The spatial density is bounded by
$$
 C_d\,l_e^{-d}\exp(-c|x-y|^2/l_e^2)
$$
where $l_e=r_e$ on internal lines and $l_e=\max(r_e,W)$ on external lines, with the external $y$ set to the cube center. This last bound follows by averaging the Gaussian over its own independent window point, using its total mass for $r_e<W$ and its supremum for $r_e\ge W$, retaining a Gaussian tail outside a doubled cube. Integrate a minimum-length spanning tree in $l_e$ from its leaves and bound other densities by their suprema. Up to constants depending on the graph the resulting standardized estimate, for each pair of replica trees, is
$$
 W^{k(d-4)}
 \prod_{e\in E} r_e^4
 \prod_{a=1}^2\prod_{e\in T_a} r_e^{-1}
 \prod_{e\notin T_{\rm space}} l_e^{-d}. \tag{1}
$$
This is a position-space estimate and does not require a sharp momentum cutoff at $1/W$.

For each threshold $j\ge1$ let $F$ consist of edges with $j_e\ge j$, let $C=E\setminus F$, and let $H$ be the internal part of $C$. Each replica tree uses at least $V-\rho(C)$ edges in $F$. For the spatial tree the set of shorter edges at this threshold is $H$ when $j\le J$, and $C$ otherwise. The minimum tree accepts a maximal forest of the shorter edges. Hence the number of long spatial factors in the last product is $\ell(E)-\ell(H)$ or $\ell(E)-\ell(C)$, respectively.

**Scales up to the window.** For $j\le J$, the base-two exponent contributed at this level to (1) is at most
$$
 \Phi=k(d-4)+4|F|-2(V-\rho(C))-d\big(\ell(E)-\ell(H)\big).
$$
Moving any missing external edge into $F$ increases this bound by at least 2. With all external edges in $F$ we have $C=H$, giving
$$
 \Phi=(6-d)(V-\rho(H))+
 (d-4)\big(|H|-2\rho(H)-\Delta\big).
$$
The second bracket is nonpositive. Each connected internal component on a set $U$ of interaction vertices has at most $2(|U|-1)+\sum_{v\in U}(q_v-2)$ short edges by the four-leg cut condition. Sum over components, including isolated vertices. Also $V-\rho(H)\ge1$ since the root is isolated in $H$. Therefore $\Phi\le 6-d$. For equality we need $\rho(H)=V-1$ and $|H|=2V-2+\Delta$. Comparing with $I$ forces $k=2$ and $H$ equal to all internal edges. There is thus **at most one** maximizing set that can attain $6-d$, the external edges alone.

**Scales beyond the window.** For $j>J$ put $b=V-\rho(C)$, the number of components of $C$ without the root. Each such component has at least four edges to the outside in $F$, counted at most twice in total, so $2b\le |F|$. The exponent is bounded by
$$
 4|F|-2b-d(|F|-b)\le (6-d)|F|/2 .
$$

These bounds sum without a logarithmic loss at $d>6$. The sets $F$ decrease as $j$ increases. On $1\le j\le J$, each level away from the possible unique equality set loses at least a fixed $\epsilon_G>0$ by finiteness. With $m$ such levels, the number of decreasing chains is polynomial in $m+1$, uniformly in $J$. Indeed a strict change removes at least one edge, and the duration at the unique equality set, if present, is fixed by the other durations. Above $J$ each nonempty level loses at least $(d-6)/2$ with the same polynomial counting. This proves the asserted bound. Intermediate window sizes follow using the next dyadic cube for the positive majorants, with a bounded change of normalization.

## 4. Sharpness and remaining terms

For the entrywise quartic vertex the star and the two-vertex four-leg fish graph both give $\Theta(W^{6-d})$ in magnitude for nonzero coupling, before any cancellation with other graphs. In fact this lower estimate applies to any fixed four-leg diagram in this class with one common index per group at each vertex and connected internal graph. Restrict all interaction sites to a common unit neighborhood with its center free in a central part of the cube, all internal heat times to $[1,2]$ and external heat times to $[W^2,2W^2]$. In each group the maximal tree product dominates the product on an internal spanning tree plus one external edge. Consequently external lines together contribute at least a constant times $W^{16-4d}$ times $W^{-2}$ for the two lost diagonal enhancements. The internal integrals have a positive lower bound, the center gives $W^d$, and standardization gives $W^{2(d-4)}$. The net power is $6-d$. In the fish it is essential that a short internal constraint can be accepted before a long external one. Treating the two vertices as independently connected to the root would miss this contribution.

The result allows local vertices with several equality classes, but it does **not** justify replacing a massless intragroup exchange by a local vertex. In particular $\operatorname{Tr}Q^3$ can place two intergroup legs and one intragroup leg at the same vertex. Nor can a two-leg insertion be ignored without a self-energy argument. If two-leg corrections are absorbed into a line satisfying the same dyadic tree bounds and variance comparison, and the remaining effective vertices obey the stated local bounds, the proof applies order by order. Deriving those hypotheses for the full theory is open here. No summability over orders or convergence of the microscopic overlap law follows from the skeleton estimate alone.

[check.py](check.py) enumerates the replica constraints of a fish at finite integer block sizes and verifies the reversed numerical ordering upon continuation. It independently checks the heat diagonal and exhausts the long-edge sets of quartic skeletons through four interaction vertices up to isomorphism. [Recorded output](check_output.txt) includes the equality sets and exponents at dimensions 7, 8, 9 and 13.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
