# PC-9394 · A discontinuity of the scaled energy in a large synthetic ring limit

**Scope.** For the attractive square lattice I obtain the thermodynamic pressure in a joint large-ring, weak-hopping limit as the larger of a constant and a linear function determined by the ground energy density of binary hopping on the ordinary square lattice. At the first departure from the high-entropy branch this limiting pressure has a corner. The energy change concentrates into a shrinking relative temperature interval. A corner after this limit does not prove a first-order transition at any fixed number of levels, nor locate a tricritical point for 10 or 14 levels. It provides a quantitative test of which limit is being observed.

I use the exchange of *adjacent* synthetic labels in [Dasgupta et al., Eq. (1)](https://arxiv.org/pdf/2307.16269). See [Feng et al.](https://arxiv.org/pdf/2202.08540) for finite-size studies of membrane melting. The calculation below uses no mean-field replacement. It concerns the bulk energy. Establishing dihedral long-range order at the change in energy is an additional question.

## 1. Pressure formula

Write $q=N_s$, $v=|V|$, $j=J/v$, and measure inverse temperature by $s=\beta v/\log q$. On an $L$ by $L$ square with free boundaries let $P$ sum the partial swaps on nearest-neighbor bonds. A partial swap exchanges colors differing by one modulo $q$ and annihilates all other pairs. The dimensionless negative Hamiltonian is $P+jT$ with $T$ the sum of single-site cycle adjacencies. Define
$$
 p_{q,j}(s)=\lim_{L\to\infty}\frac{\log\operatorname{Tr}\exp[s\log q(P+jT)]}{L^2\log q}.
$$
Cutting a set of bonds changes the log trace by at most $s\log q$ per bond, by eigenvalue comparison. Tiling by fixed boxes, then increasing the tile side, proves existence and equality with the periodic limit. Also $|p_{q,j}-p_{q,0}|\le 2s|j|$.

For a finite connected set $A\subset\mathbb Z^2$, let $E(A)$ be the **largest** eigenvalue of the spin-half hopping operator
$$
 K_A=\sum_{\langle xy\rangle\subset A}
 (|01\rangle\langle10|+|10\rangle\langle01|)_{xy}.
$$
Include singletons, with $E=0$. On a square of side $l$ define
$$
 F_l(s)=l^{-2}\max_{\mathcal P}\sum_{A\in\mathcal P}(1+sE(A)),\qquad
 F(s)=\sup_l F_l(s), \tag{1}
$$
where $\mathcal P$ runs over partitions into real-space connected sets. Then for any bounded range of $s\ge0$,
$$
 p_{q,j}(s)=F(s)+O\!\left(\frac{\log\log q}{\log q}+s|j|\right). \tag{2}
$$
In particular the thermodynamic limit is taken **before** increasing $q$. Both even and odd rings are covered.

**Lower bound.** For each part of a partition choose independently one of $\lfloor q/2\rfloor$ disjoint adjacent color pairs and put a maximizing eigenstate of $K_A$ on those two colors. Choose a definite particle number. Reduced one-site matrices are diagonal, so all bonds between parts have zero mean swap. Each part's color choice is perfectly distinguishable, even if two different parts happen to use the same pair. The uniform mixture over choices has entropy $|\mathcal P|\log\lfloor q/2\rfloor$. Tile by independent copies, filling any remainder with singletons. The Gibbs variational principle gives $p_{q,0}\ge F(s)-O(1/\log q)$ with no dependence on the tile size.

**Upper bound.** Cut into tiles of side $l$ with $m=l^2<q$. At zero hopping, partition the computational basis into communicating components of the allowed swaps. For such a component mark every spatial edge on which a swap is possible in at least one reachable configuration. Let $\mathcal P$ be the connected components of this marked subgraph. The multiset of colors on each part is invariant. Its synthetic support must be connected. Otherwise color-component membership could never change at any site in that part, and no marked edge could cross the resulting split. Thus each part of size $a$ has its colors in a cyclic interval of at most $a$ levels. Since $a<q$, they can be two-colored alternately even on an odd ring.

Map a word to the resulting binary pattern within each part. For any vector take the norm of its coefficients over each pattern as a new amplitude. A single swap between specified patterns is a partial permutation, of norm at most one. Cauchy–Schwarz then bounds its contribution by that of binary hopping. Enlarging the marked graph to all induced bonds only increases this nonnegative comparison. Hence the component's spectral maximum is at most $\sum_A E(A)$.

There are at most $2^{2m}$ marked graphs. For each graph the total dimension of its components is at most $\prod_A q |A|^{|A|}$ by counting initial words, including their possible interval starts. Consequently
$$
 p_{q,0}(s)\le F_l(s)+\frac{2\log 2+\log m}{\log q}+\frac{2s}{l}.
$$
Take $l=\lceil\log q\rceil$ for large $q$. This proves (2). The combinatorics count independently rotatable connected regions, rather than assigning a global factor $q$ to all low-energy states.

## 2. Location and size of the limiting discontinuity

Define
$$
 e_\square=\lim_{l\to\infty}E([1,l]^2)/l^2,\qquad
 C_*=\sup_{|A|\ge2}\frac{E(A)}{|A|-1},\qquad s_*=\frac1{C_*}.
$$
The first limit exists by the same tiling argument. The supremum uses finite connected sets. Then
$$
 e_\square\le C_*,\qquad F(s)=1\quad(0\le s\le s_*),\qquad
 F'_+(s_*)>0=F'_-(s_*). \tag{3}
$$

Here is the key uniform bound needed for the strict right derivative:
$$
 E(A)\le e_\square |A| . \tag{4}
$$
For completeness introduce a static vacancy state at every site of a large even torus in the binary hopping model. The two spin matrices act as zero on the vacancy. A rotation on the occupied two-dimensional space writes hopping as $(X_x X_y+Z_x Z_y)/2$ with both matrices real. Occupancy projectors and vacancy projectors are now real and commute with the Hamiltonian. Apply bond-plane reflection positivity and the one-site chessboard inequality to these projectors, as in [Biskup, Chayes and Starr, Theorems 2.2 and 2.4](https://arxiv.org/pdf/math-ph/0509017). Across the plane each term of the negative Hamiltonian is a positive multiple of a matrix times its reflected conjugate, and the two half Hamiltonians are reflections. Thus the hypotheses hold on tori of dyadic side. After the common partition function cancels, the trace for occupancy exactly $A$ is bounded by the fully occupied trace raised to $|A|/|\Lambda|$ times the all-vacant trace to the remaining fraction. The latter trace is one. First take logarithms and send inverse temperature to infinity, then enlarge the torus containing a nonwrapping copy of $A$. This proves (4). Reflection positivity here is used for a binary model with vacancies only, not for the original $q$-color Hamiltonian.

For $s\le s_*$ every term $1+s E(A)$ is at most $|A|$, with equality for singletons. If $C_*=e_\square$, full boxes give $F(s)\ge s e_\square$, so the right derivative at $s_*$ is at least $e_\square$. If $C_*>e_\square$, (4) implies that the supremum is attained by a finite part $A_*$, since only bounded sizes can have a ratio bounded away above $e_\square$. Put one copy in a fixed square of side $l_*$ and fill the rest with singletons. Then
$$
 F(s)\ge 1+(s-s_*) E(A_*)/l_*^2,\qquad s\ge s_*.
$$
This proves (3) by convexity in either case. This argument by itself leaves open which geometry optimizes the first instability. Section 3 settles that point. Equation (4) also gives a convergent scheme for $C_*$. After checking all sets of size at most $m$, the remaining ratios are at most $(1+1/m)e_\square$, and $E([1,l]^2)/l^2$ brackets $e_\square$ from below to within $2/l$.

**Elementary numerical interval without a many-body extrapolation.** Each star of degree $d=1,2,3,4$ has hopping norm $1,\sqrt2,2,\sqrt6$ respectively, by the spin ladder matrix elements of the leaves. Half the norm is at most $\sqrt6/2-(4-d)(\sqrt6/2-1)$. The sum of missing degrees is at least six for any finite connected nonsingleton set, by counting the first and last sites in every row and column. Since $6(\sqrt6/2-1)>\sqrt6/2$, summing the half-star norms gives $C_*\le\sqrt6/2$. A horizontal dimer product with normalized two-site state
$$
 \sqrt{(1-x)/2}(|00\rangle+|11\rangle)+
 \sqrt{x/2}(|01\rangle+|10\rangle)
$$
gives hopping per site $x/2+3x(1-x)$, maximized at $x=7/12$. Thus
$$
 49/48\le e_\square\le C_*\le\sqrt6/2,\qquad
 \sqrt{2/3}\le s_*\le48/49.
$$
The singular scale in units with $k_B=1$ is $T_*=C_*v/\log q$.

## 3. Exact evaluation of the limiting pressure

One can remove the remaining shape optimization in (1). The result, using small **integer certificates** in the accompanying script, is
$$
 E(A)< e_\square(|A|-1)\quad(2\le|A|<\infty),\qquad
 C_*=e_\square,\qquad F(s)=\max\{1,s e_\square\}. \tag{5}
$$
Thus finite disconnected islands cannot gain entropy fast enough to generate an intervening branch in this scaling. The singular temperature is $v e_\square/\log q$ in the limiting sense. One can compute $e_\square$ to arbitrary precision using the box estimate above.

**Two strip and plane constants.** The necessary bounds are $e_\square>1.066$ and $e_{\rm lad}\le0.888$ for hopping per site on the infinite two-leg ladder. Here and below finite decimal constants in inequalities are exact rationals.

* For the lower bound tile with reflected copies of a three-by-five pure state with real coefficients. Across a cut bond the two facing spin expectations agree, so its hopping expectation is $\langle X\rangle^2/2\ge\langle X\rangle-1/2$. There are 16 missing neighbors per tile, counted with multiplicity. Let $M$ be twice the internal hopping plus one $X_i$ for each missing neighbor of $i$. A real vector $v_0$ then gives
$$
 e_\square\ge\frac{\langle M\rangle_{v_0}-8}{30}.
$$
The integer test in the script verifies $500(v_0^t M v_0-8 v_0^t v_0)>2\cdot15\cdot533\,v_0^t v_0$. This is a Rayleigh quotient, without an assumed eigenvector accuracy.
* On six rungs take the hopping matrix $M'$ with leg weights $(1,3,4,3,1)$ on each leg and rung weights $(0,2,4,4,2,0)$. Each weight list sums to 12. Translating by one rung and summing all translates gives twelve times the full ladder operator. An entrywise strictly positive vector satisfies $125 M'v_1\le 24\cdot111 v_1$. The weighted row sum bound and two sites per rung give $e_{\rm lad}\le111/125$.

**Sets of size at least 36.** Use the vacancy chessboard argument with two-by-one tiles instead of one-by-one. For rectangular tiles the same repeated reflections apply, first in one coordinate and then the other, using only the tile boundary planes. A full tile disseminates into the whole occupied plane. An empty one gives the vacuum. A tile with one occupied vertex reflects into parallel two-leg ladders separated by two vacant columns. Therefore for each of the four standard dimer tilings (two offsets on each axis),
$$
 E(A)\le e_\square |A|-(e_\square-e_{\rm lad})\,\#\{\text{mixed tiles}\}.
$$
Each boundary edge is counted exactly once over these four tilings. Write $m=|A|$ and $b$ for the number of boundary edges. Averaging gives a deficit of at least $(e_\square-e_{\rm lad})b/4$. The row and column bound gives $b\ge 2\lceil 2\sqrt m\rceil$. For $m\ge36$ we have $6(e_\square-e_{\rm lad})> e_\square$ by the two certified constants, as required.

**Smaller sets.** Split the full hopping on $A$ into a sum of half-stars, assigning half of every incident edge to its center. For a center with degree $d=1,\ldots,4$ use the following upper bounds $z_d$ and credits $l_d$:
$$
 z=(0.5,0.707107,1,1.224745),\qquad
 l=(0,0,0.06,0.0365).
$$
Two adjacent centers of degrees $a,b'$ have no common neighbor on the square lattice. The sum of their half-stars has norm at most $z_a+z_{b'}-l_a-l_{b'}$. To verify it, double the matrix so the central edge has weight two and the others one. There are only ten cases and at most eight sites. For each, the script constructs a strictly positive integer vector and checks every component of the rational row sum bound. The bounds concern the two half-stars only, regardless of other edges in the ambient system.

Pair the centers according to each of the same four dimer tilings. Use the single-star bound for any unpaired center and the improved bound for paired centers. A degree-$d$ vertex is paired in $d$ of the four tilings. Thus its average cost is at most
$$
 z_d-d l_d/4\le 1.1883-0.229(4-d).
$$
This also yields $e_\square\le1.1883$. For $2\le m\le35$ the finite comparison
$$
 1.1883 m-0.229\cdot2\lceil2\sqrt m\rceil<1.066(m-1)
$$
finishes the small-set bound.

**Certification details.** The positive vector searches can be inexact. Only positivity and the final component comparisons are used. The script uses integer matrices and checks the final inequalities with integer arithmetic. The half-star matrix has row sums at most eight and its vector entries are at most $10^{10}$. The ladder matrix has row sums at most 36 and the iterates are bounded by $10^{14}$ before multiplication, so every scaled component comparison fits in signed 64 bits. The plane scalar products use Python integers. No fitted spectral errors enter (5).

Finally every partition with $k$ parts has score at most $k+s e_\square(l^2-k)$ before dividing by $l^2$. The all-singleton and the full-box trials attain the two limiting branches, proving (5).

## 4. What the energy test does and does not measure

Let $h_q=\log\log q/\log q+|j|$ and suppose $h_q\to0$. Choose $w_q\to0$ with $h_q=o(w_q)$. By convexity, any subgradient of $p_{q,j}$ at $s_*-w_q$ is $o(1)$, using secants on the flat side and (2). At $s_*+w_q$ any subgradient is $e_\square+o(1)$ by the two secants to $s_*$ and $s_*+2w_q$. These slopes are minus the physical energy per site divided by $v$. The entropy per site in units of $\log q$ is $p_{q,j}-s p'_{q,j}$ at differentiability points. Thus the asymptotic energy change is accompanied by a drop from one to zero in the limiting scaled entropy on cooling. An analytic but sharpening crossover in every finite-$q$ model is logically compatible with these bounds. They distinguish the order of limits from finite-$q$ thermodynamic coexistence and do not determine the smallest tricritical $q$.

## Reproduction

The [script](check.py) checks star spectra, the dimer trial energy, the connected-component comparison for a small odd ring, and the finite-tile variational formula by independent configuration enumeration. It also supplies the integer certificates of §3. [Recorded results](check_output.txt).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
