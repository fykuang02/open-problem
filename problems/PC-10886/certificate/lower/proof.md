# Lower endpoint by charging occupied squares

For the zero-field unit nearest-neighbour ferromagnet on the simple cubic lattice we obtain

$$e^{2K_c}>15427/10000.$$

The ingredients are shortest-path deletion and a suffix graph as in [Z. Qiu, §§2–4](https://arxiv.org/html/2611.31872v1), the column transfer and one-sided integration idea of [H.-M. Yu, §§2–3](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/Ising3D-Track2-betac/proof.md), and the new comparison and allocation below. The central improvement is that an occupied square can redistribute costs between path edges and chords. The transfer also knows **which** directions are unavailable. No numerical bound on the connective constant is assumed.

## 1. High-temperature cost

Use even periodic tori of side $L\ge16$. Write $u=\tanh K$, $r=e^{2K}$ and $v=213432/10^6$. We only work at $u\ge v$. For edge parameters $a_e=\tanh K_e$ the polynomial $E$ sums the weights $\prod_{e\in A}a_e$ of even subgraphs. The numerator $N_{x,y}$ sums those with odd set $\{x,y\}$. Expanding the bond factors and summing spins gives $G(x,y)=N_{x,y}/E$ for $x\ne y$.

In each two-source graph select a shortest path $P=(x_0,\ldots,x_n)$ joining the sources, breaking ties deterministically. It is simple. Its vertex set induces a bond set $D$ in the torus. No chord (a bond of $D$ outside the path) can occur in the two-source graph, since it would shorten $P$. Removing the path leaves an even graph avoiding $D$. The assignment to path and remainder is injective. Thus for a fixed root,

$$\chi_L=\sum_yG(0,y)\le 1+\sum_{P:x_0=0,\ n\ge1}u^n e^{-I(P)},\qquad
I(P)=\log\frac{E(u)}{E(u\mathbf1_{D^c})}.$$

Interpolate all bonds of $D$ simultaneously from 0 to $u$, writing $s$ for their running parameter. For $e\in D$ let $C_e(s)$ be the correlation between its endpoints with $e$ removed. The affine decomposition $E=E_{-e}+sN_{-e}$ gives

$$I(P)=\sum_{e\in D}\int_0^u \frac{C_e(s)}{1+s C_e(s)}\,ds.$$

All terms are nonnegative. Restrict to $[0,v]$. For each bond take the local graph below, delete all other bonds, and decrease parameters. GKS monotonicity and monotonicity of $x/(1+sx)$ give a lower bound term by term. Graphs can overlap arbitrarily.

## 2. The 206-site graph

Put the two endpoints at axial coordinates $0,1$ on the central column. At each transverse point of $\{-3,\ldots,3\}^2$ take four axial positions $-1,0,1,2$. Include every successive axial link except the central test bond. The four transverse rays are the unit vectors in cyclic order. Connect each to the centre. In each sector between successive rays $a,b$, put

$$p=2a,\quad q=2a+b,\quad y=a+b,\quad z=2a+2b,\quad l=a+2b.$$

Use the following transverse links in every layer. Each arrow here denotes an undirected unit step.

* $a\to p\to q\to y\to b$, the direct link $a\to y$, and $q\to z\to l\to y$.
* $p\to 3a\to 3a+b\to q$ and $z\to 2a+3b\to a+3b\to l$.
* $z\to 3a+2b\to 3a+3b\to 2a+3b$.

At each of positions $-2,3$ add a centre and its four unit rays. Connect the centre to its four rays and each of these five sites to its counterpart in the nearest old layer. This gives $49\cdot4+10=206$ sites and $146+4(4+4\cdot17)+18=452$ edges. The embedding has no identifications at the stated $L$.

The ten neighbours of the two hubs other than the hubs themselves are marked by actual membership in $P$. All remaining sites, including both hubs, are marked one. Give an edge parameter $s$ if both ends have mark one and $v$ otherwise. Every actual induced edge receives $s$, and every other edge receives at most $u$. Let $E_h,N_h$ be the even and two-hub source polynomials on this graph for marks $h$. Therefore a lower cost per edge is

$$\ell_h=\int_0^v\frac{N_h(s)}{E_h(s)+sN_h(s)}\,ds.$$

Write $h$ as five two-bit numbers, low bit for the left side. The first pair describes the two axial neighbours, the others the rays in cyclic order. Cyclic rotation and axial reversal reduce 1,024 patterns to 150. The printed graph uses a handed choice of links. Its mirror is also valid. For each pattern take the **larger** of the two separately valid lower bounds.

### Integer contraction and rounding

In §2 of [Yu's proof](https://github.com/OpenRSI-Foundation/physics-commons/issues/4746) the sector has a smaller outer decoration. Here each sector contains 11 columns besides the two bounding rays. In _sectors.py_ a state has four spin bits in increasing axial order, with zero representing $+1$. A bond is represented by $D_0+A\sigma_i\sigma_j$, where $D_0=288\cdot10^6$ and $A/D_0$ is the assigned parameter. At sample $k$, $s=kv/288$.

For two columns $K$ multiplies all four transverse factors. A column's unary weight $V$ multiplies its axial bonds. For fully marked columns write $B=K\,\mathrm{diag}(V)$. Matrix multiplication sums internal spins and entrywise multiplication superimposes factors with the same two boundary columns. The link with a three-step bypass is $B\odot (B B K)$, with the final vertex weight counted once. This is _outside_ in the code. The same construction nested once gives the decorated $z,l$ link, and then the decorated $q,y$ link. Combining these with the decorated $p,q$ link gives the transfer from $p$ to $y$. Adding the $a,p$ and $a,y$ links, and summing $y$ against the $y,b$ link, gives a bridge between adjacent rays. Thus a bridge sums 44 spins and accounts for $33+68=101$ bonds.

Condition on all six central spins. Each extra ray spin at an outer end sums out to a constant 2 times $D_0^2+A_s^2\sigma_{\rm ray}\sigma_{\rm centre}$ with $A_s/D_0=s$. Each ray unary now includes 11 bonds (three axial, four central and four in the two outer paths). Close the four-ray cycle by multiplying the two two-bridge arcs with the intermediate ray weights, transposing one arc, and summing with the remaining two ray weights. Four central bonds remain. The left hub is fixed positive. Let $P_+,P_-$ be the sums for the two right hub signs. By the spin expansion their sum and difference are $E_h,N_h$ up to a common positive constant independent of the grid point.

Before closing the cycle, divide bridges by $2^{44}D_0^{101}$ and unaries by $D_0^{11}$, multiply by $2^{80}$ and floor. Each resulting integer is checked to be at least $2^{60}$. Every positive summand has four of each factor. In this common rescaling, if the computed sum is $x$, the true sum lies between $x$ and $x+\lceil 9x/2^{60}\rceil$, since $(1+2^{-60})^8<1+9\cdot2^{-60}$. Thus bound the sum by adding upper ends, and the difference by opposite ends, clipping the lower end at zero. No cancellation is estimated by floating point.

### One-sided integration

Partition $[0,v]$ into 48 equal panels. Using the uniform average on a panel, put $N=N_h$ and $B=N(E_h+sN)$. Cauchy–Schwarz gives
$$\left\langle N/(E_h+sN)\right\rangle\ \ge\ \langle N\rangle^2/\langle B\rangle.$$
The identity underlying the inequality holds almost everywhere, since a three-bond detour exists for positive $s$. As polynomials of the panel coordinate $t\in[-1,1]$, both $N$ and $B$ have nonnegative coefficients by the affine substitution. Symmetric rules remove odd powers. For $N$ use the lower rule with nodes $-2/3,0,2/3$ and weights $(3,2,3)/8$. Its moment of degree $2j>0$ is $(3/4)(4/9)^j\le 1/(2j+1)$, by equality at $j=1$ and induction. For $B$ use the upper rule with nodes $-1,0,1$ and weights $(1,4,1)/6$, whose positive even moments are $1/3$. Use lower and upper spin enclosures respectively. Floor each panel contribution in units $10^{-12}$, losing less than $48\cdot10^{-12}$ per orientation to this last flooring. The 193 distinct grid points give the table in _costs.json_, checked in full. The table entries divided by $10^{12}$ are denoted $L_h$.

## 3. Square and vertex inequalities

All signed coefficients in _witness.json_ are in units of $10^{-12}$. A full square has all four vertices on $P$. Call a path vertex internal if it is neither endpoint. Consider each edge of $D$ with two internal endpoints. At each such endpoint let $S$ be the set of occupied neighbour directions and $A\subset S$ the two path directions. They are among the ten specified sites and the opposite hub. The edge's direction at the endpoint is $a$.

* Charge a half-edge value $p$ when $a\in A$, and $c$ otherwise. For $p$ distinguish the other path direction. For $c$ only $S,a$ matter.
* For each full square on the edge, at each endpoint write $b$ for the other square edge direction there. Add $f(a,b,S,A)$, antisymmetric in $a,b$. This is possible locally since the two transverse marks in direction $b$ indicate whether the square is full.
* For that same square add **once per edge** $q_{m,j}$, with $m=1$ for a path edge and 0 for a chord, and $j$ the number of the two adjacent square edges that are path edges.
* For a path edge add $H_\tau$ (keys hS, hA, hU, hT, hZ). Looking out from the ends along the other path directions, S means both axial, A exactly one axial, U equal transverse, T perpendicular transverse and Z opposite transverse.

For each case the sum of these charges is at most $L_h$. The checker enumerates each possible other path neighbour at either end of a path edge, and each possible unordered pair at either end of a chord. There are 6,400 rows of each kind. In a full square the four path bits cannot all be one because $P$ is simple. All 15 remaining words are checked to have nonnegative sum of the four $q$ charges. The two $f$ terms meeting at a square corner cancel exactly.

At an internal vertex let $a,b$ point to predecessor and successor. Partition $S\setminus\{a,b\}$ into $B_-,B_+$, the directions of other earlier and later neighbours. Define
$$g^- = g(a,b,B_-),\qquad g^+ = g(b,a,B_+).$$
The sum $J$ of its ordinary $p,c$ charges satisfies
$$J+(g^-+g^+)/2\ge\gamma.$$
There are $6\cdot5\cdot3^4=2430$ tests. Their minimum doubled slack is 156 units, the respective bond minima are 38 and 40, and the square minimum is 8.

For reproducibility, direction digits $0,\ldots,5$ represent $+x,-x,+y,-y,+z,-z$. Take the lexicographically least label over signed axis permutations putting the distinguished direction at zero. For a path half-edge or a move, list the other path direction then the sorted remaining occupied or earlier directions respectively. For a chord list all other occupied directions. For a square corner list the second direction, the sorted full $S$, an underscore and sorted $A$. Compare this string with the one from swapped directions. Multiply the value keyed by the lesser string by the sign of the first string minus the second in lexicographic order, using zero in a tie. These are precisely the conventions of _geometry.py_ and _squares.py_.

We omit at most 12 edges incident on endpoints, losing at most 12 internal half-charges. At most 24 squares touch endpoints, each with at most four uncancelled $q$ and eight $f$ terms. Every individual coefficient has magnitude at most $1/20$, checked explicitly. Thus $[12+24(4+8)]/20=15$ in the logarithm covers all missing terms, even if we charge each affected square in full. All middle edges of triples have internal ends. We obtain
$$I(P)\ge(n-1)\gamma+\sum_{\rm triples} H_\tau-\tfrac12\sum_{i=1}^{n-1}(g_i^-+g_i^+)-15.$$

## 4. A finite graph bounds paths of all lengths

Let $W(P)$ be the product, over internal vertices in forward order, of
$$\exp(g_i^- -\gamma-H_{\tau_i}),$$
where $\tau_i$ is the three-step shape completed by the move out of vertex $i$. Use zero shape cost for the first missing triple. Reversal preserves the sum of all shape costs. Consequently $e^{-I(P)}\le e^{15}\sqrt{W(P)W(P^{\rm rev})}$. Reversal and translation of the root back to zero biject rooted paths of fixed length. Cauchy–Schwarz bounds their sum by $e^{15}\sum_P W(P)$.

Use the following version of [Qiu's suffix construction](https://arxiv.org/html/2611.31872v1#S4). Lift the torus walk to the integer lattice. Each state stores a suffix of backward unit directions, newest first. Reject a step returning to a retained vertex. After appending the step keep the longest suffix whose oldest vertex has age plus Manhattan distance to the new tip at most 16. For a fixed past vertex, its age increases by one and its distance changes by one in absolute value at each extension, so the sum cannot decrease. A forgotten vertex cannot reenter this suffix. Disregarding older self-intersections only enlarges the path sum. The last two steps are always retained once available. Distinct retained vertices imply length at most 15. Identify signed coordinate permutations by renaming each newly encountered axis in order and taking its first sign positive. Labels of outgoing moves retain multiplicity. In _transfer.py_ a leading bit and three bits per step encode this suffix. Each lookup compares the full key after hashing. The result has 12,994,574 states and 53,221,763 labelled arcs.

The true set of allowed moves is a subset of the suffix-allowed set $A_s$. An older vertex or a periodic image may block more directions. For every nonroot state and **every** subset $B\subseteq A_s$, the complement of $B$ excluding the predecessor describes the blocked directions in $g^-$. Let $w(s,B,d)$ be the above exponential for a move $d\in B$. Use weight 1 for all six root arcs. Define
$$ (\mathcal T V)_s=\max_{B\subseteq A_s}\sum_{d\in B} w(s,B,d)V_{s_d}.$$
The root uses its full sum. In code an arc label $d$ points from the new tip to the old, so the move points along $d\mathbin{\mathrm{xor}}1$. The predecessor points along 0 in canonical coordinates, hence label 1 is disallowed. The first two old backward directions and the candidate give the shape. No assumption about how often a blocked direction occurs enters the inequality.

For exponent $z$, check $|z|<1/8$ and use the upper bound
$$ e^z\le\sum_{i=0}^{11}z^i/i!+\frac{|z|^{12}}{12!(1-|z|/13)}.$$
Round upward on scale $10^9$, giving integer operator $T$. If the full-set value dominates the largest integer weight times the sum of successor vector entries less their minimum, every proper subset is already covered. Otherwise enumerate them all.

Start with constant $V=10^8$. Repeat $V\gets1+\lceil T V/4686200000\rceil$ componentwise 35 times. This only constructs the witness. The actual test on every row is
$$T V\le4685277000\,V,\qquad 1\le V_s\le10^9.$$
Each integer weight is at most $1.2\cdot10^9$. Thus even six products sum to at most $7.2\cdot10^{18}<2^{63}-1$. The ceiling additions, comparisons and differences fit signed 64 bits. The hash's unsigned modular multiplication is used only to choose lookup slots. The observed ceiling of the maximum quotient is 4685269942.

Induction on the remaining length, using the true available set at each tip in the maximum, now gives
$$\sum_{|P|=n} W(P)\le (V_{\rm root}/\min V)\lambda^n,\qquad \lambda=4.685277.$$
At $r=15427/10000$ we have $u\ge v$ and $1-u\lambda=1721/25427000000>0$. The uniform susceptibility bound follows by summing a geometric series, with no extrapolation in length. The strict margin leaves a right neighbourhood with the same conclusion. The periodic susceptibility criterion in [Qiu, Proposition 2.3](https://arxiv.org/html/2611.31872v1#S2) proves the claimed strict lower bound.

## Discovery and checks

The optional _design.py_ uses 40 left and right matrix iterations on the unweighted memory-10 graph to propose an objective for linear programming in the local charge variables. It uses SciPy in floating point, rounds the proposed values to the integer grid, lowers half-charges by 20 units and the vertex gain by 200 units. It can generate a candidate file and has no role in validation. The checked witness, all graph definitions and all arithmetic needed for the result are included. The verifier also perturbs the vertex gain, square charge and straight-shape charge separately and requires rejection each time.
