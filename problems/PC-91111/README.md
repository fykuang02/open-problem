# A positive cubic correction without a scale restriction

Partial result for [PC-91111](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576). All inequalities below concern the zero-noise process in the question. This is a computer-assisted lower bound, with an integer certificate generator and an exhaustive checker.

## Statement

Let $h=144/209$ and $C=6450667/250000$. For every $L\ge25$, every $0\le p\le1$ and **any** stationary distribution conditional on the types, after averaging over the independent types,
$$
D_L(p)\ \ge\ 2h\{p^2(1-p)^{14}-98p^4\}
       + C p^3 (1-p)^{438}.
$$
In particular
$$
\liminf_{p\downarrow0}\ \inf_{L\ge25}
 \frac{D_L(p)-2hp^2}{p^3}
 \ \ge\ \frac{340189403}{52250000}>6.51 .
$$
The polynomial bound is useful in the dilute regime. The exponent 438 can be reduced. The main point is that the correction has a strictly positive sign even with arbitrarily moving surroundings and no restriction on the volume above the fixed minimum. The constant is **not** asserted to be sharp.

[Zhang and Cui, Sections 3 and 10](https://github.com/DelicateNorman/contrarian-heat/blob/57d027aa85b6d32ffb8a067435569fbf1ee8a08d/proof.md) obtained a cubic coefficient about 31.95 under a size or time restriction. [Soga, Sections 1–3](https://github.com/OpenRSI-Foundation/physics-commons/issues/10315) removed the restriction for the leading lower bound, with cubic term $-28h$. I use Soga's pair lemma and weighted cost, but certify additional gains in ten classes of triples. A frozen exterior calculation by itself would not justify adding these terms.

## Accounting

For spin $s_i$ and type $\tau_i$ put $g_i=-\tau_i s_i\sum_{j\sim i}s_j$, $r_i=(g_i)_+$, $w_i=(1+\operatorname{sgn}g_i)/2$, and $c_i=1-\tau_i/2$. The generator $\mathcal L$ flips at rates $w_i$. The generator applied to $-\frac12\sum_{\{i,j\}}s_i s_j$ (unordered edges) is $-\sum_i\tau_i r_i$. In stationarity the total expected gain equals the expected sum of $c_i r_i$. This equality is used only globally. Each summand is nonnegative.

For a unit square and one of its diagonals, call the pair present if those two sites are the only contrarians in the concentric four-by-four block. Soga's [block lemma](https://github.com/gawakkyu0603-bit/physics/blob/78e1e002812cba00177d4f5ec4f8dbd875fcebbf/OpenRSI-Physics/physics-commons-pc91111/solution.md) gives stationary expected weighted cost at least $h$ there. Keep a present pair only if it meets no other present pair **by block intersection**. There are at most $2\cdot7^2$ choices of intersecting candidate including the original. Distinct present pairs cannot share an endpoint: any further diagonal neighbor of either endpoint lies in the block. Thus joint presence of any two distinct candidates costs at most $p^4$. The expected number kept per site is at least $2(p^2(1-p)^{14}-98p^4)$.

For each row below use all rotations and reflections of the specified triple $A$, modulo translations. Apply the same isometry to the test region $S$, choosing one representative if there is symmetry. The notation $xy$ means $(x,y)$. A coordinate in the region column specifies the lower left of a four-by-four square. The letter B means the bounding rectangle enlarged by its exterior nearest neighbors, omitting the four diagonal corners. The integer $M$ certifies a stationary weighted cost of at least $M/(2\cdot10^6)$.

| Row | $A$ | Region | Orientations | Sites | $M$ |
|---:|---|---|---:|---:|---:|
|1|00 01 03|B|4|14|470576|
|2|00 01 10|$(-1,-1)$|4|16|897184|
|3|00 01 12|$(-1,0)$|8|16|1042466|
|4|00 01 20|B|8|16|702168|
|5|00 02 04|B|2|17|799989|
|6|00 02 11|B|4|16|2921957|
|8|00 02 20|$(-1,-1)$|4|16|1081498|
|9|00 02 21|$(-1,-1)$|4|16|873216|
|11|00 11 22|$(-1,-1)$|2|16|2105815|
|12|00 12 21|$(0,0)$|4|16|1714733|

For each translated oriented triple use the first site of the lexicographically sorted normalized triple as anchor, translated with it. Keep the triple if all three are contrarians and no others occur within sup distance 10 of this anchor. Its probability is $p^3(1-p)^{438}$. The small spans and $L\ge25$ ensure there are no torus identifications among the counted triples: each coordinate projection has a unique largest cyclic gap, whose complement fixes the lift up to translation.

Every site of a triple region is within sup distance 5 of **every** member. If two such regions overlap, all three contrarians of one are within 10 of the other's anchor, so the triples coincide. If a present pair block overlaps such a region, the pair's endpoints are within $5+3$ of the anchor and must belong to the triple. In every listed triple any internal diagonal pair has the third member inside its four-by-four block (also checked by the program), contradicting presence. Hence the retained blocks and regions can all be counted simultaneously. No independence of their costs is needed. Summing orientation counts times $M/(2\cdot10^6)$ gives $C$.

## Local certificates

The only new finite calculation is specified here and in [check.py](check.py). For a row give the three sites type $-1$ and the other sites of $S$ type $+1$. Put $B_0=10^6$ and $n=|S|$. Enumerate spins by bits in lexicographic site order with bit one denoting spin minus. For each local state $z$ and site $i$, let $G_i(z)$ contain every possible $g_i$ as exterior neighbors vary. If the internal neighbor spin sum is $k$ and there are $m$ missing neighbors, use $-\tau_i s_i(k+v)$ for $v=-m,-m+2,\ldots,m$. For any integer table $U$ set
$$
P(U,z)=\sum_{i\in S}\min_{g\in G_i(z)}
\left[(1+\operatorname{sgn}g)(U(z^i)-U(z))
       +B_0(2-\tau_i)g_+\right].
$$
Here $z^i$ flips bit $i$. Starting from zero perform exactly 640 simultaneous steps
$$
U_{\rm next}(z)=U(z)+\left\lfloor P(U,z)/(2n)\right\rfloor.
$$
No convergence assumption is involved. With the final table the minimum of $P$ is the displayed integer $M$. Global spin reversal preserves all gains, so the function can be stored symmetrically and half the rows checked. The update before rounding is a minimum of convex combinations with nonnegative added costs bounded by $6 B_0$ per step, so the generating arithmetic fits easily in signed 64 bits. The separate replay uses Python integers and literal enumeration of exterior sums, without trusting the optimized gain classification in the generator. Run **python -B -I -X utf8 check.py** with NumPy and Numba installed. The [recorded output](check_output.txt) includes the rational aggregate.

For every full state the sum of the independent minima is no larger than the expression with its actual exterior. Consequently
$$
\sum_{i\in S} c_i r_i + \mathcal L(U/B_0) \ge M/(2B_0).
$$
Taking stationary expectation conditional on types proves the local assertion. The unused spins may evolve arbitrarily according to the given process.

## Remaining question

The bound excludes saturation of the isolated-pair term to within $o(p^3)$, even along arbitrary growing volumes. It does not prove the requested leading upper bound or fix the unrestricted cubic coefficient. The dynamics underlying the question are related to [Misiak and Miękisz](https://arxiv.org/abs/2612.34395), with the precise stationary gain and update rates taken from the proposal. The check here concerns the ten triple inequalities and packing geometry. The two-site block estimate is an explicit dependency on Soga's prior work.

The [work log](log.md) records the source comparison and certificate checks.
