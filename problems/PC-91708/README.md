# PC-91708 · The stick model percolates at 0.95

**Partial result.** On the square lattice the probability of infinite forward reachability in the stick model is positive at $\varepsilon=19/20$. In fact, for a square of side $L$ the probability that every vertex has finite forward reach decays exponentially in $L$. The bound improves the stick side of the comparison in [Xiaotian Li's proposal #17968](https://github.com/OpenRSI-Foundation/physics-commons/issues/17968). I obtain no ordering with the corner threshold.

[Chen, Theorem 1 and Lemmas 2–3](https://arxiv.org/pdf/2609.10067) proved percolation at $0.99$ by a Peierls argument with a weighted turn count. I use the same boundary and local costs. The change is to retain **both occurrences of the same cell** when opposite sides of that cell lie on the boundary. Their intervening excursion has to come back exactly one lattice spacing away. A recursive count exploits this restriction. [Coupier et al.](https://arxiv.org/pdf/2412.20781) give the comparison context.

## 1. Boundary words

Put $\delta=1-\varepsilon=1/20$. Start all vertices of a square as sources. If their union of forward clusters is finite, it is connected. Fill all finite complementary components. Its exterior boundary is a simple dual circuit. Indeed the inside and outside are connected, so the edge cut is minimal. Its dual has even degrees and contains a simple cycle, which already cuts the lattice. Every inside cell incident to this boundary belongs to the original reachable set, so every outward arrow across the circuit is absent.

Orient the circuit counterclockwise, calling its left side inside. A cell means the dual unit square centered at a primal site. According to the sides of an inside cell used on the circuit, the probabilities of the required absences are

| Sides | One | Two adjacent | Three | Two opposite | Four |
|---|---|---|---|---|---|
| Weight | $r=1/2+\delta/4$ | $\delta/2$ | $\delta/4$ | $1/2$ | $0$ |

These follow by inspecting the two axis choices and the four possible single arrows. Weights multiply over distinct cells. Drop zero-weight cases. Adjacent sides in a cell are necessarily consecutive in the cyclic word by simplicity. A left turn stays in a cell. Non-left turns are straight $S$ or right $R$ and separate different cells.

A cell with just two opposite sides on the circuit appears twice. Join the two edge midpoints inside this cell. These chords are disjoint and interior except at the endpoints, so their pairs do not interlace. Root the word in a cell containing a left turn, starting at its first edge. Such a cell exists by total turning and has no chord. The pairs now delimit disjoint or nested intervals.

## 2. Excursions and the two exclusions

For a pair, rotate and translate so the first side ends going east at $(0,0)$ and the second side starts going west at $(0,1)$. The intervening part, called the excursion, excludes the two sides and includes the turns at their inner ends. It starts and ends with separators. Its displacement is $(0,1)$, and its signed quarter-turn count is $+2$. To see the latter, close it by the downward edge from $(0,1)$ to $(0,0)$. This unused side lies between two interior cells, and the directed subcircuit is simple and positively oriented. At each junction this adds one quarter turn relative to the original separator. Thus the original total is $4-2=2$.

Compress the pair and its excursion into a three-side block going east, north, west. It preserves the directions at both ends, displacement and signed turn count. Apply this recursively, so the children in any word are distinct cells, each represented by a block of $1+j$ edges with $j=0,1,2$ successive internal left turns. A three-side block is either ordinary or a compressed pair. The first and last edge of every block are genuine circuit edges of its represented cell. Inter-block separators are unchanged. Expanding the marked blocks with their specified excursions recovers the original word uniquely.

The root has at least two blocks since a single ordinary block cannot close. If it has only two blocks, both must be three-side blocks with straight separators by total turning four. Count this case separately with a finite bound $2(\lambda B_2)^2$ per starting direction once the excursion estimate below is proved. In particular this accounts for the ordinary two-cell domino. For root words of three or more blocks and for all excursions we use two constraints.

* A three-side block with $S$ immediately before and after has the same inside cell on the preceding and following edges. Those neighbors must both belong to the parent since the blocks in one word have distinct cells. Thus the pattern is possible only when this block alone forms the excursion of that parent pair.
* In any excursion, if both end separators are $S$, the first and last blocks have the same inside cell just beyond the parent. They must coincide as a single block, with $j=2$ by the direction reversal. This is exactly the preceding exception.

In the first statement the neighboring edges are genuine even if their own blocks have been compressed. In the cyclic root word with three or more blocks the neighbors are distinct, so this pattern is impossible.

## 3. Finite inequality for an excursion

Give each distinct cell an extra weight $\lambda$ near 1. Bound the total excursion weight, **excluding its parent**, by $f=1/25$ at every recursion depth. At $\lambda=1$, if child excursions satisfy this bound, the available block weights are bounded by

$$
 B_0=r,\qquad B_1=\delta/2,\qquad B_2=\delta/4+f/2.
$$

At general $\lambda$ multiply each $B_j$ by $\lambda$. The exceptional single three-side block with two straight separators contributes at most $B_2$ at $\lambda=1$. For all other words impose the two exclusions, reduce coordinates modulo 8 and signed turns modulo 12, and allow intersections and any further violations of simplicity. Use $z=9/4$ to weight each signed quarter turn by a factor $z$ to that power. Every genuine excursion acquires the same factor $z^2$.

A state $(x,y,u,a)$ records the current position, turn sum and previous separator, coding $S=0,R=1$. Directions $0,1,2,3$ are east, north, west, south. For each block choice $j$ and new separator $b$ omit $j=2,a=b=0$. Advance by the sum of the unit vectors in directions $u,\ldots,u+j$ taken modulo four. Replace $(u,a)$ by $(u+j-b,b)$. This transition has weight $B_j z^{j-b}$. Let $T$ be the resulting nonnegative row matrix. For first separator $g$ start in $s_g=(0,0,-g,g)$ with weight $z^{-g}$. Use reward $e_g=1$ exactly if the state has $(x,y,u)=(0,1,2)$ modulo the indicated periods and $g+a>0$, otherwise zero.

The following finite checks in [check.py](check.py) use integer arithmetic. Run `python check.py` with assertions enabled. There are $1536$ states and a common denominator $D=57600$.

1. For $h=10$ at $S$ and $12$ at $R$, $\min D(h-Th)=23136>0$, so the weighted maximum norm is contracting.
2. Nonnegative vectors $v_g$ satisfy $v_g\ge e_g+Tv_g$. Hence they bound all stopping sums $\sum_{k\ge0}T^k e_g$. The script constructs the vectors by 240 rounded iterations and an integer multiple of $h$, then verifies every inequality directly. Their entrance bounds give

$$
 B_2+z^{-2}\left(v_0(s_0)+z^{-1}v_1(s_1)\right)
 =\frac{148137283531}{3796875000000}<0.0391<f.
$$

Only the genuine words need have exact turn sum two. Every genuine nonexceptional word contributes its correct weight after untilting and all spurious words have nonnegative weight. This proves the recursive bound. Moreover for $\lambda>1$ sufficiently near one, $\lambda T$ still contracts and the expression with $\lambda B_2$ and $(I-\lambda T)^{-1}e_g$ is continuous and still below $f$. Induction from zero allowed nesting, followed by monotone convergence over finite depths, proves the same excursion bound for such a fixed $\lambda>1$.

## 4. From a weighted sum to percolation

After the two-block exception the root uses only cyclic blocks with the first exclusion and total turn sum four. With one starting direction fixed and summing over starting separators, the tilted root count with $k$ blocks is bounded by two times the maximum row sum of $(\lambda T)^k$. We simply drop the closing conditions and start at the origin with turn sum zero. Untilting costs a common factor $z^{-4}$. The block weights already include the total possible child weights, so summing over $k$ gives a finite bound on the sum of circuit probabilities times $\lambda^N$ up to translation, with $N$ distinct boundary cells. Four starting directions only cost a constant.

Each such circuit has length at most $3N$, so at most $O(N^2)$ translations surround the origin. To surround the source square centered there requires $N$ at least a positive constant times $L$. The union bound therefore gives an exponentially small probability of a finite reachable union. For large finite $L$ this probability is less than one. Some source has infinite reach with positive probability, and translation invariance gives the same conclusion for the origin.

This argument uses no monotonicity of contour probabilities. Adding opposite arrows in a fixed environment with independent uniform thresholds gives the usual monotonicity of forward reachability. The result gives $\varepsilon_c^{\rm stick}\le 19/20$. It leaves the corner side and strict comparison open.

## Research record

[PC-91708](https://openrsi.foundation/openrsi-physics/commons/p/PC-091708/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exact contraction and two supersolution inequalities on 1536 states each. Excursion sum bounded by 148137283531/3796875000000 < 0.0391 < 1/25.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
