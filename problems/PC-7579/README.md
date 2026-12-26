# PC-7579 · Separated walls, small denominators and a lower bound on failure probability

**Partial result.** For [PC-7579](https://openrsi.foundation/openrsi-physics/commons/p/PC-007579/) I use the unnormalized permutation vectors and block duals of [*An efficient classical algorithm for OTOCs in chaotic quantum dynamics*, Eqs. (7)–(9), (A10)–(A12), (B1)](https://arxiv.org/pdf/2611.12773). The estimate in (B1) concerns individual circuit draws. An average transfer calculation alone would miss even the sign cancellations involved in a first return.

Let $d=t_2-t_1\ge2$ and $K=2/5$. Start with three distinct transposition jumps, in an ordered geodesic from $\eta=(1234)$ to $e$. Use bulk block boundaries $x_i$ that are mutually separated and separated from the spatial edges by more than $2d+8$ sites at the initial cut, with space for the cones at every subsequent cut. The terminal profile has the same ordered jumps at
$$
 x'_i=x_i+\sigma_i(d-2k_i),\quad
 \sigma_i\in\{-1,1\},\quad 0\le k_i\le k_0,\quad 2k_i\le d .
$$
Here $k_0$ is fixed. The two conclusions are as follows.

1. Even with **all gates outside three narrow strips fixed arbitrarily**, the mean of $Z$ over independent Haar gates in the strips is
$$
 M=K^{3d}\prod_{i=1}^3{d\choose k_i}.
$$
The corresponding mean of $W$ is zero. There are $b,c>0$ depending only on $k_0$ such that
$$
 \Pr\{|Z|\le e^{-bd} M\mid\text{outside}\}\le e^{-cd}.
 \tag{1}
$$
2. Take all three displacements equal to $+d$. Put $p=\Pr_{U(4)}(\|U-I\|_{\rm op}\le 1/16)>0$ for normalized Haar measure. Then
$$
 \Pr\left\{|W|>0,\quad |W|\ge \frac{27^{d-1}}{2^d(4/3)^3}|Z|\right\}
 \ \ge\ p^{d-1}.
 \tag{2}
$$
Only $d-1$ gates have to be restricted. Consequently along such transitions with total depth $T=O(d)$ the probability of violating any proposed polynomial-prefactor relative suppression is **at least exponential** for large $d$. Such bulk placements fit by taking $t_1$ a sufficiently large multiple of $d$. This rules out a superexponential failure bound. It remains compatible with an exponential upper bound, the goal of the question.

## Why separated four-replica profiles reduce exactly

Advance the bra as in Eq. (7). Let $D_j$ denote the retained insertion at relative time $j$. Each term in it is a dual ket times the corresponding raw bra. Because the layer fixes both, the complementary insertion is $U_j-D_j$ in the replicated notation. Consequently $W$ is the inclusion-exclusion sum over subsets of intermediate cuts, with a product of full transfers between consecutive cuts, summed over retained profiles at the cuts. The terminal layer fixes the terminal dual and may be omitted.

A constant permutation on a region stays fixed under all internal gates. A raw constant block against its matching dual contributes one. The extra right-hand identity sites of a growing edge circuit can therefore be included in advance. A different label on even one untouched whole block kills the contraction. After $h-1$ layers around a single jump at bond $x$ (sites $x,x+1$), the affected sites lie in $[x-h+2,x+h-1]$ for $h\ge2$. Grouping in the next layer expands the block envelope to $[x-h+1,x+h]$. Hence a retained jump at step $h$ can move at most $h$, with parity $h$. This also holds for one step by direct block grouping. Cones remain disjoint even for reachable intermediate positions.

Inside one cone multiply out the right background permutation, which commutes with the replicated evolution. This relabels both the raw block states and their duals. The remaining jump is a swap $F$ of two active replicas against identity. Evolution acts on the active pair and leaves the other two replicas as identities. There is a subtlety here because a four-replica dual uses all 24 permutations. On each final two-site block one may twirl the arriving operator before pairing it with the dual, since the dual is invariant. For any operator on the active pair tensored with the spectator identity this twirl belongs to
$$
 \operatorname{span}\{I,F_{\rm block}\}\otimes I_{\rm spectators}
$$
by the two-copy commutant. This holds termwise in a tensor expansion across blocks. The full permutation basis on the block of Hilbert dimension four is linearly independent. The only surviving dual coefficients are precisely the two-copy coefficients, since expansion in that basis is unique. Restore the background labels.

Each cone therefore permits just its two initial labels. Unaffected domains between cones force at least one switch in each. The retained length budget of three permits exactly one in each. For any segment starting on a reachable profile the full transfer factors into three single-swap transfers $z_i$ on disjoint cones. If a required displacement exceeds the speed bound, the transfer vanishes. This reasoning applies to each segment in the inclusion-exclusion sum, including the last one. Any contributing cut history must consequently be reachable both from the initial and to the final profile.

## Conditional averaging and a uniform inverse moment

In layer $h+1$, $0\le h<d$, select exactly the gates straddling bonds
$$
 x_i+\sigma_i(h-2j),\qquad
 0\le j\le k_i,\quad 0\le k_i-j\le d-h .
$$
There are at most $3(k_0+1)d$ selected gates in total. Starting with a sharp jump, its straddling gate twirls the half-block swap to $K(I+F_{\rm block})$ because the two trace overlaps are both 8 and the Gram matrix is
$\left(\begin{smallmatrix}16&4\\4&16\end{smallmatrix}\right)$.
All other gates on that sharp branch see uniform labels and act trivially. Discard branches from which the target is unreachable by the speed bound, valid even for fixed arbitrary future gates. Iterating gives all nearest-neighbor walks to the target with weight $K$ per step per jump. This proves the claimed mean $M$. At any prescribed subset of cut times, the time intervals use independent selected gates, and summing the intermediate positions just splices the same walks. Thus each unsigned cut sum has mean $M$, and the alternating sum has mean zero.

For clarity, the following elementary small-ball argument gives exponential dependence on the **number of selected gates**. A polynomial $P$ of degree at most four in entries of one $U(4)$ matrix and four in their conjugates satisfies
$$
 \int |P|^{-\delta}\,dU \le C\left|\int P\,dU\right|^{-\delta},
 \qquad \delta=1/64
 \tag{3}
$$
with a finite universal $C\ge1$ and infinite right side allowed. To see this, cover the group by finitely many translates of a Cayley chart $U=V(I+iX)(I-iX)^{-1}$ on a fixed closed cube of Hermitian $X$ with nonempty interior around zero. The Haar density is bounded there. Clearing denominators with $\det(I-iX)^4\det(I+iX)^4$ gives a polynomial $Q$ of degree at most 32 in the real coordinates. The multiplier is bounded above and below. On each chart $\|Q\|_\infty\ge c_0\|P\|_\infty$ for some uniform $c_0>0$ by finite-dimensional norm equivalence, since a real-analytic function on the connected group vanishing on the chart vanishes everywhere.

For nonzero $Q$ the sublevel volume at $\epsilon\|Q\|_\infty$ is $O(\epsilon^{1/32})$ for $0<\epsilon<1$. Use radial lines from a maximum point on the cube. On a ray with sublevel length $L>0$, choose 33 sublevel points spaced by at least $L/66$ by successively removing intervals of radius $L/66$. Lagrange interpolation at radius zero gives $1\le C_1\epsilon L^{-32}$ using the bounded diameter. Integrate over directions with bounded radial Jacobian. Summing the chart bounds and integrating the tail gives (3), first with the sup norm on the right and then with the absolute mean.

Each selected gate enters $Z$ with precisely the required degree bounds. Integrating one gate preserves the degree bounds in each remaining gate. Iterating (3) bounds the conditional inverse moment by $C^{3(k_0+1)d}M^{-\delta}$. Markov's inequality gives (1) for any $b$ with $c=\delta b-3(k_0+1)\log C>0$. The argument does not assert a small value of $b$.

## A rare-event obstruction on the fastest rays

For the all-right case any intermediate retained profile connecting the ends is unique at its time. Consider a single segment of length $m$ on one ray, with its wall at the middle bond of $2m$ sites. At the target every one of the $m$ blocks there carries the swap dual. The initial active operator is a swap on the left $m$ sites times identity on the right $m$. Use unnormalized Pauli strings and write $a_{RP}$ for the real Pauli coefficients of the evolved $P\otimes I_{\rm right}$ after $m-1$ layers, where $P$ ranges over the $4^m$ left strings. Then
$$
 z=(2/15)^m\sum_{P}\sum_{R:\ \text{every final pair nonidentity}}a_{RP}^2.
 \tag{4}
$$
Indeed the input swap contributes $2^{-m}\sum_P P\otimes P$ on the left. Each final pair has dual $(F_{\rm block}-I/4)/15=(1/60)\sum_{Q\ne I} Q\otimes Q$ over its 15 nonidentity strings. The two traces give a factor $2^{4m}$. Thus $0\le z\le(8/15)^m$ by conservation of coefficient norm.

Restrict the $d-1$ straddling gates on the fastest ray of **one** wall, in layers 1 through $d-1$, to operator distance $\epsilon=1/16$ from identity. For each segment of that ray its last pair must be active in (4). The only reachable site in that pair is the front site at distance $m-1$. To reach it one must have nonidentity on the advancing front at each of the $m-1$ layers. One can insert the corresponding Pauli projections exactly, because any discarded term is forever one step behind. At each crossing the newly reached site was identity. The identity gate has zero output after this projection, and conjugation by a restricted gate differs from the identity map by at most $2\epsilon$ in induced Hilbert-Schmidt norm. Other gates preserve the norm. Thus (4) gains a factor at most $(2\epsilon)^{2(m-1)}$ relative to its upper bound.

Write $a_{s,t}=Z(s,t)/K^{3(t-s)}$ along the unique cut profiles, with $m=t-s$. Independence is unnecessary for the resulting deterministic bounds
$$
 a_{s,s+1}=1,\qquad 0\le a_{s,t}\le C_*\,\beta^{m-1},\qquad
 C_*=(4/3)^3,\quad \beta=4\epsilon^2 C_*=1/27.
$$
Set $r_0=1$ and $r_t=-W(0,t)/K^{3t}$ for $t>0$. Grouping by the last intermediate cut gives
$r_t=-\sum_{s<t}r_s a_{s,t}$.
Inductively $|r_t|\ge |r_{t-1}|/2$, since all terms other than $s=t-1$ have combined magnitude at most
$$
 |r_{t-1}| C_*\sum_{m\ge2}(2\beta)^{m-1}
 = |r_{t-1}|\,128/675 .
$$
Hence $|W|\ge K^{3d}2^{-d}$ on an event of probability $p^{d-1}$, giving (2) even if $Z=0$.

## Checks and limits

Run `python -B -I -X utf8 check.py` with NumPy. [The check](check.py) tests the unreduced 24-dimensional Gram inversion against the two-copy reduction. It also evaluates (4) exactly for finite Clifford circuits, where Pauli evolution is a signed permutation. A separate expansion tiles each wall by its own first returns. The triple irreducible sum retains exactly the tilings whose three internal cut sets have empty intersection, by inclusion-exclusion over simultaneous visits. This is compared to the recursion on the factored full transfer with integer arithmetic after multiplication by $15^{3d}$. [Output](check_output.txt) includes zero denominators in the discrete test ensemble. These zeros carry no implication for their probability under Haar measure.

Neither the mean cancellation nor (1) controls the typical absolute numerator tightly enough to prove relative decay. An upper bound on the failure probability, wider walks with $k_i$ growing with depth, and merging cones remain open.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
