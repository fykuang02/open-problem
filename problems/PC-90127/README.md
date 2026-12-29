# A one-vertex test and the infimum of Lee–Yang zeros over finite covers

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-90127](https://openrsi.foundation/openrsi-physics/commons/p/PC-090127/).

Let $G$ be finite, connected and loopless, with finite positive edge couplings $J_e$. Parallel edges have distinct labels. Write $t_X$ for the first positive zero of the Ising partition function on $X$ with field $it$ at all vertices, using the lifted couplings. Let $P_v$ be the rooted tree of vertex-simple paths in $G$ from $v$, including the empty path. Each extension carries its last edge's coupling.

**Finite test.** Suppose $G$ has a cycle. If, starting at some lift of $v$, the lifted paths of $P_v$ have pairwise distinct endpoints, then $t_H<t_G$. Moreover the gap is bounded below by a strictly positive constant depending only on $G,J,v$. In particular this holds for girth greater than $2(|V(G)|-1)$ in one component of $H$, counting a pair of parallel edges as a two-cycle. Only one vertex needs to pass the test.

**Extremal value.** Replace vertex simplicity by nonbacktracking, truncating at depth $R$, to obtain $T_R(v)$. Then

$$
\inf_{H\to G\ \mathrm{finite}} t_H
=\inf_{H\to G\ \mathrm{finite,\ connected}} t_H
=\lim_{R\to\infty} t_{T_R(v)} .
$$

The same limit holds along any sequence of covers in which $T_R(v)$ lifts injectively at one vertex for depths tending to infinity. Below I give a finite-dimensional formula and a criterion for the infimum to be zero. None of this controls the largest first zero of all nontrivial lifts.

## Relation to earlier work

[Issue #2077](https://github.com/OpenRSI-Foundation/physics-commons/issues/2077) treats several restricted base classes and field directions, [#4269](https://github.com/OpenRSI-Foundation/physics-commons/issues/4269) analyzes extremal lifts with weak added interactions, and [#12398](https://github.com/OpenRSI-Foundation/physics-commons/issues/12398) uses a spanning-tree coupling condition. Here the restriction is injectivity of a finite path tree at one lift vertex, for arbitrary positive couplings. I also characterize the infimum over all finite covers by a finite system of phase inequalities.

I use the coupling monotonicity of Camia, Jiang and Newman as presented in [Watanabe, Theorem 2.10](https://arxiv.org/pdf/2612.02542), and the strict edge deletion conclusion of his Lemma 2.20. Section 9 of that work discusses related tree comparisons. The problem card reports a high-probability comparison for random lifts by [Cao and Xiao](https://zenodo.org/records/25270017). I could not verify that manuscript's detailed arguments directly and make no priority claim over it. The conclusions here are deterministic.

## An angle bound allowing real perturbations

Define $g_e(a)=\arctan(\tanh J_e\tan a)$ on $[0,\pi/2)$ and extend continuously at $\pi/2$. On a rooted tree, starting from the leaves, use the phases

$$
\theta_x=t+\sum_{e=xy,\ y\ {\rm child}}g_e(\theta_y).
$$

They are continuous and strictly increasing up to the first crossing of $\pi/2$. The root reaches that value before any child does. Indeed by induction the first child to reach it would already contribute $\pi/2$ in addition to the positive $t$. The crossing equals the first partition zero. To see this, the two conditioned sums at a vertex with spin fixed to $+$ and $-$ are conjugates. At a leaf their ratio is $e^{2it}$. Combining a child of ratio $R$ multiplies the parent ratio by

$$
f_e(R)=\frac{e^{J_e}R+e^{-J_e}}{e^{-J_e}R+e^{J_e}} .
$$

For $R=e^{2ia}$ this equals $e^{2i g_e(a)}$, and the factors in both conditioned sums are nonzero for $a<\pi/2$. Thus at and before the root crossing the conditioned sums at the root are nonzero with ratio $e^{2i\theta_{\rm root}}$. Their sum first vanishes at the crossing.

I claim for any connected $X$ rooted at $x$ that

$$
t_X\ge t_{P_x(X)}.
$$

More precisely take $0\le t<t_{P_x(X)}$ and fields $h_z+it$ with arbitrary real $h_z$. Both conditioned sums at $x$ are nonzero and their ratio has half argument in $[0,\theta_x]$, with the tree phase computed without real perturbations. In particular their sum is nonzero. This holds for a singleton. For the induction delete $x$ and factor over the remaining connected components. Each component has a neighbor of $x$. For any incident edge $e=xy$, the tree at child $y$ is precisely the path tree of that component rooted at $y$, including its initial empty path.

With spin fixed at $x$, the residual fields shift by $\pm J_e$ at each corresponding endpoint. The component partition functions are nonzero for all these shifts by induction. Telescope the ratio by switching the shifts from minus to plus one edge at a time. In one step exclude the shift of the current edge and keep all other shifts fixed. The factor for this step is $f_e(R_y)$ for the conditioned ratio in that component with these intermediate real fields. This includes parallel edges, which simply contribute separate shifts.

If $R_y=r e^{2ia}$ with $r>0$ and $0\le a\le\theta_y<\pi/2$, then $0\le\arg f_e(R_y)\le2g_e(a)$. Indeed up to a positive multiplier the complex number determining its argument is

$$
r+r^{-1}+2\cosh(2J_e)\cos(2a)
+i\,2\sinh(2J_e)\sin(2a).
$$

For positive imaginary part its argument is largest when $r=1$. For $a=0$ it is positive real. Adding the arguments of all factors to $2t$ from the root field gives a total at most $2\theta_x<\pi$, completing the induction.

## Proof of the test

By endpoint injectivity $P_v$ is a weighted subgraph of the component of the chosen lift. This component is cyclic, for instance by lifting repeated turns around a base cycle until a sheet returns. Therefore it strictly contains the tree. Select one additional edge touching the tree, retaining its other endpoint if new, to form a connected graph $Q$. Lemma 2.20 gives $t_Q<t_{P_v}$, since deleting this edge leaves the tree and at most one isolated vertex with first zero $\pi/2$. Restoring all omitted edges and vertices cannot increase the first zero by coupling monotonicity, initially adding vertices as isolated spins. Hence

$$
t_H\le t_Q<t_{P_v}\le t_G .
$$

Only finitely many such one-edge extensions are possible with labels from $G$. Taking the minimum of $t_{P_v}-t_Q$ over them gives a positive lower bound on the gap. Distinct paths of length at most $|V(G)|-1$ ending at the same lift vertex would yield a cycle of length at most twice that number by cancelling common segments, proving the girth assertion. For a tree base every finite cover is trivial by unique path lifting.

## Infimum and finite realizations

The zeros $t_{T_R(v)}$ decrease weakly with $R$ by subgraph monotonicity. Denote the limit by $\tau_v$. Every cover component projects onto the base by path lifting. Choose a lift of $v$ in each component. Its vertex-simple path tree embeds into $T_R(v)$ for $R$ at least the component size, since projections are nonbacktracking and lifts from a fixed start are unique. The angle bound then gives $t_H\ge\tau_v$, taking the minimum over components.

Conversely $T_R(v)$ can be embedded in a finite cover. Give each occurrence of each base vertex a distinct sheet index within its fiber, using as many sheets as the largest multiplicity. For each base edge choose one orientation. The tree prescribes a partial bijection between the two fibers, since no incident label repeats at a tree vertex. Complete these bijections independently. The component containing the tree is a connected finite cover and its first zero is at most $t_{T_R(v)}$. This proves the two infimum equalities, independence of $v$, and the sequence assertion by squeezing. Denote the common infimum by $\tau$.

## A finite phase formula

Use both orientations $e$ of each labelled edge. Write $e\leadsto f$ if $f$ can follow $e$ without immediate reversal of that same edge. The following maximum involves one variable per directed edge.

$$
\tau=\max\left\{t\ge0:
\begin{array}{l}
0\le a_e\le\pi/2,\\
t+\sum_{e\leadsto f} g_f(a_f)\le a_e\quad\text{for each } e,\\
t+\sum_{f\ {\rm out\ of}\ v}g_f(a_f)\le\pi/2\quad\text{for each } v
\end{array}\right\}.
$$

A feasible point bounds every finite tree recursion by induction, using smaller $t$ for strict inequalities at the roots. Conversely for $0<t<\tau$ iterate the edge updates from zero, replacing $a_e$ by the left side of its inequality. These are the phases of successively deeper branches with the incoming edge forbidden. They increase and are bounded by $\pi/2$ since each appears in a finite rooted tree below its first zero. Each full root update is likewise bounded. The limit is feasible by continuity. The zero vector is feasible at $t=0$ and the feasible set is compact, giving the formula including the endpoint.

In particular set $B_{ef}=\mathbf1_{\{e\leadsto f\}}\tanh J_f$. Then $\tau=0$ exactly when $\rho(B)\ge1$, taking the empty matrix's radius to be zero. Indeed $g_f(a)\ge a\tanh J_f$ by differentiation. At a positive feasible $t$, $Ba\le a-t\mathbf1$ and $a>0$, so the weighted maximum norm gives $\rho(B)<1$. Conversely if $\rho(B)<1$, choose $b=(I-B)^{-1}\mathbf1$ by the nonnegative Neumann series. For small $\epsilon>0$, $a=\epsilon b$ works with $t=\epsilon/2$ by Taylor expansion at zero, including all root constraints. The singleton case is immediate.

## Reproduction and scope

Run `python -I -B -X utf8 check.py`. For seven parallel bonds on two sites with $\tanh J=1/2$, the script separates the path tree's first zero from that of one extra leaf using rational tangent arithmetic and constructs covers containing the depth-one through depth-four trees. The calculations illustrate the argument. The proof leaves arbitrary covers failing the finite test unresolved.
