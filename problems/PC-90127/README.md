# Prescribed sheet counts for a path-tree test and a signed-field modulus bound

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-90127](https://openrsi.foundation/openrsi-physics/commons/p/PC-090127/).

Let $G$ be finite, connected and loopless, with finite positive edge couplings $J_e$. Parallel edges have distinct labels. Write $t_X$ for the first positive zero of the Ising partition function on $X$ with field $it$ at all vertices, using the lifted couplings. Let $P_v$ be the rooted tree of vertex-simple paths in $G$ from $v$, including the empty path. Each extension carries its last edge's coupling.

**Earlier results and corrected scope.** [Xu Cao and Wenxuan Xiao](https://zenodo.org/records/25270017/files/ising-cumulants-on-random-lifts.pdf?download=1) prove the free path-tree comparison in Theorem 3.1 and develop the extra-copy strictness argument in Proposition 3.2 and Theorem 1.2, including the endpoint test in the discussion of (3.4). Their Theorem 7.1 gives the infimum over finite covers and Theorem 7.2 gives the phase inequalities and spectral-radius criterion. I withdraw any claim to those results. Their comparisons also treat nonnegative field directions beyond the uniform case. The original version of this note had not checked the full text. The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13751#issuecomment-8206406279) prompted this correction.

**What I add.** For a cyclic base and any prescribed finite tree $D$ immersed over $G$ (incident edge labels distinct at each node), define
$$
M(D)=\max_{a\in V(G)}|\{z\in V(D):z\text{ has label }a\}|.
$$
There exists a **connected** $m$-sheet lift containing the specified labelled tree for every integer $m\ge M(D)$, and for no smaller $m$. This concerns existence of a witness, without requiring all lifts to contain one. For $D=P_v$ these witnesses have a strict first-zero advance with a gap independent of $m$. For $D=T_R(v)$, the depth-$R$ nonbacktracking tree, this gives the explicit inequality
$$
\tau \le \min_{H\to G\ \mathrm{connected},\ \deg(H/G)=m} t_H
\le t_{T_R(v)}\quad (m\ge M(T_R(v))),
$$
where $\tau$ is the Cao–Xiao infimum. Thus the minima with **exact** prescribed degree tend to $\tau$ along all integers. I also give a signed imaginary-field bound for the modulus with arbitrary real parts, using a two-sided interval recursion.

## Comparison with the strictness hypothesis

[Issue #2077](https://github.com/OpenRSI-Foundation/physics-commons/issues/2077) treats several restricted base classes and field directions, [#4269](https://github.com/OpenRSI-Foundation/physics-commons/issues/4269) analyzes extremal lifts with weak added interactions, and [#12398](https://github.com/OpenRSI-Foundation/physics-commons/issues/12398) uses a spanning-tree coupling condition.

Cao and Xiao's Proposition 3.2 asks for every base label outside the embedded comparison graph in the same component. This allows their stronger conclusion about all rooted cumulants and nonnegative directions. For the **uniform** first zero, their proof by (3.3) needs just one extra site. When $P_v$ embeds, an extra copy of $v$ exists since $v$ occurs only at the root and a cyclic base has a vertex with two distinct simple paths from $v$. Indeed, take a shortest path to a cycle and continue in its two directions to the same other cycle vertex. In the double cover of the triangle by a six-cycle, the rooted path tree fills both copies of each nonroot label, as in their Fig. 1. The all-label premise fails there. The single-vertex strictness test below is thus a corollary of their method with a weaker premise than their all-label proposition, and is not my main advance. This example does not claim to evade all their other results.

I also use coupling monotonicity of Camia, Jiang and Newman as presented in [Watanabe, Theorem 2.10](https://arxiv.org/pdf/2612.02542), and strict deletion in his Lemma 2.20. For the half difference of pin phases under real shifts and **positive** angles see also his [Appendix E.7, (E.15)](https://arxiv.org/pdf/2612.02542#page=193). I do not claim the common-sign perturbation estimate as a new zero-free principle.

## Prescribing the number of sheets

Necessity of $m\ge M(D)$ is counting in the fibres. Assign distinct indices in each fibre of $D$ from $1,\ldots,m$. For each base edge with one orientation chosen, the prescribed pairs give a partial matching because the map is locally injective. Complete each to a perfect matching independently. If the result is disconnected, consider its component containing $D$. Over a fixed simple base cycle the union of the lifted cycle edges in this component is a nonempty disjoint union of cycles, including doubled edges when the base cycle has length two. At least one of their edges, say $ab$, lies outside the prescribed tree edge set. Its deletion leaves this component connected. In a second component take a lift $a'b'$ of the same labelled, oriented base edge. It also lies on a lifted cycle. Replace $ab,a'b'$ by $ab',a'b$. This merges the components, preserves all prescribed edges, and still gives a perfect matching for that base edge. Repeat until connected. This construction does not require an induced embedding.

The lower bound in the displayed minimum is Cao–Xiao Theorem 7.1. The upper bound follows from this construction by subgraph monotonicity. The limit follows by first fixing $R$ and then sending $R$ to infinity. For the one-vertex test the threshold $M(P_v)$ is exact for admitting the witness, without implying necessity for first-zero advance itself. For example with seven parallel edges and two vertices one has $M(P_v)=7$ while the tree has eight vertices. The construction works exactly at seven sheets.

## One-vertex comparison used in the construction

**Finite test.** Suppose $G$ has a cycle. If, starting at some lift of $v$, the lifted paths of $P_v$ have pairwise distinct endpoints, then $t_H<t_G$. Moreover the gap is bounded below by a strictly positive constant depending only on $G,J,v$. In particular this holds for girth greater than $2(|V(G)|-1)$ in one component of $H$, counting a pair of parallel edges as a two-cycle. Only one vertex needs to pass the test.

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

## A sign-sensitive lower bound for the partition sum

For a graph $X$ take complex fields $h_z+i y_z$ in the exponent, with real $h_z,y_z$ and **either sign allowed independently**. On the path tree at a vertex use the odd extension of $g_e$ and propagate intervals from the leaves by
$$
l_x=y_x+\sum_{e=xc}\min(0,g_e(l_c)),\qquad
u_x=y_x+\sum_{e=xc}\max(0,g_e(u_c)).
$$
Use the label's angle at each occurrence. A tree passes if every interval lies strictly inside $(-\pi/2,\pi/2)$. Fix any order $x_1,\ldots,x_N$ of the vertices, let $X_j$ be the remaining induced graph after the first $j-1$ deletions, and use the path tree rooted at $x_j$ in its component of $X_j$. Write $d_j=\max(|l_{x_j}|,|u_{x_j}|)$ in this tree. If every such tree passes, then for all real fields
$$
\frac{|Z_X(h+i y)|}{Z_X(h)}\ge\prod_{j=1}^N\cos d_j>0.
$$

To see the phase statement, repeat the telescoping argument above. For $R=r e^{2ia}$ with $a$ of either sign the half argument of $f_e(R)$ lies between $0$ and $g_e(a)$ in either order, by complex conjugation and the displayed argument estimate. Each subtree bounds its intermediate child ratio since the other shifts are real. Induction on the rooted connected component gives nonzero conditioned sums whose ratio has half argument in $[l_x,u_x]$. Explicitly, every component left by deleting the root is met by a child edge, so its partition sums at all shifted fields are nonzero by the subtree induction. The two nonzero root terms have angular separation less than $\pi$, proving nonvanishing. For other components in $X_j$, their first later vertex in the order supplies a passing tree on that unchanged component.

Project the two root terms onto their angle bisector. Their sum has modulus at least $\cos d_j$ times the sum of their moduli. The two child partition sums are on $X_{j+1}$ with only real shifts in addition to their original fields. Induct backwards through the order, factoring out the common lower bound for these two moduli relative to their real-field counterparts. The remaining positive sum, with weights $e^{\pm h_{x_j}}$, is exactly the real partition sum on $X_j$. This proves the product estimate.

For one edge with angles $\alpha,-\alpha$, $0<\alpha<\pi/2$, the first root interval is $[\alpha-g_e(\alpha),\alpha]$ and the second root is a singleton. The resulting lower bound is $\cos^2\alpha$. Replacing both angles by their absolute values would fail the tree test once $\alpha+g_e(\alpha)\ge\pi/2$. Thus the signed certificate can work outside the domain certified by that replacement. No optimality is asserted.

## Proof of the test by the earlier comparison method

By endpoint injectivity $P_v$ is a weighted subgraph of the component of the chosen lift. This component is cyclic, for instance by lifting repeated turns around a base cycle until a sheet returns. Therefore it strictly contains the tree. Select one additional edge touching the tree, retaining its other endpoint if new, to form a connected graph $Q$. Lemma 2.20 gives $t_Q<t_{P_v}$, since deleting this edge leaves the tree and at most one isolated vertex with first zero $\pi/2$. Restoring all omitted edges and vertices cannot increase the first zero by coupling monotonicity, initially adding vertices as isolated spins. Hence

$$
t_H\le t_Q<t_{P_v}\le t_G .
$$

Only finitely many such one-edge extensions are possible with labels from $G$. Taking the minimum of $t_{P_v}-t_Q$ over them gives a positive lower bound on the gap. Distinct paths of length at most $|V(G)|-1$ ending at the same lift vertex would yield a cycle of length at most twice that number by cancelling common segments, proving the girth assertion. For a tree base every finite cover is trivial by unique path lifting.

## Dependence and scope

The infimum, finite phase program and nonbacktracking criterion in the earlier draft are covered by Cao–Xiao Theorems 7.1–7.2. They are omitted from this revision except as cited inputs. The question whether every nontrivial finite cover has a strict advance is still open in this argument.

## Reproduction

Run `python -I -B -X utf8 check.py`. The seven-edge example checks the one-edge comparison by exact tangents. The sheet test constructs connected covers with prescribed nonbacktracking trees at the minimum multiplicity and with additional sheets, forcing disconnected initial matchings before merging. The modulus check tests nonuniform signed angles by direct partition sums inside the certified domain. A tree that leaves the stated interval is inconclusive. These examples illustrate the proofs.
