# Strict first-zero comparison by a tree that fits below the simple-path tree's sheet threshold

Feng-Yuan Kuang, Huazhong University of Science and Technology

Partial result for [PC-90127](https://openrsi.foundation/openrsi-physics/commons/p/PC-090127/). Second revision following [the review of the strictness claim](https://github.com/OpenRSI-Foundation/physics-commons/issues/13751#issuecomment-8220267359).

Let $G$ be a finite connected loopless multigraph, with finite edge couplings $J_e>0$. In a cover, the couplings are pulled back from $G$. Write $t_X$ for the first positive zero of the Ising partition function on $X$ at the uniform field $it$. The rooted tree $P_v$ consists of all vertex-simple paths in $G$ from $v$, including the empty path. A node is labelled by the endpoint and an edge by the final edge of the extension. Parallel edges have distinct labels. Containment throughout means a label-preserving subgraph embedding. Extra edges are allowed.

## What I add

**Correction of priority.** On any cyclic base, connected covers with strict advance $t_H<t_G$ exist for every degree $m\ge2$ by [Watanabe, Lemma 3.3 and Proposition 3.5, pp. 20–21](https://arxiv.org/pdf/2612.02542v2#page=20) and [Cao–Xiao, Proposition 6.2, p. 14](https://zenodo.org/records/25270017/files/ising-cumulants-on-random-lifts.pdf?download=1#page=14). Choose a nonbridge, put one $m$-cycle on it and identity matchings elsewhere. The spanning connected remainder ensures connectivity. Watanabe's split construction has strictly decreasing first zeros, so even a gap uniform over $m\ge2$ follows. Cao and Xiao also obtain strictness for nonzero nonnegative directions. I withdraw any claim to that existence or gap result.

Requiring $P_v$ only specifies a sufficient local witness for checking a **given** lift. It does not improve the known existence statement or prove that arbitrary lifts satisfy the conjecture. The free-tree comparison and the endpoint injection idea are already in Cao and Xiao, Theorem 3.1, Proposition 3.2 and the discussion of (3.4), pp. 5–7.

**A replacement for the witness.** For $G=K_n$, $n\ge4$, fix $v$. All edges away from $v$ have coupling $J>0$. The edges incident to $v$ may have arbitrary couplings at least $J$. Set
$$
 M=\sum_{i=0}^{n-2}\frac{(n-2)!}{i!},\qquad
 m_*=\left\lceil\frac{1+(n-1)M}{n}\right\rceil
     =M-\left\lfloor\frac{M-1}{n}\right\rfloor.
$$
I construct an explicitly labelled tree $D$ with as many vertices as $P_v$ such that **every cover containing $D$** satisfies
$$
 t_H\le t_D<t_{P_v}\le t_G.
$$
A connected lift containing $D$ exists at precisely the sheet counts $m\ge m_*$. This reaches the capacity lower bound for any tree of that size. At **every** $m_*\le m<M$, no $P_w$ for any root $w$ can embed in any lift. Hence the new test certifies lifts where the original path-tree test cannot even fit. For example, $K_7$ needs 326 sheets for a simple-path tree, while the modified tree needs 280. I do not claim optimality among smaller comparison graphs or that all such lifts are new cases relative to other methods.

The next sections give a construction for arbitrary immersed trees, exact counts of lifts accepting a specified witness and the proof of the replacement above. A separate signed-field estimate appears at the end.

## Prior inputs

[Xu Cao and Wenxuan Xiao](https://zenodo.org/records/25270017/files/ising-cumulants-on-random-lifts.pdf?download=1) prove the free path-tree inequality and develop the extra-copy strictness argument in Theorem 3.1, Proposition 3.2 and Theorem 1.2. Their all-label condition gives conclusions on rooted cumulants and nonnegative directions. For the uniform field a single extra site suffices by their proof around (3.3). If $P_v$ embeds, a cyclic base forces at least two sheets in that component, since a vertex on a cycle can be reached by two distinct simple paths from $v$. The root label occurs only once in $P_v$, so there is an extra copy of it. Their Theorems 7.1–7.2 give the infimum over finite covers and its phase criterion. I claim none of those results.

I use coupling monotonicity of Camia, Jiang and Newman as presented in [Watanabe, Theorem 2.10](https://arxiv.org/pdf/2612.02542v2), and strict deletion in Lemma 2.20. For pin phases under real shifts with positive angles see [Appendix E.7, (E.15)](https://arxiv.org/pdf/2612.02542v2#page=193). [Issue #2077](https://github.com/OpenRSI-Foundation/physics-commons/issues/2077) treats restricted base classes and field directions, [#4269](https://github.com/OpenRSI-Foundation/physics-commons/issues/4269) treats extremal lifts with weak added interactions, and [#12398](https://github.com/OpenRSI-Foundation/physics-commons/issues/12398) uses a spanning-tree coupling condition.

## Prescribing the number of sheets

Let $D$ be any finite rooted tree immersed in a cyclic base $G$, so the projected incident edges at each node are distinct. Write $n_a$ for the number of its nodes labelled $a$, $d_e$ for the number of its edges labelled $e$, and $M(D)=\max_a n_a$. A connected $m$-sheet cover containing $D$ exists exactly when $m\ge M(D)$.

Necessity of $m\ge M(D)$ is counting in the fibres. Assign distinct indices in each fibre of $D$ from $1,\ldots,m$. For each base edge with one orientation chosen, the prescribed pairs give a partial matching because the map is locally injective. Complete each to a perfect matching independently. If the result is disconnected, consider its component containing $D$. Over a fixed simple base cycle the union of the lifted cycle edges in this component is a nonempty disjoint union of cycles, including doubled edges when the base cycle has length two. At least one of their edges, say $ab$, lies outside the prescribed tree edge set. Its deletion leaves this component connected. In a second component take a lift $a'b'$ of the same labelled, oriented base edge. It also lies on a lifted cycle. Replace $ab,a'b'$ by $ab',a'b$. This merges the components, preserves all prescribed edges, and still gives a perfect matching for that base edge. Repeat until connected. This construction does not require an induced embedding.

For example, $M(P_v)=7$ for a base with two vertices and seven parallel edges. For the radius-$R$ ball $T_R(v)$ of the universal covering tree, completion yields the deterministic estimate
$$
 \tau < \min_{H\to G\ {\rm connected},\ \deg(H/G)=m}t_H
       \le t_{T_R(v)}\qquad(m\ge M(T_R(v))),
$$
where $\tau$ is the infimum from Cao–Xiao Theorem 7.1. The strict lower bound is theirs. For the upper bound restore omitted edges after adding isolated vertices, using coupling monotonicity. Since $t_{T_R(v)}$ decreases to $\tau$ by the same theorem, the minimum tends to $\tau$ along the full sequence of sheet counts. The point of this construction is the explicit sufficient size at each radius.

## Exact counts at a fixed lift of the root

Assume $m\ge M(D)$ and fix the root at index 1 of its fibre. Distinguish all sheet indices separately in each fibre. Among the $(m!)^{|E(G)|}$ possible lists of edge matchings, the number $A_m$ admitting this embedding is
$$
 A_m=\frac{\prod_{a\in V(G)}(m)_{n_a}}{m}
      \prod_{e\in E(G)}(m-d_e)!,
 \qquad (m)_j=m!/(m-j)! .
$$
For smaller $m$ put $A_m=0$. In fact the first factor counts the assignments of node indices, with the root fixed. Every specified matching on $d_e$ pairs has $(m-d_e)!$ completions. With all matchings given, path lifting from the chosen root forces the entire embedding if it exists. This prevents overcounting. In particular for $D=P_v$ the ratio of $A_m$ to the total is an exact fixed-root version of the endpoint probability bounded using (3.4) of Cao and Xiao.

Let $C_m$ count the connected lists among these. With $N=|V(G)|$ and $E=|E(G)|$,
$$
 C_m=A_m-\sum_{r=1}^{m-1}
 \binom{m-1}{r-1}\binom mr^{N-1} C_r\,((m-r)!)^E .
$$
Indeed the component containing the root has equal size $r$ in every fibre by connectedness of the base. The binomials choose its indices. Its matchings must provide the entire rooted witness, whereas the complement is unconstrained. At $m=M(D)$ every list counted by $A_m$ is connected because the component containing the tree uses a full fibre.

## Tree phases

Define $g_e(a)=\arctan(\tanh J_e\tan a)$ on $[0,\pi/2)$ and extend continuously at $\pi/2$. On a rooted tree, starting from the leaves, use the phases

$$
\theta_x=t+\sum_{e=xy,\ y\ {\rm child}}g_e(\theta_y).
$$

They are continuous and strictly increasing up to the first crossing of $\pi/2$. The root reaches that value before any child does. Indeed by induction the first child to reach it would already contribute $\pi/2$ in addition to the positive $t$. The crossing equals the first partition zero. To see this, the two conditioned sums at a vertex with spin fixed to $+$ and $-$ are conjugates. At a leaf their ratio is $e^{2it}$. Combining a child of ratio $R$ multiplies the parent ratio by

$$
f_e(R)=\frac{e^{J_e}R+e^{-J_e}}{e^{-J_e}R+e^{J_e}} .
$$

For $R=e^{2ia}$ this equals $e^{2i g_e(a)}$, and the factors in both conditioned sums are nonzero for $a<\pi/2$. Thus at and before the root crossing the conditioned sums at the root are nonzero with ratio $e^{2i\theta_{\rm root}}$. Their sum first vanishes at the crossing.

## Moving leaves to reduce the sheet count

In $K_n$, the label $v$ occurs once in $P_v$. Each other label occurs $M$ times by ordering any number of the other $n-2$ available vertices before that endpoint. Thus $|P_v|=1+(n-1)M$. Every choice of root gives the same multiplicities.

**Local change.** Choose a path prefix from $v$ visiting all vertices except $b,c$. Its terminal vertex $a$ differs from $v$, since $n\ge4$. The two children of this prefix are $b$ and $c$. Each has exactly one child, a leaf carrying the other's label. Remove the $c$-leaf below $b$ and attach a new $v$-leaf below $c$. This is still a tree immersion. The child $c$ now has incident edges to the three distinct labels $a,b,v$. Returning to $v$ along this walk is allowed for an immersion. The multiplicity of $c$ drops by one and that of $v$ increases by one.

Take any nonempty selection of these changes at distinct such prefixes. All prefixes have the same depth, so their affected branches are disjoint. Call the resulting tree $D$. To show $t_D<t_{P_v}$ assume instead $t_D\ge t_{P_v}$ and evaluate both recursions at $t=t_{P_v}$. All nonroot phases are then in $(0,\pi/2)$. Write $g=g_J$, $u=g(t)>0$ and $u'=g_{J_{cv}}(t)\ge u$. Before the change the two children contribute $2g(t+u)$ in total to the phase at $a$. Afterwards their contribution is
$$
 g(t)+g(t+u+u')\ge g(t)+g(t+2u)>2g(t+u).
$$
The first inequality uses monotonicity. For the second, $g'(z)=q/(\cos^2 z+q^2\sin^2 z)$ with $q=\tanh J\in(0,1)$ is strictly increasing there. Every changed prefix now has a strictly larger phase. All ancestor transmissions are strictly increasing. The new root phase is therefore greater than $\pi/2$, contradicting the assumption. This comparison uses strict convexity of the same tree message discussed by Cao and Xiao on p. 15.

**Balancing the fibres.** Put $h=\lfloor(M-1)/n\rfloor$. We make $h$ changes targeting each label $c\ne v$. For each unordered pair of remaining labels there are $(n-3)!$ distinct prefixes. For $n\ge5$ split these equally between the two choices of target. Each label is now offered $(n-2)!/2$ distinct prefixes, with no conflicts. For $n=5$ this is $3=h$. For $n\ge6$, $M<3(n-2)!$ by the exponential series, so $h\le(n-2)!/2$. Select any $h$ offered prefixes per label. When $n=4$ we have $h=1$ and use the cyclic orientation on the three nonroot labels, targeting the head of each directed pair. There is at least one change for all $n\ge4$.

The nonroot labels now have multiplicity $M-h$ each, and the root label has multiplicity $1+(n-1)h\le M-h$. Thus
$$
 M(D)=M-h=m_* .
$$
The sheet construction gives a connected lift at every $m\ge m_*$. In any supplied lift the test can be made by following the prescribed paths from a candidate root and checking that all endpoints, including those of the new return walks, are distinct. For any successful test, adding isolated spins then restoring omitted edges gives $t_H\le t_D$ by monotonicity. Cao–Xiao Theorem 3.1 gives $t_{P_v}\le t_G$, completing the strict comparison. Finally, fewer than $m_*$ sheets would give fewer total sites than $|D|$. This lower bound concerns the size of the witness, with no lower bound inferred for strict advance itself.

## An angle bound allowing real perturbations

For completeness the following reproduces the common-sign direction of the free-tree bound needed here and sets up the signed recursion. I do not claim the common-sign result as new.

The known comparison for any connected $X$ rooted at $x$ is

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

## Dependence and scope

The argument certifies coverings that contain the indicated tree. It does not settle the question for arbitrary nontrivial covers. Neither the exact rooted counts nor the signed-field bound require that every cover pass either test.

## Reproduction

Run **python -I -B -X utf8 check.py**. The [checks](check.py) complete the modified tree on $K_4$ through $K_8$ at the claimed minimal degree, verify connectivity and give two rational tangent separations for $K_4$. They enumerate all labelled matchings for a three-edge star through four sheets, including 5,184 successful lists of which 4,608 are connected at four sheets. Earlier tests on seven parallel edges and 729 signed-field examples are retained. These are finite illustrations. See [output](check_output.txt) and the [work record](log.md). OpenAI Codex assisted with research, derivation, code and drafting.
