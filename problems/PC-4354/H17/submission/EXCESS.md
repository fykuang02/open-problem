# H17 · An induced-region charge gap for the integer tests

This note proves a finite-volume estimate for the nearest-neighbor repulsive Hubbard model. The proof is independent of a phase separation theorem. The argument uses the marked-path identities from [our H16 proof, Sections 2–3](https://github.com/fykuang02/open-problem/blob/4f47ff950004280971ae6c0f1239b06828d919d5/problems/PC-4354/H16/PROOF.md), adapted from the matching method of [Xinyi Bai, #6406](https://github.com/OpenRSI-Foundation/physics-commons/issues/6406). The large-$U$ estimate below does not use a numerical box certificate.

## 1. An adjacent-sector estimate on arbitrary regions

Let $\Lambda$ be the periodic square lattice of even side $L\ge4$, with real uniform nearest-neighbor hopping one. For every induced subgraph $A\subseteq\Lambda$ consider the centered Hamiltonian
$$
 H_A^c=\frac U2\sum_{x\in A}(n_x-1)^2-
 \sum_{\langle xy\rangle\subset A}T_{xy},\qquad
 T_{xy}=\sum_\sigma(c^\dagger_{x\sigma}c_{y\sigma}+c^\dagger_{y\sigma}c_{x\sigma}).
$$
Let $E_A(q)$ be its minimum at $|A|+q$ electrons, minimizing over spin. For $U\ge18$ put $z=U/2$. For all $1\le q\le |A|$,
$$
 \boxed{E_A(\pm q)-E_A(\pm(q-1))\ \ge\
 \gamma=\sqrt{z^2-8z-8}\ \ge 1.}
 \tag{1}
$$
Use the same sign for both arguments. Moreover $\gamma\ge U/4$ for $U\ge24$, since $3z^2/4-8z-8$ is positive and increasing for $z\ge12$. Particle-hole conjugation on both spins with alternating bipartite sign gives the negative-charge statement from the positive one. No regularity, connectivity, or minimum size of $A$ is needed.

### A positive link weight from the parent torus

Let $D_0$ be the adjacency matrix of the **whole torus** $\Lambda$, with row sum four. Construct real matrices $B_j$ on $\Lambda$ by $B_0=0$, $B_{j+1}(v,v)=0$, and for $v\ne w$,
$$
 z B_{j+1}(v,w) = D_0(v,w)+(D_0 B_j)(v,w)
  +\frac12\sum_{x,y\notin\{v,w\}}
 B_j(v,x)D_0(x,y)B_j(y,w).
 \tag{1a}
$$
These matrices are nonnegative and nondecreasing entrywise, since the right side is a polynomial with nonnegative coefficients and the initial matrix is zero. They are translation invariant and invariant under the square point group, since the recurrence respects these symmetries. Inversion gives symmetry under interchange of the arguments. In particular they commute with $D_0$ by translation invariance on the abelian torus. Let $s_j$ be their common row sum and $b_j$ their common value on a nearest-neighbor pair. For $j\ge1$, $b_j\ge 1/z$ and $4b_j\le s_j$.

We show boundedness uniformly in the torus size. Write $B=B_j$, $s=s_j$, $b=b_j$ just for this count. For $v\ne w$ the quadratic sum in (1a) before multiplication by $1/2$ is
$$
 (B D_0 B)(v,w)-8b B(v,w)+D_0(v,w)B(v,w)^2 .
 \tag{1b}
$$
Indeed $x=v$ and $y=w$ already give zero by the diagonal condition. The excluded terms $x=w$ or $y=v$ each contribute $4bB(v,w)$. Their intersection must be added back once. In summing over $w\ne v$, the linear term $D_0 B$ costs $4s-4b$ and $B D_0 B$ costs at most $4s^2$, omitting its nonnegative diagonal. Thus
$$
 z s_{j+1}\le 4+4s+2s^2-4b-4bs+2b^2 .
$$
For $j\ge1$ this expression decreases as $b$ increases from $1/z$ to $s/4$. Hence
$$
 z s_{j+1}\le P_z(s_j),\qquad
 P_z(t)=4-4/z+2/z^2+(4-4/z)t+2t^2.
$$
The polynomial $P_z$ is increasing on $[0,\infty)$, and the smaller solution of $P_z(t)=zt$ is
$$
 s_*=\frac{z-4+4/z-\gamma}{4}.
$$
Indeed the discriminant is $z^2-8z-8$. We have $s_1=4/z\le s_*$ since $a=z-4-12/z>0$ and $a^2-\gamma^2=96/z+144/z^2>0$. Induction bounds every row sum by $s_*$. Passing to the entrywise limit on the finite torus gives a fixed point of (1a), henceforth denoted $B$, with row sum $s\le s_*$ and nearest-neighbor weight $b\ge1/z$. Every off-diagonal entry is strictly positive by following a shortest path to $w$ in the linear term of (1a). This step uses the parent torus even when the induced subgraph is disconnected. Extend $B$ to a formal endpoint by $B(*,x)=B(x,*)=1$ for $x\in\Lambda$.

### Marking one alternating path

Use the marked-path identities of [our H16 proof, Sections 2–3](https://github.com/fykuang02/open-problem/blob/4f47ff950004280971ae6c0f1239b06828d919d5/problems/PC-4354/H16/PROOF.md), with the symmetric positive off-diagonal weight $g=B$ restricted to $A$. We recall the argument and the precise coefficients needed here. A charge pattern $\eta$ fixes the sets of doubles and holes, leaving spins on the singly occupied sites free. Let $P_\eta$ be its projector. In a pattern of charge $q\ge1$, $Z_q(\eta)$ is the sum over injections from the holes into the doubles, weighted by the product of link weights. Use bijections for $q=0$.

Two ordered injections form alternating cycles and $q$ oriented paths. Each path runs from a double unmatched by the first injection to a double unmatched by the second. Include isolated doubles. Mark one path $\pi$ of odd vertex count $n$, alternating doubles and holes and starting and ending with a double. Its vertices are distinct, and its weight $w_\pi$ is the product of the $n-1$ link weights. For $c=\eta\setminus\pi$, the remaining two injections are arbitrary. The marked edges of each color are uniquely prescribed, giving
$$
 qZ_q(\eta)^2=\sum_{\pi\subseteq\eta} w_\pi Z_{q-1}(\eta\setminus\pi)^2 .
$$
Thus the diagonal multipliers $F_\pi(\eta)=\sqrt{w_\pi}Z_{q-1}(\eta\setminus\pi)/(\sqrt q Z_q(\eta))$ on patterns containing $\pi$, and zero on other patterns, have squares summing to the identity. Compressing the Hamiltonian to the indicated occupations on the marked sites kills all hopping terms meeting those sites. The complementary Hamiltonian acts at charge $q-1$ and has energy at least $E_A(q-1)$, since the removed sites can be adjoined as singly occupied product states with zero mean crossing and internal hopping. This step uses the unrestricted spin minimum. Therefore
$$
 \langle F_\pi\psi,(H_A^c-E_A(q-1)) F_\pi\psi\rangle
 \ \ge z n \|F_\pi\psi\|^2 .
$$
For compatible $c,\pi$ put
$$
 x_{c,\pi}=\frac{\sqrt{w_\pi}Z_{q-1}(c)}
 {\sqrt q Z_q(c\cup\pi)}\|P_{c\cup\pi}\psi\|.
$$
The sum of these squared amplitudes equals $\|\psi\|^2$. The diagonal energy bound is applied **before** this norm decomposition. The two hopping errors below have a common residual pattern $c$, so we write $x_\pi$ for $x_{c,\pi}$.

Expanding the difference between the original quadratic form and its localized sum gives the hopping entries multiplied by $1-\sum_\pi F_\pi(\eta)F_\pi(\eta')$. The two identities [H16 (4)–(8)](https://github.com/fykuang02/open-problem/blob/4f47ff950004280971ae6c0f1239b06828d919d5/problems/PC-4354/H16/PROOF.md) describe this difference using only the two injections and the available edges. Restricting to $A$ is valid because missing vertices and missing hopping edges generate no terms. Upper bounds on the absolute errors are as follows.

* For a move of a marked site to an adjacent single site, let $a_1,a_2$ denote the new-to-old ratios of its two incident link weights, using one for a missing link. The directed cost for $\pi\to\pi'$ is at most
$$
 \frac{a_1+a_2}{2\sqrt{a_1a_2}}\,x_\pi x_{\pi'}.
$$
Indeed relabeling the moved site in the second injection gives the overlap when the mark avoids it. For marks containing it, reversal of the path averages the two incident ratios. Here $w_{\pi'}=a_1a_2 w_\pi$. The hopping block has norm at most one by uniqueness of the spin transfer.
* For deletion of a consecutive pair of sites $x,y$ with $D_0(x,y)=1$, write $\pi'$ for the shorter path and $v,w$ for the two sites flanking the deleted pair, with $*$ at an end. There is always at least one surviving site. The cost for the deletion, including both Hermitian directions together, is at most
$$
 \sqrt2\, r x_\pi x_{\pi'},\qquad
 r^2=\frac{w_\pi}{B(x,y)^2 w_{\pi'}}=
 \frac{B(v,x)B(y,w)}{b B(v,w)}.
$$
To see the factor, extend the first injection of the shorter pattern by the specified link. Marks avoiding the link give the overlap. Reversal of the marked path produces a factor $1/2$ for marks containing it, canceled by the two Hermitian directions. The specified double-hole pattern has two orthogonal spin outcomes under hopping, giving block norm $\sqrt2$. In both types of error the residual $Z_{q-1}(c)$ is the same in the two amplitudes.

### A bound per link and per endpoint

For the move, apply
$$
 x_\pi x_{\pi'}\le
 \frac{\sqrt{a_1a_2}\,x_\pi^2+(a_1a_2)^{-1/2}x_{\pi'}^2}{2}.
$$
The reverse directed move inverts both ratios and has the same symmetric coefficient. Thus the directed sum is bounded by a sum of $x_\pi^2$ times $(a_1+a_2)/2$ for every outgoing move. Each missing link contributes at most two, for a total of at most four for both endpoints, also for a singleton. For each actual link $v,w$, allowing all neighbors on the parent torus gives from its two ends at most
$$
 \frac{(D_0B)(v,w)+(BD_0)(v,w)}{2B(v,w)}
 = \frac{(D_0B)(v,w)}{B(v,w)} .
$$

For the deletion apply
$$
 \sqrt2\, r x_\pi x_{\pi'}
 \le \frac1b x_\pi^2+\frac{b r^2}{2}x_{\pi'}^2 .
$$
Each existing link $v,w$ thus incurs deletion cost at most $D_0(v,w)/B(v,w)$. For an inverse insertion into a gap $v,w$ of the shorter path, there is at most one choice of the two charge types at each ordered pair of sites $x,y$ because they must alternate. For a gap between actual consecutive sites $v,w$, $x,y$ must be distinct from both of them. Ignoring all other exclusions, the coefficient of $x_{\pi'}^2$ from that gap is at most
$$
 \frac1{2B(v,w)}
 \sum_{x,y\notin\{v,w\}}B(v,x)D_0(x,y)B(y,w).
$$
For the gap $*,w$ at the first endpoint the bound is
$$
 \frac12\sum_{y\ne w}B(y,w)\sum_{x\ne w}D_0(x,y)=2(s-b).
$$
The other endpoint is identical. Both gaps exist at a singleton. The omission of $x=w$ is necessary for this endpoint bound.

For every path, summing the move, deletion and inverse-insertion costs gives at most $z$ per actual link by (1a), and at most $4+4(s-b)$ from both endpoints. With $n$ vertices the original diagonal cost was $zn$. Thus the coefficient left on each $x_{c,\pi}^2$ is at least
$$
 zn-z(n-1)-4-4(s-b)
 \ \ge\ z-4-4s_*+4/z\ =\ \gamma .
$$
Summing the squared amplitudes proves (1).
