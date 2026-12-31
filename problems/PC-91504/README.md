# A local flux constraint and a strict inradius bound for the rotor shape

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-91504](https://openrsi.foundation/openrsi-physics/commons/p/PC-091504/) · [Check](check.py) · [Output](check_output.txt) · [Research summary](log.md)

OpenAI Codex assisted with source comparison, derivation, drafting and checks. Partial result for independent review.

## Result

For [#14682](https://github.com/OpenRSI-Foundation/physics-commons/issues/14682) write $\mu$ for the gauge of the deterministic shape $B$. Then for an absolute $\delta>0$,
$$
 |\nabla\mu|_2^2 \le (1/2-\delta)\|\nabla\mu\|_1\quad\text{a.e.},
 \qquad \overline{D}(0,1/[\sqrt2(1/2-\delta)])\subseteq B .
$$
In particular the inradius exceeds $\sqrt2$. At a regular boundary point with unit outer normal $\nu$ the corresponding support inequality is $h_B(\nu)\ge 1/[(1/2-\delta)\|\nu\|_1]$. We do not show that the support is constant. The related [#13194](https://github.com/OpenRSI-Foundation/physics-commons/issues/13194) concerns nonuniform bias.

We use the passage shape and complete-circuit property of [Bou-Rabee and Peres, Propositions 3.2–3.4 and Lemma 2.1](https://arxiv.org/pdf/2608.23545#page=12). At a circuit endpoint, every vertex previously visited before the circuit had exactly four departures during it. A newly visited site has one to four. Thus its endpoint rotor freezes at its first completed circuit of discovery. Uniformly in bounded scaled regions, the first discovery circuit $\tau(v)$ satisfies $\tau(v)/n=\mu(v/n)+o(1)$ almost surely by their passage convergence and lattice Lipschitz bound. At the origin take discovery time zero.

## A finite obstruction to polarized last exits

Label rotors $N,E,S,W$ by $0,1,2,3$. Define
$$
 w(N)=(-1,1)/2,\quad w(E)=(1,1)/2,\quad
 w(S)=(1,-1)/2,\quad w(W)=(-1,-1)/2 .
$$
A clockwise update changes $w$ by the step taken. We first show that any specified pair of final directions can be excluded from occupying *all* of an $L\times L$ square by one pattern of initial rotors there and on its surrounding one-site shell. Take $L=200$.

At a circuit endpoint let $a_v,b_v$ be initial and final labels. The number of steps from $v$ along direction $j$ is
$$
 m_v+{\bf1}_{j\le b_v}-{\bf1}_{j\le a_v},\qquad
 4m_v+b_v-a_v=\text{departures at }v .
$$
This follows by cycling, including at unvisited sites. The integers $m$ on neighboring sites differ by at most 3, since $\tau$ differs by at most one and at circuit $k$ the departure count lies between $4(k-\tau)_+$ and $4(k-\tau)_++4$. On the connected shell of $P=4L+4$ sites the differences therefore give at most $7^P$ possibilities modulo a common constant.

Fix the shell's initial labels. Inside, restrict initial rotors to directed forests exiting the square. There are at least $5^{L^2/2}$ such choices. Tile with vertical dominoes. The upper site may point north, east or down to its partner. The lower may point east or up to its partner. Exclude mutual pointing, leaving five choices. Each departure from a domino goes east or to a higher domino, precluding cycles.

For fixed final labels throughout square and shell and fixed shell $m$ modulo constants, at most one such initial forest is possible. Indeed subtract two candidate systems of edge counts, adjusting by a common integer to make the difference zero on the shell. At each interior vertex the four differences correspond to $4(m_1-m_2)+a_2-a_1$ signed updates from $a_1$ to $a_2$. For positive total they are nonnegative with the $a_2$ edge positive. For negative total they are nonpositive with the $a_1$ edge negative. At zero all vanish. Balance holds at every interior site by the closed walk. Across the cut of the positive sites outgoing differences are nonnegative and incoming ones nonpositive. Thus every positive site points into that set under $a_2$, impossible in a forest. The negative set is excluded in the same way under $a_1$. This proves uniqueness.

Hence the number of these initial patterns allowing only the chosen pair inside is at most
$$
 2^{L^2}4^P7^P<5^{L^2/2}.
$$
Fix a forbidden pattern for each of the four pairs on which a signed coordinate of $w$ equals $1/2$. Tile the plane by disjoint enlarged squares of side $L+2$. For each pair the pattern frequency is almost surely $4^{-(L+2)^2}$ in any expanding rational rectangle by independence. Every occurrence forces at least one coordinate deficit of one inside, even at arbitrarily late circuit endpoints.

## The same field across all scales

Let $e(v)=w(b_v^\infty)-w(a_v)$ with the frozen labels. Pass to any weak-star subsequential limit $E(x)$ of $e(\lfloor nx\rfloor)$ locally in the plane. The initial $w$ has zero mean and vanishing scaled averages by the strong law. Applying the rectangle bounds and differentiation gives
$$
 \|E(x)\|_\infty\le 1/2-\delta,\qquad
 \delta=4^{-(L+2)^2}/(L+2)^2
$$
almost everywhere. Crucially, this limit is independent of the **choice of circuit multiplier** along the same subsequence, since the frozen field is defined on the whole lattice.

For rational $s>0$ telescope the changes of a smooth compactly supported $\phi(v/n)$ around the first $\lfloor ns\rfloor$ circuits and divide by $n$. Taylor expansion gives
$$
 0=\int_{\mu<s} E\cdot\nabla\phi+\int (s-\mu)_+\,\Delta\phi
   =\int_{\mu<s}(E+\nabla\mu)\cdot\nabla\phi .
$$
Indeed the first-order step sum at each visited site is its frozen displacement and is zero elsewhere, with the scaled indicator converging off the boundary. Complete turns give the Laplacian with coefficient $n^{-2}$ per turn and partial turns give a total $O(n^{-1})$ second-order error after dividing by $n$. There are $O(n^3)$ steps by the shape bound and circuit property, so the cubic remainder also tends to zero. Integration by parts gives the last expression.

Extend by continuity to all $s>0$. For $J=E+\nabla\mu$ this yields both $\operatorname{div}J=0$ and $\operatorname{div}(\mu J)=0$ distributionally, the latter by integrating in $s$ over an interval from zero to above the maximum gauge on the test support. Testing the former with $\mu\phi$ by smooth approximation in $W^{1,1}$ gives $J\cdot\nabla\mu=0$ almost everywhere. This proves the gradient constraint. The set of gradients is bounded in Euclidean norm by $\sqrt2(1/2-\delta)$, so mollification gives the stated Lipschitz and disk bounds. At any differentiability point of a convex gauge the gradient is the limit of gradients from a full-measure set by the supporting inequality and uniqueness. At regular boundary points it equals $\nu/h_B(\nu)$, giving the support assertion.

Run `python -B check.py` here for the finite checks.
