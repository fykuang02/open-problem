# Depth-uniform conditional information decay without a minimum reset probability

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-14166](https://openrsi.foundation/openrsi-physics/commons/p/PC-014166/). Related discussions include [#7365](https://github.com/OpenRSI-Foundation/physics-commons/issues/7365).

For arbitrary local gates at all depths I obtain a sufficient condition involving **only** the absolute distance of the noise from a reset. In particular this covers ordinary zero-temperature amplitude damping in the readout basis at sufficiently strong but incomplete damping.

[Pu et al.](https://arxiv.org/abs/2612.01582) use a reset expansion with biased normalization. [Qian, #7365](https://github.com/QingyunQian/OpenProblemHunter/blob/8ea235707941e3d6432589889109422792c5dabc/problems/PC-014166-result/proof.md), improves that criterion by a deletion estimate and exhibits a weak-noise obstruction. The degree dependence of my criterion can be worse. Its advantage is a **different** regime where even the improved maximum relative error on a measured bit can be one. The main step is to expand a two-copy difference, resum everything exterior to a single component and take a square root **before** summing over the conditioning record. I use no positivity lower bound for any output string.

## Statement

Use a product input and layers of disjoint local gates (include identities), each followed by independent applications of a single-site channel $N$. Each noise location is a vertex. Join two distinct locations when they are incident wires of the same gate, including on the same side of that gate. Thus a first-layer gate joins all its outgoing locations. Terminal measurements are single-site. Let $\Delta\ge 3$ bound the degree. For any fixed state $\tau$ set
$$
 R(X)=\tau\,\mathrm{Tr}(X),\qquad E=N-R,\qquad \eta=\|E\|_\diamond,
 \qquad t=2\sqrt\eta+\eta,\qquad
 t_*=\frac{(\Delta-2)^{\Delta-2}}{(\Delta-1)^{\Delta-1}}.
$$
Suppose $0<t<t_*$. Define $r=t/t_*$ and $K=t_*(1+1/(\Delta-2))^\Delta$. For disjoint sets of output bits $A,B,C$ at any depth,
$$
 I_P(A:C\mid B)\ \le\ 2\min(|A|,|C|)\sqrt K\,r^{(\ell+1)/2}, \tag{1}
$$
where $\ell$ is graph distance between the final locations in $A,C$. Logs are natural. Infinite distance gives zero, as do zero depth and exact reset. Bounded gate diameter turns this into a spatial exponential irrespective of the shape of $B$.

## A two-copy difference

First take $A$ to be one bit. Write $p(a,b,c)$ for the measured marginal and $p_b$ for the probability of $b$. The conditional product defect averaged over the record is
$$
 d=\frac12\sum_{b:p_b>0}\frac{\|D_b\|_1}{p_b},\qquad
 D_b(a,c)=p(a,b,c)p_b-p(a,b)p(b,c).
$$
Here and below array norms sum absolute values. Clearly $\|D_b\|_1\le 2p_b^2$. To compute $D_b$ take two copies of the circuit. In both terms measure $B=b$ in both copies and $C=c$ in copy one. Take the difference between measuring $A=a$ in copy one or in copy two, with unused outputs traced out.

At each location expand
$$
 N\otimes N=R\otimes R+M,\qquad
 M=E\otimes R+R\otimes E+E\otimes E .
$$
Group terms by the connected component $S$ of $M$ locations containing the final $A$ vertex. Terms with $R\otimes R$ there give zero. For a fixed component the graph neighbours outside it must carry $R\otimes R$. All remaining locations can be summed at once, restoring $N\otimes N$ at each.

A reset terminates its incoming wire by a trace and starts its outgoing wire with a fresh state. Hence this choice separates the gates incident to $S$ from the remaining gates, in both copies. Indeed, any non-reset wire incident to a gate touching $S$ would itself be adjacent to $S$ or in $S$. First-layer inputs split as products. A terminal reset contributes its own independent measurement, allocated to the exterior. Internal reset traces or fresh states can go to different sides of the partition. Thus the exterior is a normalized circuit, identical and independent in the two copies. If $S$ misses the final $C$ locations, exchanging the two copies inside $S$ preserves every tensor since $M$ is swap-invariant as a map on replicas. The two measurement terms then cancel. Every surviving component has at least $\ell+1$ vertices.

## Removing the conditional denominator

Fix a surviving $S$ and separate the $B$ and $C$ records into internal and external terminal bits. Use $b=(u,v)$ in this order. For each of the $3^{|S|}$ choices $j$ of the three summands of $M$, the interior is a product of **signed** one-copy circuits. In copy $i$ measure all its internal $A,B,C$ terminals and denote by $q_i$ the resulting real array. Put
$$
 U_i(u)=\sum_{a,c_{\rm in}}|q_i(a,u,c_{\rm in})|.
$$
If $h_i$ locations of that copy carry $E$, then $\sum_u U_i(u)\le\eta^{h_i}$. This follows by applying the gates and wire maps in time order with idle spectator wires, using diamond norm for the signed maps and trace-norm contraction of channels on Hermitian inputs. It applies also when a gate has fresh incoming states or outgoing traced wires.

Write $p_{\rm out}(v)$ for the exterior $B$ marginal. For the individual signed contribution $D_{b,S,j}$,
$$
 \|D_{b,S,j}\|_1\le 2 U_1(u) U_2(u) p_{\rm out}(v)^2.
$$
Indeed sum out each unused internal coordinate by the triangle inequality. The measured exterior $C$ in copy one sums out by positivity and copy two has the same exterior $B$ law. This incurs no factor depending on the size of $C$. Now the trivial bound for the **full** defect gives
$$
 \frac{\|D_b\|_1}{2p_b}
 \le \sqrt{\|D_b\|_1/2}
 \le \sum_{S,j}\sqrt{U_1(u)U_2(u)}\,p_{\rm out}(v)
$$
on positive-probability records. The split of $b$ on the right is understood separately for each $S$. Include all records in that upper bound. The sum in $v$ is one, and Cauchy–Schwarz in $u$ costs at most $\eta^{(h_1+h_2)/2}$. Hence
$$
 d\le\sum_{S:\, A\leftrightarrow C} t^{|S|}. \tag{2}
$$
No pointwise conclusion for a prescribed rare $b$ is needed.

## Counting and entropy

Each connected set containing a fixed root can be encoded injectively by a canonical rooted spanning tree in ordered edge slots, omitting the parent slot. There are at most $\Delta$ slots at the root and $\Delta-1$ at other vertices. At weight $t_*$ per vertex, all non-root subtrees have total weight at most $1/(\Delta-2)$ by the height recursion $x\mapsto t_*(1+x)^{\Delta-1}$ starting at zero. This gives the root bound $K$. Therefore (2) is at most $Kr^{\ell+1}$.

In the joint law of $B,C$, $d$ is the average total variation between the conditional laws of $A$ given $(B,C)$ and given $B$. At each pair of binary laws the entropy difference is bounded in absolute value by the binary entropy of their variation distance, by a maximal coupling and the mismatch indicator. Binary entropy satisfies $h(x)\le 2\sqrt x$ since $-(1-x)\log(1-x)\le x$ and $-x\log x\le(2/e)\sqrt x$. Averaging gives $I(A:C\mid B)\le2\sqrt d$. Apply the chain rule to the smaller end region, moving earlier bits of it into the conditioning set. This proves (1).

## Zero-temperature example

Let $q=1-\gamma$ be the survival probability of amplitude damping, $\tau=|0\rangle\langle0|$. The residual has an off-diagonal term $\sqrt q\,(X-ZXZ)/2$ and a diagonal term $q\,\langle1|X|1\rangle (|1\rangle\langle1|-|0\rangle\langle0|)$, with $Z$ the Pauli matrix. Thus $\eta\le\sqrt q+2q$. Taking $q>0$ sufficiently small always works. For instance with two-site gates the noise graph has degree at most six and $q=10^{-6}$ works. By contrast, for the reset at $N(I/2)$ used in #7365 the outcome-one probability is $q/2$ and the effect residual has operator norm $q/2$. Their ratio is exactly one for every $q>0$. This establishes an additional worst-case regime but gives no sharp critical strength.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 and the standard library in this directory. See the [program](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). Only the specified steps are tested.
