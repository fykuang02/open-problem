# Time to infection under pollution at the critical order

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90518](https://openrsi.foundation/openrsi-physics/commons/p/PC-090518/) · Research extension · Pending independent review

## Claim and inputs

Use the modified square-lattice rule of [#3868](https://github.com/OpenRSI-Foundation/physics-commons/issues/3868). Couple the polluted and clean processes with the same Bernoulli-$p$ initial infections, labelling other sites independently closed with probability $q/(1-p)$ for the polluted process. Let $\tau_q,\tau_0$ denote origin infection times, possibly infinite, and $L=\log(1/p)$. For sufficiently small absolute $c_0>0$ I obtain, uniformly for $q\le c_0p^2/L$,
$$
 \Pr\{1\le\tau_0\le\tau_q\le \tau_0\exp(C L\log L)\}\longrightarrow1. \tag{1}
$$
The earlier [Gravner–Holroyd–Lee–Sivakoff paper](https://arxiv.org/abs/2503.15746) and the A contribution [#4510](https://github.com/OpenRSI-Foundation/physics-commons/issues/4510) address eventual occupation. I take the local box estimates and propagation lemma of [#4510, §§4–6](https://github.com/bochencs/pc90518-polluted-modified-bootstrap-percolation-critical-order/blob/b02415a3503faff05f0386e523c78746efc106f0/PC90518.tex) as inputs, see also [#4602](https://github.com/OpenRSI-Foundation/physics-commons/issues/4602). The time bound requires both a cheaper initial seed than an occupied box and a path with controlled length. The clean comparison below uses a local rectangle like that in the accompanying PC-90605 note, with a smaller counting window.

In particular, using the clean third-coefficient result [#5612](https://github.com/OpenRSI-Foundation/physics-commons/issues/5612) for [#4501](https://github.com/OpenRSI-Foundation/physics-commons/issues/4501) in addition, for $a=\sqrt{2+\sqrt2}$ and $c_*$ the constant in Theorem 1 of that result,
$$
 \log(\max(1,\tau_q))=\pi^2/(6p)-(aL/2+c_*+o_{\Pr}(1))/\sqrt p .
$$
This follows since $\sqrt p L\log L\to0$. The transfer (1) needs no clean third-order assumption. Neither an optimal pollution constant nor an expectation bound is claimed. For $q>0$ the origin itself can be closed.

## Clean local event

Set $k=\lceil100L/p\rceil$, $S=[-2k,2k]^2$ and let $v$ be the probability that $S$ contains a rectangle of side sum in $[k,2k]$ filled using only its own initial infections, ignoring pollution. Put $R=v^{-1/2}$.

We record elementary estimates
$$
 e^{-C_1/p}\le v\le e^{-c_1/p},\qquad \Pr(\tau_0\le pR)=o(1).
$$
For the lower bound grow a square from a corner through side $k$, requiring a seed on each incoming row and column over the previous span $j$. The disjoint strips give probability at least $p\prod_{j\ge1}(1-e^{-pj})^2\ge p e^{-\pi^2/(3p)}$ by integral comparison.

For the upper bound use the rectangle process as in [Hartarsky–Maura–Teixeira, §2](https://arxiv.org/abs/2612.27602v1). Merge rectangles within sup-distance one, starting at infected singletons. Such a connected union fills its bounding box by adding neighbouring sites in order, using a corner update first for diagonal contact. Separated rectangles are stable. Side sums are subadditive under merging. Hence crossing level $h=\lceil1/(40p)\rceil$ produces a filled rectangle of side sum between $h$ and $2h$. At least $h/2$ disjoint parallel lines must be initially hit, each with probability at most $2hp<1/10$. The polynomial number of rectangles in $S$ gives the upper bound.

Infection by $t$ requires a filled rectangle containing zero in $[-t,t]^2$ by finite propagation. For side sum at least $k$, the same first-crossing argument at $k$ gives a witness in one of at most $(2t+1)^2$ translates of $S$ indexed by its lower left corner. For side sum between $h$ and $k$ use the $h$ estimate within distance $k$ of zero. For smaller rectangles sum over longer sides $b$ to get the bound $\sum_{b\le h}2b^3(pb)^b=O(p)$. Taking $t=\lfloor pR\rfloor$ proves the assertion.

## Starting a good box

In the notation of [#4510](https://github.com/OpenRSI-Foundation/physics-commons/issues/4510), take $W=\lceil10 L/p\rceil$, $H=W\lceil1000\log L\rceil$, $B_z=Hz+[-6H,6H]^2$. We use the following properties from that proof.

* Goodness depends only on $B_z$, is increasing in the order closed, open, infected, and its failure probability $\delta=o(1)$ uniformly. Each fixed index lies in an infinite nearest-neighbour good component with probability $1-o(1)$.
* An active index has an occupied horizontal and vertical segment with offsets at most $H/4$ from the centre and longitudinal coordinates in $[-3H,3H]$. From a good active index each neighbouring index becomes active. At index zero a clean central column then allows infection of zero.

The last property costs at most $|B_z|$ steps for each propagation or final sweep. Freeze the given segments as infected and run the process restricted to $B_z$ from those segments and the initial configuration inside. Its terminal state on every subrectangle is admissible in the sense of §2 of [#4510](https://github.com/OpenRSI-Foundation/physics-commons/issues/4510), so the proof of the crossing and propagation lemmas applies unchanged. Each nonterminal step adds at least one site. Segments used here are genuinely infected, so none is closed.

In local coordinates let $J$ be the part of $B_z$ satisfying $|x|\le 2k$ or $|y|\le 2k$. Demand the following local seed event.

1. A clean-model witness exists in $S$.
2. No site of $J$ is permanently closed.
3. Every horizontal and vertical segment of $\lfloor k/2\rfloor$ sites contained in $J$ has an initial infection.

These events are increasing. By product positive association and a union bound for condition 3, the seed probability is at least
$$
 v(1-q)^{|J|}(1-2|B_z|e^{-p\lfloor k/2\rfloor})\ge v\exp(-C_2 L\log L),
$$
since $|J|=O(kH)$. Inside $S$ first extend the shorter side of the filled witness using its side of length at least $k/2$, then fill $S$. Extend the full-width strips along the two arms of $J$ using condition 3. This activates $z$ in at most $|B_z|$ steps even with arbitrary pollution outside the cross.

## Connection within a controlled time

Take $r=\lceil R\exp((C_2+2)L\log L)\rceil$. In the index square $[-r,r]^2$ try seeds on the sublattice $13\mathbb Z^2$. The boxes are disjoint. Their count of successes concentrates around its diverging mean by independence. The expected number of successes outside infinite good components is $o(1)$ times that mean by positive association of the seed and infinite-connection events. Markov's inequality gives at least one successful seed on an infinite good component with high probability.

For clarity, a simultaneous path bound follows by partitioning the larger index square $[-2r,2r]^2$ into horizontal strips of widths between $b=\lceil p^{-2}\rceil$ and $2b$ and also vertical strips of such widths. Require a good nearest-neighbour crossing along the long direction of every strip. A missing crossing entails a transverse bad path allowing diagonals (the square-lattice crossing alternative, obtained by tracing the outer edge boundary of sites reached from the starting side). Erase loops. A specified set of $m$ indices is bad with probability at most $\delta^{m/169}$ by taking one residue class modulo 13 in each coordinate. A union bound for failure is
$$
 O(r^2)\sum_{m\ge b}8^m\delta^{m/169}=o(1)
$$
since $\log r=O(1/p)$. Choose simple crossings, each of length $O(rb)$. Each horizontal crossing intersects every vertical crossing by planarity.

Every infinite good path from $[-r,r]^2$ reaches these crossings within $O(b^2)$ steps if simple. Indeed the crossings in the two adjacent strips on either side of its starting strip, in each direction, bar escape from the surrounding three-by-three array of strips before intersection. There are $O(b^2)$ indices there. Thus any two such starting sites connect in $O(rb)$ steps using at most three crossings. Apply this to zero and the successful seed. The origin column in $B_0$ is clean except with probability at most $(12H+1)q=o(1)$. Propagation gives $\tau_q\le C_3rbH^2$ with high probability. Combining with $\tau_0>pR$ and monotonicity proves (1).

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [dated record](log.md). The finite tests do not establish the asymptotic claims. OpenAI Codex assisted with literature comparison, the mathematical argument, programming, checks and drafting. No independent human review of this note is claimed.
