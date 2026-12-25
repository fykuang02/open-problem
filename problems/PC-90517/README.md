# PC-90517. A polynomial band of exact gap exclusion for periodic colored Motzkin spins

**Partial theorem.** Put $m=\#u-\#d$, $d=N-|m|$, $g_N=1-\cos(2\pi/[N(N-1)])$ as in the [problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090517/). Fix $s\ge2$. Uniformly for $1\le d\le D(N)=o(\sqrt N)$ the smallest positive energy in that deficit is
$$
 (1+o(1))\,d g_N .
$$
Throughout this whole band the minimum is **exactly** $g_N$ for all sufficiently large $N$. This leaves larger deficits, in particular $m=0$, unsettled.

[Qian and Yu, #4515](https://github.com/QingyunQian/OpenProblemHunter/tree/fd1b7be6d3a0a2b1d5e9dcc1071e546dce35a42c/problems/PC-090517-motzkin-deficit) give the winding and constant-edge projection argument. [Their #5195](https://github.com/QingyunQian/OpenProblemHunter/tree/a3c0c27dfad841700ddf124be3995add50d8ac75/problems/PC-090517-extension) improves the control of the flattening fibers to a logarithmic band. Here an incidence estimate by sliding **one flat** bypasses the fiber size. Averaging the winding loops over all possible starts then gives the required phase precision. See also [Srinivasan, Kundu and Balram](https://arxiv.org/abs/2612.18751) for the necklace description.

## 1. A low-energy vector has almost no down steps

Reflect and exchange ups with downs to take $m=N-d>0$. Write $F$ for a complex amplitude vector with counting norms and $\mathcal E$ for the quadratic form in the question, half a squared difference per undirected move plus diagonal mismatch penalties. Let $B$ denote the set of letters consisting of the flat $f$ and all downs. There are at most $d$ letters of $B$ since $\# f+2\#d=d$. Set
$$
 A=\sum_w |F(w)|^2\#\{i:w_i=f,\ w_{i+1}\in B\}.
$$
For each marked incidence slide that particular flat clockwise by $k$ swaps for each $1\le k<N$, averaging uniformly over these $N-1$ lengths. A swap with another flat transfers the mark and costs zero. Write $w_j$ for the word after $j$ swaps and $i$ for the initial marked position. Use
$$
 |F(w)|^2\le2|F(w_k)|^2+2N\sum_{j=0}^{k-1}|F(w_{j+1})-F(w_j)|^2. \tag{1}
$$
The old following letter now lies at $i$ and the final marked flat at $i+k$. This gives
$$
 A\le \frac{2d^2}{N-1}\|F\|^2+4Nd\,\mathcal E . \tag{2}
$$
Indeed the ordered final marked position and old following letter's position determine $i,k$, hence the original word by reversing the swaps. There are at most $d^2$ ordered choices at a given final word. For a nontrivial moving edge at step $j$, its directed tail determines the marked flat position. For $j\ge1$ at most $d$ choices of $i$ are possible since $w_j(i)\in B$, and the distance to the mark determines $j$. For $j=0$ there is at most one further choice. In fact the marked position itself was included among the at most $d$ letters of $B$ and is unavailable to $j>0$. For each such possibility the fraction of $k$ values using that step is at most one. Each nontrivial edge has a unique orientation moving the flat clockwise. This proves (2).

Any word containing a down has a cyclic up followed in the nonflat sequence by a down. If there is an intervening flat it contributes to $A$. An adjacent mismatched peak pays a diagonal penalty. For an adjacent matched peak change it into $ff$ and use $|F(w)|^2\le2|F(w')|^2+2|F(w')-F(w)|^2$. A marked $ff$ has at most $s$ preimages and is counted in $A$. Summing gives
$$
 \sum_{w:\#d>0}|F(w)|^2\le(1+2s)A+5\mathcal E . \tag{3}
$$
No mixing estimate within a balanced excursion is needed. In particular for a unit vector of energy $\le 2d g_N$ the left side is $o(1)$ uniformly in the claimed band.

## 2. Reduction and orthogonality

Ignore flats and repeatedly delete adjacent up-down pairs cyclically. Possible deletions are disjoint and commute, so the matched sites and the $N-d$ surviving ups are intrinsic. A word is legal if the colors agree on every deleted pair. Moves preserve legality and the surviving cyclic necklace. An illegal vector supported on that invariant subspace cannot have low energy by (3). A legal word connects by inside-out flattening to a principal word containing only ups and flats. Principal words in a fixed necklace form the $p$-sheet cyclic cover of exclusion on $d$ flat positions, where $p$ is the minimal period of the necklace. A flat winding across the cut advances the sheet, up to choice of orientation. Section 3 supplies a loop changing the sheet by one. Thus there is one zero vector up to scale in the component, constant throughout.

Restrict a low-energy unit vector orthogonal to this constant to principal words. Its norm is $1-o(1)$ by (3) and its energy on principal edges cannot increase. Its projection on the principal constant has norm $o(1)$ too. Indeed applying (3) to the **full normalized constant** shows directly that its nonprincipal part has norm $o(1)$. Taking the inner product of the two full vectors proves the assertion without a count of any fibers.

## 3. Averaged winding and the sharp constant

Fourier transform the sheet and distribute each twist $\theta=2\pi l/p$ (representative in $[-\pi,\pi]$) uniformly by a phase linear in the sum of occupied positions. A clockwise hop changes that sum by 1 or $1-N$. The energy in the character on the $d$-subsets is
$$
 E_\theta(v)=\tfrac12\sum_{S\to T}|v(T)-e^{i\theta/N}v(S)|^2,
$$
where clockwise flat hops are counted. The ordinary Poincaré constant is $O(N^2)$, e.g. by projecting the interchange process in [Caputo, Liggett and Richthammer](https://arxiv.org/abs/0906.1238) onto the occupied subset and using the ring random walk. This already handles the trivial character off constants.

For a nonzero character take $\|v\|=1$ and suppose $E_\theta\le2d g_N$. Otherwise no estimate is needed. Since $E_0(|v|)\le E_\theta$, the modulus is within $O(N\sqrt{E_\theta})=o(1)$ in counting norm of a constant. Let $r(S)$ count occupied positions with empty successor. Its uniform mean is $d(N-d)/(N-1)$ and it is bounded by $d$. Thus
$$
 \sum_S r(S)|v(S)|^2=(1+o(1))d .
$$

Use **all** $r(S)$ possible starting particles $a$. Park $a$ at $a+1$, move its predecessor clockwise to $a$, then the previous particle into the vacancy, and so on until every other particle has moved. Move the parked particle to the starting site of the original successor. For $d=1$ simply traverse the ring. Each loop returns to the subset using every bond once.

Each directed edge occurs in at most $C d N^2$ loops even counting the starting marks. At the parking step the edge determines the start. During the middle stage its tail and the edge identify the moving particle. Guess the parked position among at most $d$ possibilities, which also fixes $a$. Remove these two from the tail. The remaining occupied positions are all original occupied sites. Inserting two sites in at most $N^2$ ways recovers a candidate starting subset. In the last stage only the moving particle need be removed, one original location inserted and the starting mark guessed among $d$ choices. There are no repeated uses of a bond in a loop. This proves the congestion bound.

Telescoping around all these loops gives
$$
 |1-e^{i\theta}|^2(1+o(1))d\le C d N^3 E_\theta,\qquad
 |\theta|^2=O(d/N).
$$
Consequently $\|v-\bar v\|^2\le C(N^2 E_\theta+d\theta^2)=o(1)$ by the ordinary Poincaré inequality and the squared triangle inequality. Here $d^2/N=o(1)$ is sufficient. The clockwise indegree also equals $r(S)$. Projecting the edge differences onto the constant vector now yields
$$
 E_\theta(v)\ge(1-\cos(\theta/N))
 \frac{|\sum_S r(S)v(S)|^2}{\sum_S r(S)}
 \ge(1-o(1))d g_N,
$$
using $|\theta|\ge2\pi/(N-1)$, the mean degree and the ordinary variance bound. Summing after removing the vanishing constant component proves the desired lower bound.

For the upper bound use a necklace with period $N-d$ (one distinguished color suffices). Use its first character with constant amplitude after the uniform gauge, extending to all words by the configuration obtained by flattening at fixed survivor positions. Fibers on different sheets at a fixed subset have equal size by recoloring the survivors, so the vector has zero mean. Only swaps involving a survivor change the flattened word. There are at most $2d$ such incident edges and each changes the phase by $\pm 2\pi/[N(N-d)]$. This gives the upper quotient $d(1-\cos(2\pi/[N(N-d)]))$. When $d=1$ the principal cover is a cycle of length $Np$ with no other words, so the optimal gap is exactly $g_N$. The uniform lower bound excludes all $d\ge2$ in the band for large $N$.

## Checks

Run `python -IB check.py`. Exhaustive small instances check marked-slide multiplicities, the all-start loop count and the absence of an uncharged down word. These finite checks play no role in the asymptotic inference.
