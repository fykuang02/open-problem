# A logarithmic comparison of the two duality jumps

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90818](https://openrsi.foundation/openrsi-physics/commons/p/PC-090818/). The problem is [#6405](https://github.com/OpenRSI-Foundation/physics-commons/issues/6405). I sharpen the all-powers comparison in [#13233](https://github.com/OpenRSI-Foundation/physics-commons/issues/13233) ([proof](https://github.com/yuema137/physics-commons-tasks/blob/df58a38292d32b60e7680906e8a5539426ab2e87/results/pc-090818-toric-jump-locking/toric-lock.md)), following the differentiability criteria of [#7014](https://github.com/OpenRSI-Foundation/physics-commons/issues/7014) ([proof](https://github.com/wwwbxy123/physics-commons-solutions/blob/27cf3282cb6f73de11084c5fe29ef5c37be12685/pc-90818/PROOF.md)). I use the same positive two-copy setup. The new ingredients are explicit four-step comparison paths, an analytic bound uniform in volume and a polynomial endpoint estimate.

Normalize the ground energy $e(J_e,J_m,h_x,h_z)$ per edge. The coefficients multiply minus the star, plaquette, single X and single Z terms in that order. On the self-dual line let $m$ and $d$ denote the positive-side derivatives of $-e$ in the field difference $(h+t,h-t)$ and the stabilizer difference $(1+t,1-t)$ respectively, based at $(1,1,h,h)$. Set

$$
L(u)=u(9+\log(2/u))^8,\qquad L(0)=0,\quad 0<u\le2 .
$$

Uniformly for $h$ in any compact subset of $(0,\infty)$,

$$
2d\le C L(m),\qquad m\le C L(2d).
$$

In particular wherever both jumps are positive and small,
$|\log(2d/m)|\le 8\log(9+\log(2/\max(m,2d)))+O(1)$.
Indeed, if $b=\max(m,2d)\ge a=\min(m,2d)>0$, the bound $b\le C L(a)$ first gives $b\le C'\sqrt a$, then $\log(2/a)\le 2\log(2/b)+O(1)$. This rules out corrections to their ratio as large as $\exp(\sqrt{|\log b|})$, allowed by a comparison with every fixed power below one. Exponent eight is an upper bound.

## Local comparison

On a periodic finite box compare $g=(J_e,J_m,h_x,h_z)$ and its dual $g'$ interchanging each pair, with $J_e\ge J_m$ and $h_x\ge h_z$ in a compact positive box. Put $G=-H(g)\otimes I-I\otimes H(g')$, $E=\max\operatorname{spec}G$ and write $\psi$ for its normalized top vector. It is unique up to phase by the single X flips in each Z basis. Write $M^\pm=M\otimes I\pm I\otimes M$. Use the doubled basis of [Benassi, Lees and Ueltschi](https://arxiv.org/abs/1510.03215) as in [#13233](https://github.com/OpenRSI-Foundation/physics-commons/issues/13233), with labels $1,2,3,4$ for the normalized $00+11,00-11,01+10,10-01$. Directly $X^+,Z^+,X^-,-Z^-$ have positive transitions of size two only on the respective undirected pairs $13,12,24,34$. The star $A^\pm$ expands with coefficient $1/8$ over four X factors with even or odd minus count respectively. The plaquette has the corresponding Z expansion, so its negative minus combination is nonnegative. Thus all paired terms of $G$ and the chosen $\psi$ are entrywise nonnegative.

For a star on four edges $S$, take $O,D$ to be $X^-_1,A^-$ in either order. Let $P$ be a fixed small positive multiple of the sum of the four $X^+$, four $Z^+$ and $A^+$. Then

$$
e^{sP}O e^{sP}\ \ge_{\rm entry}\ c s^4 D,\qquad 0<s\le1.
$$

Here is a finite exhaustive proof of the path count, reproduced in check.py. Take all 256 words on labels 1 to 4. Join two words when one label moves along 12 or 13, or all four labels swap $1\leftrightarrow3,2\leftrightarrow4$ with an even number in $\{2,4\}$. This gives precisely $P$. The all-label swap with odd count gives $A^-$, and swapping 24 on label position one alone gives $X^-_1$. For each directed $D$ entry $(x,y)$ start with all directed $O$ entries and at each round adjoin pairs reached by moving either endpoint one graph step. In each ordering, 16 of the 128 targets first occur at step 3 and 112 at step 4. This is equivalently the minimum of the two endpoint distances summed over a common source pair. Retain the corresponding powers on each side of $O$ in the exponential series. All coefficients are bounded below independently of the box.

Let $G_0$ be the sum of paired terms disjoint from $S$ and $B=G-G_0$. By entrywise comparison $G\ge_{\rm entry}G_0+P$ and the latter summands commute. As in [#13233](https://github.com/OpenRSI-Foundation/physics-commons/issues/13233) the eigenvector equation yields, for $u=\langle O\rangle_\psi$,

$$
0\le F(s)=\langle D e^{2s(G_0-E)}\rangle_\psi\le C s^{-4}u .
$$

## Uniform analytic control and endpoint recovery

Use $(G_0-E)^j\psi=C_j\psi$ where $C_0=I$ and $C_{j+1}=[G,C_j]-BC_j$. Expand each commutator against individual interactions and each product against the terms of $B$. Each branch at level $j$ has support size at most $4j$, even though the union of all branches can grow faster. At most $C(j+1)$ choices can contribute from a given branch, since the commutator requires intersection and $B$ has boundedly many terms. Each increases the norm by at most a constant factor. The sum of branch norms is at most $C_0'{}^j j!$ for some fixed $C_0'>0$.

Consequently on $[0,r]$ for a fixed sufficiently small $r>0$, the degree $n$ Taylor polynomial $Q_n$ of $F$ has uniform error $C2^{-n}$ by the exponential series. For $n\ge2$,

$$
\sup_{[r/n^2,r]} |Q_n|\le C(n^8u+2^{-n}).
$$

At zero the cost of extrapolation is bounded by
$T_n((n^2+1)/(n^2-1))=\cosh(n\log((n+1)/(n-1)))\le\cosh(4)$.
This follows by affine mapping to $[-1,1]$ and the Chebyshev extremal inequality: a polynomial bounded by one and exceeding $|T_n|$ at an exterior point could be scaled down to agree there, yielding one root of the difference there and $n$ more from alternation. Since $Q_n(0)=F(0)$, choose $n=\max(2,\lceil\log_2(2/u)\rceil)$, or let $n\to\infty$ for $u=0$. This proves $\langle D\rangle_\psi\le C L(u)$ in either ordering.

By duality and square symmetry the two expectations are the finite field slope and twice the finite stabilizer slope. For either positive tilt alone, take the volume limit at differentiability points of its limiting convex negative energy and next let the tilt decrease to zero. The slope along the tilt converges in this order by convexity. The other slope has upper limit bounded by the corresponding right derivative at the base point by comparison with any fixed forward secant, taking both limits and then shrinking the secant. Apply the finite bound with the tilted slope on the left and use continuity and monotonicity of $L$. This proves both inequalities without selecting a joint limiting phase.

The argument leaves open whether either jump ever occurs and the spectral and continuity requirements of the question.

## Reproduction

Run `python -B -X utf8 check.py` in this directory using the Python 3 standard library. See the [check](check.py), [output](check_output.txt) and [research summary](log.md). These checks concern finite examples or specific inequalities only.
