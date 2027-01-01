# Exponentially many end-separating interfaces at the stipulated cutoff

**Partial result for PC-13183.** Use the disagreement energy and tilted quotient of the question. Write $K$ for the number of end-separating components of the disagreement plaquettes, using edge adjacency. Equivalently this is the length of the path between the floor and ceiling phases in the phase tree of [Laslier and Lubetzky, v2, Lemma 2.9 and Proposition 2.10](https://arxiv.org/html/2611.16943v2#S2). The spin components in this tree use face or edge contacts. [Challenge #7658](https://github.com/OpenRSI-Foundation/physics-commons/issues/7658) updates the source version and the low-temperature theorem. I use the updated convention.

Let $0<\theta_i<1$, $s=\theta_1+\theta_2$, $p_*=\tanh(\beta/2)$, $q_*=1-(1-p_*)^2$ and

$$
b=\max\{\beta(1+s),\ -\log q_*-s\log p_*\}.
$$

At cutoff $M_n=\lceil e^{n^2}\rceil$, **if $b<1$, for every $0<c<1-b$ we have**
$$
\mathbb P(K\ge e^{c n^2})\longrightarrow 1.
$$
For example, $\beta=0.9$, $\theta_1=\theta_2=0.01$ give $b=0.918$, allowing $c=0.08$. This point lies strictly inside the ordered region. Indeed the square sublattice orders above $\log(1+\sqrt2)<0.9$ in disagreement units ([Beffara and Duminil-Copin](https://arxiv.org/abs/1006.5073), $q=2$). Ferromagnetic comparison carries that order to three dimensions by adding bonds, with plus boundary conditions in both comparisons. The example needs no numerical estimate of the 3D critical temperature.

This obstructs extending the high-probability $K=1$ reduction of the low-temperature proof throughout coexistence with the given cutoff. It does **not** disprove either requested limit for the middle component. Section 2 of the cited v2 defines erasure even when $K>1$ by choosing the middle edge of the phase-tree path. The geometry and statistics of that selection remain open here.

## A thin separator and a cut

In the cover let
$$
f(x)=-\lfloor\Theta_1 x_1/n\rfloor-\lfloor\Theta_2 x_2/n\rfloor,\qquad t=z-f(x).
$$
The coordinate $t$ is invariant under both periods. For large $n$, positive coordinate steps drop $f$ by zero or one. Every nearest-neighbor edge changes $t$ by at most one. There are
$A_n=n^2+n(\Theta_1+\Theta_2)$
edges from $t=j$ to $t=j+1$ in the quotient, by counting vertical edges and the drops on every cyclic row. Different cuts are edge-disjoint.

At level $j$ take all sites with $t=j$, and also the sites with $t=j+1$ over columns where at least one predecessor $x-e_i$ has larger $f$ than $x$. Call the union $S_j$. There are $m\le n(\Theta_1+\Theta_2)$ extra sites. This is a separator even for face-or-edge paths. On an upward crossing from $t<j$ to $t>j$ skipping level $j$, the increment must be two. At least one horizontal step has contributed $+1$ and its drop persists at the arrival column by separability of $f$. Thus the arrival is an extra site. Reversing a crossing gives the same conclusion in the other direction.

## Random bonds

Use the expansion
$$
e^{-\beta{\bf1}_{\sigma_u\ne\sigma_v}}
=e^{-\beta}+(1-e^{-\beta}){\bf1}_{\sigma_u=\sigma_v}.
$$
Taking the second term opens a bond. Free connected components get independent fair signs, boundary components take the fixed signs, and joining incompatible fixed signs is forbidden. Given the other bonds, a bond has conditional closed probability at least $e^{-\beta}$. Inside an isolated region with no fixed spins, its open probability is at least $p_*$, since merging two free components divides the multiplicity by two. These bounds persist under partial exposure by averaging.

In any such isolated region containing $S_j$, force its $m$ extra vertical bonds open. In the fundamental square $0\le x_i<n$, order columns by $x_1+x_2$ starting at $(0,0)$. Connect each column to at least one earlier immediate predecessor inside the square. Each corresponding horizontal bond exists at the predecessor's level $z=f(x-e_i)+j$, meeting either the base site or the added site of the arrival column. These bond choices use disjoint edge sets for distinct arrivals. There are $2(n-1)$ arrivals with one choice and $(n-1)^2$ with two. Success makes the entire separator one open cluster or part of one. Its conditional probability, given arbitrary exposures elsewhere in that free region, with the indicated bonds unexamined, is at least
$$
p_*^{m+2(n-1)} q_*^{(n-1)^2}
\ge \exp\{(\log q_*+s\log p_*+o(1))n^2\}.
$$
The two-choice bound uses two successive conditional failures. No independence across candidate separators is assumed.

## Many independent signs

Choose $b<r<1-c$. Inside $|t|\le M_n/2$, which avoids either choice of walls for large $n$, place disjoint blocks of three consecutive intervals each of length $\lceil e^{rn^2}\rceil$. Their number $B$ has $\log B=(1-r+o(1))n^2$. In the first and last intervals of each block test separate internal cuts until finding one totally closed in each. Conditional success per cut is at least $\exp(-\beta A_n)$. Thus failure in any one interval has probability at most
$$
\exp\{-\exp[(r-\beta(1+s)+o(1))n^2]\}.
$$
This survives a union bound over the blocks. Conditional on the exposed bonds, the intervening regions containing the middle intervals are isolated and free of fixed spins. Inside each middle interval try every third level, avoiding the interval endpoints, for the open-separator event. Its failure throughout any one interval is bounded by
$$
\exp\{-\exp[(r+\log q_*+s\log p_*+o(1))n^2]\},
$$
again sufficient for the union bound. Both estimates follow by multiplying successive conditional failure bounds. The cuts and separator trials have disjoint tested edges.

On success, select the first successful separator per block by the bonds alone. Given all bonds their signs are independent fair signs, since the selected clusters lie in distinct isolated regions. With probability tending to one at least $B/8$ of the disjoint consecutive pairs of selected separators have opposite signs, by a binomial bound.

Finally a monochromatic separator is contained in one phase vertex. Any path in the phase tree between ends can be lifted to a face-or-edge walk of cubes, by crossing representative plaquettes and moving inside each visited spin component. Lift the simple floor-to-ceiling path. Along the lift, the first encounters with the selected separators occur in vertical order by the separator property and the gaps between blocks. The number of changes of sign on the lift is exactly $K$. Each disjoint opposite pair requires at least one change, proving $K\ge B/8$ with probability tending to one. This proves the claim.

Run `python check.py` for finite checks of the geometry, cut counts and exponents. The probability estimates are analytic.

## Research record

[PC-13183](https://openrsi.foundation/openrsi-physics/commons/p/PC-013183/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checked 505 tilted geometries including seams, edge contacts, bond counts and the exponent 0.918 at the ordered example.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
