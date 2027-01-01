# Nearly surface-order pressure control in the exactly neutral bare electrolyte

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [Physics Commons PC-90805](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90805).

In the **original boxes** of [#5827](https://github.com/OpenRSI-Foundation/physics-commons/issues/5827), for fixed $\beta>0$ and locally uniformly in $\mu$, I obtain

$$
 -\frac{C}{L}\le p-p_L\le C\frac{\log(2+L)}L \qquad (L\ge 8). \tag{1}
$$

In particular a jump $J>0$ implies, for every sufficiently large $L$, a variance of the total number **in the exactly neutral free-space model** at least $c L^4/\log L$ somewhere within $C'\log L/L$ of coexistence. No jump or density cap is proved.

The input from [#12850](https://github.com/OpenRSI-Foundation/physics-commons/issues/12850) is substantial. I use its [grounded pressure theorem and field cutting argument, §§1–2](https://github.com/yuema137/physics-commons-tasks/blob/bda4a1914cddc4206d5c348781b0c6ad55cf6dbd/results/pc-090805-grounded-pressure/PC-90805.txt). That result expressly leaves the error of the neutral bare cube open. Its reflected tiles cancel image charges after another infinite-volume limit. Here a variable-width layer *inside one cube* replaces the grounded wall by physical compensating ions with hard cores. The logarithm comes from a decomposition by distance to the wall. The general idea of screening by extending electric fields is classical, see [Serfaty, Chapter 6](https://www.ljll.fr/~serfaty/CoursZurich-nov2014.pdf#page=93). No assumption of Debye screening as in the low-density theory reviewed by [Brydges and Martin](https://arxiv.org/abs/cond-mat/9904122) is made.

## Conventions and the easy inequality

Write $D=[0,L]^3$, $d(x)$ for distance to its boundary and $A=L^2\log(2+L)$. Smear each ion on a uniform ball of radius $1/4$. The signed mass density $\rho$ is bounded by a fixed constant. Absorb the free self-energy $s$ per ion into the activity $a=\exp(\beta(\mu+s))$ of each sign, using the unnormalized two-species factorial measure $m$ at that activity. Then the remaining energy is the positive field energy, the minimum of $\int |E|^2/(8\pi)$ subject to $\operatorname{div}E=4\pi\rho$. For the bare model use all space, for the grounded model just $D$ with unrestricted flux. These assertions follow by Newton's theorem and orthogonality to potential gradients as in #12850. Use the grounded law $P$ with wall clearance $1/2$, unrestricted sign counts and image self-energy, so

$$
 \log Z_D=\beta p L^3+O(L^2)
$$

by #12850. Its minimizing field $E$ is a gradient and is continuous in the interior. Write $U(B)=\int_B |E|^2/(8\pi)$.

Replication with gaps gives $p_L\le (1+1/L)^3 p$. Indeed take independent neutral bare samples in disjoint side-$L$ cubes on pitch $L+1$. Mean charge is zero by sign symmetry, so the cross energy has expectation zero. Apply the Gibbs variational principle and let the array grow. This accounts for the finite-wall correction in (1).

## Field control in strips

For $b\ge1$ put $F(b)=\mathbb E_P U(\{d\le b\})$. Then

$$
 F(b)\le C b L^2. \tag{2}
$$

First $F(L)\le CL^3$ by the exponential moment of half the field energy, bounded using $Z_D\ge1$ and the ideal gas. Cut to the concentric cube of wall depth $u\in[b,2b]$ when $b\le L/8$. Retain centers inside it at least $1/2$ from the new faces. The grounded energy of these centers is at most the energy restricted to that cube plus $C L^2+C U(\{u\le d\le u+1\})$. Indeed the removed pieces of smeared charges in the cube are bounded and confined to a unit strip. Assign each piece to a nearest face and integrate it from depth 1 toward that face to correct the divergence, at bounded field cost per unit volume as in #12850 §2.

Using the Gibbs variational inequality, the retained system contributes at most the log grounded partition function in the smaller cube, while discarded centers cost at most $C b L^2$ by dropping all their constraints and using the ideal gas. Thus

$$
 \log Z_D\le\log Z_{D_u}+Cb L^2-\beta F(b)
                +C\mathbb E_P U(\{u\le d\le u+1\}).
$$

Average in $u$ and use the grounded theorem on both cubes. This yields $F(b)\le CbL^2+(C/b)F(3b)$. Downward iteration from $b\ge L/8$ proves (2) above a fixed sufficiently large constant, and monotonicity covers smaller widths.

## Localizing regions of large energy

Choose nested dyadic grid cubes of sizes $r=8,16,32,\ldots$ with a common random shift uniform modulo a size larger than $L$. Keep maximal cubes $Q$ contained in $D$ at distance at least $r$ from its boundary. They have disjoint interiors, $r\le d(x)\le C_0r$ throughout $Q$ (use failure of the parent condition), and their complement lies in a fixed-width outer strip. In particular

$$
 \sum_Q r^2\le C A .
$$

Write $S_Q$ for the inner unit face strips. At scale $r$ the chance of hitting a grid strip is at most $C/r$. By (2) the expected sum of $U(S_Q)$ over all tiles, also averaging the shift, is at most $C A$. Fix a shift giving this bound in $P$-expectation.

Call $Q$ exceptional if $U(Q)>B|Q|$ for a sufficiently large fixed $B$. I claim

$$
 \mathbb E_P\sum_{Q\ {\rm exceptional}} |Q|\le C A. \tag{3}
$$

Here is the entropy comparison. Condition on the vector of exceptional flags, costing at most $(\#Q)\log 2$ in entropy. For an ordinary tile use the same field cut, keeping centers with half-unit clearance. Its energy is bounded below by the grounded energy of its kept centers minus $C(r^2+U(S_Q))$. For an exceptional tile keep the lower bound $B|Q|$ and drop every constraint on its particles in the entropy bound. The factorial reference measure factorizes over the fixed regions. Thus on each class the variational upper estimate for its conditional entropy term $-\operatorname{Ent}(P_{\rm class}|m)$ minus mean energy times $\beta$ consists of

* $\beta p|Q|+Cr^2$ per ordinary tile by #12850, including the discarded strips,
* $(2a-\beta B)|Q|$ per exceptional tile,
* $O(L^2)$ for the unpartitioned region and $C\sum_Q\mathbb E_{\rm class} U(S_Q)$ for cuts.

Average and add the flag entropy. Comparing to $\log Z_D$ proves (3) on taking $\beta B>2a+1$ since $p\ge0$.

By Markov's inequality there is a flag class with exceptional volume at most $CA$ and probability at least $\exp(-CA)$. Fix it. The remaining geometric choices below depend on the flags, with one common scalar chosen by averaging. No precision-dependent description of the original positions is needed.

## A surface avoiding exceptional tiles

For $x\in D$ define a Lipschitz function

$$
 h(x)=\max\left(R_0,\ \max_{Q\ {\rm exceptional}}
   \{M r_Q-\lambda\,\operatorname{dist}(x,Q)\}\right),
 \qquad \lambda=1/100,\quad M=100(C_0+1).
$$

Here $R_0$ is a large constant to be fixed. On each face $f$, let $y_f(x)$ be perpendicular projection and $s_f(x)$ inward depth. Then

$$
 \sum_f\int_f h(y)\,dy\le C A,\qquad \max_D h=o(L).
$$

Indeed each exceptional tile adds at most $C_M r_Q^3$ to the face integrals and its side is $O(A^{1/3})$. For $\theta\in[1,2]$ set

$$
 K=\{x\in D:s_f(x)>\theta h(y_f(x))\text{ for all }f\}.
$$

The lost volume is at most $CA$. The boundary consists of pieces of the six Lipschitz graphs. Parallel opposite graphs are disjoint, and intersections of adjacent graphs have surface measure zero by the small slope (solve the two depths by contraction for each remaining coordinate).

In the zone $h(x)/2\le d(x)\le 3h(x)$, and even in the enlarged zone $h/4\le d\le 5h$, all points belong up to null boundaries to ordinary tiles. Indeed $R_0$ excludes the outer strip and on any exceptional tile $d\le C_0 r_Q$, $h\ge M r_Q$. The first zone has total energy at most $CA$. To see this, every tile meeting it has $r_Q$ comparable to $h$ at the meeting point by the distance bounds, and throughout that tile $d\le C h$ by Lipschitz continuity (one may use $r_Q\le3h$ there). The union has volume at most $CA$ by projection to a nearest face, since at the meeting point $d\le3h$ and on its tile $d\le (3+3\sqrt3)h$ in terms of that same value. Each tile is ordinary.

At an active boundary point $x$ we have $d(x)$ comparable to $h(x)$ with ratio between $0.97$ and $2.05$, using the inequalities for the nearest face and equality for an active one. Averaging the traces over $\theta$ by vertical integration on each face now gives

$$
 \int_1^2\sum_f\int_{\mathrm{active}\ f}
        h(y)|E(y,\theta h(y))|^2\,dy\,d\theta\le C A.
$$

Fix $\theta$ with conditional expected trace integral at most $CA$, and restrict to a subset of at least half that class probability with this bound up to a factor two.

A second bound, needed for hard-core capacity, holds on the graphs' active portions:

$$
 |E(x)|\le \epsilon h(y_f(x)) \tag{4}
$$

for any prescribed small $\epsilon>0$ once $R_0$ is sufficiently large. In a ball of radius $\alpha h(x)$ about $x$ the field has squared integral at most $CBh(x)^3$ for $\alpha<1/10$, by covering with intersecting ordinary tiles of size at most $3h(x)$. The Coulomb field from bounded sources in that ball is at most $C\alpha h(x)$ there by integration of the inverse square. The remaining field is harmonic, hence its central value is bounded by its mean absolute value. This gives $|E(x)|\le C\alpha h(x)+C\sqrt B\,\alpha^{-3/2}$. First choose $\alpha$ small, then $R_0$ large. All constants are fixed before taking large $L$.

## Replacing the wall by allowed ions

Retain only centers inside $K$ more than 3 from its complement. Denote their smeared density by $\rho_0$. I construct further ions in $D\setminus K$ so the final array is neutral and has **free** field energy at most $U(D)+CA$.

Start with the field $\mathbf1_K E$ extended by zero. Its divergence divided by $4\pi$ equals $\rho_0$ plus two errors:

1. The cut surface term on each active graph is a signed mass $j(y)\,dy$ with $|j(y)|\le C |E(y,\theta h(y))|$ by the graph slope bound.
2. The discarded ball parts in $K$ give a bounded density within 4 of the complement. Assign these to a face whose inequality is within 6 of equality, possible by the Lipschitz bound. In each such face column the assigned mass has total variation at most a constant.

For each face transport both errors straight toward the outer wall into depths $[\theta h(y)/3,2\theta h(y)/3]$, spreading their combined column mass uniformly over that interval. In detail add the normal field given by $4\pi$ times the cumulative integral from depth zero of **new minus old** signed column distributions. This cancels the old errors, has no end flux and needs no tangential derivatives. Its squared integral is at most $C\int_f h(y)(1+|j(y)|^2)\,dy$. Inside $K$ the correction occurs only near the boundary in the first energy-controlled zone, so the cross term with the old field costs $O(A)$ too. Summing six faces leaves divergence $4\pi(\rho_0+\tau)$, with

$$
 \|\tau\|_\infty\le C(\epsilon+1/R_0),\qquad
 \int\tau=-\int\rho_0\in\mathbb Z .
$$

The integral follows from compact support and zero end flux. Every contributing column segment violates its face inequality by at least $R_0/3$.

Tile all of $D$ by a regular grid of equal cubes of side between 4 and 8. Every grid cube carrying $\tau$ lies fully outside $K$, with large margin. Connect these cubes by including the straight columns of cubes to the corresponding outer faces and the outermost layer. All are outside $K$ by the margin and monotonicity of the violated inequality along that column. Their total number is $O(A)$ by disjointness and the lost volume. Choose $\epsilon$ small and $R_0$ large so the mass of $\tau$ in each has magnitude below $1/2$.

Order this connected set by depth-first preorder of a spanning tree. Round cumulative masses to nearest integers and use differences as new cube charges. They lie in $\{-1,0,1\}$, have the correct integer total, and every subtree has discrepancy at most one by contiguity. A nonzero charge is realized by a single ion anywhere within radius $1/4$ of the cube center. Hard cores hold for every such placement.

For completeness the field cost of this rounding is $O(A)$. Send the discrepancy of each subtree times $4\pi$ through its parent face with the sign giving the outward integral of new minus old sources. The required normal components are bounded and constant on each face, matching across shared faces. Inside each cube interpolate opposite normal data linearly per coordinate. The remaining divergence requirement is bounded with zero integral. For a residual $b$ write $b=(b-\bar b_1)+(\bar b_1-\bar b_{12})+\bar b_{12}$ using successive coordinate means. Integrate the three terms in their respective coordinate directions from the lower face. The resulting field has zero normal component and bounded size. This correction is entirely outside $K$ and has squared norm $O(A)$, so its cross term costs $O(A)$ by the preceding exterior norm bound. The free minimum principle now gives the energy claim.

## Weight and consequence for coexistence

Condition $P$ on the selected subset at cost at most $CA$ in log probability. With the fixed retention region the marginal retained law loses at most $CA$ from the negative relative entropy term, since the discarded region has volume $O(A)$ including the bounded collar, and its unrestricted factorial reference mass is at most $\exp(CA)$. Generate the compensating ions independently uniformly in the indicated small balls conditional on the original sample. Given the retained sample this is a mixture of laws each of density at most $\exp(CA)$ relative to the exterior factorial reference: each occupied ball costs the inverse of its volume times $a^{-1}$, and assignments to disjoint balls cancel factorials. The retained and new points occupy disjoint deterministic regions. By the entropy chain rule and the field bound, the resulting neutral variational trial therefore gives

$$
 \log\Xi_L\ge\log Z_D-CA\ge\beta p L^3-CA.
$$

All constructions can use fixed tie orders and measurable grids. Constants can be chosen uniformly on compact chemical-potential intervals. Together with replication this proves the absolute error bound.

Finally take secants of the convex bare pressure with step $h=b\log(2+L)/L$. The slope difference between $\mu+h$ and $\mu-h$ is at least $J-4C/b$. For sufficiently large fixed $b$ this exceeds $J/2$ if $J>0$. Integrating $p_L''=\beta\operatorname{Var}(2M)/L^3$ gives the asserted fluctuation lower bound. This is weaker in rate than #12850 for its grounded ensemble. It applies to the finite ensemble in the question without changing the Hamiltonian or allowing charge imbalance.

## Reproduction

Run `python -B -X utf8 check.py` with the Python standard library. See [recorded output](check_output.txt) and the [research summary](log.md). The script checks finite calculations. The analytic argument requires expert review.
