# A slab-copying obstruction to flat ground-state walls for every continuous EA bond law

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-5206](https://openrsi.foundation/openrsi-physics/commons/p/PC-005206/).

## Statement

Fix $d\ge2$. Write $u_x=\sigma_x\tau_x$ for two infinite-volume ground states at the same bonds. A plate in $[-R,R]^d$ has two coordinate faces separated by $h$ lattice steps and transverse integer side lengths at least $R/4$. Compare $u$ at the two ends of each normal column. Call a column matched if these two values agree.

For **every** iid symmetric continuous law, there are $c,C,c'>0$ depending on dimension and law such that almost surely for all sufficiently large integer $R$, every such plate with

$$
 1\le h\le c(\log R)^{1/d}
$$

has at least $c'R^{d-1}\exp[-C(h+1)^d]$ matched columns for every pair of ground states simultaneously. In particular no plate has opposite relative spins at both ends of every column. No measurability or independence restriction on the choice of the states enters the bound.

## Deterministic box test

Choose $0<b<a$ with positive probability of $|J|\le b$ and $a$ a positive support point of the signed law approached from the right. For example take two separated intervals of positive mass for the magnitude, then take the left edge of the upper part of the positive support inside the second interval, discarding an isolated endpoint of zero mass if needed. Such choices exist by symmetry and absence of atoms. Write $\Delta=a-b$. Set $0<\epsilon\le a\Delta/(32b)$.

Consider a box of $h+1$ layers with transverse side $w=\lceil K(h+1)\rceil$, cross section $A=w^{d-1}$ and $B=2(d-1)(h+1)w^{d-2}$ outgoing side bonds. Choose $K$ so $B\le A$ and $b B\le \Delta A/8$. Require every internal bond to lie in $[a,a+\epsilon]$ and every bond leaving the box to have magnitude at most $b$. This is a positive-probability cylinder event, including when the law has a gap around zero.

Count energy in units of unsatisfied weight (the actual energy difference is twice the difference in these units). Let $V$ and $H$ count broken vertical and transverse internal bonds in a ground configuration. Replacing the entire box by one sign costs at most $b(2A+B)$ on the exterior and removes every internal violation, so

$$
 a(V+H)\le b(2A+B).
$$

Choose a layer with the fewest broken transverse edges and copy its whole spin pattern onto every layer. This retains at most $H$ broken transverse bonds and incurs a possible transverse increase of at most $\epsilon H$. It saves at least $aV$ vertically. On each column, each changed end requires a broken vertical bond between that end and the copied layer. Those two segments are disjoint in edges. Consequently at most $V$ end bonds change their cost, while the side cost increase is at most $b B$. Ground-state minimality gives

$$
 \Delta V\le \epsilon H+b B
 \le (3\epsilon b/a+\Delta/8)A \le 7\Delta A/32 .
$$

In particular for any two ground states, at most $7A/16$ columns can have an end mismatch of the relative spin, since such a mismatch requires a broken vertical bond in at least one state. Over half the columns match. The copied layer can be different in the two comparisons. This use of an adaptive slice avoids requiring a single bond to dominate a growing total of side costs.

## Simultaneous exclusion

For a given plate pack transverse squares of side $w$ with two unused columns between squares along each transverse axis. The corresponding box events involve disjoint bond sets. There are at least $c_1 R^{d-1}/A$ trials for large $R$ in the stated range. Each has probability at least $\exp[-C_1(h+1)^d]$ since the number of constrained bonds is bounded by a dimension constant times $(h+1)A$. Choose $c$ small enough that uniformly in the range the expected number of successes exceeds $R^{(d-1)/2}$ eventually. A binomial lower-tail bound gives failure probability at most $\exp[-R^{(d-1)/2}/8]$ for achieving half the expected count. There are at most polynomially many integer plates. Sum over them and over $R$ and use Borel–Cantelli. Multiplying the successful count by $A/2$ gives the claim.

Fixed-boundary ground-state limits obey every finite-flip inequality used here. In fact it suffices that a putative wall have too few matched columns in a single plate. The statement needs neither a graph parametrization of a wall nor uniqueness of its crossings.

## Relation to earlier work

Qingyun Qian's [#5717](https://github.com/OpenRSI-Foundation/physics-commons/issues/5717) forces individual thin paths with very small side bonds, yielding the stronger log R / log log R scale for Gaussian disorder. I replace the path by a wide ferromagnetic box and compare a configuration with a repeated slice. This removes the small-ball hypothesis entirely at a cost in thickness.

[Newman and Stein on ground-state interfaces](https://arxiv.org/abs/cond-mat/0103616) give the context for the distinction between typical interfaces and disorder-selected ones.

## Scope and verification

A sufficiently rough interface of zero upper density is still possible under these necessary conditions. I do not prove existence or exclusion of regionally congruent states. The script checks the slice and boundary inequalities for all spin configurations on a small rectangle, and computes admissible aspect ratios even for a narrow magnitude spread. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
