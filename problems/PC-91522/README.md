# PC-91522 · A finite-cone certificate for GKL at minority density 1/8

**Later result.** [GKL classification through minority density 21/80 with a faster tail](stronger-20261231/README.md). The earlier calculation is preserved below.

Feng-Yuan Kuang · Huazhong University of Science and Technology · AI-assisted research note · 2026-12-31

**Partial result.** For the synchronous Gács–Kurdyumov–Levin rule on the integer line with iid Bernoulli initial data, I obtain
$$
 \sup_{0\le p\le 1/8}\Pr_p(X_0(t)=1)
 \le C \exp(-c t^{\log 2/\log 11}).
$$
In particular every fixed site fixates to zero almost surely in this range. Reflection and bit exchange give the corresponding result above or at $7/8$. The intermediate biased range remains open. This extends the explicit small-density guarantee quoted in [PC-91522](https://openrsi.foundation/openrsi-physics/commons/p/PC-091522/).

I use the finite-island eroder theorem of Gonzaga de Sá and Maes as stated in [Taati, Theorem 1](https://arxiv.org/abs/1502.06471): ones confined to an interval of $\ell$ sites in a zero background vanish by time $2\ell$. The other inputs are proved below, including the constant in the tree count. The main changes from Taati's sparse-island method are eight exact preliminary steps and a directed separation argument. See also [Bušić et al.](https://arxiv.org/abs/1111.4582) for the original question.

## 1. Exact preliminary estimate

Put $q=\Pr_p(X_0(8)=1)$. Each time-eight output uses only inputs in a 49-site interval. The accompanying integer/rational calculation gives two facts about that Boolean function:

* No accepting assignment has fewer than six ones.
* At $p=1/8$ its probability is
$$
 \frac{70357769621302715074155396776257403}
 {340282366920938463463374607431768211456}<207/10^6 .
$$

For an assignment of weight $w\ge6$, the ratio of its probability at $p\le1/8$ to that at $1/8$ is at most
$$
 (8p)^6\left(\frac{8(1-p)}7\right)^{43}
 \le (48/49)^6(344/343)^{43}<1.01 .
$$
The maximum here is at $6/49$. Thus $4312q<0.91$ throughout the indicated interval. No monotonicity of the GKL rule is assumed.

**Certificate algorithm.** Run `python -I -B check.py` with the standard library. Leaves 0 and 1 are constants. An internal node tests an initial bit in increasing site order and selects its low or high child. The function ITE evaluates “if the first argument then the second else the third”. The recursion splits all three diagrams on the smallest current variable, retaining unchanged diagrams whose variable comes later. This is Shannon expansion. Merging equal nodes and suppressing tests with equal children preserve the function. For a site at the previous time denoted by $C$ and its neighbors $R_1,R_3,L_1,L_3$, the update is
$$
 \mathrm{ITE}\left(C,\mathrm{ITE}(R_1,1,R_3),\mathrm{ITE}(L_1,L_3,0)\right).
$$
Induction from the initial bits gives the exact event. The minimum-weight recursion takes the smaller of the low cost and one plus the high cost (skipped bits can all be zero). The probability recursion takes the Bernoulli weighted average. Ordering guarantees that the tested bit does not appear below that node. Exhaustive checks at times one and two compare with direct majority updates.

## 2. A directed erasure operation

Write $\Phi$ for one step acting on a set of ones. Every new occupied site is either previously occupied or one site to the right of a previously occupied site. Consequently $\Phi^s(F)\subset F+[0,s]$. Also, sets at pairwise distance at least four evolve for one step as the union of their separate evolutions. At an occupied center only its own set can supply the two tested right neighbors, and at a vacant center the two left neighbors needed for birth cannot belong to different sets. In the separate processes there cannot be a spurious birth at a center occupied by a different set, by the same separation.

Take an odd $\ell$, $h=(\ell-1)/2$, $d=2\ell+2$. For every $x\in F$ such that $F$ avoids $h<|y-x|\le h+d$, mark all ones in $[x-h,x+h]$ for erasure. Each such group has distance at least $2\ell+3$ from the rest of $F$. Two intersecting groups must coincide since their diameters are at most $\ell-1$. For $0\le s<2\ell$ the separately evolved groups and the separately evolved unmarked residual set are still at distances at least $2\ell+3-s\ge4$. The one-step property shows that the full evolution is their union through time $2\ell$. All marked groups have then vanished. Thus for $F'$ obtained by simultaneous erasure,
$$
 \Phi^s(F)=\Phi^s(F')\qquad(s\ge2\ell).
$$

## 3. Independent leaves after eight steps

Start with the time-eight set $F_0$. Perform these erasures on that static set successively at lengths
$$
 \ell_j=98\cdot11^{j-1}-1,\quad j=1,2,\dots,
$$
calling the residual sets $F_j$. At every $s\ge2\ell_m$, the true configuration at $8+s$ equals $\Phi^s(F_m)$ by the preceding identities. There is no sum of erasure times.

For $x\in F_j$ there must be a second site of $F_{j-1}$ at distance between $(\ell_j+1)/2$ and $h_j+d_j=(5\ell_j+3)/2$ from $x$, inclusive, since otherwise $x$ itself would trigger erasure. Expand this pair recursively, giving two children per parent (one stays at the parent). Leaves are in $F_0$. In any two branches first separated at level $j$ the distance of their leaves is at least
$$
 49\cdot11^{j-1}
 -2\sum_{i<j}(245\cdot11^{i-1}-1)
 =49+2(j-1).
$$
Thus their initial 49-bit cones are disjoint. For each fixed candidate tree the probability of all leaf events is $q^{2^m}$. This uses a union bound over locations, with no conditional independence asserted for adaptively selected sites.

The number of choices for the displaced child at level $j$ is $2d_j=392\cdot11^{j-1}$. The total tree count to power $1/2^m$ is at most
$$
 \prod_{j=1}^m (392\cdot11^{j-1})^{2^{-j}}
 \le392\cdot11=4312 .
$$
Hence $\Pr(x\in F_m)\le(4312q)^{2^m}$. At times $2\ell_m\le s<2\ell_{m+1}$, site zero must descend from $F_m\cap[-s,0]$ if occupied. Its probability is bounded by $(s+1)0.91^{2^m}$, yielding the stated stretched exponential. Summability and countability prove simultaneous sitewise fixation.

---

[Research summary and checks](log.md) · [Chain research index](../../research-notes/chains-20261231/README.md)
