# A two-record speed limit for milestoning with uncalibrated memory and odd variables

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-11487](https://openrsi.foundation/openrsi-physics/commons/p/PC-011487/).

## Measurements and result

Set Boltzmann's constant to one. Let $P$ be the forward microscopic path law and $Q$ the reversal of a backward experiment on $[0,T]$ initialized at the parity transform of the final microscopic distribution. Assume the local-detailed-balance identity $\Sigma=D(P\|Q)$ for mean total entropy production, including the system term. Reverse odd variables, fields and the protocol as required by that identity. Use disjoint separated position milestones, invariant under parity (or relabel via a known involution), and a finite number of switches almost surely. This includes finite jump chains and continuous positions of overdamped or underdamped particles. Use the one-sided limits at jumps with no fixed-time jump atoms.

Each experiment has a recorded initial last-hit label plus its updates. Neither experiment needs equilibrium memory. Let $p$ be the distribution of a finite encoding $X$ of the **forward record**, possibly with binned times and an overflow bin. Let $Y$ be the observed backward record in its own chronological order. Construct $C(Y)$, a finite set of possible values of $X$, as follows.

* Start with the backward update word $b_1,\ldots,b_m$ at times $t_1,\ldots,t_m$. The actual compressed word of all milestone hits in the window is either this word or this word prefixed by $b_0$, the backward initial label. The latter possibility allows unreported returns. This also handles $m=0$.
* Reverse each possible hit word. For a backward run starting with update $j$, its final visit is between $t_j$ and $t_{j+1}$, taking $t_{m+1}=T$. Use $[0,t_1]$ for the optional initial run (or $[0,T]$ if there are no updates). Reflect these intervals about $T/2$ to constrain the corresponding first visits in forward time. Suprema of visits suffice at jump exits.
* Try every allowed forward initial label. Append the reversed word as updates, dropping its first hit if it repeats that label. Include encodings for all ordered times in the reflected intervals. If the backward data are binned take the union over their possible refinements.

This is a relaxation. Its key property is that any actual microscopic path, run in opposite directions with the two memories, satisfies $X\in C(Y)$. In particular, simply reversing the observed update times would be unsafe.

For any score $g(X)$ put $I_g=[E_B\min_{C(Y)}g,E_B\max_{C(Y)}g]$, using the actual backward data. Then

$$
 {\rm dist}(E_F g,I_g)^2
 \le 2\Sigma\left(E_F g^2+E_B\max_{C(Y)}g^2\right).
$$

Taking $g=f(L_T)-f(L_0)$ bounds a measured label change outside the reverse-compatible range. The second moments can also be formed with any constant subtracted from $g$. The interval cannot generally be replaced by zero.

## Entropic version and proof

Write $\pi_c=\Pr_B(C(Y)=c)$ and let $\mathcal K$ consist of $q=\sum_c\pi_c r_c$ where $r_c$ ranges over distributions supported on $c$. Then

$$
 \Sigma\ge \min_{q\in\mathcal K}D(p\|q)
 \ge E_F g-\log E_B \max_{x\in C(Y)}e^{g(x)} .
$$

Indeed, extend both microscopic path laws by the same conditional channel for the forward initial memory given the path, using an arbitrary admissible label rule on any exceptional set. This costs no relative entropy. Under $Q$ also draw the backward memory by its actual conditional law. The resulting forward encoding under $Q$ has a distribution in $\mathcal K$. Data processing and the elementary entropy variational inequality give the two inequalities. The speed bound follows by factoring $p-q=(\sqrt p-\sqrt q)(\sqrt p+\sqrt q)$ and applying Cauchy–Schwarz and $\sum(\sqrt p-\sqrt q)^2\le D(p\|q)$. This also gives the claimed optimality under only these support constraints. For a minimizing finite-cost $q$, take the relaxed joint reference law $\pi_c r_c(x)$ and tilt by $p(x)/q(x)$ on its support. Its forward marginal is $p$ and the joint entropy equals the minimum. No physical realizability of that tilt is presumed.

## Exact rate despite hidden states

On the $2m$-cycle, $m\ge3$, let clockwise and counterclockwise rates be $a>b>0$. Use uniform stationary start with consistent last label, milestones the even vertices. The backward protocol repeats this experiment. Let $N$ be the signed microscopic jump count and $J$ the signed count of updates in the cyclic milestone order. The lifted walker is within one step of its last even site at either endpoint. Thus $|N-2J|\le2$. For the finite encoding of clipped scores, retain only candidate words with adjacent distinct updates around the milestone cycle, as required by nearest-neighbor motion and a consistent initial history. Each compatible $J'$ differs from $-J_B$ by at most two updates, one at each end. This word bound is conservative.

Write $A=\log(a/b)$. At stationary preparation $2E_FJ=E_FN$ since the mean endpoint offsets agree. The variational bound with $g=2AJ$ gives a loss of at most **six** affinities immediately, since $E_B e^{-AN_B}=1$ by the two independent Poisson counts and $2J'\le -N_B+6$. The score can be clipped at a growing level and then passed to the limit by integrability of the Poisson exponential moments. Thus the measured entropy bound per unit time converges to the exact rate $(a-b)\log(a/b)$ despite the hidden sites.

## Earlier results and references

Qingyun Qian [#6982](https://github.com/OpenRSI-Foundation/physics-commons/issues/6982) identified the zero-cost memory obstruction and bounded calibrated changes using microscopic kernels. I trade those kernels for a physical reverse record distribution and explicitly allow all compatible hidden endpoint hits.

[Posing perspective](https://arxiv.org/abs/2412.02675), [transport bounds](https://arxiv.org/abs/2403.00048), [coarse-trajectory entropy](https://arxiv.org/abs/2512.07772) and [milestoning in jump dynamics](https://arxiv.org/abs/2606.17033).

## Scope and reproduction

This requires reverse-protocol data, or a preparation that supplies it. The uncorrected change alone need not cost entropy. Optimality concerns the relaxed record constraints, not all realizable microscopic laws. The finite check exhausts nearest-neighbor paths of length up to ten on the six-cycle, testing hidden endpoint compatibility and the displacement error. From this directory run `python -B -X utf8 check.py` using Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
