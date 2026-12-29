# Pair-matched hard-sphere arrays with distinct fluctuation peaks and an isolated triplet term

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-5454](https://openrsi.foundation/openrsi-physics/commons/p/PC-005454/) · Partial result

Two periodic preparations have identical full pair measures. Under the same stopped flight rule they have the same terminal mean square displacement and different peaks of d times the non-Gaussian parameter. A second, single-move probe isolates a three-point occupancy term exactly, giving a one-move difference 4d²/[3(d+2)] for the forward proposal after the prefactor is included.

## Geometry and matching

Use diameter one, longitudinal spacing $a=5/4$, period $24a$. The coordinates in units of $a$, modulo 24, are

* $P=(0,1,2,3,4,8,12,13)$,
* $Q=(0,1,2,4,5,6,13,14)$.

For $d\ge2$ take the product with a common transverse square grid of spacing 2. A uniform global shift in a cell gives a stationary preparation. An optional common Haar rotation of axes and probe yields an isotropic ensemble. Both arrays are legal hard-sphere configurations. Averaging the indicator of occupancy at an offset from a uniformly sampled tagged particle gives the same answer for P and Q. Indeed, for residues 0 to 23, count ordered pairs with the given difference modulo 24. The vectors coincide entry by entry (see the exhaustive output). Periodic lifting and the transverse product preserve the entire pair measure, including all Bragg peaks. The tagged particle is sampled anew for each trial.

## A peak with matched final second moment

Freeze the other centers. Move the tag at speed one along the positive row direction until first contact, then keep it there. The displacement norm at time $t$ is $\min(t,G)$ where $G=a\Delta-1$ and $\Delta$ is the next index gap. The gaps in lattice units are

* P has five 1s, two 4s and one 11,
* Q has five 1s, one 2, one 7 and one 10.

Thus the sums of gaps and of squared gaps agree. The fourth moments of $G$ differ, as the exact check shows. For $M_j=E[\min(t,G)^j]$ the derivative of $M_4/M_2^2$ between stopping times is

$$
4t\,P(G>t)(t^2 M_2-M_4)/M_2^3\ge0.
$$

Continuity at each stopping time proves that the terminal value is the global maximum. Hence the peak is exactly $d[d E G^4/((d+2)(E G^2)^2)-1]$. The forward direction can equally be randomized between the two signs here, since the gap multiset is unchanged. This probe involves void probabilities of several orders.

## A separate triplet-only measurement

Instead propose one hard-core Monte Carlo jump by $3a/2$ in the positive direction, testing the endpoint only. No center other than those at offsets 1 and 2 can veto this move, since $a/2<1<3a/2$ and the other rows are too far away. Write $X_i$ for occupation of offset $i$ from the tag. The success probability

$$
p=1-E X_1-E X_2+E(X_1 X_2)
$$

has identical first three terms for the two arrays. The last term counts consecutive triples including the tag and equals $3/8$ versus $2/8$. These are also the respective values of $p$ because the two blocking marginals sum to one. With a successful jump length $\ell$, $M_j=p\ell^j$. At the observation after this jump, the difference Q minus P in $d\alpha_2$ is $d^2(4-8/3)/(d+2)$. No higher static term enters this measurement. Replacing the joint blocker probability by the same function of the common pair data would erase the whole contrast. The stopped flight and this endpoint update illustrate different questions and should not be interchanged when inferring a liquid mechanism.

## Scope and prior work

This is a controlled fixed-pair test on prepared hard-sphere arrays. It does not measure the equilibrium HS versus Mari–Kurchan contrast near their dynamical crossovers. The two probes use different protocols, each held fixed across the comparison.

No earlier solution to PC-5454 was identified in the accepted list or the all-state issue search.

[Simple fluctuations in simple glass formers](https://arxiv.org/abs/2408.06933), discussion after Eq. (17), motivates testing the omission of triplet input. The periodic preparations and the two probes below are independent model calculations.

## Reproduction

Run `python -B -X utf8 check.py` with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The computation enumerates all ordered offsets, gaps and blocking events with exact fractions.
