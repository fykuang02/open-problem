# Near-contact triplets and the displacement peak in a three-dimensional hard-sphere fluid

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-5454](https://openrsi.foundation/openrsi-physics/commons/p/PC-005454/) · Numerical partial result, pending independent review

## Equilibrium target and question

The [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14000#issuecomment-8208405674) asked for a liquid comparison with all particles moving. Consider monodisperse hard spheres in $d=3$, unit diameter and mass, $N=54$ in a periodic cube of volume $V=N\pi/(6\phi)$ at $\phi=0.480$. To specify location use $\phi_{\rm ref}=0.58$ as the approximate bulk glass crossover benchmark discussed for hard spheres in [Valeriani et al.](https://arxiv.org/abs/1203.4766). The signed distance $(\phi-\phi_{\rm ref})/\phi_{\rm ref}=-0.1724$ is on the fluid side. This is a reference convention, not a fitted singularity of this finite system. I target the equilibrium **fluid** below freezing to reduce the ambiguity of metastable sampling. This does not test the much closer supercooled regime.

I compare two static inputs for exactly the same Newtonian dynamics. The observed input is an equilibrium Monte Carlo estimate. The counterfactual input replaces one integrated near-contact triplet statistic with its binned Kirkwood product, retaining two entire measured radial pair histograms. I specify the intervention by minimum relative entropy. It is a static closure experiment. The counterfactual is not another equilibrium hard-sphere state.

## Static data and the closure

Choose a uniform tag $i$. Count unordered pairs of other centers $j,k$ such that **all three** minimum-image separations lie in $[1,R)$, $R=1.08$. Call the count $W_i$. The pair data consist of the vector $H_i$ of tagged neighbor counts and the configuration's mean count vector $\bar H=N^{-1}\sum_i H_i$. The bin boundaries are

$$
1,\ 1.02,\ 1.04,\ 1.06,\ 1.08,\ 1.16,\ 1.25,\ 1.40,\ 1.55,\ 1.70,\ 1.95,\ 2.20,\ 2.50,\ 5.
$$

The last boundary exceeds the largest possible distance. Preserving both mean vectors preserves measured histograms for tagged pairs and for pairs excluding the tag, since the latter counts are $(N\bar H-2H_i)/2$.

For each of the first four bins $[a,b)$ take $g(r)=V\langle H_{i,[a,b)}\rangle/[(N-1)4\pi(b^3-a^3)/3]$. This uses the probability for **distinct** uniformly chosen labels divided by the uniform relative-position density $1/V$. Approximate the three-label joint density of the two relative positions by $g(r)g(s)g(u)/V^2$, with $u$ their mutual separation. The implied triangle count is
$$
 W_{\rm K}=\binom{N-1}{2}\frac{8\pi^2}{V^2}\left(\int_1^R r g(r)\,dr\right)^3 .
$$
Indeed $3R<V^{1/3}$ excludes winding triangles. The angular change of variable gives $8\pi^2 r s u\,dr\,ds\,du$, and every three lengths in the bin interval satisfy the triangle inequalities. The formula is a local product prescription, without assuming global normalization of that product.

Let $P$ be uniform on sampled configuration-tag rows and let $X=(H_i,\bar H,W_i)$. For the counterfactual choose $Q$ minimizing $D(Q\Vert P)$ with
$$
E_Q H_i=E_P H_i,\quad E_Q\bar H=E_P\bar H,\quad E_Q W_i=W_{\rm K}.
$$
The code uses exponential weights proportional to $\exp(\theta\cdot X)$, removing null directions of the feature covariance and solving for the means by Newton iteration. The fitted weights are positive with maximum absolute constraint error below $10^{-8}$. At exact agreement they give the unique minimizer by the relative entropy decomposition against any other feasible distribution. No trajectory data enter the fit. One can equivalently view this as replacing the frequency of initial environments while holding the empirical conditional distribution of paths given $X$ fixed. The induced changes of other higher-order observables are those of this particular projection. Neither all triplets nor the within-bin pair shapes are held fixed.

## Dynamics and estimates

At each sample all particles receive fresh independent standard Gaussian velocities with their common mean subtracted. Follow equal-mass elastic hard-sphere dynamics, recording unwrapped displacements at 44 logarithmically spaced times from 0.012 to 7.5. For each weighting take the second and fourth moments across the same tagged paths, then compute
$$
 A_{\rm grid}=\max_{t\ {\rm on\ grid}}3\left[\frac{3M_4(t)}{5M_2(t)^2}-1\right].
$$
This is a sampled peak. Its difference from the all-time maximum has no rigorous bound here.

| Quantity | Measured | Pair-product target or its consequence |
|---|---:|---:|
| Mean triangle count | 0.904832 ± 0.008422 | 1.105040 ± 0.006461 |
| $A_{\rm grid}$ | 0.461342 ± 0.014478 | 0.468230 ± 0.016427 |
| Maximizing sampled time | 1.949293 | 1.949293 |
| First and last sampled values | 0.031852, 0.242579 | 0.033468, 0.242262 |

The paired peak change, product minus measured, is **+0.006888 ± 0.004181**. Eliminating this departure from pair factorization raises the point estimate by about 1.5%, even though the prescribed triangle mean rises by 22%. The paired contrast is below two estimated standard errors. Its sign is unresolved. This is evidence of limited sensitivity in this particular finite-sample test, with no upper bound on the effect of all higher correlations. It does not determine the source of the hard-sphere versus Mari–Kurchan contrast.

Uncertainties are delete-one-chain jackknife standard errors from twelve independent chains, recomputing the target, fit, moments and maximizations each time. The paired error uses the **difference** in each replicate. Repeating the fits on the first and second halves gives changes +0.004473 and +0.009394. The weight concentration statistic $1/(n\sum Q_i^2)$ is 0.942 for $n=103680$ tagged rows. This is not an independence-adjusted sample size. The uncertainties omit equilibration, finite-volume, discretization and closure errors. In particular a separate $N=32$ pilot initialized on a commensurate FCC lattice showed large drift and a boundary maximum on a shorter grid. I exclude that pilot from the estimate and make no size extrapolation.

## Reproduction

Use Python 3, NumPy and Numba (tested with NumPy 2.4.3 and Numba 0.67.0). Run `python -B flight.py` and then `python -B closure.py` in this directory. The first writes twelve local sample files. The second generates the [statistics and full sampled curves](closure_output.txt). Chaotic collision paths can vary with floating-point environment. Compare block uncertainties across implementations.

Each chain starts on a legal body-centered cubic array. One Monte Carlo sweep consists of $N$ independent uniform particle choices with replacement and symmetric Gaussian translations of coordinate standard deviation 0.082, accepting iff there is no overlap. This preserves the uniform canonical position measure by detailed balance. Discard 24000 sweeps, then separate 160 samples per chain by 175 sweeps. Molecular dynamics uses a separate copy of each sample, with no frozen neighbors. Stationarity of the transition kernel and the reported split checks do not prove exact equilibrium sampling from the common initial lattice.

To avoid missing periodic collisions, recompute all candidate pair event times at intervals of at most $0.999(L/2-1)/\sqrt{2K}$ with $L=V^{1/3}$ and $K=\sum_i|v_i|^2$. Each relative speed is at most $\sqrt{2K}$, so any image other than a nearest image at a refresh cannot reach contact before the next refresh. Between refreshes update both particles' incident event lists after each collision. The script checks contact geometry, approaching velocity, energy, momentum and final non-overlap.

The question was motivated by [Laudicina et al.](https://arxiv.org/abs/2408.06933). The static projection is separate from their mode-coupling closure. OpenAI Codex assisted with analysis, code, tests and writing. See [research log](log.md). The old array probes are retained below for reproducibility only and do not enter the fluid comparison.

## Appendix. Earlier prepared-array controls

Two periodic preparations have identical full pair measures. Under the same stopped flight rule they have the same terminal mean square displacement and different peaks of d times the non-Gaussian parameter. A second, single-move probe isolates a three-point occupancy term exactly, giving a one-move difference 4d²/[3(d+2)] for the forward proposal after the prefactor is included.

### Geometry and matching

Use diameter one, longitudinal spacing $a=5/4$, period $24a$. The coordinates in units of $a$, modulo 24, are

* $P=(0,1,2,3,4,8,12,13)$,
* $Q=(0,1,2,4,5,6,13,14)$.

For $d\ge2$ take the product with a common transverse square grid of spacing 2. A uniform global shift in a cell gives a stationary preparation. An optional common Haar rotation of axes and probe yields an isotropic ensemble. Both arrays are legal hard-sphere configurations. Averaging the indicator of occupancy at an offset from a uniformly sampled tagged particle gives the same answer for P and Q. Indeed, for residues 0 to 23, count ordered pairs with the given difference modulo 24. The vectors coincide entry by entry (see the exhaustive output). Periodic lifting and the transverse product preserve the entire pair measure, including all Bragg peaks. The tagged particle is sampled anew for each trial.

### A peak with matched final second moment

Freeze the other centers. Move the tag at speed one along the positive row direction until first contact, then keep it there. The displacement norm at time $t$ is $\min(t,G)$ where $G=a\Delta-1$ and $\Delta$ is the next index gap. The gaps in lattice units are

* P has five 1s, two 4s and one 11,
* Q has five 1s, one 2, one 7 and one 10.

Thus the sums of gaps and of squared gaps agree. The fourth moments of $G$ differ, as the exact check shows. For $M_j=E[\min(t,G)^j]$ the derivative of $M_4/M_2^2$ between stopping times is

$$
4t\,P(G>t)(t^2 M_2-M_4)/M_2^3\ge0.
$$

Continuity at each stopping time proves that the terminal value is the global maximum. Hence the peak is exactly $d[d E G^4/((d+2)(E G^2)^2)-1]$. The forward direction can equally be randomized between the two signs here, since the gap multiset is unchanged. This probe involves void probabilities of several orders.

### A separate triplet-only measurement

Instead propose one hard-core Monte Carlo jump by $3a/2$ in the positive direction, testing the endpoint only. No center other than those at offsets 1 and 2 can veto this move, since $a/2<1<3a/2$ and the other rows are too far away. Write $X_i$ for occupation of offset $i$ from the tag. The success probability

$$
p=1-E X_1-E X_2+E(X_1 X_2)
$$

has identical first three terms for the two arrays. The last term counts consecutive triples including the tag and equals $3/8$ versus $2/8$. These are also the respective values of $p$ because the two blocking marginals sum to one. With a successful jump length $\ell$, $M_j=p\ell^j$. At the observation after this jump, the difference Q minus P in $d\alpha_2$ is $d^2(4-8/3)/(d+2)$. No higher static term enters this measurement. Replacing the joint blocker probability by the same function of the common pair data would erase the whole contrast. The stopped flight and this endpoint update illustrate different questions and should not be interchanged when inferring a liquid mechanism.

### Scope and prior work

This is a controlled fixed-pair test on prepared hard-sphere arrays. It does not measure the equilibrium HS versus Mari–Kurchan contrast near their dynamical crossovers. The two probes use different protocols, each held fixed across the comparison.

No earlier solution to PC-5454 was identified in the accepted list or the all-state issue search.

[Simple fluctuations in simple glass formers](https://arxiv.org/abs/2408.06933), discussion after Eq. (17), motivates testing the omission of triplet input. The periodic preparations and the two probes below are independent model calculations.

### Reproduction

Run `python -B -X utf8 check.py` with Python 3 (standard library). See [output](check_output.txt) and [research log](log.md). The computation enumerates all ordered offsets, gaps and blocking events with exact fractions.
