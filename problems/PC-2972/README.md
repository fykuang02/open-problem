# A depth-uniform projected replica block recursion and a three-dimensional field certificate

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-2972](https://openrsi.foundation/openrsi-physics/commons/p/PC-002972/).

## A finite coarse variable with an exact merge

Consider $r\ge2$ independent replicas of a nearest-neighbor Ising system at the same fixed disorder. For each site let $v_x=(s_x^a s_x^b)_{a<b}$, of dimension $p={r\choose2}$. There are $D=2^{r-1}$ possible symbols. For a block $B$ put $Q_B=|B|^{-1}\sum_{x\in B} v_x$. Fix an integer $k$ independent of block size. Project an individual configuration onto a histogram of **just k symbols**, obtained from iid uniform locations in the block with replacement. Keep the distribution of this histogram, not a single empirical realization. The alphabet has $\binom{k+D-1}{D-1}$ histogram states, regardless of the block volume.

Use a tree of rectangular blocks. A table indexed by boundary spins in all replicas stores the unnormalized histogram probabilities with the internal Gibbs weights (all on-site terms included once). At a leaf the histogram has all $k$ copies of its single symbol. At a merge:

1. Multiply child weights and insert all crossing Boltzmann factors for the first time. Retain the needed exposed spins, summing over those that cease to be on the boundary.
2. Allocate $k$ slots to the children by multinomial probabilities proportional to their volumes. From a child allocated $j$ slots draw a size-$j$ subsample **without replacement** from its histogram of $k$ slots by the multivariate hypergeometric rule. Add the resulting histograms. Sum over these choices with their indicated probabilities.

Conditional on the entire spin configuration, a random subsample of iid slots retains the iid law. A random ordering of the merged slots thus gives exactly $k$ independent uniform probes of the parent block. This proves by induction that no projection error accumulates with depth. The step is linear in each child table and preserves positivity. The same construction can probe only a chosen inner window, allocating in proportion to its intersections with the children and using an empty table symbol where there is no intersection. This allows a volume limit at fixed observation window and a subsequent growing-window limit.

## Recovering physical quantities

Summing the root table gives $Z^r$ exactly. For example, in three dimensions, with standard Gaussian bonds and free cubes of side $L$, the mean single-replica pressure per site differs from its limit by at most $3\beta\sqrt{2/\pi}/L$, by tiling a common multiple and paying $\beta |J|$ per deleted boundary bond as in #3108. The real-space projection also gives the following two error controls at **all fields and temperatures**.

* If $\widehat Q$ is the mean of the $k$ recorded symbols, the conditional mean square Euclidean error is $\sum_{i=1}^p(1-Q_i^2)/k\le p/k$. Thus the Wasserstein-1 error is at most $\sqrt{p/k}$, including after disorder averaging or folding by absolute value.
* Given a monomial of degree $j\le k$, assign its coordinate factors to $j$ distinct slots and average over ordered distinct assignments. This is computable from the histogram. Conditional independence gives the unprojected monomial exactly in expectation. In particular the raw variance of the projected mean must not be used as the physical variance.

For a fixed Gibbs law and disorder, $k=2$ gives the first two moments of $Q_{12}$, and $k=4$ gives those of $Q_{12}^2$ to remove global reversal at zero field. Subtract the square of the appropriate mean **before** any disorder average. Equivalently use two independent replica pairs. Vanishing variance yields collapse along any subsequence with converging means, whereas a strictly positive lower limit certifies a non-point law along every weak limit. For an infinite-volume Gibbs state disintegrate over pure states. When pairwise spatial overlaps exist, conditional thermal fluctuations about those pairwise means vanish in the spatial average for translation-covariant sampling: for each pure pair the covariance with a fixed local spin product tends to zero by tail triviality, and after averaging over stationary disorder and states the double sum divided by volume squared tends to zero by bounded convergence and Cesàro averaging. Thus these window tests also concern pure-state overlaps under that sampling. For a metastate condition first on its Gibbs state, using all four replicas drawn from that same state. Finite periodic box diagnostics alone do not justify exchanging the two limits.

### Optional further truncation

One can compress boundary tables by grouping entries only when their errors are certified. Here is a concrete rule. Within each block partition boundary patterns by the spins retained on selected ports. For each histogram bin and port value compute the minimum and maximum weights over the forgotten bits. Accept a group only if the bin is identically zero or its ratio of maximum to positive minimum is at most $e^{2\delta_B}$ with **no** zero present. Otherwise split, up to full resolution if necessary. Store the geometric midpoint in each positive bin and reconstruct the same value on every member when contracting. Requiring a common port set across bins is allowed. The test may save nothing in a frustrated sample.

All contractions are nonnegative. Induction bounds the ratio to the exact projected table on its support between $e^{-\Delta}$ and $e^\Delta$ where $\Delta=\sum_B\delta_B$. For example allocate a total tolerance in proportion to the reciprocals of level counts times a summable sequence of level budgets. Pressure error is at most $\Delta/(r|\Lambda|)$. Normalized histogram TV error is at most $\min(1,(e^{2\Delta}-1)/2)$, adding at most twice that amount to any bounded-by-one moment estimate. This gives two-sided moment and variance intervals, even where a uniqueness estimate fails. The overlap projection itself needs no ratio test. Exact handling of boundary spins can still have cost exponential in surface area.

## A low-temperature decision for the original cubic system

Now set $d=3$, standard Gaussian couplings, $h=8.3$, $\beta\ge1$. Let $S_x=\sum_{y\sim x}|J_{xy}|$. As in #3108 the conditional spin variation is bounded by $p_x=\min(1,e^{-2\beta(h-S_x)})$, since the minus probability is at most this expression when $h>S_x$. The disagreement construction explores neighbors of current discrepancies with maximal couplings, using independent uniforms so discrepancies imply open sites with probabilities $p_x$. When the frontier is empty the remaining conditionals coincide. Thus for a site at least $n$ interior sites from a possible change the boundary influence is bounded by the sum of products on simple prefixes of $n$ sites. This holds also for arbitrary fixed external spins or their mixtures.

Instead of discarding one parity and bounding the first moment by an uncapped exponential, apply Cauchy–Schwarz between parities. Within each parity the incident bond sets are disjoint, so each path costs at most $(E p_x^2)^{n/2}$. Since $S_x$ is the maximum of 64 signed Gaussian sums of variance six, with $z=h/\sqrt6$ and standard normal density $\phi$,

$$
 E p_x^2 \le 64 \left(\overline\Phi(z)+\int_{-\infty}^z
                 e^{4\sqrt6 (x-z)}\phi(x)\,dx\right)
 \le 64\phi(z)\left(\frac1z+\frac1{4\sqrt6-z}\right)<0.0371 .
$$

For the second integral write $x=z-y$ and drop $e^{-y^2/2}$, and apply the normal tail bound to the first term. Hence $\rho=5\sqrt{0.0371}<1$ and the annealed bound is $(6/5)\rho^n$. Summability, the union bound for finitely many sites and exhaustion give almost sure uniqueness (the same envelope works for all $\beta\ge1$). The unique state is pure. Its independent-replica spin product has spatial mean

$$
 q_* = E_J[\langle s_0\rangle_J^2]
$$

in the thermodynamic limit: the conditional means average by disorder ergodicity, and the mean absolute thermal covariance at separation $l$ decays exponentially by conditioning outside a cube of radius $\lfloor l/2\rfloor$ and applying the two-copy boundary estimate. The variance of the spatial average is consequently $O(L^{-3})$ in disorder mean, summable over cube sizes. Center-window projections with two replicas estimate $q_*$ in disorder mean within $4(6/5)\rho^n$ from depth $n$, since the difference of squared center magnetizations is at most twice the magnetization difference and thus at most four times the one-copy TV bound. This last numerical regime is a sufficient test only. The finite projection and its variance criteria remain valid irrespective of contraction.

## Relation to earlier work

Qingyun Qian [#3108](https://github.com/OpenRSI-Foundation/physics-commons/issues/3108) gives an untruncated overlap recursion and strong-field disagreement estimate at h = 10. Xiao Huang [#7346](https://github.com/OpenRSI-Foundation/physics-commons/issues/7346) gives numerical benchmarks and hierarchical checks. I introduce a finite positive overlap projection at every merge with depth-independent control for either outcome, and a separate capped path estimate at h = 8.3. Both earlier submissions were marked not accepted.

[Angelini on real-space methods](https://arxiv.org/abs/2302.05292), [van den Berg and Maes on disagreement percolation](https://doi.org/10.1214/aop/1176988728) and the unbounded-disorder extension of Gielis and Maes (J. Stat. Phys. 81, 829–835, 1995).

## Scope and verification

The projection controls finite volumes for all fields. The thermodynamic decision here is only at strong field. I do not resolve the weak-field or zero-field phase diagram or guarantee polynomial cost for the boundary spins. A rational example propagates compressed two-replica overlap histograms on a three-dimensional cube and compares their mass and first two moments with enumeration. The script also checks a conservative Gaussian bound. The calculation is illustrative. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
