# H9 contributions from the second audit

See the [final audit](FINAL.md) for the completed checks and a first-sweep decision discrepancy in discarded validation warm-up.

These checks concern [the correlated comparison](../h9vmc/RELAX.md). They complement the [sampler audit](../vmcaudit/README.md). The finite comparisons below concern the stated variational states and saved records. They do not certify equilibrium or the energy order of exact phases.

## What is uniform

On the periodic 16 by 16 lattice, fix 112 particles of each spin. The coefficient in canonical up-first order is proportional to
$$
 e^{J(U,D)}\det F[U,D].
$$
Multiplication by a strictly positive translation-invariant factor preserves the translation character of the initial state. This applies when varying the 17 uniform corrections at fixed pairing determinant. In particular it cannot restore translation symmetry when this character is absent. This distinction matters for the archived [Huang #9337](https://github.com/OpenRSI-Foundation/physics-commons/issues/9337) states. The file names refer to the seeds of their original optimizations.

The L1 dBCS table has exact simultaneous unit translation symmetry in both axes. The optimized L2 dBCS table includes other basis functions. Its maximum absolute changes under simultaneous translation of both indices lie in the following half-open intervals, for the exact decimal and the binary64 readings alike.

| Shift | Maximum change |
|---|---|
| $(1,0)$ | $[0.000495978900,0.000495978901)$ |
| $(0,1)$ | $[0.000487771106,0.000487771107)$ |

Both L2 changes also differ from a global sign reversal. [origin.py](origin.py) checks these facts by integer comparisons after scaling the whole matrix, and checks invertibility by a nonzero modular determinant. See [output](origin.txt).

This distinguishes the actual many-particle wave functions as well. Let $P$ be a unit shift on the sites. Site permutations in canonical order introduce the sorting signs already present in the corresponding minors. Translation by $P$ thus replaces $F$ by $PFP^T$ in all the coefficients with a translation-invariant Jastrow exponent. The common positive log-amplitude factor cancels in the test of proportionality. For invertible $F$, translation up to a scalar would imply that the 112th exterior power of $F^{-1}PFP^T$ is scalar. This forces the latter matrix itself to be scalar. Indeed it must then preserve each 112-dimensional subspace by acting on its exterior product, and hence each line by intersection. Linearity on sums of two independent vectors makes the eigenvalues identical. Here the scalar is real and its modulus is one by Frobenius norm invariance. Both signs fail in L2 dBCS. Thus the archived L2 dBCS state and the Early or Uniform refinements using its fixed table are not exact translation eigenstates. This says nothing about the size of an induced order parameter.

The separate [unmixed experiment](../h9vmc/PURE.md) reads just the single L1 basis for each branch, with a common initial exponent $-1.4\sum_i n_{i\uparrow}n_{i\downarrow}$. [unmixed.py](unmixed.py) independently reconstructs the decimal and binary tables, checks the exact matrix used by the numerical loader, the absence of other initial log-amplitude terms, and the symmetry and translation invariance of its symmetrized dBCS seed. The unrestricted stripe harmonics can break these symmetries subsequently. No exact point-group irrep is inferred from this check.

## Starting determinants and optimization

For both readings of each matrix, [origin.py](origin.py) checks 576 planned replication starts and 288 planned deletion starts in addition to the [previously checked starts](../vmcaudit/starts.txt). [unmixed.py](unmixed.py) checks 30 training and 480 validation starts for the separate unmixed protocol, together with density of matrix entries and full rank. It verifies that the support theorem's hypotheses still apply. Both scripts reuse the pinned input reader and modular elimination in the first audit. Every tested initial minor is nonzero. All 1,836 distinct proposal streams across these programs have different integer seeds, counting an intentionally shared training stream once. The five training workers in one stream use one generator in sequence. Distinct seeds neither prove random independence nor establish that the chains have reached equilibrium. These counts describe the planned starts, including measurements that had not finished at audit time. See [the second start record](unmixed.txt).

For feature columns $Z$ and total local energies $e$ with their respective sample means removed, let $R$ be the diagonal matrix with entries the larger of each feature's population standard deviation and $0.6$. If $M$ samples are used and $s$ denotes the step multiplier, the proposed change before clipping is the minimizer of
$$
  \|Z\delta+s e\|_2^2+0.075 M\|R\delta\|_2^2.
$$
The final change is scaled down if $\|Z\delta\|_2/\sqrt M>0.24$. This is a regularized stochastic reconfiguration step. The sign agrees with the negative covariance gradient of the real variational energy. The factor two in that gradient is absorbed by the step multiplier. The logged prediction is a linear model and does not imply an actual decrease. The logged step size is the norm before clipping.

The 17 common directions consist of on-site double occupancy and four pair features on each of four distance shells. The optional harmonics add four spin fields or six scalar fields, giving 21 or 23 directions respectively, or all 27 when both are included. The matched effort is defined by equal counts of sweeps, proposals, observations and updates across starts in a given arm. The number of active parameters differs across arms. The new options for the unmixed experiment preserve the original default seed offset 9100, the L2 default tables, and the original uniform and release masks. Their separate seed offset is 81000.

[protocol.py](protocol.py) reconstructs the feature sums using full adjacency matrices and the update via stacked least squares, on small deterministic tests. It verifies saved optimization histories without retraining. All 12 original paths begin at zero correction with the correct parameter mask. Each uniform and release pair agrees byte for byte on all 17 parameter vectors through step 16 and has equal recorded diagnostics in that interval. The six matched pairs lead to the specified averages over steps 13–16 and 29–32 in the test manifests. The first deletion manifest available to this review differs from the release endpoints only in the designated columns. The deletion test holds the 17 other coefficients fixed. In the unmixed Magnetic and Density treatments these coefficients are optimized jointly with the permitted fields. See [the initial path record](protocol.txt). Later groups can be checked by the same program.

## Two-hop estimator

For $A=H-R$ on real amplitudes, write $e_x=(A\psi)_x/\psi_x$ and $b_x=(A^2\psi)_x/\psi_x$ on the support of $\psi$. Under the equilibrium law proportional to $\psi_x^2$, the expectation of $b_x$ equals the full second moment because each omitted bra coefficient is zero. The expectation of $e_x^2$ instead omits
$$
  \sum_{\psi_x=0}|(A\psi)_x|^2/\|\psi\|^2.
$$
The code includes an intermediate node in $A^2$ by going directly from the original minor to the final one.

An initially legal hop followed by a second hop of the same spin either moves the same label again, fills the first vacancy with another label, or uses a different original label and a different original vacancy. In the second case replacing only the second label's origin by the first hop's destination interchanges two labels relative to the true slot order, giving the minus sign. In the third case the two move orders have the same final ratio, a two by two minor of the single replacement matrix, and both orders are counted. Opposite spins are independently mobile even when spatial endpoints coincide. Their joint minor has the bordered correction in [SQUARED.md](../h9vmc/SQUARED.md), and both orders are included with the combined change of the Jastrow exponent. The diagonal factor in a one-hop term is the sum of diagonal energies before and after it. This partitions the ordered paths without requiring a nonzero intermediate determinant.

[finite.py](finite.py) builds an independent integer reference on five sectors of 3 by 3 and 4 by 4 systems. It uses random integer pairing tables with forced row and column dependencies, log amplitudes equal to integer multiples of $\log 2$, fraction-free determinants, and the integer action of $4H+11$ with signs from counting intervening equal-spin orbitals. Comparison with the numerical estimator uses random unsorted slot orders and $R=-11/4$. Among 86 tested origins there were 279 one-hop visits to nodes, 239 with nonzero $H\psi$ there. The largest component discrepancy after multiplying by the original amplitude and normalizing by the larger of its modulus and the target modulus was below $4.2\cdot10^{-14}$. This numerical comparison with exact integers supplements the smaller exhaustive study. It does not bound the floating errors of the much larger production calculation. See [the Fock check](finite.txt).

## Uncertainty

A chain, including all its repeated measurements, is one observation for uncertainty estimation. Let $a_i$ be its mean energy per site, $V=256$, and $r=R/V=-0.7$. Given $m$ independent chains, the variance per site uses
$$
 \frac{1}{m}\sum_i\frac{\overline{b}_i}{V}
 -
 \frac{V}{\binom m2}\sum_{i<j}(a_i-r)(a_j-r).
$$
Here $\overline{b}_i$ uses the 80 thinned draws while $a_i$ uses all 1920 draws. The second term is unbiased for the squared mean contribution under stationarity and independent streams, regardless of autocorrelation within a chain. The local estimate uses $\overline{e^2}_i$ on the full set in the first term. The paired discrepancy uses $b_x-e_x^2$ on the identical thinned configurations and can have either empirical sign. Replacing the mean subtraction by the square of the pooled mean would introduce a finite-sample bias. Cross-chain Wick products obey the analogous bilinear identity. The jackknife operates on the full statistic when a chain is deleted, preserving correlation with the raw estimator.

For clarity, the mean of the reported jackknife variance estimator can be computed exactly under independent identically distributed chains. For an order-two symmetric kernel write its orthogonal decomposition as $\theta+h_1(X)+h_1(Y)+h_2(X,Y)$ with centered $h_1$ and $h_2$ of conditional mean zero given either argument. Denote the variances by $v_1,v_2$. The statistic $U_m$ averaged over distinct unordered pairs has variance $4v_1/m+2v_2/[m(m-1)]$. Each omission $U_{-i}$ has covariance $\operatorname{Var}(U_m)$ with the whole because the average of all omissions equals $U_m$ and the chains are exchangeable. Thus the jackknife variance has expectation
$$
 (m-1)\big[\operatorname{Var}(U_{m-1})-\operatorname{Var}(U_m)\big]
 =\frac{4v_1}{m}+\frac{4v_2}{m(m-2)}.
$$
This also covers a linear contribution by splitting it equally between the two kernel arguments. The squared standard error is therefore conservative in expectation in this model. It is not a pointwise confidence bound. Ratio diagnostics are nonlinear and outside this last calculation. Conditional on fixed endpoints, validation streams are separate, so a signed contrast with coefficients $c_j$ has estimated variance $\sum_j c_j^2\widehat v_j$. Shared endpoints must first be combined into one coefficient. Distinct training repetitions are reported separately.

[records.py](records.py) rechecks estimates from chain summaries using explicit pair sums of **unshifted** energy means and recomputed leave-one-out statistics. It restores the corresponding linear and constant shift terms with the full energy data. It also checks the stored Wick pseudovalues against the final subtractions, the drift and split diagnostics, and signed contrasts. The [record](records.txt) covers 480 chain summaries, all 15,360 frozen second-moment samples and 312 signed comparisons available at audit time. The largest discrepancy was below $2.6\cdot10^{-14}$. It uses stored chain moments, without regenerating the trajectories or independently deriving the Wick pseudovalues.

In both repetitions the Uniform to Release change of sign for Stripe minus dBCS and Coex minus dBCS survives deleting any one validation chain at each endpoint, all $16^2$ possibilities per comparison. This is a sensitivity diagnostic with no trimming of the reported estimates. In repetition 1 the corresponding Release Coex minus Stripe range crosses zero, and the original differences in both repetitions are small relative to their standard errors. The largest absolute half-chain drift divided by its estimated error is 3.11 for the first training repetition's released Coex spin structure at $(7,8)$ and 2.99 for the second repetition's Early Stripe double occupancy. These are exploratory maxima over many diagnostics. None of the checks excludes slow modes, rare tails or common bias.

## Run

Use the sampler's dependencies and Python with access to sibling folders **vmcaudit**, **h9vmc** and the external pinned input files. The defaults for files can be changed with **H9_SAMPLER** and **HUANG9_DATA**. Execute these commands from this folder.

~~~text
python -IB origin.py
python -IB unmixed.py
python -IB finite.py
python -IB protocol.py
python -IB records.py frozen+ test0 test1 results/fixed results/matched0
~~~

The last command needs the regenerated chain summaries, square arrays and statistics on disk. A trailing plus requires a complete second-moment record. Without it, the second-moment check runs if the relevant summary exists. Subsequent complete groups can be checked by supplying their names, for example **pure0** for protocol and **pure0+** for records. Use **ablation0** as an argument to protocol to require that deletion manifest. The record files give the checks actually run at the indicated stage of the project.
