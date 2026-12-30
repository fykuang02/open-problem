# H9 · What the first discarded sweep can affect

This audit replays the original validation starts and uses no new samples.

## Which comparisons use the flagged data?

The [saved first mismatch](../h9methodaudit/trajectory_excerpt.txt) occurred while checking the validation group **pure0 Early Stripe**. A comparison with a freshly factored, sorted and transposed minor gave the opposite sign of the acceptance statistic at proposal 24. Both paths used floating point. The comparison stopped before its end-of-sweep state and generator checks. The [full replay](decisions.py) identifies this as chain 7 of that group. It follows the original incremental path even at a disagreement, checks sweep-end consistency and matches the first saved statistics of the subsequent warm-up. Across the 480 preliminary sweeps there were **38 different decisions in 72,656 comparisons, affecting 10 Stripe chains**. These counts compare decisions at the same incremental-path configurations. They do not describe the path a sampler using fresh determinants throughout would take after a first disagreement.

The [record](first_sweeps.csv) includes **nine differences on four chains in the main comparisons**. Indices are zero based.

| Run | Uniform Stripe | Release Stripe |
|---|---|---|
| 0 | Chain 15, one difference | None |
| 1 | Chains 2 and 10, four and two differences respectively | Chain 0, two differences |

The [deletion calculation](SENSITIVITY.md) shows that even removing all four flagged records would leave the reported main signs unchanged. This concerns selection among fixed chain means. It does not bound the effect of recomputing any chain on an altered path.

[The unmixed protocol](../h9vmc/pure.py) creates the parameter manifest before validation. The common early **training** path determines fitted parameters. The Early **validation** draws never enter that path. The validation seed family is $90000+1000r+100l+j$ for repetition $r$, arm $l$ and branch $j$, with an additional chain index. Each call to [runone](../h9vmc/sample.py) constructs its own generator and reseeds the proposal generator. A change in how many uniforms an Early validation chain consumes cannot shift any subsequent chain's stream. [The contrast weights](../h9vmc/contrasts.py) use only the two specified arms for the matched Release minus Uniform comparisons.

Consequently **arbitrary changes to all Early validation observations** leave the Uniform and Release endpoint means, errors and pairwise differences unchanged, with fitted parameters and the other records held fixed. This statement does not require a mixing assumption. It gives no immunity to the same numerical mechanism acting in another chain. In the [first residual scan](../h9methodaudit/risk0.txt), 14 of 16 Uniform Stripe and 12 of 16 Release Stripe starts in run 0 exceeded $10^{-5}$ after sweep one. A residual exceedance alone does not imply a changed decision.

## Exact support at the initialization boundary

The [earlier minor checks](../h9methodaudit/unmixed.txt) concern the random slots before the preliminary sweep. [support_after.py](support_after.py) checks the **480 replayed slot arrays after that sweep**, including the ten chains above. It compares each generator seed and floating-point residual before the reset with the recorded row, verifies the spin counts and distinct slots, and checks that reset(False) retains these slots. It never advances the chain beyond this sweep.

Take the binary64 pairing matrix $F$ literally after its formation, including the symmetrization in the dBCS branch. The [independent matrix reader](../h9methodaudit/unmixed.py) checks the pinned model input and reconstructs the same entries. It verifies that each entry multiplied by $2^{224}$ is an integer by clearing the exact denominator. The log-amplitude corrections leave $F$ unchanged and their exponentials are strictly positive in real arithmetic. For the occupied row and column lists the integer matrix $A=2^{224} F_{U,D}$ satisfies
$$
 \det A=2^{224\cdot112}\det F_{U,D}.
$$
[Modular elimination](../vmcaudit/starts.py) uses row pivoting and accounts for signs modulo $p=1{,}000{,}003$. All products of two residues have magnitude below $p^2$, and subtractions before reduction have magnitude below $p^2+p$, within signed 64-bit range. The running product of all 480 determinants modulo $p$ is **502968**. Therefore every one of these determinants is nonzero over the integers, establishing exact support of every replayed reset state for its binary64 table. This statement does not certify conditioning, subsequent decisions or the stationarity of any sample.

Run the following from this folder using the [sampler environment](../h9vmc/REPLAY.md), the pinned data and the recorded CSV. No raw chain files are required by this check.

~~~console
python -IB support_after.py
~~~

[The transcript](support_after.txt) records the 16 signed residues per endpoint in chain index order. Each SHA-256 digest uses the concatenation of the replayed position arrays, each encoded as 112 up slots then 112 down slots, one unsigned byte per site. The CSV is checked after newline normalization. Replaying the path is a floating-point operation. Differences in builds can invalidate the residual match. The integer proof applies to the slots actually reconstructed, with replay consistency checked separately. Decision counts in the support transcript are read from the CSV.

## Initialization and mixing

For fixed parameters the target on unordered occupied sets is $\pi(x)\propto |\det F_{U,D}|^2\exp(2J(x))$. In exact arithmetic a legal proposal of nonzero weight accepts when
$$
 2(\log|r|+\Delta J)-\log u>0 ,
 \qquad r=\det F_{U',D'}/\det F_{U,D}
$$
in the current slot ordering. [The kernel](../h9vmc/kernel.py) computes $r$ by row, column or bordered replacement. [The direct warm-up](../h9vmc/warm.py) substitutes differences of log absolute determinants for $\log|r|$, retaining the incremental Jastrow change. It was used in unmixed **training** repetition 1. [The audit](../h9methodaudit/trajectory.py) compares the incremental or direct path against a separately evaluated full log amplitude. Permuting and transposing a square minor preserves the exact absolute determinant. A zero proposed determinant should reject. The original audit stops on a zero or nonfinite incremental ratio or a singular reference proposal.

Validation executes one preliminary sweep, then calls reset(False). This overwrites the occupancy codes, Jastrow fields and inverse using the surviving slots. It retains the slots, their ordering and the state of the random generator. No inverse or field update error from the preliminary sweep is used directly after this point. A changed configuration or generator position can persist. The reset itself uses floating-point inversion. Tests every 12 subsequent sweeps check the preceding accumulated residual at those instants. They give no bound between checks or on errors in the freshly computed inverse. [Analysis](../h9vmc/analyze.py) excludes the next 768 sweeps. It uses 1,920 production sweeps, of which 80 supply off-diagonal measurements.

**Conditional statement.** Suppose the post-reset configuration belongs to the nonzero support, all later updates and measurements are exact and all later random draws are independent with the required laws. The preliminary sweep can then be absorbed into an arbitrary initial distribution $\nu$ on that support. In the ideal independent stream, consuming a variable number of draws in the preliminary sweep poses no problem. Condition on each possible stopping index and its past. The unused tail has the original product law. This argument does not prove independence for a fixed pseudorandom stream. The integer test establishes the support condition for the replayed configurations only.

The [connectivity argument](../vmcaudit/CONNECTIVITY.md) makes the exact sweep kernel $P$ finite, irreducible and aperiodic for the verified tables. Symmetry of each proposal and Metropolis acceptance preserve $\pi$ at every substep. The composition preserves $\pi$ and converges from every such $\nu$. For an exact one-configuration observable $f$ the expected error of the production average obeys
$$
 \left|\frac{1}{1920}\sum_{j=1}^{1920}\nu P^{768+j}f-\pi f\right|
 \le \frac{\max f-\min f}{1920}
 \sum_{j=1}^{1920}\|\nu P^{768+j}-\pi\|_{\rm TV}.
$$
This follows by centering and scaling the range to $[0,1]$. Neither the distances nor a useful range bound for the local energy follows from the residuals.

For example, take a square Cauchy matrix $F_{ij}=1/(i+j+1)$ with indices starting at zero. Every square minor is nonzero by the Cauchy determinant formula. Choose configurations $A,B$ that differ by more than a single allowed proposal. Set $J(x)=\tfrac12\log w(x)-\log|\det F_{U,D}|$ with $w(A)=w(B)=1$ and $w(x)=\epsilon$ elsewhere. This finite log weight illustrates the general connectivity theorem. It need not belong to the fitted family. From $A$ the probability of any exit in $m$ attempts is at most $m\epsilon$, since each legal exit has acceptance $\epsilon$ until the first departure. For any fixed budget the expected average of the indicator of $A$ can thus approach one while its equilibrium expectation tends to one half. Even exact resets and perfect connectivity cannot justify a specified burn length alone.

## Quantitative scope of reuse

From [run 0](../h9vmc/results/pure0.json) and [run 1](../h9vmc/results/pure1.json), take the three within-arm energy differences in Uniform and Release separately. The smallest absolute difference among the twelve is $0.002526764188049313$ for Uniform Coex minus Stripe in run 0. Shifting every endpoint mean by at most $\delta$ changes each difference by at most $2\delta$. All twelve signs therefore survive arbitrary shifts of at most $0.001263$ per site. Holding the recorded errors $s$ fixed, the minimum of $(|\Delta|-3s)/2$ is approximately $0.0005126734$. Even the descriptive three-error margins survive shifts of at most $0.000512$.

These are tolerances on the reported means. No upper bound on actual bias or statistical error is inferred. The saved records support the empirical checkpoint comparison with the disclosed diagnostic, without dropping any chain. Turning the observed ordering into a certified equilibrium ranking would require additional control of mixing, numerical updates and statistical fluctuations.
