# Condensation and its observation time for irreversible merger and evaporation

I use the constant-rate aggregation and monomer evaporation kinetics of [Krapivsky and Redner](https://arxiv.org/pdf/cond-mat/9509129). Their rate equations already distinguish a finite-cluster sector and a growing sector. The issue here is what actually happens to the **largest** aggregate in a finite stochastic system as both area and observation time increase. The proof below uses neither a deterministic closure for second moments nor an equilibrium distribution formula.

[Theurkauff et al.](https://arxiv.org/abs/1202.6264) report dynamic clusters. [Ginot et al.](https://doi.org/10.1038/s41467-017-02625-7) use measured merger and fragmentation rates. [Pohl and Stark](https://arxiv.org/abs/1403.4063) study translational and rotational phoresis. [Qingyun Qian, #15483](https://github.com/OpenRSI-Foundation/physics-commons/issues/15483) gives an area test and a transition under a reversible ratio law in the [fixed note](https://github.com/QingyunQian/OpenProblemHunter/tree/2d53e06aa7622a44bb42504d0a8c4e0d174dc0ec/problems/soft-matter/PC-015216-cluster-rate-boundary). Here a merger of two nonsingletons has **no** one-step reverse. The model also differs from lattice chipping to an occupied or empty neighbour as in [Rajesh and Majumdar](https://arxiv.org/abs/cond-mat/0009110).

## Finite system and conclusion

Choose fixed units for area and time. Partition $N$ swimmers into clusters of integer sizes $k_i$. Each unordered pair of clusters merges at rate $K/A$ for area $A$. Each size $k\ge2$ sheds one monomer at total rate $f$, producing sizes $1,k-1$ even for $k=2$. The new monomer is a separate cluster. Both constants are positive. This finite chain on integer partitions is irreducible by repeated shedding and merging. There is no assumption that the experimental kernels are constant.

Let $\rho=N/A\to r>0$ and $a=f/K$. Write $L_1\ge L_2$ for the two largest sizes, padding by zero. Then
$$
 \frac{L_1}{N}\ \longrightarrow\ (1-a/r)_+,\qquad
 \frac{L_2}{N}\ \longrightarrow\ 0                                      \tag{1}
$$
in probability in either experiment:

1. Sample the invariant distribution.
2. Start in **any** partition and observe at a uniform independent time in an interval of length $T$ with $T/A\to\infty$. Equivalently the fraction of that interval outside any fixed tolerance tends to zero in probability.

From isolated swimmers and $T=o(A)$, even the largest fraction **ever seen** by time $T$ vanishes in probability, including above threshold. This distinguishes an observation-time obstruction from the density threshold. At critical density (1) asserts absence of a macroscopic cluster, without ruling out mesoscopic ones. No fixed-time limiting law at $T=cA$ is claimed.

## Three generator identities

Put $S_j=\sum_i k_i^j$, $X=S_2/A^2$, $M=S_0/A$ and $b=K/(2f)=1/(2a)$. For the generator $\mathcal L$,
$$
 \mathcal L S_2=K(N^2-S_2)/A-2f(N-AM),
 \quad
 \mathcal L S_3=3K(NS_2-S_3)/A-3f(S_2-N).                             \tag{2}
$$
These follow from the pair increments $2ij$ and $3ij(i+j)$ and the single-emission decrements $2(k-1)$ and $3k(k-1)$. The first identity stopped at first passage of $\epsilon N$ gives, for isolated initial swimmers,
$$
 \Pr\{\sup_{t\le T}L_1(t)\ge\epsilon N\}
 \le \epsilon^{-2}(1/N+KT/A).
$$

For $0<z<1$ use $h_k=(1-z^k)/(1-z)$, $Y=A^{-1}\sum_i h_{k_i}$ and $W=A^{-2}\sum_i h_{k_i}^2$. The merger increment in the sum is $-(1-z)h_i h_j$ and the emission increment is $(1-z)(h_k-1)/z$. Consequently
$$
 \mathcal L Y=\frac{f(1-z)}{z}\,[Y-M-bz(Y^2-W)],\qquad
 W\le \frac{\rho}{A(1-z)} .                                                \tag{3}
$$
In particular the diagonal exclusion in the pair count is retained.

Denote expectation in either experiment by a bar, taking $1/T=0$ for the stationary case. The time-averaged generator is an endpoint difference divided by $T$. From (2), uniformly at bounded densities,
$$
 \overline M=\rho-b\rho^2+b\overline X+O(A/T),\qquad
 \frac{\overline{S_3}}{A^3}=(\rho-a)\overline X +a\rho/A +O(A/T).           \tag{4}
$$
Since $S_2^2\le N S_3$, if $r\le a$ this forces $\overline X\to0$ and proves (1). At stationarity and $\rho<a$ it even gives $\overline{S_2}/N\le a/(a-\rho)$ by positivity of $S_3$.

## Critical comparison and formation of a unique giant

Suppose $r>a$. The cluster **count** can be coupled monotonically in total mass. Use a smaller system of $\lfloor aA\rfloor$ swimmers at the same $A$, initially deleting swimmers in any manner. Each surviving small cluster is matched to a distinct large-system cluster of at least its size. Merge matched pairs synchronously. A merger involving an unmatched cluster occurs only in the larger system and preserves the matching. Shed synchronously in matched pairs if both sizes are at least two, matching the two residuals and the two emitted singletons. If just the larger sheds, match the smaller singleton to its residual and leave the new singleton unmatched. Unmatched clusters shed freely. Every marginal rate is correct, including at size two. This proves the comparison for all times and hence in stationarity by finite-chain convergence.

Use the first identity of (4) in the smaller system and drop its nonnegative term. Since $u-bu^2$ is maximized at $a$, we obtain
$$
 \overline M\ge 1/(4b)-O(A^{-2}+A/T).
$$
Averaging (3) and completing the square gives
$$
 bz\,\overline{(Y-1/(2bz))^2}
 =1/(4bz)-\overline M + bz\,\overline W+O(1/(T(1-z))).
$$
Taking $z=1-A^{-1/2}$ for large $A$, the right side is $O(A^{-1/2}+A/T)$. In particular $Y\to a$ in mean square and $\overline M\to 1/(4b)$. By (4), $\overline X\to(r-a)^2$.

For clarity this last expectation alone would not justify a single condensate. Put $u_i=(k_i-h_{k_i})/A\ge0$ and $R=\sum u_i=\rho-Y$. Then
$$
 0\le X-\sum_i u_i^2\le 2\rho/\sqrt A,\qquad
 0\le R(R-\max_i u_i)\le R^2-\sum_i u_i^2 .
$$
The last right side tends to zero in expectation because $R\to r-a>0$ in mean square. Thus the largest $u_i$ takes all the excess and all others vanish uniformly in probability. Since $h_k/A\le A^{-1/2}$, this proves (1). The time-fraction assertion follows by Markov's inequality applied to the bad-time fraction.

## A boundary check beyond constant rates

If merger rates are only bounded above by $K/A$ and shedding from a cluster of size $k$ occurs at rate at least $f k^\alpha$, $\alpha>0$, the same second-moment drift at stationarity gives
$$
 \mathbb E\sum_{k_i\ge2} k_i^{1+\alpha}\le K N^2/(fA).
$$
Indeed $2(k-1)\ge k$ for $k\ge2$. A macroscopic cluster then has probability $O(A^{-\alpha})$ at fixed density. Additional splitting events are harmless for this upper bound. This demonstrates the sensitivity to large-cluster escape rates. A perimeter emission law with bounded merger kernel gives a different prediction from constant emission.

An application should estimate the unordered-pair hazard times area, the total monomer emission hazard per cluster and the fraction of splits with two nonsingleton daughters, checking their size dependence as the area increases. The rate criterion does not identify these hazards from propulsion speed or fuel level, and it omits spatial capture, density gradients and multi-particle encounters. The time-average result makes no claim of a total-variation mixing time.


## Using measured monomer rates without assuming the other events away

The [decision on #15483](https://github.com/OpenRSI-Foundation/physics-commons/issues/15483#issuecomment-8234791703) points to the different rates measured by [Ginot et al., Eqs. (5)–(6)](https://doi.org/10.1038/s41467-017-02625-7). The fitted addition and emission hazards at size $k$ vary as $\kappa_A\sqrt{k-2}$ and $\kappa_F\sqrt k$, respectively. The rate fit has limited size coverage. Their kinetic definition excludes dimers. These facts matter: neither the constant-kernel law above nor the bounded-merger corollary follows directly from this fit. Here is a separate flux test for that convention, allowing unmodelled events and even finite observation time.

Write $C_k$ for the count of size $k$ and $U_k=\sum_{j\ge k} C_j$. On the observation window let $P_k,D_k$ be the expected number per unit time of monomer additions to size $k$ and emissions from size $k$ respectively. For $k\ge4$ let $J_k$ be the **net** rate of all remaining changes in $U_k$, counting each change with its signed multiplicity. This is a statistic of a labelled event record. For instance merging two clusters both above threshold contributes minus one, while merging two smaller clusters across it contributes plus one. Stationary expectations or time averages satisfy
$$
 D_k=P_{k-1}+J_k-e_k,\qquad e_k=(\mathbb E U_k(T)-\mathbb E U_k(0))/T .
$$
For stationarity set $e_k=0$. This bookkeeping identity also holds pathwise with empirical averages instead of expectations. It does not assume that mass alone is Markovian.

Suppose **on the range to be tested** that $P_j\le\kappa_A\sqrt{j-2}\,\overline C_j$ and $D_k\ge\kappa_F\sqrt k\,\overline C_k$, with $\kappa=\kappa_A/\kappa_F<1$. These may be one-sided envelopes, not best fits. For $y_k=\sqrt k\,\overline C_k$,
$$
 y_k\le\kappa\sqrt{\frac{k-3}{k-1}}y_{k-1}+\frac{(J_k-e_k)_+}{\kappa_F}.
$$
With exact fitted rates and zero remainder this gives the known Eq. (6) by multiplying the factors. With arbitrary other events, iterate the weaker factor $\kappa$ starting at $3\le m<s$ through $N$ and sum to obtain
$$
 \overline{\Pr(L_1\ge s)}\le\overline U_s\le
 \frac{1}{(1-\kappa)\sqrt s}
 \left[\frac{N\kappa^{s-m}}{\sqrt m}+
 \frac{\sum_{k=m+1}^N(J_k)_++(N/T)\log(N/m)}{\kappa_F}\right].             \tag{5}
$$
Indeed $y_m\le N/\sqrt m$, $|e_k|\le N/(kT)$ and $\sum_{k>m}^N 1/k\le\log(N/m)$. The leftmost quantity is the probability at a uniform observation time, or the fraction of frames in a continuous empirical record. Rates and endpoint terms must be calculated with consistent time weights.

Thus for $s=\lceil\epsilon N\rceil$, $m=\lfloor s/2\rfloor$, fixed subunit ratio and fixed positive emission prefactor, an order-one persistent probability requires **at least order $\sqrt N$ summed positive net threshold flux** from nonmonomer events if $T/\sqrt N\to\infty$. Conversely a smaller flux for every fixed positive $\epsilon$ rules out a stationary giant. It is enough to bound the summed *positive contributions* before cancellations. In particular a single extensive jump can cross order $N$ thresholds, so its small event count can be misleading. The test uses no closure for the merger rates. If the envelopes fail, excess addition or missing emission relative to them can instead be added to the numerator as explicit positive rate errors per threshold.

This yields a size-dependent diagnostic for records that extend the experimental range. I have not fitted new rates or verified a large-cluster extrapolation for the Au–Pt sample. The two tests concern distinct kinetic assumptions and do not locate a fuel threshold.

## Research record

[PC-15216](https://openrsi.foundation/openrsi-physics/commons/p/PC-015216/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Exact fractions test all three generator identities on every partition through 18 particles. NumPy computes the finite invariant distribution, the mean largest fraction and the monotonicity of the expected count. The fitted shape recurrence and threshold bound are checked with synthetic counts and illustrative rate ratios.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
