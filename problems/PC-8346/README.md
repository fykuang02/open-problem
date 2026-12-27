# PC-8346 · Testing single-gap thermal leakage at the C3-f duration jump

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008346/) · Partial result on interpreting the fast-schedule anomaly.

The [benchmark, Eq. (3), Fig. 1 and accompanying discussion](https://journals.aps.org/prl/pdf/10.1103/PhysRevLett.134.160601#page=3) concerns a jump of the best **tested** time and a bend of the optimized median time to tolerance. I invert the measured time-to-tolerance at the long-duration side of the switch. For the 0.5% and 0.75% targets near 590 and 710 spins, the short schedule would need a median single-copy success probability below 0.00055 under the stated graphical and median assumptions. A single thermally accessible losing level in a passive bath cannot produce this from a substantially occupied successful branch. Even allowing arbitrary rates and gaps, the pre-leakage success must already be tiny and improve by at least a factor 159 between schedules in this model. This tests a restricted thermal explanation. Multilevel losses and altered subsequent dynamics remain possible.

## A finite-size rank floor for successful states

Let $D=\sum_{ij}J_{ij}Z_i Z_j$ have the stated Sidon-28 bonds and zero longitudinal fields. Energies are in the final classical units. Write $e=|E_0|$ and

$$
d=\frac{\lfloor14\varepsilon e\rfloor+1}{14}.
$$

A failure costs at least $d$ above the ground energy since all energy differences are multiples of $1/14$. Define

$$
G=1+\sum_{1\le j<N/2}
\left[\binom Nj-\left\lfloor\frac{4e}{d}\binom{N-2}{j-1}\right\rfloor\right]_+ .
$$

There are at least $2G$ successful classical configurations and at least $G$ successful terminal eigenstates **in each global spin-inversion parity sector**. Indeed flip $j$ spins of one ground configuration. Each bond changes sign in exactly $2\binom{N-2}{j-1}$ such configurations. Summing the nonnegative excess energies therefore gives $4e\binom{N-2}{j-1}$. Divide by $d$ to bound the number of failures on the shell. Count also the inverted configurations, disjoint by $j<N/2$. Each inversion pair supplies one state of each parity.

For example the single-flip shell alone ensures at least $1+N-\lfloor4/\varepsilon\rfloor$ accepted states per parity when this bound is positive. **The floor is uninformative for the jump.** The energy-independent version using $d>\varepsilon e$ guarantees only $G=1$ at 0.5% through 700 spins and at 0.75% through 500 spins. Indeed $4j(N-j)/(N(N-1))$ is smallest at $j=1$ on the counted shells and $4/N$ already exceeds these tolerances. Energy rounding can help in a particular instance but I have no instance-specific improvement here. At $N=1322$, $\varepsilon=0.005$, that gives at least 523. At fixed $0<\varepsilon<1$, the shell $j=\lfloor\varepsilon N/8\rfloor$ has at least half its states successful for all sufficiently large $N$ (use $4j(N-j)/[N(N-1)]\le\varepsilon/2$ once $j\ge1$). The protected **rank count** is thus exponential even though its fraction of the full Hilbert space need not be large.

This yields a conditional exclusion test. Suppose thermal redistribution ends at an intermediate time and subsequent evolution transports ordered levels to the corresponding terminal levels within each parity. Degenerate groups at a cutoff must be transported as a whole inside the accepted band. Redistribution entirely among the lowest $G$ states per parity then cannot change success if the remaining population and its transport are unchanged. This includes thermal exchange across the lowest gap when both endpoints lie in that band. In operator terms the pullback of the final success projector acts as identity on that subspace, so coherences to its complement cannot rescue the explanation. Real transitions need not respect this ordered-level assumption. In particular a later diabatic crossing can give different continuations to two nearly degenerate input levels.

## Late-time bounds that allow diabatic transitions

Consider the remaining schedule starting at $t_0$ with $H(t)=B(t)K(t)$, $B(t)>0$, $K(t)=D-a(t)X$, $X=\sum_i X_i$, and $a=A/B$ decreasing from $a_0$ to zero. Time units set $\hbar=1$. Work with one copy and let $f$ denote its terminal failure probability.

**Closed continuation.** If the state at $t_0$ is supported on energies of $K(t_0)$ at most $E_0+\delta$ with $\delta<d$, then

$$
f\le \min\{1,[Na_0/(d-\delta)]^2\}.
$$

Indeed $U^\dagger D U-K(t_0)=-\int_{t_0}^{t_f}\dot a\,U_t^\dagger XU_t\,dt$ has norm at most $Na_0$. Write $P$ for that initial spectral projector, $Q$ for final failure, $M=QUP$. With $D_Q,K_P$ the two restrictions, $D_QM-MK_P=Q(DU-UK(t_0))P$. The inverse of this separated-spectrum map has norm at most $1/(d-\delta)$: integrate $e^{-s(D_Q-E_0)}(\cdot)e^{s(K_P-E_0)}$ for $s\ge0$. Thus $\|M\|^2$ gives the stated probability bound. If a block-diagonal mixture instead has mass $w$ outside $P$, replace the bound $b$ by $w+(1-w)b$. This test needs no minimum instantaneous gap.

**Open continuation.** For $\dot\rho=-i[H,\rho]+\mathcal D_t(\rho)$, let $\delta_0=\operatorname{Tr}(\rho(t_0)K(t_0))-E_0$ and define the integrated positive heating in classical energy units by

$$
q_+=\int_{t_0}^{t_f}
\left[\operatorname{Tr}(K(t)\mathcal D_t(\rho(t)))\right]_+\,dt .
$$

Differentiating $\operatorname{Tr}(\rho K)$ gives the exact necessity

$$
df\le\delta_0+Na_0+q_+ .
$$

For energy-resolved population jumps, $q_+$ is bounded above by the integrated upward energy gaps in $K$ units times their jump intensities, with occupations included. Thus many transitions across a tiny gap may have little effect on this bound. It is useful late, when $Na_0$ is small enough, and can be vacuous near an early bottleneck.

## Converting these into a test of the optimizer

Use the paper's continuous repetition metric and its convention of extracting three C3 samples. For fixed size let $f_s,f_l$ be failure probabilities at tested durations $t_s<t_l$, with $\kappa=t_l/t_s$. Work with the instance medians $\widetilde f_s,\widetilde f_l$ defined by the same middle order statistic at both times. For even samples choose a fixed lower or upper median throughout. Averaging the two central values need not commute with the nonlinear runtime transformation. The per-size hardware correction is common. Since the runtime is proportional to $t/(-\log f)$, a necessary condition for the longer time to tie or win is

$$
\widetilde f_s\ \ge\ \widetilde f_l^{1/\kappa}.
$$

For independent identically distributed parallel copies, using joint failure $f^3$ gives the same criterion. It need not extend to correlated copies or integer rounding of repetitions.

In particular apply the open-continuation bound to **each short run's instance distribution** and take the median over instances:

$$
\operatorname{med}\!\left[\frac{\delta_{0,s}+Na_{0,s}+q_{+,s}}{d}\right]
\ \ge\ \widetilde f_l^{1/\kappa}.
$$

This tests heating and schedule work against an observed long-time failure statistic, without assuming the median instance has the median gap. One can substitute the closed-continuation bound under its own assumptions. A violation rules out the proposed quantitative model of the short-run losses. A pass does not single out decoherence. For weighted bootstrap medians use the same inequalities inside each resample before averaging.

## Evaluating the loss required by the fast-schedule data

Use the red C3-f points of [Muñoz-Bauza and Lidar, Fig. 1 and Eq. (3)](https://journals.aps.org/prl/pdf/10.1103/PhysRevLett.134.160601#page=3). The short duration $t_s=0.10$ microseconds appears on the branch just before the jump. I assume this candidate remains available on the long side, as in a common scan. Write $C$ for the winning median time-to-tolerance and $c=3N/(4\cdot1322)$ for the per-copy hardware factor, including both corrections on p. 3. If the three samples are charged jointly per call use $c/3$ instead. The following ceilings remain conservative. With median success denoted by $p$ and the order-statistic convention above (use the complementary order for successes), the observed win implies

$
p_s\le 1-\exp(-u t_s),\qquad
p_l=1-\exp(-u t_l),\qquad u=c\log(100)/C.
$

This uses the **winning cost** to bound the unreported short-run success at the same size. It does not identify a measured loser probability. The required ratio $p_l/p_s$ is at least $(1-e^{-ut_l})/(1-e^{-ut_s})$. This decreases with $u$ because $v/(e^v-1)$ decreases for positive $v$, and increases with $t_l$. Thus lower limits on $C,t_l$ and an upper limit on $N$ suffice.

I read the two long-side markers nearest the switch in each of the first two panels. All times below are in microseconds. The intervals for $N$ cover graphical uncertainty and are **not** a claim about all sizes inside the intervals. The cost and duration floors are deliberately rounded down. On the published page rendered at 180 dpi, the upper-panel y ticks for 1 and 100 are at about 298.5 and 251.5 pixels, so $C\simeq10^{(298.5-y)/23.5}$. The lower-panel long markers lie near 91 except for the first 0.75% point, near 55. The script lists all pixel readings.

| tolerance | $N$ band | $C$ read | $C$ floor | $t_l$ floor | $p_s$ ceiling | $p_l/p_s$ floor |
|---|---:|---:|---:|---:|---:|---:|
| 0.50% | 560–620 | 2400 | 1000 | 70 | 0.0001620 | 661 |
| 0.50% | 680–740 | 3900 | 1500 | 70 | 0.0001289 | 669 |
| 0.75% | 560–620 | 680 | 300 | 35 | 0.0005398 | 319 |
| 0.75% | 680–740 | 1100 | 400 | 70 | 0.0004833 | 594 |

These are sensitivity calculations on plotted estimates. Figure 1 reports bootstrapped quantities and the authors cannot certify duration optimality here. Interpreting a marker pair as one cost and its tested optimizer with a common median convention is an assumption. If the displayed estimates mix different winners, the ratio result needs the floors to hold jointly on the resamples in question. The short-run ceiling alone only requires the short cost to be at least the displayed floor. I assign no confidence coverage to these boxes. Even setting $c=1$ and retaining only $C\ge300$, $t_l\ge35$ gives $p_s\le0.001534$ and $p_l/p_s\ge270$.

### What a thermally active lowest gap can do

Model the gap hypothesis by an isolated pair of levels, with the lower one transported to success and the upper one to failure. For each instance let $G_t^{\rm in}$ denote success before this loss (unrelated to the rank $G$). Start that successful population in the lower level. Assume other losses are already accounted for at entry and remain failures, with no subsequent change in which endpoint succeeds. Permit arbitrary schedule-dependent upward and downward rates obeying instantaneous detailed balance, $k_\uparrow/k_\downarrow=\exp(-\beta\Delta)$ with $\beta,\Delta\ge0$. This is a weak-coupling population model of a passive thermal bath. It explicitly includes the worst case of a gap much smaller than temperature. The excitation probability out of a lower-level start satisfies

$
\dot x=k_\uparrow(1-x)-k_\downarrow x,\qquad x(0)=0.
$

At $x=1/2$ the derivative is nonpositive, so $0\le x\le1/2$. This bound is uniform in the unknown temperature, gap, coupling and dwell time. No numerical lifetime or minimum gap needs to be guessed. Counting the excited level as a failure gives the largest damage for this pair. Assigning both levels to success removes that loss entirely.

For each instance the final success is between $G_t^{\rm in}/2$ and $G_t^{\rm in}$. These inequalities survive the median even when the median instance changes. Consequently the four inferred ceilings on median pre-leakage short success are respectively 0.000324, 0.000258, 0.001080 and 0.000967. The ratios of median pre-leakage success at long and short duration must be at least half the last column, hence **at least 159** even for the weakest of the four boxes. With the stress test $c=1$ the minimum factor remains 135. Thus changing the occupancy of one thermal gap alone at otherwise fixed incoming success cannot produce these costs and the switch. The combined thermal plus diabatic proposal requires a very large schedule effect outside that single pair. The data permit it, as well as many accessible leaking levels, coherent population transfer, correlated device errors or later diabatic changes of the accepted state. They do not identify the cause or verify the size dependence of the gap.

[Figure arithmetic and model thresholds](kink.py) · [Output](kink_output.txt). Run `python -B -I kink.py`.

Finally, if one interpolates fixed-time log median costs smoothly in log size, the cost optimized over a finite grid is their lower envelope. At an isolated switch from the short to the long branch, the derivative jump is nonpositive, because long minus short changes from positive to negative. Thus a downward bend and a duration jump can have a common origin in optimization alone. An upward derivative jump requires additional structure beyond switching smooth branches. Finite size points alone are not derivatives.

[Related spin-glass dynamical measurements](https://arxiv.org/abs/2207.13800) motivate testing thermal crossover, and direct gap and population measurements would test mechanisms beyond the restricted pair model. Run `python -I -B -X utf8 check.py` for [checks](check_output.txt) on small synthetic degree-five Sidon systems. These are algebraic and propagation checks, not hardware samples.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
