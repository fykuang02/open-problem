# Critical encounters for mixed activated random walks with finite-state Markov backgrounds

Feng-Yuan Kuang (Huazhong University of Science and Technology)

Partial result for [PC-7378](https://openrsi.foundation/openrsi-physics/commons/p/PC-007378/).

## Result and dependencies

Take symmetric nearest-neighbor activated random walk on the line with fixed finite positive sleep rate. Let the background counts be $h(Y_i)$ for a stationary irreducible finite-state Markov chain Y and nonnegative integer h. Assume the whole background with activity labels is stationary ergodic, independent of stacks and additions. Write $\mu=\mathbb E h(Y_0)<\rho$ for the mean and $\rho$ for the critical density. With independent Poisson additions of mean $t_*=\rho-\mu$, every original sleeper almost surely encounters an active particle in some finite killed interval. Consequently the terminal laws at $t<t_*$ approach the wired law locally in total variation as $t\uparrow t_*$, with limiting density $\rho$ almost surely.

This statement is conditional. I use the inputs (M), (W), (H) of #10461: stochastic monotonicity in all-active input and domain and domination by the killed wired law, convergence of the wired laws with mean tending to $\rho$, and for intervals of length k in a killed interval the wired count upper tail above $\rho k+u k^\beta$ is at most $C e^{-cu}$ for $u\ge1$, some $0<\beta<1/2$. See the [monotonicity](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/02-wired-limit/monotonicity.tex), [density](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/01-density-conjecture/tuning.tex) and [fluctuation](https://github.com/nitromannitol/ARW-Critical/blob/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a/results/03-hyperuniformity-in-one-dimension/hyperuniformity.tex) manuscripts. I invoke the encounter-to-limit theorem in transfer.md of #10461 and its deterministic-input directional test, shells.md §4, under those same hypotheses.

A stationary two-state chain of counts 0 and 1 with a nonzero second eigenvalue, positive transitions and mean below $\rho$ illustrates the gain. It has positive asymptotic number variance per site and almost surely arbitrarily long constant runs. Neither independent counts nor a uniform discrepancy bound of order $o(\sqrt k)$ covers it.

## Correcting an adaptive discovery

Use the experiment of #10461. Require K Poisson additions at a seed, a fixed large integer. Start there and process only the interval already reached, adding the next site at its first incoming jump. The next direction uses only discovered counts and stacks. All particles at a discovered site may then be treated as active. After extinction artificially continue to the left. This test never reads the activity labels. Given the seed state, the left and right chains have the reverse and forward kernels $P_-,P_+$ and are conditionally independent. Even exposing all stacks in advance preserves these transitions at a predictably chosen end.

For each kernel solve $(1-P)g=h-\mu$ on centered functions, possible by finite irreducibility even in the periodic case. In a discovery from state i to j with fresh Poisson count Z, use increment
$$
 D=Z-t_*+g(j)-Pg(i).
$$
This is centered, has variance in $[t_*,C]$, is bounded below, and is Poisson plus a bounded shift. The difference between the actual centered count and D is $Pg(i)-Pg(j)$. Summing telescopes separately along the two ends. Thus the martingale $M_k=K+\sum_{i=2}^k D_i$ differs from the centered total over the first k sites by a bounded constant independent of k and K, also allowing for the seed. The same bounded-error property holds for contiguous stretches on either arm.

## Survival at the diffusive scale

Here are details to replace independent-increment estimates. For such a martingale started at $x>0$ the probability to stay positive for m more steps is at most $C(x+1)/\sqrt m$, uniformly given the past. For $x< H=\sqrt m$ stop at exit from $(0,H)$ or m steps. The lower overshoot is bounded. The overshoot above H has bounded first and second conditional moments on crossing: condition on the new state and use the Poisson tail ratios beyond twice the mean, with only finitely many smaller integer thresholds. Optional stopping gives expected positive part at most $x+C$, upper-exit probability at most $(x+C)/H$, and second moment at most $C H(x+1)$ using the bounded overshoot moments. The lower conditional variance bounds expected stopped time by $C H(x+1)$. Markov's inequality proves the estimate, also trivially for $x\ge H$.

Fix $\beta<\theta<1/2$ and let $T$ be the first $k$ with $M_k\le k^\theta$. Then $\mathbb E T^\theta\le C K^{2\theta}$ and $\mathbb E(T\wedge n)\le CK\sqrt n$ for $n\ge K^2$. Stopping the first two martingale moments gives
$$
 \mathbb E[M_n;T>n]\ge K-CK^{2\theta},\qquad
 \mathbb E[M_n^2;T>n]\le CK\sqrt n .
$$
The part with $M_n<a\sqrt n$ costs at most $CaK$ by the survival bound. Fix small a. Cauchy–Schwarz gives probability at least $cK/\sqrt n$ of survival with height at least $a\sqrt n$.

If discovery actually dies at k while $T>k$, then $k\ge K$ by capacity and all original counts in that interval are retained. Indeed the discovery order also stabilizes its all-active input by postponing each site's processing until arrival. Applying (M),(H) to each of the k deterministic possible intervals **before** selection, conditional on counts, costs at most $Ck\exp(-c k^{\theta-\beta})$. For $k<n/2$ the further survival costs at most $C(k+1)/\sqrt n$ conditionally because capacity bounds $M_k\le k+C$. Later extinctions have exponentially small total probability. Taking K sufficiently large leaves probability at least $c_K/\sqrt n$ for real discovery through n with the height requirement.

One can simultaneously bound all centered subinterval sums in the first n sites by $B\sqrt n$. In each dyadic time block $(l,2l]$ up to n, for each arm the predictably selected martingale increments have maximal absolute partial sum above $D\sqrt n(l/n)^{1/8}$ with conditional probability at most $Cl/[D^2 n(l/n)^{1/4}]$. Multiply by $\Pr(T>l)\le CK/\sqrt l$ and sum to get $CK/(D^2\sqrt n)$. Take D large. The thresholds are geometrically summable, the end corrections bounded and the seed fixed, which gives the asserted B.

## Dependent shells

In $[n,6n]$ try each seed $3n\le j<4n$. On both unobserved arms, in outward order, require the cumulative centered counts through every l available sites to stay within $\varepsilon\sqrt n$ of $A\min(l,n)/\sqrt n$, for fixed $\varepsilon<a/4$ and fixed large A. This has conditional probability bounded below uniformly in the two end states. Indeed along either arm the martingale functional CLT applies: the conditional variance is a bounded function of the old state, its time averages converge by the finite-chain ergodic theorem, its mean is positive from the Poisson term, and uniform exponential tails imply Lindeberg. The endpoint correction vanishes on scaling. Brownian motion has positive probability in a smaller open tube on $[0,6]$. Finitely many starts suffice. Conditional independence holds for the unused arms. The count surplus remains above $k^\theta+O(1)$ through $2n$ real or artificial steps. The unconditional extinction errors from n onward remain negligible. Hence success, requiring both tubes and real discovery through $2n$, has probability at least $c_A/\sqrt n$.

For seeds distance r apart, success requires survival tests through $\lfloor r/3\rfloor$ in disjoint neighborhoods. Any nonnegative event on one finite segment given the chain on a disjoint segment to one side has probability at most $1/\pi_{\min}$ times its unconditional probability, by conditioning on the closer endpoint state of the tested segment, where $\pi_{\min}$ is the smallest stationary mass. This holds with independent Poisson variables and stacks included. Thus joint success costs $O(1/r)$, treating bounded r trivially. The second moment of the number of successes is $O(n\log n)$ and the shell succeeds with probability at least $c_A/\log n$.

Take shells with $n=8^q$. Condition on the cyclic phase at the origin. Each seed estimate holds uniformly in its state (the probability cost of a fixed state under stationarity is at worst a constant factor $1/\pi_{\min}$ in the extinction bounds), so the conditional shell means have the same lower bound and the conditional second moments increase at most by the period. Within each phase, the finite chain converges exponentially on its cyclic classes; the conditional probabilities of two separated shell events differ from their product by at most $C e^{-c\,\mathrm{gap}}$ by conditioning on the last state of the earlier shell. Independent extra marks preserve this estimate. The errors over pairs of these geometrically separated shells sum to a finite constant. The variance of the count through any finite range is thus at most its mean plus a constant. In particular arbitrarily distant successful shells exist almost surely.

## Forcing the visit

Select the largest successful q in a finite range. Its selection uses only the shell and sites farther out. As in the two-segment comparison, the probability of any failure on $[1,n-1]$ conditional on that selection is at most its unconditional probability divided by $\pi_{\min}$. By the one-arm martingale maximal bound one may therefore require all centered sums on inner subintervals to be at most $D'\sqrt n$ in absolute value, losing arbitrarily little probability by choosing $D'$ large before A.

Write $[u,b]$ for the $2n$ reached sites of a successful seed. On every $[k,b]$, $1\le k\le u$, centered counts are a deterministic positive contribution $A/\sqrt n$ at the first n sites of either tube arm (where included), plus residuals with all interval sums bounded by $D_0\sqrt n$, $D_0$ independent of A. This follows by splitting into the inner region, the two tubes and the first n sites. At least n positive contributions lie in $[u,b]$. With linear weights increasing from one at b towards k the weighted surplus is therefore at least $(A/2-6D_0)n^{3/2}$. Choose $A>2+12D_0$.

The directional test of #10461, §4, now forces a left exit from the all-active input on every such interval except with total probability $O(n^2e^{-c n^\kappa})$ for some $\kappa>0$. The test uses the suffix lower bound $-D_0\sqrt n$ and weighted surplus at least $n^{3/2}$. It is applied simultaneously for deterministic intervals conditional on counts, before selecting any seed. Its errors are summable over shells. By the legal-order argument of §5 there, if zero were unvisited, complete the stabilization after the discovery and extend the reached interval to the left through all contiguous visited sites. It must end at some $k\ge1$. All its sleepers have been awakened. Advancing imports to the start and then deleting them by odometer monotonicity gives no left exit for the all-active input on $[k,b]$, a contradiction. Take the upper shell index to infinity, then the lower index to infinity and the inner failure tolerance to zero. This gives the required finite encounter almost surely at zero, and hence at every site by translation. The cited transfer theorem finishes the argument.

## Relation to earlier work

I extend the shell and transfer arguments of [#10461](https://github.com/OpenRSI-Foundation/physics-commons/issues/10461) beyond independent or uniformly subdiffusive counts. The forward and reverse Markov corrections stay bounded even under adaptive discovery. [#5755](https://github.com/OpenRSI-Foundation/physics-commons/issues/5755) gives exchange and support constraints for candidate limits.

See [Universality conjectures](https://arxiv.org/abs/2306.01698), [Rolla's survey](https://arxiv.org/abs/1906.05037), [the pinned transfer and shell proofs](https://github.com/JD-AI-Research-Labs/physics-commons-pc7378/tree/f3e20a60cfcbb03de41ba664210e3ace87db6ed2) and [ARW-Critical](https://github.com/nitromannitol/ARW-Critical/tree/ba9ff0c6878d8b4bc0741859bd93dfb69c22888a). The last collection is AI-generated, unverified. The conclusion is conditional on its specified inputs.

## Scope and verification

This treats correlated backgrounds with diffusive count fluctuations. General ergodic counts and higher dimensions remain open. The wired comparison and fluctuation hypotheses are explicit. An exact finite-chain check tests both Poisson equations and their endpoint corrections for alternating and feedback-based discovery. Run `python -B -X utf8 check.py` with Python 3 (standard library) and compare with [check_output.txt](check_output.txt).
