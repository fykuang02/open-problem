# Two cavity-variance peaks already in a dilute additive hard-disk mixture

This is a quantitative control for PC-3315. It concerns **total** variance over both pinned environments and thermal draws. Geometric information carried by the wall and the fixed inside count can produce maxima even for noninteracting particles. I give finite bounds that preserve both maxima after turning on the hard cores. These are explicit observables, not claimed to coincide with the coarse graining in published figures.

[Yaida et al.](https://arxiv.org/abs/1511.03573) motivate simultaneous positional and orientational probes. As emphasized by [Xiao Huang, #14557](https://github.com/OpenRSI-Foundation/physics-commons/issues/14557), [Berthier et al.](https://arxiv.org/abs/1805.09035) distinguish the soft, nonadditive case from the hard-disk measurements in Appendix F.5. I do not take hexatic saturation in additive hard disks as an input.

## Protocol and result

Use a periodic square of area $V$ with one tagged disk at the origin and $M\ge10000$ mobile disks. Take $M$ odd and equal numbers in the **whole** sample of diameters $1\pm\Delta$, $0\le\Delta\le0.30$. Contacts are additive. The relative standard deviation is exactly $\Delta$. Either tag species works. Put
$$
 \rho=M/V,\quad a=1+\Delta,\quad \eta=\rho\pi a^2,\quad x=\rho\pi R^2.
$$
Pin all centers outside radius $R$ and the tag. Keep the set of interior labels, so its count and composition are fixed for the pair of independent cavity draws. Equivalently use an equilibrium draw and resample the inside conditional on its exterior and labels.

* Orientational probe. Let $Z$ be the phase (unit complex number) of the sum of $e^{6i\theta_j}$ over the **six nearest mobile centers** to the tag, including any frozen neighbors. Ties and zero resultant have zero probability. Use $q_6=\Re(Z_1\bar Z_2)$.
* Positional probe. Put $u=\log(3/2)$. Let $q_0$ be the product of two binary indicators that the concentric disk of area $u/\rho$ has no mobile center. This measures shared local free space. Its resolution is fixed in mean-spacing units.

For $0<\eta\le10^{-8}$, uniformly in $\Delta$ including $0.23$, the following strict comparisons hold:
$$
 \operatorname{Var}(q_6)|_{x=10}>0.50012,\qquad
 \operatorname{Var}(q_6)|_{x=32}<0.50001,\qquad
 \operatorname{Var}(q_6)|_{x=0}=0;
$$
$$
 \operatorname{Var}(q_0)|_{x=u^2/\log(9/8)}>0.2499,\qquad
 \max_{x\in\{u,32\}}\operatorname{Var}(q_0)<0.248 .
$$
Thus both curves have interior maxima on the displayed intervals. The peak positions need not coincide. Expectations are continuous in radius: for almost every initial configuration the interior label set is locally constant at a given deterministic radius, and the conditional resampling integral and its positive normalization vary continuously there by dominated convergence. The bounds are deliberately dilute and give no prediction at glass densities.

## The independent reference

First turn off exclusion but keep all other rules. For $x\ge u$ the count $n$ inside is binomial with parameters $M,x/M$. Conditional on $n$ the joint void probability averaged over environments is
$$
 p(x)=\mathbb E (1-u/x)^{2n}=(1-(2u-u^2/x)/M)^M.
$$
The variance is $p(1-p)$. For $0\le d\le1$ one has
$e^{-d-d^2/[2(M-d)]}\le(1-d/M)^M\le e^{-d}$.
This gives the positional comparison with room for the errors below. At fixed $x$ the large-sample mean overlap is $e^{-2u+u^2/x}$, so even the approach to the independent baseline has a $1/R^2$ tail due to conditioning on number.

For the six nearest bonds, precisely $m=(6-n)_+$ angles are shared. In the ideal gas directions ordered by radius are independent uniform **within the inscribed disk**. For the torus, apply this argument on the event that at least six are in that disk, whose complement has probability at most $\sum_{j=0}^5\binom Mj (\pi/4)^j(1-\pi/4)^{M-j}<10^{-12}$ for the stated sizes. On the complement replace the needed angles by independent uniform ones with the same sharing rule. All results for this ideal angular calculation incur at most the indicated probability in total variation.

Let $A$ and $B$ be the expectations of $|\mathbb E(Z\mid\mathrm{shared})|^2$ and $|\mathbb E(Z^2\mid\mathrm{shared})|^2$ including the count in the conditioning. Independence of the remaining angles gives
$$
 \operatorname{Var}(q_6)=1/2+B/2-A^2.
$$
At fixed $m$ the first squared norm averaged over shared angles is at most $m/6$. Indeed decompose the symmetric zero-mean function of six independent phases into orthogonal subset terms by multiplying the commuting one-variable averaging projections and their complements. Conditioning retains just subsets of shared indices. Each degree $j\ge1$ keeps fraction $\binom mj/\binom6j\le m/6$ of its variance, and the total norm squared is one.

For a lower bound on $B$ write $S$ for the sum of the shared phases and $U$ the independent sum of the remaining $6-m$. At fixed lengths, angular averaging of $(S+U)/(\bar S+\bar U)$ gives
$$
 e^{2i\arg S}\,(1-|U|^2/|S|^2)_+.
$$
This follows by expanding the reciprocal around the larger radius, or by one contour integral. For $m\ge1$ put $X=|S|^2$ and let $g(X)$ be the conditional average of the positive part. For $j\ge1$, Cauchy–Schwarz gives
$$
 \mathbb E g(X)^2\ \ge\
 \frac{(\mathbb E X^j-(6-m)\mathbb E X^{j-1})_+^2}{\mathbb E X^{2j}}.
$$
Here $\mathbb E X^j=\sum_{k_1+\cdots+k_m=j}(j!/\prod k_i!)^2$ by independent angular integration. At $m=6,5,4,3$ use respectively the exact value 1, $j=1,1,2$, giving lower bounds $1,16/45,1/7,4/71$.

For $0\le n\le5$ the binomial mass divided by $e^{-x}x^n/n!$ lies between
$(1-10/M)e^{-x^2/[2(M-x)]}$ and $e^{5x/M}$ by the previous log estimate and the falling factorial. Thus at $x=10$,
$$
 A\le e^{50/M}e^{-10}\sum_{j=0}^5 (1-j/6)10^j/j!<0.01843,
$$
$$
 B\ge (1-10/M)e^{-50/(M-10)} e^{-10}
 \left(1+\frac{160}{45}+\frac{50}7+\frac{1000}{6}\frac4{71}\right)>0.000951 .
$$
At $x=32$, $B$ is at most the probability of fewer than six inside, below $5\cdot10^{-9}$. These estimates already imply a strict overshoot of the bulk value in the ideal calculation.

## Uniform error when the disks interact

The following bound is local, so it does not pay for exclusions in the entire sample. Observe the initial configuration inside the disk $D$ of scaled area $X_0=32$. Given all the other particles, any one center is uniform outside forbidden regions of total area at most $\eta V$. Its density is bounded by $1/[V(1-\eta)]$, and the same bound to power $j$ applies to any joint $j$-label density by successive conditioning.

Couple a new independent uniform location to a conditional allowed location by redrawing if forbidden. The probability of a discrepancy inside $D$ is at most the forbidden area inside $D$ divided by $V$, plus $\eta |D|/[V(1-\eta)]$. In expectation the first part is at most $\pi a^2/V+\eta |D|/[V(1-\eta)]$ by the fixed tag and the one-label density bound. Replacing coordinates one by one in the marginal distribution on $D$ costs at most the sum of these errors: in each comparison take a prefix of true coordinates and an independent suffix, and average the conditional estimate over unobserved true coordinates. Total variation cost is at most
$$
 \eta+2X_0\eta/(1-\eta).
$$

For the second draw, first replace the true resampling kernel by independent uniform positions in the cavity, only for the original inside labels. The true law is the latter conditioned on legality. At fixed initial sample its total variation cost is at most the probability of any violation, bounded by
$$
 \frac{\pi a^2}{\pi R^2} n n_+,
$$
where $n_+$ counts all mobile centers originally within $R+a$. For each redrawn particle there are at most $n_+-1$ relevant other centers and one tag. The one- and two-label estimates bound the expectation of this cost by
$$
 \eta\left((1-\eta)^{-1}+\frac{(\sqrt{x}+\sqrt\eta)^2}{(1-\eta)^2}\right).
$$
At $x=0$ no redraw is needed. After this replacement the sampled probes depend only on the first restriction to $D$ and fresh draws, provided at least six centers lie in $D$. This count stays unchanged in the redraw. Assign any common default on failure. The ideal probability of failure is below $5\cdot10^{-9}$ and the actual one differs by at most the first variation bound. Combining both bounds (including the two default errors) costs less than $1.7\cdot10^{-6}$ for $\eta\le10^{-8}$. For $|q|\le1$ a total variation error $d$ changes the variance by at most $5d$ since the second moment changes by at most $d$ and the squared mean by at most $4d$. This proves the comparisons.

The result isolates a possible source of finite-radius peaks, not a bulk ordering transition. A wall-aware analysis can separately report the variance at fixed interior count and the contribution from count fluctuations. Density-dependent neighbor selection, Voronoi probes, angular amplitude fluctuations, and the actual relation between $\xi_6$ and PTS lengths in a dense homogeneous mixture require further work.

## Research record

[PC-3315](https://openrsi.foundation/openrsi-physics/commons/p/PC-003315/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Computes shared-phase moments with integers, checks rational lower bounds, and evaluates conservative error envelopes at both peaks and the comparison radii.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
