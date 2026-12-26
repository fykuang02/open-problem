# PC-15430 · Which crossing is being scaled in the random-field chain?

**Partial result.** For the literal first passage of the averaged connected nearest-neighbor curve in the [question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015430/) there can be a short-time crossing which is unrelated to approach from a late-time tail. I derive a sufficient condition and its size scaling. In an exact-diagonalization experiment this crossing occurs before time 0.8 for all twenty size–disorder pairs. The spin autocorrelation behaves very differently. Its finite-size fits and censoring are reported below. Neither a transition field nor a thermodynamic growth exponent is estimated here.

[Original study, Eqs. (1), (6) and (7), Figs. 2 and 3](https://arxiv.org/pdf/2102.11882). The calculations below use Pauli signs $Z_i=2S_i^z$ and
$$
 I(t)=L^{-1}\sum_i z_i\langle Z_i(t)\rangle,\qquad
 C(t)=L^{-1}\sum_i[\langle Z_i Z_{i+1}\rangle_t-
                         \langle Z_i\rangle_t\langle Z_{i+1}\rangle_t].
$$
Here $z$ is the initial product string. The Hamiltonian uses actual spin operators with exchange one on a periodic even chain of length $L\ge4$ and longitudinal fields uniform on $[-W,W]$. I take the connected subtraction **within each evolving pure state**, average over starts and fields, and cross the mean of the same observable. A crossing selected on a later return branch is a different statistic. This study does not establish which root was selected by any other implementation.

## A uniform early-root theorem

Write $p_L$ for the mean initial fraction of unequal neighboring signs and $\bar C_L$ for the averaged time mean. At bounded $W$,
$$
 C_{\rm av}(t)=-p_L t^2+O_W(t^4),\qquad C'_{\rm av}(t)=-2p_L t+O_W(t^3) .   \tag{1}
$$
The constants are independent of volume and sampling law. Indeed the covariance equals the expectation of the product of the two changes from the initial signs, minus the product of their expectations. The latter starts at order four. Through second order only the single bond swap flipping both sites contributes to the former. Its probability coefficient is $1/4$, and its two changes have product $-4$. Reality in the product basis gives evenness. The fourth derivatives are bounded by the nested commutators of order at most four on the two-site support and its four-neighborhood, including the product rule. Terms whose support misses the preceding operator commute and drop out. This argument does not use a norm bound on the extensive Hamiltonian.

If $p_L$ is bounded away from zero and $a_L=-\bar C_L>0$ tends to zero then the **first** crossing exists and satisfies
$$
 t_*^C=\sqrt{a_L/p_L}\,[1+O_W(a_L)] .                              \tag{2}
$$
Indeed the derivative has fixed negative sign up to a uniform small time, and (1) brackets the root on that branch. For a fixed positive fraction of the half-filled product strings selected for each field, $p_L\to1/2$ even if the selection uses diagonal energy. In the uniform half-filled ensemble the mean is $L/[2(L-1)]$. The variance of the fraction is $O(1/L)$ by counting adjacent pairs and observing that disjoint bonds have covariance $O(1/L)$ by sampling four sites without replacement. Conditioning on an event of probability at least a fixed fraction bounds the mean absolute deviation by the unconditional standard deviation divided by the square root of that fraction. This estimate is uniform in the fields.

For example, a connected plateau $-\lambda/L+o(1/L)$ with $\lambda>0$ implies $t_*^C\sim\sqrt{2\lambda/L}$, even if another crossing time diverges. The error constant in (2) also depends on the positive lower bound on $p_L$. The plateau assumption is explicitly **conditional**. As a calibration, the uniform Haar pure-state ensemble on the zero-magnetization sector has mean connected neighbor value $-D/[(D+1)(L-1)]$, $D={L\choose L/2}$. The first term is the trace average $-1/(L-1)$ and the product term divides this by $D+1$ by the Haar second moment. Actual evolved states are not assumed Haar.

## Time means for nonlinear observables

Let $p_a=|\langle a|z\rangle|^2$ and $B=\sum_a p_a |a\rangle\langle a|$ in the energy basis. For a sample with simple energies and no repeated nonzero ordered gaps,
$$
 \overline{\langle Z_i\rangle_t\langle Z_j\rangle_t}
 =\operatorname{tr}(B Z_i)\operatorname{tr}(B Z_j)
 +\operatorname{tr}(B Z_i B Z_j)
 -\sum_a p_a^2 (Z_i)_{aa}(Z_j)_{aa}.
$$
The second pairing cancels opposite frequencies, with the diagonal counted only once. This is the nonresonant formula used in the experiment. At degeneracies one must group equal frequencies explicitly. The gap assumption for the continuous-disorder samples is not used in (1)–(2). The code compares two evaluations of the correction on the first draw at every setting. The output column offset is the change in $\bar C$ relative to multiplying the two separate diagonal means. It reaches about 0.01675 for $L=6,W=3$, shifting the sampled first crossing from 0.825 to 0.751. The fast branch persists with either plateau prescription.

## Matched-disorder test

Use $L=6,8,10,12$, respectively 512, 256, 96 and 24 independent field vectors. Use the same normalized field vector within each size at $W=1.125,1.5,2,2.5,3$. Select the nearest 1% of the half-filled product basis by distance of the diagonal energy from the sector trace mean, rounding to nearest integer with minimum one. This is an explicit central-energy convention. Evolve each selected string exactly by eigendecomposition at zero and on 145 log-spaced times from 0.25 to 320. Locate the first sampled sign change with linear interpolation. Recompute after dropping every other point. A sampled crossing is an upper bracket at the first reversed grid point, not an exclusion of narrower missed excursions. The coarse grid additionally omits the earliest nonzero point.

| $W$ | $I$, lengths 6, 8, 10, 12 | $C$, same lengths |
|---:|---|---|
| 1.125 | 1.90, 8.44, 35.72, 80.79 | 0.687, 0.564, 0.494, 0.436 |
| 1.5 | 1.87, 15.61, 65.31, 135.66 | 0.695, 0.597, 0.516, 0.449 |
| 2 | 1.87, 15.27, 96.19, 262.19 | 0.714, 0.635, 0.582, 0.502 |
| 2.5 | 1.85, 22.42, 143.53, censored | 0.745, 0.665, 0.640, 0.579 |
| 3 | 1.76, 2.29, 87.60, censored | 0.751, 0.697, 0.697, 0.647 |

For the 300 bootstrap resamples per size the independent unit is the entire field vector with all its starts and all $W$ values. Resample the **curves and their thresholds together** before crossing. These quantify sampling sensitivity, not grid bias or uncertainty from the choice of window. For $W=1.125,1.5,2$, respectively 300, 300 and 299 complete bootstrap trajectories across sizes give smaller log-time residuals for a line in $\log L$ than for a line in $L$ in 99.3%, 100% and 100% of the complete trajectories for $I$. The median log-power slopes are 5.48, 6.25 and 7.19. Four small sizes with a very early root at size six are insufficient to extrapolate these slopes.

At $W=2.5,3$, only 43 and 19 of the 300 bootstrap trajectories are complete through $L=12$. For $L=8,W=3$ the 10th and 90th percentiles of the $I$ crossing are 2.09 and 33.95. At $L=10,W=3$ the two grids give 87.60 and 138.65. These differences make a single smoothed growth fit unsafe. As an additional diagnostic fit $\ln t_*^I$ versus $W$ to a line and profile the alternative $a-\beta\ln(W_c-W)$ over $W_c=3.05,3.10,\ldots,7.95,9,12,18,30,60,120$, $\beta\ge0$. At $L=10$, 283 resamples admit a positive profile slope and 99.6% of these select the *largest* allowed $W_c$. This is the near-linear regime, not evidence for $W_c=120$. At size 12 only one resample is complete across $W$. A stable critical-field fit or drift verdict cannot be extracted. Whether the autocorrelation ultimately grows exponentially and how its scale depends on $W$ remain open.

Run `python -B -I -X utf8 check.py` with NumPy, SciPy and threadpoolctl. [Code](check.py) · [Output with offsets, plateaus, wall fractions and bootstrap quantiles](check_output.txt) · [Log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1, threadpoolctl 3.6.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
