# PC-15430 · Connected return times, disorder pairing and branch sensitivity on short rings

**Extended-window result.** At $W=1.125,1.5,2,2.5,3$ the fractions of 500 bootstrap draws favoring a power over an exponential fit are respectively **0.964, 0.530, 0.946, 0.310, 0.056**. All 500 have a connected return at every size and field. At $W=2.5$ the former cutoff of 320 removed 434 draws and reversed the fit preference. [Lezama et al., Sec. I and Figs. 1(d), 2(d,e)](https://arxiv.org/pdf/2102.11882) place equilibration after the initial transient. I use their post-transient branch. For the signed convention of Eq. (7) the transient first goes down through the plateau, and the later crossing returns upwards. I withdraw the suggestion that using the return changes the question. The wording about a first crossing can also pick out an early root. It is useful only as a check of the initial transient.

## Observable and estimator

For the periodic isotropic spin-1/2 chain with unit exchange and independent uniform longitudinal fields on $[-W,W]$, use all zero-magnetization basis vectors, in number $D=\binom L{L/2}$. For each field sample, select the $\max(1,\mathrm{round}(0.01D))$ product vectors nearest the mean sector energy, using their energy expectations. Write $Z_i=2S_i^z$. The connected signal is the mean over sites of $\langle Z_i Z_{i+1}\rangle_t-\langle Z_i\rangle_t\langle Z_{i+1}\rangle_t$ in each evolved vector. The spin autocorrelation multiplies the single-spin means by their initial signs. Average over starts and disorder **before** finding the crossing.

For a start with energy probabilities $p_a$, write $M_i=\sum_a p_a(Z_i)_{aa}$ in the energy basis. With simple eigenvalues and nonrepeating positive gaps (the generic-disorder prescription), the time average of the product of the two single-spin means is
$$
 M_iM_{i+1}+\sum_{a\ne b}p_ap_b(Z_i)_{ab}(Z_{i+1})_{ba}.
$$
This follows by keeping frequency pairs summing to zero. The first term alone would give a different plateau. The code checks the exchange correction by a second evaluation in the energy basis for the first realization of each size and disorder. The other observable averages use ordinary diagonal dephasing.

Compute $C-\bar C$ by dense diagonalization at zero and 391 logarithmic times. Retain the original 217 points from 0.25 through 320 and append $320(320/0.25)^{k/216}$ for $k=1,\ldots,174$, ending at 101901.419. After the initial downcrossing select the first sampled negative-to-nonnegative bracket and interpolate linearly in time. The autocorrelation uses the first downcrossing. Crossings are grid estimates. Intervening short oscillations can be missed. Sample counts for $L=6,8,10,12$ are respectively 512, 256, 112, 32. The uncertainty ranges are 10th and 90th percentiles of 500 resamples of entire field realizations within each size, including the plateau, initial-state selection and all times as a single unit. All fits and quantiles now use all 500 draws. These intervals quantify sample sensitivity, excluding discretization, branch ambiguity and systematic size effects.

Run `python -I -B -X utf8 check.py` with NumPy, SciPy and threadpoolctl. [Code](check.py) · [Full results](check_output.txt). The output includes the earlier downcrossing and a return estimate using every second grid point.

## Disorder and size dependence

Use the same standardized random fields at each $W$ within each size, and resample jointly across disorder strengths. The third crossing column of the output diagnoses the *early* root under diagonal-only dephasing of the product, omitting the exchange correction. All returns below use the full plateau. I compare both size fits on log time by residual sum of squares, using two parameters for either $\log t=a+b\log L$ or $\log t=a+b L$. Ties count one half. The last statistic below is the fraction preferring the power fit among resamples with returns at all four sizes. It is a sensitivity diagnostic, without a model probability interpretation.

The $L=12$ column gives the return from the full disorder mean followed by the bootstrap 10th and 90th percentiles. The slope column gives the median fitted power exponent and the same two percentiles.

| $W$ | $L=6$ | $8$ | $10$ | $12$ | complete / 500 | power fraction | power slope |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.125 | 1.957 | 8.499 | 32.91 | 66.96 [62.72, 87.94] | 500 | 0.964 | 5.20 [5.09, 5.51] |
| 1.5 | 2.356 | 11.235 | 67.93 | 193.09 [118.26, 233.05] | 500 | 0.530 | 6.11 [5.52, 6.66] |
| 2 | 2.401 | 15.907 | 89.85 | 266.52 [223.56, 336.93] | 500 | 0.946 | 6.78 [6.55, 7.14] |
| 2.5 | 2.502 | 16.229 | 106.25 | 457.43 [279.73, 538.64] | 500 | 0.310 | 7.37 [6.89, 7.69] |
| 3 | 2.628 | 5.347 | 86.88 | 308.41 [154.18, 471.45] | 500 | 0.056 | 6.72 [5.27, 7.37] |

For part (i), the paired-disorder test favors a power fit at 1.125 and 2, is nearly split at 1.5, and favors an exponential at 2.5 and 3. The former 0.773 at 2.5 described only 66 fast-return draws. Selection at the largest size biases the shape comparison directly. Keeping every other grid point changes the $L=12,W=2.5$ return to 452.88. There is larger sensitivity at $L=10,W=2$, where decimation changes 89.85 to 124.81. At $L=10,W=3$ the lower bootstrap quantile is only 3.06 versus 86.88 for the full mean. Extending the window removes right-censoring here while retaining the ambiguity of early oscillatory returns.

For part (ii), the fitted slope of log return against $W$ with a free intercept at each fixed size gives the following paired bootstrap results.

| $L$ | joint draws | median | 10th to 90th percentile |
|---:|---:|---:|---:|
| 6 | 500 | 0.1107 | [0.0346, 0.1723] |
| 8 | 500 | −0.1288 | [−0.2818, 0.3100] |
| 10 | 500 | 0.2357 | [−0.9644, 0.4916] |
| 12 | 500 | 0.7457 | [0.5064, 0.9919] |

At 12 sites the positive average slope coexists with a decrease of the full-mean return from 2.5 to 3. The middle two ranges contain zero. These short rings do not establish a size-independent growth law, a critical field or an asymptotic change to exponential scaling.
