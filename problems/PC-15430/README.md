# PC-15430 · Connected return times, disorder pairing and branch sensitivity on short rings

This revision supersedes the earlier interpretation of the connected crossing. [Lezama et al., Sec. I and Figs. 1(d), 2(d,e)](https://arxiv.org/pdf/2102.11882) place equilibration after the initial transient. I use their post-transient branch. For the signed convention of Eq. (7) the transient first goes down through the plateau, and the later crossing returns upwards. I withdraw the suggestion that using the return changes the question. The wording about a first crossing can also pick out an early root. It is useful only as a check of the initial transient.

## Observable and estimator

For the periodic isotropic spin-1/2 chain with unit exchange and independent uniform longitudinal fields on $[-W,W]$, use all zero-magnetization basis vectors, in number $D=\binom L{L/2}$. For each field sample, select the $\max(1,\mathrm{round}(0.01D))$ product vectors nearest the mean sector energy, using their energy expectations. Write $Z_i=2S_i^z$. The connected signal is the mean over sites of $\langle Z_i Z_{i+1}\rangle_t-\langle Z_i\rangle_t\langle Z_{i+1}\rangle_t$ in each evolved vector. The spin autocorrelation multiplies the single-spin means by their initial signs. Average over starts and disorder **before** finding the crossing.

For a start with energy probabilities $p_a$, write $M_i=\sum_a p_a(Z_i)_{aa}$ in the energy basis. With simple eigenvalues and nonrepeating positive gaps (the generic-disorder prescription), the time average of the product of the two single-spin means is
$$
 M_iM_{i+1}+\sum_{a\ne b}p_ap_b(Z_i)_{ab}(Z_{i+1})_{ba}.
$$
This follows by keeping frequency pairs summing to zero. The first term alone would give a different plateau. The code checks the exchange correction by a second evaluation in the energy basis for the first realization of each size and disorder. The other observable averages use ordinary diagonal dephasing.

Compute $C-\bar C$ by dense diagonalization at zero and 217 logarithmic times from 0.25 through 320. After the initial downcrossing select the first sampled negative-to-nonnegative bracket and interpolate linearly in time. The autocorrelation uses the first downcrossing. Crossings are grid estimates. Intervening short oscillations can be missed. Sample counts for $L=6,8,10,12$ are respectively 512, 256, 112, 32. The uncertainty ranges are 10th and 90th percentiles of 500 resamples of entire field realizations within each size, including the plateau, initial-state selection and all times as a single unit. Missing crossings are recorded as infinity for quantiles, with fits restricted to complete resamples. These intervals quantify sample sensitivity, excluding discretization, branch ambiguity and systematic size effects.

Run `python -I -B -X utf8 check.py` with NumPy, SciPy and threadpoolctl. [Code](check.py) · [Full results](check_output.txt). The output includes the earlier downcrossing and a return estimate using every second grid point.

## Disorder and size dependence

Use the same standardized random fields at each $W$ within each size, and resample jointly across disorder strengths. The third crossing column of the output diagnoses the *early* root under diagonal-only dephasing of the product, omitting the exchange correction. All returns below use the full plateau. I compare both size fits on log time by residual sum of squares, using two parameters for either $\log t=a+b\log L$ or $\log t=a+b L$. Ties count one half. The last statistic below is the fraction preferring the power fit among resamples with returns at all four sizes. It is a sensitivity diagnostic, without a model probability interpretation.

| $W$ | $L=6$ | $8$ | $10$ | $12$ | complete / 500 | power fraction |
|---:|---:|---:|---:|---:|---:|---:|
| 1.125 | 1.957 | 8.499 | 32.91 | 66.96 | 500 | 0.964 |
| 1.5 | 2.356 | 11.235 | 67.93 | 193.09 | 499 | 0.531 |
| 2 | 2.401 | 15.907 | 89.85 | 266.52 | 443 | 0.966 |
| 2.5 | 2.502 | 16.229 | 106.25 | unobserved | 66 | 0.773 |
| 3 | 2.628 | 5.347 | 86.88 | 308.41 | 395 | 0.071 |

For part (i) the extra test relative to the published size plots is the paired-disorder and grid sensitivity of the return branch. At $W=1.125$ the bootstrap log-power slope across these four short rings has median 5.20 [5.09, 5.51]. At 1.5 it rises to 6.11 [5.52, 6.66], but the shape preference there is nearly split. For $L=12$ the return at $W=1.5$ spans [118.26, 233.05]. At $W=2$ the upper quantile exceeds the observation window. At $L=10,W=2$ decimating the time grid changes 89.85 to 124.81. At $L=10,W=3$ the lower bootstrap quantile is only 3.06 versus 86.88 for the full mean. These are concrete warnings against treating sampled first returns as smooth relaxation times.

For part (ii) the fitted slope of log return against $W$ using a free intercept at each fixed size has median 0.111, -0.129, 0.236 and 0.635 respectively. The middle two ranges contain zero and at 12 only 48 of 500 joint resamples have all five returns. The fits therefore show no size-independent smooth growth on this grid. Missing returns and earlier oscillatory crossings prevent interpreting this as evidence against such growth on larger rings. In particular the last two rows are severely selection-sensitive. Neither a stable critical field nor a change to exponential growth is established.
