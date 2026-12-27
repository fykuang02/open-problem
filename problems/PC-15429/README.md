# PC-15429 · Post-transient spin return against a directly measured energy time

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

## Comparing with the energy wave at $W=0.5$

For each same field configuration construct the longest energy wave $B$ with $k=2\pi/L$,
$$
 B=\sum_i e^{iki}h_i S_i^z+\sum_i e^{ik(i+1/2)}\mathbf S_i\cdot\mathbf S_{i+1}.
$$
In the infinite-temperature zero sector subtract the stationary part and normalize separately in each sample,
$$
 A_E(t)=\frac{\sum_{a\ne b}|B_{ab}|^2\cos[(E_a-E_b)t]}{\sum_{a\ne b}|B_{ab}|^2}.
$$
This is the real part of the normalized relaxing spectral autocorrelation. It probes the linear response to a weak energy modulation averaged over its two quadratures. The Hamiltonian is real, and $B$ is symmetric in a real energy basis. Define $\tau_E$ by the first downcrossing of $e^{-1}$ in the disorder mean. This operational decay time coincides with the conventional diffusion time for a pure diffusive exponential. On small rings the decay can be nonexponential. No large-size diffusion constant is assumed. The energy probe samples the sector trace, while the spin starts use the narrow product shell.

| $L$ | early | return $t_C$ | $\tau_E$ | $t_C/\tau_E$ [10%, 90%] | $t_I/\tau_E$ [10%, 90%] |
|---|---:|---:|---:|---:|---:|
| 6 | 0.674 | 1.604 | 1.740 | 0.922 [0.916, 0.927] | 0.946 [0.940, 0.952] |
| 8 | 0.555 | 3.492 | 2.371 | 1.473 [1.440, 1.517] | 0.974 [0.928, 1.723] |
| 10 | 0.481 | 9.440 | 3.094 | 3.051 [2.928, 3.143] | 2.310 [2.261, 2.352] |
| 12 | 0.442 | 15.124 | 3.817 | 3.963 [3.729, 4.333] | 6.004 [4.950, 6.524] |

The ratio estimates use paired resampling of both clocks. All 500 resamples cross in each column. The linear slope of $\log(t_C/\tau_E)$ against $\log L$ across these four sizes has bootstrap median 2.205 and 10–90 percentiles [1.997, 2.320]. The coarser return at size 12 is 15.238. The earlier $\sqrt{2/L}$ estimate describes the initial transient under its own plateau assumptions. Its trend has the opposite sign to that of the return.

These data show a growing separation over the tested sizes, with no evidence of saturation on those sizes. In particular the energy clock itself is far from quadratic there. Neither the fitted slope nor a mechanistic separation of diffusion constants can be extrapolated to the thermodynamic regime from this comparison.
