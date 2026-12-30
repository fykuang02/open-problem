# H8 · Spin and charge stripes in low-energy variational states

**Partial result for [Physics Commons PC-4354, H8](https://openrsi.foundation/openrsi-physics/hubbard-2d/H8/).** The model has periodic boundaries, nearest-neighbor hopping $t=1$, $t'=0$, $U=8$, density $7/8$ and equal spin populations. [Ao Chen et al.](https://arxiv.org/pdf/2610.30321v3#page=6) already reported a filled stripe with spin period 16, charge period 8 and decaying pair correlations for these $t'=0$ NN-GPEPS and NN-fPEPS states. See Fig. 3 and the [Supplementary Materials, pp. 30–32, especially Figs. S14, S15, S17 and S18](https://arxiv.org/pdf/2610.30321v3#page=30). Our contribution is to quantify phase alignment on individual configurations and certify the robustness of the peaks and mixed moments on the archived samples under bounded reweighting. **Coexistence with long-range pair order remains unresolved.**

This is a new analysis of archived observations. The optimization, energies, Monte Carlo samples and original correlation measurements are due to the authors cited below. We add an all-momentum comparison, directional pair contrasts, separated spin-spin-charge measurements, and [integer certificates for finite files under arbitrary bounded reweighting](CERTIFICATE.md). We did not generate new chains or establish an exact ground-state property.

![Peak positions, phase alignment and directional pair means](stripes.png)

## Which states are compared

- [Ao Chen et al.](https://arxiv.org/abs/2610.30321) released [the main tables and configurations](https://github.com/ChenAo-Phys/NeuralHubbard/tree/f9f5918aa3d8dc020b1c73bb06a6fd82951e9cef). We use the seven periodic square maps S12–S18, two Fig. 3 tables and eight sets of 8,192 chain endpoints. The NN-GPEPS states have the lowest reported central energies among the fixed states with maps at the respective sizes, $-0.7601152(110)$ and $-0.7591630(52)$ per site. These are published estimates. Network size changes from $N_v=4$ to 3. We include a 16 square at $N_v=3$ to check this dependency.
- [Runze Chi et al.](https://arxiv.org/abs/2611.26604) released [sweep-level records](https://github.com/Chi-RZ/neural_gpeps/tree/7e07eed599dacf34b489586a271841ac44b6698e/data). Our [four-state reconstruction](chi/CHI.md) includes the normal subtraction in the pair field, the two 16 × 4 controls and correlations between directions. The two 16-square NN-GPEPS endpoint files match the respective Chen files byte for byte. The S15 pair map agrees after inversion averaging. These are overlapping measurements.
- [H10 #13477](https://github.com/OpenRSI-Foundation/physics-commons/issues/13477) supplies [configurations and local-energy data](https://github.com/sultan11th/physics-commons-research/tree/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/runs) for a bounded one-step correction on 16 × 16. We analyze its diagonal observables separately. The improved state has no corresponding full pair map here. The linear state in [#9755](https://github.com/OpenRSI-Foundation/physics-commons/issues/9755) needs a different calculation, including possible support changes. We make no assignment of its order.

## The charge maximum changes location

Let $K=(7\pi/8,\pi)$, $Q=(\pi/4,0)$, $M=(\pi,\pi)$, and let a prime denote exchange of axes. The coordinates transverse and parallel to the stripes are $x$ and $y$. The charge field is $n-7/8$. Its power $N(q)$ is the expected squared Fourier sum divided by $V=L^2$. The full spin structure factor $S(q)$ sums the three spin components and uses the same normalization. We transform the full real-space maps and keep conjugate pairs together. All 256 or 1,024 momenta enter. Errors below are estimated standard errors at fixed momenta.

| NN-GPEPS | $N(Q)$ | $N(Q')$ | $N(M)$ | $S(K)$ | $S(K')$ |
|---|---:|---:|---:|---:|---:|
| 16 × 16, 4 | 0.252824 ± 0.000528 | 0.079141 ± 0.000121 | 0.291833 ± 0.000556 | 5.51235 ± 0.00461 | 1.51505 ± 0.00290 |
| 32 × 32, 3 | 0.832314 ± 0.000765 | 0.075845 ± 0.000112 | 0.291918 ± 0.000800 | 19.49325 ± 0.00957 | 1.43869 ± 0.00817 |

The observed spin maxima are $\pm K$ at both sizes. The charge maxima are $M$ on 16 and $\pm Q$ on 32. On 16 the charge peak on the $q_y=0$ cut is already at $\pm Q$. Its height exceeds the right neighbor by $0.127684\pm0.000618$. At 32 the full-grid lead over $M$ is $0.540395\pm0.001224$. The normalized intensities $N(Q)/V$ move from 0.000988 to 0.000813 and $S(K)/V$ from 0.02153 to 0.01904. Growth of the peak heights does not resolve the large-size limit.

At fixed $N_v=3$ the 16-square comparison gives $N(Q)=0.260467$, $N(M)=0.293953$ and $S(K)=5.60181$. Both 16 × 4 strips retain the spin peak, but the charge value at $Q$ drops below its right neighbor. This is one reason to separate the full square and narrow strip comparisons.

[All seven spectra](results/grid.csv) · [Peaks, competing modes and errors](results/spectra.csv). For the backflow control on the 16 square, the maps use step 3999 and the energy and endpoint file use step 4999. For the 32 NN-fPEPS state the pair data are missing.

## Are the modulations on the same configurations?

Use a longitudinal spin Fourier mode $Z$ at $K$ and an electron-density mode $C$ at $2K=-Q$, each divided by $V$. Translations cancel in $\overline C Z^2$. The table reports the fraction of records certified within 45 degrees of alignment, the uncentered fraction $R$ of charge-mode power explained by a real multiple of $Z^2$, and the separated three-point mean $D$. For $D$, the three sites have pairwise minimum-image separations at least $L/4$ **along the stripes**. The rotation exchanges both the wave vectors and the direction of separation. [Definitions and derivation](CERTIFICATE.md) · [All results](results/mix.csv).

| Endpoint archive | Within 45° at least | $R$ | $10^6D$ | $10^6 D_{\rm rot}$ |
|---|---:|---:|---:|---:|
| 16 NN-GPEPS, 4 | 6639 / 8192 | 0.62121 | 344.64 ± 4.21 | 0.93 ± 0.98 |
| 16 NN-GPEPS, 3 | 6678 / 8192 | 0.64246 | 372.27 ± 4.28 | 0.84 ± 1.11 |
| 32 NN-GPEPS, 3 | 8153 / 8192 | 0.89026 | 457.50 ± 2.44 | −0.09 ± 0.14 |
| 32 NN-fPEPS | 7991 / 8192 | 0.91727 | 629.70 ± 2.49 | −0.17 ± 0.14 |
| 32 BCS backflow | 2386 / 8192 | 0.01712 | −0.12 ± 0.28 | 0.47 ± 0.27 |

On the 32 NN-GPEPS file, the unrestricted mean is $B=0.000491439$. Pairing a spin configuration with an independently drawn charge record from the empirical file gives $\operatorname{Re}[(E\overline C)(EZ^2)]$, about $-1.75\times10^{-10}$. The observed signal thus requires the joint distribution. The large separated value shows that nearby insertions are unnecessary. These three-point tests probe longitudinal spin and charge. They do not measure a superconducting phase.

**Uniform sensitivity test.** Allow arbitrary real weights $0.76^2\le w_i\le1.24^2$ on the 8,192 stored configurations of the 32 × 32 NN-GPEPS state and divide by their sum. This range comes from the bounded correction in #13477. The following inequalities hold for **every** such assignment.

- Exactly 8,153 records have phase mismatch strictly below $45^\circ$. They retain more than **98.7426% of the weight** and **99.4547% of the charge power at this mode**. The minimum explained fraction for the fixed predictor $1.5 Z^2$ lies strictly between 0.842753682 and 0.842753683. [Exact signs and power fractions](PHASE.md).
- With the **same weights** in both orientations, $D-D_{\rm rot}>0.000386129$. Its minimum is strictly below 0.000386130. The separated statistic is a mixed moment with no connected-cumulant subtraction. [Direct enumeration](DISTANCE.md).
- At $\pm Q$ the charge intensity exceeds every other momentum outside that pair by more than **0.32600**. At $\pm K$ the longitudinal spin intensity exceeds every nonpartner by more than **16.49000**. Each comparison covers 1,022 momenta. The [direct integer transform](DIRECT.md) optimizes the normalized weighted mean. The [separable transform](CERTIFICATE.md) also verifies the weaker bounds 0.15347 and 6.67258. The longitudinal result uses $S_z$ alone. The earlier full-spin table uses separate measurements.

These are simultaneous deterministic claims on the endpoint file. They neither control unobserved configurations nor certify equilibration. The 16-square charge tests do not give the same guarantee.

**Actual 16-square correction.** In the separate [analysis of #13477](bounded/SPECTRA16.md), passes A and B give $N(Q)=0.25973\pm0.00544$, $S_z(K)=4.24347\pm0.04588$, $R=0.6071\pm0.0094$ and $10^6 D=349.84\pm10.09$. The leading longitudinal spin peak and axial charge peak persist. Several high-momentum charge candidates are statistically close. We use the paired 1,266 chain IDs and keep two diagnostics separate. Their ancestry overlaps the Chi archive. A one-hop balance check leaves a possible sampling concern. We do not combine their errors with the parent errors.

## Pairing along and across the stripes

The connected $d$-wave correlation uses the authors' four nearest-neighbor singlets with signs $+,+,-,-$, a factor $1/4$ and subtraction of the product of normal Green functions. For unsigned minimum-image coordinates $(i,j)$ we average the far region $8(i^2+j^2)\ge L^2$. The along wedge has $j>i$, across has $i>j$. Diagonal ties contribute only to the pooled average. Strict axes set $i=0$ and $j=0$ respectively. All entries below are in units of $10^{-6}$.

| NN-GPEPS | Pooled | Along | Across | Along minus across | Along axis | Across axis |
|---|---:|---:|---:|---:|---:|---:|
| 16, 4 | 136.54 ± 19.61 | 158.60 | 116.39 | +42.22 ± 47.83 | 85.43 | −69.93 |
| 16, 3 | 123.26 ± 12.66 | 94.43 | 147.97 | −53.55 ± 22.82 | 82.36 | 200.96 |
| 32, 3 | 18.89 ± 6.14 | 19.98 | 15.56 | +4.42, envelope 46.30 | −9.96 | 39.44 |

For 16, we reassemble the nonlinear subtraction and directional contrasts inside each jackknife replicate from 64 sweeps. For 32, the full covariance is missing. By the triangle inequality the standard deviation of a linear combination cannot exceed the sum of absolute coefficients times the marginal standard deviations. We substitute the reported pointwise errors to give an **estimated envelope**. It is neither a measured error for the contrast nor a confidence interval. The pooled errors on 32 come from the authors. [Directional means and envelopes](results/pairs.csv) · [16-square estimator and split-run checks](chi/CHI.md).

Both NN-GPEPS squares show a much smaller far pair mean than the 32 BCS control (1408.41 in these units). The direction of the measured contrast changes with network size at 16. Even at matched $N_v=3$, two optimized sizes and a varying distance threshold cannot decide between residual long-range pairing and finite-size correlations. The most direct follow-up would measure the paired difference on fresh chains at 32 and 48 with matched network capacity, monitoring both stripe origin and orientation.

## Reproduction and uncertainty

Python 3.14.0, NumPy 2.4.3 and optional Matplotlib 3.10.8 were used here. See [chen.json](chen.json) for 24 hashes. The directories in the command are the pinned Chen repository root, the Chi data directory and the H10 runs directory linked above. Only the named files are needed. The full offline test uses a temporary output directory. The run includes four independent audits of the phase, separated moment, peak gaps and pair estimates. See [full output](check_output.txt) and the [research log](log.md).

~~~sh
python -IBO replay.py PATH_TO_NEURALHUBBARD PATH_TO_NEURAL_GPEPS/data PATH_TO_PC_4354_H10/runs
python -IBO plot.py
~~~

For individual calculations, run the following from this directory. With no positional paths the first four scripts read pinned files over HTTPS in memory. They regenerate the tables in results. The Chi script caches required inputs beneath chi/src/data unless a separate data directory is given. The bounded scripts print to standard output.

~~~sh
python -IBO spectra.py
python -IBO locking.py
python -IBO robust.py
python -IBO allgrid.py
python -IBO chi/chi_spectra.py --fetch
python -IBO bounded/spectra16.py
python -IBO bounded/balance16.py
~~~

- For spin and charge maps, use the maximum block-mean error over contiguous sweep blocks of 1, 2, 4 and 8 with at least eight blocks available. Contrasts are computed before blocking. For S12 and S17 charge only, no sweep series is available, so the code reports marginal envelopes. The reassembled real Fourier transforms agree with the maps to $10^{-7}$. The onsite residual $C_c(0)+4C_s(0)/3-63/64$ in real space has magnitude below 0.00036 across all seven maps. The transverse component is estimated differently from the all-origin longitudinal component.
- The reported error for each endpoint file is a sensitivity estimate across contiguous chain-ID groups of 1, 16, 64 or 128, using the largest delete-group jackknife error. For the bounded mixed moments we use 1 or 6 chain IDs per group. An ID group contains both passes in the paired analysis. These diagnostics cannot exclude slow mixing, dependence across chains or variational bias. Errors at selected peaks do not provide simultaneous coverage.
- The far means come from S12–S18 maps. The two NN-GPEPS values reproduce Fig. 3c. For other states the absolute discrepancy from the panel is below $9\times10^{-8}$ and recorded explicitly, without forcing equality. All electron counts, coordinate conventions and input hashes are checked. No third-party executable code is needed.
