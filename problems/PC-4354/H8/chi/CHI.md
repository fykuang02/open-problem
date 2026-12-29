# H8 | Resolving stripe directions in four archived neural-GPEPS measurements

## Evidence and scope

At $U/t=8$, $t'=0$, density $7/8$ and equal spin populations, both archived $16\times16$ states have their strongest longitudinal spin signal at $(\pi\pm\pi/8,\pi)$. The charge signal at $(\pm\pi/4,0)$ is the **largest on the horizontal cut** $q_y=0$. The observed maximum of the charge structure factor over the entire grid is at $(\pi,\pi)$. On both $16\times4$ tori the spin maxima stay at the same physical momenta, while the charge harmonic falls **below its next neighbor on the cut**. The far-distance pair anisotropy changes sign between the two square states.

These are finite-torus Monte Carlo estimates for fixed variational states. The two sizes have the same length and different widths. They do not establish a thermodynamic limit, stripe selection by an exact ground state, or superconducting long-range order. The modulation runs along $x$, so the putative stripes run parallel to $y$. The projected states admit directional anisotropy.

## Provenance and reproduction

The input is the [Chi et al. archive](https://github.com/Chi-RZ/neural_gpeps/tree/7e07eed599dacf34b489586a271841ac44b6698e/data) accompanying [arXiv:2611.26604](https://arxiv.org/abs/2611.26604), at commit 7e07eed599dacf34b489586a271841ac44b6698e. The authors supply the states, samples and sweep aggregates, including the original scalar observables. The present calculation independently assembles them and adds comparisons across momenta, directions and widths. No network optimization, new sampling or wave function evaluation is involved.

Use Python 3.11+ with NumPy, from this directory.

~~~sh
python chi_spectra.py --fetch
~~~

The script checks the SHA-256 of [states.json](https://github.com/Chi-RZ/neural_gpeps/blob/7e07eed599dacf34b489586a271841ac44b6698e/data/states.json), then all requested files against that manifest. It downloads missing inputs to src/data without executing upstream code. For an existing checkout use the following command.

~~~sh
python chi_spectra.py --data PATH_TO_NEURAL_GPEPS/data
~~~

For each of proj16x16-t0-nv4, proj16x16-t0-nv3, proj16x4-t0-nv4 and proj16x4-t0-nv3, the inputs are measurement_series, measurement_results and chains. The output goes to results/ by default. The [32 by 32 transfer archive](https://github.com/Chi-RZ/neural_gpeps/tree/7e07eed599dacf34b489586a271841ac44b6698e/data/measurements/transfer32x32) gives energy and variance readings of transferred states. It contains no comparable spin, charge or pair series.

## Momentum conventions and checks

Site $(x,y)$ has index $xL_y+y$, $V=L_xL_y$ and $(j,k)$ denotes momentum $(2\pi j/L_x,2\pi k/L_y)$. For $f=n-7/8$ or $f=(n_\uparrow-n_\downarrow)/2$, the quantities denoted by raw, product and sub are

$$
 S_f(q)=\frac{1}{V}\left\langle\left|\sum_r e^{iqr} f_r\right|^2\right\rangle,\qquad
 P_f(q)=\frac{1}{V}\left|\sum_r e^{iqr}\langle f_r\rangle\right|^2,\qquad
 S_f^{\rm sub}=S_f-P_f .
$$

The script Fourier transforms the translationally averaged Cnn and Czz for $S$, and uses n_site and sz_site separately for $P$. Nonzero fitted one-point power can be sampling noise. Subtraction of the fitted product on the same samples induces a finite-sample bias. For each model the script checks the final sweep independently by unpacking all 8192 configurations, verifying the two particle counts and reproducing both one-point maps and both full power maps to absolute tolerance $10^{-10}$. Every sweep also obeys the vanishing zero modes and the sum rule $\sum_q(S_{\rm ch}+4S_z)/V=2\rho-\rho^2$.

The supplementary dot map adds half the sum of the two transverse correlators averaged over eight reference sites, following the [upstream definitions](https://github.com/Chi-RZ/neural_gpeps/blob/7e07eed599dacf34b489586a271841ac44b6698e/code/nngtn/obs.py). It uses the real part of the transform. Fixed spin counts give zero transverse one-point means. The dot map uses a reference-site estimator for the transverse component, so its sampling noise differs from the all-origin $S_z$. The reported $M^2_{\rm str}$ averages the dot map divided by $V$ over four stripe momenta on the square, two on the strip. The checker reproduces the authors' energy, variance, $M^2_{\rm str}$ and far pair average, including their jackknife errors, on all four states.

## Momentum results

Write $Q=(\pi/4,0)$, $K=(7\pi/8,\pi)$ and $M=(\pi,\pi)$. Entries with a ± show the largest of four block-jackknife standard errors. In each row the observed maxima of both raw and sub maps occur at $M$ for charge and at $\pm K$ for longitudinal spin. The dot maps also peak at $\pm K$. The absolute charge maximum lies in a broad high-momentum background and does not by itself establish checkerboard order.

| Width | nv | $S_{\rm ch}(M)$ | $S_{\rm ch}(Q)$ | $S_{\rm ch}^{\rm sub}(Q)$ | $S_z(K)$ | $S_z^{\rm sub}(K)$ |
|---|---|---|---|---|---|---|
|16|4|0.291833 ± 0.000556|0.252824 ± 0.000528|0.252822|4.224617 ± 0.003540|4.224063|
|16|3|0.293953 ± 0.000695|0.260467 ± 0.000340|0.260464|4.389103 ± 0.001853|4.389056|
|4|4|0.295715 ± 0.000721|0.122002 ± 0.000260|0.122002|0.726387 ± 0.000881|0.726386|
|4|3|0.297028 ± 0.000545|0.122657 ± 0.000227|0.122656|0.739695 ± 0.001185|0.739694|

The next largest charge values on the square are at grid points $(7,8)$ and $(9,8)$. Their differences from $S_{\rm ch}(M)$ are 0.002403 ± 0.000694 for nv4 and 0.005251 ± 0.000756 for nv3. These are exploratory comparisons selected from the grid. The following fixed contrasts are paired within the same sweeps. Here $RQ=(0,\pi/4)$ and $RK=(\pi,7\pi/8)$.

| Width | nv | Charge $Q-(\pi/8,0)$ | Charge $Q-(3\pi/8,0)$ | Charge $Q-RQ$ | Spin $K-RK$ |
|---|---|---|---|---|---|
|16|4|0.196310 ± 0.000533|0.127684 ± 0.000618|0.173683 ± 0.000582|3.692626 ± 0.003852|
|16|3|0.204072 ± 0.000384|0.135563 ± 0.000414|0.181964 ± 0.000293|3.862303 ± 0.002087|
|4|4|0.061398 ± 0.000336|−0.005681 ± 0.000317|off grid|off grid|
|4|3|0.062180 ± 0.000333|−0.004920 ± 0.000260|off grid|off grid|

Each column is a difference of values at the two indicated momenta. All four signs of the second contrast survive one-point subtraction. This comparison isolates the prominence of the harmonic over its neighbor. A negative value alone cannot exclude a stripe contribution to a rising background.

## Pair field and orientation

For an unoriented nearest-neighbor bond $ij$, use $B^\dagger_{ij}=(c^\dagger_{i\uparrow}c^\dagger_{j\downarrow}+c^\dagger_{j\uparrow}c^\dagger_{i\downarrow})/\sqrt{2}$. The archive uses $\Delta^\dagger_r=\sum_{\eta=\pm x,\pm y}h_\eta B^\dagger_{r,r+\eta}/4$ with $h_{\pm x}=+1$, $h_{\pm y}=-1$. The raw pair entry is $\langle\Delta^\dagger_0\Delta_r\rangle$. Its normal part replaces each four-operator average by $G_\uparrow(i,k)G_\downarrow(j,l)$ for the corresponding up and down endpoints. The sub entry subtracts that product term by term. This is a different subtraction from the density or spin one-point product.

The factor per ordered term is $h_\eta h_{\eta'}/32$, with 16 bond choices and 4 spin orderings. The published series uses a fixed left anchor. Missing negative left bonds are reconstructed by translating both bonds to the available positive representative. Missing left sites for the normal contractions are shifted to the origin with the relative displacement preserved. This uses the translation symmetry underlying the authors' estimator and cannot test spatial pinning independently. See the [state construction](https://github.com/Chi-RZ/neural_gpeps/blob/7e07eed599dacf34b489586a271841ac44b6698e/code/nngtn/state.py) and the observable definitions above.

For unsigned minimum-image distances $d_x,d_y$, the far set satisfies $4(d_x^2+d_y^2)\ge(L_x/2)^2+(L_y/2)^2$. On the square its 159 displacements split into two wedges of 71 each, $d_y>d_x$ or $d_x>d_y$, and 17 ties. Each far axis has five displacements. The strip's 34 far displacements all lie in the $x$ wedge, so no directional contrast is possible using this mask.

| Width | nv | Raw far | Normal far | Sub far | Sub $y-x$ wedges | Sub $y-x$ axes |
|---|---|---|---|---|---|---|
|16|4|139.35|2.81|136.54 ± 19.61|42.22 ± 47.83|155.35 ± 282.04|
|16|3|125.97|2.71|123.26 ± 12.66|−53.55 ± 22.82|−118.60 ± 67.83|
|4|4|864.09|20.76|843.33 ± 41.42|—|—|
|4|3|840.50|22.20|818.30 ± 32.62|—|—|

For the square, the individual far estimates after subtraction are given below. The axes use distances 6, 7 and 8 with both signs counted at 6 and 7. Each wedge averages all off-diagonal far displacements closer to one axis than to the other.

| nv | Along stripe, $y$ axis | Across stripe, $x$ axis | Along, $y$ wedge | Across, $x$ wedge |
|---|---|---|---|---|
|4|85.43 ± 44.16|−69.93 ± 264.48|158.60 ± 25.20|116.39 ± 35.49|
|3|82.36 ± 44.45|200.96 ± 31.91|94.43 ± 21.43|147.97 ± 12.66|

All pair entries in both tables are in units of $10^{-6}$. A positive difference favors separations along the stripes. The direction is unstable across nv. The nv4 across-stripe axis mean changes from −352.27 to 212.40 between the two halves of the run, which makes its sign particularly unreliable. The radial far thresholds differ with width, so their pooled averages should not be read as a fixed-distance scaling law.

## Sampling, dependence and reading the CSVs

The [measurement configurations](https://github.com/Chi-RZ/neural_gpeps/tree/7e07eed599dacf34b489586a271841ac44b6698e/data/measurements) specify 8192 chains per sweep, 64 retained sweeps, $40V$ burn-in proposals and $4V$ proposals between measurements per chain. The archive reports zero excluded sweeps, excluded energy evaluations or nonfinite spin and pair terms in these four runs. We use the sweep as the time unit. For $b=1,2,4,8$ consecutive sweeps per block and $B=64/b$, recompute the entire statistic after dropping each block, including all nonlinear products, differences and masks. The error is $\sqrt{(B-1)/B\sum_j(\theta_{-j}-\overline\theta_{-})^2}$. Contrasts thereby retain their same-sample covariance.

Rows with x,y indices give either momentum grid indices (ch, sz, dot) or real-space displacements (pair). The peak_minus_grid fields compare $M$ or $K$ to each grid point. Blank indices indicate scalar summaries. The mean column is the full-sample estimate, jk1 through jk8 give individual errors, max_jk gives their maximum, bc8 gives the diagnostic $8\hat\theta-7\overline\theta_{-}$ using eight blocks, and first32 and last32 split the run. On the square nv4 state the far sub estimate moves from $112.16$ to $160.94$ in units of $10^{-6}$ across the halves. Slow modes beyond these blocks, imperfect equilibration, finite-precision evaluation and variational bias are not covered by these errors. The errors provide neither simultaneous confidence bounds over the grid nor an independent check of the original Monte Carlo sampler.

### Dependence on the archive behind issue 13477

The [protocol](https://github.com/sultan11th/physics-commons-research/blob/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/protocol.md) for [issue 13477](https://github.com/OpenRSI-Foundation/physics-commons/issues/13477) starts from square nv4 terminal configurations 6926 through 8191. Its pass A follows three additional sweeps and pass B follows one more sweep. Both passes also use energy controls from the published series. To check the records, supply the directory containing the pinned [passA.txt and passB.txt](https://github.com/sultan11th/physics-commons-research/tree/cf0d707770c469e03762e32733ad07208a0d444f/pc-4354-h10/runs).

~~~sh
python chi_spectra.py --runs PATH_TO_RUNS
~~~

Each pass has exactly one record per ID in that range. No packed configuration in either pass exactly equals any of the 8192 public endpoints. The mean Hamming distances from the corresponding original 512-bit seed are 104.45 and 121.86, respectively, versus 251.14 and 251.28 when seed IDs are shifted by one modulo 8192. Earlier individual sweeps are unavailable for a configuration-level comparison. These samples share ancestry, so we do not pool errors across archives as independent. The Chi series estimates concern the original variational states. The nonlinear energy-improved state evaluated in issue 13477 requires separate reweighting.
