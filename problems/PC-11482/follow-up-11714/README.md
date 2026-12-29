# PC-11482 · Two temperatures in the three-dimensional Edwards–Anderson model

Feng-Yuan Kuang, Huazhong University of Science and Technology

**Status.** This is a finite-volume diagnostic following [Schuture's review of #11714](https://github.com/OpenRSI-Foundation/physics-commons/issues/11714#issuecomment-8171892357). I agree that the old randomly oriented stack cannot answer this question. A site-dependent spin sign removes the intralayer disorder there. Its inverse-distance average comes from the orientation distribution of disconnected layers. The calculation below replaces the model. It does not determine whether the spin-glass exponent varies with temperature.

## Model and quantity

Use a periodic cubic lattice of side $L=6,8$, chosen independently of all bonds, with

$$
H=-\sum_{\langle ij\rangle}J_{ij}\sigma_i\sigma_j,\qquad
\Pr(J_{ij}=1)=\Pr(J_{ij}=-1)=1/2
$$

and independent nearest-neighbor bonds. A frustrated plaquette has gauge-invariant sign product $-1$, so this law cannot be transformed to a disorder-free ferromagnet. There is neither a random global orientation nor a disconnected layer rule. Both $T=1$ and $0.8$ in these units are below the [Janus estimate of the critical temperature](https://arxiv.org/abs/1310.2910). Finite boxes alone cannot establish the phase of a thermodynamic model.

For the metastate question see [Newman, Read and Stein](https://arxiv.org/abs/2204.10345). Following the finite-volume idea in [Billoire et al.](https://arxiv.org/abs/1704.01390), hold the 144 bonds entirely inside a central cube of side 4 fixed. For every inner sample draw $m=4$ independent completions of **all** remaining bonds, including those crossing the cube boundary. Let $g_{a,ij}$ denote the thermal correlation for completion $a$ at the chosen temperature. For a given inner sample define

$$
U_{ij}=\frac{(\sum_a g_{a,ij})^2-\sum_a g_{a,ij}^2}{m(m-1)} .
$$

Conditional on the inner bonds the cross terms have expectation $(\mathbb E_{\rm out} g_{ij})^2$. This avoids the autocorrelation of a completion with itself and the corresponding positive diagonal term. The identity assumes exact thermal means or independent unbiased thermal estimators across completions. Short Monte Carlo runs can bias the result.

Average $U_{ij}$ over positive axial pairs inside the cube at distances $r=1,2,3$ (144, 96, 48 pairs respectively), then over 48 independent inner samples. Call this $C_T(r)$. Define the **two-endpoint slope** $s_T=\log(C_T(1)/C_T(3))/\log 3$ and $\Delta=s_{0.8}-s_1$. Neither a power-law fit nor a limit is implicit in this definition.

## Finite observations

| Side and ladder | $T$ | $C_T(1)$ | $C_T(2)$ | $C_T(3)$ | $s_T$ |
|---|---:|---:|---:|---:|---:|
| 6, 14 temperatures | 1.0 | 0.39516 | 0.15478 | 0.05994 | 1.7167 |
| 6, 14 temperatures | 0.8 | 0.41452 | 0.16479 | 0.06507 | 1.6855 |
| 8, 21 temperatures | 1.0 | 0.38926 | 0.15170 | 0.05596 | 1.7655 |
| 8, 21 temperatures | 0.8 | 0.40903 | 0.16085 | 0.05505 | 1.8256 |

The paired 95% percentile bootstrap intervals for $\Delta$ are $-0.0313$ $[-0.0826,0.0275]$ at side 6 and $+0.0601$ $[-0.0164,0.1602]$ at side 8. Resample the 48 inner samples 10,000 times, keeping completions, starts, temperatures and pairs together. No independent-pair counting is used. The signs differ between sizes. Neither interval excludes zero. This neither proves equality nor resolves a shift in the exponent.

The window fills the entire fixed cube. There is no buffer from the resampled bonds, and the largest separation is three lattice spacings. In particular the required separation of window, fixed region and volume scales is absent. An extrapolation to $3-\zeta$ would require a growing separation range, inner cube and buffer along with larger boxes and explicit thermalization tests.

## Sampling and diagnostics

Each bond realization has two independently seeded parallel-tempering runs, one from a random state and one from the ordered state. One sweep updates the two checkerboard sublattices by heat bath, then attempts swaps on alternating edges of the inverse-temperature ladder. After 2,048 sweeps, take a measurement every eight sweeps for 4,096 additional sweeps per run. Save the two halves separately. Each target correlation uses both halves and both starts.

* Direct enumeration on the periodic two-site-per-axis multigraph gives a maximum discrepancy of 0.02149 or less from the average of 20 small test runs. End-of-run energies are also recomputed. These checks can detect implementation errors but cannot certify mixing.
* On side 8 the lowest mean swap rate of an edge was only 0.00742 on the 14-point ladder. A repeat with the same disorder and new thermal seeds at 21 equally spaced inverse temperatures from 0.25 to 1.25 raises this to 0.18470. The coarse result for $\Delta$ was 0.0632. The paired change on refining the ladder is $-0.0031$ with bootstrap interval $[-0.0322,0.0297]$. The two runs share bonds and must not be counted as 96 independent samples.
* On the finer ladder the first and second halves give $\Delta=0.0406$ and $0.0811$. Ordered and random starts give $0.0593$ and $0.0598$. On side 6 the worst mean swap rate is 0.0831. The bootstrap does not account for systematic equilibration bias.

## Reproduction

Run `python -B summarize.py` on [side 6](ea6.npz), [side 8, original ladder](ea8.npz) and [side 8, denser ladder](ea8b.npz). See [analysis](summarize.py), [numerical output](summary_output.txt) and [run record](log.md). The saved correlation means have axes (inner sample, completion, start, half, temperature, pair). The data also include pair indices, inverse temperatures and swap fractions. To regenerate the arrays, run [ea.py](ea.py) then [replicate.py](replicate.py) in a separate copy with NumPy and Numba.
