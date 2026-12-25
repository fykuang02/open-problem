# PC-10132 · Separating the charge contribution to crossings of the adjacent-eigenstate trace distance

[Physics Commons PC-10132](https://openrsi.foundation/openrsi-physics/commons/p/PC-010132/) · Partial result · [Work log](log.md)

At $\Delta=2$ and block fraction $x=1/4$, a field sweep gives opposite size trends on either side of an intermediate field. For the **exactly commensurate** sizes $L=8,12$, linear interpolation gives a crossing near $W=2.29$. If the observer can only measure the block magnetization, the crossing moves up to $2.79$. This difference survives paired bootstrap resampling. I also see an upward drift in size crossings with a specified interpolation in block length. On these small chains it depends strongly on how length is rounded. The data do not discriminate convergence to a finite critical field from continued drift.

## Distinguishability within a charge sector

Use the Hamiltonian of the question with $S^\nu=\sigma^\nu/2$, periodic bonds and independent fields uniform on $[-W,W]$. Thus $W=h/2$ for the Pauli convention in [Khasseh et al., Fig. 3(c)](https://arxiv.org/pdf/2301.13218). Their strong-disorder point $h=10$ corresponds to the upper end of the sweep here. The drift of other diagnostics is discussed in [Sierant et al., especially Fig. 4](https://arxiv.org/pdf/2403.07111). My aim is to check whether the apparent boundary for this trace distance could equally well be seen just in the number fluctuations of the two states.

For an adjacent pair let $\Delta_A=\rho_{A,n+1}-\rho_{A,n}$. The global sector condition makes $\Delta_A$ block diagonal in the number $a$ of up spins in $A$. Indeed the complementary words for two different values of $a$ are orthogonal. Write $\Delta_a$ for a block. Define three distinguishabilities

$$
D_Q=\frac12\sum_a|\operatorname{Tr}\Delta_a|,\qquad
D_Z=\frac12\sum_s|(\Delta_A)_{ss}|,\qquad
D=\frac12\sum_a\|\Delta_a\|_1 ,
$$

where $s$ is a block word in the longitudinal basis. Then $D_Q\le D_Z\le D$ by grouping terms and expanding the diagonal entries in an eigenbasis. If $P_a,N_a$ are the total positive and absolute negative spectral masses of $\Delta_a$, respectively, then

$$
D-D_Q=\sum_a\min(P_a,N_a).
$$

This follows by subtracting $|P_a-N_a|$ from $P_a+N_a$ before dividing by two. Thus $D_Q$ exhausts the distance exactly when every charge block has a definite semidefinite sign. Applying the same identity to the diagonal entries gives $D_Z-D_Q$. The extra $D-D_Z$ requires optimizing beyond a longitudinal measurement.

At $W=2.5$ with $L$ increasing from 8 to 12, the sample means of $D_Q$ **decrease** from 0.3944 to 0.3747. Over the same change the means of $D_Z-D_Q$ increase from 0.0868 to 0.1282 and those of $D-D_Z$ from 0.0406 to 0.0495, to the precision of differencing the displayed entries. Hence the sign reversal in the full distance at this field is already present when measuring the whole longitudinal word. It is invisible to the total-charge measurement. This is a comparison of optimal decisions for each known pair and cut, averaged afterwards.

## Experiment

I used 20 consecutive eigenvalues nearest zero in the zero-magnetization sector and all 19 neighboring pairs among them. This targets the center in energy density. The sector trace per site is $-1/[2(L-1)]$ since the distinct-site mean of $Z_i Z_j$ is $-1/(L-1)$. Zero is the limiting infinite-temperature energy density. This prescription does not force the same finite-size quantile at every size. All $L$ translates of each cut are used. At $L=10,14$ I take the equal-weight mean for block sizes $\lfloor L/4\rfloor,\lceil L/4\rceil$ to interpolate to $x=1/4$. The two actual distances bound that mean by partial-trace contractivity, with **no** assumption of exact linearity. These sizes supply rounding-sensitive diagnostics.

Each row below uses independent disorder vectors, 160 for each of the first three lengths and 24 for the last. Between rows the smaller sizes use prefixes of the same vectors, and all fields reuse each vector scaled by $W$. Entries are means of $D$. The [full data summary](check_output.txt) includes standard errors based on disorder samples.

| $L$ | 0.75 | 1 | 1.5 | 2 | 2.5 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | .3086 | .3432 | .4071 | .4729 | .5218 | .5732 | .6397 | .6833 |
| 10 | .3125 | .3168 | .3752 | .4629 | .5534 | .6194 | .7040 | .7490 |
| 12 | .2082 | .2395 | .3230 | .4307 | .5524 | .6528 | .7703 | .8195 |
| 14 | .1653 | .1855 | .2531 | .3792 | .5471 | .6644 | .7974 | .8543 |

Define $W^*(L,L')$ for $L'>L$ by the **first negative-to-nonnegative** grid change of $\langle D_{L'}\rangle-\langle D_L\rangle$, linearly interpolated between the two fields. This convention ignores a small reversed trend below $W=1$ for $8,10$. The weak-field limit approaches the clean integrable model and is not the target of this crossing rule.

| $L,L'$ | $W^*$ | bootstrap 5th to 95th percentiles | always round down | always round up |
|---|---:|---:|---:|---:|
| 8,10 | 2.120 | 1.996–2.223 | absent | absent |
| 10,12 | 2.514 | 2.354–2.673 | 1.372 | 4.487 |
| 12,14 | 2.657 | 2.167–4.238 | absent | 2.125 |
| 8,12 | 2.290 | 2.220–2.364 | 2.290 | 2.290 |
| 10,14 | 2.561 | 2.295–2.983 | 2.380 | 2.812 |

At $8,12$ the interpolated roots for $(D_Q,D_Z,D)$ are $(2.790,2.342,2.290)$. In 3000 paired bootstrap trials the central 90% of the **differences** of roots relative to $D$ span $[0.418,0.607]$ for $D_Q$ and $[0.041,0.068]$ for $D_Z$. The first increment of successive two-site crossings spans $[0.181,0.604]$, the next $[-0.389,1.649]$. These percentiles quantify sampling variability conditional on the selected grid, not uncertainty in extrapolation or curvature between grid points. I resample disorder rows with replacement keeping all translates, levels and fields together, pairing shared prefixes and resampling unshared rows separately. For simultaneous contrasts I stratify at 24 common rows across all sizes. Percentiles exclude unbracketed replicates. The retained fraction was at least 0.997 for these contrasts.

For comparison, the field at which the mean reaches a fixed level of $1/2$ is $2.277,2.205,2.285,2.360$ in increasing size order. The size-intersection rule gives more evidence of upward motion than this level rule. The final step has poor precision, the block prescription matters and there is only **one** exactly commensurate pair. Even a reliable finite-size crossover does not establish a thermodynamic transition.

## Reproduction

Run `python -B -I -X utf8 check.py` with Python 3.10+, NumPy and SciPy. [Code](check.py) uses real symmetric sparse shift-invert diagonalization, checks residuals and orthogonality, and compares the selected eigenvalues with dense spectra for a draw at each field at sizes 8 and 10. For each charge sector it forms the amplitude matrix labelled by block and complement words. Multiplying by its transpose gives the corresponding reduced block. The seed, all grid fields, bootstrap conventions and output are supplied. Finite precision and sparse targeting are numerical checks, not a proof that no level was missed in any sample.
