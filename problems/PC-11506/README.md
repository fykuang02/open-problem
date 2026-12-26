# PC-11506 · Which activity revival survives a fixed cohort?

**Partial experimental answer to [the directed-ring question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011506/).** The alternating initial condition gives a rise in activity even in a fixed group of trajectories, chosen once by survival to $1.10L$. The population average with dead runs retained falls over the same interval. Placing exactly half as many particles as sites independently within each block of 32 sites largely restores the rise relative to fully random placement. This separates a change in the composition of the surviving sample from a rise in the surviving trajectories themselves. There is no derivation here of a limiting peak location or singularity.

## Measurements

[Dickman, Rolla and Sidoravicius, Sec. 3, Figs. 4–5](https://arxiv.org/pdf/0910.2725#page=10) give the transient activity curves and report the speed of the activity band. We follow the ARW2 rule of the question, on the unit-time-per-awake-particle clock. Write $A(u)$ for the awake count at physical time $Lu$. Hold each count for $1/n$ time units before the next update, where $n$ is the current count, and hold zero forever. All starts have $L/2$ awake particles. The three preparations are

- alternating, one particle at every even site,
- random, independent uniform positions with replacement,
- balanced, independent uniform positions with replacement within each disjoint block of 32 sites, 16 particles per block.

Define $X(u)=\mathbb E A(u)/\sqrt L$, $s(u)=\mathbb P(A(u)>0)$ and $Y(u)=X(u)/s(u)$. The plotted observable in the question is $Y$. For $a=0.30$, $b=0.80$ the exact decomposition is
$$
 Y(b)-Y(a)=\frac{X(b)-X(a)}{s(b)}+
 Y(a)\left(\frac{s(a)}{s(b)}-1\right).
$$
For example, at $L=4096$ with alternating start the two terms are $-0.625$ and $+0.794$. Thus the sign of the rise in this decomposition depends on removing dead runs. Neither term by itself describes the evolution of a fixed surviving trajectory.

We therefore also use the **same** trajectories at every observation time,
$$
 Z(u)=\mathbb E[A(u)/\sqrt L\mid A(1.10)>0].
$$
Measure both $Z(b)-Z(a)$ and the local contrast $Z(0.80)-[Z(0.75)+Z(0.85)]/2$. Uncertainties below are one standard error of paired differences over independent simulated runs, estimated within the indicated population. The times are fixed from the scale of the reported peak. These are pointwise errors, with no uncertainty assessment for a peak chosen by searching the data.

| $L$ | start | runs kept / total | $X(b)-X(a)$ | $Z(b)-Z(a)$ | local contrast |
|---:|:---|---:|---:|---:|---:|
| 256 | alternating | 3303 / 16384 | −0.202 ± 0.004 | 0.232 ± 0.010 | 0.018 ± 0.004 |
| 256 | random | 3664 / 16384 | −0.442 ± 0.005 | −0.051 ± 0.010 | 0.002 ± 0.004 |
| 1024 | alternating | 1600 / 8192 | −0.198 ± 0.006 | 0.242 ± 0.015 | 0.023 ± 0.005 |
| 1024 | random | 1758 / 8192 | −0.429 ± 0.006 | −0.056 ± 0.014 | 0.004 ± 0.005 |
| 1024 | balanced | 1585 / 8192 | −0.206 ± 0.006 | 0.254 ± 0.015 | 0.022 ± 0.006 |
| 4096 | alternating | 549 / 3072 | −0.200 ± 0.009 | 0.236 ± 0.025 | 0.020 ± 0.009 |
| 4096 | random | 630 / 3072 | −0.419 ± 0.010 | −0.011 ± 0.024 | −0.001 ± 0.008 |
| 4096 | balanced | 588 / 3072 | −0.190 ± 0.009 | 0.286 ± 0.024 | 0.030 ± 0.008 |

The positive alternating-start contrast persists when entry and exit from the sample are excluded. Conditioning on future survival can still favour trajectories with a large revival. This measurement makes no claim about a typical run drawn without conditioning or about every individual run.

## What disorder was removed?

Let $S=\sum_j\exp(2\pi i x_j/L)$ at initialization. With independent placements of $B/2$ particles in each block of even length $B$ dividing $L$, the expectation vanishes because the mean occupation is uniform. Summing the variances of independent phasors gives
$$
 \mathbb E|S|^2=\frac L2\left[1-
 \left(\frac{\sin(\pi B/L)}{B\sin(\pi/L)}\right)^2\right].
$$
This follows by summing a geometric progression over one block. The random start has $B=L$. The balanced start has $B=32$, reducing the first-mode power by a factor of order $(32/L)^2$ while retaining multiple occupancy and a disordered local arrangement. Alternation has exactly zero first mode for these sizes. The balanced experiment shows that strict local alternation is dispensable at the tested sizes. It changes other modes and local statistics as well, so this comparison does not assign causation to the first mode.

## Travel time and a drift check

On the fixed group define $z(u)$ as the mean of $\exp(2\pi i x_j/L)$ over awake particles. For each run average $z(u+0.10)\overline{z(u)}$ over $u=0.30,0.40,0.50,0.60$ to give $W$. Report the principal phase velocity $\arg(\overline W_{\rm runs})/(0.2\pi)$, with the bar here denoting the sample mean. The standard error uses the linearized phase fluctuation $\operatorname{Im}(W/\overline W_{\rm runs})$. A profile translating rigidly rightward at constant speed $v$ would give $v$ modulo 10. In general this measures the propagation of a Fourier component and weights the more coherent intervals more strongly.

At $L=4096$ the alternating, random and balanced speeds are respectively $1.202\pm0.003$, $1.171\pm0.004$ and $1.196\pm0.003$, with mean $|z|$ above 0.93 in all three cases. The associated extrapolated lap times in units of $L$ are 0.832, 0.854 and 0.836. The grid maximum of $Y$ within $[0.60,0.90]$ occurs at 0.82 for the alternating start and 0.83 for the balanced start. The proximity is consistent with one circuit. A comparably coherent moving mode occurs for the random start without comparable fixed-group growth. Its shallow grid maximum varies with size. A phase speed alone supplies neither a revival amplitude nor a cusp law.

For a check independent of phase tracking, write $I$ for the indicator that the selected particle is alone and $J$ for a sleeping target. The conditional expected increment of the awake count given that selection is
$$
 (1-I/2)J-I/2.
$$
A successful hop contributes $J$, a sleep contributes $-1$. Whether the next update time lies in $(La,Lb]$ is known before the coin toss. The number of updates is bounded since each costs at least $2/L$. Thus the expected sum of these drifts divided by $\sqrt L$ is exactly $X(b)-X(a)$, before conditioning. The program verifies the wake-minus-sleep balance trajectory by trajectory and reports the residual relative to this drift, including its sampling error. The drift formula cannot be applied unchanged after selecting future survivors.

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with NumPy and Numba. The output columns for each time series are 0.30, 0.60, 0.70, 0.75, 0.80, 0.85, 0.90, 1.00 and 1.10. Block zero denotes alternating. The code uses a single thread and fixed seeds.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numba 0.67.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
