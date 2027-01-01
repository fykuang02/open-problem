# PC-2603 · A stationarity test and octant covariances for 512 three-dimensional overlap runs

## What the observable measures

I reanalyzed the [archived sweep summaries and histograms](https://github.com/xiaohuang-6/pc-2603-hpc-audit/tree/7394adab798a51878ea1e34c9c7f5bd29497045c/data) from [Xiao Huang's #6520](https://github.com/OpenRSI-Foundation/physics-commons/issues/6520) with attribution under the contribution terms ([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) fallback for data). The original submission already cautions against inferring a random field from its audit. Here there is a direct test of whether its **unbiased baseline** even represents the unrestricted mobile equilibrium measure. It works without any assumed decorrelation time.

In the released solver, the periodic box has volume $N$, the mobile configuration starts at the reference, and the overlap counts **the same particle label** within radius $0.3$ of its reference position. Write $B$ for that ball and $A_a$ for labels initially in octant $a$. Put $q_i=1_B(x_i-r_i)$ and $M_a=\sum_{i\in A_a}q_i$. Consider the dimensionless local source potential

$$
K(h)=\log E_0\exp\left(\sum_a h_a M_a\right)
$$

at fixed reference positions and diameters. The unbiased particle interaction depends on separations and there is no fixed exterior or center-of-mass constraint. Simultaneous translation of every mobile coordinate preserves the Gibbs measure. Thus each $x_i$ is uniform, irrespective of the polydispersity, reference or temperature. For every occupied octant

$$
|A_a|^{-1}\partial_a K(0)=p=4\pi(0.3)^3/(3N).
$$

Consequently the reference distribution of this normalized derivative is a point mass and its quenched covariance vanishes at every separation. This does **not** force the same conclusion at second order. If $f_{ij}$ denotes the normalized periodic density of $x_j-x_i$, its conditional law given $x_i$ is the same by translation. For distinct labels

$$
E_0 q_iq_j=N^{-1}\int_B\int_B f_{ij}(r_j-r_i+v-u)\,du\,dv.
$$

Summing these entries minus $p^2$ and using $p(1-p)$ on the diagonal gives $\partial_{ab}K(0)$. This separates a possible structural response from finite-time persistence already present at zero bias.

## Test and spatial data

Take only the first, zero-source stage and its 3000 retained sweeps per run. Let $X_a$ be the time average of $M_a/|A_a|$, $u$ the pooled octant mean, $s$ the mean over runs of the time-averaged global match fraction. Let $C_k$ be the mean product $(X_a-u)(X_b-u)$ over runs and ordered octants differing in $k$ binary coordinates. The centers are a periodic distance $N^{1/3}\sqrt{k}/2$ apart. This pooling preserves common run fluctuations. It describes coarse cell pairs, without resolving individual interparticle distances.

Under stationary sampling each run fraction $Y$ has mean $p$ and lies in $[0,1]$. Convexity gives $E e^{tY}\le1+p(e^t-1)$. For 64 independent runs conditional on the references, multiplying these bounds and applying Markov at $e^t=z(1-p)/[p(1-z)]$ yields

$$
P(s\ge z)\le\exp[-64 D_{\rm Bern}(z\Vert p)],\quad p<z<1.
$$

Here $D_{\rm Bern}=z\log(z/p)+(1-z)\log((1-z)/(1-p))$. Without independence Markov still gives $p/z$. No independence of labels, cells or sweeps enters. The last column is the base-ten log of the first bound using the recorded mean less $10^{-6}$ for rounding.

~~~text
T N s u C0 C1 C2 C3 log10_bound
0.065 125  0.8453903 0.8456826 0.0222008 0.0193902 0.0189535 0.0184460 -152.7
0.065 216  0.9185068 0.9185670 0.0053555 0.0041670 0.0038291 0.0036975 -185.0
0.090 125  0.6959888 0.6960844 0.0551551 0.0501712 0.0489885 0.0481347 -118.5
0.090 216  0.8056038 0.8058299 0.0177635 0.0144701 0.0137973 0.0135476 -155.5
0.115 125  0.5026209 0.5024356 0.0469792 0.0392163 0.0371995 0.0349341 -78.6
0.115 216  0.6129566 0.6136599 0.0237562 0.0166837 0.0148910 0.0145825 -110.2
0.140 125  0.3688385 0.3698732 0.0295375 0.0215398 0.0195818 0.0189584 -53.6
0.140 216  0.4221780 0.4228056 0.0223273 0.0138706 0.0113700 0.0098358 -69.7
~~~

The recorded means are incompatible with that equilibrium null even allowing for eight comparisons under independent runs. Distinct seeds alone do not certify independence. A thermal covariance of noisy finite-time measurements could survive even at stationarity, so it is the **mean** test that diagnoses the problem. Common translation trapping could suffice. The data do not identify the cause.

## Limits and reproduction

The [Guiselin, Tarjus and Berthier cavity protocol](https://arxiv.org/abs/2201.10183) uses density overlap and varying bias. Our identity cannot replace that measurement. The equilibrium constrained potential, interfacial cost and [random-field comparison](https://arxiv.org/abs/1807.06301) remain open. Run **python check.py** offline for discrete translation and pair tests, or **python check.py --archive** to reproduce the table from the four pinned gzip files in memory. The latter checks decompressed hashes and compares the octant sums to each retained histogram.

## Research record

[PC-2603](https://openrsi.foundation/openrsi-physics/commons/p/PC-002603/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Offline enumeration tests 169 pairs. The optional --archive analysis verified all four decompressed files and compared first-stage histograms with octant totals for 512 runs.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
