# PC-15749 · A critical dual-Haar estimate from the two-edge phase records

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015749/). **Partial result.** I derive a nonnegative two-edge observable with cancellation of the bulk, boundary and central-charge terms. Its measurement protocol uses a bounded single-bit statistic. For maximally mixed initialization a finite-time bias bound requires no mixing-time hypothesis. The conversion to a dimension uses the conformal strip expansion of [Kumar et al., Eq. (6)](https://arxiv.org/abs/2310.03078) and stated boundary assumptions. At the published $p_c\simeq0.14$, the equal-weight linear $1/L$ extrapolation on $L=5$ through 9 gives **$h_{f|a}=0.02238\pm0.00027$** (one record-sampling standard error), with an additional worst-case time bias of 0.00744 on this fitted intercept. This is below Kumar et al.'s 0.05(1). Alternative spatial corrections give 0.0185 to 0.0301. Short strips and uncertainty in the scaling form preclude treating the difference as a determination of distinct exponents.

## 1. A finite-circuit identity

Use the open chain and the random gates in the question. Use dephasing at the end of each period. Write $T$ for the number of periods, $U$ for the entire gate sequence and measurement-location mask, and $M$ for the observed projective outcomes. With both ends dephased one can generate the experiment using independent fair bits $X_t,Y_t$ placing $Z^{X_t}$ on the left and $Z^{Y_t}$ on the right after period $t$. Put $X=X_{1:T}$ and $Y=Y_{1:T}$. This is the random-unitary representation of the unobserved channel. The bits are independent **before** conditioning on $M$.

Let $H_{ij}(T)=H(M\mid U)$ in the experiment with boundary types $i,j\in\{f,a\}$, in nats. Thus these quantities include the average over $U$. For any realization of $X$, absorb the known phases into subsequent gates acting on the leftmost site. They commute through intervening $Z$ measurements. Any trailing phase disappears under the trace. Right multiplication by the fixed local unitaries preserves the independent Haar measure, including the independent local rotations in the dual-unitary ensemble. The same holds simultaneously on both sides, including if they hit a common gate. Hence under the two-dephaser law
$$
 H(M\mid U,X)=H_{fa}(T),\quad
 H(M\mid U,Y)=H_{af}(T),\quad
 H(M\mid U,X,Y)=H_{ff}(T).
$$
By independence before readout,
$$
 \boxed{I(X;Y\mid M,U)=H_{fa}(T)+H_{af}(T)-H_{aa}(T)-H_{ff}(T).} \tag{1}
$$
The four ensembles in this identity need not be simulated separately. Fixing a single gate realization on the right side without averaging or twisting would generally invalidate (1).

## 2. Steady limit with a finite-time bound

Start in $I/2^L$. Assume iid periods and masks or group layers into iid periods. For each of the four experiments, forgetting all outcomes preserves the maximally mixed state at every period cut for every gate and mask sequence. Therefore
$$
 0\le H_{ij}(s)+H_{ij}(t)-H_{ij}(s+t)\le L\log 2.
$$
The difference is the mutual information of the past and future outcomes conditioned on the whole gate and mask sequence. The past affects the future through the ensemble of chain states at the cut. Its Holevo information is at most $\log(2^L)$, which also bounds information recovered by the entire future record. This argument permits a mixed conditional state at the cut.

Subadditivity gives a rate $r_{ij}=\lim_T H_{ij}(T)/T$. Iterating the complementary inequality for $k$ blocks of length $T$ and letting $k$ increase gives
$$
 0\le H_{ij}(T)-T r_{ij}\le L\log 2 .
$$
In (1) two terms have each sign, so
$$
 \left|T^{-1}I(X;Y\mid M,U)-(r_{fa}+r_{af}-r_{aa}-r_{ff})\right|
 \le 2L\log 2/T . \tag{2}
$$
If comparing to a different initial-state convention one must identify the stationary rate. For the Haar or locally dressed dual-unitary ensemble with a full first matching, any two product pure states give identical averaged entropies by first-gate invariance. The maximally mixed input is a uniform mixture of computational basis states. The entropy difference from their average is between zero and $L\log 2$ by the same Holevo argument. Thus these initializations have identical rates on even chains with that matching.

## 3. Scaling and a bounded estimator

Use isotropic time units in the strip formula. In the numerical experiment below $\Delta=2$ such units per simulation period, so the entropy density is $r_{ij}/(\Delta L)$. Assume at the critical point
$$
 r_{ij}/\Delta=L f_0+s_i^{\rm left}+s_j^{\rm right}
   +\frac{\pi}{L}(h_{i|j}-c_{\rm eff}/24)+o(L^{-1}).
$$
This assumes additive surface terms, the same bulk velocity convention and the dissipative fixed point on each edge. For identical boundaries take $h_{f|f}=h_{a|a}=0$, and take $h_{a|f}=h_{f|a}$ by reflection. Equation (1) then yields
$$
 h_{f|a}=\lim_{L\to\infty}\frac{L}{2\pi\Delta T}I(X;Y\mid M,U)
 \quad\text{whenever }T/L^2\to\infty.
$$
The finite-time contribution to the absolute systematic error is at most $L^2\log 2/(\pi\Delta T)$. The remaining spatial scaling error is not bounded by this calculation. The layer convention is fixed below.

A direct Monte Carlo estimator follows from the chain rule. Sample the full experiment including the hidden bits, and select $J$ uniformly from $1,\ldots,T$. With $h_2$ the binary entropy in nats, compute
$$
 Z=h_2(\Pr(X_J=1\mid M,U,X_{<J},J))
 -h_2(\Pr(X_J=1\mid M,U,X_{<J},Y,J)).
$$
Then $\mathbb E Z=T^{-1}I(X;Y\mid M,U)$ and $|Z|\le\log 2$. For each posterior, propagate the observed unnormalized density matrix twice with $X_J$ fixed to zero or one. Apply prescribed phases for revealed bits and ordinary dephasing for the remaining unknown bits. The two final traces normalize to the desired probabilities. This needs four passes and storage for a fixed number of chain density matrices, exponential in $L$ but without an ancillary Hilbert space growing with $T$. Samples of $Z$ may have either sign. For $N$ independent records including independent gates and masks, Hoeffding bounds the Monte Carlo contribution to the scaled estimate by
$$
 \frac{L\log 2}{2\pi\Delta}\sqrt{2\log(2/\delta)/N}
$$
with confidence at least $1-\delta$ in exact arithmetic. Reusing the same circuit requires a separate treatment of the gate average.

## 4. Independent critical-point simulation

I use the dual-Haar ensemble in [Kumar et al., Sec. V, Eqs. (15)–(16), Table I and Eq. (D3)](https://arxiv.org/pdf/2310.03078). Number sites from zero. A period consists of a matching on bonds starting at even sites, followed by one on bonds starting at odd sites. **After each matching**, measure each site independently in $Z$ with probability 0.14, including idle ends. Dephase the selected ends after the second layer and its measurements. Gates are independently dressed on both sides by four Haar SU(2) rotations with core

$
V(J)=\exp[-i(\pi/4)(XX+YY+JZZ)],\qquad J\sim{\rm Unif}[0,\pi).
$

Global phases cancel in the density update. This core swaps the odd-parity pair with a phase and acts diagonally on the even pair. Its space-time reshuffling is also unitary. The independent rotations and measurement mask preserve the statistical exchange of the two bulk directions. In the paper's convention the bulk anisotropy is one, the spatial lattice spacing is one, and Appendix D counts **one matching and its measurements** as one timestep. The two-layer period thus advances isotropic time by $\Delta=2$. The dissipator is a boundary insertion once per period and does not rescale the bulk metric. For either parity of $L$ each end participates in one gate per period. Inserting dephasing on an adjacent idle layer is equivalent because intervening edge measurements are in $Z$.

### Evaluating the posterior information with likelihoods

For the full record write $q_{ff}=P(M\mid U,X,Y)$, $q_{af}=P(M\mid U,Y)$, $q_{fa}=P(M\mid U,X)$ and $q_{aa}=P(M\mid U)$. Then

$
I(X;Y\mid M,U)=\mathbb E\log\frac{q_{ff}q_{aa}}{q_{af}q_{fa}} .
$

Sample the phases and absorb them simultaneously into later gates. The transformed gates are again independent with their original law. In every likelihood an unknown phase stays uniformly distributed after XOR with the absorbed one. Thus one may generate outcomes from the free filter and feed **the same outcomes and gates** into the other three density filters. Each unknown edge bit zeros the corresponding off-diagonal blocks once per period. The filters give predictive probabilities before every revealed measurement. For that bit use the expected log ratio, summing over its two outcomes with weights from the free filter. Draw the outcome from that filter for the subsequent updates. This conditional averaging preserves the expectation by the tower property and avoids estimating dephasing averages by a finite trajectory sample. The log score differs from the bounded statistic of Section 3, whose Hoeffding interval does not apply here. [An independent enumeration of hidden phase histories](filter_check.py) agrees with the density filters on a three-site record with nonzero contrast ([output](filter_output.txt)).

Start each record independently from the maximally mixed state. Take $T=64 L^2$ periods and use both halves, including the transient. The table gives the scaled estimate $L I/(4\pi T)$, its sample standard error across independent whole records, and separately normalized scores for the first and second halves without resetting the filter. The input critical probability is fixed from the literature. I do not re-estimate it on these short strips.

| $L$ | $T$ | records | estimate | SE | first half | second half |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 256 | 32 | 0.005146 | 0.000140 | 0.005196 | 0.005096 |
| 3 | 576 | 32 | 0.008024 | 0.000121 | 0.007974 | 0.008073 |
| 4 | 1024 | 32 | 0.010345 | 0.000116 | 0.010173 | 0.010516 |
| 5 | 1600 | 32 | 0.012310 | 0.000106 | 0.012276 | 0.012343 |
| 6 | 2304 | 32 | 0.013769 | 0.000083 | 0.013790 | 0.013748 |
| 7 | 3136 | 32 | 0.014908 | 0.000095 | 0.014749 | 0.015066 |
| 8 | 4096 | 32 | 0.015986 | 0.000086 | 0.015973 | 0.015998 |
| 9 | 5184 | 3 | 0.016878 | 0.000155 | 0.016834 | 0.016922 |

By (2) the absolute full-run time bias per size is at most $\log 2/(128\pi)=0.001724$ independent of mixing. Choosing $T$ proportional to $L^2$ enforces this fixed tolerance. It would take a growing proportionality factor for an asymptotically exact limit. Observed first-to-second changes are below 1.5 paired standard errors throughout. The three records at 9 sites give a fragile standard error. I therefore use equal weight per length and repeat without that point.

### Spatial extrapolation and comparison

A finite boundary displacement in an inverse-width strip term would produce a leading $1/L$ correction to the scaled score. This motivates a linear intercept as a working estimate. Let $w$ be its row in the least-squares pseudoinverse. Propagate independent record errors as $\sqrt{\sum w_L^2{\rm SE}_L^2}$ and the separate time bound as $\|w\|_1\log 2/(128\pi)$.

| sizes | correction powers of $1/L$ | intercept | record SE | time ceiling | RMS residual |
|---|---|---:|---:|---:|---:|
| 5–9 | 1 | 0.02238 | 0.00027 | 0.00744 | 0.000135 |
| 5–8 | 1 | 0.02193 | 0.00027 | 0.00857 | 0.000094 |
| 6–9 | 1 | 0.02301 | 0.00041 | 0.01000 | 0.000082 |
| 4–9 | 1, 2 | 0.02484 | 0.00081 | 0.02567 | 0.000054 |
| 5–9 | 1/2 | 0.03013 | 0.00053 | 0.01460 | 0.000068 |
| 5–9 | 2 | 0.01852 | 0.00014 | 0.00386 | 0.000267 |

The two halves separately give 0.02228 and 0.02247 for the first row. The rigorous time ceiling there is smaller than the 0.02762 difference to the central published value. The quadratic fit amplifies time uncertainty substantially. The slower correction fits these widths at least as well as the linear one, so the record error alone severely understates extrapolation uncertainty. The corrections in this table are sensitivity models, with no guarantee that the true asymptote lies between the intercepts. These data give a **lower point estimate** than the published 0.05(1) and do not resolve the discrepancy. Sources of uncertainty include the input critical probability, preasymptotic widths, boundary corrections and the assumption that both equal-boundary strips have zero lowest dimension.

[Simulation](critical.py) · [records 2–7](strips.txt) · [8](eight.txt) · [9](nine.txt) · [fit script](fit.py) · [fit results](fit_output.txt). Raw columns are length, periods, replicate index, first-half score and second-half score. With Python 3.14, NumPy, Numba 0.67 and threadpoolctl, the commands are

```text
python -B -I filter_check.py
python -B -I critical.py 2 3 4 5 6 7 > strips.txt
python -B -I critical.py 8 > eight.txt
python -B -I critical.py 9 > nine.txt
python -B -I fit.py
```

Filters require $O(4^L)$ memory per record. The two largest sizes dominate runtime. The fit can be reproduced separately from the saved records.

## Check and limits

The [finite example](check.py) computes joint posteriors for three periods. It averages over an explicit local phase orbit so the entropy identity can be tested exactly up to rounding, without replacing an ensemble average by one generic gate. It checks the bounded-statistic identity independently by summing conditional entropies. The example does not test critical scaling, and the time bound alone does not distinguish Haar and percolation exponents. See [output](check_output.txt) and [work log](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
