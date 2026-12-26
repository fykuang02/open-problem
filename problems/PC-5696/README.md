# PC-5696 · Signed negative-overlap corrections and a crossing-order test

**Partial result.** I specify a four-replica intervention on the measured zero mode. Its effect is signed, even at fixed overlap histogram and fixed replicon spectrum. A positive inflation of the squared reduced correlation length that decreases with size and accounts for the entire crossing displacement predicts the wrong crossing order for the two smaller six-dimensional size pairs under the usual crossing orientation. In five dimensions a linear inverse-propagator extrapolation cannot serve as a positive background at the reported crossing temperatures if the fitted intercepts have their indicated signs. The actual signed tail terms at those temperatures still need joint replica data.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005696/) · [Five dimensions, Eqs. 2, 5, 7 and 20, Figs. 5–7 and Tables 6–7](https://arxiv.org/pdf/2510.14446) · [Six dimensions, Figs. 2–3 and Table I](https://arxiv.org/pdf/2306.00569). Both studies use $h=0.075$. Their quotations of fitted errors are treated below as sensitivity scales.

## 1. A defined removal and its exact estimator

At fixed disorder draw independent equilibrium replicas $s^a$, let $K_{ab}=N^{-1}s^a\cdot s^b$ and denote the overlap kernel by $K$. For a symmetric kernel $A(s,t)$ define
$$
 \mathcal P A=A-\langle A\mid s\rangle-\langle A\mid t\rangle+\langle A\rangle.
$$
This orthogonally projects onto kernels with zero conditional means in each variable. Disorder averaging is **after** the projection. Define
$$
 B(A,C)=\mathbb E\left\langle A_{12}C_{12}
                   -2A_{12}C_{13}+A_{12}C_{34}\right\rangle
       =\mathbb E\langle(\mathcal P A)(\mathcal P C)\rangle .
$$
Expanding $\mathcal P K=N^{-1}\sum_x(s_x-m_x)(t_x-m_x)$ gives exactly $G_R(0)=NB(K,K)$ with the susceptibility convention in the question.

A histogram of $K_{12}$ supplies only the first of three terms. To remove negative values from the zero-mode **estimator**, replace $K$ by $U=\max(K,0)$ before centering, keeping all nonzero modes unchanged. This defines a diagnostic, not a modified Gibbs state. Write $V=\max(-K,0)$. The signed loss is
$$
 \Delta_0=G_R(0)-G_{\rm clip}=N\{B(V,V)-2B(U,V)\},\qquad
 G_{\rm clip}=NB(U,U).                                           \tag{1}
$$
With $a(s)=\langle V\mid s\rangle$, $b(s)=\langle U\mid s\rangle$, the ratio $\Delta_0/N$ equals
$$
 \mathbb E\big[
 \langle V^2\rangle-2\langle a^2\rangle+\langle a\rangle^2
 +4\langle ab\rangle-2\langle a\rangle\langle b\rangle
 \big].
$$
The interference term is of neither fixed sign nor fixed relative size. Setting all replica means to disorder averages in this expression would introduce another error.

If only the histogram and $G_0=G_R(0)$ are available, write $M=N\mathbb E\langle V^2\rangle$. Orthogonality and the triangle inequality give
$$
 (\sqrt{G_0}-\sqrt M)_+^2\le G_{\rm clip}\le(\sqrt{G_0}+\sqrt M)^2.       \tag{2}
$$
With per-sample histograms one can subtract $N\mathbb E\langle V\rangle^2$ from $M$. Given a proposed corrected crossing value $x$ of $(\xi_2/L)^2$, the necessary histogram budget at each size is
$$
 M\ge\left[\sqrt{G_0}-\sqrt{G_1(1+c_L x)}\right]^2,\qquad
 c_L=4L^2\sin^2(\pi/L),\qquad G_1=G_R(k_1).
$$
Disjoint allowed $x$ intervals at a temperature rule out restoration of a crossing there by this intervention.

## 2. A concrete nonidentifiability witness

Consider two laws on eight Ising spins. Put mass $5/9$ on all plus and mass $1/9$ on each of four configurations described by their sets of minus sites.

| Law | First | Second | Third | Fourth |
|---|---|---|---|---|
| A | 2,3,4 | 5,7 | 1,2,4,5 | 2 |
| B | 3,8 | 3,4,6 | 5 | 1,3,5,8 |

Independently for each disorder sample draw a uniform permutation of the sites and use it for all replicas. Each law gives counts $(2,12,16,12,10,29)$ out of 81 for $q=(-1/4,0,1/4,1/2,3/4,1)$. Both give $G_0=3680/6561$ and mean diagonal squared covariance $1816/6561$. Permutation symmetry then fixes every nonzero Fourier mode to $3616/15309$. Yet (1) gives
$$
 \Delta_0^{\rm A}=179/6561,\qquad \Delta_0^{\rm B}=-1/6561.
$$
These are exact finite sums, checked both by centering the matrix and by summing four replicas. This example isolates an information problem in using the two marginal observables. The two laws are not presented as nearest-neighbor EA Gibbs states. Extra identities from that model could provide additional constraints.

There is also a check in the EA model itself at $\beta=0$. Then $G_0=1$ and the mean of $|K|$ conditional on either spin configuration is constant. Since $U=(K+|K|)/2$, symmetry makes the two projected summands orthogonal. Thus
$$
 \Delta_0=\tfrac12+\tfrac N4\left(2^{-2m}\binom{2m}{m}\right)^2,\qquad
 m=\lfloor N/2\rfloor .
$$
The central binomial expression is $\langle|K|\rangle$, obtained by telescoping the binomial sum on positive magnetizations. For the actual $N=L^d$ in both studies the loss is between 0.65914 and 0.65917 at this endpoint. A large raw clipping loss can exist without any crossing anomaly. It even produces an unphysical negative squared length here. A sign test and a size difference matter.

## 3. Tests at the published sizes

Use $X_L=(G_0/G_1-1)/c_L$ and $Y_L=\Delta_0/(c_L G_1)$. The corrected estimator is $X_L-Y_L$. In particular a tail weight decreasing in $P(q)$ does **not** imply a decreasing $Y_L$, which contains $N$, centering and the measured nonzero mode.

**Six dimensions.** Test the following restricted hypothesis for $L<L'$.

1. At the measured $R_{12}$ crossing $T_R$ the corrected squared lengths coincide.
2. At that temperature the smaller system has at least as large a signed inflation, $Y_L\ge Y_{L'}$.
3. A single crossing of $X_{L'}-X_L$ separates positive values on its cold side from negative values on its hot side over the comparison interval.

The first two conditions imply $X_{L'}-X_L=Y_{L'}-Y_L\le0$ at $T_R$, so the third forces $T_\xi-T_R\le0$. Table I instead gives

| Pair | $T_\xi-T_R$ | Range moving each input by two quoted errors |
|---|---:|---:|
| 5,6 | 0.212 | 0.172 to 0.252 |
| 6,7 | 0.070 | 0.008 to 0.132 |
| 7,8 | −0.050 | −0.170 to 0.070 |

Thus the conjunction fails for the two smaller pairs under the tabulated shifts. This leaves, among other possibilities, a **suppression** that relaxes with size, or ordinary finite-size corrections already separating the corrected crossings. The error boxes are not confidence intervals. Fig. 2 gives histograms at different inverse temperatures for $L=6,8$, not joint replica moments at the crossings.

**Five dimensions.** The inverse-propagator intercept from the two nonzero momenta is
$$
 A=2/G_1-1/G_2=(2-R_{12})/G_1,
$$
since their squared lattice momenta are in ratio two. Thus $A=0$ is exactly an $R_{12}=2$ threshold, distinct from a crossing between sizes. For all seven pairs of Table 6, $T_R$ is below both fitted zero temperatures of Table 7 at central values. The differences $\min_i T_0(L_i)-T_R$ are nonnegative even at independent two-error endpoints using the **temperature** entries as printed, with equality for 8,9. If $A$ changes from negative to positive on heating with no other zero in between, the central crossings have negative $A$ at both sizes. Subtracting a positive tail contribution from $G_0$ cannot give a physical finite positive background $1/A$ there. This concerns the choice of background. It does not invalidate using the intercept zero for a temperature extrapolation.

## 4. Measurement needed

Use four equilibrated replicas, average all ordered distinct permutations of (1) per sample and temperature, and bin by disorder sample together with $G_0,G_1,G_2$. For each paired resample recompute both crossings and the difference $Y_{L'}-Y_L$ at $T_R$. A zero-mode explanation must reproduce its observed sign and magnitude without readjusting the nonzero-mode crossing. The two papers' displayed marginal summaries do not give these terms. The full five-versus-six-dimensional cause remains unresolved.

Run `python -B -I -X utf8 check.py` with the standard library. [Checks](check.py) · [Output](check_output.txt) · [Record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
