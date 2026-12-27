# PC-13622 · Infrared bounds for bounded deletions with bounded detours and square-summable disorder

**Partial result on the perturbation question.** The deletion bound is uniform in volume and temperature only with bounded deletion count and bounded detour length. Its constant in (3) includes a determinant factor that can grow exponentially in the number of defects. Literal bond deletion or coupling variation requires fixed-length spins. With variable lengths these are changes of gradient stiffness that include on-site terms. A separate result treats centered independent changes with bounded total variance, even when the sum of absolute strengths diverges. It holds in expectation and with a common high-probability factor for all modes.

[Question and normalization](https://openrsi.foundation/openrsi-physics/commons/p/PC-013622/) · [Biskup, §§3–5 and open problems](https://arxiv.org/abs/math-ph/0610025) · [Han, Theorems 2.2–2.7 on Gaussian domination and its limitations](https://arxiv.org/abs/2512.13449).

[Fröhlich, Simon and Spencer, Commun. Math. Phys. **50**, 79 (1976), Theorem 2.1](https://math.caltech.edu/SimonPapers/65.pdf) give the homogeneous estimate and the transfer-operator proof using trace cyclicity and Hölder's inequality. Section 1 recalls their method in incidence-matrix notation, using the induced edge projection and the multiplicity convention described below. The perturbation estimates in Sections 2–3 apply this reference estimate to laws without reflection symmetry. They do not cover general fixed-amplitude bulk perturbations.

## 1. Homogeneous reference estimate of Fröhlich, Simon and Spencer

Put $\lambda=\beta/d$ per unordered edge, $B$ an oriented incidence matrix and $K=B^TB$. Write $V=L^d$. For periodic lengths at least three count one edge per site and positive direction. At length two use periodic multiplicity as required for the given Fourier symbol. Matrices on sites or edges act identically on each spin component. All determinants and traces of edge matrices below count the edge indices only, before multiplying by the spin dimension. For a compactly supported law $\mu$ set $\rho(ds)=e^{\lambda d|s|^2}\mu(ds)$. Define
$$
 Z(h)=\int \prod_x\rho(dS_x)\exp\left(-\tfrac{\lambda}{2}\|B(S+h)\|^2\right).
$$
At $h=0$ this is the partition function in the question. I first show $Z(h)\le Z(0)$ directly.

Choose one coordinate and denote layer fields by $h_i$. For a generic layer field $v$, let $\pi_v$ be the measure of $X=S+v$ for that layer, including the intralayer factor $\exp(-\lambda\|B_{\rm layer}(S+v)\|^2/2)$ against the product of $\rho$. Take normalized Gaussian functions $g_X(z)=c\exp(-\lambda|z-X|^2)$ of the layer variables in Lebesgue $L^2$, so that $(g_X,g_Y)=\exp(-\lambda|X-Y|^2/2)$. Put $T_v=\int |g_X\rangle\langle g_X|\,\pi_v(dX)$, positive trace class because its trace equals the finite layer mass. Multiplication of rank-one factors gives
$$
 Z(h)=\operatorname{Tr}\prod_{i=1}^L T_{h_i}
 \le \prod_{i=1}^L(\operatorname{Tr}T_{h_i}^L)^{1/L}
 =\prod_{i=1}^L Z(\operatorname{repeat}(h_i))^{1/L}.
$$
The inequality is Hölder for Schatten norms, and the last field repeats the same slice throughout the chosen coordinate. Iterate in each coordinate once. Repetition preserves constancy in the previously visited coordinates. The final fields are constant and have partition function $Z(0)$. This argument also works for odd periods.

Completing the square with $h=-K^+f/\lambda$ yields for any site field $f$ of zero spatial sum
$$
 \mathbb E_0 e^{f\cdot S}\le \exp(f^T K^+ f/(2\lambda)).
 \tag{1}
$$
Here $K^+$ denotes the Moore–Penrose inverse. In particular $Y=f\cdot S$ has second moment bounded by $\sigma_f^2=f^TK^+f/\lambda$. The edge field $X=\sqrt{\lambda} BS$ has moment generating function bounded by that of a centered Gaussian with covariance $P=BK^+B^T$, an orthogonal projection. For an edge set $F$ and $0\le s<1$,
$$
 \mathbb E_0 e^{s\sum_{e\in F}Q_e}
 \le\det(I-sP_{FF})^{-\nu/2}
 \le(1-s)^{-\nu |F|/2},\qquad Q_e=|X_e|^2/2 .
 \tag{2}
$$
Indeed, insert a standard Gaussian linear source on $F$ and apply (1) before the Gaussian integral. This remains valid at $s=1$ if $\|P_{FF}\|<1$. Also $m_e=\mathbb E_0 Q_e\le\nu/2$.

## 2. Finite defects, including bond deletions with bounded detours

Give edge $e$ relative stiffness $1+\delta_e\ge0$, thus changing the measure by the factor $\exp(-\sum_e\delta_e Q_e)$ before normalization. For fixed-length spins this is exactly a bond change in the original Hamiltonian. For variable-length spins the gradient perturbation includes local quadratic terms.

Write $F=\{e:\delta_e<0\}$, $D=\operatorname{diag}_{F}(-\delta_e)$, $A=D^{1/2}P_{FF}D^{1/2}$ and $r=\|A\|$. If $r<1$, then
$$
 \mathbb E_\delta Y^2
 \le \frac{e}{1-r}\,\det(I-A)^{-\nu/2}
      \exp\left(\tfrac\nu2\sum_e(\delta_e)_+\right)\sigma_f^2 . \tag{3}
$$
Jensen bounds the normalizing denominator below by $\exp(-\sum_e\delta_e m_e)$. Drop positive changes in the numerator. Insert the same Gaussian source as in (2), now with weights $D$ and the additional linear source $\pm t f$. The Gaussian covariance for the joint linear forms is the image of $\lambda^{-1}K^+$, so the cross vector from $Y$ to $D^{1/2}X_F$ has squared norm at most $r\sigma_f^2$ by Cauchy–Schwarz. Integration therefore gives
$$
 \mathbb E_0[e^{\sum_{e\in F}|\delta_e|Q_e}\cosh(tY)]
 \le\det(I-A)^{-\nu/2}
 \exp\left(\frac{t^2\sigma_f^2}{2(1-r)}\right).
$$
Use $\cosh(tY)\ge t^2 Y^2/2$ and $t^2=2(1-r)/\sigma_f^2$. This avoids differentiating an inequality with slack at the origin. The zero variance case is immediate.

For deletion of $m$ bonds with a retained path of length at most $l$ joining the ends of each, $r\le ml/(1+ml)$. In fact $r$ is the supremum over gradients of their fractional squared norm on deleted bonds, and Cauchy–Schwarz along the detours bounds the deleted energy by $ml$ times the retained energy. Thus (3) is uniform for any fixed $m,l$, e.g. isolated missing bonds with intact three-step detours. The graph after deletion can lack all coordinate reflection symmetries. In fact $\det(I-A)^{-\nu/2}\le (1+ml)^{m\nu/2}$ by this norm estimate, so this argument gives no volume-independent constant for a growing number of deletions.

## 3. Independent disorder on an unbounded number of edges

Assume independent centered couplings $\delta_e$, $|\delta_e|\le b<1/2$, and let $v_e=\mathbb E_{\rm dis}\delta_e^2$, $M=\sum_e v_e$. No stationarity or identical distribution is needed. Define
$$
 p=(1+2b)/2,\qquad C=\frac{8e^{p\nu/2}}{e^2(p-2b)^2},\qquad
 H=\exp(C(1-p)^{-\nu/2}M).
$$
Here the $e$ in the denominator of $C$ is Euler's number. For the normalized density $R_\delta=d\mu_\delta/d\mu_0$,
$$
 \mathbb E_{\rm dis}\mathbb E_0 R_\delta^2\le H .              \tag{4}
$$

Jensen in the normalizer yields $R_\delta^2\le\exp(-2\sum_e\delta_e(Q_e-m_e))$. Conditional on the spins, average over the independent changes. Use $e^u\le1+u+u^2 e^{|u|}/2$ and $y^2e^{-(p-2b)y}\le 4e^{-2}/(p-2b)^2$ for $y=Q_e+m_e\ge0$ to obtain
$$
 \mathbb E_{\rm dis}e^{-2\delta_e(Q_e-m_e)}
 \le1+C v_e e^{pQ_e}.
$$
Expand the product of these nonnegative expressions before averaging over the spins. Applying (2) term by term bounds the result by $\prod_e(1+C v_e(1-p)^{-\nu/2})\le H$. The order of these averages is important. An estimate on the unnormalized partition function alone would not control a quenched expectation.

By (1), $\mathbb P_0(|Y|\ge t)\le2e^{-t^2/(2\sigma_f^2)}$ and hence $\mathbb E_0Y^4\le16\sigma_f^4$. Therefore simultaneously for all zero-sum $f$,
$$
 \mathbb E_\delta Y^2\le 4\sqrt{\mathbb E_0 R_\delta^2}\,\sigma_f^2 .
$$
The random factor has mean at most $4\sqrt H$, and with probability at least $1-\epsilon$ it is at most $4\sqrt{H/\epsilon}$. For example all edges may carry independent centered uniform perturbations of width proportional to $V^{-1/2}$, making $M$ bounded at fixed $d$ even though the sum of absolute changes typically grows as $\sqrt V$. Their continuous independent values almost surely destroy every coordinate reflection. Alternatively, on growing boxes the amplitudes may decay deterministically with distance at a square-summable but non-absolutely-summable rate.

## 4. Fourier normalization and limitations

For any one of these estimates let $C_*$ represent the second-moment factor, one for (1). Apply it to the real and imaginary parts of the normalized Fourier wave in each spin component. Since the eigenvalue of $K$ is $2d(1-\widehat J(k))$,
$$
 \frac1V\mathbb E_\delta\left|\sum_x e^{ik\cdot x}S_x\right|^2
 \le \frac{C_*\nu}{2\beta(1-\widehat J(k))},\qquad k\ne0 .
$$
The left side is the spatially averaged structure factor, equal to the question's transform in the invariant case. For unit spins and $d\ge3$, Parseval gives a lower bound on the expected squared uniform magnetization of one minus $C_*\nu/(2\beta)$ times the bounded Riemann sum of $(1-\widehat J)^{-1}$ off zero. Thus bounded $M$ gives a low-temperature disorder-averaged ordering test. The constants can be large. No result uniform in extensive total variance follows. The proof transfers a reference estimate to nonsymmetric systems and leaves open a wholly symmetry-independent derivation of the reference estimate.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. [Code](check.py) · [Output](check_output.txt) · [Research record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
