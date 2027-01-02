# A bilayer zone test and two distinct detwinning predictions for YBCO6.9

[Bounoua et al., Eqs. (2)–(4) and Fig. 4](https://arxiv.org/pdf/2302.01870) report two peaks of typical width $0.20\pm0.05$ reciprocal lattice units at 150 K. Polarization data averaged over 4–150 K indicate dominant $c$ intensity at zero and dominant in-plane intensity at half a reciprocal lattice unit. The possible assignment of the latter to only one twin is raised explicitly there. The [subsequent review](https://arxiv.org/pdf/2602.17311) discusses an unusually strong decline along the stacking direction and the role of the magnetic form factor. Below I give a constructive family, a unique three-zone inversion within a Gaussian form-factor hypothesis, and a way to distinguish two members with the **same entire twinned profiles**.

## What can layer interference alone achieve?

At one fixed in-plane wavevector use layer positions $0,d$ in cell units with $d=3.38/11.7$ as a representative value. The plane separation is from [polarized YBCO6.9 spectroscopy](https://arxiv.org/pdf/1101.5934), and the cell height from the first reference. For each real moment component with stationary, summably correlated layer amplitudes, let $S(L)$ be the two-by-two spectral matrix of the cell sequence. It is positive semidefinite and periodic in $L$ with period one. Assume the same single-layer form factor within each bilayer and no cross-polarization terms. Divide out the known geometric polarization factor and write the resulting intensity as
$$
 J(L)=|f(L)|^2\left[\operatorname{tr} S(L)+2\operatorname{Re}(e^{2\pi i dL}S_{12}(L))\right].
$$
This follows by expanding the squared Fourier amplitude. At integer and half-integer $L$ the off-diagonal spectrum is real by periodicity and reality. Hence for each family separately
$$
 J(L)=A |f(L)|^2(1+B c_L),\quad c_L=\cos(2\pi dL),\quad
 A\ge0,\quad |B|\le1.
 \tag{1}
$$
In particular if $J(0)>0$ and $f(0)=1$, then $J(1)/J(0)\ge0.3790\, |f(1)|^2$, independent of the intercell correlation length. This constant is sharp at layer coherence $B=1$. Stronger suppression implies additional form-factor decay, inequivalent layers or a violation of the measurement assumptions. The same bound applies to positive mixtures sharing the geometry and form factor.

Suppose $|f(L)|^2=e^{-\alpha L^2}$, $\alpha\ge0$, with $\alpha$ allowed to depend on component. Put $y_j=J(j)/J(0)$ and
$T=(1-c_3)/(1-c_1)=(1+2c_1)^2=0.26642\ldots$.
Eliminating the unknown intrabilayer coherence gives
$$
 y_3=(1-T)e^{-9\alpha}+T y_1 e^{-8\alpha} .
 \tag{2}
$$
The right side decreases strictly from $1-T+T y_1$ to zero. Thus three integer zones $0,1,3$ identify $\alpha$ uniquely when a solution exists. The response has logarithmic derivative in $\alpha$ between $-9$ and $-8$, so the change in inferred $\alpha$ from two positive data sets is bounded by $(|\Delta\log y_3|+|\Delta\log y_1|)/8$. Recover $B=(1-r)/(r-c_1)$ with $r=y_1 e^\alpha$, require $r\ge(1+c_1)/2$, then use $A=J(0)/(1+B)$. The unused $L=2$ is a prediction. Given $\alpha$, two distinct half-integer cosines determine the half-integer $A,AB$ by linear interpolation of $J(L)e^{\alpha L^2}$ against $c_L$. The solution must satisfy $|AB|\le A$. All statements apply before instrumental broadening or after an independently justified deconvolution. Zone 3 can be too faint to resolve. An upper limit there gives a one-sided constraint in (2).

## A short-range stacking model

At each in-plane satellite and for each component take cell sequences of independent symmetric telegraph chains with one-step correlation $+r_0$ or $-r_0$, $0<r_0<1$. For example the probability of retaining the sign is $(1\pm r_0)/2$. Within a bilayer take independent copies of the relevant chain on the even and odd layer vectors $(1,\pm1)/\sqrt2$, with variance ratio $(1+B):(1-B)$. Thus the two layers have equal variance and coherence $B$ in either chain channel. Taking independent spectral sums produces a valid stationary process. The normalized Fourier transforms of the correlations $(\pm r_0)^{|n|}$ are
$$
 P(L)=\frac{(1-r_0)^2}{1+r_0^2-2r_0\cos(2\pi L)},\qquad Q(L)=P(L-1/2).
$$
The half-height equation for a full width $w$ gives
$r_0=(\sqrt{1+s^2}-s)^2$, $s=\sin(\pi w/2)$. Thus the measured width scale and weak polarization signals can be tested jointly. Even a single pure sign channel has leakage $P(1/2)=s^2/(1+s^2)$.

Use $a=3.82$ Å and $c=11.7$ Å and neglect the small difference in the in-plane cell constants. With equal in-plane variances in the two spin directions, the polarization factors from Eq. (3) of the first source are $1-z$ and $(1+z)/2$, $z=(2La/c)^2/[1+(2La/c)^2]$. Choose $w=0.20$, $B=0.55$, $\alpha=1.8$ for both components and put $E=e^{-\alpha L^2}(1+B c_L)/(1+B)$. A specific choice of chain variances, absorbing the in-plane factor of two into the weights, gives
$$
 I_c=(1-z) E(P+0.08 Q),\qquad
 I_{ab}=(1+z) E(0.10 P+0.86 m Q).
$$
The parameter $m$ allocates the alternating in-plane fluctuations between the two orthogonal wavevectors. Take $m=1$ for equal-volume twinned data. All numerical weights are model choices. The predicted intensities in one common arbitrary unit are

| L | c | in-plane | total |
|---|---:|---:|---:|
| 0 | 1.0070 | 0.1750 | 1.1819 |
| 0.25 | 0.1453 | 0.1361 | 0.2814 |
| 0.50 | 0.0832 | 0.5245 | 0.6076 |
| 1 | 0.0653 | 0.0210 | 0.0863 |
| 1.5 | 0.0005 | 0.0072 | 0.0077 |

The raw model total has maxima at 0 and about 0.489, the latter shifted by the envelope. Full widths at half the absolute peak height on the check grid are 0.213 and 0.242. The comparison is to the reported width scale and polarization ordering, without fitting individual counts, error bars or a background.

## A detwinned discrimination

For equal twins any $m_a,m_b\ge0$ with $m_a+m_b=2$ yields exactly the displayed twinned curves, even at the weaker components. Equal allocations predict a total half-order intensity ratio $I(0.5,0,0.5)/I(0,0.5,0.5)=1$. If only the $b$ satellite carries the alternating **in-plane** channel, the pair of totals becomes $0.08845,1.12684$, giving ratio $0.07849$. The residual signal on $a$ comes from leakage and the weak $c$ channel, so vanishing intensity there is not required. Intermediate allocations give a monotone interpolation. For a fraction $p$ of the first domain replace the average constraint by $p m_a+(1-p)m_b=1$.

The three-zone test separates bilayer coherence from one proposed form factor but cannot break this twin ambiguity. The model leaves the microscopic origin, actual layer form factors, domain fractions, temperature evolution and the experimentally realized detwinned ratio undetermined.

## Research record

[PC-5232](https://openrsi.foundation/openrsi-physics/commons/p/PC-005232/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Exercises the inversion on 20 parameter choices, computes the profiles and half-height widths, and verifies the two detwinned allocations average identically at the half-order peak.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
