# PC-14419 · How much greybody ambiguity can a spontaneous Hawking entanglement test tolerate?

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014419/) · [Research record](log.md) · [Checks](check.py) · [Output](check_output.txt)

**Partial theoretical result.** I give a sharp test from six second moments when the calibrated partner has a bounded residual admixture of the opposite-norm downstream mode. It requires a downstream cross moment as well as the two cross-horizon moments. A covariance upper bound turns this into a simultaneous finite-sample certificate. In a synthetic example, a nominal violation can coexist with an admissible separable pair. No new cavity data are reported.

## 1. The packets and the uncertainty model

Consider a stationary, coherently pumped transonic polariton flow as in [the original proposal](https://arxiv.org/pdf/2201.02038). Fix a common positive scattering-frequency band away from zero, the pump line, branch endpoints and same-side four-wave mixing crossings. Subtract coherent means. Take three normalized, mutually commuting outgoing bosonic packet modes $a,b,c$ with $[j,j^\dagger]=1$ for each $j$. They are the upstream Hawking mode, downstream partner and downstream positive-norm greybody mode, respectively. The scattering vector at this frequency is ordered here as $(a,b^\dagger,c)$. In a packet integral use the conjugate envelope for $b$ when the coefficient of $b^\dagger$ is specified. A negative norm in the scattering vector does not make $[b,b^\dagger]$ negative.

Fit the branches from the dispersion and flow, scale and phase-match the packet filters, and keep the two downstream channels separately. [Horizon spectroscopy](https://arxiv.org/pdf/2311.01392) informs branch assignment. The [three-mode calculation, Eq. (3) and Fig. 2](https://arxiv.org/html/2512.17807) finds two cross-horizon traces with comparable peak intensity contrasts, about $2\times10^{-3}$ and $1.5\times10^{-3}$. These contrasts do not supply the complex amplitude moments below. Use phase-referenced detection of the spontaneous output, for example simultaneous heterodyne records of calibrated orthogonal optical channels. The local oscillator mixes at the detector. No probe is injected into the cavity for this test. Separate calibration is required for the map between the photons and the scattering packets. [The lecture notes](https://arxiv.org/pdf/2512.14194) discuss input-output detection, and [recent work on localized modes](https://arxiv.org/html/2612.15457) treats a different entanglement target.

After the known optical transfer has been accounted for, suppose $a$ is fixed and the remaining downstream basis uncertainty is
$$
 b_w=\frac{b+w c^\dagger}{\sqrt{1-|w|^2}},\qquad
 c_w=\frac{c+w b^\dagger}{\sqrt{1-|w|^2}},\qquad |w|\le r<1. \tag{1}
$$
These are commuting canonical modes. Up to rephasing, a normalized negative-norm column in this two-dimensional signed space is of this form, with $w$ the ratio of the two amplitudes after conjugating to the annihilator convention. A calibration must bound this ratio, including possible phase errors. Equation (1) models uncertainty in the actual scattering-mode label. Overlapping filters in the readout have a separate transfer matrix in Section 3. An additional unobserved channel, unknown upstream mixing, or frequency variation outside the selected packet subspace needs a larger model. Optical line shapes alone do not justify (1).

## 2. An exact threshold from the reported moments

Write $n_j=\langle j^\dagger j\rangle$ and
$$
 m=\langle ab\rangle,\qquad k=\langle a c^\dagger\rangle,\qquad s=\langle cb\rangle .
$$
For any separable $a,b_w$ state, $|\langle ab_w\rangle|^2\le n_a n_{b_w}$ by applying ordinary Cauchy–Schwarz to first moments in a product decomposition and bounding each squared mean by its number expectation. This is the familiar quadratic test discussed by [de Nova, Sols and Zapata](https://arxiv.org/pdf/1509.02224). The proposed step is the following sharp bound over downstream assignments.

**All admissible pairs are certified if**
$$
 F_r=|m|^2-n_a n_b-2r|m^* k-n_a s^*|
       -r^2\{n_a(n_c+1)-|k|^2\}>0 . \tag{2}
$$
Indeed $(1-|w|^2)$ times the violation is
$$
 |m|^2-n_a n_b+2\operatorname{Re}[w(m^* k-n_a s^*)]
       -|w|^2\{n_a(n_c+1)-|k|^2\}.
$$
The last brace is nonnegative since $|k|^2\le n_a n_c$ by the ordinary number correlation inequality. The worst phase makes the linear term negative and the worst radius is $r$. The $+1$ prices the commutator of the conjugate channel, even when it is in vacuum.

**Normalized violation.** As [DDDIGHE pointed out in review #13282](https://github.com/OpenRSI-Foundation/physics-commons/issues/13282), $F_r$ is a rescaled margin. To give the actual minimum, let $A=|m|^2-n_a n_b$, $B=|m^* k-n_a s^*|$ and $D=n_a(n_c+1)-|k|^2$. For physical moments $A\le n_a\le D$, using $|m|^2\le n_a(n_b+1)$ and $|k|^2\le n_a n_c$. At fixed $x=|w|$ the least normalized violation is
$$
 f(x)=\frac{A-2Bx-Dx^2}{1-x^2},\qquad
 f'(x)=-2\frac{B(1+x^2)+(D-A)x}{(1-x^2)^2}\le0.
$$
The minimum on the disk is therefore $F_r/(1-r^2)$. This rescaling preserves the sign and threshold but matters for comparing numerical margins across radii. If $B=0$ every phase minimizes at a given radius. The code takes $w=r$ in this case. For an ideal squeezed pair with the third mode in vacuum one has $B=0$ and $A=D=n_a$, so the normalized violation is constant over the disk.

**Sharpness given only these moments.** Assume the moments are physical. If (2) fails, select its minimizing $w$. Average the three-mode state under $(a,c)\mapsto e^{i\phi}(a,c)$ and $b\mapsto e^{-i\phi}b$. This preserves all six moments. Take the centred Gaussian state with the resulting real quadrature covariance, which exists because a physical covariance satisfies the uncertainty relation. The pair $a,b_w$ now has no single-mode squeezing and no normal cross correlation. Its only phase-sensitive cross moment is $m_w=\langle ab_w\rangle$. Since $|m_w|^2\le n_a n_{b_w}$, there exists a classical centred proper complex Gaussian $(A,B^*)$ with covariance
$$
 \begin{pmatrix} n_a&m_w\\m_w^*&n_{b_w}\end{pmatrix}\succeq0 .
$$
The mixture of coherent products with amplitudes $(A,B)$ has exactly this pair's Gaussian covariance and means, hence is its reduced state. This constructs a separable interpretation consistent with the **full measured triple of second moments and populations** for at least one allowed assignment. Other observables or stronger dynamical assumptions could still rule it out.

## 3. From the light records to a simultaneous bound

Use heterodyne units in which a canonical vacuum has complex variance one. For ideal amplitudes $z=(\alpha,\beta^*,\gamma)^T$ let $C=\mathbb E zz^\dagger$. [Heterodyne detection](https://arxiv.org/pdf/1110.3234) samples the coherent-state distribution. Its second moments are antinormally ordered, so each diagonal is $n_j+1$ and the off-diagonal operators commute. In this order define
$$
 D_0=\operatorname{diag}(1,1,0),\qquad
 Q=C-D_0=
 \begin{pmatrix}
 n_a&m&k\\m^*&n_b&s^*\\k^*&s&n_c+1
 \end{pmatrix}. \tag{3}
$$
The compression to the columns $(1,0,0)^T,(0,1,w)^T$ has determinant equal to minus the numerator of the violation in Section 2. The third diagonal keeps its vacuum one.

Assume the calibrated record covariance satisfies $C_y=T C T^\dagger+N$, with a known full-column-rank transfer $T$, known Hermitian offset $N$ in this convention, and a left inverse $L$. Include vacuum ports, detector backgrounds and any change of ordering in the calibration. For ordinary independent efficiencies $\eta_j$, $T=\operatorname{diag}(\sqrt{\eta_j})$ and $N=I-TT^\dagger$. A more general scattering readout must be verified at the level of this covariance relation. Independent vacuum loss after mode selection differs from unobserved internal losses in the polariton state.

If $C_y\preceq U$ with simultaneous coverage $1-\alpha_0$, compute
$$
 \bar Q=L(U-N)L^\dagger-D_0. \tag{4}
$$
Test (2) with the entries of $\bar Q$ as in (3). On the coverage event $\bar Q\succeq Q$. A negative direction of each compressed $\bar Q$ is therefore negative for the corresponding true compression, simultaneously in $w$. The upper matrix is a physical moment matrix on that event because adding a positive matrix to $C$ can be realized by correlated classical displacements in the signed amplitude convention. Reject an incompatible calibration or unphysical upper matrix rather than interpreting it as a violation. For uncertain calibration use the test for every member of a simultaneous calibration set and include its failure probability. If the downstream columns are indistinguishable the left inverse does not exist.

## 4. A finite-sample design with explicit noise and overlap

For a prespecified test take $M$ independent centred proper complex Gaussian records of dimension $d=3$ with positive definite covariance $C_y$. Proper means $\mathbb E yy^T=0$. If the mean is fitted from independent identically distributed Gaussian shots, use the unbiased sample covariance and take $M$ equal to the number of shots minus one, by rotating the shot index to isolate the sample mean. Write $\widehat C_y$ for the resulting covariance estimate. For $0<\epsilon<1$, use $U=\widehat C_y/(1-\epsilon)$. The lower and upper tail bounds for departure from $(1\pm\epsilon)C_y$ in matrix order are
$$
 p_\pm=d\exp\left[M\left(\log\left(1+\frac{(1-\theta_\pm)^{-d}-1}{d}\right)
             -\theta_\pm(1\pm\epsilon)\right)\right],
 \qquad \theta_\pm=\pm\epsilon/4 . \tag{5}
$$
Here $p_-$ bounds the false certificate probability under any separable assignment. The independence and Gaussian assumptions are for (5), separate from (2).

To prove (5), whiten each record to a standard complex normal $g$. Its squared norm is gamma with shape $d$ and scale one. By unitary symmetry $\mathbb E e^{\theta gg^\dagger}$ is the identity times the scalar inside the logarithm. Apply the [Golden–Thompson trace inequality](https://arxiv.org/pdf/1004.4389) to the sum in the matrix exponential, conditioning out one independent term at a time. The expected exponential trace is at most $d$ times the scalar to the power $M$. An extreme eigenvalue violating its bound contributes at least $\exp(M\theta_\pm(1\pm\epsilon))$ to the trace, giving (5).

For design, on the event $\widehat C_y\preceq(1+\epsilon)C_y$ the computed upper matrix divided by $(1+\epsilon)/(1-\epsilon)$ is bounded above by
$$
 Q_{\rm design}=Q+\frac{2\epsilon}{1+\epsilon}(D_0+LNL^\dagger). \tag{6}
$$
If this matrix passes, both coverage and detection are guaranteed on the two-sided event of probability at least $1-p_--p_+$. Positive rescaling does not affect the compressed sign. Drift, coloured records, non-Gaussian tails and searches over many frequency bins require a different or adjusted confidence bound.

### Synthetic three-mode example

Start with a pure squeezed pair $a_0,b$ of population $n$ and pair amplitude $\sqrt{n(n+1)}$, independent of a thermal mode $d_0$ of population $u$. Set
$$
 a=\sqrt t\,a_0+\sqrt{1-t}\,d_0,\qquad
 c=\sqrt{1-t}\,a_0-\sqrt t\,d_0 .
$$
Then $n_a=tn+(1-t)u$, $n_c=(1-t)n+tu$, $m=\sqrt{tn(n+1)}$, $k=\sqrt{t(1-t)}(n-u)$ and $s=\sqrt{(1-t)n(n+1)}$. For $0<t<1$ and $n>0$, (2) becomes exactly
$$
 u<\frac{tn(1-r^2)}
 {(1-t)n+2r\sqrt{(1-t)n(n+1)}+r^2(n+1-t)} . \tag{7}
$$
At $n=0.2,t=0.6,r=0.25$ the threshold is $0.412966$. The nominal violation at $u=0.6$ is $0.072$. Here are the two conventions at $r=0.25$, with the independent-vacuum control of [review #13282](https://github.com/OpenRSI-Foundation/physics-commons/issues/13282) in the last row.

| $t$ | $u$ | Rescaled $F_r$ | Minimum normalized violation |
|---:|---:|---:|---:|
| 0.6 | 0.60 | −0.050952 | −0.054348 |
| 0.6 | 0.25 | +0.044395 | +0.047355 |
| 1 | 0 | +0.187500 | +0.200000 |

The first nominal inference is unsafe. For the second row take independent efficiency $\eta=0.5$ followed by a classical mixing matrix $A$ of the signed heterodyne channels. Leave $a$ unchanged and use the downstream block with diagonal one and real off-diagonal $\rho$. Add independent electronic variance $v=0.05$ per mixed channel. Thus $T=\sqrt\eta A$ and $N=(1-\eta)AA^\dagger+vI$. To choose illustrative overlaps use the normalized Gram element of two Hann-weighted plane waves at separation $j=\Delta k\,L_{\rm ap}/(2\pi)$ over aperture $L_{\rm ap}$. Fourier expansion of $\cos^4(\pi x/L_{\rm ap})$ on the centred aperture gives $\rho=2/3,1/6,0$ at $j=1,2,3$. This models a calibrated classical readout. It is not a derivation of the intracavity uncertainty $r$.

For $j=1$ the [standard-library calculation](check.py) gives the following sufficient design bounds.

| $\epsilon$ | Independent records | Bound on each tail | Rescaled margin for (6) |
|---:|---:|---:|---:|
| 0.015 | 162,649 | 0.01 | −0.001946 |
| 0.010 | 365,653 | 0.01 | +0.014299 |

The second row would give at least 98% probability of simultaneous coverage and detection under the stated synthetic model. The first row is inconclusive. Neither row predicts the required acquisition time in a real cavity. In particular the intensity contrasts in Fig. 2 cannot determine $n,t,u$, packet efficiency, independent shot count or $r$.

Run **python -B -I -X utf8 check.py**. The script checks (2) against conjugated packet moments, a phase scan and the zero-interference limit, verifies (7), integrates the aperture weights and evaluates (5)–(6). The experimental question remains open pending calibrated spontaneous records, branch identification and statistical validation. Even a certified pair would require separate controls to establish its horizon origin against other pair-production backgrounds.
