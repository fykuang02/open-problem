# PC-14065 · A quantitative stationary KPZ benchmark for the weak XXX wall

**Conditional prediction.** With $H=\sum_j \boldsymbol S_j\cdot\boldsymbol S_{j+1}$, $S^a=\sigma^a/2$, the wall factors $(I+h s_j S_j^z)/2$ and positive current to the right, the stationary KPZ shape and the kinetic scale of De Nardis et al. together predict

$$
\frac{\partial_h B_0(0,t)}{t^{2/3}}\longrightarrow 0.22264166\ldots .
$$

Here $s_j=1$ on $j\le0$ and $s_j=-1$ on $j\ge1$, and $B_0$ is the mean cumulative spin transfer across bond $(0,1)$. The coefficient also requires control of the absolute transfer at large distances. The microscopic lower bounds in the accompanying work do not prove any of these scaling hypotheses. Numerical digits below refer to the proposed reference curve. The uncertainty in the physical prediction is much larger.

## 1. Normalization and precise hypotheses

Set the lattice spacing and $\hbar$ to one. Use dimensionless time $t=|J|t_{\rm lab}$ for exchange $J$, and $\chi=\omega((S_j^z)^2)=1/4$ in the product trace $\omega$. The initial reservoir magnetizations are $\pm h/4$. For single-site Gibbs weights proportional to $\exp(\mu s_j S_j^z)$ one has $h=2\tanh(\mu/2)$, hence $dh/d\mu=1$ at zero. If the tilt instead multiplies $\sigma^z$ in the exponential, a factor of two enters the derivative.

Use the stationary Prähofer–Spohn functions $g$ and $f=g''/4$, with $f$ even and of unit mass, and let

$$
 A=\lambda^{2/3},\qquad L=A t^{2/3},\qquad
 F(u)=\int_{-\infty}^u f(v)\,dv,\qquad
 p_j(t)=\chi^{-1}\omega(S_0^z S_j^z(t)).
$$

The scaling ansatz in [De Nardis et al., Eqs. (1)–(2)](https://arxiv.org/pdf/2003.13708#page=2) corresponds to $p_j(t)\simeq L^{-1}f(j/L)$, with the same spin and time conventions. One precise **sufficient** hypothesis for all the linear mean formulas below is

$$
 \sum_{j\in\mathbb Z}(1+|j|/L)
 \left|p_j(t)-\int_{(j-1/2)/L}^{(j+1/2)/L}f(u)\,du\right|
 \longrightarrow0 . \tag{1}
$$

This allows signs in the microscopic correlations. It is stronger than convergence of the bulk shape alone. A weaker route is to use the [separate shape and cut tests](../../../README.md) with scaled density $A^{-1}f(x/A)$. For a joint limit with nonzero $h=h(t)$, a separate control of the nonlinear remainder is needed. In particular, the following formulas at $h=0$ do not assert validity at fixed nonzero tilt.

## 2. Shape and transfer

The exact linear step identity of [Ljubotina, Žnidarič and Prosen, Eqs. (4)–(7)](https://arxiv.org/pdf/1903.01329#page=2) gives $\partial_h\langle S_j^z(t)\rangle|_0=\chi\sum_n s_{j-n}p_n(t)$. The corresponding transfer follows by summing the magnetization change over sites strictly to the right of cut $j$. The current at spatial infinity vanishes at fixed time by locality and equilibrium of a homogeneous reservoir. For each displacement $n$, the sum of $s_{i-n}-s_i$ over $i>j$ equals $2[(n-j)_+-(-j)_+]$. The first moment of the signed $p_n$ vanishes by reflection, so this yields

$$
 \partial_h B_j(0,t)=\chi\sum_n (|j-n|-|j|)p_n(t).
$$

For $j/L\to u$, (1) gives

$$
 \left.\partial_h\langle S_j^z(t)\rangle\right|_0\longrightarrow
 \chi[1-2F(u)]=-\frac{g'(u)}8,\qquad
 \frac{\partial_h B_j(0,t)}{t^{2/3}}\longrightarrow
 \frac A4\left[\frac{g(u)}2-|u|\right]. \tag{2}
$$

Indeed $|\,|j-n|-|j|\,|\le |n|$, and rounding into cells costs at most $1/(2L)$ in the normalized first moment. The continuous function $\int |u-v|f(v)\,dv$ has second derivative $2f$ and is even. Its constant at zero is fixed by [Ferrari and Spohn, Lemma A.5](https://arxiv.org/pdf/1602.00486#page=19),

$$
 \mu_1=\int_{\mathbb R}|v|f(v)\,dv
      =\tfrac12\operatorname{Var}(\xi_{\rm BR})=\tfrac12 g(0)
      \simeq 0.57519723913.
$$

It therefore equals $g(u)/2$. For numerical work, the value $0.287599$ printed just above that lemma is the **one-sided** integral $\int_0^\infty v f(v)\,dv$. It conflicts with the full-line label there. Use the stated lemma, the independent value of $g(0)$ in [Prähofer and Spohn, §5](https://arxiv.org/pdf/cond-mat/0212519#page=16), and the table check below. A mere leading equivalence $g(u)\sim2|u|$ would not determine this additive constant.

Using $V(t)=\partial_h B_0(0,t)$, the cut amplitude and its Laplace-window counterpart are

$$
 c_{\rm cut}=\frac{A g(0)}8,\qquad
 \lim_{T\to\infty} T^{-2/3}\int_0^\infty e^{-v}V(Tv)\,dv
 =\Gamma(5/3)c_{\rm cut}.
$$

The latter uses the eventual boundedness of $V(t)/t^{2/3}$ supplied by (1) and boundedness at finite time. The mean over a uniform window $[T,2T]$, divided by $T^{2/3}$, would instead have coefficient $\tfrac35(2^{5/3}-1)c_{\rm cut}$. The derivative in time of the leading scaling curve in (2) is $A[g(u)-u g'(u)]/(12t^{1/3})$ at fixed position. Convergence of the microscopic instantaneous current to this curve would require additional time regularity.

## 3. Width, competing calibrations and an amplitude-free ratio

Write $\sigma^2=\int u^2 f(u)\,du\simeq0.510523264188$. The kinetic prediction [De Nardis et al., Eq. (6) and the infinite-temperature calculation on p. 4](https://arxiv.org/pdf/2003.13708#page=4) uses $D_0=5\pi/27$ and gives

$$
 \lambda_{\rm D}=\frac{10\pi}{27\sigma^{3/2}}\simeq1.92652414,\qquad
 A_{\rm D}=\frac{(10\pi/27)^{2/3}}{\sigma}\simeq1.54828047 .
$$

The exponent $3/2$ here acts on the standard deviation. The scale conversion uses a kinetic self-consistency argument. The Bethe thermodynamic calculation alone does not identify the long-time quantum scaling function. Some benchmarks in the same units are

| Input for the spatial scale | $A$ | $c_{\rm cut}$ |
|---|---:|---:|
| Kinetic prediction above | 1.54828 | 0.222642 |
| Continuous-time fit $b\simeq0.67$ in [Ljubotina et al., Eqs. (10)–(11), p. 4](https://arxiv.org/pdf/1903.01329#page=4), where $u=bj/t^{2/3}$ | about 1.49 | about 0.215 |
| Earlier conjecture $b=2/3$ in the same paper | 1.5 | 0.215699 |

The fit is at finite time. It should not be combined with the kinetic scale as another exact input. [Takeuchi et al., Fig. 3 and End Matter](https://arxiv.org/pdf/2406.07150#page=3) test the relation between rescaled correlation and transfer amplitudes in finite quantum simulations. Matching two-point amplitudes does not imply Baik–Rains full counting statistics. The [2026 multispecies gas study, pp. 4–5](https://arxiv.org/pdf/2611.33274#page=5) further illustrates this distinction.

If (1) holds also with weight $1+(j/L)^2$, the signed second moment $M_2(t)=\sum_j j^2 p_j(t)$ satisfies $M_2(t)/t^{4/3}\to A^2\sigma^2$. Thus one test independent of the kinetic calibration is

$$
 \frac{V(t)}{\chi\sqrt{M_2(t)}}\longrightarrow
 \frac{g(0)}{2\sigma}\simeq0.80502436.
$$

Under the kinetic scale the predicted coefficient of $M_2$ is $(10\pi/27)^{4/3}\simeq1.22381229$. For the total current convention $X(t)^2=\chi M_2(t)$ in the [signed-moment note](../../yangian/README.md), the corresponding coefficient is $0.30595307$. The single-cut variance and the squared norm of the primitive of the total current therefore have different powers of time.

## 4. Reproduction from the published universal function

[Michael Prähofer's official tables](https://collab.dvb.bayern/spaces/~gi23qul/pages/56921798/Exact%2Bscaling%2Bfunctions%2Bfor%2Bone-dimensional%2Bstationary%2BKPZ%2Bgrowth) give $g$ at spacing $1/128$ and derivatives through order four every sixteenth row in [gy-deriv.txt, version 1](https://collab.dvb.bayern/download/attachments/56921793/gy-deriv.txt?api=v2&modificationDate=1678352316430&version=1). Retrieved in memory on 2026-12-27, 2209 rows, 366725 bytes, SHA-256 **05363bf7bc63930641eab2d2069a277a608bc4b95202b29667afd93a4ec75b93**. Only derived reference values are retained. The table and paper agree to the precision used here.

Set $Y=8.625$ and $d(u)=g(u)-2u$ on the positive axis. The data give $|d(Y)|<2\cdot10^{-89}$ and $|d'(Y)|<2\cdot10^{-87}$. Direct integration by parts gives the truncated moments

$$
 \int_{-Y}^Y |u|f(u)\,du=\frac{Yd'(Y)-d(Y)+g(0)}2,\quad
 \int_{-Y}^Y u^2 f(u)\,du=\frac{Y^2d'(Y)}2-Yd(Y)+\int_0^Y d(u)\,du .
$$

For a mesh $\Delta$ use the trapezoidal sum of $d$ minus $\Delta^2[d'(Y)-d'(0)]/12$. Here $d'(0)=-2$ on the positive side. Using all rows on that side and then every second, fourth, eighth and sixteenth row gives the same displayed $\sigma^2$. The resulting independent arithmetic check of $c_{\rm cut}$ is $0.22264166363738$. Mesh agreement is a numerical consistency check, without a certified quadrature or tail error.

| $u$ | $f(u)$ | Magnetization divided by $h$ | Cumulative transfer divided by $h t^{2/3}$ with $A_{\rm D}$ |
|---:|---:|---:|---:|
| 0 | 0.54246138 | 0 | 0.22264166 |
| 0.5 | 0.43625254 | −0.12642196 | 0.07978622 |
| 1 | 0.21974365 | −0.20871674 | 0.01951845 |
| 1.5 | 0.06321671 | −0.24175807 | 0.00288265 |
| 2 | 0.00901265 | −0.24915731 | 0.00022067 |
| 2.5 | 0.00053301 | −0.24996323 | 0.00000732 |

These rows evaluate the candidate functions in (2). They are not simulation results for the quantum chain. Extend the magnetization oddly and the transfer evenly to negative $u$.

## Comparison with a matched time-only memory model

This additional reference value uses a momentum-independent continuum memory $D s^{-1/3}$. The Fourier–Laplace propagator is $1/(s+Dk^2 s^{-1/3})$. Its normalized second moment is $2D t^{4/3}/\Gamma(7/3)$ by two momentum derivatives at zero. Inverting in space gives a Laplace density in position proportional to $\exp(-s^{2/3}|x|/\sqrt D)$ with mass $1/s$. Thus the first absolute moment has Laplace transform $\sqrt D\,s^{-5/3}$. With $D=\Gamma(7/3)(10\pi/27)^{4/3}/2$ matching the kinetic second moment, the sharp-cut prefactor is $\sqrt D/(4\Gamma(5/3))=0.23637813\ldots$. This is a model calibration only.
