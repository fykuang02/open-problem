# Two-frequency loss constraints on a hidden shear transition

## What is tested

A common suggestion is that the large resonant and small pulse-echo steps in $c_{66}$ reflect the same equilibrium anomaly with relaxation suppressing its high-frequency signature. This explanation makes correlated predictions for the loss and the putative lower transition. I give a sharp two-frequency bound that allows an arbitrary positive distribution of relaxation times. The static ingredients overlap with Jerzembeck et al. [J], especially their comparison of jumps with two transition slopes. The dispersion constraint below is an additional test.

Use Voigt shear $e=2\epsilon_{xy}$ with elastic energy $c_{66} e^2/2$. All jumps in modulus are positive magnitudes of softening. Assume the measured anomalous softening relative to a **smooth reference** at the same state is
$$
 z(\omega)=\int_{[0,\infty)}\frac{dP(\tau)}{1-i\omega\tau},\qquad J=P([0,\infty))<\infty,\quad P\ge0.
$$
This describes purely relaxational modes with nonnegative weights, as for overdamped gradient dynamics of stable quadratic coordinates coupled linearly to strain. Diagonalize the kinetic matrix conjugated by the square root of the Hessian to obtain positive rates and squared coupling weights. A zero time allows instantaneous softening. Write $L=\operatorname{Im} z$ for the loss magnitude in modulus units. At a sound pole, small excess attenuation in inverse length is approximately $\omega L/(2 v c_{66})$ for phase velocity $v$, by expanding the complex wave number. The quantity to compare is the isolated anomaly, with mode geometry accounted for.

## Sharp joint lower bounds

Let $\omega_2=\lambda\omega_1$, $\lambda>1$, $R=\lambda^2$, $g=\operatorname{Re}z_1>h=\operatorname{Re}z_2$. Necessarily $Rh>g$. Put
$$
 C=\frac{g-h}{R-1},\qquad x_*=\sqrt{\frac{g-h}{Rh-g}}.
$$
Then **there exists the same** $x\ge x_*$ for all three inequalities
$$
 J\ \ge\ g+C(1+R x^2),\quad
 L_1\ \ge\ C(x^{-1}+R x),\quad
 L_2\ \ge\ C\lambda(x^{-1}+x). \tag{1}
$$
For every such $x$, all three equalities can hold at once. Thus for upper limits on these quantities, a one-variable intersection test is necessary and sufficient for compatibility in this class.

Proof. Set $u=\omega_1\tau$, $d\nu=u^2 dP/[C(1+u^2)(1+Ru^2)]$. Subtraction shows this is a probability on $u>0$. Denote averaging by brackets. From the two storage values,
$$
 h=P(\{0\})+C(1+\langle u^{-2}\rangle).
$$
Also $J-g=C(1+R\langle u^2\rangle)$ and the two loss formulas are the averages of the corresponding right sides of (1) with $u$ in place of $x$. Choose $x=1/\langle 1/u\rangle$. Cauchy gives $x\ge x_*$ and $\langle u^2\rangle\ge\langle u\rangle^2\ge x^2$, proving (1). For attainability take just one positive time $x/\omega_1$ of weight $C(1+x^2)(1+Rx^2)/x^2$ and put $h-C(1+x^{-2})$ at zero. If strictly positive times are required the bounds remain limiting bounds with a fast extra mode, adjusting the two weights continuously. If $g=h>0$, only instantaneous softening is possible within the model.

In particular
$$
 J\ge J_*=\frac{(R-1)gh}{Rh-g},\qquad
 \sqrt{L_1 L_2}\ge \frac{\sqrt\lambda}{\lambda-1}(g-h).
$$
The latter follows by minimizing the product at $x=1/\sqrt\lambda$ before enforcing $x\ge x_*$. There both losses coincide, so this is also a sharp lower bound on the larger loss when $g/h\le\lambda$. Formula (1) retains the tradeoff when a thermodynamic upper bound on $J$ excludes the product minimizer.

## Static consequences in a homogeneous two-component class

Take $t=T_0-T$ and $D=\Delta C_0/T_0$ per unit volume. In units of $D$, consider the superconducting contribution
$$
 -tn+n^2/2+r_1(m_1-\delta n)^2/2+r_2m_2^2/2-s e m_2,
 \quad n\ge\sqrt{m_1^2+m_2^2},\quad r_i>0,\quad |\delta|<1,\quad s>0 .
$$
Here $n$ is the sum of squared component moduli, $m_1$ their difference and $m_2$ twice the real cross product. The remaining bilinear, twice the imaginary cross product, has either sign and is nonzero inside the cone. Temperature slopes of the two quadratic coefficients have been normalized by rescaling the components. This includes the chiral $E_g$ case with $\delta=0$ and the accidentally coincident $B_{1g},A_{2g}$ pair with an imbalanced chiral minimum allowed. Strains are fixed. The model presupposes continuous transitions and a stable elastic background.

The linear part vanishes first on the cone at $T_c=T_0+s|e|$. The unconstrained minimum $(t,\delta t,se/r_2)$ enters the cone at $T_2=T_0-\ell |e|$, $\ell=s/(r_2\sqrt{a})$, $a=1-\delta^2$. Below this transition, taking $e\to0$ at fixed $t>0$ gives $J=Ds^2/r_2=Ds\ell\sqrt a$.

At fixed small nonzero $e$, the lower heat jump $D_2=\Delta C_2/T_2$ is computable by projecting the unconstrained minimum back onto the boundary. Its normal at contact is $N=(1,-\delta,-\operatorname{sgn}(e)\sqrt a)$. If $H$ is the Hessian in the displayed units, then $NH^{-1}N^T=a^2+\delta^2/r_1+a/r_2$, by changing coordinates to $(n,m_1-\delta n,m_2)$. The normal displacement in the linear constraint per unit $t$ is $a$. The quadratic energy penalty on the constrained side is therefore $D a^2(t-\ell|e|)^2/(2NH^{-1}N^T)$ to leading order. Boundary curvature contributes at higher order since contact occurs away from the cone tip and the unconstrained gradient vanishes. Thus
$$
 \ell\ge\frac{J_*}{Ds_{\max}},\qquad
 \frac{D_2}{D}=\frac{a^2}{a^2+\delta^2/r_1+a/r_2}
 \le\frac{D s_{\max}^2}{J_*+D s_{\max}^2}
$$
for $s\le s_{\max}$. These bounds can be saturated simultaneously at $\delta=0$ with a single time $x_*/\omega_1$ if the background is sufficiently stiff. Imbalance makes the constraints tighter.

## Scale and discrimination

[J] summarizes apparent jumps of 1.05 MPa near 2 MHz and 0.03 MPa at 169 MHz. **If replicated on a single matched sample** at these nominal values, (1) requires $J\ge1.0550$ MPa and at least one loss of 0.1122 MPa or more. Attaining minimum $J$ needs 5.50 ns and predicts losses of 0.0726 and 0.1754 MPa, respectively. One cannot reduce both arbitrarily by spreading the times. Including the 0.15 MPa point at 201 MHz as an exact third datum already violates monotonicity, consistent with the need to check mode mixing discussed in [J].

For illustration take $\Delta C_0=570$ J m$^{-3}$ K$^{-1}$, $T_0=1.50$ K and the direct bound of 6 mK per percent of **tensor** $\epsilon_{xy}$ in Mattoni et al. [M], Table I and their strain definition. This corresponds to $s_{\max}=0.30$ K per unit engineering shear if interpreted as a true cusp bound. Then $\ell\gtrsim9.25\,10^3$ K per unit engineering shear and $D_2/D\lesssim3.25\,10^{-5}$. Even using the more conservative 1.3 K in [J] gives $\ell\gtrsim 2.13\,10^3$ K in this illustrative normalization. These are local derivatives, unsuitable for extrapolation to strains where $T_2$ would cross zero. The predicted lower heat jump can be extremely hard to detect.

For $E_g$ one may add $-s_1(\epsilon_{xx}-\epsilon_{yy})m_1$ with $\delta=0$, obtaining a static jump $D s_1^2/r_1$ in $(c_{11}-c_{12})/2$. Symmetry permits arbitrarily small $s_1$, even zero. For the accidental pair $m_1$ is fully symmetric, so this $B_{1g}$ coupling is forbidden. A null result alone therefore leaves both options. Both must pass the same loss test if the proposed common relaxation mechanism applies. A failure would undermine that explanation without identifying the order parameter.

Different samples, different wave vectors, comparing extrapolated steps sampled at different temperatures within the transition, noncommuting critical limits, or a signed difference of normal and superconducting relaxation spectra can defeat the assumptions. In particular the positivity here exceeds passivity of the two phases separately. No matched attenuation dataset is inferred, and nonchiral phases or other dynamical mechanisms remain open.

[J] F. Jerzembeck et al., [strain, elastocaloric effect and splitting](https://arxiv.org/pdf/2406.04717), especially Eqs. 12–13 and discussion on pp. 6–9.

[M] G. Mattoni et al., [direct shear experiment](https://arxiv.org/pdf/2509.10215), Table I and supplementary strain conventions.

## Research record

[PC-4927](https://openrsi.foundation/openrsi-physics/commons/p/PC-004927/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks 1000 synthetic spectra, independently minimizes the constrained GL energy in three cases and calculates the illustrative scales.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
