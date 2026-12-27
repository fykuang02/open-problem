# PC-2600 · Testing the loss of a local phase slip by varying capacitances

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-002600/) · [Research record](log.md) · [Checks](check.py) · [Output](check_output.txt)

**Partial result conditional on the Josephson-chain interpretation.** For a finite wrinkle interrupted at the slipping junction, I derive an upper bound on the energy that a capacitive interface alone can dissipate through the substrate, independent of substrate resistance. For a family of continuous piecewise-smooth voltage pulses I also give a test in the other direction. Two calibrated increases of interface capacitance bound how much of the damping would survive removal of electron transfer. The test uses the response at the interrupted junction, so redistribution of the voltages on all other islands is included.

## 1. Observable, model and assumptions

[Kopelevich et al., section 3.1 and Fig. 6](https://arxiv.org/pdf/2208.00854) report a correlation between critical current and inverse normal resistance. Their multiterminal resistance measures transport along the sample. The local interface and the spreading path from one side of a phase slip to the other need separate characterization. Even one resistor $R$ in series with an interface $G+i\omega C$ illustrates the issue. With $a=RG$, $b=\omega RC$, the change in the real part of the input admittance, multiplied by $R$, upon adding $G$ is
$$
\frac{a(1+a-b^2)}{(1+b^2)((1+a)^2+b^2)}.
$$
It can have either sign. For $b\gg 1+a$, even the capacitive case has loss conductance close to $1/R$. Low-frequency cutoffs of capacitive damping are well known from [Wagenblast et al.](https://arxiv.org/abs/cond-mat/9704252). [Lobos and Giamarchi](https://arxiv.org/abs/1103.3429) also illustrate why the many-body effect of a metal need not follow from static screening.

Consider a finite linearized circuit. At one bond remove the nonlinear junction and impose its voltage $V$. Its two terminals are the only external port. The remaining chain consists of two floating halves with lossless linearized Josephson inductances and internal capacitances. The graphite is a separate connected passive network of resistors, inductors and capacitors, with no other external connection. It can include lateral spreading and anisotropy. Each island contacts a node in this network through
$$
 y_i(z)=G_i+z C_i,\qquad G_i\ge0,\quad C_i>0
$$
at Laplace frequency $z$. Multiple contacts are allowed. There are no Hall elements, external shunts, uncontrolled return paths or other couplings across the cut. Assume stability and relaxation of all driven modes after a pulse, including in the capacitive control. For the calculations below use rational driving-point admittances with all finite poles in the open left half-plane and at most linear growth at infinity.

Physically $C_i$ describes displacement current. For weak single-electron tunneling from a flat normal density of states to an even local quasiparticle density $N_i(E)$ in normal-state units, the low-bias current formula in [Eq. (1) here](https://arxiv.org/pdf/0809.4980#page=2) gives
$$
 G_i=G_{Ni}\int_{\mathbb R} N_i(E)[-f_T'(E)]\,dE.
$$
Indeed the difference of the two Fermi functions at $E\mp eV$ has derivative $-2ef_T'(E)$ at zero, and evenness doubles the positive half-line. The normal junction conductance $G_{Ni}$ is local. A gap can substantially reduce $G_i$. Use the Ohmic approximation only when the calibrated small-bias conductance applies over the relevant band. Strong nonlinearities, Andreev paths or dielectric losses would confound a single-electron interpretation.

Let $Y$ be the admittance looking into this environment and $Y_C$ the same quantity with all $G_i$ set to zero. Write $E$ and $E_C$ for the corresponding work on the environment for **the same pulse**, each starting in equilibrium. Use the convention $\widehat V(\omega)=\int V(t)e^{-i\omega t}\,dt$. By Parseval and relaxation,
$$
 E=\int V(t) I(t)\,dt
   =\frac{1}{\pi}\int_0^\infty |\widehat V(\omega)|^2
       \operatorname{Re}Y(i\omega)\,d\omega ,
$$
and likewise for $E_C$. A single forward $2\pi$ slip has $\int V\,dt=\Phi_0=h/(2e)$ by the Josephson relation. For $E>0$ define $D=1-E_C/E$. If $D>1/2$, removing electron transfer eliminates over half the damping work. If $D<1/2$, the capacitive interface alone retains over half. This comparison allows $D<0$ and differs from locating where Joule heat is deposited.

## 2. A capacitive ceiling without fitting the graphite

Let $C_L,C_R$ be the sums of the interface capacitances to the two halves and $C_* = C_L C_R/(C_L+C_R)$. For an absolutely continuous pulse $V\in L^1\cap L^2$ with integrable derivative and vanishing endpoints,
$$
 E_C \le \frac{C_*}{2}
       \sup_{\omega\ge0}|\omega\widehat V(\omega)|^2 .             \tag{1}
$$
Thus $E>C_*\sup |\omega\widehat V|^2$ certifies $D>1/2$, even without knowing the conductances. An independent upper bound on $C_*$ suffices. Only a lower bound on $E$ is required, so it is safe to integrate the measured loss over a finite frequency band. The supremum on the right must still cover all frequencies. A time-domain upper bound on $\sup|\omega\widehat V|$ is $\int |V'(t)|dt$, equal to twice the peak height for a nonnegative single peak, by integration by parts.

**Proof.** For real $z>0$, all branches have positive real admittances. Under unit port voltage the input admittance is the minimum over internal potentials of the sum of branch admittances times squared voltage drops. Stationarity is Kirchhoff's law, and summing by parts gives the port current at the minimum. Use trial potentials 1 and 0 on the two halves and $C_L/(C_L+C_R)$ throughout the graphite. Only the interface capacitors contribute, giving $Y_C(z)\le z C_*$. Write $c_\infty=\lim_{z\to+\infty}Y_C(z)/z\ge0$. Then
$$
 \frac{Y_C(z)}{z}=c_\infty+\frac{2}{\pi}\int_0^\infty
       \frac{\operatorname{Re}Y_C(i\omega)}{\omega^2+z^2}\,d\omega .
$$
For example integrate $(Y_C(w)-c_\infty w)/(z^2-w^2)$ up the imaginary axis and close to the right. The arc tends to zero, the only enclosed pole is at $z$ and the two imaginary-axis halves combine by complex conjugation. Passivity gives a nonnegative integrand. Monotone convergence as $z\downarrow0$ bounds the integral with denominator $\omega^2$ by $\pi C_*/2$. Substitution proves (1).

For any fixed smooth shape dilated to duration $\tau$ with fixed area, (1) scales as $\tau^{-2}$. If $Y(0)>0$, the full work scales as $\tau^{-1}$ by rescaling the Parseval integral and dominated convergence, since $\operatorname{Re}Y(i\omega)$ is bounded. A conducting return path connecting both halves gives this positive DC conductance. The finite-chain limit matters here. A semi-infinite lossless line can export energy by wave propagation alone.

## 3. Testing both directions with added capacitances

Use a continuous pulse
$$
 V(t)=A(e^{-st}-e^{-ut})\mathbf 1_{t\ge0},\qquad
 0<s<u,\qquad A=\Phi_0 su/(u-s).
$$
The exact work is
$$
 E=\frac{A^2(u-s)}{2(u+s)}\,Q,\qquad Q=Y(s)/s-Y(u)/u. \tag{2}
$$
Indeed $E=A[\widetilde I(s)-\widetilde I(u)]$ with $\widetilde I(z)=Y(z)A[(z+s)^{-1}-(z+u)^{-1}]$. Also $\sup|\omega\widehat V|=\Phi_0 su/(s+u)$ at $\omega^2=su$. These relations avoid having to fit a real-frequency power law.

Choose a rate $h_0>0$ and repeat a small-signal transient measurement with the three capacitance settings
$$
 C_i^{(j)}=C_i+jG_i/h_0,\qquad j=0,1,2 .
$$
This requires calibrated $G_i$ and a means to add capacitance in parallel without changing them. For uniform $G_i/C_i$ only two common fractional increases are needed. In each setting measure $Y_j(z)=\widetilde I_j(z)/\widetilde V_j(z)$ at $z=s,u$ by integrating the time traces against $e^{-zt}$. The transient used for calibration need only have nonzero transform there.

Fix $z$ at either rate. Set $a=z/h_0$, $\rho=\max_i G_i/(G_i+zC_i)$ and
$$
 d=\frac{Y_1-Y_0}{a},\qquad r=\frac{Y_2-Y_0}{2ad},\qquad
 b=\frac{1+a\rho}{1+2a\rho},\qquad
 f(x)=\frac{a x}{(2a+1)x-a-1}.
$$
Here $Y_0=Y$. If $d=0$, then $Y-Y_C=0$ at this rate. Otherwise $d>0$ and $b\le r\le1$. The following interval uses no internal mode reconstruction,
$$
 L_z=d f(r)\ \le\ Y(z)-Y_C(z)\ \le\
 d\,\frac{(1-r)f(b)+(r-b)}{1-b}=U_z .                      \tag{3}
$$
Take both endpoints zero in the case $d=0$. Combining (1)–(3),
$$
 \max\left\{1-\frac{C_*(u-s)}{(u+s)Q},
   \frac{L_s/s-U_u/u}{Q}\right\}
 \ \le\ D\ \le\
 \min\left\{1,\frac{U_s/s-L_u/u}{Q}\right\}.                \tag{4}
$$
A bracket straddling one half gives no decision. Negative $d$ or a ratio outside its admissible interval calls for checking calibration and the circuit assumptions. With bounded measurement errors, use the outer range over feasible data before deciding.

**Proof of (3).** The method uses a positive spectral measure, as in [inverse bounds for composites](https://epubs.siam.org/doi/10.1137/070683039). Here the continuation variable is the strength of a change at the interface.

Let $F(x)$ be the unit-voltage minimum at rate $z$ after adding $xG_i$ to each interface admittance. Thus $Y_j=F(ja)$ and $Y_C=F(-1)$. At the unperturbed minimum collect the oriented contact voltage drops times $\sqrt{G_i}$ in a vector $p$. Write the free potential changes as $v$, their unperturbed quadratic cost as $v^T H v$, and the changes of the weighted contact drops as $Bv$. Remove disconnected nodes so $H$ is positive definite. The full cost is exactly
$$
 F(0)+v^T H v+x\|p+Bv\|^2,\qquad B^T B\preceq \rho H .
$$
The inequality follows termwise because the $i$th contact contributes with weight $G_i+zC_i$ to $H$. Solving the minimum for $x\ge-1$ yields
$$
 F(x)-F(0)
 =x p^T(I+x B H^{-1}B^T)^{-1}p
 =x\int_{[0,\rho]}\frac{d\mu(\lambda)}{1+x\lambda}.
$$
Indeed the minimizing vector is $-xH^{-1}B^T(I+xBH^{-1}B^T)^{-1}p$. The measure puts the squared norm of each spectral projection of $p$ on the corresponding eigenvalue. Thus $d=0$ implies $p=0$. Otherwise normalize $d\mu/(1+a\lambda)$ by its mass $d$. Under this probability law the variable
$$
 X=\frac{1+a\lambda}{1+2a\lambda}
$$
has support in $[b,1]$ and mean $r$. Moreover $f(X)=(1+a\lambda)/(1-\lambda)$, whose mean is $(Y-Y_C)/d$. Since $f''(x)=2a(a+1)(2a+1)/[(2a+1)x-a-1]^3>0$ on this interval, Jensen's inequality and the chord bound give (3). For a single active eigenvalue the lower bound is exact.

**Imperfect calibration.** In fact the added capacitances may be $jP_i$ with $P_i>0$ and only a rate interval $m\le G_i/P_i\le M$ known, $0\le m\le M$. Redefine $F(x)$ to add $xzP_i$ to contact $i$, and use $a=1$ in $d,r,b$ with
$$
 \rho=\max_i \frac{zP_i}{mP_i+zC_i}.
$$
The spectral proof with weights $zP_i$ still works for $x\rho>-1$, even if $\rho\ge1$. For $t\ge0$ with $t\rho<1$ the difference $F(0)-F(-t)$ equals $d$ times the mean of
$$
 f_t(X)=\frac{t X}{(2+t)X-1-t}.
$$
This follows by replacing $1/(1-\lambda)$ with $t/(1-t\lambda)$ in the preceding integration. The function remains convex on $[b,1]$. By monotonicity of the unit-voltage minimum, $F(-m/z)\ge Y_C(z)$ and, if $M\rho<z$, $F(-M/z)\le Y_C(z)$. Thus $L_z=d f_{m/z}(r)$, and for $M\rho<z$ the upper bound is $U_z=d[(1-r)f_{M/z}(b)+(r-b)M/z]/(1-b)$ because $f_t(1)=t$. When $M\rho\ge z$, use $U_z=Y(z)$ instead. If $d=0$ all contact drops vanish at the minimum and it also solves the network with all electron-transfer conductances set to zero, giving zero difference. These bounds do not require independent variation of every contact.

## 4. Relation to quantum phase slips

Here an additional assumption is essential. Suppose the environment can be modeled by an equilibrium **Gaussian linear bath** even for the large phase excursion, with the standard Euclidean admittance kernel, as in the linear environment treatment in [this weak-link calculation](https://arxiv.org/pdf/1108.3553). Write $F_\phi(\tau)=(\hbar/2e)\phi(\tau)$ for flux in imaginary time. At zero temperature the environmental action in this model is
$$
 \frac{S_Y}{\hbar}=\frac{1}{2\hbar}\int_{\mathbb R}
  \frac{d\nu}{2\pi}\,|\widehat{\dot F_\phi}(\nu)|^2
       \frac{Y(|\nu|)}{|\nu|}.
$$
This normalization gives $C\int\dot F_\phi^2\,d\tau/2$ for the action of a capacitor. For a fixed neutral pair of opposite slips separated by $T$, take $\dot F_\phi=\Phi_0[g(\tau)-g(\tau-T)]$ with $g$ real, smooth, compactly supported and of integral one. At fixed finite circuit size,
$$
 \frac{S_Y-S_{Y_C}}{\hbar}
 =\frac{\Phi_0^2 Y(0)}{\pi\hbar}\log(T/T_0)+O(1)
 \quad (T\to\infty)                                           \tag{5}
$$
for a fixed reference time $T_0$. The capacitive action is bounded uniformly in $T$ by $Y_C(z)/z\le C_*$. In the difference, $|\widehat g(\nu)|^2[Y(|\nu|)-Y_C(|\nu|)]$ equals $Y(0)+O(|\nu|)$ near zero and decays rapidly at infinity. The remaining integral of $(1-\cos(\nu T))/\nu$ from zero to $1/T_0$ is $\log(T/T_0)+O(1)$ by integration by parts above $\nu T=1$. This gives (5). The logarithm is a diagnostic for this model only. A compact, nonlinear electron-transfer action, a gapped bath with vanishing DC response, or taking chain length to infinity first can invalidate its use to assign a mechanism. Work for a classical pulse and a quantum nucleation rate are different observables.

## 5. What could be tested

A suitable device would isolate one finite wrinkle, identify one weak link and measure the external circuit seen across that link after removing the link's own linear response. For the first test, bound the two total interface capacitances and use the measured link waveform or a calibrated drive with its shape and area. For the second, independently calibrate local exchange by junction spectroscopy and add controlled parallel capacitances, for example on a patterned replica with the same contact geometry. Voltage changes across the other bonds must stay in their linear range. An insulating spacer alone can change both $C_i$ and $G_i$. It need not realize the required perturbations. If the original link is inaccessible, or crystal structure and coupling change during the perturbation, a replica tests its own model and cannot settle the mechanism in the original sample.

**Reproducible example.** Run `python -B -I -X utf8 check.py` in this directory with Python 3. The standard-library script solves Kirchhoff equations in rational arithmetic. In consistent dimensionless units there are six islands, a port between islands 2 and 3 counting from zero, and inductances $(1/3,2/5)$ on the left and $(1/2,2/3)$ on the right. Each island has its own graphite node. Consecutive graphite nodes are joined by conductances $(2,3,2,1,4)$. Use $C=(1,2,1,2,3,1)$, $G=(2/3,1,2,1,2/3,1)$, $h_0=1$, $u=4s$. All 20 brackets contain the result of directly deleting $G$. The columns after $s$ in the [output](check_output.txt) are the lower bound, direct value and upper bound.

- At $s=1/8$, the ceiling alone gives $D\ge0.6582$, while the direct result is about $0.8242$.
- At $s=2$, the added-capacitance test gives $0.2225<D<0.4109$, while the direct result is about $0.2526$.

Thus different pulse durations in the very same circuit can give opposite answers to the majority question. With only $0.9\le G_i/P_i\le1.1$ known and the same controls, the interval at $s=2$ widens to approximately $[0.1893,0.5395]$ and becomes inconclusive. At $s=4$ even this wider calibration gives $[0.1051,0.2264]$ to four decimals and still decides in favor of retention. These are synthetic examples. No graphite parameters have been fitted, no superconducting state is inferred and no experimental assignment of the dominant mechanism is made. The listed verification method is expert review.
