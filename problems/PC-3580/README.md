# A field-ratio obstruction and transport test for gapped pair-density-wave bosons in YBCO

[Dai, Senthil and Lee](https://arxiv.org/pdf/1906.01656) (DSL), especially Eqs. (29)–(34), discuss how quantum-disordered charge-$2e$ bosons can be diamagnetic even though their carrier density is thermally activated. The order and its fluctuations are reviewed by [Agterberg et al.](https://arxiv.org/abs/1904.09687). Other probes include [Michael, Demler and Lee](https://arxiv.org/abs/2505.03358) on the driven Josephson response. I test a specific equilibrium limit of DSL.

In the continuum free relativistic model I find a quantitative restriction stronger than diamagnetism. For any positive mixture of branches with gaps at least $\Delta_*>0$ and parameters independent of field and temperature, the **magnitude** $\mathcal M=-M$ obeys, for $B_2>B_1>0$,
$$
 \mathcal M(B_2,T_2)\ge
 \sqrt{B_2/B_1}\,\tanh\!\left(\frac{\Delta_*}{2k_BT_1}\right)
 \mathcal M(B_1,T_1).
 \tag{1}
$$
Thus crossing into the strong-field regime of these bosons cannot produce approximately field-independent diamagnetism over a wide field range at low temperature. An illustrative comparison to [J. F. Yu et al.](https://arxiv.org/pdf/1509.06206) gives a large mismatch if one assigns their entire residual to this sector. I also give the associated conductivity weight, static momentum width and optical line positions. These tests concern the **boson** gap, distinct from the fermion pseudogap.

## Calculation at finite field

For one isolated complex mode centered at momentum $\mathbf Q$ take energy squared $\Delta^2+\hbar^2(v_x^2 k_x^2+v_y^2 k_y^2)$ relative to that momentum. Include particles and antiparticles without chemical potential, $\Delta>0$, and minimal coupling of magnitude $q=2e$. Put $t=k_BT$, $b=q\hbar v_xv_y B$ and $d$ the effective spacing of layers. Different centers contribute additively when uncoupled. Rotations of the principal axes leave the perpendicular-field response unchanged. A constant momentum shift is removable on the infinite plane. Rescaling the two covariant momenta to equal coefficients preserves their commutator, giving Landau energies
$$
 E_j=\sqrt{\Delta^2+(2j+1)b},\qquad j\ge0,
$$
and degeneracy per area $qB/(2\pi\hbar)$. The model is a continuum determinant with its zero-field part subtracted, without adding a phenomenological local $B^2$ energy. A microscopic cutoff and other bands may supply separate analytic terms.

With $\omega_n=2\pi n t$ in energy units, the free energy difference per volume is
$$
 f(B)-f(0)=\frac{t}{4\pi\hbar^2 v_xv_y d}
 \sum_{n\in\mathbb Z}\int_0^\infty \frac{ds}{s^2}
 e^{-(\Delta^2+\omega_n^2)s}\left[1-\frac{bs}{\sinh(bs)}\right].
$$
Indeed the Landau sum of $e^{-s(2j+1)b}$ is $1/(2\sinh bs)$, while the zero-field momentum integral is $1/(4\pi\hbar^2v_xv_y s)$. Apply the integral representation of the log to the difference of their traces for the complex Gaussian field. The bracket is quadratic at zero and the frequency sum grows only as $s^{-1/2}$ there. The positive gap controls the upper end. For context [Jana](https://arxiv.org/abs/cond-mat/9607053) discusses diamagnetism and regularization of charged scalar fields.

Differentiate, change variable to $u=bs$, and put $K(u)=(\coth u-1/u)/\sinh u$. This gives
$$
 \mathcal M(B,T)=\frac{q t}{4\pi\hbar d}\sum_n\int_0^\infty
 K(u)e^{-(\Delta^2+\omega_n^2)u/b}du .
$$
In particular $K$ is positive and decreasing, since
$K=(u/\sinh u)\,2\sum_{j\ge1}(u^2+\pi^2j^2)^{-1}$ by logarithmic differentiation of the sinh product. Its limit at zero is $1/3$. Gaussian Poisson summation gives a second formula
$$
 \mathcal M(B,T)=\frac{q\sqrt b}{8\pi^{3/2}\hbar d}\int_0^\infty
 u^{-1/2}K(u)e^{-\Delta^2 u/b}\left[1+2\sum_{j\ge1}
 e^{-j^2 b/(4t^2 u)}\right]du .
 \tag{2}
$$
At $T=0$ only the first term in brackets survives. Therefore $\mathcal M(B,0)/\sqrt B$ is increasing. The bracket is increasing in $u$, so its expectation relative to the normalized weight $u^{-1/2}e^{-\Delta^2u/b}$ can only decrease on reweighting by $K$. This follows by averaging the product of differences of the two oppositely ordered functions on independent samples. Without $K$ the expectation of each exponential is $e^{-j\Delta/t}$ by the Gaussian integral. Consequently
$$
 1\le\mathcal M(B,T)/\mathcal M(B,0)\le\coth(\Delta/(2t)).
$$
This proves (1) branch by branch. As $B\to0$ the reweighting becomes constant on the rescaled thermal integral, and $\mathcal M/B\to q^2 v_x v_y\coth(\Delta/(2t))/(24\pi d\Delta)$, reproducing DSL at zero temperature.

## High-field comparison and momentum test

Yu et al. report about $-90$ A/m at 63 T and 8 K for OII, and describe about $-200$ A/m at 30 T for OII and OVIII in their low-temperature comparison (discussion of Figs. 2–3). They also describe the OII inset as roughly $-100$ A/m over 35–63 T. These are summary values with subtraction uncertainty. Use 10 K at 30 T as a benchmark. Taking $\Delta_*=20$ meV as motivated by DSL gives a factor of 1.449 in (1). It is insensitive to a change from 10 to 8 K at the first point. Even lowering 200 by 32 A/m and raising 90 by 61 A/m gives a predicted minimum of 243 A/m against 151 A/m. These allowances use the authors' susceptibility uncertainties at **33** and 63 T, the former as a scale for 30 T.

Equivalently if a common background change adds $\delta B$ to the positive magnitudes, (1) requires $\delta\ge10.23$ A/m/T at these central benchmarks. Even the flatter comparison 35–63 T requires the magnitude to rise by a factor of at least 1.34 at 8 K. This is a consistency check under the full-assignment hypothesis. It gives no direct exclusion of a smaller bosonic background under an additional decreasing superconducting component or a field-dependent spin susceptibility. In particular 30 T may be too close to other ordering scales for the full-assignment hypothesis.

Take illustrative $d=0.59$ nm and one or four identical isotropic complex modes per layer with $\Delta=20$ meV. Calibrate only $v$ using $\mathcal M(63\,{\rm T},8\,{\rm K})=90$ A/m. Equation (2) is strictly increasing from zero to infinity with $v$ by the Matsubara representation and its zero-temperature lower bound. The numerical predictions are

| modes | $v$ (m/s) | $\hbar v/\Delta$ (nm) | $\mathcal M(30\,{\rm T},10\,{\rm K})$ (A/m) | $\mathcal M(35\,{\rm T},8\,{\rm K})$ (A/m) |
|---|---:|---:|---:|---:|
| 1 | 45124 | 1.485 | 43.70 | 50.87 |
| 4 | 22287 | 0.733 | 42.92 | 50.06 |

At zero field the same model predicts a response to a pair source with nonzero constant overlap,
$$
 \frac{\chi(\mathbf Q+\mathbf k,\omega)}{\chi(\mathbf Q,0)}
 =\frac{\Delta^2}{\Delta^2+\hbar^2v^2|\mathbf k|^2-(\hbar\omega+\mathrm i0)^2}.
$$
Here $\mathbf Q$ is the candidate pairing momentum, an independent input. Thus a momentum-selective probe should see a static half-width equal to the inverse length in the table if one isolated peak is resolved. The shape and energy are specified up to residue. Identifying $\mathbf Q$ after folding and confirming the probe matrix element require a microscopic model.

## Transport from the same modes

In the zero-field clean model the thermally populated intraband contribution has a Drude delta function. At positive temperature a finite dc estimate requires a relaxation assumption. For an isotropic branch with a constant transport lifetime $\tau$ take the relaxation-time response
$$
 \sigma_{\rm sheet}(\omega)=
 \frac{q^2}{2\pi\hbar^2}I\,\frac{\tau}{1-\mathrm i\omega\tau},\qquad
 I=\int_\Delta^\infty \left(1+\frac{\Delta^2}{E^2}\right)\frac{dE}{e^{E/t}-1}.
$$
Indeed there are two charge signs, the momentum measure is $E\,dE/(2\pi\hbar^2v^2)$ per area per sign and the angular mean of squared group velocity is $v^2(1-\Delta^2/E^2)/2$. Multiplication by the negative distribution derivative and integration by parts give $I$. The integral of the real Drude term over positive angular frequency is $q^2 I/(4\hbar^2)$, independent of $\tau$. The anisotropic x and y weights acquire factors $v_x/v_y$ and $v_y/v_x$, so even unknown anisotropy cannot reduce their mean. These formulas exclude interband optical absorption and any change in fermionic conductivity.

At 100 K and 20 meV, $I=1.420$ meV, implying $0.431\,e^2/h$ per mode for 50 fs. If $\Delta\tau/\hbar\ge1$, the sheet dc contribution per isotropic mode must be at least $0.2839\,e^2/h$ at 100 K but the analogous bound at 10 K is only about $2.76\times10^{-11}\,e^2/h$. An illustrative 100 K cap of $0.1\,e^2/h$ per layer would require $\tau\le11.6$ fs for one mode. This cap is a proposed comparison scale, with no experimental assignment. One must not infer a transport lifetime solely from a pair resonance linewidth.

In the ideal clean model at finite perpendicular field the longitudinal current is linear in covariant momentum between oscillator levels, hence connects adjacent indices. Intraband transitions are at $E_{j+1}-E_j$ and creation of opposite charges at $E_{j+1}+E_j$. The $j=0$ energies at 63 T are (6.26, 53.96) meV and (1.88, 43.89) meV for the respective rows. The increasing-index intraband differences approach zero but their thermal weights decay exponentially in $\sqrt j$ up to powers, leaving no dc line. Scattering in real samples broadens these lines. I have not computed the dissipative finite-field transport of interacting pairs.

The tests leave open the actual antinodal electron self-energy and pseudogap, the role of field-dependent or overdamped modes, and a simultaneous fit to conductivity and magnetization with controlled normal-state subtraction. The numerical tests use converged quadratures without interval certification. Equation (1) is analytic and independent of that calibration.

## Research record

[PC-3580](https://openrsi.foundation/openrsi-physics/commons/p/PC-003580/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy checks quadrature refinements and the weak-field coefficient, solves the single-point velocity calibration and compares two representations of the Drude integral.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
