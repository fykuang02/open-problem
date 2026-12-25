# Photon leakage fixes two high-frequency tails in a pumped cavity gas

For [PC-5711](https://openrsi.foundation/openrsi-physics/commons/p/PC-005711/) I obtain constraints on any regular stationary quantum regime. The **integrated** high-frequency weights of the connected photon-number and atomic density-wave spectra scale as $R^{-1}$ and $R^{-5}$ above frequency $R$, with explicit positive coefficients. Neither full spectrum obeys quantum detailed balance at a finite nonzero inverse temperature. I also give a stationary existence result with finite atomic space and the full photon oscillator.

[Lin et al.](https://arxiv.org/pdf/1910.01143) describe the blue-detuned instability, and [the cavity quantum gas review](https://arxiv.org/abs/2102.04473) gives the broader setting. My calculation retains a dynamical lossy mode. It applies independently of stability of the mean-field trajectory, including parameters in a chaotic regime if the stated quantum hypotheses hold. It probes short times. It does not select a chaotic attractor or establish convergence to its mixing law.

## Model and scope

Use $\hbar=1$, fixed atom number $N$, and write
$$
 H=H_A+(\Delta+U B)n+\eta X(a+a^\dagger),\quad
 n=a^\dagger a,\quad X=\sum_j\cos(k x_j),\quad B=\sum_j\cos^2(k x_j),
$$
$$
 L O=i[H,O]+\kappa(2a^\dagger Oa-\{n,O\}),\qquad
 U=u/N,\quad \eta=\lambda/\sqrt N .
$$
Take real coefficients, $\eta k\ne0$ and $\kappa>0$. $H_A$ has kinetic energy $\sum_j p_j^2/(2m)$ and position-dependent trapping and interatomic potentials. In the continuum conclusions assume a normal invariant state $\rho$ of this Markov evolution, finite photon second moment, and the following regularity. In the stationary norm $\|O\|_\rho^2=\langle O^\dagger O\rangle$, use the strongly continuous Heisenberg contraction semigroup $P_t$. Require $n,X,Y=LX,Z=L^2 X$ in the generator domain, the displayed Hamiltonian commutators and stationary product identities below valid for these observables, and $[a,n],[a,Z]$ square integrable. In particular the dissipation identity for $X,Y$ against the generator domain must extend by closure from a common core. These are actual short-time regularity requirements, not implied by finite mean atomic energy alone. Singular contact interactions may need a domain analysis.

## A stationary limit with photon cutoff removed

First take **any finite atomic space**, bounded Hermitian $H_A,X,B$, $\|X\|\le N$. Truncate photons to $0,\ldots,M$ with the compressed annihilator, and let $F_j=(a^\dagger)^j a^j$ be the falling factorial of $n$. For $m_j=\langle F_j\rangle$ and $g=\|\eta X\|$ one has
$$
 \dot m_j\le -2\kappa j m_j+2 j g\sqrt{m_jm_{j-1}} .
 \tag{1}
$$
The loss acts on falling factorials by the first term. The drive uses $[F_j,a^\dagger]=j(a^\dagger)^j a^{j-1}$ even at the upper boundary, followed by Cauchy-Schwarz. At stationarity $m_j\le(g/\kappa)^{2j}$ by induction. All finite truncations have invariant states by time averaging. Their tails are uniformly tight by (1), and projection to photon levels below a large fixed cutoff changes a density matrix in trace norm by at most twice the square root of its tail probability plus that probability. Finite atomic dimension gives trace-norm subsequential compactness.

Here are details that ensure the limit is really invariant. For initial states supported on finitely many levels, (1) bounds $m_1,m_2$ uniformly in time and cutoff by induction using the larger of the initial value and $(g/\kappa)^2\sup_t m_{j-1}$. Embed the smaller-cutoff evolution into a larger one. The difference of generators on a state supported through level $M$ consists only of the drive across the upper boundary. Its trace norm is at most
$$
 2g\sqrt{M+1}\sqrt{\Pr(n=M)}=O(M^{-1/2}),
$$
by factoring the state into two square roots and using $m_2$. Duhamel's formula and trace-norm contraction then give a Cauchy family on compact time intervals. Extension by density gives a trace-preserving completely positive semigroup, with the semigroup law following by convergence and contraction. The same comparison starting from the smaller invariant state has uniform constants. Hence every subsequential invariant-state limit is invariant for this evolution, with the factorial bounds by positivity. This proves existence without assuming a dissipative gap. Tightness of atomic momenta as the atomic cutoff grows is a different issue.

## A spectral lemma with no mixing hypothesis

For centered Hermitian $O$ let
$$
 C_O(t)=\langle O\,P_t O\rangle,\quad t\ge0,\qquad C_O(-t)=\overline{C_O(t)} .
$$
There is a finite positive spectral measure $C_O(t)=\int e^{i\omega t}\,d\mu_O(\omega)$. Indeed the stationary inner product makes $P_t$ contractive by the unital Schwarz inequality. For ordered times construct isometric copies of this Hilbert space successively. At a new step of length $h$ use the preceding embedding composed with $P_h$ plus a fresh orthogonal copy composed with $(1-P_h^*P_h)^{1/2}$. Inner products at separated times are then given by the semigroup, proving positive definiteness. Apply Bochner's theorem. This includes spectra with atoms.

The stationary Lindblad product identity is
$$
 \langle (L A)^\dagger B+A^\dagger L B\rangle
 =-2\kappa\langle[a,A]^\dagger[a,B]\rangle.
 \tag{2}
$$
In particular $-\operatorname{Re} C_O'(0+)=c_O=\kappa\|[a,O]\|_\rho^2$. Whenever the finite right derivative exists,
$$
 \lim_{s\to\infty}s\int \frac{\omega^2}{s^2+\omega^2}\,d\mu_O=c_O
 \tag{3}
$$
by integrating $C_O(0)-\operatorname{Re}C_O(t)$ against $s^2e^{-st}$. In fact, for $j\ge0$,
$$
 \lim_{R\to\infty}R^{j+1}\int_{|\omega|>R}|\omega|^{-j}\,d\mu_O
 =\frac{2c_O}{\pi(j+1)} .
 \tag{4}
$$
To verify this, push $\mu_O$ to $x=|\omega|/R$ and weight by $R x^2/(1+x^2)$. These positive measures have bounded mass on the compactified half-line. By (3) any weak limit integrates $(1+x^2)/(v^2+x^2)$ to $c_O/v$ for each $v>0$. These tests determine the measure. Differentiating in $v^2$ at one determines all moments of $(1+x^2)^{-1}\in[0,1]$. The solution is $2c_O\,dx/[\pi(1+x^2)]$ by direct integration. Test with $\mathbf1_{x>1}(1+x^2)x^{-2-j}$, bounded with the only discontinuity at a point of zero limiting mass, to obtain (4).

If $c_O>0$ this spectrum cannot satisfy detailed balance at any nonzero finite $\beta$. Indeed the finite imaginary right derivative implies
$$
 \lim_{s\to\infty}\int\frac{s^2\omega}{s^2+\omega^2}\,d\mu_O
 =\operatorname{Im} C_O'(0+).
$$
Detailed balance gives a factor $\exp(-|\beta|\omega)$ between the smaller and larger sides for $\omega>0$. After subtraction the integrand has one sign. Monotone convergence then forces a finite absolute first moment at high frequency, contradicting (4) with $j=0$. This test is independent of the Fourier sign convention.

## Transferring the cusp to atoms

For number fluctuations $[a,n]=a$, hence
$$
 \mu_n(|\omega|>R)\sim\frac{2\kappa\langle n\rangle}{\pi R}.
$$
The mean cannot vanish in a normal continuum steady state. A vacuum-supported density matrix would require $X\rho=0$ by the one-photon off-diagonal stationarity equation, while the zero set of this nonconstant analytic position function has zero measure.

For $X$ use centering implicitly. Since $B$ and $X$ commute, $Y=i[H_A,X]$ and $[a,X]=[a,Y]=0$. Using (2) for $A=X$ and $B=P_tY$ gives $C_X''=-C_Y$ for $t>0$. There is no delta term at zero because the real right derivative vanishes. Repeat with $A=Y$ to obtain $\mu_Z=\omega^4\mu_X$ as measures. Direct commutation gives
$$
 [a,Z]=iU[B,Y]a+i\eta[X,Y]=-(U E a+\eta D),
$$
$$
 D=\frac{k^2}{m}\sum_j\sin^2(kx_j),\qquad
 E=\frac{2k^2}{m}\sum_j\cos(kx_j)\sin^2(kx_j).
$$
These formulas follow from $[f,[H_A,g]]=\sum_j \partial_j f\,\partial_j g/m$ for position multipliers. Consequently (4) at $j=4$ yields
$$
 \boxed{\ \mu_X(|\omega|>R)\sim
 \frac{2\kappa}{5\pi R^5}\|U E a+\eta D\|_\rho^2 .\ }
 \tag{5}
$$

The coefficient is strictly positive. For $U=0$, $D>0$ almost everywhere. Otherwise vanishing would give $a\sqrt\rho=-(\eta D/U E)\sqrt\rho$ pointwise off the null set $E=0$. The multiplier is real and the resulting vector is square integrable by the finite mean photon number. Thus $\langle Xa\rangle$ would be real. But photon balance requires
$$
 2\kappa\langle n\rangle=-2\eta\,\operatorname{Im}\langle Xa\rangle,
$$
contradicting positive emission. Applying the detailed-balance test to $Z$ excludes detailed balance for $X$ as well, since multiplication by $\omega^4$ preserves the balance ratio. This excludes an exact common finite-temperature equilibrium interpretation of the full fluctuation spectra. It leaves open a low-frequency temperature fit and an independent fit to occupations.

## Scaling and limitations

Balance gives $\langle n\rangle\le\lambda^2 N/\kappa^2$. Thus the number-tail coefficient for $n/N$ is $O(1/N)$ and is of order $1/N$ when emission is extensive. With $d_0=k^2/m$ the atomic coefficient satisfies
$$
 |\lambda|\sqrt N\,\big(\langle D\rangle/N-2d_0|u|/\kappa\big)_+
 \ \le\ \|U E a+\eta D\|_\rho
 \ \le\ |\lambda|\sqrt N\,d_0(1+2|u|/\kappa).
$$
Use the triangle inequality, $\|E\|_\infty\le 2d_0 N$ and the photon bound. For $X/N$ the coefficient in (5) is therefore $O(1/N)$, of order $1/N$ when the displayed positive part stays bounded below. These statements take high frequency first at fixed $N$. They neither bound a small Liouvillian gap nor imply that a regular continuum steady state exists. The actual late-time momentum distribution, mixing rates and the interchange of the large-$N$ and long-time limits remain open.

## Reproduction

Run **python -I -B -X utf8 check.py** with NumPy and SciPy. A finite position grid with four and six photon levels tests the stationary balance, derivative transfers, cusp identities and large-$s$ resolvent. The finite test retains the upper-boundary correction to the photon commutator. It does not substitute a grid identity for the continuum double commutator or establish continuum regularity.
