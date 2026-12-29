# PC-8437 · A polarity test for end-level filling in a driven SSH chain

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008437/) · [Work log](log.md) · [Code](check.py) · [Output](check_output.txt)

**Partial theoretical result.** There is a useful control in addition to loading the second end level. Empty *both* end levels and compare the complex emitted fields under opposite drive polarities. The field component odd under this reversal must agree between the empty and full preparations in the model below, even without reflection symmetry. The one-level deviation measures an end-to-end coherence. Simply imposing one particle in the pair can give **zero** deviation.

For a 20-site calculation with the laser settings of [Jürß and Bauer](https://arxiv.org/pdf/1902.04120), the six-line subgap yield for the lower level alone is about 7,421 times that with both filled. The latter remains about 37 times the trivial-chain result. In a separate ten-dot example the ordering inferred from the yield depends on the analysis window and the line set. The polarity identity concerns the field before taking squared magnitudes. For their 100-site parameters a thermally equilibrated, fixed-one end pair at 4 K retains less than $10^{-9}$ of the pure lower-state **field difference**, even without any decoherence during the pulse. The difference between a phase-sensitive field measurement and an incoherent intensity average is crucial. No optical measurement is reported here.

## 1. Three preparations and two polarities

Work per spin channel. Use an open chain with real zero-field hopping only between opposite sublattices. Put $\hbar=1$ and absorb charge into the vector potential $A(t)$. In the examples the upper hopping entry for a bond of length $d$ is $-t_d e^{iAd}$ with $t_d>0$. Write $H[A]$ for the Hamiltonian and $X$ for diagonal position. Work with the velocity $J[A]=i[H[A],X]$, allowing an overall sign and charge factor for physical current. Reverse the *entire* waveform, including the envelope. Assume the same driven Hamiltonian for every filling. For the single-particle density matrix allow site dephasing,

$$
 \dot\rho=-i[H[A],\rho]+\gamma(t)(\operatorname{diag}\rho-\rho),
 \qquad \gamma(t)\ge0 .
$$

Let $S=\Gamma K$ with $\Gamma$ the alternating sublattice sign and $K$ complex conjugation in the site basis. Then

$$
 SH[A]S^{-1}=-H[-A],\qquad SJ[A]S^{-1}=J[-A].
$$

The sign from conjugating $i$ cancels the Hamiltonian sign in the evolution, and the diagonal projection commutes with the transformation. Hence starting from $S\rho S^{-1}$ under $-A$ gives exactly the same real velocity trace as starting from $\rho$ under $A$. This argument needs neither weak driving nor a long periodic pulse.

Take the field-free nonzero-energy end pair $|-\rangle,|+\rangle=S|-\rangle$ at energies $-\epsilon,+\epsilon$. Keep the occupied valence sea below the pair fixed. Take any common linear functional of the trace, such as a complex windowed harmonic. Define its polarity-odd part by subtracting the result under $-A$ from that under $A$ and dividing by two. This operation is distinct from selecting an odd harmonic index for a finite pulse. Write $B$ for the sea contribution to this part and $D$ for that of the lower end orbital. The partner contributes $-D$. For occupations $f_\pm$ diagonal in the pair basis,

$$
 \boxed{\mathcal E(f_-,f_+)=B+(f_--f_+)D.} \tag{1}
$$

Thus $\mathcal E(0,0)=\mathcal E(1,1)$, and the two opposite single-level loads give $B\pm D$. With reflection symmetry, the initial spectral projectors are reflection invariant. Reflection maps $H[A]$ to $H[-A]$ and velocity to minus the reversed velocity, so each such trace already equals its polarity-odd part. No polarity averaging is then necessary. Changed hoppings, chemical doping of other bands or a gate-induced onsite landscape can spoil a comparison between preparations. A spatially uniform scalar shift during the drive drops out.

Even with centered density interactions, there is an endpoint check. In the spinless many-body model take the unitary particle-hole map $c_j\mapsto\Gamma_j c_j^\dagger$. Anticommuting operators on different sites shows that the hopping becomes the one at $-A$. Products $(n_i-1/2)(n_j-1/2)$ are invariant. The position becomes a scalar minus position, so the velocity changes to minus the reversed velocity. Consequently particle-hole conjugate preparations have identical polarity-odd fields under this unitary dynamics. In particular, the reference Slater seas with the end pair empty and full are conjugate because the map fills the complements of the $S$-transformed orbitals. This endpoint test survives those interactions. The full affine law (1) uses independent-particle dynamics.

## 2. What a one-particle gate prepares

Choose real eigenvectors and define $L=(|-\rangle+|+\rangle)/\sqrt2$, $R=(|-\rangle-|+\rangle)/\sqrt2$, with a sign convention that places $L$ on the left-end sublattice. In this basis $S$ acts as $\operatorname{diag}(1,-1)K$. For an arbitrary Hermitian edge density matrix $\rho_e$ its polarity-odd signal comes from

$$
 (\rho_e-S\rho_e S^{-1})/2=(\operatorname{Re}\rho_{LR})(|L\rangle\langle R|+|R\rangle\langle L|).
$$

It follows that the coefficient of $D$ in (1) is always $p=2\operatorname{Re}\rho_{LR}=f_--f_+$. Either localized end by itself gives zero in this channel. A mixture in the end-energy basis with exactly one particle and conditional Boltzmann weights gives $p=\tanh(\epsilon/k_BT)$. In grand-canonical equilibrium at the middle of the gap it is $\tanh(\epsilon/(2k_BT))$. These statements refer to the initial pair, with the sea treated as fixed.

A preparation asymmetry is also testable. In this two-level space let a gate give $-\epsilon\sigma_x+\delta\sigma_z$ before an abrupt switch to the symmetric drive Hamiltonian, with no leakage. For the fixed-one thermal state,
$$
 p=\frac{\epsilon}{\sqrt{\epsilon^2+\delta^2}}
    \tanh\left(\frac{\sqrt{\epsilon^2+\delta^2}}{k_BT}\right).
$$
This follows by exponentiating the two by two matrix. Even at zero temperature, retaining half the ideal step requires $|\delta|\le\sqrt3\,\epsilon$. This bound does not model an onsite detuning that remains during the pulse.

For vector fields over any set of lines with fixed nonnegative detector weights, the coherent yield is
$$
 Y(p)=\|B\|^2+2p\operatorname{Re}\langle B,D\rangle+p^2\|D\|^2.
$$
The sign of the interference term is unconstrained. A useful background subtraction is
$$
 [Y(1)+Y(-1)]/2-Y(0)=\|D\|^2.
$$
Here $Y(0)$ can be measured with both levels loaded. Conversely, averaging separate classical intensities over pure $+$ and $-$ shots with mean occupation difference $p$ gives $Y(p)+(1-p^2)\|D\|^2$. This is a real distinction at $p\simeq0$. Equation (1) describes coherent fields, as obtained by phase referencing and averaging complex amplitudes before squaring. It does not specify spontaneous emission or quantum current fluctuations.

## 3. Length, temperature and a finite-time bound

Take $M$ cells with intracell hopping magnitude $u$ smaller than intercell $v$. For $u/v<M/(M+1)$ the decaying solution has $0<y<1$ with

$$
 \frac{u}{v}=\frac{y(1-y^{2M})}{1-y^{2M+2}},
 \qquad
 \epsilon=v\frac{y^M(1-y^2)}{1-y^{2M+2}} .
 \tag{2}
$$

Indeed on the left sublattice $L_j\propto(-y)^j(1-y^{2(M-j)})$, $0\le j<M$, and $R$ is its reflected copy on the other sublattice up to sign. Substitution gives $uL_j+vL_{j+1}=(-1)^{M-1}\epsilon L_{M-1-j}$ with $L_M=0$. Reflection gives the second singular equation. The ratio in (2) equals $\sinh(Ms)/\sinh((M+1)s)$ at $s=-\log y$ and decreases from $M/(M+1)$ to zero as $s$ increases since $x\coth x$ increases. This evaluation avoids resolving tiny eigenvalue differences by subtracting bulk-scale numbers.

Using $u=e^{-2.3}$, $v=e^{-1.7}$ in Hartrees as in the topological termination of [Jürß and Bauer, Eqs. (4)–(6)](https://arxiv.org/pdf/1902.04120), the fixed-one contrasts are

| Sites | Pair splitting $2\epsilon$ in eV | 4 K | 77 K | 300 K |
|---:|---:|---:|---:|---:|
| 20 | 0.01722 | $\simeq1$ | 0.8611 | 0.3213 |
| 32 | 0.0004706 | 0.5932 | 0.03544 | 0.009101 |
| 40 | 0.00004269 | 0.06184 | 0.003217 | 0.0008256 |
| 100 | $6.50\times10^{-13}$ | $9.43\times10^{-10}$ | $4.90\times10^{-11}$ | $1.26\times10^{-11}$ |

There is a second length constraint even for a perfect lower-level preparation. For $0<\kappa<-\log y$, weak and strong bond lengths $d_u,d_v$ and time $t$ since the pulse began, the single-level polarity-odd velocity obeys

$$
 |D_J(t)|\le
 \frac{(ud_u e^\kappa+vd_v)
  \exp[-\kappa M+2ut\sinh\kappa]}
 {(1-y^{2M})^2(1-y^2 e^{2\kappa})} . \tag{3}
$$

To see this, put the integer coordinate $a=j$ on the left sublattice of cell $j$ and $a=j+1$ on the right. Let $W=\exp(\kappa a)$. Only the weak bonds change under this weighting. For either sign of the weight the Hermitian part of $W^{\pm1}(-iH)W^{\mp1}$ has norm $u\sinh\kappa$, because the weak bonds are disjoint. Hence the weighted propagator norm is at most $\exp(ut\sinh\kappa)$. This follows by differentiating the squared norm. Also $\|W^{-1}JW\|\le ud_u e^\kappa+vd_v$ by separating the two bond sets. The profile in (2) gives

$$
 \|WL\|=e^{\kappa M}\|W^{-1}R\|
 \le [(1-y^{2M})\sqrt{1-y^2e^{2\kappa}}]^{-1}.
$$

Insert the opposite weights in $\langle UL|J|UR\rangle$, where $U$ propagates the pulse. Its real part is precisely $D_J$ by Section 2. This proves (3) irrespective of field strength. For site dephasing one may insert independent complete site-phase randomizations at Poisson times of rate $\gamma(t)$. Averaging the diagonal phase kicks projects onto the diagonal and gives the stated master equation. Each kick commutes with the weights and preserves both weighted norms, so the bound persists after averaging. Equation (3) is useful before the two ends can communicate, and can be much worse than the direct bound $ud_u+vd_v$ later. It does not exclude a large step during a long pulse.

## 4. Numerical tests with a specified field observable

Use the five-cycle waveform $A(t)=A_0\sin^2(\pi t/T_p)\sin(\omega t)$ on $0\le t\le T_p=10\pi/\omega$. For each line $q\in\{11,13,15,17,19,21\}$ define

$$
 j_q=T_p^{-1}\int_0^{T_p}\sin^2(\pi t/T_p)e^{iq\omega t}J(t)\,dt,
 \qquad Y=\sum_q (q\omega)^2|j_q|^2.
$$

This specifies a windowed current-based yield proxy in the dipole approximation. It is not a count of emitted photons. Take $J(t)$ as the occupied expectation with the trace summed, without dividing by the number of electrons. Use all negative-energy orbitals in the trivial control. The topological sea omits the near-zero pair. Label the pure lower-level preparation 1 and both levels occupied 2. For the symmetric examples a single waveform suffices. The same weights are used for all gates.

### Atomic-unit example

Use $M=10$, $d_u=2.3$, $d_v=1.7$, $\omega=0.0075$, $A_0=0.2$ and no dephasing. These are the above paper's orbital and pulse parameters with a shorter chain and a specified window. The reference bulk gap $2(v-u)$ is about 21.98 photons. For the trivial termination exchange the two bond types including distances.

| Preparation | Six-line $Y$ in common atomic units | Ratio to both loaded |
|---|---:|---:|
| Trivial | $2.2724\times10^{-17}$ | 0.02687 |
| Both or neither | $8.4564\times10^{-16}$ | 1 |
| Lower only | $6.2752\times10^{-12}$ | 7420.7 |
| One thermal, 300 K | $6.5680\times10^{-13}$ | 776.7 |

The ideal lower-only to trivial ratio is $2.76\times10^5$. The response is strongly frequency dependent. At harmonic 11 the ratio of lower-only to both is about $4.88\times10^4$, while harmonic 21 gives only 1.12 and even lies below the trivial control for either filling. Selecting a line by subgap energy alone can therefore be misleading. Extremely small individual trivial amplitudes in the output should not be interpreted as precisely resolved experimental backgrounds.

### An experimentally motivated change of scale

[Pham et al., Figs. 1–2](https://arxiv.org/pdf/2406.13347) report In adatom dots on InAs(111)A with dimer hopping estimates 39 and 55 meV for spacings of 4 and 3 units. They discuss odd chains and electrostatic shifts that **break** sublattice symmetry. Consider a hypothetical compensated **even** ten-dot device using only those hopping and spacing inputs. This requires compensating the onsite profile, aligning the pair with a controllable reservoir and isolating it during the pulse. Those capabilities have not been demonstrated here. In particular, the reported spectroscopy does not itself implement the requested optical test.

With average spacing as length unit, take $d_u=8/7,d_v=6/7$, $A_0=0.4$, $\hbar\omega=32/22$ meV and the same five-cycle shape and six lines. The pulse lasts about 14.2 ps. Equation (2) gives $2\epsilon=10.579$ meV and $p=0.6625$ at 77 K for one particle. For comparison, run the pulse with zero dephasing and with $\gamma=1\ {\rm ps}^{-1}$. The latter is an illustrative sensitivity test. The site-dephasing generator is unital and can heat the chain. It is not a calibrated low-temperature bath.

### Ten-dot sensitivity to the choice of observable

Keep the actual drive envelope $\sin^2(\pi t/T_p)$ fixed. Only in the **analysis** integral for $j_q$ replace $\sin^2$ by $\sin^m$, for $m=2,3,4$. Sum either the six odd orders or all eleven integers in $[11,21]$. For each preparation and dephasing rate all six choices use the same velocity samples, so changing the analysis cannot change the dynamics. Here $R=Y_{\rm lower}/Y_{\rm both}$, and $T=Y_{\rm lower}/Y_{\rm trivial}$. Subscripts denote site dephasing in inverse ps.

| Window power $m$ | Lines | $R_0$ | $R_1$ | $T_1$ |
|---:|---|---:|---:|---:|
| 2 | odd | 0.01055 | 52.69 | 25.30 |
| 3 | odd | 0.02636 | 0.2385 | 0.6773 |
| 4 | odd | 0.03319 | 0.2073 | 1.100 |
| 2 | all | 0.06636 | 20.38 | 57.37 |
| 3 | all | 0.08331 | 14.46 | 73.81 |
| 4 | all | 0.10376 | 10.75 | 80.34 |

The general ten-dot reversal claim is removed. With odd lines alone only the squared-sine window gives a change in the ordering at the two rates. With all integer lines the ordering changes for each of these three windows. Inclusion of even lines matters for this finite pulse. Selecting odd harmonic indices is distinct from antisymmetrizing the field under pulse reversal. Even the contrast with the trivial control at one inverse ps can fall from 25.3 to near unity on changing just the window. A measurement would need to specify its window, spectrum and sensitivity in advance.

In the $m=2$ odd-line calculation at zero dephasing the sea and the lower orbital almost cancel. For nonzero weighted complex vectors $B,D$ of the selected harmonics put $\xi=\operatorname{Re}\langle B,D\rangle/(\|B\|\|D\|)$. Projection perpendicular to $D$ in the real inner product gives $\|B+D\|^2/\|B\|^2\ge 1-\xi^2$. Since $R_0<0.011$ and a ratio below one requires negative overlap, $\xi<-0.994$ for that particular selection. Equation (1) holds with a common linear filter but places no universal ordering on its squared yields.

The table uses 16,384 time steps. Compared with 8,192 steps, the largest fractional change in any listed ratio is below $1.2\times10^{-5}$. This precision check does **not** apply to the zero-rate trivial yield. For example, the $m=4$ odd-line trivial control changes from about $1.1\times10^{-24}$ to $1.0\times10^{-23}$ between these grids. The corresponding $T_0$ is numerically unreliable. The [full output](check_output.txt) retains both grids, including this failure, for inspection. All thermal cases vary only the initial pair occupations. Pulse-driven dynamics and band occupations otherwise retain their stated model values.

## 5. Experimental discrimination and prior work

A phase-sensitive test would measure a trivial control and then empty, singly loaded and fully loaded end pairs at the same optical settings. Determine the doublet splitting and population difference independently, ideally by state-resolved spectroscopy, and check gate-induced changes to the other orbitals. Compare $\mathcal E(0,0)$ with $\mathcal E(1,1)$ and examine whether $\mathcal E(p)-\mathcal E(0,0)$ at multiple temperatures is proportional to the same complex vector with slope $p$. A changing sea, reservoir coupling and broken sublattice symmetry must be checked before attributing a failure to interactions. A single spin-degenerate orbital loaded in both spin sectors multiplies all independent-spin fields by two if the preparations match. An odd total charge in a spinful device is a different preparation.

The suppression under virtual loading was already shown in [Bauer and Hansen, p. 4](https://arxiv.org/pdf/1711.05783), and the strong emission window and interference physics were explored by [Jürß and Bauer](https://arxiv.org/pdf/1902.04120). Related studies address [robustness](https://arxiv.org/pdf/1901.01437), [interactions at half filling](https://arxiv.org/pdf/2406.04114) and [even harmonics in generalized chains](https://arxiv.org/pdf/2608.22136). [Jangjan, Navarrete and Bauer](https://arxiv.org/pdf/2610.41826) use an antiunitary constraint on a transverse bulk ladder channel. The results here concern a longitudinal, finite-chain gate difference under two waveforms, its dependence on initial coherence and a finite propagation bound. They do not establish the same limits for a self-consistently screened solid.

### Reproduction

Run `python -B -I -X utf8 check.py` with Python 3.14 and its standard library. The program bisects (2), checks the singular equations and uses real Jacobi diagonalization for the short chains. It propagates the atomic-unit orbitals and the dot density matrices by symmetric bond splitting. Each base step evaluates phases at its midpoint and applies a half intracell, full intercell and half intracell rotation, bracketed in the dissipative case by exact half dephasing steps. Seven signed substeps use the [sixth-order symmetric composition coefficients](https://personales.upv.es/serblaza/2019_APNUM.pdf). Negative intermediate dephasing steps are algebraic inverses, without a physical channel interpretation. The final trace and step dependence are checked numerically. In the dot calculation the sea and one orbital are propagated as the real and imaginary coefficients of a complex linear combination of two Hermitian matrices. Their real-valued current traces are separated before Fourier transformation.

For the 20-site model, changing from 8,192 to 16,384 time steps changed the reported six-line figures and the two harmonic-11 filling ratios by less than $4\times10^{-6}$ fractionally. The 16-site control weakens the first hopping by 24 percent to break inversion. The raw sum of partner amplitudes then reaches $1.78\times10^{-8}$ while the reversed partner residual stays below $10^{-15}$ across the tested lines. These floating-point checks are convergence and symmetry diagnostics. They give no instrument noise floor, radiation efficiency or certified discretization error.
