# PC-2169 · Spin transport from inverse-square to hyperbolic exchange

*Consolidated manuscript for [PC-2169](https://openrsi.foundation/openrsi-physics/commons/p/PC-002169/), 23 December 2026. The [archived submission](https://github.com/fykuang02/PC-2169/tree/2fd8a0d13082ed88cfa7117af5aa066bc0d87902) contains the original text, verification scripts and recorded outputs.*

<a id="sec-1"></a>

## 1. Main results and proof routes

**Partial result.** We prove zero spin Drude weight at every fixed positive $\kappa$, and strict power bounds on both sides of the growth of the time-averaged signed second moment. The exact KPZ exponent remains open.

In units $J=1$ let $M_2(t)=\sum_x x^2\varpi(S_x^3(t)S_0^3)$ in the infinite-temperature, zero-field product trace. Take infinite volume first. For some absolute $\gamma>0$ and each fixed $0<\kappa<\infty$,

```math
 c_\kappa T^{3/5}
   \le \left(\frac1T\int_0^T M_2(t)\,dt\right)^{1/2}
   \le C_\kappa T^{1-\gamma}
     \qquad (T\ge1).
```

The limsup of the logarithmic growth exponent of the middle quantity is at least $(3-\sqrt3)/2$. The signed moment can also probe the tails of a correlation profile. These results do not by themselves identify its central shape.

The change at $\kappa=0$ is tied to the long-distance tail of the level-one Yangian kernel. We determine the order $\kappa^{-2}$ of the first fixed fractional loss of current memory and compute the loss before this scale. At the inverse-square endpoint we also derive the entire infinite-temperature longitudinal structure factor and the transverse frequency law at any filling.

[Read the precise statements](#sec-2) · [Problem, sources and comparison with prior work](#sec-27) · [Dated research log](#sec-28)

### Reading guide and common notation

The thermodynamic limit precedes the large-time limit for the line. Sections 3–13 consider positive $\kappa$, with the limits and uniformity specified in each result. Sections 14–20 study the approach to the inverse-square point. Sections 21–26 treat the periodic inverse-square chain, distinguishing finite size from fixed momentum in infinite volume. The final two sections give the literature and the original dated research record.

#### State, time and observables

* Write $\varpi$ for the product of normalized spin traces and $\varpi_N$ for its restriction to $N$ sites. A subscript naming a set restricts the trace to that set. The product state with up-spin probability $p$ is $\varpi^{(p)}$. Its longitudinal susceptibility is $\chi_p=p(1-p)$, with $\chi=\chi_{1/2}=1/4$. The letter $p$ in a momentum argument, for instance $k=p/t$, is instead a real Fourier variable. The subscripted $p_i$ in the rational deformation is a field.
* Each spin is $S^a=\sigma^a/2$, with $a=3$ longitudinal and $S^\pm=S^1\pm iS^2$. Write $C_{ij}=\mathbf S_i\times\mathbf S_j$. An explicit $J$ denotes the nearest-neighbor exchange on the line or the exchange prefactor of the periodic Hamiltonian. Elsewhere use $J=1$. The Liouvillian acts by commutator, with Heisenberg evolution $e^{itL}$.
* The cut observable $j_x^a$ and the density $j^a$ of Section 3 represent the same current per site once summed over translates. Denote its zero-momentum vector by $\mathcal J^a$, omitting $a$ for a fixed component. Thus $C_\kappa(t)$ is a current autocorrelation, $V_\kappa=C_\kappa(0)$ and $C^{zz}(q,t)$ is a spin correlation. A normalized width divides the signed second moment $M_2$ by $\chi$ before taking the square root. We use the unnormalized $w(t)=\sqrt{M_2(t)}$, its running maximum $W(T)$ and its root mean square $R(T)$.
* In the line fiber an anchor at $x$ has phase $e^{-ikx}$. The corresponding displacement sum in the norm carries $e^{iku}$. The periodic spin modes use $e^{-iqj}$ at site $j$. The finite-ring propagation statement retains its phase explicitly.

#### Parameters, kernels and measures

* Set $\tau=\tanh\kappa$, $\xi=\min(1,\kappa)$ and $\Theta_\kappa=\xi^{-2}$ for $\kappa>0$. The scale $\Theta_\kappa$ measures time in exchange-one units. In the cubic identities and the scattering proof the odd kernel $\mathfrak c(r)$ is $\coth(\kappa r)$ for $r\ne0$ and zero at the origin. The normalized Yangian kernel is $\tau\mathfrak c(r)$. In the rational deformation $\mathfrak r(x)=(x+1)/(x-1)$ and $\mathfrak r_{ij}=\mathfrak r(z_i/z_j)$.
* $\omega$ is a frequency. The positive current measure is $\mu_\kappa$, with mass $V_\kappa$. The spin measure $\sigma_k$ has mass $\chi$. Section 12 tests gaps using a smooth function $\psi_{\mathrm f}$. The spatial decay rate $\sigma_{\mathrm{loc}}$ and the partition coefficient $\operatorname{Mob}(\mathcal P)$ occur in Sections 4 and 23, respectively.
* $\nu_\kappa$ is the Euler velocity distribution at fixed positive $\kappa$. In Sections 14–20 the endpoint distribution is $\nu_0$, the uniform probability law on $[-\pi/2,\pi/2]$. The two limits have different orders. $`D_*`$ is the limiting velocity commutator, $D_\pm$ its restrictions and $D_t$ a cutoff commutator. $D_N$ in Section 21 is the finite-ring operator. The rational derivation $\mathcal D$ first appears in Section 22.
* Auxiliary scales are specified in their proofs. In particular a bare $R$ can be a cutoff radius, while $R(T)$ always denotes the averaged width. The diameter $\mathfrak d$ of the three new sites in Section 7, the separation $\ell_{\mathrm{sep}}$ of Section 6 and the coefficient $\mathfrak b(a,b)$ of Section 8 are local to their estimates. Positive constants $c,C$ can change between estimates. Parameter dependence is indicated where uniform bounds matter.

#### Contents and equation index

Each equation code has one target. The cubic bounds use P1–P22 and T1–T4. The sharp-time estimates use Q1–Q5 and the onset spectrum uses E1–E5. A reference to a numbered equation in another publication names that publication separately.

| Section | Equations |
| --- | --- |
| [1. Main results and proof routes](#sec-1) | — |
| [2. Infinite-temperature transport in the hyperbolic Inozemtsev chain](#sec-2) | — |
| [3. The vanishing spin Drude weight at every fixed positive range parameter](#sec-3) | [D1](#eq-d1) · [D2](#eq-d2) · [D3](#eq-d3) · [D4](#eq-d4) · [D5](#eq-d5) · [D6](#eq-d6) · [D7](#eq-d7) · [D8](#eq-d8) · [D9](#eq-d9) · [D10](#eq-d10) · [D11](#eq-d11) · [D12](#eq-d12) · [D13](#eq-d13) · [D14](#eq-d14) · [D15](#eq-d15) |
| [4. A two-end estimate for the hyperbolic chain](#sec-4) | [Y1](#eq-y1) · [Y2](#eq-y2) · [Y3](#eq-y3) · [Y4](#eq-y4) · [Y5](#eq-y5) · [Y6](#eq-y6) · [Y7](#eq-y7) · [Y8](#eq-y8) · [Y9](#eq-y9) · [Y10](#eq-y10) · [Y11](#eq-y11) · [Y12](#eq-y12) · [Y13](#eq-y13) · [Y14](#eq-y14) · [Y15](#eq-y15) |
| [5. A three-spin multiplier for the current](#sec-5) | [T1](#eq-t1) · [T2](#eq-t2) · [T3](#eq-t3) · [T4](#eq-t4) |
| [6. A quantitative upper bound from the cubic spin operator](#sec-6) | [U1](#eq-u1) · [U2](#eq-u2) · [U3](#eq-u3) · [U4](#eq-u4) · [U5](#eq-u5) · [U6](#eq-u6) · [U7](#eq-u7) · [U8](#eq-u8) · [U9](#eq-u9) |
| [7. A power saving by iterating the cubic identity](#sec-7) | [P1](#eq-p1) · [P2](#eq-p2) · [P3](#eq-p3) · [P4](#eq-p4) · [P5](#eq-p5) · [P6](#eq-p6) · [P7](#eq-p7) · [P8](#eq-p8) · [P9](#eq-p9) · [P10](#eq-p10) · [P11](#eq-p11) · [P12](#eq-p12) · [P13](#eq-p13) · [P14](#eq-p14) · [P15](#eq-p15) · [P16](#eq-p16) · [P17](#eq-p17) · [P18](#eq-p18) · [P19](#eq-p19) · [P20](#eq-p20) · [P21](#eq-p21) · [P22](#eq-p22) |
| [8. The inverse-square limit](#sec-8) | — |
| [9. A crossover scale uniform in the interaction range](#sec-9) | [R1](#eq-r1) · [R2](#eq-r2) · [R3](#eq-r3) · [R4](#eq-r4) · [R5](#eq-r5) · [R6](#eq-r6) · [R7](#eq-r7) · [R8](#eq-r8) · [R9](#eq-r9) · [R10](#eq-r10) |
| [10. Long-wavelength probes and uniform lower bounds](#sec-10) | [F1](#eq-f1) · [F2](#eq-f2) · [F3](#eq-f3) · [F4](#eq-f4) · [F5](#eq-f5) · [F6](#eq-f6) |
| [11. Fixed times and typical times](#sec-11) | [Q1](#eq-q1) · [Q2](#eq-q2) · [Q3](#eq-q3) · [Q4](#eq-q4) · [Q5](#eq-q5) |
| [12. From a thermal spectral gap to a two-spin-flip selection rule](#sec-12) | [G1](#eq-g1) · [G2](#eq-g2) · [G3](#eq-g3) · [G4](#eq-g4) · [G5](#eq-g5) · [G6](#eq-g6) |
| [13. Spectral support across the inverse-square transition](#sec-13) | [W1](#eq-w1) · [W2](#eq-w2) · [W3](#eq-w3) · [W4](#eq-w4) · [W5](#eq-w5) |
| [14. Propagation before the crossover](#sec-14) | [V1](#eq-v1) · [V2](#eq-v2) · [V3](#eq-v3) · [V4](#eq-v4) · [V5](#eq-v5) · [V6](#eq-v6) |
| [15. The velocity law from a finite-spin trace identity](#sec-15) | [L1](#eq-l1) · [L2](#eq-l2) · [L3](#eq-l3) · [L4](#eq-l4) · [L5](#eq-l5) · [L6](#eq-l6) |
| [16. Transport of ordered spin pairs near the inverse-square endpoint](#sec-16) | [A1](#eq-a1) · [A2](#eq-a2) · [A3](#eq-a3) · [A4](#eq-a4) · [A5](#eq-a5) · [A6](#eq-a6) · [A7](#eq-a7) · [A8](#eq-a8) · [A9](#eq-a9) · [A10](#eq-a10) · [A11](#eq-a11) |
| [17. Exact loss of current memory in the intermediate window](#sec-17) | [S1](#eq-s1) · [S2](#eq-s2) · [S3](#eq-s3) · [S4](#eq-s4) |
| [18. A microscopic scaling function for the onset of the loss](#sec-18) | [O1](#eq-o1) · [O2](#eq-o2) · [O3](#eq-o3) |
| [19. Closed onset formula and the spectrum of the current derivative](#sec-19) | [E1](#eq-e1) · [E2](#eq-e2) · [E3](#eq-e3) · [E4](#eq-e4) · [E5](#eq-e5) |
| [20. The first profile correction in the crossover regime](#sec-20) | [C1](#eq-c1) · [C2](#eq-c2) · [C3](#eq-c3) · [C4](#eq-c4) · [C5](#eq-c5) · [C6](#eq-c6) · [C7](#eq-c7) · [C8](#eq-c8) · [C9](#eq-c9) · [C10](#eq-c10) · [C11](#eq-c11) · [C12](#eq-c12) · [C13](#eq-c13) · [C14](#eq-c14) |
| [21. Exact longest-wavelength correlation on a finite ring](#sec-21) | [B1](#eq-b1) · [B2](#eq-b2) · [B3](#eq-b3) · [B4](#eq-b4) · [B4a](#eq-b4a) · [B5](#eq-b5) · [B6](#eq-b6) · [B7](#eq-b7) |
| [22. Polynomial dependence of every frequency moment on ring size](#sec-22) | [M1](#eq-m1) · [M2](#eq-m2) · [M3](#eq-m3) · [M4](#eq-m4) · [M5](#eq-m5) · [M6](#eq-m6) · [M7](#eq-m7) |
| [23. The inverse-square chain at all wave numbers](#sec-23) | [H1](#eq-h1) · [H2](#eq-h2) · [H3](#eq-h3) · [H4](#eq-h4) · [H5](#eq-h5) · [H6](#eq-h6) · [H7](#eq-h7) |
| [24. A residue proof of the box law](#sec-24) | [Dg1](#eq-dg1) · [Dg2](#eq-dg2) |
| [25. Every filling at infinite temperature](#sec-25) | [Z1](#eq-z1) · [Z2](#eq-z2) |
| [26. Transverse spin at arbitrary magnetic bias](#sec-26) | [X1](#eq-x1) · [X2](#eq-x2) · [X3](#eq-x3) |
| [27. Sources and scope](#sec-27) | — |
| [28. Research record for PC-2169](#sec-28) | — |

<a id="sec-1-1"></a>

### 1.1 How to review the proofs

Equation labels are unique throughout. The routes below share basic spin identities and the Pauli-word space in [the first section of the Drude proof](#sec-3). They can otherwise be read selectively.

| Question | Proof route |
| --- | --- |
| Why does the persistent current vanish? | [Ordered spin area and the velocity measure](#sec-3), including the infinite-volume convention. This proof alone settles the Drude question. |
| What forces superdiffusion of the averaged moment? | [Cutting off and time-averaging the Yangian](#sec-4), especially [(Y1)](#eq-y1), [(Y12)](#eq-y12) and [(Y14)](#eq-y14). [Sharp times, rare small values and frequency mass](#sec-11). |
| How is a strictly subballistic power proved? | [Local cubic primitive and contraction](#sec-7). See [(P9)](#eq-p9) for the current term, [(P13)](#eq-p13)–[(P16)](#eq-p16) for new products and [(P19)](#eq-p19)–[(P22)](#eq-p22) for the iteration. A shorter independent route via [the unweighted cubic identity](#sec-5) and [time averaging](#sec-6) gives a weaker subballistic estimate. |
| What is uniform near the endpoint? | [Instantaneous variance](#sec-8), [uniform iteration and thresholds](#sec-9), [momentum probes and one-cut variance](#sec-10). |
| Can tiny spectral tails survive outside the main peak? | [From a gap to a few-spin test](#sec-12) and [scattering waves and support](#sec-13). |
| What is the quantitative change of velocity law? | [The moving spin generator](#sec-14), [its exact uniform law](#sec-15), [two-spin propagation](#sec-16), [linear loss](#sec-17), [smooth onset](#sec-18) and [closed form and torque spectrum](#sec-19). The [first correction to the spin profile](#sec-20) uses a nested limit and is independent of the fixed-parameter power estimates. |
| What happens at all momenta in the inverse-square chain? | [Finite-ring longest wave](#sec-21), [moment reduction](#sec-22) and [polynomial degree and the full-momentum formula](#sec-23). For a short alternative to the degree count see [the residue proof](#sec-24). The [longitudinal tree calculation](#sec-25) and [transverse beta law](#sec-26) allow biased product states. |

Two independent conclusions at the endpoint are worth distinguishing. The finite-size identity at the longest wavelength proves the empirical Eq. (81) of [Bulchandani and Ha](https://arxiv.org/pdf/2407.08727#page=12). At every fixed wave number $0\le q\le2\pi$ the thermodynamic connected longitudinal correlation instead has the simple expression

```math
     C^{zz}(q,t)=p(1-p)\,\operatorname{sinc}\!\left(q(2\pi-q)t/4\right)
```

for up-spin probability $p$. The finite-size derivation and the infinite-volume limit specify the different conventions.

<a id="sec-1-2"></a>

### 1.2 Reproduction

The Commons problem uses expert review. The scripts test selected algebraic identities, finite-size spectra and constants. There is no numerical fit in the proofs. From the [archived source directory](https://github.com/fykuang02/PC-2169/tree/2fd8a0d13082ed88cfa7117af5aa066bc0d87902), with Python, NumPy, SciPy and SymPy available, run

```text
python algebra.py
python check_law.py
python check_longest.py
python check_moments.py --eighth
python check_transverse.py
python check_onset.py
python check_bands.py
```

Recorded environment was Python 3.14.0, NumPy 2.4.3, SciPy 1.17.1 and SymPy 1.14.0. No downloaded data, random seed, network access or GPU is needed. Floating-point roundoff can differ across libraries.

| Script | What is checked | Recorded output |
| --- | --- | --- |
| [algebra.py](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/algebra.py) | Nine exact rational comparisons against direct Pauli multiplication | [output](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/algebra_output.txt) |
| [check_law.py](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_law.py) | Rational deformation and numerical finite-ring velocity moments | [output](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_law_output.txt) |
| [check_longest.py](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_longest.py) | Direct diagonalization, twist and triangular formulas through eight sites | [output](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_longest_output.txt) |
| [check_moments.py](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_moments.py) | Longitudinal moments through order eight on rings of 2–19 sites with the flag above | [output](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_moments_output.txt) |
| [check_transverse.py](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_transverse.py) | Six transverse moments at three biases through 15 sites | [output](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_transverse_output.txt) |
| [check_onset.py](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_onset.py) | Independent ordered-pair and spectral quadratures, total torque mass and profile curvature | [output](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_onset_output.txt) |
| [check_bands.py](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_bands.py) | Residual in the two-flip equation at zero total momentum | [output](https://github.com/fykuang02/PC-2169/blob/2fd8a0d13082ed88cfa7117af5aa066bc0d87902/check_bands_output.txt) |

Both moment scripts work over a finite field and check consistency modulo one prime. Their finite tests do not establish the degree bounds, real-frequency positivity, infinite-volume limits or any long-time result.

<a id="sec-2"></a>

## 2. Infinite-temperature transport in the hyperbolic Inozemtsev chain

This is a partial result for [PC-2169](https://openrsi.foundation/openrsi-physics/commons/p/PC-002169/). The Drude question has a definite answer. There is also a quantitative separation from both ballistic and diffusive growth in the time-averaged signed second moment. The exact exponent remains open.

<a id="sec-2-1"></a>

### 2.1 Statements and limits

Use $S^a=\sigma^a/2$, the product normalized trace $\varpi$ and open-interval Hamiltonians

```math
 H_\Lambda=\sum_{i<j\in\Lambda}
      \frac{\sinh^2\kappa}{\sinh^2(\kappa(j-i))}
                          \mathbf S_i\cdot\mathbf S_j .
```

We take the thermodynamic limit first at each fixed time. We measure time in units of the inverse nearest-neighbor exchange, so a physical time $t_{\rm phys}$ means $t=Jt_{\rm phys}$. This is the grand-canonical ensemble at zero mean magnetization and infinite temperature. Define

```math
 \begin{aligned}
 M_2(t)&=\sum_{x\in\mathbb Z}x^2\varpi(S_x^3(t)S_0^3),&
 w(t)&=\sqrt{M_2(t)},\\
 W(T)&=\sup_{0\le t\le T}w(t),&
 R(T)&=\left(\frac1T\int_0^T M_2(t)\,dt\right)^{1/2}.
 \end{aligned}
```

The normalized width with the susceptibility divided out is $2w(t)$. No sign assumption is imposed on the spatial correlation. Its second moment is nonnegative by the exact integrated-current identity in [Section 4.5 of the lower bound](#sec-4-5). Write $C_\kappa(t)$ for the spin-current autocorrelation per site in exchange-one units. This is a spatial sum, and $`M_2(t)=2\int_0^t(t-s)C_\kappa(s)\,ds`$.

For every fixed $0<\kappa<\infty$ we obtain the following results, with positive constants allowed to depend on $\kappa$.

**1. The spin Drude weight is zero.** The current spectral measure in the infinite-volume translation-sum space has no atom at zero. The Cesàro and normalized Abel limits of the current correlation vanish. Even on the Euler scale the spin velocity measure is a point mass at zero. See [the ordered-area argument](#sec-3).

**2. There is a strict power upper bound.** Put $\Theta_\kappa=\max(1,\kappa^{-2})$. For some absolute $0<\gamma<1/2$ and all $T>0$,

```math
  c (1+T/\Theta_\kappa)^{-(1-\gamma)/2}\ \le\ \frac{W(T)}{T}
             \le\ C(1+T/\Theta_\kappa)^{-\gamma} .
```

The [cubic primitive](#sec-7) progressively cancels products of a current with spin spectators. The [uniform estimates](#sec-9) track the range dependence, and the [extension to spin profiles](#sec-10) proves the lower inequality and controls all momenta. The upper estimate for the integrated current itself holds at every sharp time. The lower inequality concerns the running maximum.

**3. A superdiffusive lower bound holds for the signed moment.** In terms of $R(T)$,

```math
 R(T)\asymp W(T),\qquad R(T)\ge cT^{3/5},\qquad
 \limsup_{T\to\infty}\frac{\log R(T)}{\log T}\ge\frac{3-\sqrt3}{2}.
```

In particular the time-averaged signed moment grows at least as $T^{6/5}$. The Abel current integral $`\int_0^\infty e^{-t/T} C_\kappa(t)\,dt`$ is at least $c T^{1/5}$, entirely from nonzero frequencies. See [the two-end estimate](#sec-4). No convergence of the ordinary infinite-time Green–Kubo integral is assumed.

**4. A statement at sharp times.** For all sufficiently large $t$, $w(t)\ge c\sqrt t$. Outside a set of asymptotic density zero, $w(t)\ge t^{3/5}/\log t$ for large $t$. There is a [uniform small-value estimate on arbitrary time intervals](#sec-11).

**5. The time scale of the loss of ballistic memory is $\Theta_\kappa$.** For every fixed $0<\theta<1$ the first time that $C_\kappa(t)$ falls to $\theta C_\kappa(0)$ is bounded above and below by positive constants times $\Theta_\kappa$, uniformly in $\kappa$. The same holds for the first and last crossings by $M_2(t)/t^2$. Every fixed interior quantile of absolute current frequency is of order $1/\Theta_\kappa$. This permits late revivals of the instantaneous correlation. See [the threshold and spectral bounds](#sec-9).

**6. The initial loss has an explicit asymptotic.** For $\kappa\downarrow0$, $t>0$ and $\kappa^2t\to0$ we obtain $C_\kappa(0)-C_\kappa(t)\sim\kappa H(\kappa t)$ with [an explicit function](#sec-18). We give its [closed form and a limiting spectrum for the current derivative](#sec-19). In particular,

```math
     C_\kappa(0)-C_\kappa(t)\sim\frac{\pi}{24}\kappa^2t
          \quad\text{when}\quad\kappa^{-1}\ll t\ll\kappa^{-2}.
```

Here and in [the spectral asymptotic](#sec-17) the scale inequalities denote strict separation in ratio. The calculation uses [the microscopic velocity operator](#sec-14), [its exact law](#sec-15) and [the propagation of two spin factors](#sec-16). At $t\to\infty$ and $\kappa^2t\to0$, including the inverse-square chain itself, the normalized spin structure factor at momentum $p/t$ tends to $\operatorname{sinc}(\pi p/2)$ for each fixed $p$. The velocities are uniformly distributed between $-\pi/2$ and $\pi/2$. We also prove the [finite-ring longest-wavelength formula](#sec-21), Eq. (81) of Bulchandani and Ha, and give [the first correction to the small-parameter spin profile](#sec-20) in a nested limit. The latter does not assume existence of a full crossover profile.

**7. Low spectral weight can coexist with broad support.** At positive $\kappa$, writing $\varepsilon(q)=\sum_{r\ge1}h_r(1-\cos rq)$ with $h_r$ the exchange coefficient, the uniform current spectrum contains the interval $[-2\varepsilon(\pi),2\varepsilon(\pi)]$ in its support. Every fixed open subinterval separated from zero carries spin spectral mass of order $q^2$ as $q\to0$. We derive [a selection rule for a spectral gap](#sec-12) from operator-norm locality and [test it against two-magnon scattering waves](#sec-13). The proofs concern support, without a conclusion about absolute continuity.

<a id="sec-2-2"></a>

### 2.2 An endpoint result at arbitrary momentum

The auxiliary calculation gives a separate prediction for the periodic inverse-square chain in the thermodynamic limit. Take an infinite-temperature product state with up-spin probability $p$ and measure connected longitudinal correlations. At fixed $q\in[0,2\pi]$ and time $t$ in unit exchange,

```math
     C^{zz}(q,t)=p(1-p)\operatorname{sinc}\!\left(q(2\pi-q)t/4\right).
```

This is a spin-density correlation, distinct from the current correlation $C_\kappa$. We use a rational deformation to show that every finite-ring frequency moment is polynomial in ring size and mode number with two degree bounds. Reflection determines the highest-degree term up to its coefficient. Only tree graphs contribute to that coefficient at fixed mode number. See [the moment reduction](#sec-22), [the joint degree bounds](#sec-23) and [the tree calculation at every filling](#sec-25). An [independent proof](#sec-24) uses residues at the roots of unity. For the [transverse correlation](#sec-26) at $0<p<1$, evolving the raising spin and pairing against the lowering spin gives a spectral measure of mass $1-p$. With $U\sim\mathrm{Beta}(2p,2-2p)$ the normalized law is that of $q(2\pi-q)(2U-1)/4$. The bias affects the state only.

<a id="sec-2-3"></a>

### 2.3 What changes in the symmetry

At the inverse-square endpoint the level-one kernel in nearest-pair normalization is $1/r$. Its per-site norm is finite and the corresponding vector is the current. At every fixed positive $\kappa$ the kernel $\tanh\kappa\coth(\kappa r)$ retains a constant tail. The variance of its finite-interval sum is then of order the square of the length. The proof goes beyond this norm observation. It shows that conservation of its macroscopic ordered spin area forces two independent draws from the spin velocity distribution to coincide. The mean velocity is zero. Keeping the same charge on a shorter range supplies a current overlap and a small derivative, which force low-frequency spectral weight even though the atom has disappeared.

These statements explain a change through the spatial realization of the Yangian. The proofs do not calculate the dressed thermal scattering phase. A normalized packet governed by a single scale with a controlled spatial second moment and exponent $1/z$ must have $1/z\ge(3-\sqrt3)/2$. The estimates are consistent with $1/z=2/3$ and do not establish that value. They leave open possible differences between the core and tails of the spin correlation.

<a id="sec-2-4"></a>

### 2.4 Nearest-neighbor specialization

The fixed-parameter operator arguments also apply to isotropic spin-half nearest-neighbor exchange by putting $h_1=1$, $h_r=0$ for $r>1$, and replacing $\coth(\kappa r)$ by one for $r>0$. In the three-site cancellation [(D11)](#eq-d11) all three coefficients are then zero. The two-site identity in the cubic calculation follows either directly with the sign kernel or by taking the limit in that algebraic identity for fixed integer arguments. Exponential localization is immediate for the interaction. This gives the same fixed-parameter moment inequalities in that special case. See [the prior work comparison](#sec-27) for results on the nearest-neighbor model.

<a id="sec-3"></a>

## 3. The vanishing spin Drude weight at every fixed positive range parameter

We take the thermodynamic limit first throughout. The state is the product of normalized one-site traces $\varpi$, the exchange is

```math
 H_\Lambda=\sum_{i<j\in\Lambda} h_{j-i}\, S_i\cdot S_j,
 \qquad h_r=J\frac{\sinh^2\kappa}{\sinh^2(\kappa r)},\qquad
 J>0,\quad 0<\kappa<\infty,
```

on intervals with open ends. We can set $J=1$ by measuring time in units of $J^{-1}$. Write $S^a=\sigma^a/2$ for Pauli matrices divided by two, $\chi=\varpi((S^a)^2)=1/4$, and
$C_{ij}=S_i\times S_j$. The spin current in direction $a$ in a translation sum has representative

```math
               j^a=\sum_{r\ge1} r h_r C_{0,r}^a .
```

Indeed $i[H,S_i^a]=\sum_{r\ge1}h_r(C_{i-r,i}^a-C_{i,i+r}^a)$. A cut current includes each bond crossing the cut once, so its translation sum has the same representative.

**Theorem.** The zero-frequency atom of the infinite-temperature spin-current spectral measure per site is zero. Equivalently, for each $a$,

<a id="eq-d1"></a>

```math
 \lim_{T\to\infty}\frac1T\int_0^T
        \sum_{x\in\mathbb Z}\varpi\!\left(j^a\,\alpha_t(\mathsf T_x j^a)\right) dt=0 ,
 \tag{D1}
```

where $\alpha_t$ is Heisenberg time evolution and $\mathsf T_x$ denotes spatial translation by $x$. This also forces a persistent part defined via Abel averaging, or via a pointwise limit if it exists, to vanish.

The proof has two ingredients. A bounded change of the Liouvillian with momentum gives an exact ballistic-scale limit of spin fluctuations on the entire conserved subspace. A finite-interval Yangian identity preserves their ordered antisymmetric area in correlations with bulk probes. The resulting identity for two independent draws from a single velocity distribution forces that distribution to be a point mass. Its mean is zero. We make no completeness assumption on conserved charges.

<a id="sec-3-1"></a>

### 3.1 Moving the left endpoint of a Pauli word

In the trace Hilbert space with $\langle A,B\rangle=\varpi(A^\dagger B)$ let $\mathcal H$ be the orthogonal complement of the identity. It has an orthonormal basis of finite nonempty Pauli words, including arbitrary gaps. Let $\mathcal K$ have the basis of these words with leftmost occupied site zero. Identifying each word by its shape and leftmost site gives

```math
 \mathcal H=\ell^2(\mathbb Z,\mathcal K),\qquad
       \widehat A(k)=\sum_x e^{-ikx} A_x,\qquad -\pi\le k<\pi .
```

Here $A_x\in\mathcal K$ are coefficient vectors and the inverse Fourier measure is $dk/(2\pi)$. For centered finite observables $A,B$ the inner product per site of translation sums is

```math
 \sum_x \varpi(A^\dagger\mathsf T_x B)=\langle\widehat A(0),\widehat B(0)\rangle .
```

The same identity holds when both sequences of shape vectors are absolutely summable.

On finite words define $\mathcal L=[H,\cdot]$, with only the bonds meeting the support acting, and use the same symbol for its self-adjoint closure. Here and below the commutator series on any finite word is absolutely convergent. We record the domain details. The operator is symmetric by traciality. A commutator with a two-site interaction maps the sector of exactly $b$ occupied sites into sectors of sizes $b-1,b,b+1$. Indeed the partial trace over the pair of a pair commutator vanishes. The norm on the entire $b$-site sector is at most $C(b+1)$, by the row and column sum bound in the Pauli basis. For a word the sum of absolute outgoing entries is bounded by a fixed constant times the sum of $|h_r|$ over bonds meeting its support. Symmetry gives the incoming bound for every possible target. This also holds for finite interval truncations. By closure, each fixed finite collection of size sectors lies in the domain, using approximation by finite linear combinations of words. On the first $b$ sectors the same norm bound holds with an enlarged constant, by the three-block bandwidth. Thus a vector $A$ supported in sizes $\le b$ has

```math
                   \|\mathcal L^n A\|_2\le
         C^n\frac{(b+n)!}{b!}\|A\|_2 .
```

The closure is self-adjoint by the analytic vector theorem applied to this dense set of analytic vectors. Finite-volume commutator operators on the full trace space converge on the finite-word core, hence their unitaries converge strongly at each fixed time. One can also see the last claim by the uniform power-series bound for small times, inductive strong convergence of powers between bounded size sectors and composition. On local observables $e^{it\mathcal L}$ is therefore the trace-space Heisenberg dynamics, denoted by $\alpha_t$. We extend it by the identity on constants. In particular it preserves products of bounded local observables and their tracial norms. These properties follow by passing to the trace-normed limits of the finite-volume evolutions, whose operator norms stay fixed.

Let $B_u$ be the off-diagonal block from leftmost site $0$ to $u$, with both shapes referred to zero. For $u<0$ a shift to $u$ requires a bond from $u$ to a site $\ge0$. Each bond commutator has norm $`\le 2\|S_i\cdot S_j\|_\infty |h_{j-i}|`$. Positive shifts obey the same estimate by adjoints and translation. Hence

<a id="eq-d2"></a>

```math
                  \|B_u\|\le C\sum_{r\ge |u|}|h_r|,
             \qquad u\ne0.                                      \tag{D2}
```

This estimate also holds for individual off-diagonal blocks on any open finite interval, uniformly in the initial leftmost site. Reflection gives the rightmost-site version.

The sum of the off-diagonal blocks, acting on all translates, is bounded self-adjoint. Subtracting it preserves self-adjointness and the finite-word core. The remaining diagonal operator is the direct sum of copies of a self-adjoint operator $L_{\mathrm{diag}}$ on $\mathcal K$. Indeed projection onto each leftmost-site summand commutes on the core and hence reduces the closure. The Fourier fibers of $\mathcal L$ are consequently

<a id="eq-d3"></a>

```math
 L(k)=L_{\mathrm{diag}}+\sum_{u\ne0} e^{-iku}B_u,\quad
 \operatorname{Dom} L(k)=\operatorname{Dom}L_{\mathrm{diag}},\qquad
 \|L(k)-L(0)-kL'(0)\|\le C k^2.                               \tag{D3}
```

In particular $L'(0)$ is bounded self-adjoint. These are statements about bounded differences on a common domain.

For use with moving boundaries we give a propagation estimate. Write $X$ for the leftmost or rightmost site of a nonempty word and take $0<\eta<2\kappa$. In an open finite interval conjugating $\mathcal L_\Lambda$ by $e^{\pm\eta X}$ changes it by a bounded operator of norm at most

```math
       b_\eta=C\sum_{u\ne0}(e^{\eta |u|}-1)\sum_{r\ge |u|}|h_r|<\infty
```

by [(D2)](#eq-d2) and the block row and column sum bound. The conjugated unitary thus has norm at most $e^{b_\eta|t|}$ by Duhamel's formula. If $A$ is centered and supported in an interval $I$, then

<a id="eq-d4"></a>

```math
 \left\|\big(1-\mathbb E_{I^{+l}}\big)\alpha_t^\Lambda A\right\|_2
          \le 2e^{b_\eta|t|-\eta l}\|A\|_2.                    \tag{D4}
```

Here $I^{+l}$ enlarges by $l$ sites at each end, $\mathbb E$ is partial normalized trace over its complement, and $\alpha^\Lambda$ is the open evolution. Indeed a word outside the enlarged interval must violate a left or right endpoint bound. This passes to infinite volume for each fixed $I,t,l$. It implies absolute summability of the leftmost-site coefficients at fixed time for local observables and for $j^a$ by exponential decay of its terms. For example, for a bond of length $r$ one can sum [(D4)](#eq-d4) beyond the original support and bound the $r+1$ remaining positions individually. Thus at fixed time the per-site correlation in [(D1)](#eq-d1) is
$\langle j^a,e^{itL(0)}j^a\rangle_{\mathcal K}$, since both sides of the Fourier evolution are continuous at zero by [(D3)](#eq-d3) and absolute summability. Here and henceforth a vector already anchored at zero also denotes its element of $\mathcal K$.

A second consequence will be used at growing times. Fix $A_0>0$ and let $I_N=[-A_0 N,A_0N]\cap\mathbb Z$, $\Lambda_N=[-RN,RN]\cap\mathbb Z$. For $R$ sufficiently large depending on $A_0,\eta,b_\eta$ and $|t|\le N$, a centered $A$ supported in $I_N$ satisfies

<a id="eq-d5"></a>

```math
        \|\alpha_t A-\alpha_t^{\Lambda_N}A\|_2
                     \le C e^{-\epsilon N}\|A\|_2 .              \tag{D5}
```

Indeed in the Duhamel comparison only bonds crossing the boundary of $\Lambda_N$ act on $\alpha_s^{\Lambda_N}A$. Their summed commutator norm is bounded by $C\sum_r r|h_r|$. Use [(D4)](#eq-d4) with $l=\lfloor (R-A_0)N/2\rfloor$ to discard the tail. The remaining word supports have distance at least $l-O(1)$ from the exterior, and the sum of crossing norms with such lengths is exponentially small. This proves [(D5)](#eq-d5) after time integration, absorbing a polynomial in $N$. The comparison may first be done in any larger interval. Passing that interval to infinity at fixed $N$ gives the displayed bound.

<a id="sec-3-2"></a>

### 3.2 Exact linear propagation on the ballistic scale

Let $P$ be the orthogonal projection onto $\mathcal C=\ker L(0)$ and let

```math
                   V=P L'(0) P\big|_{\mathcal C}.
```

This is a bounded self-adjoint operator. For $s^a=S_0^a\in\mathcal K$ the microscopic continuity equation reads

```math
          iL(k)s^a=\sum_{r\ge1} h_r(e^{ikr}-1) C_{0,r}^a .
```

Hence

<a id="eq-d6"></a>

```math
   s^a\in\mathcal C,\qquad L'(0)s^a=j^a,\qquad
            Vs^a=Pj^a,\qquad \langle s^a,Vs^a\rangle=0 .           \tag{D6}
```

The last equality uses orthogonality of one-site and two-site words.

For each $p\in\mathbb R$ and $w\in\mathcal C$ we have the strong limit

<a id="eq-d7"></a>

```math
              e^{-iN L(p/N)}w\ \longrightarrow\ e^{-ipV}w .
 \tag{D7}
```

No isolation of zero in the spectrum is needed. By [(D3)](#eq-d3) it suffices to replace $N L(p/N)$ by $G_N=N L(0)+p L'(0)$. Write $u(t)=e^{-itpV}w$ and $g(t)=p(1-P)L'(0)u(t)$. These paths are continuously differentiable. Also $u(t)\in\mathcal C\subset\operatorname{Dom} L(0)$. By Duhamel it suffices to show

```math
                    \int_0^1 e^{-i(1-t)G_N}g(t)\,dt\to0 .
```

For $\rho>0$ put $z(t)=(L(0)+i\rho)^{-1}g(t)$. Replacing $g(t)$ by $L(0)z(t)$ in the integral makes an error tending to zero uniformly in $N$ as $\rho\downarrow0$, by the spectral theorem on $\mathcal C^\perp$ and dominated convergence in $t$. At fixed $\rho$, write $L(0)z=N^{-1}(G_N-pL'(0))z$ and integrate the $G_N$ term by parts. The resulting norm is bounded by

```math
 N^{-1}\left(2\sup_t\|z(t)\|+\sup_t\|z'(t)\|
                  +|p|\,\|L'(0)\|\sup_t\|z(t)\|\right).
```

Here $z(t)$ is continuously differentiable in the graph norm. This proves [(D7)](#eq-d7), taking $N\to\infty$ first.

For a smooth compactly supported scalar $f$ put

```math
              F_N^a(f)=N^{-1/2}\sum_x f(x/N) S_x^a.
```

We need a precise version of [(D7)](#eq-d7) allowing products even though vectors in $\mathcal C$ may be very nonlocal. For a test profile $b\in C_c^\infty(\mathbb R,\mathcal K)$ taking values in the span of finitely many finite words define

```math
             [b]_N=N^{-1/2}\sum_x \mathsf T_x b(x/N).
```

The bracket uses the actual anchored words as local observables. For the continuum profile

<a id="eq-d8"></a>

```math
   B_f^a(x)=\int f(x-v)\,dE_V(v)s^a,\qquad
   \widehat B_f^a(p)=\widehat f(p)e^{-ipV}s^a,                   \tag{D8}
```

where $E_V$ is the spectral resolution and $`\widehat f(p)=\int e^{-ipx}f(x)\,dx`$, one has

<a id="eq-d9"></a>

```math
       \lim_{N\to\infty}
       \|\alpha_{-N}F_N^a(f)-[b]_N\|_2
                   =\|B_f^a-b\|_{L^2(\mathbb R,\mathcal K)} .     \tag{D9}
```

Indeed for a lattice vector $A$ embed it isometrically in momentum space with measure $dp/(2\pi)$ by

```math
           {\bf1}_{[-\pi N,\pi N)}(p) N^{-1/2}\widehat A(p/N).
```

For $[b]_N$ these are Riemann sums tending to $\widehat b$ in $L^2$. They converge locally uniformly, and their norms converge to the norm of $\widehat b$ by real-space Riemann sums and Plancherel, which gives strong convergence. The same holds initially for $F_N^a(f)$. Applying the unitary multiplier in [(D7)](#eq-d7) to the latter profiles gives strong convergence to $\widehat B_f^a$ by dominated convergence on the limiting profile. This proves [(D9)](#eq-d9). In particular the evolved fields admit arbitrarily close asymptotic trace $L^2$ approximations by these finite-word profiles, by density. We do not require any higher norm of the projection $P$.

Spin rotations act on each site by conjugation, preserve the anchored spaces and commute with all $L(k)$, hence with $P,V$ and its spectral projections on $\mathcal C$. Consequently

<a id="eq-d10"></a>

```math
      \langle s^a,dE_V(v)s^b\rangle=\chi\,\delta_{ab}\,d\nu_\kappa(v) ,
 \tag{D10}
```

for a single probability measure $\nu_\kappa$ supported in $`[-\|V\|,\|V\|]`$. Rotations by $\pi$ about coordinate axes kill the off-diagonal entries and rotations exchanging axes identify the diagonal ones.

<a id="sec-3-3"></a>

### 3.3 The ordered area of the spins

Define for any interval $\Lambda$

```math
 Y_\Lambda=\sum_{i<j\in\Lambda} w_{j-i} C_{ij}^3,\qquad
 w_r=\coth(\kappa r),\qquad
 Z_\Lambda=\sum_{i<j\in\Lambda} C_{ij}^3 .
```

This is the bilocal symmetry of the hyperbolic chain, see [the source notes](#sec-27). The positive constant limit of $w_r$ at large distance has been normalized to one. The finite-interval identity is

<a id="eq-d11"></a>

```math
     i[H_\Lambda,Y_\Lambda]
       =\frac12\sum_{i<j\in\Lambda}
                 h_{j-i}w_{j-i}(S_i^3-S_j^3).                   \tag{D11}
```

To check the same-bond term, let $P_{ij}$ swap the two sites. Then $S_i\cdot S_j=P_{ij}/2-1/4$ and $i[S_i\cdot S_j,S_i]=-C_{ij}$. A second commutator gives $i[S_i\cdot S_j,C_{ij}]=(S_i-S_j)/2$. For $i<j<k$ write $a=j-i$, $b=k-j$. The three triple products

```math
           C_{ij}\times S_k,\quad C_{jk}\times S_i,\quad
           C_{ki}\times S_j
```

in the commutator have respective coefficients

```math
          h_a(w_b-w_{a+b}),\quad
          h_b(w_a-w_{a+b}),\quad
          h_{a+b}(w_a+w_b).
```

All equal $J\sinh^2\kappa/(\sinh(\kappa a)\sinh(\kappa b)\sinh(\kappa(a+b)))$ by addition formulas, and the triple products sum to zero. Operators at the three distinct sites commute with each other. This proves [(D11)](#eq-d11).

The coefficient of $S_i^3$ in [(D11)](#eq-d11) is exponentially small in the distance from $i$ to the nearer end. Indeed the sums over the two sides cancel up to that distance. Thus [(D11)](#eq-d11) has bounded norm and can be approximated by terms within $l$ sites of the ends with operator norm error $O(e^{-\epsilon l})$. Also

<a id="eq-d12"></a>

```math
             \|Y_\Lambda-Z_\Lambda\|_2^2
             =2\chi^2\sum_{i<j\in\Lambda}(w_{j-i}-1)^2
                        =O(|\Lambda|) .                           \tag{D12}
```

Here and in propagation estimates constants can depend on the fixed $\kappa$. The nonzero long-distance limit of the kernel in [(D11)](#eq-d11) is crucial.

Let $f,g$ be real smooth scalar functions supported in $[-A_0,A_0]$ and put $B_N=F_N^1(f)F_N^2(g)$. This observable is centered by orthogonality, supported in $I_N$ of [Section 3.1](#sec-3-1) and has bounded trace $L^2$ norm independently of $N$. Indeed each $F_N^a$ has bounded trace $L^4$ norm by expansion over site indices, where no index may occur just once. Choose $R$ large enough for [(D5)](#eq-d5), with $`R>A_0+\|V\|+1`$. We obtain

<a id="eq-d13"></a>

```math
 \lim_{N\to\infty}
  \varpi\left(\frac{Z_{\Lambda_N}}N
                \big(\alpha_{-N}B_N-B_N\big)\right)=0.            \tag{D13}
```

First take $Y_{\Lambda_N}$ and finite-interval time evolution. Move the evolution to the Yangian operator using the trace, differentiate and move it back in the resulting integral. At times $0\le t\le N$ the integrand before division by $N$ is

```math
       \varpi\!\left(i[H_{\Lambda_N},Y_{\Lambda_N}]
                             \alpha^{\Lambda_N}_{-t} B_N\right).
```

By [(D4)](#eq-d4) the second factor can be restricted to $I_N^{+l}$ at exponentially small trace $L^2$ cost, with $l=\lfloor (R-A_0)N/2\rfloor$. By [(D11)](#eq-d11) the first can be restricted to within $\lfloor l/2\rfloor$ sites of the ends at exponentially small cost, remaining traceless. The resulting disjoint supports give zero. This proves [(D13)](#eq-d13) with finite evolution and $Y$. Equation [(D12)](#eq-d12) permits the replacement by $Z$ since $R$ is fixed. Finally [(D5)](#eq-d5) gives infinite evolution since $`\|Z_{\Lambda_N}/N\|_2=O_R(1)`$. This argument never evolves a boundary term for times long enough to reach the bulk probes.

<a id="sec-3-4"></a>

### 3.4 Taking products and identifying the velocity measure

For two test profiles $b,c$ as in [(D9)](#eq-d9), set $b_a(x)=\langle s^a,b(x)\rangle$, $c_a(y)=\langle s^a,c(y)\rangle$. The relevant bilinear form is

```math
 \mathfrak A_R(b,c)=
 \int_{[-R,R]^2}\operatorname{sgn}(y-x)
     \big(b_1(x)c_2(y)-b_2(x)c_1(y)\big)\,dx\,dy .
```

It is continuous for the two profile $L^2$ norms by Cauchy-Schwarz on this bounded interval. The exact product trace gives

<a id="eq-d14"></a>

```math
           \lim_{N\to\infty}\varpi\left(
                 \frac{Z_{\Lambda_N}}N [b]_N[c]_N\right)
                         =\mathfrak A_R(b,c).                    \tag{D14}
```

Here are details of the counting, to control possible noncommuting terms. For each pair of profiles use a fixed common upper bound on word diameters. Expand in the four factors consisting of single spins at $i<j$ and two translated centered words, with prefactor $N^{-2}$. Connect factors whose supporting intervals intersect. A singleton component gives zero by the product trace. Connected quadruples give $O(N)$ terms for each choice of word shapes, since all locations are within a fixed distance of one another, so their total tends to zero. In the remaining two-pair case the two spins cannot pair with each other. A spin at $i$ can pair with a translated word only for a one-site word anchored at $i$, by orthogonality. The two possible pairings give

```math
 \int_{-R\le x<y\le R}
  \left(b_1(x)c_2(y)-b_2(x)c_1(y)+
        b_2(y)c_1(x)-b_1(y)c_2(x)\right)dx\,dy ,
```

which equals the displayed form. The exchange of factors from different components is legitimate because they have disjoint support.

For passage to the evolved fields, the fourth norms needed are

```math
 \sup_N\|Z_{\Lambda_N}/N\|_4<\infty,\qquad
 \sup_N\|[b]_N\|_4<\infty\quad\text{for each fixed test profile }b .
```

Here $`\|X\|_p=\varpi(|X|^p)^{1/p}`$. In the first fourth power every contributing assignment of the eight spin indices uses at most four distinct sites, giving $O_R(N^4)$ terms before normalization. The second follows by the same component counting as above for four translated centered words with possibly different shapes and adjoints. At most two components contribute and hence at most $O_b(N^2)$ choices before normalization.

Write $X_N=\alpha_{-N}F_N^1(f)$, $Y_N'=\alpha_{-N}F_N^2(g)$, $B=B_f^1$, $C=B_g^2$ and $Z_N'=Z_{\Lambda_N}/N$. By tracial Hölder,

```math
\begin{aligned}
 &\left|\varpi(Z_N' X_N Y_N')-\varpi(Z_N'[b]_N[c]_N)\right|\\
 &\ \le \|Z_N'\|_4\left(
      \|X_N-[b]_N\|_2\,\|Y_N'\|_4+
      \|[b]_N\|_4\,\|Y_N'-[c]_N\|_2\right).
\end{aligned}
```

The fourth norm of $Y_N'$ is uniformly bounded by trace preservation. In the limit superior the first error is bounded by a fixed constant times $`\|B-b\|_{L^2}`$. For each fixed $b$ the second is bounded by a finite constant depending on $b$ times $`\|C-c\|_{L^2}`$, by [(D9)](#eq-d9). First choose $b$ close to $B$, then $c$ close enough to $C$ for this $b$. By [(D14)](#eq-d14) and continuity of the form this gives

```math
              \lim_N \varpi(Z_N'\alpha_{-N}B_N)
                      =\mathfrak A_R(B_f^1,B_g^2).
```

This sequential approximation needs no uniform fourth-norm bound for the finite-word approximants to conserved vectors.

By [(D8)](#eq-d8) and [(D10)](#eq-d10), the spin components of the two profiles are

```math
 \langle s^a,B_f^1(x)\rangle
    =\chi\,\delta_{a1}\int f(x-v)\,d\nu_\kappa(v),\qquad
 \langle s^a,B_g^2(y)\rangle
    =\chi\,\delta_{a2}\int g(y-w)\,d\nu_\kappa(w).
```

They vanish outside $[-R,R]$ by the choice of $R$. Applying [(D13)](#eq-d13) and [(D14)](#eq-d14) also to the initial fields, dividing by $\chi^2$ and changing variables gives the identity

<a id="eq-d15"></a>

```math
 \int_{\mathbb R^2} f(x)g(y)\operatorname{sgn}(y-x)\,dx\,dy
   =
 \int_{\mathbb R^2} f(x)g(y)
       \iint\operatorname{sgn}(y+w-x-v)\,d\nu_\kappa(v)d\nu_\kappa(w)\,dx\,dy .
 \tag{D15}
```

In particular choose nonnegative smooth $f,g$, each of integral one, with supports in $(-\delta,0)$ and $(0,\delta)$ respectively. The left side is one. The right side is at most $`1-2(\nu_\kappa\otimes\nu_\kappa)\{v-w>2\delta\}`$. Since $\delta>0$ is arbitrary, independent draws from $\nu_\kappa$ agree almost surely by symmetry. Thus $\nu_\kappa$ is a point mass, necessarily at zero by [(D6)](#eq-d6).

Finally the atom in [(D1)](#eq-d1) is exactly

```math
            \|Pj^a\|^2=\|Vs^a\|^2=\chi\int v^2\,d\nu_\kappa(v)=0
```

by [(D6)](#eq-d6), [(D10)](#eq-d10) and the spectral theorem for $L(0)$. This proves the theorem. It also gives $`\|\int_0^T e^{itL(0)}j^a\,dt\|=o(T)`$, without fixing a subballistic exponent.

<a id="sec-3-5"></a>

### 3.5 Role of the range parameter

The proof uses exponential decay for bounded endpoint motion and an almost conserved operator with a nonzero constant tail on ordered spin pairs. The factor $w_r=\coth(\kappa r)$ supplies precisely this tail. Its size relative to the nearest-pair coefficient is $\tanh\kappa$. At the inverse-square endpoint the corresponding normalization $w_1=1$ gives the kernel $1/r$, which is square summable and has zero tail limit. The ordered-area identity above then has no nonzero macroscopic coefficient. The endpoint bounds [(D2)](#eq-d2) also cease to be summable by this estimate. Thus no interchange of the large-time and small-$\kappa$ limits is used.

<a id="sec-4"></a>

## 4. A two-end estimate for the hyperbolic chain

Units are $J=1$, lattice spacing one. Fix
$0<\kappa<\infty$ and write

```math
 h_a=\sinh^2\kappa/\sinh^2(\kappa a),\quad
 \tau=\tanh\kappa,\quad S^u=\sigma^u/2,\quad
 C_{ij}=\mathbf S_i\times\mathbf S_j,\quad
 H=\sum_{i<j}h_{j-i}\mathbf S_i\cdot\mathbf S_j .
```

Use $L=[H,\cdot]$, $\alpha_t=e^{itL}$, the product tracial state $\varpi$,
and the current across the cut just to the right of $x$,

```math
 \mathbf j_x=\sum_{i\le x<j}h_{j-i}C_{ij},\qquad
 \partial_t\mathbf S_x(t)=\mathbf j_{x-1}(t)-\mathbf j_x(t).
```

The zero-momentum vector of $j_0^3$ is denoted by $\mathcal J$.
For a centered density $X$ let $X(k)$ be its vector in the anchored Pauli
string fiber with Fourier factor $e^{-ikx}$ for anchor $x$. In particular

```math
 \|X(k)\|^2=\sum_{u\in\mathbb Z} e^{iku}\varpi(X^*\,\theta_u X),
```

where $\theta_u$ translates to the right. With the above Fourier convention,
expand the right side by matching an anchor of $X$ at $y+u$ against one at
$y$ to verify the sign. All estimates below also work with reversed momentum.
For products use centering before taking the norm. A formal sum over translates
in a zero-momentum formula means its per-site Hilbert vector. In particular

```math
 \mathcal J=\sum_{i\in\mathbb Z,\ a\ge1} a h_a C_{i,i+a}^3 ,
 \quad
 \mathbf I_x(t)=\int_0^t\mathbf j_x(s)\,ds,\quad
 w(t)=\|I_0^3(t)(0)\|,\quad W(t)=\sup_{0\le s\le t} w(s).
```

In every such pair sum $i$ runs over the entire line and only the distance
$a$ is restricted to be positive. Bounds for one component apply to each by
rotation invariance. Constants can depend on $\kappa$ except where expressly
stated.

The estimate proved below is

<a id="eq-y1"></a>

```math
 t\le C W(t)\left(\sqrt R+\frac{tW(R)}{R^{3/2}}\right)
 \qquad(t\ge1,\ R\ge R_0).                                      \tag{Y1}
```

It gives **unconditionally**

```math
 W(t)\ \gtrsim\ t^{3/5},\qquad
 \limsup_{t\to\infty}\frac{\log W(t)}{\log t}
 \ \ge\ \frac{3-\sqrt3}{2}.
```

The same bounds hold for the root mean square of $w$ up to $t$, as well
as for its Abel analogue. [The Drude argument](#sec-3) separately rules out a ballistic part. The powers here concern a running maximum and two mean squares. They do not fix the exact exponent or give the same polynomial lower bound at each sharp time.

<a id="sec-4-1"></a>

### 4.1 Frequency and locality conventions

Use [Section 3.1 of the Drude argument](#sec-3-1) for the trace-space dynamics, its Fourier fibers, the common operator domain and the bounded estimate $`\|L(k)-L(0)\|\le C|k|`$. Here $\tau$ denotes the scalar range parameter above, and $\varpi$ denotes the trace. For a per-site vector, time evolution means the unitary group of $L(0)$.

We use the tracial propagation bound [(D4)](#eq-d4) in the companion Drude
argument. If $X$ is one component of $\mathbf S_0$ or
$\mathbf j_0$, and $\mathbb E_l$ is tracial conditional expectation
on $[-l,l]$, then

<a id="eq-y2"></a>

```math
 \|(1-\mathbb E_l)\alpha_s(X)\|_2\le C e^{v|s|-\sigma_{\mathrm{loc}} l}.
                                                               \tag{Y2}
```

The interaction has finite exponential norm for sufficiently small
$\sigma_{\mathrm{loc}}>0$. The current at time zero has an exponentially decaying
operator-norm shell expansion since there are $a$ bonds of length
$a$ crossing the cut. Summing the local bound over those shells
after decreasing $\sigma_{\mathrm{loc}}$ gives [(Y2)](#eq-y2). For a centered operator supported
in an interval of length $b$, the norm in any fiber is at most
$\sqrt{2b+1}$ times its tracial $L^2$ norm by product factorization.
Consequently [(Y2)](#eq-y2) with an adjusted exponent applies also to the
fiber norm of the remainder, by shell expansion. This justifies
continuity in momentum as well.

Write $I(k,s)=I_0^u(s)(k)$ and $j(k)=j_0^u(k)$ for one component.
The initial current obeys $`\|j(k)-j(0)\|\le C|k|`$ by summing bond lengths
and the distances of their anchors. The integrated current solves
$\partial_s I(k,s)=iL(k)I(k,s)+j(k)$ with zero initial value.
Variation of constants, with $\Delta L=L(k)-L(0)$, gives

```math
 I(k,s)-I(0,s)=
 \int_0^s e^{i(s-u)L(k)}
     [j(k)-j(0)+i\Delta L I(0,u)]\,du .
```

Since $W(1)>0$ by the nonzero current and strong continuity,

<a id="eq-y3"></a>

```math
  \sup_{0\le s\le T}\|I(k,s)\|\le C W(T)(1+|k|T),
       \qquad T\ge1,\quad |k|\le\pi .                          \tag{Y3}
```

In the same range $`\|j_0^u(s)(k)\|`$ and $`\|S_0^u(s)(k)\|`$ are bounded
uniformly by fiber unitarity. The source term in the difference formula
is essential to get [(Y3)](#eq-y3) in place of a bound of order $|k|T^2$.

<a id="sec-4-2"></a>

### 4.2 The cut-off charge and its exact commutator

Take a smooth real function $\phi$ on $[0,\infty)$ equal to one up to
one and zero from two onwards, decreasing between. Write $G=-\phi'$.
Define

```math
 f_a=\tau[\coth(\kappa a)-1+\phi(a/R)],\qquad
 Q_R=\sum_{i<j} f_{j-i} C_{ij}^3 .
```

This is the zero-momentum vector of an exponentially localized density
for each finite $R$. Hilbert orthogonality of Pauli strings yields

<a id="eq-y4"></a>

```math
 \|Q_R\|^2=\tfrac18\sum_{a\ge1} f_a^2,\qquad
 (\mathcal J,Q_R)=\tfrac18\sum_{a\ge1} a h_a f_a\ge\tfrac18 .
                                                               \tag{Y4}
```

Indeed $h_1=f_1=1$ for $R\ge1$. Since
$0\le\tau(\coth(\kappa a)-1)\le 1/a$, one has
$`\|Q_R\|\le C(1+\tau\sqrt R)`$ with absolute constant.

For $i<j<k$ use $a=j-i$, $b=k-j$, $c=a+b$, and write
$T_i=S_i^3(\mathbf S_j\cdot\mathbf S_k)$ and cyclic permutations for
$T_j,T_k$. A single-bond computation gives

```math
 i[\mathbf S_i\cdot\mathbf S_j,C_{ik}^3]=T_i-T_j,\qquad
 i[\mathbf S_i\cdot\mathbf S_j,C_{ij}^3]=(S_i^3-S_j^3)/2 .
```

The latter term telescopes in the zero fiber. Contributions to
$iLQ_R$ on three sites have the form

```math
 A(T_i-T_j)+B(T_j-T_k)+C(T_i-T_k),
 \quad
 A=h_a(f_c-f_b),\quad B=h_b(f_c-f_a),\quad C=h_c(f_a+f_b).
```

The uncut coefficient $\tau\coth(\kappa a)$ gives $A=B=-C$ by the
addition formulas for hyperbolic sine. With $\phi_a=\phi(a/R)$ the
remaining coefficient is exactly

<a id="eq-y5"></a>

```math
 A+C=\tau\{h_a(\phi_c-\phi_b)+h_c(\phi_a+\phi_b-2)\},            \tag{Y5}
```

and $B+C$ is obtained by interchanging $a,b$. For distinct sites,
$T_i-T_j=-(C_{ij}\times\mathbf S_k)^3$.
The analogous identity for $T_j-T_k$ uses the spectator $i$.
Every component of these differences is a three-site Pauli string.
Distinct ordered distance pairs are therefore orthogonal.

For clarity, the cutoff error obeys the uniform estimate

<a id="eq-y6"></a>

```math
                 \|LQ_R\|\le C\tau/\sqrt R.                     \tag{Y6}
```

For the first term of [(Y5)](#eq-y5), use $|\phi_c-\phi_b|\le C a/R$ with
$b\le2R$ and $\sum a^2h_a^2\le\sum a^{-2}$ since $h_a\le a^{-2}$.
For the second term use $\sum_{c>R} c h_c^2=O(R^{-2})$.
These estimates also prove absolute convergence of the squared
coefficients independently of the small-$\kappa$ limit.

For fixed $\kappa$ there is a more useful expansion

<a id="eq-y7"></a>

```math
 iLQ_R=\tau B_R+E_R,\qquad \|E_R\|\le C_\kappa R^{-3/2},\qquad
 B_R=\frac1R\sum_{x,n}G(|n-x|/R)(\mathbf j_x\times\mathbf S_n)^3 .
                                                               \tag{Y7}
```

Products on the right have the order shown. To verify [(Y7)](#eq-y7), first
discard bonds of length at least $R/4$ in $B_R$, with exponentially
small norm error. For example, the centered norm of one monomial
of diameter $\ell_{\mathrm{loc}}$ is at most $C\sqrt{1+\ell_{\mathrm{loc}}}$ times the product of the
operator norms. There are $O(R)$ spectator offsets and $a$ placements
at each cut for bonds of length $a$. The discarded error is bounded
by a polynomial times an exponential. In [(Y5)](#eq-y5) the $h_c$ term has
exponentially small norm since $c>R$ whenever its cutoff factor
is nonzero. Large $a$ in its first term likewise cost exponentially
little by the preceding squared-coefficient bounds. For a short
bond $(i,j)$ and spectator $k>j$, compare

```math
 h_a(\phi_b-\phi_{a+b})
   = h_a\int_0^a G((b+u)/R)\,\frac{du}{R}
 \quad\text{with}\quad
 \frac{h_a}{R}\sum_{x=i}^{j-1}G((k-x)/R).
```

The difference is bounded by $C a h_a/R^2$ and only $O(R)$
values of $b$ contribute. A spectator to the left uses the other
endpoint Riemann sum with the same bound. Squaring and summing
over the triples gives $O(R^{-3})$, as claimed.

<a id="sec-4-3"></a>

### 4.3 A factorization estimate for separated products

Choose $T=\epsilon R$ with a fixed $\epsilon>0$ small enough that
the remainder in [(Y2)](#eq-y2) at $l=\lfloor R/12\rfloor$ is exponentially
small uniformly for $0\le s\le T$. Increase $R_0$ so $T\ge1$.
In products below take $X,Y$ to be components at the origin of
$\mathbf I(s)$, $\mathbf j(s)$, or $\mathbf S(s)$, and consider

```math
 \mathcal B_u(X,Y)=\frac1R\sum_{x,r}u_r\,\theta_x(X)\theta_{x+r}(Y).
```

Split offsets into the positive and negative groups before taking
norms. In each group $R-1\le|r|\le2R+1$. All weights are bounded.
One can replace both entries with their centered truncations at
radius $l$ with norm error $O(e^{-cR})$, uniformly in time. Indeed
expand each product simultaneously in truncation radii $b$ from
$l$ to infinity. In its increment from radius $b$ to $b+1$ put
the changing factor in trace $L^2$ and the other in operator
norm. The latter is at most $C(1+T)$ by contractivity of
conditional expectation. The former has the bound
$C(1+T)e^{vT-\sigma_{\mathrm{loc}} b}$ by [(Y2)](#eq-y2). Centering is an $L^2$ contraction.
Passing to a fiber costs at most $C\sqrt{1+R+b}$ by the support
length of the product. The sum over $b\ge l$ is exponentially
small and there are only $O(R)$ offsets with prefactor $1/R$.

For such truncated entries the following identity is exact for
one group of offsets, with $U(k)=\sum_r u_r e^{ikr}$:

<a id="eq-y8"></a>

```math
 \|\mathcal B_u(X,Y)\|^2=
 \frac1{R^2}\int_{-\pi}^{\pi}|U(k)|^2
             \|X(k)\|^2\|Y(-k)\|^2\,\frac{dk}{2\pi}.             \tag{Y8}
```

For real weights the sign of $k$ in the last two factors may
equivalently be reversed after integration. In the product of
the terms at offsets $r,r'$ and relative translation $b$, the
four centers are $0,r,b,b+r'$. A center isolated from the other
three by distances exceeding $2l$ gives zero expectation. Since
each of the original pairs has separation greater than $4l$,
the only remaining possibility is two disjoint pairs. The crossed
pairing is impossible since the offsets have the same sign.
The expectation then factors as
$`\varpi(X^*\theta_b X)\varpi(Y^*\theta_{b+r'-r}Y)`$.
Summing proves [(Y8)](#eq-y8) for the real weights used here. Replacing
the truncated fiber norms on its right by the full ones incurs
only exponentially small errors by the same shell estimate.

Take $g_r=G(|r|/R)$ and $\Delta g_r=g_{r+1}-g_r$.
For either half of the offsets, Parseval and first and second
finite differences give

<a id="eq-y9"></a>

```math
 \int_{-\pi}^{\pi}|U(k)|^2(1+R|k|)^2\frac{dk}{2\pi}
       \le C R^{1-2a},\qquad
    u=g\ (a=0),\quad u=\Delta g\ (a=1).                         \tag{Y9}
```

Indeed $|k|\le(\pi/2)|e^{ik}-1|$ on this interval and the
differences of order $j$ are bounded by $C_j/R^j$ on $O(R)$
sites. Splitting the halves creates no jump near zero.
Combining [(Y3)](#eq-y3), [(Y8)](#eq-y8), [(Y9)](#eq-y9) for the two groups separately gives,
uniformly for $s\le T$ and components $u,v$,

<a id="eq-y10"></a>

```math
 \begin{split}
 \|\mathcal B_g(I^u(s),S^v(s))\|&\le C R^{-1/2}W(T),\\
 \|\mathcal B_{\Delta g}(I^u(s),j^v(s))\|&\le C R^{-3/2}W(T).
 \end{split}                                                   \tag{Y10}
```

This argument uses no spatial decorrelation hypothesis on the
current within its light cone.

<a id="sec-4-4"></a>

### 4.4 Averaging and the variational inequality

Let $`A_R=T^{-1}\int_0^T\alpha_s Q_R\,ds`$. By [(Y4)](#eq-y4),
$`\|A_R\|\le C\sqrt R`$. For $s\le T$,
$(\mathcal J,\alpha_s B_R)=O(e^{-cR})$. To see this truncate the
three respective entries at radius $l$ as before. No translate
of the current at time zero can touch both ends at distance
at least $R$, so at least one centered operator is isolated.
Consequently [(Y4)](#eq-y4) and [(Y7)](#eq-y7) give

<a id="eq-y11"></a>

```math
  |(\mathcal J,A_R)|\ge \tfrac18-C T R^{-3/2}-C T e^{-cR}
                          \ge\tfrac1{16}
                                                               \tag{Y11}
```

for all sufficiently large $R$.

Use the product rule, integrate the first current in time, and
use the continuity equation on the spectator. In the notation
of [(Y7)](#eq-y7) the result is

```math
 \begin{split}
 \int_0^T\alpha_s B_R\,ds
  ={}&\frac1R\sum_{x,n}g_{n-x}
          (\mathbf I_x(T)\times\mathbf S_n(T))^3\\
   &-\int_0^T\frac1R\sum_{x,n}\Delta g_{n-x}
          (\mathbf I_x(s)\times\mathbf j_n(s))^3 ds .
 \end{split}
```

Indeed the term involving $j_{n-1}$ shifts the weight to
$g_{n+1-x}$. Products need no commutation at coincident support.
All identities are of centered densities, and for finite $R,T$
the exponentially localized expansions justify the integrations.
It follows from [(Y7)](#eq-y7) and [(Y10)](#eq-y10) that

<a id="eq-y12"></a>

```math
 \|LA_R\|\le C\left[\frac{W(T)}{T\sqrt R}
                        +\frac{W(T)}{R^{3/2}}+\frac1{R^{3/2}}\right]
                 \le C \frac{W(R)}{R^{3/2}} .                   \tag{Y12}
```

For any $A$ in the domain of $L$ one has

<a id="eq-y13"></a>

```math
 t|(\mathcal J,A)|
  \le w(t)\|A\| + \|LA\|\int_0^t w(s)\,ds.                      \tag{Y13}
```

This follows by writing the left side as the absolute value of
$`\int_0^t(\alpha_s\mathcal J,\alpha_s A)\,ds`$ and integrating
by parts on the first factor. Substituting [(Y11)](#eq-y11) and [(Y12)](#eq-y12)
proves [(Y1)](#eq-y1).

<a id="sec-4-5"></a>

### 4.5 Consequences and limitations

Put $R=t^{4/5}$ in [(Y1)](#eq-y1). Since $W(R)\le W(t)$, one gets
$1\le C(y+y^2)$ with $y=t^{-3/5}W(t)$. If
$W(t)=O(t^\beta)$, $0\le\beta\le1$, choose instead
$R=t^{1/(2-\beta)}$ to get
$W(t)\gtrsim t^{1-1/(4-2\beta)}$. This proves the claimed
limsup exponent bound by taking $\beta$ down to that limsup
when it is less than one. In particular a genuine power law for
the root mean square width must have exponent at least
$(3-\sqrt3)/2$.

For the spectral measure $\mu_\kappa$ of $\mathcal J$ under $L(0)$,

<a id="eq-y14"></a>

```math
 \frac1t\int_0^t w(s)^2 ds
  =\int\frac{2(1-\sin(\lambda t)/(\lambda t))}{\lambda^2}\,d\mu_\kappa(\lambda)
  \asymp \int\frac{t^2}{1+t^2\lambda^2}\,d\mu_\kappa(\lambda)
  \asymp W(t)^2 .                                               \tag{Y14}
```

Use continuous values at zero and the uniform inequality
$|(\exp(i\lambda s)-1)/\lambda|^2\le C t^2/(1+t^2\lambda^2)$
for $0\le s\le t$. Thus the Abel current integral
$`\int_0^\infty e^{-s/t}(\mathcal J,\alpha_s\mathcal J)\,ds`$
is $\gtrsim t^{1/5}$ in the tracial state. The current correlation
is real and even. By [(D1)](#eq-d1) in [the Drude proof](#sec-3), the entire estimate concerns spectral weight away from the atom at zero. No absolute continuity assumption is needed.

The usual second moment is exactly $w(t)^2$ in unnormalized spin
units. In fact $`\|S^3(t)(k)-S^3(0)(k)\|^2=|e^{ik}-1|^2\|I(k,t)\|^2`$ by continuity. The left side equals
$2\sum_x(1-\cos kx)\varpi(S_x^3(t)S_0^3)$ since the total spin
is conserved and the tracial correlations are real. Divide by
$k^2$ and pass to the limit using [(Y2)](#eq-y2) for each fixed $t$.
Divide by susceptibility $1/4$ for the normalized second
moment. No positivity of the individual two-point values is
assumed. A lower bound on a time average alone need not give
a pointwise lower bound of the same order because a sharp-time
spectral multiplier has zeros.

<a id="sec-4-6"></a>

### 4.6 Uniform small-$\kappa$ statements from the unaveraged trial

The constants in [(Y4)](#eq-y4), [(Y6)](#eq-y6) are absolute. With
$R=\max(1,t)$, [(Y13)](#eq-y13) gives

```math
 W(t)\ge \frac{c t}{1+\tau\sqrt t}\quad (t\ge1),\qquad
 \int_0^\infty e^{-s/t}(\mathcal J,\alpha_s\mathcal J)\,ds
       \ge \frac{c t}{1+\tau^2 t}.
```

The second follows from [(Y14)](#eq-y14). This argument takes the
thermodynamic limit at each positive $\kappa$.

A pointwise statement holds through the crossover window. For
$0<\kappa\le1$, set $b_a=\tau(\coth(\kappa a)-1)$ and $p_a=a h_a$.
Then $\sum_a(b_a-p_a)^2\le C\kappa$. For $a\le1/\kappa$ compare
each to $1/a$, using the bounded Taylor remainders on $[0,1]$
of $x\coth x$, $(x/\sinh x)^2$, $\tanh x/x$ and
$(\sinh x/x)^2$ to get error $O(\kappa)$ per coefficient.
On the tail both are bounded by $1/a$. Therefore

```math
 \|\alpha_t\mathcal J-\mathcal J\|
 \le 2\|\mathcal J-Q_R\|+t\|LQ_R\|
 \le C(\sqrt\kappa+\tau\sqrt R+t\tau/\sqrt R).
```

Take $R=\max(1,t)$ and square. For $t\ge0$ this gives

```math
 0\le \|\mathcal J\|^2-(\mathcal J,\alpha_t\mathcal J)
       \le C(\kappa+\kappa^2 t).
```

In particular the correlation stays bounded below by a positive
constant for $\kappa$ sufficiently small and $0\le t\le c/\kappa^2$.
For $\kappa\to0$ and $\kappa^2 t\to0$ it converges uniformly on
$[0,t]$ to $\sum_{a\ge1} a^{-2}/8=\pi^2/48$ by dominated convergence.
This last assertion identifies a near-ballistic interval and is
complemented by the [matching upper bound on the threshold time](#sec-9).

<a id="sec-4-7"></a>

### 4.7 A superdiffusive lower bound uniform in the interaction range

The preceding argument gives, with absolute constants and $t\ge1$,

<a id="eq-y15"></a>

```math
 W(t)\ge c\min\{t,\ \max(\tau^{-1}\sqrt t,\,
                           \tau^{-7/10}t^{3/5})\}.              \tag{Y15}
```

The second superdiffusive estimate improves over the first bound of
[Section 4.6](#sec-4-6) at $t\gtrsim\tau^{-3}$. Here are the additional details.

The key improvement in propagation is orthogonality of the ranges
of the blocks moving the leftmost occupied point strictly to the
left by distinct positive distances $u$. Indeed this movement
must add a new site. The old leftmost site is still occupied,
since a nonzero Pauli commutator with one endpoint outside the
support cannot remove the other endpoint. Thus the first two
occupied positions in the output have gap exactly $u$. The same
argument works on finite intervals for the full shift-$u$ operators
with all initial anchors, and after reflection for the right end.
The opposite shifts are adjoints. Hence the bound [(D2)](#eq-d2) may be summed
in quadrature for the negative shifts and again for the positive
shifts, using adjoints in the latter case.

There are absolute $C,c>0$ with

```math
 h_a\le C a^{-2}e^{-c\tau a},\qquad
 H_u=\sum_{a\ge u} h_a\le C u^{-1}e^{-c\tau u/2}.
```

For $\kappa\le1$ this follows from the boundedness of
$(x/\sinh x)^2e^x$ on $x\ge0$, and for $\kappa\ge1$ use
$h_a\le C e^{-2\kappa(a-1)}$. With $\eta=c\tau/8$ and a possible
adjustment of $c$, the improved bounds give

```math
 \begin{split}
 \|L(k)-L(0)\| &\le C |k|(\sum_{u\ge1}u^2H_u^2)^{1/2}
                \le C |k|/\sqrt\tau,\\
 b_\eta &\le C(\sum_{u\ge1}(e^{\eta u}-1)^2H_u^2)^{1/2}
                \le C \sqrt\tau .
 \end{split}
```

The second bound is the one in [(D4)](#eq-d4). The cut current has
$`\|j(k)\|\le C`$ and
$`\|j(k)-j(0)\|\le C|k|(\sum_{a\ge1}a^4 h_a^2)^{1/2}\le C|k|/\sqrt\tau`$ by orthogonality of distance-$a$ words.
The lower bound $W(1)\ge c>0$ is uniform, since
$`\|\mathcal J\|\ge1/\sqrt8`$ and $`\|L(0)\mathcal J\|\le C`$
by the two-occupied-site sector bound from the proof of [(D2)](#eq-d2)
and $\sum_a h_a\le\sum_a a^{-2}$. Thus [(Y3)](#eq-y3) becomes
$C W(T)(1+|k|T/\sqrt\tau)$.

Now take $R\ge C_0\tau^{-2}$ and $`T=\epsilon\sqrt\tau\, R`$,
with absolute small $\epsilon$ and sufficiently large $C_0$.
In [(Y2)](#eq-y2) at radii $l\ge R/12-1$, the current bound follows by
splitting the initial bonds at length $l/2$, using [(D4)](#eq-d4) on
the shorter ones and summing the longer ones directly. This
costs at most a fixed polynomial in $1/\tau$ in front of an
exponential $e^{-c'\tau l}$ with an absolute $c'>0$. The shell
estimates of Sections [4.3](#sec-4-3) and [4.4](#sec-4-4) retain only fixed polynomial
losses in $R,1/\tau$ multiplying $e^{-c''\tau R}$, as do the
discarded long bonds in [(Y7)](#eq-y7). All are smaller than any fixed
inverse power of $R$, uniformly since $\tau R\ge\sqrt{C_0R}$.
The Riemann sum error in [(Y7)](#eq-y7) is at most $C\tau R^{-3/2}$
by $\sum a^2 h_a^2\le C$. The modified [(Y3)](#eq-y3) is sufficient for
[(Y9)](#eq-y9) since $T/\sqrt\tau=\epsilon R$. Thus [(Y10)](#eq-y10) holds with an
absolute constant and [(Y11)](#eq-y11) remains true uniformly, while

```math
 \|LA_R\|\le C\sqrt\tau\, W(T)R^{-3/2}.
```

Plugging into [(Y13)](#eq-y13) gives

```math
 t\le C W(t)\big(1+\tau\sqrt R+
                         t\sqrt\tau\, W(T)R^{-3/2}\big).
```

For $t\ge C_1\tau^{-3}$ with $C_1$ sufficiently large take
$R=t^{4/5}\tau^{-3/5}$. Then $T\le t$, $R\ge C_0\tau^{-2}$
and $\tau\sqrt R\ge1$. It follows that
$1\le C(y+y^2)$ for $y=\tau^{7/10}t^{-3/5}W(t)$.
For smaller $t$ the bound of [Section 4.6](#sec-4-6) suffices, after changing
the constant. This proves [(Y15)](#eq-y15).

<a id="sec-5"></a>

## 5. A three-spin multiplier for the current

Take $h_r=J\sinh^2\kappa/\sinh^2(\kappa r)$ with $0<\kappa<\infty$, $\chi=1/4$, $C_{ij}=S_i\times S_j$, and $L=[H,\cdot]$ on translation sums. Thus $iL$ is the time derivative. Use $\mathfrak c(r)=\coth(\kappa r)$ for signed nonzero integers $r$ and $\mathfrak c(0)=0$. Throughout this argument a sum over all translates stands for a vector in the trace Hilbert space per site, with norm $`\|\cdot\|`$. The per-site space is defined in [the fiber construction](#sec-3). The thermodynamic limit is taken before the long-time limit. Constants may depend on $\kappa,J$ and on the fixed smooth cutoff.

Choose an even $\theta\in C_c^\infty(\mathbb R)$ with $0\le\theta\le1$, equal to one on $[-1,1]$ and zero outside $(-2,2)$. Write

```math
 \begin{aligned}
 \Phi(u,v)&=\theta(u)\theta(v)\theta(v-u),&
 \Phi_R(i,j,k)&=\Phi\big((j-i)/R,(k-i)/R\big),\\
 \Psi(u,v)&=-(\partial_u+\partial_v)\Phi(u,v),&
 \Delta_{x,r}(y,z)&=\Phi_R(x+r,y,z)-\Phi_R(x,y,z).
 \end{aligned}
```

In particular $\Phi_R$ is symmetric in all three sites. For $R\ge1$ put

```math
 T_R=\sum_{i,j,k}'\Phi_R(i,j,k)\,\mathfrak c(j-i)\,S_i^1S_j^2S_k^2,
 \qquad
 \mathcal J^1=\sum_x\sum_{r\ge1}r h_r C_{x,x+r}^1 ,
```

where the prime means pairwise distinct sites. The cubic operator comes from the part of the Yangian times the total second spin component involving three separate sites. The cutoff is applied symmetrically. This proposition supplies the operator identity for [the quantitative upper bound](#sec-6). We prove

<a id="eq-t1"></a>

```math
 \boxed{\quad \|T_R\|\le C R,\qquad
             iL T_R=2\chi \mathcal J^1 + U_R+E_R,\qquad
                 \|E_R\|\le C R^{-1/2}.\quad}                    \tag{T1}
```

The error bound holds at fixed $\kappa$ with no time averaging. Write $d(l,m)=\min(|l|,|m|,|m-l|)$. The entire leading error is

<a id="eq-t2"></a>

```math
 \begin{aligned}
 U_R={}&\sum_x\sum_{r\ge1}\sum_{l,m\ :\ d(l,m)>4r}
       \frac{r h_r}{R}
       \bigg[
       F_{122}(l/R,m/R)\, C_{x,x+r}^1 S_{x+l}^2 S_{x+m}^2\\
 &\hspace{49mm}
       +F_{212}(l/R,m/R)\, C_{x,x+r}^2 S_{x+l}^1 S_{x+m}^2
       \bigg],\\
 F_{122}(u,v)={}&\operatorname{sgn}(u)\,\Psi(u,v),\\
 F_{212}(u,v)={}&\big[\operatorname{sgn}(v-u)-\operatorname{sgn}(u)\big]\Psi(u,v).
 \end{aligned}                                                   \tag{T2}
```

Both functions are supported in $1\le\max(|u|,|v|,|v-u|)\le2$ and are restrictions of fixed smooth functions on each of the six open ordering regions determined by $0,u,v$. In [(T2)](#eq-t2) all four sites are distinct.

We use a simple norm bound. For sums over distinct sites of fixed spin components, the squared norm per site is bounded by a constant times the sum of the squared coefficients with one position anchored. Indeed the centered products are multiples of orthonormal Pauli words, and each support and labeling can arise from at most a fixed permutation multiplicity. This also applies to the bounded number of terms in a cross product. It yields the claimed bound for $T_R$ from $O(R^2)$ triples per anchor. Below, the same bound is always applied after any coefficients with a free, unobserved site have been summed. In particular the two-site terms require separate treatment.

<a id="sec-5-1"></a>

### 5.1 The two-site terms

A bond acting on two occupied sites of a triple can reduce it to two sites. Using the spin-half anticommutator $`\{S^a,S^b\}=2\chi\delta_{ab}`$ gives

```math
 i[S_i\cdot S_j,S_i^1 S_j^2]=\chi(S_i^3-S_j^3),
 \qquad i[S_j\cdot S_k,S_j^2 S_k^2]=0 .
```

Thus the total from such bonds is

```math
 \chi\sum_{i,j,k}' h_{|j-i|}\Phi_R(i,j,k)
              \big[\mathfrak c(j-i)+\mathfrak c(k-i)\big]\, (S_i^3-S_j^3)S_k^2 ,
```

where symmetry combines the two possible partners of $i$. For $x\ne0$ the coefficient of $S_i^3 S_{i+x}^2$ is consequently

```math
 b_R(x)=\chi\sum_{r\ne0,x} h_{|r|}\Phi_R(i,i+r,i+x)
                \big[2\mathfrak c(r)+\mathfrak c(x)-\mathfrak c(x-r)\big].
```

Replacing $\Phi_R(i,i+r,i+x)$ by $\Phi_R(i,i,i+x)$ changes this coefficient by $O(1/R)$, since the bracket is bounded and $\sum |r|h_{|r|}<\infty$. Both expressions vanish for $|x|>2R$. Hence the norm error is $O(R^{-1/2})$.

For the unweighted sum use the addition formulas

```math
 h_{|r|}\big[\mathfrak c(x)-\mathfrak c(x-r)\big]=-h_{|x|}\big[\mathfrak c(r)+\mathfrak c(x-r)\big].
```

The sum of $\mathfrak c(r)+\mathfrak c(x-r)$ over $r\ne0,x$ is $2x-2\mathfrak c(x)$. Indeed the summand decays exponentially at both ends. Over all integers the sign parts sum to $2x$, and the two absolutely summable odd remainders sum to zero. Removing $r=0,x$ gives the claim. The sum of $2h_{|r|}\mathfrak c(r)$ over $r\ne0,x$ is $-2h_{|x|}\mathfrak c(x)$. Thus the replacement above yields $-2\chi x h_{|x|}\Phi_R(i,i,i+x)$. The cutoff may be dropped at exponentially small norm cost since it is one for $|x|\le R$. Combining $x>0$ and $x<0$ gives exactly $2\chi \mathcal J^1$.

<a id="sec-5-2"></a>

### 5.2 The four-site terms

The remaining bonds meet exactly one site of the triple. In the following sums all displayed physical sites are distinct.

First let the bond act on the last spin $S_k^2$. For a bond $(x,x+r)$ write the other sites as $y=i,z=j$. Combining $k=x$ and $k=x+r$ gives

<a id="eq-t3"></a>

```math
   \sum_{x\in\mathbb Z,r>0,y,z}^{*} h_r \mathfrak c(z-y)\Delta_{x,r}(y,z)
                      C_{x,x+r}^2 S_y^1 S_z^2 .                 \tag{T3}
```

In starred sums $x$ ranges over the whole chain, $r$ over positive bond lengths and $x,x+r,y,z$ are distinct. In particular $|\Delta_{x,r}|\le Cr/R$.

For bonds acting on one of $i,j$ group those two sites as $i<j$, replacing $\mathfrak c(j-i)S_i^1 S_j^2$ summed over both orders by $\mathfrak c(j-i) C_{ij}^3$. Keep the spectator $k$ fixed. For three ordered sites $u<v<w$ different from $k$, let $a=v-u$, $b=w-v$ and denote $\Phi_R(i,j,k)$ by $\phi_{ij}$. The coefficients of

```math
   (C_{uv}\times S_w)^3 S_k^2,\qquad
   (C_{vw}\times S_u)^3 S_k^2,\qquad
   (C_{wu}\times S_v)^3 S_k^2
```

are respectively

```math
 \begin{aligned}
       &h_a\big(\mathfrak c(b)\phi_{vw}-\mathfrak c(a+b)\phi_{uw}\big),\\
       &h_b\big(\mathfrak c(a)\phi_{uv}-\mathfrak c(a+b)\phi_{uw}\big),\\
       &h_{a+b}\big(\mathfrak c(a)\phi_{uv}+\mathfrak c(b)\phi_{vw}\big).
 \end{aligned}
```

These signs follow from $i[S_i\cdot S_j,S_i]=-C_{ij}$ and the opposite sign for $S_j$. If all three cutoff values are set equal to $\phi_{uw}$, the three coefficients coincide by

```math
 h_a(\mathfrak c(b)-\mathfrak c(a+b))=h_b(\mathfrak c(a)-\mathfrak c(a+b))=h_{a+b}(\mathfrak c(a)+\mathfrak c(b)).
```

The three spin products sum to zero by the vector triple product identity, so this common-cutoff term can be subtracted. With $\Delta_1=\phi_{vw}-\phi_{uw}$ and $\Delta_2=\phi_{uv}-\phi_{uw}$ the coefficients become

```math
      h_a \mathfrak c(b)\Delta_1,\qquad h_b \mathfrak c(a)\Delta_2,\qquad
      h_{a+b}\big[\mathfrak c(a)\Delta_2+\mathfrak c(b)\Delta_1\big] .
```

The last term can be discarded at norm cost $O(R^{-1/2})$. Indeed $|\Delta_1|\le Ca/R$ and $|\Delta_2|\le Cb/R$, and for each $a,b$ at most $O(R)$ values of $k-u$ contribute. Thus its norm squared is bounded by
$C R^{-1}\sum_{a,b\ge1}(a+b)^2 h_{a+b}^2$.
In the first two terms replace $\mathfrak c(b),\mathfrak c(a)$ by one at the same cost, using
$\sum_{a,b\ge1}a^2 h_a^2 |\mathfrak c(b)-1|^2<\infty$ and its counterpart. In [(T3)](#eq-t3) replace $\mathfrak c(z-y)$ by $\operatorname{sgn}(z-y)$ with norm error $O(R^{-1/2})$. For given $r$ and $z-y$ only $O(R)$ choices of $y-x$ contribute, and $\mathfrak c(n)-\operatorname{sgn}(n)$ decays exponentially.

In the first remaining triple product put $x=u$, $r=a$, $y=w$, $z=k$. In the second put $x=v$, $r=b$, $y=u$, $z=k$. Then $\Delta_1=\Delta_{x,r}(y,z)$ in the first and $\Delta_2=-\Delta_{x,r}(y,z)$ in the second. Together they give

<a id="eq-t4"></a>

```math
 \sum_{\substack{x\in\mathbb Z,r>0,y,z\\y\notin[x,x+r]}}^{*}
   h_r\operatorname{sgn}(y-x)\Delta_{x,r}(y,z)
                    (C_{x,x+r}\times S_y)^3 S_z^2 .             \tag{T4}
```

<a id="sec-5-3"></a>

### 5.3 Separation and smooth coefficients

In [(T3)](#eq-t3) after the sign replacement and in [(T4)](#eq-t4), put $l=y-x$ and $m=z-x$. Discard terms with $d(l,m)\le 4r$. For each $r$ the support in $(l,m)$ is contained in two squares of side $4R$ centered at $(0,0)$ and $(r,r)$, respectively. Its intersection with any of the three strips of width $O(r)$ contains $O(rR)$ lattice points for $R,r\ge1$. Thus the discarded norm squared is at most

```math
                 C R^{-1}\sum_{r\ge1} r^3 h_r^2 .
```

On the remaining terms the restriction $y\notin[x,x+r]$ is automatic. Replace

```math
 \Delta_{x,r}(y,z)=\frac rR\,\Psi(l/R,m/R)+O(r^2/R^2)
```

by its leading term. For each $r$ the difference is supported in the same two squares and costs at most $C R^{-2}\sum_{r\ge1}r^4 h_r^2$ in squared norm. Finally expand $(C_{x,x+r}\times S_y)^3=C_{x,x+r}^1 S_y^2-C_{x,x+r}^2 S_y^1$. Adding [(T3)](#eq-t3) yields exactly [(T2)](#eq-t2). This proves [(T1)](#eq-t1).

<a id="sec-6"></a>

## 6. A quantitative upper bound from the cubic spin operator

Set $J=1$. All constants here may depend on the fixed $\kappa>0$. We use the anchored Hilbert spaces of [the Drude argument](#sec-3), the current conventions of [the lower bound](#sec-4) and the identity proved in [the cubic calculation](#sec-5). Write $L=L(0)$, $\alpha_s=e^{isL}$ on the zero fiber, and take any component of the current $\mathcal J$. Define

```math
  w(t)=\left\|\int_0^t\alpha_s\mathcal J\,ds\right\|,\quad
  W(t)=\sup_{0\le u\le t}w(u),\quad
  b(t)=\tfrac18\sqrt{\log t\,\log\log t}\quad(t>e).
```

We prove

<a id="eq-u1"></a>

```math
                       W(t)\le C t e^{-b(t)}\quad(t\ge e^2).       \tag{U1}
```

In particular this gives a second proof of zero Drude weight. No statement about a fixed power strictly below one is needed as an input.

<a id="sec-6-1"></a>

### 6.1 Structure of the error

Use component one and let $T_R$ be the translation sum of the cubic density of [the cubic calculation](#sec-5), in per-site norm. That calculation gives $`\|T_R\|\le C R`$ and

<a id="eq-u2"></a>

```math
                 iL T_R=2\chi\mathcal J+B_R+E_R,\qquad
                       \|E_R\|\le C R^{-1/2}.                     \tag{U2}
```

Here $\chi=1/4$ and $B_R$ is the term called $U_R$ in [(T2)](#eq-t2). Each of a fixed number of terms of $B_R$ has the form

```math
 \sum_{x,l,m}\frac1R F(l/R,m/R)
       \left(\sum_{1\le r<\delta(l,m)/4} r h_r C_{x,x+r}^a\right)
                S_{x+l}^b S_{x+m}^c ,
 \qquad \delta(l,m)=\min(|l|,|m|,|l-m|).
```

The vector $C_{x,x+r}$ is the spin cross product. The function $F$ is supported where $1\le\max(|u|,|v|,|u-v|)\le2$. In each of the six orderings of $0,u,v$ it has a smooth extension with bounded derivatives to the chamber boundary. Sums over $x$ in this proof always mean per-site vectors, centered first where appropriate.

We will simultaneously use spatial scales $R_j=16^j R$, $0\le j<K$, and a common separation parameter $\ell_{\mathrm{sep}}$. Assume $1\ll \ell_{\mathrm{sep}}\le R/20$ and $R_{K-1}\le \ell_{\mathrm{sep}}^2$. On all scales use a common time average

```math
                 M_s=\frac1s\int_0^s\alpha_u\,du,\qquad
                  s=\epsilon \ell_{\mathrm{sep}}
```

for small fixed $\epsilon>0$. The central estimate is

<a id="eq-u3"></a>

```math
      \left\|\frac1K\sum_{j=0}^{K-1} M_s B_{R_j}\right\|
       \le \frac C{\sqrt K}\frac{W(s)}s+C\sqrt{\ell_{\mathrm{sep}}/R}.              \tag{U3}
```

The constants do not depend on the number of scales. We prove this next.

<a id="sec-6-2"></a>

### 6.2 Removing nearby points

In this and the next section $R'$ denotes any one of the scales. Multiply each weight of $B_{R'}$ by

```math
          \eta(l/\ell_{\mathrm{sep}})\eta(m/\ell_{\mathrm{sep}})\eta((l-m)/\ell_{\mathrm{sep}}),
```

where $\eta$ is smooth, zero for absolute argument at most one and one for absolute argument at least two. This changes the vector by at most $C\sqrt{\ell_{\mathrm{sep}}/R'}$. In fact the removed terms have at most $C \ell_{\mathrm{sep}} R'$ pairs of offsets, and $\sum_r r^2 h_r^2<\infty$. Each summand uses **four distinct sites**. In the anchored Pauli basis any given word can occur with only bounded multiplicity, by the possible assignments of its four sites to the four ordered roles. Orthogonality thus gives the claimed bound by summing squared coefficients. The time average is contractive.

For the retained terms the inner sum can be extended to the full left-anchored current $J_x^a=\sum_{r\ge1} r h_r C_{x,x+r}^a$, at exponentially small cost in $\ell_{\mathrm{sep}}$. The added lengths are at least $\ell_{\mathrm{sep}}/4$. Even an absolute sum of the product norms suffices, since the fiber norm of a centered local operator is bounded by a constant times the square root of its support interval length times its trace norm in $L^2$, and $R'\le \ell_{\mathrm{sep}}^2$. The same conclusion holds if the added terms have coincident sites.

Split the resulting expression into its six chambers. Each piece has the form

```math
  \mathcal P_p(X,Y,Z)=
        \sum_{x,l,m} p_{lm}\,\theta_x X\,\theta_{x+l}Y\,\theta_{x+m}Z,
```

initially with $X=J_0^a,Y=S_0^b,Z=S_0^c$. Here $\theta_x$ denotes translation, and $p_{lm}$ includes the factor $1/R'$. For either one-coordinate forward difference $\Delta_i$ and for any mixed differences of total order $j\le2$,

<a id="eq-u4"></a>

```math
        \|\Delta_{i_1}\cdots\Delta_{i_j}p\|_{\ell^2}\le C \ell_{\mathrm{sep}}^{-j}.
 \tag{U4}
```

This follows from the derivative bounds on the cutoffs and at most $C(R')^2$ lattice points. The weight vanishes near the chamber walls. Differences of order one have the same ordering and separations at least $\ell_{\mathrm{sep}}-1$.

<a id="sec-6-3"></a>

### 6.3 Time averaging three separated factors

Write $`A^a(u)=\int_0^u\alpha_v J_0^a\,dv`$ on the observable space. We only use the left-anchored current here to integrate the first factor. Use the **cut current** $j_0^b$ of [the lower bound](#sec-4) to differentiate spins in the other two factors. For $0\le u\le s$, in the momentum fibers,

<a id="eq-u5"></a>

```math
       \|A^a(u)(k)\|\le C W(s)(1+s|k|).
 \tag{U5}
```

This is [(Y3)](#eq-y3) with the same proof. The left-anchored current has constant initial fiber vector equal to the physical current at zero. The initial spin and cut current have uniformly bounded fiber norms, preserved at all times.

For any three of these time-dependent entries, truncate to radius $\lfloor \ell_{\mathrm{sep}}/20\rfloor$ by normalized partial trace. The error in the product sum and in the individual fiber norms is exponentially small in $\ell_{\mathrm{sep}}$, uniformly up to $s$, if $\epsilon$ is small enough. This follows from [(D4)](#eq-d4) by exactly the shell estimate of [(Y2)](#eq-y2) and [(Y8)](#eq-y8). In a telescoping product increment, bound the changing entry in trace $L^2$ and the others in operator norm, at most polynomial in $\ell_{\mathrm{sep}}$. The support and weight sum cost only polynomial factors since $R'\le \ell_{\mathrm{sep}}^2$. Every entry remains centered.

For truncated entries one has, within a fixed chamber,

<a id="eq-u6"></a>

```math
 \|\mathcal P_p(X,Y,Z)\|^2
   =\int |\widehat p(k,l)|^2
        \|X(-k-l)\|^2\|Y(k)\|^2\|Z(l)\|^2
                  \frac{dk\,dl}{(2\pi)^2},                       \tag{U6}
```

with both integrals on the momentum circle, $\widehat p(k,l)=\sum p_{ab}e^{-i(ak+bl)}$ and real weights. Indeed, in the norm square a center without a partner from the other triple gives zero by centering. Each center can have at most one such partner and the order fixes the pairing. The three disjoint pairs then give the product of autocorrelations. Summing over their common translation enforces zero total momentum, giving [(U6)](#eq-u6), with simultaneous momentum reversal equivalent for the squared Fourier weight. The same pairing argument gives zero inner product for products on **different scales**, even in different chambers or at different times up to $s$. Their diameters lie between $R'-2$ and $2R'+2$ before truncation, and pairing all centers would require the two diameters to differ by at most $\ell_{\mathrm{sep}}/5$.

Using [(U4)](#eq-u4), [(U5)](#eq-u5), Parseval and $|k|\le(\pi/2)|1-e^{ik}|$ on the principal interval gives, for $X=A^a(u)$ and either spins or cut currents evolved to $u$ in the two other entries,

<a id="eq-u7"></a>

```math
   \|\mathcal P_p(X,Y,Z)\|\le C W(s),\qquad
   \|\mathcal P_{\Delta_i p}(X,Y,Z)\|\le C W(s)/\ell_{\mathrm{sep}} .              \tag{U7}
```

The multiplier $1+s|k+l|$ with distance measured on the circle is controlled by one difference in each coordinate in the sense of the bound $1+s(|k|+|l|)$. This uses up to second differences for the second estimate. The exponentially small errors may be absorbed since $W(s)\ge W(1)>0$.

Integrate the current in the first entry by parts in time. The endpoint at $s$ gives the first bound in [(U7)](#eq-u7) divided by $s$. On either spectator, the continuity equation replaces its time derivative by a difference of cut currents. Summation by parts puts one difference on $p$. Thus the time integral divided by $s$ costs at most $C W(s)/\ell_{\mathrm{sep}}$. These identities are applied to the full operators before truncation, preserving factor order. They follow first at finite times on local approximations and then by the exponentially convergent shell bounds. The terms after integration by parts can each be approximated by the corresponding truncated products in [(U6)](#eq-u6). In particular the whole average at one scale, after the separation cutoff, is within exponential accuracy of a vector of norm at most $C W(s)/s$, orthogonal to the approximants at the other scales. Summing in quadrature and restoring the errors of [Section 6.2](#sec-6-2) proves [(U3)](#eq-u3).

<a id="sec-6-4"></a>

### 6.4 Closing the estimate

Put $\mathcal T=K^{-1}\sum_j T_{R_j}$, with norm at most $C R_{K-1}$. Apply $M_s$ to [(U2)](#eq-u2) averaged over scales. Integrating this equality further over a time interval of length $t$ gives

<a id="eq-u8"></a>

```math
         w(t)\le C\left(s+R_{K-1}+t\sqrt{\ell_{\mathrm{sep}}/R}\right)
                      +\frac{C t}{\sqrt K}\frac{W(s)}s.             \tag{U8}
```

Indeed, replacing the current by its $s$-average changes the integrated current by at most $`2s\|\mathcal J\|`$, and integrating the derivative of $M_s\mathcal T$ gives two endpoint vectors. The error in [(U2)](#eq-u2) is absorbed in the displayed square root.

Take $R=t e^{-2b(t)}$, $\ell_{\mathrm{sep}}=t e^{-4b(t)}$ and $K=\lfloor b(t)/\log16\rfloor+1$. Then $R_{K-1}\le t e^{-b(t)}$. All scale requirements hold eventually. For sufficiently large $t$,

<a id="eq-u9"></a>

```math
           \frac{C}{\sqrt K}\exp\{b(t)-b(s)\}\le\frac12 .          \tag{U9}
```

To verify this put $u=\log t$ and $f(u)=\sqrt{u\log u}/8$. Then $\log s=u-4f(u)+\log\epsilon$, so

```math
     b(t)-b(s)=(1/32+o(1))\log u,\qquad
          \tfrac12\log K=(1/4+o(1))\log u.
```

The first relation follows by the mean value theorem since $4f(u)f'(u)=(\log u+1)/32$.

Finally $t e^{-b(t)}$ increases for large $t$. Choose a constant $A$ covering all bounded initial times and at least twice the constant multiplying $t e^{-b(t)}$ from the first terms of [(U8)](#eq-u8). If $W(s)\le A s e^{-b(s)}$, then [(U8)](#eq-u8) and [(U9)](#eq-u9) give $w(t)\le A t e^{-b(t)}$. Since $s\le t/2$ eventually, induction on doubling intervals proves [(U1)](#eq-u1). This estimate controls the sharp-time upper envelope without a regular-variation assumption.

<a id="sec-7"></a>

## 7. A power saving by iterating the cubic identity

We prove that for each fixed $\kappa>0$ there is a $\gamma>0$ such that

<a id="eq-p1"></a>

```math
 \left\|\int_0^t e^{iuL}\mathcal J^a\,du\right\|
                   \le C(1+t)^{1-\gamma}.                         \tag{P1}
```

Here $L=[H,\cdot]$ on the zero-momentum trace Hilbert space per site, $S^a=\sigma^a/2$, $C_{ij}=S_i\times S_j$ and

```math
 h_r=J\sinh^2\kappa/\sinh^2(\kappa r),\qquad
 \mathcal J^a=\sum_x\sum_{r\ge1} r h_r C_{x,x+r}^a,\qquad
 \mathfrak c(r)=\coth(\kappa r)\quad(r\ne0),\quad \mathfrak c(0)=0 .
```

The sum over translates always denotes a per-site vector. We use the trace state and anchored word convention of [the Drude proof](#sec-3). Constants below may depend on $J,\kappa$ and fixed smooth functions. The power obtained here can be very small. [Section 7.4](#sec-7-4) makes the exponent independent of the exchange parameters. The [uniform estimate](#sec-9) also controls the prefactor and the onset scale in exchange-one units. The estimates [(P1)](#eq-p1)–[(P22)](#eq-p22) use the odd kernel $\mathfrak c$ specified above.

The main point is that the derivative error of a cubic primitive consists, to leading order, of products with a single current and two extra spins. We apply a local version of the primitive to the new current. A broad but fixed set of spatial scales reduces the norm of the leading error. When differentiating earlier spins we again get exactly one current. To control the growing number of spins we use normalized Pauli matrices, a prescribed spatial order of the factors and a norm that pays for derivatives summed over all coordinates.

<a id="sec-7-1"></a>

### 7.1 Weights and ordered products

For a smooth complex function $f$ of $m$ real coordinates invariant under common translation and compactly supported in relative coordinates, write

<a id="eq-p2"></a>

```math
 \begin{aligned}
 |f|_*&=\sup_{\boldsymbol\delta\in[0,1]^m}
     \left(\sum_{n\in\mathbb Z^m/\mathbb Z{\bf1}}|f(n+\boldsymbol\delta)|^2\right)^{1/2},\\
 N_\sigma(f)&=\sum_{p\ge0}\frac{\sigma^p}{(p!)^2}
       \sum_{i_1,\ldots,i_p=1}^m
          |\partial_{i_1}\cdots\partial_{i_p}f|_* .
 \end{aligned}                                                    \tag{P2}
```

One coordinate of $n$ may be fixed to zero. The supremum would be the same over arbitrary real shifts, by reindexing each integer coordinate. In particular a specified coordinate may be held at any fixed real value when summing in the others. The norm is invariant under permutations of the coordinates. Direct comparison of the series gives

<a id="eq-p3"></a>

```math
      \sum_{i=1}^m N_{\sigma/2}(\partial_i f)
                        \le C\sigma^{-1} N_\sigma(f).               \tag{P3}
```

Indeed the coefficient ratio at order $p+1$ is $(p+1)^2 2^{-p}/\sigma$. Also the sum of the $`|\cdot|_*`$ norms of derivatives of order two is at most $4\sigma^{-2}N_\sigma(f)$.

We use the following product rule for inserting three positions in place of one. Write the original arguments as $(u,\mathbf y)$ in any order, let $p=(x_1+x_2+x_3)/3$, and let $g$ be a translation-invariant function of those three coordinates. Then

<a id="eq-p4"></a>

```math
 N_\sigma\big(g(x_1,x_2,x_3)f(p,\mathbf y)\big)
                       \le N_\sigma(g)N_\sigma(f).                 \tag{P4}
```

For the zeroth derivative anchor $x_1$, fix the other two new coordinates in the shifted lattice sum, and use the bound for $f$ with its first coordinate held at the resulting real $p$. Now sum the squares for $g$. For derivatives, each differentiation of $f$ with respect to a new coordinate contributes $1/3$ of the old $u$ derivative, and the three choices sum to one. Other coordinates differentiate $f$ alone. Leibniz's rule for $n$ derivatives with $j$ falling on $g$ gives a binomial factor $\binom nj$, absorbed by the factorial weights because $\binom nj(j!)^2((n-j)!)^2\le(n!)^2$. This proves [(P4)](#eq-p4) with no dimension factor.

Use throughout a large parameter $R$, a common bond cutoff $A=\lfloor R^{1/8}\rfloor$, and two distances

```math
                       H=R^{1/2},\qquad H_0=R^{1/4}.
```

Write $L_A$ for the commutator with bonds of lengths $\le A$ and $J_x^a=\sum_{1\le r\le A}r h_r C_{x,x+r}^a$. At fixed $R$ all expressions below are finite sums in relative coordinates. In the per-site space the Pauli words up to translation are orthonormal. On vectors supported on at most $m$ occupied sites,

<a id="eq-p5"></a>

```math
                    \|(L-L_A)X\|\le C(m+1)e^{-cA}\|X\|.           \tag{P5}
```

For one anchored word of size $b$ the absolute sum of matrix entries from discarded bonds is bounded by $C b\sum_{r>A}h_r$. This follows by listing bonds touching the word and folding translates onto their anchored shapes. The opposite row bound follows by symmetry of the matrix, and the output sizes are at most $m+1$. The row and column sum bound proves [(P5)](#eq-p5).

A node consists of a scale $d$, a weight $f$ as above supported in the order $x_1<\cdots<x_m$, a specified current slot $q$ and components $`a_1,\ldots,a_m\in\{1,2,3\}`$. The corresponding vector is

```math
      B(f)=\sum_{\mathbf x} f(\mathbf x)\,
            J_{x_q}^{a_q} \prod_{i\ne q}\sigma_{x_i}^{a_i}.
```

All retained nodes have actual gaps at least $H_0$, including terminal nodes, and gaps at least their declared scale $d$. For $m=1$ gap conditions are empty. For large $R$, $A<H_0/10$. Thus the two current sites are consecutive in the ordered list of occupied sites. Their positions in the list are known, so a word determines its positions and bond length up to translation. The other factors have norm one. Consequently

<a id="eq-p6"></a>

```math
                    \|B(f)\|\le C |f|_*                           \tag{P6}
```

with no dependence on $m$, by $\sum r^2 h_r^2<\infty$. We use the same elementary counting whenever one slot is replaced by a cluster of at most four distinct sites inside its gap. The order of the old slots outside this cluster is fixed. Even if the order within the cluster is unspecified the multiplicity is bounded by $4!$ times fixed spin-component factors. If an old spectator becomes a current as well as the original slot becoming a three-spin cluster, the position of that spectator slot is fixed in each such estimate. We sum over its possible indices using [(P3)](#eq-p3).

<a id="sec-7-2"></a>

### 7.2 The local replacement

Fix an active node $d\ge H$, take $H_0\ll s\le d/100$, and write $\mathbf y$ for all old slots except the current slot, whose argument in $f$ is written first. Abbreviate

```math
                         M=N_{\rho d}(f)
```

for a small fixed $\rho>0$ to be chosen below. For the local calculation rotate spin axes cyclically so the current component is one, taking $\chi=1/4$. Choose a smooth even $\theta$ equal to one on $[-1,1]$ and zero beyond $[-2,2]$, with $|\theta^{(n)}|\le C^{n+1}(n!)^2$. Such a function is obtained from the integral of $g(x-1)g(2-x)$ on $[1,2]$ for $`g(x)={\bf1}_{x>0} e^{-1/x}`$, normalizing to decrease from one to zero and extending evenly. The derivative bound for $g$ follows by Cauchy's estimate on the circle of radius $x/2$ about $x>0$, giving $n!(2/x)^n e^{-c/x}$, and the bound is preserved by products and the integral.

Put

```math
 \begin{aligned}
 \Phi(u,v)&=\theta(u)\theta(v)\theta(v-u),&
 \Psi(u,v)&=-(\partial_u+\partial_v)\Phi(u,v),\\
 \Phi_s(i,j,k)&=\Phi((j-i)/s,(k-i)/s),&
 G(i,j,k)&=\Phi_s(i,j,k) f((i+j+k)/3,\mathbf y).
 \end{aligned}
```

The coordinate dependence on $\mathbf y$ in $G$ is understood. The symmetry of $G$ in its three displayed coordinates is important. Define

<a id="eq-p7"></a>

```math
 P_s(f)=\frac1{2\chi}
 \sum_{\mathbf y}\sum_{i,j,k}' G(i,j,k) \mathfrak c(j-i)
       S_i^1 S_j^2 S_k^2 \prod_{b\ne q}\sigma_{y_b}^{a_b},           \tag{P7}
```

where the three new sites are distinct. They lie within $2s$ of the old current coordinate and stay separated from every old spectator by at least $d-2s$. Expansion over the $O(s^2)$ relative triples, with [(P2)](#eq-p2) for the old coordinates, gives

<a id="eq-p8"></a>

```math
                           \|P_s(f)\|\le C s M .                   \tag{P8}
```

We detail the derivative of [(P7)](#eq-p7), including errors from the spatially varying weight. All constants from derivative bounds in this section can depend on fixed $\rho$. We use the product rule and first let $iL_A$ act just on the new three spins. In all formulas below the remaining factors are the old spectator Pauli matrices, summed with the weight's $\mathbf y$ dependence. No bond of length $\le A$ can touch both a new site and an old spectator.

#### 7.2.1 Terms on two new sites

Before the prefactor $1/(2\chi)$, the coefficient of $S_i^3 S_{i+x}^2$ for $x\ne0$ is

<a id="eq-p9"></a>

```math
 \chi\sum_{\substack{0<|r|\le A\\r\ne x}}h_{|r|}G(i,i+r,i+x)
                    [2\mathfrak c(r)+\mathfrak c(x)-\mathfrak c(x-r)].                         \tag{P9}
```

Indeed $i[S_i\cdot S_j,S_i^1 S_j^2]=\chi(S_i^3-S_j^3)$, and the bond between the two spins of component two commutes with their product. Combining both partners of site $i$ and collecting the negative terms by exchanging the endpoints gives [(P9)](#eq-p9).

We give the norm estimates with $\mathbf y$ still arbitrary. At each fixed choice of relative offsets the square sum over the other slots with $i$ anchored is bounded by the $`|\cdot|_*`$ norm of the relevant old function. Replacing $G(i,i+r,i+x)$ by $G(i,i,i+x)$ costs at most $C |r| M/s$ in that norm by the cutoff derivative, [(P3)](#eq-p3) and the mean value formula. Only $|x|\le2s$ can contribute. Thus the norm error after summing over $r$ in each coefficient and then over the pairs is at most $C M/\sqrt s$. Restoring the terms with $|r|>A$ and $r\ne x$ in the scalar sum costs at most $C\sqrt s e^{-cA}M$. The uncut scalar sum without $\chi$ is exactly $-2x h_{|x|}$. In fact

```math
     h_{|r|}[\mathfrak c(x)-\mathfrak c(x-r)]=-h_{|x|}[\mathfrak c(r)+\mathfrak c(x-r)] .
```

The sum of the two $\mathfrak c$ terms on the right over $r\ne0,x$ is $2x-2\mathfrak c(x)$ by writing $\mathfrak c$ as the sign plus an absolutely summable odd remainder. The $2h_{|r|}\mathfrak c(r)$ terms in [(P9)](#eq-p9) sum to $-2h_{|x|}\mathfrak c(x)$.

Drop $|x|>A$ at exponentially small cost, so $\Phi_s(i,i,i+x)=1$. Replace the remaining $f(i+x/3,\mathbf y)$ by $f(\min(i,i+x),\mathbf y)$, at total norm cost $CM/d$ using [(P3)](#eq-p3) and the exponential moments of $h$. Combining $x>0$ and $x<0$ now gives **exactly** $B(f)$ after the prefactor in [(P7)](#eq-p7). This accounts for the term with no derivative of the weight.

#### 7.2.2 Terms on four new sites

For this calculation we continue to suppress the prefactor in [(P7)](#eq-p7). Write $\Delta G=G(x+r,y,z)-G(x,y,z)$. The bond acting on the third spin contributes

<a id="eq-p10"></a>

```math
          h_r \mathfrak c(z-y)\,\Delta G\, C_{x,x+r}^2 S_y^1 S_z^2 ,           \tag{P10}
```

summed over all $x$, $1\le r\le A$, and $y,z$ with $x,x+r,y,z$ distinct.

For the other two spins combine their orders as $C_{ij}^3$ with $i<j$. Keep $k$ fixed and let $u<v<w$ be the three other output sites. Put $a=v-u$, $b=w-v$, and abbreviate $G(i,j,k)=G_{ij}$ and $`h_l^{[A]}={\bf1}_{l\le A}h_l`$ for $l>0$. As follows by applying $i[S_i\cdot S_j,S_i]=-C_{ij}$ and the opposite sign at $j$, the coefficients of

```math
  (C_{uv}\times S_w)^3 S_k^2,\quad
  (C_{vw}\times S_u)^3 S_k^2,\quad
  (C_{wu}\times S_v)^3 S_k^2
```

are respectively

```math
 \begin{aligned}
  &h_a^{[A]}\big(\mathfrak c(b)G_{vw}-\mathfrak c(a+b)G_{uw}\big),\\
  &h_b^{[A]}\big(\mathfrak c(a)G_{uv}-\mathfrak c(a+b)G_{uw}\big),\\
  &h_{a+b}^{[A]}\big(\mathfrak c(a)G_{uv}+\mathfrak c(b)G_{vw}\big).
 \end{aligned}
```

Subtract the terms obtained by setting every $G$ equal to $G_{uw}$. With all three bonds present this gives zero change, since

```math
 h_a[\mathfrak c(b)-\mathfrak c(a+b)]=h_b[\mathfrak c(a)-\mathfrak c(a+b)]
                      =h_{a+b}[\mathfrak c(a)+\mathfrak c(b)]
```

and the three spin products sum to zero. With missing bonds the cost in norm is $C\sqrt s e^{-cA} M$. Indeed the subtracted coefficients can only fail to cancel for $a+b>A$, where each is bounded in the norm over the old slots by $C h_{a+b}M$. For each $a,b$ there are $O(s)$ possible positions of $k-u$. The remaining three coefficients are

```math
    h_a^{[A]}\mathfrak c(b)\Delta_1,\quad h_b^{[A]}\mathfrak c(a)\Delta_2,\quad
    h_{a+b}^{[A]}[\mathfrak c(a)\Delta_2+\mathfrak c(b)\Delta_1],
 \qquad \Delta_1=G_{vw}-G_{uw},\quad \Delta_2=G_{uv}-G_{uw}.
```

Their differences $\Delta_1,\Delta_2$ are bounded by $C a M/s,C b M/s$ respectively in the norm over the old slots. The third coefficient can therefore be dropped at squared norm cost
$C M^2 s^{-1}\sum_{a,b\ge1}(a+b)^2 h_{a+b}^2$. Likewise replace $\mathfrak c(b),\mathfrak c(a)$ by one in the first two terms, using $\sum_{a,b\ge1}a^2 h_a^2 |\mathfrak c(b)-1|^2<\infty$ and its counterpart. In [(P10)](#eq-p10) replace $\mathfrak c(z-y)$ by $\operatorname{sgn}(z-y)$ at the same order of cost, using $O(s)$ possible $y-x$ for each $r,z-y$.

In the first product set $(x,r,y,z)=(u,a,w,k)$ and in the second $(x,r,y,z)=(v,b,u,k)$. Thus their sum is

<a id="eq-p11"></a>

```math
  h_r \operatorname{sgn}(y-x)\,\Delta G\,(C_{x,x+r}\times S_y)^3 S_z^2 ,
                                                                   \tag{P11}
```

summed over the same positions as [(P10)](#eq-p10) with $y\notin[x,x+r]$. For the leading terms we will impose separations greater than $A$ before removing this restriction.

Put $l=y-x$, $m'=z-x$, $p=(x+y+z)/3$, and $(u',v')=(l/s,m'/s)$. Taylor's formula gives

<a id="eq-p12"></a>

```math
 \Delta G=
       \frac r s \Psi(u',v') f(p,\mathbf y)
           +\frac r3 \Phi(u',v')(\partial_q f)(p,\mathbf y)
           +O_*\big(r^2 M/s^2\big).                            \tag{P12}
```

The symbol $`O_*`$ denotes the norm bound over the old slots with offsets fixed. For the second derivative bound use [(P2)](#eq-p2) and $s\le d$, and for the shift use the real-coordinate supremum in [(P2)](#eq-p2). For each $r$ the difference is supported on $O(s^2)$ pairs of offsets. The squared norm cost after multiplication by $h_r$ and summing over distinct four-site supports is at most $C M^2 s^{-2}\sum_r r^4 h_r^2$.

Inserting the leading terms in [(P10)](#eq-p10), [(P11)](#eq-p11) and expanding the cross product gives the following weights for the new ordered-current expressions before sorting the three centers. For any function $Z$ put

```math
     F_{122}[Z]\,(u,v)=\operatorname{sgn}(u)\,Z(u,v),\qquad
     F_{212}[Z]\,(u,v)=\big(\operatorname{sgn}(v-u)-\operatorname{sgn}(u)\big)Z(u,v).
```

For $(a,b,c)=(1,2,2),(2,1,2)$ the corresponding product is
$J_x^a\sigma_y^b\sigma_z^c$ times the old spectators, with weight

<a id="eq-p13"></a>

```math
 \frac1{8\chi}\left[
     \frac1s F_{abc}[\Psi]\,(u',v')\, f(p,\mathbf y)
       +\frac13 F_{abc}[\Phi]\,(u',v')\,(\partial_q f)(p,\mathbf y)
              \right].                                           \tag{P13}
```

Here both the prefactor in [(P7)](#eq-p7) and the conversion of the two fresh spins to Pauli matrices are included. Formula [(P13)](#eq-p13) is used only where the three centers have mutual distances greater than $A$. Elsewhere we discard the original distinct-site terms with the estimate in [Section 7.3](#sec-7-3) below, avoiding any replacement by products at coincident sites.

#### 7.2.3 Derivatives on the old spectators

For each slot $b\ne q$, fix its position $x$ in $\mathbf y$ and write $f(x)$ temporarily for the dependence on that slot with every other argument held fixed. Applying $iL_A$ to $\sigma_x^{a_b}$ and collecting the two ends of each bond yields a sum of

```math
                       2h_r[f(x+r)-f(x)] C_{x,x+r}^{a_b} .
```

This follows directly by shifting the summation index at one end. Nonzero terms retain the order of the old slots, since the shift is at most $A$. Replace the difference by $r\partial_b f(x)$. The sum of the norm errors over these choices of $b$ is bounded by

```math
          C s\left(\sum_{r\ge1} r^2 h_r\right)
                       \sum_{b\ne q}|\partial_b^2 f|_*
                 \le C s M/d^2\le C M/s .
```

Here $s$ is the square root of the bound on the number of relative triples, and fractional shifts are covered by [(P2)](#eq-p2).

For each $b\ne q$ the resulting product has $J_{y_b}^{a_b}$ in place of the old Pauli matrix at $y_b$. The three new sites $i,j,k$ carry $\sigma_i^1\sigma_j^2\sigma_k^2$ and the remaining old factors are unchanged. Its weight, including all normalization factors, is

<a id="eq-p14"></a>

```math
     \frac1{8\chi}\Phi_s(i,j,k) \mathfrak c(j-i)
               (\partial_b f)((i+j+k)/3,\mathbf y).               \tag{P14}
```

On separated triples we replace $\mathfrak c(j-i)$ by $\operatorname{sgn}(j-i)$. Even on all distinct triples the norm error summed in $b$ is at most $C\sqrt s M/d$, by summability of $|\mathfrak c(n)-\operatorname{sgn}(n)|^2$ and [(P3)](#eq-p3).

<a id="sec-7-3"></a>

### 7.3 Dividing according to the new gaps

We now give the separation cutoff used in [(P13)](#eq-p13) and [(P14)](#eq-p14). For a triple $(x,y,z)$ write

```math
 \begin{aligned}
   \delta&=\min(|x-y|,|x-z|,|y-z|),&
   \mathfrak d&=\max(|x-y|,|x-z|,|y-z|),\\
   \zeta_u&=\prod_{\{i,j\}\subset\{x,y,z\}}
          \left[1-\theta((i-j)/u)\right].
 \end{aligned}
```

The product is over the three coordinate pairs. For $n\ge0$ let $u_n=2^{-n}s$, and use the smooth factors

<a id="eq-p15"></a>

```math
             \lambda_{s,n}=\zeta_{u_n}-\zeta_{2u_n},
                     \qquad u_n\ge H_0.                           \tag{P15}
```

The support lies in $u_n\le\delta\le4u_n$. On the support $\mathfrak d\le2s$ of the leading kernels the sum of these factors equals $`\zeta_{u_*}`$ with $`H_0\le u_*<2H_0`$, by telescoping. Thus any remainder has $\delta\le4H_0$. The restriction $y\notin[x,x+r]$ in [(P11)](#eq-p11) and all distinct-site restrictions are automatic for the retained factors since $A<H_0$.

For precision, multiply the original distinct-site expressions in [(P10)](#eq-p10), [(P11)](#eq-p11) after sign replacement by $`\zeta_{u_*}`$ before Taylor expansion. Apply [(P12)](#eq-p12) to that part with its full remainder bound. The leading terms are supported in $\mathfrak d\le2s$ so the telescoping statement applies to them, even though the original difference can extend to $2s+A$. For the discarded part with factor $`1-\zeta_{u_*}`$ use distinct-site terms with $`|\Delta G|_*\le C r M/s`$. For each $r$ the set $\delta\le4H_0$ on their support has at most $C H_0 s$ pairs of offsets, by intersecting three strips with a square of side $O(s)$ since $r\le A<s$. Thus the norm cost is at most $`C\sqrt{H_0/s}\,M`$ after summing squares with $\sum r^2 h_r^2<\infty$. For [(P14)](#eq-p14) the discarded part costs at most $`C\sqrt{H_0s}\,M/d`$ after summing in $b$ by [(P3)](#eq-p3). This proves that each active node admits a representation

<a id="eq-p16"></a>

```math
          iL_A P_s(f)=B(f)+\sum_{\iota} B(f_{\iota,s})+E_s(f),
 \qquad \|E_s(f)\|\le C\big(\sqrt{H_0/s}+\sqrt s\,e^{-cA}\big)M.      \tag{P16}
```

The children in this formula are exactly [(P13)](#eq-p13) and the sign version of [(P14)](#eq-p14), multiplied by [(P15)](#eq-p15) and split into the six orders of the three new centers. Each order is a smooth piece since the weights vanish near coincidences. Relabel the coordinates in their spatial order. Inserting the three new centers at the old current slot respects every old ordering constraint, since the shift of each from their mean is $\le2s\le d/50$. Thus the resulting number of slots is $m+2$. Each child has exactly one current. All bounds above are independent of $m$, using [(P3)](#eq-p3) for sums over old slots.

<a id="sec-7-4"></a>

### 7.4 A contraction uniform in the number of spins

Choose $K\ge1$ and $0<\epsilon\le1/100$, both fixed independently of $R$. We specify their sizes below. Set

```math
      \lambda=\epsilon\,16^{1-K},\qquad
      s_j=16^j\lambda d\quad(0\le j<K).
```

For every active node and large enough $R$, $s_j\ge\lambda H\gg H_0$. Replace $P_s$ and [(P16)](#eq-p16) by their averages over these $K$ choices, denoting the averaged primitive by $P(f)$. For a given order of the three new centers, term in [(P13)](#eq-p13) or [(P14)](#eq-p14), and integer $n$ in [(P15)](#eq-p15), combine the weights over $j$ **before taking norms**. A missing $n$ for a scale is interpreted as a zero weight. The child scale, common to the combined expression, is

<a id="eq-p17"></a>

```math
                           d_n=2^{-n}\lambda d .                  \tag{P17}
```

The actual new gaps are at least $2^{-n}s_j\ge d_n$ and at least $H_0$ on every nonzero piece. The gaps to the other slots are at least $d-2s_j$. For the child use the norm $N_{\rho d_n}$. The averaged formula gives

<a id="eq-p18"></a>

```math
 \begin{aligned}
 iL_A P(f)&=B(f)+\sum_{\iota}B(f_\iota)+E(f),\\
 \|P(f)\|&\le C d M,\qquad
 \|E(f)\|\le C_{K,\epsilon} R^{-1/8} M .
 \end{aligned} \tag{P18}
```

For the error we used $H\le d\le R$, $H_0=R^{1/4}$ and [(P16)](#eq-p16).

Here are uniform bounds for the weights of the combined children. In any one order, each function on the three new positions multiplying the old $f$ in the first term of [(P13)](#eq-p13), including [(P15)](#eq-p15), has all derivatives of order $p$ bounded by

```math
             s_j^{-1} C^{p+1}(p!)^2(2^{-n}s_j)^{-p}.
```

This follows by the cutoff derivative bounds, Leibniz's rule and the fact that the signs are constant on the order region. For $\Psi$ the extra derivative of $\Phi$ is harmless since $(p+1)^2$ is bounded by a fixed exponential in $p+1$. The corresponding bounds for the other term of [(P13)](#eq-p13) and for [(P14)](#eq-p14) with signs have the same form **without** $s_j^{-1}$. These statements concern only the three-coordinate factors, before multiplying by the old function or its derivative.

For each fixed shifted lattice and with one new center anchored, the support of these derivatives contains at most $C s_j(2^{-n}s_j)$ pairs of offsets, since $\mathfrak d\le2s_j$ and the minimum distance is at most $4\cdot2^{-n}s_j$. Both lengths are at least one. Therefore the preceding derivative bounds, in $`|\cdot|_*`$, gain a factor at most $`C\,2^{-n/2}s_j`$. For the first term of [(P13)](#eq-p13), there is also the restriction $s_j\le\mathfrak d\le2s_j$ coming from $\Psi$. These supports are disjoint as $j$ varies, including on any one shifted lattice. Thus the $`|\cdot|_*`$ bound for each derivative of the averaged three-coordinate factor is at most

```math
        C^{p+1}(p!)^2 d_n^{-p}\,2^{-n/2}K^{-1/2}
```

by summing squares. For the other terms use the triangle inequality and $s_j\le\epsilon d$ to get the bound

```math
        C^{p+1}(p!)^2 d_n^{-p}\,2^{-n/2}\epsilon d .
```

The constants in these bounds are independent of $K,\epsilon,n,m$. There are only $3^p$ choices of ordered derivatives of the three-coordinate factors. Fix $\rho>0$ sufficiently small that the series [(P2)](#eq-p2) with $\sigma=\rho d_n$ converges geometrically after these bounds, uniformly in all parameters.

The old function is evaluated at the same arithmetic mean on every scale, so it factors out of the average. Apply [(P4)](#eq-p4) at $\rho d_n\le\rho d/2$. The first term of [(P13)](#eq-p13) uses $N_{\rho d_n}(f)\le M$. For the other terms use [(P3)](#eq-p3), including the derivative in the old current slot and the sum over all spectator derivatives. We conclude that for a fixed $n$, summing over all new orders and all component and slot choices,

<a id="eq-p19"></a>

```math
              \sum_{\iota\,:\,d_\iota=d_n}N_{\rho d_n}(f_\iota)
                   \le C_0 (K^{-1/2}+\epsilon)\,2^{-n/2} M .       \tag{P19}
```

The constant $C_0$ may depend on the chosen $\rho$ and is independent of $K,\epsilon,n,m,J,\kappa$. Indeed the new weights contain only the cutoff and signs, with the exchange coefficients absorbed into the current slot. In particular the number of spectator slots does not enter this estimate.

Choose $K$ large and $\epsilon$ small so that

```math
           C_0(K^{-1/2}+\epsilon)
                    \sum_{n\ge0} 2^{-n/2}<1/4 .
```

Now $\lambda>0$ is fixed. By continuity there exists $0<\beta<1/4$ such that

```math
      C_0(K^{-1/2}+\epsilon)\lambda^{-\beta}
                    \sum_{n\ge0}2^{-n(1/2-\beta)}\le1/2 .
```

Equations [(P17)](#eq-p17) and [(P19)](#eq-p19) give the contraction

<a id="eq-p20"></a>

```math
          \sum_\iota (d/d_\iota)^\beta N_{\rho d_\iota}(f_\iota)
                                     \le M/2 .                    \tag{P20}
```

<a id="sec-7-5"></a>

### 7.5 Iterating the replacement

Start at $d=R$ with $m=1$, $f=1$ and current component $a$, so $M=1$ and $B(f)=\sum_x J_x^a$. Iterate [(P18)](#eq-p18) on every node with $d\ge H$. There are finitely many children per node by [(P15)](#eq-p15), and every child has $d_\iota\le\lambda d$, so the depth is $O(\log R)$. Actual spacings remain at least $H_0$ and each node has $O(1+\log R)$ slots. All weights are compactly supported in relative coordinates by induction since the new triple has bounded diameter and its mean is an old coordinate.

By [(P20)](#eq-p20) the sum of $(R/d)^\beta N_{\rho d}(f)$ over **all** nodes of generation $h$ is at most $2^{-h}$. In particular the sum of the unweighted norms $M$ over the tree is at most two, and the sum over terminal nodes is at most $2(H/R)^\beta$. This estimates the full branching sum without a bound on the number of paths.

Solve [(P18)](#eq-p18) for $B(f)$ at each node and substitute recursively. Sum the primitives with the resulting alternating signs into $P_R^{\rm tot}$. By [(P6)](#eq-p6), [(P18)](#eq-p18) and the preceding tree sums,

<a id="eq-p21"></a>

```math
 \|P_R^{\rm tot}\|\le C R,\qquad
 \left\|\sum_x J_x^a-iL_A P_R^{\rm tot}\right\|
                       \le C(R^{-1/8}+R^{-\beta/2}).               \tag{P21}
```

Every term of the primitive has $O(1+\log R)$ occupied sites. Hence [(P5)](#eq-p5) allows $L_A$ to be replaced by $L$ at an extra cost $C (1+\log R)R e^{-cA}$. The full $\mathcal J^a$ differs from the truncated vector by $O(e^{-cA})$ by orthogonality of the distance components. With $\eta=\beta/2<1/8$ this proves for all sufficiently large $R$

<a id="eq-p22"></a>

```math
              \|P_R^{\rm tot}\|\le C R,\qquad
              \|\mathcal J^a-iL P_R^{\rm tot}\|\le C R^{-\eta}.   \tag{P22}
```

The primitive for each $R$ is in the finite-word core. Integrating its derivative and using unitarity therefore gives

```math
        \left\|\int_0^t e^{iuL}\mathcal J^a\,du\right\|
                             \le C(R+t R^{-\eta}).
```

Taking $R=t^{1/(1+\eta)}$ proves [(P1)](#eq-p1) with $\gamma=\eta/(1+\eta)>0$. A constant covers bounded times. This gives a subballistic power upper bound for each sharp time and, in particular, excludes a zero-frequency atom. It does not identify a sharp exponent.

<a id="sec-8"></a>

## 8. The inverse-square limit

Use $J=1$ and the standard spin-half normalization. At $\kappa=0$ the current kernel and the level-one kernel with nearest-pair coefficient one both equal $1/r$, which is square summable. The current at this endpoint is [the conserved rapidity operator](https://arxiv.org/pdf/2407.08727#page=3), up to conventions. With one ordered orientation $i<j$ its squared norm per site in the tracial state is $\pi^2/48$.

For every fixed positive $\kappa$ the Yangian kernel with the same normalization has a constant tail $\tanh\kappa$. The corresponding finite-chain charge has a quadratic leading variance, and its ordered spin area is preserved at Euler scale. [The velocity argument](#sec-3) uses that tail to eliminate a spin Drude atom. This concerns the realization of the symmetry, without inferring a change of abstract symmetry algebra or postulating a gas of independent thermal quasiparticles.

Nevertheless, with $C_\kappa(t)=(\mathcal J,\alpha_t\mathcal J)$, the uniform estimate of [Section 4.6 of the lower bound](#sec-4-6) gives

```math
 \sup_{0\le t\le T}\left|C_\kappa(t)-\frac{\pi^2}{48}\right|
                    \le C(\kappa+\kappa^2 T),\qquad 0<\kappa\le1 .
```

Indeed the equal-time discrepancy $\frac18\sum_r(r^{-2}-r^2 h_r^2)$ is $O(\kappa)$ by splitting at $1/\kappa$ and using $1-r^2 h_r\le C(\kappa r)^2$ below the split. Since $`M_2(t)=2\int_0^t (t-u)C_\kappa(u)\,du`$, the same bound applies to the discrepancy of $M_2(t)/t^2$ from $\pi^2/48$ uniformly for $0<t\le T$. Thus the almost ballistic window is quantified without interchanging limits. For instance the two iterated limits of $M_2(t)/t^2$ as $t\to\infty$ and $\kappa\downarrow0$ are zero when time goes first and $\pi^2/48$ when the range parameter goes first.

<a id="sec-8-1"></a>

### 8.1 Instantaneous current variance

Here we quantify the time scale obtained by applying the [instantaneous-variance estimate](https://arxiv.org/pdf/2503.15756#page=2) to the bare current in this model.

Use $J=1$ and $S=\sigma/2$. For $i<j<k$ let $a=j-i$, $b=k-j$, $c=a+b$, $h_a=\sinh^2\kappa/\sinh^2(\kappa a)$ and $f_a=a h_a$. Set $T_i=S_i^z(\mathbf S_j\cdot\mathbf S_k)$ with the two cyclic variants. For the uniform spin current $\mathcal J$ in the per-site Hilbert space, the same-bond commutator telescopes. The coefficient of $T_i-T_j$ in $i[H,\mathcal J]$ is

```math
 \mathfrak b(a,b)=h_a(f_c-f_b)+h_c(f_a+f_b)
       =(2a+b)h_ch_a+b h_ch_b-b h_a h_b,
```

and that of $T_j-T_k$ is $\mathfrak b(b,a)$. The Gram matrix of these two differences has diagonal entries $1/16$ and off-diagonal entries $-1/32$, by orthogonality of Pauli strings. Distinct pairs of spacings are orthogonal. Therefore

```math
 \|[H,\mathcal J]\|^2
 =\frac{1}{16}\sum_{a,b\ge1}\left(2 \mathfrak b(a,b)^2-\mathfrak b(a,b)\mathfrak b(b,a)\right).
```

With $u=\kappa a$, $v=\kappa b$, $w=u+v$, the addition formula for $\sinh$ gives

```math
 \mathfrak b(a,b)=\frac{2\sinh^4\kappa}{\kappa}
 \frac{u\sinh v-v\sinh u\cosh w}{\sinh^2u\,\sinh v\,\sinh^2 w}.
```

For $w\le1$ the numerator of the fraction is $O(uv w^2)$. For $w\ge1$ bound its terms separately, using $u/\sinh^2u\le1/u$, $v/\sinh v\le1$ and $\cosh w/\sinh^2 w\lesssim e^{-w}$. Thus uniformly for $0<\kappa\le1$,

```math
 |\mathfrak b(a,b)|\lesssim \frac{\kappa^2}{a}e^{-\kappa(a+b)}.
```

At fixed $a$ and $\kappa b\to x>0$, one has $\kappa^{-2}\mathfrak b(a,b)\to 2(1-x\coth x)/(a\sinh^2x)$. Use dominated convergence on $\mathbb N\times(0,\infty)$ with $b=\lceil x/\kappa\rceil$. The mixed term in the squared norm costs $O(\kappa^4\log^2(1/\kappa))$ as $\kappa\downarrow0$. This proves

```math
 \|[H,\mathcal J]\|^2\sim
 \frac{\zeta(2)}{2}\,\kappa^3
 \int_0^\infty \frac{(x\coth x-1)^2}{\sinh^4 x}\,dx,
 \qquad
 \|\mathcal J\|^2\longrightarrow\frac{\zeta(2)}8 .
```

The integral equals $1/3-\pi^2/45$. Indeed set $Q=\operatorname{csch}^4x$ and $`F(z)=\int_0^\infty x^{z-1}Q(x)\,dx`$. Expansion in powers of $e^{-2x}$ for $\Re z>4$ gives

```math
 F(z)=\frac{8\Gamma(z)}{3\cdot 2^z}\left(\zeta(z-3)-\zeta(z-1)\right).
```

Use $Q''=16Q+20Q\operatorname{csch}^2x$ and $Q'=-4Q\coth x$. For $\Re s>3$, integration by parts gives

```math
 \int_0^\infty x^s (x\coth x-1)^2 Q(x)\,dx
 =\left(1-\frac{s+1}{2}+\frac{(s+1)(s+2)}{20}\right)F(s+1)+\frac{F(s+3)}5.
```

The left side is analytic for $\Re s>-1$. Evaluate the continued identity at zero using $F(1)=2/3$ and $F(3)=-1/3-\pi^2/9$.

The direct estimate $`\|\mathcal J(t)-\mathcal J\|\le |t|\|[H,\mathcal J]\|`$ therefore guarantees a window of order $\kappa^{-3/2}$. [The truncated Yangian estimate](#sec-4) gives a longer guaranteed interval of order $\kappa^{-2}$. For the matching upper bound on the first fixed fractional loss of current memory see [the threshold theorem](#sec-9). The [onset calculation](#sec-18) identifies the asymptotic loss before that scale.

<a id="sec-9"></a>

## 9. A crossover scale uniform in the interaction range

Use $J=1$, $S=\sigma/2$ and the infinite-temperature trace per site. Write $L=L(0)$ and take one component of the uniform current $\mathcal J$. Define

```math
 \xi=\min(1,\kappa),\qquad \Theta_\kappa=\xi^{-2},\qquad
 V_\kappa=\|\mathcal J\|^2,\qquad
 C_\kappa(t)=(\mathcal J,e^{itL}\mathcal J),\qquad
 w(t)=\left\|\int_0^t e^{iuL}\mathcal J\,du\right\|.
```

Here $1/8\le V_\kappa=\sum_{r\ge1}r^2h_r^2/8\le\pi^2/48$ because $h_1=1$ and $h_r\le r^{-2}$. For absolute $C<\infty$ and $\gamma>0$ we have, simultaneously for all $\kappa>0$ and $t>0$,

<a id="eq-r1"></a>

```math
 \frac{w(t)}{t}\le C(1+t/\Theta_\kappa)^{-\gamma},\qquad
 0\le V_\kappa-C_\kappa(t)\le C\min(1,t/\Theta_\kappa).
 \tag{R1}
```

The first estimate concerns a time integral. The second gives a short-time bound directly on the correlation. Together they determine the order of the first crossing of every fixed fractional threshold and the order of every fixed interior quantile of the absolute current frequency.

<a id="sec-9-1"></a>

### 9.1 Choice of scales in the iterative proof

We use the notation and local identities of [the power estimate](#sec-7), including [(P2)](#eq-p2)–[(P22)](#eq-p22). The shift variable in [(P2)](#eq-p2) is $\boldsymbol\delta$. Take a dimensionless $X$ above a sufficiently large absolute constant and set

<a id="eq-r2"></a>

```math
 R=\Theta_\kappa X,\qquad H=\Theta_\kappa X^{1/2},\qquad H_0=\Theta_\kappa X^{1/4},\qquad
 A=\lfloor \Theta_\kappa X^{1/8}\rfloor .
 \tag{R2}
```

Keep $s_j=16^j\lambda d$ and $d_n=2^{-n}\lambda d$ unchanged. The constants $\rho,K,\epsilon,\lambda,\beta$ of [(P17)](#eq-p17)–[(P20)](#eq-p20) can be chosen once. Indeed the only coefficients propagated to children in [(P13)](#eq-p13)–[(P15)](#eq-p15) are functions of the fixed cutoffs, signs, component labels and $\chi=1/4$. The truncated current including $h_r$ remains a single slot. The product and derivative inequalities [(P3)](#eq-p3)–[(P4)](#eq-p4) have no Hamiltonian dependence. Thus one can choose the same contraction before bounding the local errors. Enlarge the absolute lower threshold on $X$ so $A<H_0/10$ and $\lambda H\ge 10H_0$. Each local scale $s$ then satisfies $\Theta_\kappa\le s\le d/100$.

We record uniform bounds that will control the errors. For $r\ge1$,

<a id="eq-r3"></a>

```math
 h_r\le C r^{-2}e^{-\xi r},\qquad
 |\mathfrak c(\pm r)\mp1|\le(\xi r)^{-1}.
 \tag{R3}
```

For $\kappa\le1$ use boundedness of $e^u(u/\sinh u)^2$ on $u\ge0$. For $\kappa\ge1$ use $h_r\le C e^{-2\kappa(r-1)}$. The second estimate follows from $\coth u-1=2/(e^{2u}-1)$. In particular

<a id="eq-r4"></a>

```math
 \begin{aligned}
 \sum r h_r&\le C\log(2/\xi),&
 \sum r^2h_r&\le C/\xi,&
 \sum r^2h_r^2&\le C,\\
 \sum r^3h_r^2&\le C\log(2/\xi),&
 \sum r^4h_r^2&\le C/\xi,&
 \sum |\mathfrak c(r)-1|^2&\le C\Theta_\kappa .
 \end{aligned}
 \tag{R4}
```

All sums here run over positive integers. A fixed polynomial in $X$ and $\xi^{-1}$ times $e^{-c\xi A}$ is $O_N(X^{-N})$ for every fixed $N$, uniformly in $\kappa$, since $\xi A\ge X^{1/8}/(2\xi)$. In particular the discarded-bond estimate [(P5)](#eq-p5) holds with $C(m+1)e^{-c\xi A}$ in place of $C(m+1)e^{-cA}$. By [(R4)](#eq-r4) the current-slot estimate [(P6)](#eq-p6) is uniform.

<a id="sec-9-2"></a>

### 9.2 Uniform local remainder

At an active node let $M=N_{\rho d}(f)$. The estimates we need in place of [(P8)](#eq-p8) and [(P16)](#eq-p16) are

<a id="eq-r5"></a>

```math
 \|P_s(f)\|\le CsM,\qquad
 \|E_s(f)\|\le C\sqrt{H_0/s}\,M .
 \tag{R5}
```

All bounds below use the ordered-word multiplicities in [(P6)](#eq-p6) and the shifted lattice norms in [(P2)](#eq-p2). For fixed relative offsets of the inserted sites the arithmetic mean is fixed after one of these sites is anchored. Taking the square sum over the old slots therefore costs at most the shifted norm of the old weight or its indicated derivative. The offset counts below are in addition to that square sum.

**Primitive.** For each offset $j-i$ in [(P7)](#eq-p7) there are $O(s)$ choices of $k-i$. The squared sum of $\mathfrak c(j-i)$ over $0<|j-i|\le 2s$ is at most $C(s+\Theta_\kappa)$. This gives $`C\sqrt{s(s+\Theta_\kappa)}\,M\le CsM`$. We will use this same estimate with derivatives of $f$.

**Two-site contraction.** In [(P9)](#eq-p9) the error of replacing the weight at $i+r$ by that at $i$ is at most $C|r|M/s$ in the norm over the old slots. Put $l_r=|r|h_{|r|}$ for $r\ne0$ and $l_0=0$. For each nonzero $x$,

```math
 \sum_{r\ne0,x}l_r\big(2|\mathfrak c(r)|+|\mathfrak c(x-r)|\big)
   \le C\left(\log(2/\xi)+\xi^{-1}\|l\|_2
               \left(\sum_{r\ne0}r^{-2}\right)^{1/2}\right)
   \le C/\xi .
```

This uses Cauchy-Schwarz also for the translated sequence $1/|x-r|$, omitting its singular point. The term $|\mathfrak c(x)|\sum_r l_r$ has $\ell^2$ norm over $0<|x|\le2s$ at most $C\log(2/\xi)\sqrt{s+\Theta_\kappa}\le C\sqrt s/\xi$. The whole replacement thus costs at most $CM/(\xi\sqrt s)$. Restoring the omitted $|r|>A$ in the scalar sum costs at most $`C\sqrt s\,\xi^{-1}e^{-c\xi A}M`$. After the exact scalar identity in [(P9)](#eq-p9), dropping $|x|>A$ costs at most $Ce^{-c\xi A}M$ by [(R3)](#eq-r3). For the remaining $x$ the cutoff is one. The shift from $i+x/3$ to $\min(i,i+x)$ has size at most $|x|$, for either sign of $x$. Its norm cost, including the factor $|x|h_{|x|}$, is bounded by

```math
 C\,\frac M d \sum_{x\ge1} x^2 h_x \le \frac{CM}{\xi d}
```

by [(P3)](#eq-p3). This recovers the same current coefficient as in [(P16)](#eq-p16).

**Four-site contraction.** In the subtraction preceding [(P11)](#eq-p11) the noncancelling triples have $c=a+b>A$. Each scalar coefficient is bounded by $C h_c(|\mathfrak c(a)|+|\mathfrak c(b)|)$ by the hyperbolic identity there. The squared sum over $a,b$ is at most $C\xi^{-2}\sum_{c>A} c h_c^2\le C\xi^{-2}e^{-2\xi A}$. The extra site costs $O(s)$ choices in the squared norm. For the omitted third difference coefficient use

```math
 \begin{aligned}
 &\sum_{a,b\ge1} h_{a+b}^2
       \big(b|\mathfrak c(a)|+a|\mathfrak c(b)|\big)^2\\
 &\hspace{15mm}\le C\sum_{c\ge2} c^2 h_c^2(c+\Theta_\kappa)\le C\Theta_\kappa .
 \end{aligned}
```

Indeed $\sum_{a<c}|\mathfrak c(a)|^2\le C(c+\Theta_\kappa)$ and [(R4)](#eq-r4) applies. The difference bounds $CaM/s,CbM/s$ and the $O(s)$ choices of the extra site yield norm cost $CM/(\xi\sqrt s)$. For each of the two retained difference coefficients the replacement of $\mathfrak c$ by a sign costs the same, since

```math
 \sum_{a,b\ge1}a^2h_a^2 |\mathfrak c(b)-1|^2\le C\Theta_\kappa.
```

For [(P10)](#eq-p10) sum first at fixed $r$ and $z-y$, with $O(s)$ choices of $y-x$, and use [(R4)](#eq-r4) on the two remaining offsets. This gives the same estimate.

After these replacements, the Taylor remainder in [(P12)](#eq-p12) costs at most

```math
 \frac{CM}{s}\left(\sum_{r\ge1}r^4 h_r^2\right)^{1/2}
       \le \frac{CM}{s\sqrt\xi}.
```

In this estimate one uses the full $O(s^2)$ offset count, including the region where the shifted cutoff alone is nonzero. Equivalently, first multiply the actual differences by $`\zeta_{u_*}`$ of [(P15)](#eq-p15), charge the discarded near-coincidence strips using $CrM/s$, and perform Taylor expansion on the retained differences. The telescoping of [(P15)](#eq-p15) is needed only for the leading kernels supported on $\mathfrak d\le2s$. As in [(P16)](#eq-p16), the discarded strips cost $`C\sqrt{H_0/s}\,M`$ by $\sum r^2h_r^2\le C$.

**Old spectators.** The second-order error of the shift of an old slot, summed over all such slots before [(P14)](#eq-p14), is at most

```math
 Cs\sum_{r\ge1}r^2 h_r\sum_{b\ne q}|\partial_b^2 f|_*
       \le \frac{CsM}{\xi d^2}.
```

Here $Cs$ comes from the primitive estimate, which already includes the full $\mathfrak c$ factor. In [(P14)](#eq-p14) replace $\mathfrak c(j-i)$ by its sign on all distinct triples before discarding any strips. By [(R4)](#eq-r4) the cost is at most $`C\sqrt{s\Theta_\kappa}\,M/d`$, using [(P3)](#eq-p3) to sum the spectator derivatives. The remaining near-coincidence loss is $`C\sqrt{H_0s}\,M/d`$ as before.

Since $s\le d$, $s\ge \Theta_\kappa$ and $H_0\ge \Theta_\kappa$, all of these errors are bounded by the second estimate in [(R5)](#eq-r5). The exponentially small terms are absorbed uniformly using $s\le \Theta_\kappa X$ and $\sqrt{H_0/s}\ge X^{-3/8}$. In particular no factor depending on the number of old slots occurs in [(R5)](#eq-r5).

<a id="sec-9-3"></a>

### 9.3 Iteration and time integration

In [(P18)](#eq-p18) the averaged error is now bounded by $CX^{-1/8}M$ since $s_j\ge\lambda H$. The contraction [(P20)](#eq-p20) is unchanged. The ratio $H/R=X^{-1/2}$ bounds the sum of terminal norms by $2X^{-\beta/2}$. The maximum number of occupied sites is $O(1+\log X)$, since an active path multiplies the scale by at most $\lambda$ at each generation. Summing the primitives and restoring all bonds as in [(P21)](#eq-p21)–[(P22)](#eq-p22) gives

<a id="eq-r6"></a>

```math
 \|P_R^{\rm tot}\|\le C\Theta_\kappa X,\qquad
 \|\mathcal J-iL P_R^{\rm tot}\|\le C X^{-\eta},
 \qquad \eta=\beta/2<1/8 .
 \tag{R6}
```

In particular the cost of restoring $L$ is at most $C(1+\log X)\Theta_\kappa X e^{-c\xi A}$, which is absorbed as above. Hence $w(t)\le C(\Theta_\kappa X+t X^{-\eta})$. Taking $X=(t/\Theta_\kappa)^{1/(1+\eta)}$ when it exceeds the fixed lower threshold gives the first part of [(R1)](#eq-r1) with $\gamma=\eta/(1+\eta)$. Otherwise $w(t)\le t\sqrt{V_\kappa}$ suffices after increasing the absolute constant.

<a id="sec-9-4"></a>

### 9.4 Time thresholds and frequency quantiles

The [instantaneous current variance calculation](#sec-8) gives $`\|L\mathcal J\|^2\le C\kappa^3`$ for $0<\kappa\le1$. This upper estimate alone follows by squaring its coefficient bound $C\kappa^2 e^{-\kappa(a+b)}/a$ and summing. For $\kappa\ge1$, the two-occupied-site sector bound and $\sum_r h_r\le C$ give $`\|L\mathcal J\|\le C`$. The correlation is real and even by traciality. Thus

```math
 0\le V_\kappa-C_\kappa(t)
  =\tfrac12\|(e^{itL}-1)\mathcal J\|^2
  \le \tfrac12 t^2\|L\mathcal J\|^2\le Ct/\Theta_\kappa
 \quad(0\le t\le 1/\xi).
```

For $\kappa\le1$ and $t\ge1/\kappa$, [Section 4.6 of the lower bound](#sec-4-6) gives $C(\kappa+\kappa^2t)\le 2Ct/\Theta_\kappa$ as an upper bound on the difference. Together with $|C_\kappa(t)|\le V_\kappa$ this proves the second part of [(R1)](#eq-r1).

Put $F_\kappa(t)=w(t)^2/t^2$, extended by $F_\kappa(0)=V_\kappa$. This is the signed second spin moment divided by $t^2$ in the conventions of the lower bound. Its time-average representation is

```math
 F_\kappa(t)=\frac{2}{t^2}\int_0^t(t-u)C_\kappa(u)\,du .
```

For any fixed $0<\theta<1$ the following three times lie between $c_\theta \Theta_\kappa$ and $C_\theta \Theta_\kappa$, with positive constants depending only on $\theta$,

<a id="eq-r7"></a>

```math
 \inf\{t>0:C_\kappa(t)\le\theta V_\kappa\},\qquad
 \inf\{t>0:F_\kappa(t)\le\theta V_\kappa\},\qquad
 \sup\{t>0:F_\kappa(t)>\theta V_\kappa\}.
 \tag{R7}
```

Indeed both functions exceed the threshold on $[0,c_\theta \Theta_\kappa]$ by [(R1)](#eq-r1), while $F_\kappa(t)<\theta V_\kappa$ for all $t\ge C_\theta \Theta_\kappa$. By the positive triangular averaging kernel, $C_\kappa$ must have crossed by $C_\theta \Theta_\kappa$ as well. This permits later revivals of $C_\kappa$.

Let $\mu_\kappa$ be the current spectral measure for $L$ with total mass $V_\kappa$. For all $\Omega>0$ we have

<a id="eq-r8"></a>

```math
 \mu_\kappa([-\Omega,\Omega])\le C(\Omega \Theta_\kappa)^{2\gamma},
 \qquad
 \mu_\kappa(\{|\omega|\ge\Omega\})\le \frac{C}{\Omega \Theta_\kappa}.
 \tag{R8}
```

In fact $`F_\kappa(t)=\int\operatorname{sinc}^2(\omega t/2)\,d\mu_\kappa(\omega)`$, with $\operatorname{sinc} x=\sin(x)/x$ defined by continuity. Take $t=1/\Omega$ to lower bound this kernel by a positive constant on the central interval and apply [(R1)](#eq-r1). Take $t=4/\Omega$ to upper bound the kernel by $1/4$ outside the interval and use $0\le V_\kappa-F_\kappa(t)\le Ct/\Theta_\kappa$. It follows that for every fixed $0<\theta<1$,

```math
  c_\theta \Theta_\kappa^{-1}\le
  \inf\{\Omega>0:\mu_\kappa([-\Omega,\Omega])\ge\theta V_\kappa\}
  \le C_\theta \Theta_\kappa^{-1}.
```

<a id="sec-9-5"></a>

### 9.5 A matching spectral tail and the initial loss of current memory

There are absolute constants $c_0,c_1>0$ such that

<a id="eq-r9"></a>

```math
 \begin{aligned}
 \mu_\kappa(\{|\omega|>\Omega\})&\asymp
        \min\{1,1/(\Theta_\kappa\Omega)\}
           &&(0<\Omega\le c_0\xi),\\
 V_\kappa-C_\kappa(t)&\asymp \min\{\xi^3 t^2,t/\Theta_\kappa\}
           &&(0<t\le c_1\Theta_\kappa),\\
 V_\kappa-F_\kappa(t)&\asymp \min\{\xi^3 t^2,t/\Theta_\kappa,1\}
           &&(t>0).
 \end{aligned}
 \tag{R9}
```

All comparison constants are absolute. This section uses the high-frequency upper bound of [(R8)](#eq-r8), which follows from the short-time estimate alone. It needs only one cubic primitive and is independent of the recursive contraction.

**A single probe.** Use [(P7)](#eq-p7) with $f=1$, no old spectators and the full Hamiltonian. Denote the primitive by $P_s$. It is a finite-word vector at every fixed $s$. For all $s\ge1/\xi$,

<a id="eq-r10"></a>

```math
 \|P_s\|^2\le Cs(s+\Theta_\kappa),\qquad
 \|L P_s\|^2\le C(1+\Theta_\kappa/s),\qquad
 \left|(\mathcal J,iLP_s)-V_\kappa\right|\le \frac{C}{\xi s}.
 \tag{R10}
```

Here $s$ can be much smaller than $\Theta_\kappa$. The first bound is the primitive count of [Section 9.2](#sec-9-2) before using $s\ge \Theta_\kappa$. To justify the commutator calculation one may take the bond truncation to infinity at fixed $\kappa,s$, by [(P5)](#eq-p5). The identities for each fixed output support then involve all bonds. In particular the three-term cancellation preceding [(P11)](#eq-p11) is exact.

Write the two-site part of $iLP_s$ as $\mathcal J+E_2$. By [(P9)](#eq-p9) with $G=\Phi_s$, only $|x|\le 2s$ occurs. Replacing $\Phi_s(i,i+r,i+x)$ by $\Phi_s(i,i,i+x)$ gives a norm error at most

```math
 \frac C s\left(\frac{\sqrt s}{\xi}
              +\log(2/\xi)\sqrt{s+\Theta_\kappa}\right)
 \le \frac C{\xi\sqrt s}.
```

The first bound follows from the sums with $l_r$ in [Section 9.2](#sec-9-2), with no bond cutoff. For the second use $\log(2/\xi)\le C\sqrt s$ and $\log(2/\xi)\le C/\xi$. By the scalar identity the replaced expression agrees with $\mathcal J$ for $|x|\le s$, and its difference outside this region has norm bounded by $C(\sum_{x>s}x^2h_x^2)^{1/2}\le C/\sqrt s$. Thus $`\|E_2\|\le C/(\xi\sqrt s)`$.

For the overlap, the part of $\mathcal J$ with distances above $s/4$ has norm at most $C/\sqrt s$, so it pairs with $E_2$ at cost $C/(\xi s)$. For $0<|x|\le s/4$ the original cutoff equals one whenever $|r|\le s/2$. For $|r|>s/2$ we have $|x-r|>s/4$, so both $|\mathfrak c(r)|$ and $|\mathfrak c(x-r)|$ are bounded by an absolute constant. By [(P9)](#eq-p9) the coefficient error at such $x$ is bounded by

```math
 C(1+|\mathfrak c(x)|)\sum_{r>s/2}h_r\le \frac C s(1+|\mathfrak c(x)|).
```

Pairing this error with $\mathcal J$ costs at most $C/(\xi s)$ by $\sum_{x\ge1}xh_x(1+|\mathfrak c(x)|)\le C/\xi$. The four-site part is orthogonal to the current. This proves the last bound in [(R10)](#eq-r10).

For the four-site norm, keep the actual differences and the full $\mathfrak c$ factors in [(P10)](#eq-p10) and in the three coefficients just before [(P11)](#eq-p11). In [(P10)](#eq-p10), $|\Delta G|\le Cr/s$ for every $r$. For each fixed $r$ and $z-y$ the two support regions are centered at $x$ and $x+r$. Thus there are $O(s)$ choices of $y-x$ in their union even when $r\gg s$, and $|z-y|\le2s$. The squared norm costs at most

```math
 C s^{-2}\sum_{r\ge1}r^2h_r^2\cdot s\sum_{0<|b|\le2s}|\mathfrak c(b)|^2
             \le C(1+\Theta_\kappa/s).
```

For the first difference coefficient $h_a \mathfrak c(b)\Delta_1$, nonzero terms require $b\le2s$ and $|k-w|\le2s$ in the notation $u<v<w$ of [(P11)](#eq-p11). Since $|\Delta_1|\le Ca/s$, this gives the same bound. For $h_b \mathfrak c(a)\Delta_2$ use $a\le2s$, $|k-u|\le2s$ and $|\Delta_2|\le Cb/s$. For the third coefficient use the sum with $h_{a+b}^2$ in [Section 9.2](#sec-9-2), with $O(s)$ possible extra sites for each $a,b$. Its squared norm is at most $C\Theta_\kappa/s$. In all these counts, assigning the four sites of an output word to the four roles has bounded multiplicity. This completes [(R10)](#eq-r10).

**Low-frequency subtraction.** Choose an absolute $B\ge1$ large enough that $(\mathcal J,iLP_s)$ has modulus at least $1/16$ for every $s\ge B/\xi$, by [(R10)](#eq-r10). Use the nonempty interval

```math
                        B/\xi\le s\le B\Theta_\kappa .
```

Let $E_{\le y}$ denote the spectral projection of $L$ onto $[-y,y]$. By the second inequality in [(R8)](#eq-r8),

```math
 \|E_{\le y} L\mathcal J\|^2
 \le \int_0^y 2u\,\mu_\kappa(\{|\omega|>u\})\,du\le Cy/\Theta_\kappa .
```

For $y=\alpha/s$ the overlap with the low-frequency part of $\mathcal J$ is bounded by

```math
 |(E_{\le y}\mathcal J,iLP_s)|
 \le \|E_{\le y}L\mathcal J\|\,\|P_s\|
 \le C\sqrt{\alpha(1+s/\Theta_\kappa)}\le C\sqrt{\alpha(1+B)} .
```

Fix $0<\alpha<1$ small enough for this to be at most $1/32$. The remaining overlap and Cauchy-Schwarz imply

```math
 \mu_\kappa(\{|\omega|>\alpha/s\})
       \ge \frac{1}{32^2\|LP_s\|^2}\ge c\frac{s}{s+\Theta_\kappa}.
```

Take $s=\alpha/\Omega$ for $\alpha/(B\Theta_\kappa)\le\Omega\le\alpha\xi/B$. For smaller $\Omega$ use monotonicity and $s=B\Theta_\kappa$. This proves the first assertion in [(R9)](#eq-r9) with $c_0=\alpha/B$, using [(R8)](#eq-r8) and bounded total mass for the other direction.

**A frequency band.** Let $`c_*>0`$ be the lower comparison constant in the first line of [(R9)](#eq-r9) and $`C_*`$ the upper constant in the second inequality of [(R8)](#eq-r8). Choose

```math
 0<c_1\le\min(1,c_* /(2C_*)),\qquad
 0<b<\min(1,c_0 c_1,c_* /(2C_*)),\qquad t_0=b/(c_0\xi).
```

Then $t_0\le c_1 \Theta_\kappa$. For $t_0\le t\le c_1\Theta_\kappa$ the band $b/t<|\omega|<1/t$ has mass at least

```math
 c_*\min(1,t/(b\Theta_\kappa))-C_*t/\Theta_\kappa\ \ge\ (c_*/2)t/\Theta_\kappa .
```

For $t\le b\Theta_\kappa$ this follows from the choice of $b$, and for $t\ge b\Theta_\kappa$ from the choice of $c_1$. On this band $1-\cos(\omega t)\ge 1-\cos b$. For $0<t<t_0$ use instead the band at $t_0$, of mass at least $`(c_*/2)t_0/\Theta_\kappa`$. There $1-\cos(\omega t)\ge c b^2(t/t_0)^2$, giving a lower bound of order $t^2/(\Theta_\kappa t_0)\asymp\xi^3t^2$. The upper bounds were proved in [Section 9.4](#sec-9-4). This proves the second line of [(R9)](#eq-r9).

For $t\le c_1\Theta_\kappa$ the same comparison holds for $V_\kappa-F_\kappa(t)$ by the triangular average, restricting to $t/4\le u\le t/2$ for the lower bound. For $t\ge c_1\Theta_\kappa$ the set $|\omega|>c_0/\Theta_\kappa$ has mass bounded below by an absolute constant by the first line of [(R9)](#eq-r9). On this set $1-\operatorname{sinc}^2(\omega t/2)$ is bounded below by a positive constant since $|\omega t/2|\ge c_0c_1/2$. This proves the final line of [(R9)](#eq-r9).

For example, in the joint limit $\kappa\downarrow0$, $a\downarrow0$ with $a\ge\kappa$, the loss $V_\kappa-C_\kappa(a\kappa^{-2})$ is of order $a$. The more precise [slope theorem](#sec-17) computes its leading coefficient when $a/\kappa\to\infty$. The [onset formula](#sec-18) also treats bounded $a/\kappa$. Neither requires convergence to a profile at fixed positive $a$.

<a id="sec-10"></a>

## 10. Long-wavelength probes and uniform lower bounds

Set $J=1$, $\xi=\min(1,\kappa)$, $\Theta_\kappa=\xi^{-2}$ and use the notation of [the uniform estimate](#sec-9). In particular $\eta=\beta/2$ in [(R6)](#eq-r6) and $\gamma=\eta/(1+\eta)$. Define

```math
           B(t)=t(1+t/\Theta_\kappa)^{-\gamma}.
```

The following bounds hold with absolute constants. Here $W(t)$ is the running maximum of the signed second-moment width. We use $I(k,t)$ for the fiber of the time-integrated current through a cut, as in [the lower proof](#sec-4).

<a id="eq-f1"></a>

```math
 \begin{aligned}
 \sup_{-\pi\le k\le\pi}\|I(k,t)\|&\le C B(t),\\
 \left\|\int_0^t j_0^3(s)\,ds\right\|_2^2
          &\le C\min\{B(t),B(t)^2\},\\
 \frac{W(t)}{t}&\ge c(1+t/\Theta_\kappa)^{-(1-\gamma)/2}\quad(t>0).
 \end{aligned}                                                     \tag{F1}
```

The middle line is in the trace norm $`\|X\|_2^2=\varpi(X^*X)`$ for an operator at one **fixed cut**. The last line also holds for the root mean square over $[0,t]$ by [(Y14)](#eq-y14). For sufficiently large $t$ at fixed $\kappa$ one should use the stronger lower bound in [(Y1)](#eq-y1). The purpose of the last line is to have a strictly superdiffusive power beyond the scale $\Theta_\kappa$ without a range-dependent delay.

<a id="sec-10-1"></a>

### 10.1 The primitive with an initial weight

We give the details of two variations of [the iteration](#sec-7). Retain all scales in [(R2)](#eq-r2). For $X$ larger than the absolute threshold, take a root of $m$ slots with scale $d=R=\Theta_\kappa X$ and weight $f$ as in [Section 7.1](#sec-7-1) there. For our applications $m=1,2$. Write $M=N_{\rho R}(f)$ and $B_\infty(f)$ for the ordered product with its current slot now using all positive bond lengths. In this paragraph use the truncated product $B(f)$ of that proof. Allow also the equivariance condition

```math
       f(\mathbf x+u{\bf1})=e^{iku}f(\mathbf x)\qquad(u\in\mathbb R).
```

In this case the sum is read as the $k$-fiber, taking one translate of each configuration with the phase shown. Indeed for a word with anchor $b$, summing its translates with coefficient $e^{iku}$ gives the coefficient $e^{-ikb}$ at anchor zero, exactly the Fourier convention of the lower proof.

In [(P2)](#eq-p2) all absolute values of derivatives are still invariant under simultaneous translation. Its shifted-lattice estimates, including [(P3)](#eq-p3)–[(P4)](#eq-p4), apply unchanged to the product of an invariant three-coordinate factor with the equivariant old weight. All norm estimates that count Pauli words use absolute values and the shifts of anchors contribute only unit phases. The bounded sector estimates [(P5)](#eq-p5) are uniform in $k$ by the same row and column bounds. The local identities are calculations on absolute coordinates before translation and only the arguments of $f$ change. The arithmetic mean of the three new coordinates shifts by $u$, hence all new weights have the same equivariance. The entire tree estimate [(P20)](#eq-p20) is thus unchanged.

By [(R5)](#eq-r5)–[(R6)](#eq-r6) there is a vector $P$ with

<a id="eq-f2"></a>

```math
       \|P\|\le CRM,\qquad
       \|B(f)-iL(k)P\|\le C X^{-\eta}M .                          \tag{F2}
```

Indeed the sums of all root and descendant norms, and of terminal norms, are bounded by $2M$ and $2X^{-\eta}M$ respectively. The initial number of slots is bounded and every primitive contains **at least $m+2$ occupied sites**, since it replaces one slot by three distinct spins. Descendants only increase that count. We use [(F2)](#eq-f2) with the truncated current throughout, estimating discarded initial long bonds separately.

<a id="sec-10-2"></a>

### 10.2 The current at nonzero momentum

Take $m=1$ and $f(x)=e^{ikx}$. Then $M=\sum_{p\ge0}(\rho R |k|)^p/(p!)^2$ is bounded for $|k|R\le1$. The missing bonds in the left-end current cost $Ce^{-c\xi A}$ by [(R3)](#eq-r3). In the fiber the actual cut current has coefficient $h_r\sum_{l=0}^{r-1}e^{ikl}$ on $C_{0,r}^3$. Replacing this coefficient by $rh_r$ incurs an error in norm at most

```math
       C |k|\left(\sum_{r\ge1}r^4 h_r^2\right)^{1/2}
             \le C|k|/\sqrt\xi\le C/X
```

by [(R4)](#eq-r4) when $|k|R\le1$. Consequently [(F2)](#eq-f2) and unitarity imply

```math
               \|I(k,t)\|\le C(R+t X^{-\eta})\quad (|k|R\le1).
```

For all $k\ne0$ the continuity equation also gives $`\|I(k,t)\|\le 2\sqrt\chi/|e^{ik}-1|\le C/|k|`$. Take $X=(t/\Theta_\kappa)^{1/(1+\eta)}$ above threshold. Then $R=\Theta_\kappa X\asymp B(t)$ and the two bounds cover all $k$. For smaller $t/\Theta_\kappa$ use $`\|j(k)\|\le C`$ from [(R4)](#eq-r4) and increase the absolute constant. This proves the first line of [(F1)](#eq-f1). Integrating $C\min(B(t)^2,k^{-2})$ over the Brillouin zone and using Plancherel proves the second.

Write $\widehat S(k,t)=\sum_x e^{ikx}\varpi(S_x^3(t)S_0^3)$. It is real by reflection and traciality. The continuity equation in [Section 4.5](#sec-4-5) of the lower proof implies

<a id="eq-f3"></a>

```math
     0\le \chi-\widehat S(k,t)
         =\tfrac12|e^{ik}-1|^2\|I(k,t)\|^2
         \le C\min\{1,k^2 B(t)^2\}.                              \tag{F3}
```

Consequently if $\ell/B(t)\to\infty$ and $\ell\to\infty$, then for every $g\in C_c^\infty(\mathbb R)$,

```math
          \sum_x g(x/\ell)\,\varpi(S_x^3(t)S_0^3)\to \chi g(0).
```

Indeed apply Fourier inversion for $g$, bound the difference by $`C B(t)^2\ell^{-2}\int p^2|\widehat g(p)|\,dp`$ and use periodicity. This gives a subballistic bound for smooth probes without assuming that real-space correlations are nonnegative.

<a id="sec-10-3"></a>

### 10.3 Dressing the two-end trial operator

Take $\tau=\tanh\kappa\asymp\xi$ and $Q_R$ as in [(Y4)](#eq-y4). Use for $\phi$ the positive half of the Gevrey cutoff of [Section 7.2](#sec-7-2) of the power proof. For $G=-\phi'$ put

```math
   U_R=\frac1R\sum_{x,n}G(|n-x|/R)
         \left(\sum_{1\le a\le A} a h_a C_{x,x+a}
                    \times\mathbf S_n\right)^3 ,
```

where the cross product acts on each current term. Then

<a id="eq-f4"></a>

```math
           \|iL Q_R-\tau U_R\|\le C\,\tau R^{-1/2} X^{-\eta}.    \tag{F4}
```

To check this directly in [(Y5)](#eq-y5), the term with $h_c$ is exponentially small since $c>R$ on its support. The terms with $a>A$ in $h_a(\phi_c-\phi_b)$ are bounded in squared norm, excluding the prefactor $\tau^2$, by $C R^{-1}\sum_{a>A}a^2 h_a^2$, using $b\le2R$. For $a\le A$ the difference $\phi_b-\phi_{a+b}$ for the right-hand spectator equals $(a/R)G((a+b)/R)+O(a^2/R^2)$. For the left-hand spectator use $(a/R)G(b/R)$ with $b$ now the distance to the left bond endpoint. In each case there are $O(R)$ offsets. The squared Taylor loss is bounded by $C R^{-3}\sum_a a^4 h_a^2\le C/(\xi R^3)$ by [(R4)](#eq-r4). These bounds give [(F4)](#eq-f4), using the exponential estimate following [(R4)](#eq-r4).

Split $U_R$ by order of the two slots and by component. Each piece is a root in [(F2)](#eq-f2) with $m=2$, $k=0$, one old Pauli spectator and weight $\pm G(|n-x|/R)/(2R)$ in its order region, zero elsewhere. Its support has gap at least $R$ and $M\le C R^{-1/2}$. Indeed each derivative of order $p$ is bounded by $C^{p+1}(p!)^2 R^{-p-1}$ and the shifted sum has $O(R)$ terms. Decrease $\rho$ before choosing the contraction constants if necessary to allow these finitely many kernels as well. The estimates above use this common choice.

Sum the corresponding primitives into $P$. Then

```math
          \|P\|\le C\sqrt R,\quad
          \|U_R-iLP\|\le C R^{-1/2}X^{-\eta},\quad
          (\mathcal J,P)=0 .
```

The last identity follows because every term has at least four occupied sites. Set $A_R=Q_R-\tau P$. By [(Y4)](#eq-y4), [(F4)](#eq-f4) and $R=\Theta_\kappa X$,

```math
    |(\mathcal J,A_R)|\ge1/8,\qquad
    \|A_R\|\le C\sqrt X,\qquad
    \|LA_R\|\le C \Theta_\kappa^{-1} X^{-1/2-\eta} .
```

Use [(Y13)](#eq-y13) and take $X=(t/\Theta_\kappa)^{1/(1+\eta)}$ above threshold. Both terms in the parenthesis in

```math
          t\le C W(t)(\sqrt X+(t/\Theta_\kappa) X^{-1/2-\eta})
```

then have order $(t/\Theta_\kappa)^{(1-\gamma)/2}$. For bounded $t/\Theta_\kappa$ use [Section 4.6](#sec-4-6) of the lower proof for $t\ge1$. For $t<1$ one may take $R=1$ directly in [(Y4)](#eq-y4), [(Y6)](#eq-y6), [(Y13)](#eq-y13). This proves the last line of [(F1)](#eq-f1).

<a id="sec-10-4"></a>

### 10.4 A single cut and nonzero frequency bands

Fix $\kappa>0$. Let $`A(t)=\|\int_0^t j_0^3(u)\,du\|_2^2`$. Then

<a id="eq-f5"></a>

```math
 \begin{aligned}
      A(t)&=\sum_x |x|\,\varpi(S_x^3(t)S_0^3),\\
 \frac1T\int_0^T A(t)\,dt&\ge c_\kappa W(T)^2/T
                              \ \ge\ c'_\kappa T^{1/5}
                  \qquad (T\text{ sufficiently large}).
 \end{aligned}                                                    \tag{F5}
```

In particular the limsup of the logarithmic growth exponent of this average is at least $2-\sqrt3$ by [(Y1)](#eq-y1). The absolute value in the first line applies only to displacement.

To prove that line, take the change of the total third spin on $[1,N]$. Its squared trace norm tends to $2A(t)$ at fixed $t$ since it is the difference of the integrated currents at the two cuts, which separate as $N\to\infty$. Their inner product tends to zero by the fixed-time localization [(Y2)](#eq-y2) and centering. Expanding the squared norm with the tracial pairing and using the total-spin sum rule gives $2\sum_x\min(|x|,N)\varpi(S_x^3(t)S_0^3)$. The fixed-time exponential tails justify the limit. For the second line, the Duhamel formula before [(Y3)](#eq-y3) gives

```math
   \sup_{0\le s\le T}\|I(k,s)-I(0,s)\|\le C_\kappa |k|T W(T)
                    \quad(T\ge1).
```

The root mean square at $k=0$ is comparable to $W(T)$ by [(Y14)](#eq-y14). The same lower bound up to a constant holds on $|k|\le c_\kappa/T$ by the triangle inequality in space and time. Integrate the squared norm there and use Plancherel.

For clarity about the difference between a frequency scale and a support bound, let $\sigma_k$ be the spectral measure of $S_0^3$ under $L_\kappa(k)$, of mass $\chi$, and $\mu_\kappa$ the uniform current measure. As $k\to0$, $k\ne0$,

<a id="eq-f6"></a>

```math
      \frac{\omega^2}{|e^{ik}-1|^2}\,\sigma_k(d\omega)
                            \ \Longrightarrow\ \mu_\kappa(d\omega).
                                                                    \tag{F6}
```

Indeed by the continuity equation the left side is exactly the spectral measure of the cut current in that fiber. Its vector converges in norm to $\mathcal J$ and the generators differ by a bounded operator of norm $O_\kappa(|k|)$. Duhamel convergence of the unitaries gives weak convergence of the finite measures, including convergence of total mass. Thus some fixed band $a\le|\omega|\le b$ with $0<a<b<\infty$ carries mass comparable to $k^2$ in $\sigma_k$ for all small $k$. Choose its endpoints free of atoms so the band has positive $\mu_\kappa$ mass, possible since the current has positive norm and no atom at zero. Divide [(F6)](#eq-f6) on this band by $\omega^2$.

At the same time, for each fixed $0<\epsilon<1$ there is a $C_{\kappa,\epsilon}$ such that

```math
   \sigma_k\left(\{|\omega|>C_{\kappa,\epsilon}
                        |k|^{1/(1-\gamma)}\}\right)\le \epsilon\chi
```

for all small $k$. Average [(F3)](#eq-f3) over $[0,T]$ to bound $`\int(1-\operatorname{sinc}(\omega T))\,d\sigma_k`$ by $C_\kappa k^2 T^{2(1-\gamma)}$ for $T\ge1$. The kernel is at least $1/2$ on $|\omega|T\ge2$. Take $T=c_{\kappa,\epsilon}|k|^{-1/(1-\gamma)}$ with a small enough prefactor. In particular at positive fixed $\kappa$ the full support cannot shrink to zero with $k$ as it does at the [inverse-square point](#sec-23), even though almost all spin weight concentrates on a subballistic scale.

<a id="sec-11"></a>

## 11. Fixed times and typical times

Take $J=1$, fix $0<\kappa<\infty$ and use the definitions of $w,W,\mathcal J,Q_R$ in [the lower bound](#sec-4). Write $M_2(t)=\sum_x x^2\varpi(S_x^3(t)S_0^3)$ for the actual spatial second moment, without division by the susceptibility. We have $M_2(t)=w(t)^2$. No absolute values or positive parts are inserted into the spatial sum.

<a id="sec-11-1"></a>

### 11.1 An all-time lower bound

For all sufficiently large $t$,

<a id="eq-q1"></a>

```math
                             w(t)\ge c_\kappa \sqrt t .             \tag{Q1}
```

Take the unaveraged charge $Q_R$ with $R=C_0 t$ for a large fixed $C_0$. For $0\le u\le t$ the proof of [(Y11)](#eq-y11) gives

```math
     \operatorname{Re}(\mathcal J,\alpha_{-u}Q_R)
               \ge\tfrac18-C u(R^{-3/2}+e^{-cR})\ge\tfrac1{16}.
```

Indeed the separated factors in [(Y7)](#eq-y7) stay outside the current's common range of influence, by [(Y2)](#eq-y2) with negative time as well. Equivalently integrate $(\mathcal J,\alpha_{-s}iLQ_R)$ on this interval. Thus $`t/16\le w(t)\|Q_R\|`$ and $`\|Q_R\|\le C\sqrt R`$, proving [(Q1)](#eq-q1). In particular the signed second moment grows at least linearly at every sufficiently late time.

A useful conditional strengthening retains the first term in [(Y13)](#eq-y13) exactly. Equations [(Y11)](#eq-y11)–[(Y13)](#eq-y13) give

```math
            1\le C\left(\frac{w(t)\sqrt R}{t}
                       +\frac{W(t)W(R)}{R^{3/2}}\right).
```

If $W(t)\le C' t^\beta$ for all large $t$ with $0<\beta\le1$, take $R=C''t^{\beta/(3/2-\beta)}$ and choose the constant large enough to make the last term at most $1/2$. We obtain

<a id="eq-q2"></a>

```math
                    w(t)\ge c t^{1-\beta/(3-2\beta)} .            \tag{Q2}
```

Thus an upper exponent strictly below $3/4$ would imply faster than diffusive growth in the second moment at every sufficiently large time.

<a id="sec-11-2"></a>

### 11.2 How often can the moment be small?

For every interval $I$ of length $H>0$ and every $\delta>0$,

<a id="eq-q3"></a>

```math
       |\{s\in I:w(s)\le\delta W(H)\}|\le C\delta H .              \tag{Q3}
```

Here and below bars on time sets denote Lebesgue measure. At negative times extend $w$ evenly. The constant in this estimate is absolute. Write $\mu_\kappa$ for the spectral measure of $\mathcal J$ in the zero fiber. Then

```math
  w(s)^2=\int K_\lambda(s)\,d\mu_\kappa(\lambda),\qquad
  K_\lambda(s)=4\sin^2(\lambda s/2)/\lambda^2,\qquad K_0(s)=s^2 .
```

For any measurable $E\subset I$ of measure $pH$,

```math
  \int_E K_\lambda(s)\,ds\ge c p^3 H\min(H^2,\lambda^{-2}) .
```

For $\lambda\ne0$, $\sqrt{K_\lambda}$ is at least $2/\pi$ times distance to the nearest point of $(2\pi/|\lambda|)\mathbb Z$. Intervals of radius $c_0p\min(H,1/|\lambda|)$ about these points cover at most $pH/2$ in $I$ for a sufficiently small absolute $c_0$, by counting at most $2+H|\lambda|/(2\pi)$ relevant centers. The zero-frequency case uses only the point zero. This proves the inequality. Since $`W(H)^2\le4\int \min(H^2,\lambda^{-2})\,d\mu_\kappa`$, integration in frequency gives $\int_E w^2\ge c' p^3 H W(H)^2$. Taking $E$ to be the set in [(Q3)](#eq-q3) gives the claim.

Combining [(Q3)](#eq-q3) with $W(H)\gtrsim H^{3/5}$ gives the following consequences at fixed $\kappa$.

* On $[T,2T]$ the fraction of times with $w(t)\le T^{3/5-\epsilon}$ is $O_\kappa(T^{-\epsilon})$ for each $\epsilon>0$. For any fixed $B>0$ the fraction with $M_2(t)\le Bt$ is $`O_\kappa(\sqrt B\,T^{-1/10})`$.
* Outside a set of asymptotic density zero, $w(t)\ge t^{3/5}/\log t$ for large $t$. Apply [(Q3)](#eq-q3) on successive dyadic intervals and sum their exceptional lengths. In particular $M_2(t)/t$ diverges along a set of density one.
* A whole interval within $[T,2T]$ on which $M_2(t)\le Bt$ can have length at most $C_{\kappa,B} T^{5/6}$. This follows by applying [(Q3)](#eq-q3) to that interval itself.

The conclusion about density one does not exclude sparse exceptional times. A statement about $M_2$ also does not identify the width of the central part of a profile if its tails have a different scale.

<a id="sec-11-3"></a>

### 11.3 Spectral mass at arbitrarily small frequencies

Here $\Theta_\kappa=\max(1,\kappa^{-2})$, and $\gamma$ is the exponent of [the uniform theorem](#sec-9). Write $F(\Omega)=\mu_\kappa([-\Omega,\Omega])$ for $\Omega>0$. Then for $0<\Omega \Theta_\kappa\le1$,

<a id="eq-q4"></a>

```math
 c(\Omega \Theta_\kappa)^{2(1-\gamma)^2/(1+\gamma)}
        \le F(\Omega)\le C(\Omega \Theta_\kappa)^{2\gamma}.                   \tag{Q4}
```

At each fixed $\kappa$ one can strengthen the low-frequency lower bound to

<a id="eq-q5"></a>

```math
 F(\Omega)\ge c_\kappa\Omega^{4(1-\gamma)/3},\qquad
 \liminf_{\Omega\downarrow0}\frac{\log F(\Omega)}{\log\Omega}
       \le \sqrt3-1 .                                            \tag{Q5}
```

In particular the mass divided by the interval length is unbounded as the interval shrinks. This refers to the measure with zero atom at zero and does not give a density at any frequency.

For the proof use the upper bound [(R8)](#eq-r8) and sum geometrically on dyadic shells to obtain

```math
 \int_{|\omega|>\Omega}\omega^{-2}d\mu_\kappa
               \le C \Theta_\kappa^2(\Omega \Theta_\kappa)^{-2+2\gamma}.
```

Whenever $W(t)\ge c \Theta_\kappa(t/\Theta_\kappa)^\alpha$ for $t\ge \Theta_\kappa$, one has

```math
 c^2\Theta_\kappa^2(t/\Theta_\kappa)^{2\alpha}
       \le W(t)^2\le t^2 F(\Omega)+4\int_{|\omega|>\Omega}\omega^{-2}d\mu_\kappa .
```

Take $t/\Theta_\kappa=C_0(\Omega \Theta_\kappa)^{-(1-\gamma)/\alpha}$ for a sufficiently large $C_0$. This gives exponent $2(1-\gamma)(1-\alpha)/\alpha$ for a lower bound on $F$. Use $\alpha=(1+\gamma)/2$ from [the dressed trial](#sec-10) for [(Q4)](#eq-q4), and $\alpha=3/5$ from [(Y1)](#eq-y1) for the fixed-parameter estimate. For the latter, change the constant on bounded time intervals by positivity and monotonicity of $W$. Finally, if $F(\Omega)=O_\kappa(\Omega^b)$ for some $\sqrt3-1<b<2$ at zero, then the same shell sum at $\Omega=1/t$ implies $W(t)=O_\kappa(t^{1-b/2})$, contradicting the limsup in [the lower proof](#sec-4). This proves [(Q5)](#eq-q5).

<a id="sec-12"></a>

## 12. From a thermal spectral gap to a two-spin-flip selection rule

We use the [trace fibers](#sec-3) and the measures $\sigma_q,\mu_\kappa$ of [(F6)](#eq-f6). Throughout, $\kappa>0$ is fixed. Write

```math
 \epsilon(p)=\sum_{l\ge1}h_l(1-\cos(pl)).
```

On $\ell^2(\mathbb N)$ with indices $r\ge1$, extend $f$ evenly to negative indices and set $f_0=0$. Define

<a id="eq-g1"></a>

```math
 (A_P f)_r=\sum_{l\in\mathbb Z\setminus\{0\}}
      h_{|l|}\big(f_r-\cos(Pl/2)f_{r+l}\big)-h_r f_r,
      \qquad A=A_0.                                                \tag{G1}
```

These are bounded self-adjoint operators, as is seen by compressing the even convolution to the complement of site zero and subtracting the diagonal. They are also bounded on $\ell^\infty$, with uniformly summable rows.

**Selection rule.** Let ${\psi_{\mathrm f}}\in C_c^\infty(\mathbb R)$ be a frequency filter. Then

<a id="eq-g2"></a>

```math
\begin{aligned}
 \int |{\psi_{\mathrm f}}|^2\,d\sigma_q=0
     &\ \Longrightarrow\ {\psi_{\mathrm f}}(A-\epsilon(q))\,b^{(q)}=0,
      &b^{(q)}_r&=h_r(1-\cos(qr)),\\
 \int |{\psi_{\mathrm f}}|^2\,d\mu_\kappa=0
     &\ \Longrightarrow\ {\psi_{\mathrm f}}(A)\,b^{(*)}=0,
      &b^{(*)}_r&=r^2h_r .
\end{aligned}                                                      \tag{G2}
```

All assertions concern the thermodynamic limit. We justify why a zero in the trace Hilbert space can be tested in a different representation with an all-down background. In particular we avoid any assumption of a positive thermal weight for a finite number of flipped spins.

<a id="sec-12-1"></a>

### 12.1 Locality in operator norm

Call an observable rapid if it is a sum $\sum_{n\ge0}B_n$ with $B_n$ supported on $[-n,n]$ and $`\sum_n(1+n)^m\|B_n\|_\infty<\infty`$ for every integer $m\ge0$. For a charge $+1$ observable we can take the terms to have this charge by averaging over rotations about the third axis. Here charge $+1$ means that it raises the third spin by one.

For later use we give a direct operator-norm bound. For a local observable $B$ on an interval $I$ the evolution truncated to $I^{+d}$ differs from the full evolution in norm by at most

<a id="eq-g3"></a>

```math
             2\|B\|_\infty\min(1,e^{c_\eta|t|-\eta d}),
             \qquad 0<\eta<2\kappa .                              \tag{G3}
```

Indeed work first in any larger finite interval. Expand by Duhamel with the evolution internal to $I$ applied first. The next commutator is a bond crossing the boundary of $I$. Enlarge $I$ to the interval hull with that bond, and repeat on the remaining evolution. Between successive commutators the internal evolutions preserve operator norm. The sum of commutator norm bounds weighted by $e^{\eta l}$ for bond length $l$ is at most $c_\eta=C\sum_{l\ge1}l h_l e^{\eta l}$ at each step, independently of the current interval. The remainder after $n$ iterations is bounded by $`\|B\|_\infty(c_\eta|t|)^n/n!`$. All histories whose hulls stay in $I^{+d}$ agree in the two expansions. Every other history has sum of bond lengths at least $d$. This proves the bound and gives the norm limit on increasing intervals, agreeing with the trace dynamics.

Consequently the evolution of a rapid observable admits decompositions with each of the above weighted sums bounded polynomially in $1+|t|$. For each $B_n$ start with the truncated evolution at radius $n+\lceil c_\eta |t|/\eta\rceil$ and telescope over larger radii using [(G3)](#eq-g3). The same bounds hold uniformly for bounded times. The commutator $\mathcal L=[H,\cdot]$ acts on rapid observables by an absolutely convergent sum, since on radius $n$ the sum of bond norms meeting the interval, weighted by $(1+l)^m$, is at most $C_m(1+n)$. Each resulting term has radius at most $n+l$. These estimates also justify the integral evolution equation in the weighted sums, by local approximation or by integrating the evolved commutator of each $B_n$.

Use $`{\psi_{\mathrm f}}(\lambda)=\int g(t)e^{it\lambda}\,dt`$ with $g$ Schwartz. For rapid $B$, the filtered observable $`{\psi_{\mathrm f}}(\mathcal L)B=\int g(t)\alpha_t(B)\,dt`$ is rapid. The same holds for any smooth compactly supported filter in its place.

<a id="sec-12-2"></a>

### 12.2 A zero fiber in operator norm

For centered rapid $B$ set

```math
 \Pi_z=\mathbb E_{[z,\infty)}-\mathbb E_{[z+1,\infty)},\qquad
 \mathcal B_q(B)=\sum_z e^{-iqz}\mathsf T_{-z}\Pi_z B ,
```

where $\mathbb E$ denotes partial normalized trace keeping the indicated sites. On a radius-$n$ term only $2n+1$ anchors can contribute, each with operator norm at most $`2\|B_n\|_\infty`$ and recentered radius at most $2n$. Thus this series defines a rapid observable. In trace space it is exactly $\widehat B(q)$, the vector of Pauli coefficients with left endpoint recentered at zero. In particular

<a id="eq-g4"></a>

```math
         \mathcal B_q({\psi_{\mathrm f}}(\mathcal L)B)
            = {\psi_{\mathrm f}}(L(q))\widehat B(q)                              \tag{G4}
```

as a trace vector. Indeed the direct integral identity holds almost everywhere, and both sides are continuous everywhere by the absolute sums above and [(D3)](#eq-d3). A zero vector on the right makes the left side zero in operator norm. To see this, every finite-interval trace expectation of the left side has zero trace norm and so vanishes as a finite matrix. These expectations converge to the observable in operator norm.

Use the all-down representation with basis labelled by finite sets of up spins. For charge $+1$ rapid $B$, incident momentum $p$ and transferred momentum $q$ put $P=p+q$ and define

<a id="eq-g5"></a>

```math
   \mathcal F_{q,p}(B)_r
      =e^{-iPr/2}\sum_{x,y\in\mathbb Z} e^{iqx+ipy}
             \langle 0,r|\,\mathsf T_x B\,|y\rangle,
                  \qquad r\ge1.                                   \tag{G5}
```

For a radius-$n$ term at least one of $0,r$ must belong to $[x-n,x+n]$, and $y$ must be in this interval or coincide with an outside output site. The absolute sum is bounded by $`C(1+n)^2\|B_n\|_\infty`$ uniformly in $r$. These are well-defined matrix elements of the norm limit, with absolute convergence also after decomposing into anchors. Since $\mathcal F_{q,p}(\mathsf T_z B)=e^{-iqz}\mathcal F_{q,p}(B)$, summing $\Pi_z B$ gives

```math
            \mathcal F_{q,p}(B)=
            \mathcal F_{q,p}(\mathcal B_q(B)).
```

In particular the left side vanishes whenever $\widehat B(q)=0$. This step uses rapid localization before changing representations.

<a id="sec-12-3"></a>

### 12.3 Evolution of the matrix elements

Subtract the all-down energy bond by bond. Each term becomes $h_l(\mathrm{Swap}-1)/2$. On the one- and two-flip sectors the resulting Hamiltonians are bounded, with uniformly absolutely summable matrix rows and columns. On the incident wave $e^{ipy}$ the energy is $-\epsilon(p)$. For output at $a<b$, the translated matrix element in [(G5)](#eq-g5) before removing the phase is $e^{iP(a+b)/2}f_{b-a}$ with $f=\mathcal F_{q,p}(B)$. The Hamiltonian acts on $f$ as $-A_P$. Indeed moving either particle by $l$ changes the center by $l/2$, and the two contributions to relative displacement $l$ give the cosine in [(G1)](#eq-g1). A hop onto the other occupied site is forbidden, so the diagonal for those two hops must also be removed, accounting for $-h_r f_r$ in $A_P$.

It follows that

```math
 \mathcal F_{q,p}(\mathcal L B)=(\epsilon(p)-A_P)\mathcal F_{q,p}(B).
```

The commutator can first be evaluated on local terms, using the bounded sector Hamiltonians obtained by strong convergence on finite configurations. Summing and changing order is justified by the absolute estimate after [(G5)](#eq-g5) for the output at any pair and by the sector row and column bounds. Applying the integral evolution equation gives the unique bounded-space evolution on $\ell^\infty(\mathbb N)$ with generator $i(\epsilon(p)-A_P)$. If $\mathcal F_{q,p}(B)\in\ell^2$, this evolution agrees with the $\ell^2$ evolution by the exponential series. In this case

<a id="eq-g6"></a>

```math
 \mathcal F_{q,p}({\psi_{\mathrm f}}(\mathcal L)B)
        ={\psi_{\mathrm f}}(\epsilon(p)-A_P)\mathcal F_{q,p}(B) .                \tag{G6}
```

The polynomial bounds of [Section 12.1](#sec-12-1) justify time integration of the matrix elements.

<a id="sec-12-4"></a>

### 12.4 Spin and current

Spin rotation invariance makes the spectral measures of $S_0^+=S_0^1+iS_0^2$ and $j^+=j^1+ij^2$ twice those of the respective third components. The third-component measures are symmetric in frequency. Indeed the adjoint operation reverses $\mathcal L$ and exchanges $q,-q$, and reflection exchanges these momenta for a one-site spin. For the self-adjoint current at momentum zero the adjoint alone suffices. Thus in each zero-weight hypothesis we may use the reflected filter $\widetilde{\psi_{\mathrm f}}(\lambda)={\psi_{\mathrm f}}(-\lambda)$.

For the spin take $p=-q$ and $B=(\mathcal L+\epsilon(q))S_0^+$. Its filtered fiber vanishes by [(G4)](#eq-g4) applied to $S_0^+$ with filter $(\lambda+\epsilon(q))\widetilde{\psi_{\mathrm f}}(\lambda)$. Before applying the defect operator, $\mathcal F_{q,-q}(S_0^+)_r=2\cos(qr)$. In [(G1)](#eq-g1) the full convolution on $\cos(qr)$ gives $2\epsilon(q)\cos(qr)$, and omitting the hop to zero adds $h_r(1-\cos(qr))$. Hence

```math
     \mathcal F_{q,-q}(B)_r=2(2\epsilon(q)-A)\cos(qr)
                           =-2 b^{(q)}_r .
```

This decaying sequence allows the use of [(G6)](#eq-g6) and proves the first line of [(G2)](#eq-g2).

For the current take $q=0$, $p=P$ and $B=j^+=\sum_{l\ge1}l h_l C_{0,l}^+$. Writing $n_i=S_i^3+1/2$ gives

```math
 C_{i,j}^+=i(S_i^3 S_j^+-S_i^+S_j^3).
```

The constant parts of $S^3=n-1/2$ cancel in the translation sum at each fixed length. The pair $0,r$ therefore contributes

```math
 \mathcal F_{0,P}(j^+)_r
       =i r h_r e^{-iPr/2}(1-e^{iPr})=2r h_r\sin(Pr/2).
```

The filtered fiber at zero momentum vanishes, so [(G6)](#eq-g6) gives zero after applying ${\psi_{\mathrm f}}(A_P-\epsilon(P))$ to this sequence for every $P$. Divide by $P$ and pass to zero. The vectors converge in $\ell^2$ by exponential decay, and $A_P\to A$ in operator norm by the absolutely summable convolution coefficients. This proves the second line of [(G2)](#eq-g2).

<a id="sec-13"></a>

## 13. Spectral support across the inverse-square transition

This result concerns the full product trace, $J=1$ and fixed $0<\kappa<\infty$. Use the notation of [the probe estimates](#sec-10) for the spin measure $\sigma_q$ and current measure $\mu_\kappa$. Put

```math
       \varepsilon(q)=\sum_{r\ge1}h_r(1-\cos rq),
       \qquad h_r=\sinh^2\kappa/\sinh^2(\kappa r).
```

The following are **inclusions**, with no claim of absolute continuity:

<a id="eq-w1"></a>

```math
 \begin{aligned}
  \operatorname{supp}\mu_\kappa
       &\supset [-2\varepsilon(\pi),2\varepsilon(\pi)],\\
  \operatorname{supp}\sigma_q
       &\supset [-(2\varepsilon(\pi)-\varepsilon(q)),
                     2\varepsilon(\pi)-\varepsilon(q)]\quad
                      (q\not\equiv0\bmod 2\pi).
 \end{aligned}                                                    \tag{W1}
```

In particular, **every** fixed open frequency interval inside the first band and bounded away from zero carries spin mass of order $q^2$ as $q\to0$. Indeed use the weak convergence [(F6)](#eq-f6) on that interval for a lower bound and on the whole line for the second-moment upper bound. The constants can depend on the interval and on $\kappa$. At the inverse-square endpoint the [full spin spectrum](#sec-23) is confined to a band of half-width $q(2\pi-q)/4$, which shrinks to zero with $q$. At every positive $\kappa$ a nonvanishing interval of support persists even when the mass in its outer parts tends to zero. This gives a further distinction between support and transport of most of the spin weight.

<a id="sec-13-1"></a>

### 13.1 A relative-coordinate problem

We use the [projection to few-spin matrix elements](#sec-12). Here are exactly the consequences needed. For bounded even sequences on the integers, restricted to $r\ge1$, set $u_0=0$ and write

<a id="eq-w2"></a>

```math
 (A u)_r=\sum_{l\ne0} h_{|l|}(u_r-u_{r+l})-h_r u_r .
                                                                    \tag{W2}
```

The subtraction removes the forbidden hop onto the other spin. The operator is real symmetric on $\ell^2(\mathbb N)$, since the off-diagonal entries are $-h_{|r-s|}-h_{r+s}$. It is bounded both there and on bounded sequences. The same formula acts on the even subspace with the zero site isolated if one keeps both signs of $r$.

For a smooth compactly supported even frequency filter $f$, zero weight on its support in the current measure implies

```math
                   f(A)b=0,\qquad b_r=r^2h_r .
```

In the spin measure at $q\ne0$ modulo $2\pi$ it implies

```math
             f(A-\varepsilon(q))b=0,\qquad b_r=h_r(1-\cos qr).
```

The sign of the frequency is harmless for even filters. The two original measures are symmetric by traciality and reflection. The projection argument uses exponential spatial locality. We do not invoke it at $\kappa=0$.

<a id="sec-13-2"></a>

### 13.2 Bounded scattering solutions

We give a direct check of the zero-total-momentum two-magnon solution. Compare [Inozemtsev, Eqs. (26)–(28)](https://www1.jinr.ru/Pepan/v-34-2/v-34-2-2.pdf#page=12) for the more general two-magnon wave. No completeness of scattering states is needed.

For $0<k<\pi$ define

```math
 \begin{aligned}
 \mathfrak c(r)&=\coth(\kappa r)\quad(r\ne0),\qquad \mathfrak c(0)=0,\\
 a(k)&=\cot(k/2)+2\sum_{r\ge1}(\mathfrak c(r)-1)\sin(kr),\\
 \psi_r(k)&=\mathfrak c(r)\sin(kr)+a(k)\cos(kr)\quad (r\ne0).
 \end{aligned}
```

This is even in $r$ and bounded at each such $k$. It satisfies

<a id="eq-w3"></a>

```math
                    A\psi(k)=2\varepsilon(k)\psi(k).              \tag{W3}
```

To check this, first apply [(W2)](#eq-w2) on the punctured line without requiring parity, and take $u_r=\mathfrak c(r) e^{ikr}$. For $l\ne0,-r$ use

```math
       h_{|l|}(\mathfrak c(r)-\mathfrak c(r+l))=h_{|r|}(\mathfrak c(l)-\mathfrak c(r+l)).
```

This follows by subtracting hyperbolic cotangents. The Fourier sum of $\mathfrak c(l)$ in the convention $e^{ikl}$ is $\mathrm i a(k)$ in Abel regularization, obtained by summing the two geometric series for the signs and retaining the absolutely summable correction. In particular

```math
    \sum_{l\in\mathbb Z}(\mathfrak c(l)-\mathfrak c(r+l))e^{ikl}
               =(1-e^{-ikr})\mathrm i a(k).
```

The left side is absolutely convergent. The identity also follows directly by telescoping the sign difference and shifting the absolutely summable remainders. Subtracting the term at $l=0$, restoring the exceptional contribution at $l=-r$ with its original coefficient and including the last term of [(W2)](#eq-w2) gives

```math
       \frac{((A-2\varepsilon(k))u)_r}{h_{|r|}}
           =(e^{ikr}-1)\mathrm i a(k)+2 \mathfrak c(r) .
```

In detail, the sum over $l\ne0,-r$ produces additional terms $e^{ikr}\mathfrak c(r)+\mathfrak c(r)$ after multiplication by $e^{ikr}$, the actual term at $-r$ gives $\mathfrak c(r)$ and the last term subtracts $e^{ikr}\mathfrak c(r)$. Taking imaginary parts gives $a(k)(\cos kr-1)$. For the cosine sequence with value reset to zero at the origin the same residual divided by $h_{|r|}$ is $1-\cos kr$. This proves [(W3)](#eq-w3).

<a id="sec-13-3"></a>

### 13.3 Using these solutions as tests

For either sequence $b$ in [Section 13.1](#sec-13-1), the function

```math
                  F_b(k)=\sum_{r\ge1} b_r\psi_r(k)
```

is real analytic for $0<k<\pi$, by exponential decay. Moreover $k F_b(k)\to 2\sum_{r\ge1} b_r>0$ as $k\downarrow0$. Thus the set where it is nonzero is dense. The dispersion $\varepsilon(k)$ increases continuously from zero to $\varepsilon(\pi)$. For example expand

```math
 h_r=4\sinh^2\kappa\sum_{l\ge1} l e^{-2\kappa l r}.
```

For $0<a<1$, $\sum_{r\ge1}a^r\cos(kr)=(a\cos k-a^2)/(1-2a\cos k+a^2)$ is strictly increasing as a function of $\cos k$. This gives the asserted monotonicity.

For any real $c$ the pairing of $f(A-c)b$ against $\psi(k)$ is well defined and gives

<a id="eq-w4"></a>

```math
     \sum_{r\ge1} \psi_r(k)(f(A-c)b)_r
                         = f(2\varepsilon(k)-c) F_b(k).           \tag{W4}
```

Indeed let $R$ be multiplication by $r$ on the half-line. The commutator $[R,A]$ is bounded by the row and column sums using $\sum_l l h_l<\infty$. To apply Duhamel first truncate $R$ to $\min(R,M)$ with the same bound. Thus $`\|R e^{isA} b\|_2\le\|Rb\|_2+C|s|\|b\|_2`$ after passage to the limit. In particular the $\ell^1$ norm grows at most linearly by Cauchy-Schwarz. Pairing the evolution with the bounded eigenfunction is valid by absolute convergence, or by the exponential series for $A$ on $\ell^1$ at fixed time. Fourier integration with the rapidly decreasing transform of $f$ proves [(W4)](#eq-w4).

If an open subinterval of either claimed band were absent from the respective support, its reflection would also be absent. Choose an even smooth filter supported inside their union, nonzero at a value $2\varepsilon(k)-c$ with $F_b(k)\ne0$. This is possible by the dispersion range and density, using $c=0$ or $c=\varepsilon(q)$ respectively and symmetry. The projection of [Section 13.1](#sec-13-1) contradicts [(W4)](#eq-w4). This proves [(W1)](#eq-w1), including the endpoints by closedness.

<a id="sec-13-4"></a>

### 13.4 The full one-to-two-spin-flip interval

In fact for $q\not\equiv0\bmod 2\pi$ one may replace the spin half-width in [(W1)](#eq-w1) by

<a id="eq-w5"></a>

```math
    B(q)=\max_{p,k}
         \left\{\varepsilon(k+(p+q)/2)
                +\varepsilon(k-(p+q)/2)-\varepsilon(p)\right\}.     \tag{W5}
```

Take real momenta, with periods $4\pi$ in $p$ and $2\pi$ in $k$. In [(G5)](#eq-g5) keep $p$ arbitrary and put $P=p+q$. The unfiltered spin gives $2\cos((p-q)r/2)$. By [(G1)](#eq-g1), just as at $p=-q$,

```math
 \mathcal F_{q,p}\big((\mathcal L+\varepsilon(q))S_0^+\big)_r
    =2h_r\big(\cos((p-q)r/2)-\cos(Pr/2)\big)
    =4 h_r\sin(pr/2)\sin(qr/2).
```

Indeed on the full convolution the cosine has eigenvalue $\varepsilon(p)+\varepsilon(q)$. Resetting the sequence at zero and subtracting the diagonal gives exactly this residual. Thus [(G4)](#eq-g4)–[(G6)](#eq-g6) give the spin test of [Section 13.1](#sec-13-1) with $A_P-\varepsilon(p)$ in place of $A-\varepsilon(q)$ and the displayed sequence in place of $b$.

In the scattering solution replace $a(k)$ by $[a(k+P/2)+a(k-P/2)]/2$. The energy is $\varepsilon(k+P/2)+\varepsilon(k-P/2)$. To check this, write $\cos(Pl/2)e^{ikl}$ as the average of $e^{i(k+P/2)l}$ and $e^{i(k-P/2)l}$ in the calculation of [(W3)](#eq-w3). The term $2\mathfrak c(r)$ is real as before. The averaged imaginary residual divided by $h_r$ is the new coefficient times $\cos(kr)-\cos(Pr/2)$. For the cosine the residual is the opposite difference. The test [(W4)](#eq-w4) is unchanged with the new operator and energy, excluding poles of the cotangents.

The pairing with this new test sequence, multiplied by

```math
               \sin((k+P/2)/2)\sin((k-P/2)/2),
```

is real analytic on the entire $(p,k)$ plane. This follows by exponential convergence on a complex neighborhood of the real plane and removal of the two cotangent poles. The product is nontrivial by [Section 13.3](#sec-13-3) at $p=-q$, so nonzero pairings away from the poles occur on a dense set. The frequency differences in [(W5)](#eq-w5) form a connected interval since the parameter space is connected. They include zero at $p=-q$ for a suitable $k$. This proves the claimed inclusion by the same gap argument and symmetry. The maximum strictly exceeds $2\varepsilon(\pi)-\varepsilon(q)$. Take $0<q\le\pi$ by reflection, $k=\pi$ and $p=-q+\delta$. For $q<\pi$ the gain has derivative $\varepsilon'(q)>0$ at zero, and at $q=\pi$ it is $-\varepsilon''(\pi)\delta^2/4+O(\delta^4)$ with $\varepsilon''(\pi)<0$. Both derivative signs follow from the geometric expansion in [Section 13.3](#sec-13-3).

<a id="sec-14"></a>

## 14. Propagation before the crossover

We identify a microscopic velocity operator in the inverse-square limit. This result applies to the endpoint itself and to sequences of positive parameters satisfying $\kappa^2 t\to0$ as $t\to\infty$. It takes no fixed-parameter Euler limit inside that limit. In this section the exchange is one. At $\kappa=0$ set $h_r=1/r^2$. Use the Pauli-word fibers of [Section 3.1 of the Drude argument](#sec-3-1) with Fourier sign $e^{-ikx}$. Let $s^\pm=S_0^1\pm i S_0^2$ in the anchored space, so $`\|s^\pm\|^2=1/2`$. Define

<a id="eq-v1"></a>

```math
 J_*^3=\sum_{i<j}\frac1{j-i}(\mathbf S_i\times\mathbf S_j)^3,
 \qquad D_*=[J_*^3,\cdot]\big|_{k=0}.                           \tag{V1}
```

This defines an operator by the sector limits below. It is self-adjoint after closure. It differs from the spin-current **vector** at the inverse-square point.

For every real $p,u$ we prove the strong limits

<a id="eq-v2"></a>

```math
           e^{iut L_\kappa(p/t)}s^\pm
                   \longrightarrow e^{\pm iup D_*}s^\pm .        \tag{V2}
```

In particular the normalized spin correlation at this scale tends to the characteristic function of the probability measure

```math
             d\nu_0(v)=2(s^+,dE_{D_*}(v)s^+).
```

It is symmetric by spatial reflection and has variance $\pi^2/12$. Indeed $`D_*s^+=\mathcal J_*^+`$ by spin rotations, so $`2\|D_*s^+\|^2=4\sum_{a\ge1} a^{-2}/8`$. The scalar correlation assertion follows by spin isotropy, using the fiber pairing $(s^+,e^{iutL_\kappa(p/t)}s^+)$. A rotation by $\pi$ about the first spin axis exchanges $s^+$ and $s^-$ and reverses $`D_*`$. All these symmetries are tracial. We distinguish the microscopic identification from any proposed explicit kinetic formula for $\nu_0$.

<a id="sec-14-1"></a>

### 14.1 Bounds on fixed size sectors

Write $\mathcal K_{\le b}$ for the span, closed in the fiber, of words with at most $b$ occupied sites. We use the following estimates, uniform in momentum.

* A translation-invariant linear combination of two-site Pauli tensors whose relative coefficients have square sum $M^2$ acts by commutator on $\mathcal K_{\le b}$ with norm at most $C_b M$. The image lies in $\mathcal K_{\le b+1}$.
* For three-site tensors the corresponding bound is $C_b M$, with the square sum over both relative positions and output in $\mathcal K_{\le b+2}$.

To see this, first impose finite range. A nonzero Pauli commutator needs an odd number of overlapping sites with different occupied letters. Such sites remain occupied. If a two-site term adds a site, the other is retained. At a fixed output there are at most $C_b$ choices for those two positions and the labels, after which the input is determined up to translation. For each input the sum of squared coefficients of these transitions, counted before combining duplicate words, is bounded by $C_b M^2$, by anchoring at a retained position. Apply Cauchy-Schwarz over the bounded number of choices per output and then sum. The removal block is the adjoint for real coefficients. For complex coefficients use the adjoint tensor.

For a three-site term adding two sites use the same argument, and take adjoints for removal of two. An unchanged size either has all three sites retained, which gives a bounded choice on both sides, or has one retained site, one removal and one addition. In the latter case mark the retained site and the remaining unchanged sites. Anchor at the marked retained site and fix the background letters and positions. The matrix from the removed position to the added position is bounded in Hilbert-Schmidt norm by $C M$ for each fixed choice of the changing letters, including any restrictions imposed by the background. Passing from the unmarked inputs to this direct sum of marked spaces costs at most $C_b$, since there are at most $b^2$ ways to mark an input. The same holds at the output. The choice of anchor changes only phases of modulus one. This proves both estimates, and finite-range limits now exist in norm between the indicated sectors.

In particular $L_\kappa$ is well defined also at zero range parameter by the sector construction of the Drude proof. The ordinary interaction is absolutely summable, so the analytic-vector bound there applies at every momentum directly by absolute row and column sums. The action on each finite vector is continuous in momentum. The exponential propagation bound of that proof is not needed here. The first estimate above implies

<a id="eq-v3"></a>

```math
        \|(L_\kappa(k)-L_{\kappa,\le t}(k))|_{\mathcal K_{\le b}}\|
                            \le C_b t^{-3/2}                     \tag{V3}
```

for the omission of bonds longer than $t$, since $h_r\le r^{-2}$.

<a id="sec-14-2"></a>

### 14.2 Essential self-adjointness of the velocity

For the signed kernel $1/r$ a linear size bound is available. Work first in the full trace space on the chain. In the size-raising part of $`[J_*^3,\cdot]`$, record the newly occupied site $y$. For each of a fixed number of choices of spin axes, the contribution with this new site has norm bounded by a constant times

```math
                 \left\|\sum_{x\ne y}\frac{[S_x^a,X]}{y-x}\right\|_2.
```

Indeed the site $y$ is first projected to be unoccupied, and the new Pauli letter is then inserted. That projection commutes with the displayed commutators for $x\ne y$. Both bond orientations give the same signed kernel. The sum in $y$ of the squares is bounded by $`C\sum_x\|[S_x^a,X]\|_2^2\le C b\|X\|_2^2`$ on the sector of size $b$. This uses the discrete Hilbert transform with Hilbert-valued entries. Its bound follows by Fourier transformation from the uniform boundedness of $\sum_{r=1}^N\sin(rk)/r$, obtained by splitting at $1/|k|$ and summing the rest by parts. This reasoning holds for every symmetric range truncation. Forgetting which site was added costs at most $\sqrt{b+1}$ by Cauchy-Schwarz at each output. Thus the raising block has norm $C(b+1)$. The lowering block follows by adjoints.

For finite range the same bound holds in every fiber by Fourier decomposition and continuity of the bounded sector blocks in momentum. [Section 14.1](#sec-14-1) gives norm convergence on fixed sectors. Hence $`D_*`$ has the linear size bound and the analytic-vector proof of self-adjointness in the Drude argument applies verbatim. In particular the union of bounded-size sectors is a core and $s^\pm$ are analytic vectors for $`D_*`$ with a positive radius.

<a id="sec-14-3"></a>

### 14.3 A truncated rotation generator

Take $t\ge1$, write $\tau=\tanh\kappa$ and $w_a=\tau\coth(\kappa a)$ for $a\ge1$, interpreted as $1/a$ at $\kappa=0$. Use the cutoff $\phi$ of [(Y4)](#eq-y4) and the strictly finite-range charge

```math
 Q(t)=\sum_{i<j} w_{j-i}\phi((j-i)/t) C_{ij}^3,
 \qquad D_t(k)=[Q(t),\cdot]\big|_k .
```

Here $C_{ij}=\mathbf S_i\times\mathbf S_j$. In contrast to [(Y4)](#eq-y4) the cutoff multiplies the whole kernel. On each bounded-size sector $`D_t(p/t)\to D_*`$ in operator norm. Indeed the kernel differs from $1/a$ in $\ell^2$ by at most $C(t^{-1/2}+\kappa\sqrt t)$ when $0\le\kappa\le1$, by $0\le\coth u-1/u\le1$ and the error of $\tau/\kappa$ from one. The momentum variation of a fixed finite cutoff tends to zero in sector norm. Use [Section 14.1](#sec-14-1) for the tails.

We also have

<a id="eq-v4"></a>

```math
         \|[L_\kappa(k),D_t(k)]|_{\mathcal K_{\le b}}\|
              \le C_b(t^{-3/2}+\kappa t^{-1/2})                  \tag{V4}
```

for $0\le\kappa\le1$. By Jacobi it suffices to estimate the three-site coefficients of $[H,Q(t)]$. The same-bond term telescopes in the translation sum defining this generator, even when acting on a density of nonzero momentum. For $a,b\ge1$ and $c=a+b$ use the commutator calculation preceding [(Y5)](#eq-y5). With $\phi_j=\phi(j/t)$ the first coefficient, after canceling the uncut terms multiplied by $\phi_c$, is

```math
       h_a w_b(\phi_c-\phi_b)
             +h_c\{w_a(\phi_a-\phi_c)+w_b(\phi_b-\phi_c)\}.
```

The other interchanges $a,b$. Here $w_a\le C(\kappa+1/a)$. In the first term if $a<t/2$, then $t/2\le b\le 2t$ on the support, and the difference is at most $Ca/t$. Its squared sum is bounded by $C(\kappa+1/t)^2/t$. For $a\ge t/2$ use $\sum h_a^2\le Ct^{-3}$ on that tail and $\sum_{b\le2t}w_b^2\le C(1+t\kappa^2)$. For the remaining terms use $\sum_{c>t} c^{-4}(1+c\kappa^2)$. [Section 14.1](#sec-14-1) proves [(V4)](#eq-v4). To justify the Jacobi identity first cut off the exchange at finite range, then pass to the limit at fixed $t$. In the original three-site formula the finitely supported $w_a\phi_a$ and the square-summable tails of the exchange give convergence of the coefficients in the two-offset square sum. By [(V3)](#eq-v3) the estimate also holds with $L_{\kappa,\le t}$.

<a id="sec-14-4"></a>

### 14.4 The propagation limit

Put $k=p/t$ and $D_t=D_t(k)$. The microscopic continuity equation gives

<a id="eq-v5"></a>

```math
 t L_\kappa(k)s^\pm
     = \sum_{r\ge1} h_r\,t\frac{e^{ikr}-1}{i} C_{0,r}^\pm
                  \ \longrightarrow\ p\mathcal J_*^\pm
                  = \pm p D_* s^\pm ,                          \tag{V5}
```

using domination in the squared sum by $C p^2/r^2$. For any fixed nonnegative integer $n$, the vectors and their generator actions satisfy

<a id="eq-v6"></a>

```math
 \begin{aligned}
       D_t^n s^\pm&\longrightarrow D_*^n s^\pm,\\
       t L_\kappa(k) D_t^n s^\pm&\longrightarrow
                                   \pm p D_*^{n+1}s^\pm .
 \end{aligned}                                                   \tag{V6}
```

The first assertion follows by the fixed-sector convergence. The second follows by commuting the generator through the $n$ factors using [(V4)](#eq-v4), since $t^{-1/2}+\kappa\sqrt t\to0$. Both hold also with $L_{\kappa,\le t}$. The norms on the left are at most $C_n$ and $C_n(1+|p|)$ respectively, uniformly when $\kappa\sqrt t\le1$. The densities generating the first vectors may be supported in $[-2nt,2nt]$ by repeated commutation of $Q(t)$ with a single-site spin. For the second vectors with cutoff exchange enlarge by a further $t$ on each side.

For clarity, [(V6)](#eq-v6) implies [(V2)](#eq-v2) by a graph approximation on the cyclic subspace. The spectral measure of $s^\pm$ for $`D_*`$ has a finite exponential moment by analyticity. Polynomials are dense also in its $(1+v^2)$ weighted $L^2$ space. Indeed a vector orthogonal to all polynomials gives a finite measure with an analytic Fourier transform in a strip by Cauchy-Schwarz, all derivatives zero at zero, and hence zero Fourier transform. Thus finite linear combinations of $`D_*^n s^\pm`$ form a core on that cyclic subspace. For any such combination $a$ use its approximant $a_t$ from [(V6)](#eq-v6). For $z=\pm i$,

```math
    (tL_\kappa(k)-z)^{-1}(\pm pD_*-z)a\ \longrightarrow\ a,
```

by applying the bounded resolvent to the difference from $(t L_\kappa(k)-z)a_t$, using the spin sign in $\pm p$. Density extends the convergence of the resolvents to the cyclic subspace, whose limit is invariant under both limiting resolvents. It extends to products and then to continuous functions vanishing at infinity by the algebra generated by the resolvents. Finally approximate the unitary function on a large compact interval and bound the spectral tail on $s^\pm$ by the uniform second moment from [(V5)](#eq-v5). This proves [(V2)](#eq-v2).

<a id="sec-15"></a>

## 15. The velocity law from a finite-spin trace identity

With $J=1$ and the notation of [the propagation proof](#sec-14), the probability law of $`D_*`$ in $s^+$ is

<a id="eq-l1"></a>

```math
 d\nu_0(v)=2(s^+,dE_{D_*}(v)s^+)
        =\frac1\pi {\bf1}_{[-\pi/2,\pi/2]}(v)\,dv .
 \tag{L1}
```

The same holds for $s^-$. In particular the normalized spin correlation in [(V2)](#eq-v2) tends to $\operatorname{sinc}(\pi up/2)$, with the value one at the origin. We prove [(L1)](#eq-l1) using polynomial traces on a finite ring. The finite ring is used only to compute moments of the limiting operator [(V1)](#eq-v1).

<a id="sec-15-1"></a>

### 15.1 A rational deformation

Let $S_j^a=\sigma_j^a/2$ on $N\ge 2$ sites, $S_{\rm tot}^a=\sum_j S_j^a$, and $C_{ij}=\mathbf S_i\times\mathbf S_j$. Write $\varpi_N$ for the normalized trace. Use distinct nonzero parameters $z_1,\ldots,z_N$, and define

```math
 \mathfrak r_{ij}=\frac{z_i+z_j}{z_i-z_j},\qquad
 g_{ij}=\mathfrak r_{ij}^2-1,\qquad
 p_i=\frac12\sum_{j\ne i}\mathfrak r_{ij}.
```

Thus $\mathfrak r_{ji}=-\mathfrak r_{ij}$ and $g_{ji}=g_{ij}$. Use $\mathrm i=\sqrt{-1}$ and set

```math
 G=\sum_{i<j}g_{ij}\mathbf S_i\cdot\mathbf S_j,\qquad
 Y=\sum_{i<j}\mathfrak r_{ij}C_{ij}^3,\qquad
 Q=\sum_i p_i S_i^3+\mathrm iY .
```

We claim that the trace of every word in $Q,S_{\rm tot}^1,S_{\rm tot}^2,S_{\rm tot}^3$ is independent of the parameters. This claim is algebraic. The word need not be Hermitian, and no adjoints of parameter-dependent matrices enter it.

For the derivation $\partial=\sum_i p_i z_i\partial_{z_i}$, direct differentiation gives

<a id="eq-l2"></a>

```math
 \partial \mathfrak r_{ij}=-\tfrac12 g_{ij}(p_i-p_j),\qquad
 \partial p_i=-\tfrac14\sum_{j\ne i}g_{ij}\mathfrak r_{ij}.
 \tag{L2}
```

For the second identity expand $p_i-p_j=\mathfrak r_{ij}+\tfrac12\sum_{k\ne i,j}(\mathfrak r_{ik}-\mathfrak r_{jk})$. The extra terms cancel in pairs by

```math
 g_{ij}(\mathfrak r_{ik}-\mathfrak r_{jk})+g_{ik}(\mathfrak r_{ij}-\mathfrak r_{kj})=0 .
```

Indeed $g_{ij}=4z_i z_j/(z_i-z_j)^2$ and the first term equals
$-8z_i z_j z_k/[(z_i-z_j)(z_i-z_k)(z_j-z_k)]$, antisymmetric in $j,k$.

The single-bond identities in spin-half normalization are

```math
 \mathrm i[\mathbf S_i\cdot\mathbf S_j,S_i^3]=-C_{ij}^3,\qquad
 \mathrm i[\mathbf S_i\cdot\mathbf S_j,C_{ij}^3]=(S_i^3-S_j^3)/2 .
```

They follow from $\mathbf S_i\cdot\mathbf S_j=P_{ij}/2-1/4$ with $P_{ij}$ the swap. In $\mathrm i[G,Y]$ the three contributions on $i<j<k$ multiply the third components of $C_{ij}\times\mathbf S_k$, $C_{jk}\times\mathbf S_i$, $C_{ki}\times\mathbf S_j$. The coefficients are

```math
 g_{ij}(\mathfrak r_{jk}-\mathfrak r_{ik}),\qquad
 g_{jk}(\mathfrak r_{ij}-\mathfrak r_{ik}),\qquad
 g_{ik}(\mathfrak r_{ij}+\mathfrak r_{jk}).
```

Each equals $8z_i z_j z_k/[(z_i-z_j)(z_i-z_k)(z_j-z_k)]$. The three vector products sum to zero since the three sites commute with each other. Consequently

<a id="eq-l3"></a>

```math
 \begin{aligned}
 \mathrm i[G,Q]&=-\sum_{i<j}g_{ij}(p_i-p_j)C_{ij}^3
       +\frac{\mathrm i}{2}\sum_{i<j}g_{ij} \mathfrak r_{ij}(S_i^3-S_j^3),\\
 \partial Q&=-\tfrac12[G,Q].
 \end{aligned}
 \tag{L3}
```

For the last line multiply the first by $\mathrm i/2$ and use [(L2)](#eq-l2), including the opposite signs for the two ends of each pair. The same commutator equation holds for each total spin since $G$ is rotationally invariant. Both sides are derivations, so the trace $F$ of every indicated word satisfies $\partial F=0$.

To see why this single equation suffices, take $q_j=z_j/z_{j+1}$ for $1\le j<N$. For $i<j$ the ratio $z_i/z_j$ is the product $q_i\cdots q_{j-1}$. Thus $F$ is rational in the $q_j$ and analytic at their common origin. There $\mathfrak r_{ij}=-1$ for $i<j$ and $p_i=i-(N+1)/2$. On functions of the ratios,

```math
 \partial=\sum_{j=1}^{N-1}(p_j-p_{j+1})q_j\partial_{q_j},
 \qquad p_j-p_{j+1}=-1+O(|q|).
```

If $F-F(0)$ had a lowest nonzero homogeneous Taylor term $F_m$ of degree $m>0$, the degree-$m$ term of $\partial F$ would be $-mF_m$. This proves constancy first near zero and then everywhere the rational expressions are defined.

<a id="sec-15-2"></a>

### 15.2 Comparing the ring and the equally spaced fields

Take $z_j=e^{-2\pi\mathrm i j/N}$. Then $\mathrm i \mathfrak r_{ij}=\cot(\pi(j-i)/N)$ and every $p_i$ vanishes by pairing opposite displacements. Thus $\pi Q/N$ equals

```math
 J_N^3=\frac{\pi}{N}\sum_{i<j}\cot\left(\frac{\pi(j-i)}N\right)C_{ij}^3.
```

At the common origin of the ratios the same matrix expression becomes

```math
 A_N+B_N,\qquad
 A_N=\sum_j v_j S_j^3,\quad
 v_j=\frac\pi N\left(j-\frac{N+1}{2}\right),\quad
 B_N=-\frac{\mathrm i\pi}N\sum_{i<j}C_{ij}^3 .
```

Let $s_N^\pm=N^{-1/2} S_{\rm tot}^\pm$ and $`\operatorname{ad}_A X=[A,X]`$. Applying the trace identity to each term of the expanded commutators yields, for every integer $n\ge0$,

<a id="eq-l4"></a>

```math
 \varpi_N\!\left(s_N^-\,\operatorname{ad}_{J_N^3}^{\,n}s_N^+\right)
   =\varpi_N\!\left(s_N^-\,\operatorname{ad}_{A_N+B_N}^{\,n}s_N^+\right).
 \tag{L4}
```

In particular this comparison requires no unitary conjugacy with the generally non-Hermitian matrix on the right.

We give the sector estimates used on both sides. For $T=\sum_{i<j}a_{ij} C_{ij}^3$ put $M^2=\max_i\sum_{j\ne i}|a_{\min(i,j),\max(i,j)}|^2$. On the tracial Hilbert space of the finite system,

<a id="eq-l5"></a>

```math
 \|\operatorname{ad}_T X\|_2\le C_b M\|X\|_2
 \quad\text{if } X \text{ has at most } b \text{ occupied sites in every Pauli word.}
 \tag{L5}
```

The image has at most $b+1$ occupied sites. In the part adding a site, each output word admits at most $C_b$ choices of the new position, the other acting position and the Pauli letters. They determine the input. The squared coefficients of transitions from each input sum to at most $C_b M^2$ before duplicates are combined. Cauchy-Schwarz on each output proves the estimate for that part. The removal part is the adjoint of the addition part for $T^\dagger$. These exhaust the nonzero commutators since exactly one endpoint has an occupied letter anticommuting with the acting letter. This proof does not require translation invariance.

In [(L5)](#eq-l5) the value of $M$ for $B_N$ is $O(N^{-1/2})$. The one-site commutator $`\operatorname{ad}_{A_N}`$ preserves each occupied set and has norm at most $b\max_j|v_j|$ on this sector. In a product of $n$ commutators starting at $s_N^+$ only sizes up to $n+1$ are involved. Thus for fixed $n$ dropping $B_N$ on the right of [(L4)](#eq-l4) costs $O_n(N^{-1/2})$, by telescoping powers and $`\|s_N^\pm\|_2^2=1/2`$. Since $[A_N,S_j^+]=v_j S_j^+$, the right side is

<a id="eq-l6"></a>

```math
 \frac1{2N}\sum_{j=1}^N v_j^n+O_n(N^{-1/2})
          \ \longrightarrow\ \frac1{2\pi}\int_{-\pi/2}^{\pi/2}v^n\,dv .
 \tag{L6}
```

<a id="sec-15-3"></a>

### 15.3 Passing the moments to the line

The left side of [(L4)](#eq-l4) tends to $`(s^+,D_*^n s^+)`$. To verify this, first truncate on the ring to shorter circular bond distance at most $m$, and on the line to distance at most $m$. At shorter distance $r\le N/2$ the magnitude of the ring coefficient is at most $1/r$ since $0\le(\pi r/N)\cot(\pi r/N)\le1$. Thus the discarded ring terms have $M\le C/\sqrt m$ in [(L5)](#eq-l5), with a uniform bound on the full coefficients. The line has the same sector estimates by [Section 14.1](#sec-14-1) of the propagation proof. Telescoping the powers shows that truncation changes either moment by at most $C_n/\sqrt m$, uniformly in $N$.

For fixed $m,n$ and $N>4(n+1)m$, one may start the nested commutators at $S_0^+$ on the ring by translation invariance. Indeed the two total-spin normalizations in [(L4)](#eq-l4) cancel the sum over the initial site. Each commutator can enlarge the support by at most $m$ on each side, so the result lifts to the interval $[-nm,nm]$ on the line. The remaining sum of trace pairings with $S_j^-$ only sees sites in this interval. A directed bond crossing the ring seam has the same coefficient in lifted coordinates by the periodicity of the cotangent and the antisymmetry of $C_{ij}$. For each fixed positive lifted displacement $r\le m$ the coefficient tends to $1/r$. We have a finite calculation, which therefore tends to the zero-momentum pairing on the line at this cutoff. Sending $m$ to infinity gives the claimed moment convergence.

By [(L4)](#eq-l4)–[(L6)](#eq-l6), every moment of the probability measure in [(L1)](#eq-l1) agrees with that of the stated uniform law. Its even moments bound the mass outside any larger interval by Markov's inequality with arbitrarily high powers. Compact support and polynomial approximation now give [(L1)](#eq-l1). A spin rotation by $\pi$ about the first axis takes $s^+$ to $s^-$ and $`D_*`$ to $`-D_*`$, preserving the uniform law.

<a id="sec-16"></a>

## 16. Transport of ordered spin pairs near the inverse-square endpoint

Let $t\to\infty$ with $\kappa\sqrt t\to0$ and use $J=1$, including $\kappa=0$ by continuity. The parameter $u$ denotes macroscopic time, so Heisenberg evolution is $e^{iut L}$ with $L=[H,\cdot]$. Unless an observable-space fiber is indicated explicitly, $L$ acts on the zero-momentum trace space per site. Write $\theta_x$ for translation, $S^\pm=S^1\pm iS^2$ and $s^\pm=S_0^\pm$ in the anchored Pauli-word space $\mathcal K$. The norms are $`\|s^\pm\|^2=1/2`$. All products representing translation sums are centered by subtracting their trace before passage to the per-site space.

This argument lifts the one-spin result to two independent slots. For a fixed $A>0$ and a smooth function $\phi$ supported in a bounded interval of $[0,\infty)$, one example is

```math
 Z_{At}=\sum_x\sum_{r\ge1}\phi(r/(At))\,(S_x\times S_{x+r})^3.
```

With $w(y)=\operatorname{sgn}(y)\phi(|y|/A)$ one has

<a id="eq-a1"></a>

```math
          \frac{Z_{At}}{\sqrt t}
             =\frac i{2\sqrt t}\sum_{x,r}w(r/t)
                            S_x^+ S_{x+r}^- .                     \tag{A1}
```

The sign follows from $(S_i\times S_j)^3=i(S_i^+ S_j^- - S_i^- S_j^+)/2$. Thus it suffices to use the charge $+1$ slot first and the charge $-1$ slot second, allowing both signs of the separation. We give a norm statement including passage through zero separation.

<a id="sec-16-1"></a>

### 16.1 One-spin inputs

We use [the velocity construction](#sec-14). In the notation of that argument take $`D_*`$ of [(V1)](#eq-v1), $Q_t^3=Q(t)$ with $\phi_0$ the cutoff of its [Section 14.3](#sec-14-3), and $L_t^{\rm cut}=L_{\kappa,\le t}$. Formula [(A2)](#eq-a2) below is [(V6)](#eq-v6), and [(A3)](#eq-a3) is [(V3)](#eq-v3).

We specify the inputs from the one-spin proof so that momentum signs and domain requirements are explicit. Let $Q_t^3$ be its Yangian operator with coefficients $`\tanh\kappa\,\coth(\kappa r)\,\phi_0(r/t)`$, with $\phi_0$ a fixed smooth compactly supported cutoff equal to one near zero. Write $D_t=[Q_t^3,\cdot]$, on observables or on their fibers, and let $`D_*`$ be the self-adjoint limiting commutator in the zero fiber for the $1/r$ kernel. Let $\mathcal C_\pm$ be the closures of the polynomial spans of $s^\pm$ under $`D_*`$, and denote the self-adjoint restrictions by $D_\pm$. We use that the polynomial spans are cores for these restrictions. For example the one-spin bound $`\|D_*^n s^\pm\|\le C^n n!`$ suffices by the analytic vector theorem on each span. The resulting self-adjoint closures agree with the restrictions since their nonreal resolvents agree with the full resolvent on these subspaces. The two spaces are orthogonal by their distinct charges under rotations about the third axis.

Truncate the Hamiltonian to bonds of length $\le\lfloor t\rfloor$ and denote the corresponding commutator by $L_t^{\rm cut}$. Put

```math
             X_{n,t}^{\pm}=D_t^n S_0^\pm,\qquad
             x_n^\pm=D_\pm^n s^\pm .
```

The input is the following convergence of anchored fiber vectors at each fixed $n$, locally bounded in $p$ and pointwise in $p$,

<a id="eq-a2"></a>

```math
 \begin{aligned}
  X_{n,t}^{\pm}(p/t)&\longrightarrow x_n^\pm ,\\
  \big(t L_t^{\rm cut} X_{n,t}^{\pm}\big)(p/t)
                         &\longrightarrow \pm p\,x_{n+1}^\pm.
 \end{aligned}                                                   \tag{A2}
```

The convention for the transform is $X(k)=\sum_a e^{-ika}X_a$ for the coefficient vector of words anchored at $a$. Both types of observables in [(A2)](#eq-a2) have bounded numbers of occupied sites and support in $[-C_n t,C_n t]$, with $C_n$ depending on the fixed degree. A scalar term, if present, is removed. In fact each has nonzero spin charge.

For clarity the truncation is harmless on any fixed finite set of occupied-site sectors, uniformly in momentum. For words with at most $b$ occupied sites,

<a id="eq-a3"></a>

```math
           \|(L-L_t^{\rm cut})V\|
             \le C_b\Big(\sum_{r>t} h_r^2\Big)^{1/2}\|V\|
             \le C_b t^{-3/2}\|V\|,                             \tag{A3}
```

where $h_r=\sinh^2\kappa/\sinh^2(\kappa r)\le r^{-2}$. For the part increasing the occupied-site count, each output has at most $C_b$ possible inputs with specified acting bond, since the added site and the other endpoint are in the output. This remains true after folding to anchored words with the momentum phases. Cauchy-Schwarz over these choices and summing the squares of the bond coefficients for each input gives [(A3)](#eq-a3). The decreasing part is the adjoint between neighboring size sectors, and these are the only two possibilities by the Pauli commutator. In particular [(A2)](#eq-a2) follows just as well with the cut if the uncut convergence has already been proved.

<a id="sec-16-2"></a>

### 16.2 A product estimate including coincident sites

For $f\in C_c^\infty(\mathbb R)$ in the momentum variable let

```math
 b_{t,f}(r)=t^{-1/2}\int f(p)e^{ipr/t}\frac{dp}{2\pi},
 \qquad
 \mathcal B_{t,f}(X,Y)=
           \sum_{x,r} b_{t,f}(r)\,(\theta_x X)(\theta_{x+r}Y).
```

Centering is understood. For two centered finite observables supported in $[-Ct,Ct]$ and having degree at most $b$ in occupied sites, we claim

<a id="eq-a4"></a>

```math
 \begin{aligned}
 \|\mathcal B_{t,f}(X,Y)\|\le C_{b,C}
 \bigg[&
   \left(\int |f(p)|^2\|X(-p/t)\|^2\|Y(p/t)\|^2\frac{dp}{2\pi}\right)^{1/2}\\
   &+\int |f(p)|\,\|X(-p/t)\|\,\|Y(p/t)\|\frac{dp}{2\pi}
 \bigg] .
 \end{aligned} \tag{A4}
```

Here $t$ is large enough that the support of $f$ lies inside $(-\pi t,\pi t)$. The bound is independent of the number of word shapes in the two observables. No uniformity in the degree is claimed.

For anchored word shapes $P,Q$ write $d$ for the offset of the anchor of $Q$ from that of $P$ after multiplying the translated observables. Before the two words are multiplied, their coefficient at this offset is

<a id="eq-a5"></a>

```math
         c_d(P,Q)=\frac1{\sqrt t}\int
            f(p)e^{ipd/t} X(-p/t)_P Y(p/t)_Q\,\frac{dp}{2\pi}.
 \tag{A5}
```

Indeed if the original anchors in $X,Y$ are $a,b'$ then $r=d+a-b'$. Parseval gives the square of the first term of [(A4)](#eq-a4) upon summing $|c_d(P,Q)|^2$ over all $P,Q,d$. For disjoint supports any product word can arise from at most $2^{2b}$ assignments of its occupied sites to the two factors. This proves the requisite bound for that part.

For the intersecting supports use the integral in [(A5)](#eq-a5) before summing over the outputs. At fixed $p$ choose one shared site, for example the leftmost shared site, and reanchor there before folding the output back to a translation class. There are at most $b^2$ choices of the indices of this site in the two ordered words. With these indices fixed, reanchoring the two words preserves the individual coefficient square sums. The phase $e^{ipd/t}$ has modulus one.

We give explicitly the estimate before folding, since multiplication can remove all evidence of the shared sites. For each fixed pattern of the two lists of occupied sites, record which positions are shared and which labels coincide at a shared position. There are only boundedly many such patterns and label choices for bounded $b$. For a particular output with positions still referred to the chosen origin, the visible positions split into positions $U$ exclusive to the first factor, $V$ exclusive to the second, and $U_{12}$ shared but surviving with a changed label. The hidden positions $Z$ are shared with equal labels and disappear. Up to phases the coefficient is bounded by

```math
                    \sum_Z |x(U,U_{12},Z)|\,|y(V,U_{12},Z)|.
```

Here $x,y$ are the two reanchored coefficient arrays at momenta $-p/t,p/t$. Unallowed patterns can be omitted, and including extra terms in the upper bound causes no problem. By Cauchy-Schwarz in $Z$, summing the squared bound over $U,V,U_{12}$ gives at most $`\|x\|^2\|y\|^2`$. Indeed one first sums independently in $U,V$ at fixed $U_{12}$, then uses the product of the two sums over $U_{12}$. This also covers a hidden origin. A constant output is removed by centering.

Each nonempty output lies in $[-2Ct,2Ct]$ relative to the chosen origin. Folding translations onto one anchored word can therefore cost at most $C'\sqrt t$ in norm, by Cauchy-Schwarz. This is exactly compensated by the $t^{-1/2}$ in [(A5)](#eq-a5). Integrating the resulting bound proves the second term of [(A4)](#eq-a4). For fixed observables of bounded support independent of $t$ the folding cost is bounded, so the entire intersecting part tends to zero.

<a id="sec-16-3"></a>

### 16.3 The limiting norm of the products

Suppose $X_t,Y_t$ have the support and degree bounds of [(A4)](#eq-a4), with charges $+1,-1$ respectively. Suppose $X_t(-p/t),Y_t(p/t)$ converge on compact momentum intervals to $x(p),y(p)$ in $\mathcal K$, pointwise with locally uniform norm bounds. In our applications the limits are constant vectors or fixed vectors times $\pm p$. For any finite linear combination with these properties,

<a id="eq-a6"></a>

```math
 \lim_{t\to\infty}\left\|\sum_j\mathcal B_{t,f_j}(X_{j,t},Y_{j,t})\right\|
   =\left\|\sum_j f_j(p)x_j(p)\otimes y_j(p)\right\|
                    _{L^2(dp/(2\pi),\,\mathcal K\otimes\mathcal K)} .
 \tag{A6}
```

In stating [(A6)](#eq-a6) it is enough to take the indicated polynomial limits, as we do here.

First consider fixed finite-word shapes as factors. On replacing $b_{t,f}$ by its restriction to $|r|>M$, where $M$ is any sufficiently large constant for these shapes, the error tends to zero by [(A5)](#eq-a5) or direct inspection. In the norm square of the remaining product sum, factors in one pair have supports far apart. A configuration can contribute only when both centers have partners in the other pair, since each factor is centered. A center can have only one partner, and the trace factors into the two corresponding pair traces. An exchanged pairing vanishes because the two factors have opposite charges. Thus the norm square is obtained by pairing like slots only. Equivalently in [(A5)](#eq-a5) the widely separated clusters have a unique left-right decomposition, and reversing the two slots is orthogonal by charge. The paired norm is exactly the Parseval expression for the tensor product in [(A5)](#eq-a5), up to the vanishing contribution of bounded offsets. This argument also applies to inner products between terms in a finite sum, taking $M$ large for all of them. Shapes may be projected to their specified spin charge since global rotations about the third axis preserve the occupied set.

For the general factors, first approximate each limiting vector by a finite-word vector of the same charge, retaining any polynomial momentum multiplier. For a factor with limit $P(p)x$ the comparison with a fixed approximate vector $x'$ uses [(A4)](#eq-a4) with the difference of its fiber and $P(p)x'$ inside the bounds. This is valid by the very proof of [(A4)](#eq-a4), which uses only the coefficient arrays inside [(A5)](#eq-a5), allowing scalar momentum multipliers. Equivalently the polynomial can be moved onto $f$. The approximating vector is realized by a fixed linear combination of words anchored at zero. The limiting vectors have bounded degree, since the fibers before the limit have bounded degree. We may thus use a common $b,C$ for each fixed finite list and every required accuracy, with the threshold for $t$ depending on the fixed word supports. Dominated convergence in [(A4)](#eq-a4) and then passage to arbitrarily accurate approximants prove [(A6)](#eq-a6). In particular, all contributions from coincident supports disappear in this limit. The constant depending on the degrees in [(A4)](#eq-a4) does not enter [(A6)](#eq-a6).

<a id="sec-16-4"></a>

### 16.4 The two-slot propagator

On

```math
       \mathscr H=L^2(\mathbb R,dp/(2\pi),\mathcal C_+\otimes\mathcal C_-)
```

use the self-adjoint multiplication operator

<a id="eq-a7"></a>

```math
             \mathsf G=-p(D_+\otimes1+1\otimes D_-),               \tag{A7}
```

defined by the joint spectral calculus. A core $\mathscr K$ consists of finite sums of $f(p)x_n^+\otimes x_m^-$ with $f\in C_c^\infty(\mathbb R)$. In fact first truncate simultaneously in $p$ and in the two spectral variables of $D_\pm$. These truncations converge in graph norm by dominated convergence. On a bounded spectral box finite sums of simple tensors approximate in norm and hence graph norm. Each cut vector in an individual slot can then be approximated in its own graph norm by the one-slot core, and the momentum factors by smooth functions of bounded support. On simple tensors these approximations converge in the graph norm of [(A7)](#eq-a7).

Lift a core vector by linearity on any fixed representation,

```math
       [f(p)x_n^+\otimes x_m^-]_t
                      =\mathcal B_{t,f}(X_{n,t}^+,X_{m,t}^-).
```

Different finite representations give differences tending to zero by [(A6)](#eq-a6). In particular a lift can be chosen on each finite list of core vectors consistently with linear combinations. For $F\in\mathscr K$ we have

<a id="eq-a8"></a>

```math
        \|[F]_t\|\longrightarrow\|F\|,\qquad
        \|tL [F]_t-[\mathsf G F]_t\|\longrightarrow0 .           \tag{A8}
```

For the second statement, [(A3)](#eq-a3) allows replacement by $L_t^{\rm cut}$ since the lifted vector has bounded degree and norm at fixed core data. Apply the derivation to the two factors in order. Formula [(A2)](#eq-a2) at $-p$ in the positive slot and $p$ in the negative slot gives $-p x_{n+1}^+$ and $-p x_{m+1}^-$ respectively. Thus [(A6)](#eq-a6) applied to the difference gives the second assertion with precisely the sign in [(A7)](#eq-a7). The product rule is legitimate on finite partial sums and passes to the full sums in relative offsets by the rapid decay of $b_{t,f}$ at fixed $t$. Alternatively $L_t^{\rm cut}$ is bounded on each fixed finite collection of size sectors.

Here is the precise strong-limit meaning when the spaces differ. A family $U_t$ represents $U\in\mathscr H$ if

```math
                  \lim_{t\to\infty}\|U_t-[F]_t\|
                           =\|U-F\|\quad(F\in\mathscr K).
```

It suffices to have arbitrarily good approximations by core vectors in both norms in the limit superior, by [(A8)](#eq-a8) and the triangle inequality. If $U_t$ represents $U$, then

<a id="eq-a9"></a>

```math
                   e^{iutL}U_t\quad\text{represents}\quad
                   e^{iu\mathsf G}U                              \tag{A9}
```

for every fixed $u$. The approximations may be made uniformly on bounded intervals of $u$.

For completeness, start with $U\in\mathscr K$. The exact curve $H(u)=e^{iu\mathsf G}U$ is continuously differentiable in norm and continuous in graph norm. On a fixed bounded interval containing zero, interpolate it by a polygonal curve through a fine mesh of times including zero. Approximate each of the finitely many sampled values by a core vector with graph error at most the square of the mesh length, taking $U$ exactly at zero. For a uniform mesh on each side of zero the resulting curve $h$ approximates $H$ uniformly in graph norm, and $h'$ approximates $H'$ uniformly away from the finitely many vertices. This follows from uniform continuity of the derivative and the error in the difference quotients. In particular $`\|h'-i\mathsf G h\|`$ is uniformly small on every open segment. Lift by the same linear interpolation between the selected representatives. For this fixed mesh, [(A8)](#eq-a8) gives convergence of the lifted defects in norm to the norms of the corresponding defects of $h$, uniformly on each segment since only a finite list with bounded scalar coefficients is used. By Duhamel the evolved initial lift stays within the time integral of the lifted defect from the lifted polygonal curve. Taking $t\to\infty$ first and then refining the mesh proves [(A9)](#eq-a9) on the core. Density and unitarity prove it for the stated families. No growth estimate for a product bound with the approximation degree is needed.

<a id="sec-16-5"></a>

### 16.5 Interpretation for the area

For $w$ as in [(A1)](#eq-a1), put $`\widehat w(p)=\int e^{-ipy}w(y)\,dy`$. The initial vector $Z_{At}/\sqrt t$ represents

```math
                 U(p)=\frac i2\,\widehat w(p)s^+\otimes s^- .
```

Indeed for the two bare spins, the products at different nonzero signed offsets are orthogonal in the per-site norm, including opposite offsets by the spin charges. Their squared norms are $1/4$. The centered term at zero has bounded norm. Thus for any $f\in C_c^\infty(\mathbb R)$ the error on replacing the sampled $w$ by the inverse transform of $f$ has squared norm tending to $`\frac1{16}\int|\widehat w-f|^2\,dp/(2\pi)`$ by Riemann sums and Plancherel. A jump at zero is immaterial. By [(A9)](#eq-a9),

<a id="eq-a10"></a>

```math
       e^{iutL}\frac{Z_{At}}{\sqrt t}
        \quad\text{represents}\quad
         \frac i2\,\widehat w(p)
              (e^{-iup D_+}s^+)\otimes(e^{-iup D_-}s^-).         \tag{A10}
```

The same argument permits any compactly supported bounded piecewise smooth signed separation weight, or the corresponding positive and negative charge order chosen consistently.

More explicitly let $\nu_\pm$ denote the spectral probability measures of $D_\pm$ in the normalized vectors $`\sqrt2\,s^\pm`$. The limit of the squared displacement in per-site norm is

<a id="eq-a11"></a>

```math
 \lim_t \left\|(e^{iutL}-1)\frac{Z_{At}}{\sqrt t}\right\|^2
   =\frac1{16}\iint
        \int_{\mathbb R}
           |w(y-u(v_++v_-))-w(y)|^2\,dy\,
                          d\nu_+(v_+)d\nu_-(v_-).                \tag{A11}
```

This follows from [(A10)](#eq-a10), joint spectral calculus and Plancherel. In terms of the two physical one-spin velocity operators $D_+$ and $-D_-$, the random variable $v_++v_-$ is their velocity difference. A spin rotation by $\pi$ around the first axis exchanges the two initial vectors and sends $`D_*`$ to $`-D_*`$, so the physical velocities are independent draws from the same distribution. The single-spin distribution is symmetric as well by spatial reflection. In particular the ordered pair retains both velocity labels even when their macroscopic positions cross.

<a id="sec-17"></a>

## 17. Exact loss of current memory in the intermediate window

Use unit exchange, the conventions of [the uniform bounds](#sec-9) and the thermodynamic limit at every fixed $\kappa,t$. Let $\kappa\downarrow0$ and take times with

```math
              \kappa t\longrightarrow\infty,\qquad
              \kappa^2 t\longrightarrow0 .
```

Then

<a id="eq-s1"></a>

```math
 \boxed{\displaystyle
 V_\kappa-C_\kappa(t)\ \sim\ \frac{\pi}{24}\kappa^2 t,\qquad
 V_\kappa-\frac{M_2(t)}{t^2}\ \sim\ \frac{\pi}{72}\kappa^2 t .}
                                                                  \tag{S1}
```

Here $`V_\kappa=\|\mathcal J\|^2`$ can equivalently be replaced by $\pi^2/48$ because their difference is $O(\kappa)$. The corresponding spectral tail is

<a id="eq-s2"></a>

```math
 \boxed{\displaystyle
   \mu_\kappa(\{|\omega|>\Omega\})\sim\frac{\kappa^2}{12\Omega}
       \quad\text{if}\quad \kappa^2\ll\Omega\ll\kappa .}          \tag{S2}
```

The double inequalities in [(S2)](#eq-s2) mean strict separation in ratio. There is no assumption of a density for $\mu_\kappa$. These asymptotics describe the initial loss at times large compared with the interaction length and small compared with the crossover time. They do not assume existence of a scaling function at the crossover.

<a id="sec-17-1"></a>

### 17.1 From a microscopic rotation to a relative velocity

Put $\tau=\tanh\kappa$ and use the unscaled cutoff $\phi$ from [(Y4)](#eq-y4) of [the lower proof](#sec-4). Let

```math
 Z_R=\sum_{i<j}\phi((j-i)/R) C_{ij}^3,\qquad
 Q_R=\sum_{i<j}\tau\big(\coth(\kappa(j-i))-1\big) C_{ij}^3+\tau Z_R .
```

Thus $Q_R$ differs slightly from the generator used to prove the propagation limit. By [Section 4.6](#sec-4-6) of that proof of the lower bound and [(Y6)](#eq-y6),

```math
   \|Q_R-\tau Z_R-\mathcal J\|\le C\sqrt\kappa,\qquad
   \|L Q_R\|\le C\tau/\sqrt R .
```

Write $\Delta_t=e^{itL}-1$. For $R=At$ this gives

<a id="eq-s3"></a>

```math
 \left|\frac{\|\Delta_t\mathcal J\|}{\tau\sqrt t}
                 -\frac{\|\Delta_t Z_{At}\|}{\sqrt t}\right|
         \le C\left((\kappa t)^{-1/2}+A^{-1/2}\right).            \tag{S3}
```

At fixed $A$ the second term on the left has a limit. In fact put $f_A(y)=\operatorname{sgn}(y)\phi(|y|/A)$, assigning zero at zero, and let $v,w$ be independent with the velocity distribution of [the single-spin propagation theorem](#sec-14). By [the two-slot limit](#sec-16) and symmetry of that distribution,

<a id="eq-s4"></a>

```math
 \lim \frac{\|\Delta_t Z_{At}\|^2}{t}
    =\frac{1}{16}\,\mathbb E\int_{\mathbb R}
            |f_A(y+v-w)-f_A(y)|^2\,dy .                           \tag{S4}
```

The factor is $`|i/2|^2 \|s^+\|^2\|s^-\|^2=1/16`$. Independence in this expectation results from a tensor product in the limiting norm. It is not an assumption about quasiparticles.

As $A\to\infty$, the integral for a fixed displacement $d=v-w$ tends to $4|d|$. On the interval where the arguments have opposite sign, both cutoffs eventually equal one. The integral on the remaining two rays is $O(d^2/A)$ by the derivative bound and compact support of the cutoff. For dominated convergence one can bound the full integral by $C |d|$, using the bounded supremum and uniformly bounded total variation of $f_A$. By [the velocity law](#sec-15), $v,w$ are uniform on $[-\pi/2,\pi/2]$, so $\mathbb E|v-w|=\pi/3$. Taking the successive limits in [(S3)](#eq-s3) gives

```math
             \frac{\|\Delta_t\mathcal J\|^2}{\kappa^2t}
                                 \longrightarrow\frac{\pi}{12}.
```

Use $`V_\kappa-C_\kappa(t)=\|\Delta_t\mathcal J\|^2/2`$. The second assertion of [(S1)](#eq-s1) follows by integrating the first against $2(1-u)$ for times $ut$, $0\le u\le1$, using the uniform linear bound in [(R1)](#eq-r1) and $`2\int_0^1(1-u)u\,du=1/3`$.

<a id="sec-17-2"></a>

### 17.2 Frequency interpretation

Set $t=1/\Omega$ in the stated regime. Define a symmetric measure $\lambda_\kappa$ by pushing $\mu_\kappa/(\kappa^2t)$ forward under $\omega\mapsto t\omega$. By [(S1)](#eq-s1) and [(R1)](#eq-r1),

```math
 \int(1-\cos(ux))\,d\lambda_\kappa(x)
     \longrightarrow\frac{\pi}{24}|u|,\qquad
 \int(1-\cos(ux))\,d\lambda_\kappa(x)\le C |u| .
```

The limiting function is the same integral for $dx/(24x^2)$, by $`\int_{\mathbb R}(1-\cos y)y^{-2}\,dy=\pi`$ (or Plancherel for an interval). For a smooth even test function $g$ compactly supported away from zero, use

```math
       g(x)=-\int_{\mathbb R}\widehat g(u)(1-\cos(ux))
                                               \,\frac{du}{2\pi}
```

since $g(0)=0$. The uniform bound justifies integration and dominated convergence. Odd tests integrate to zero. This proves vague convergence on $`\mathbb R\setminus\{0\}`$. By [(R8)](#eq-r8), $`\lambda_\kappa(\{|x|\ge M\})\le C/M`$ uniformly. Approximation on bounded intervals, using that the limit has no atom at $\pm1$, and then this tail bound give $`\lambda_\kappa(\{|x|>1\})\to1/12`$. This proves [(S2)](#eq-s2).

<a id="sec-18"></a>

## 18. A microscopic scaling function for the onset of the loss

This calculation joins the short-time quadratic law and [the linear loss](#sec-17) with an explicit function at times of order $1/\kappa$. The order-one loss occurs later, on the scale $1/\kappa^2$ in [the uniform theorem](#sec-9). Let $v,w$ be independent uniform variables on $[-\pi/2,\pi/2]$ and set

<a id="eq-o1"></a>

```math
 \begin{aligned}
 F(x)&=\coth x-x\operatorname{csch}^2x,\qquad F(0)=0,\\
 H(u)&=\frac1{32}\mathbb E\int_{\mathbb R}
                      |F(x+u(v-w))-F(x)|^2\,dx .
 \end{aligned}                                                   \tag{O1}
```

Then for **every** sequence $\kappa\downarrow0$, $t>0$, $\kappa^2t\to0$, in unit exchange normalization,

<a id="eq-o2"></a>

```math
             V_\kappa-C_\kappa(t)\ \sim\ \kappa H(\kappa t).
                                                                    \tag{O2}
```

The positive function for $u>0$ satisfies

<a id="eq-o3"></a>

```math
 \begin{aligned}
        H(u)&\sim \frac{\pi^2}{24}
                \left(\frac13-\frac{\pi^2}{45}\right)u^2
                                       &&(u\downarrow0),\\
        H(u)&\sim\frac{\pi}{24}u       &&(u\to\infty).
 \end{aligned}                                                    \tag{O3}
```

This is a relative asymptotic, including when the loss is smaller than $\kappa$. It concerns the difference from the actual equal-time value $V_\kappa$.

<a id="sec-18-1"></a>

### 18.1 A smooth ordered spin pair

First suppose that $u=\kappa t$ tends to a finite nonzero number $u_0$. Write $T=1/\kappa$. Apply the pair limit equation [(A11)](#eq-a11) with large parameter $T$ and macroscopic time $u$. Its hypotheses hold because $\kappa\sqrt T\to0$. Use $R=AT$ for fixed large $A$ and the $Q_R$ from [(S3)](#eq-s3). The coefficient on $C_{i,i+a}^3$ of $Q_R-\mathcal J$ is

```math
          q_a=\tau[\coth(\kappa a)-1+\phi(\kappa a/A)]-a h_a .
```

Define the odd function

```math
        F_A(x)=F(x)-\operatorname{sgn}(x)[1-\phi(|x|/A)] .
```

The replacement of $q_a$ by $\kappa F_A(\kappa a)$ costs $o(\sqrt\kappa)$ in per-site norm. Indeed $|\tau-\kappa|\le C\kappa^3$, $|\sinh^2\kappa-\kappa^2|\le C\kappa^4$. For $a\le1/\kappa$ the coefficient error is at most $C\kappa^2/a$. For $a>1/\kappa$ it is bounded by

```math
       C\kappa^3\left[{\bf1}_{\kappa a\le 2A}
                       +(1+\kappa a)e^{-2\kappa a}\right].
```

The result follows by summing squares. The fixed function $F_A$ decays exponentially up to a linear prefactor. The compact-support restriction in [(A11)](#eq-a11) is removed by truncating it first on $|x|\le M$, since the scaled input error is controlled by the $L^2$ tail via Riemann sums and unitarity.

Thus with $\Delta_t=e^{itL}-1$,

```math
       \lim_{\kappa\to0}
         \frac{\|\Delta_t(Q_R-\mathcal J)\|^2}{\kappa}
          = \frac1{16}\mathbb E\int
               |F_A(x+u_0(v-w))-F_A(x)|^2\,dx .
```

Here $\kappa/\sqrt\kappa=T^{-1/2}$ is the factor of [(A1)](#eq-a1). By [(Y6)](#eq-y6), $`\|\Delta_t Q_R\|/\sqrt\kappa\le C|u|/\sqrt A`$. The translation difference of $F_A-F$ by $d$ has $L^2$ norm at most $C|d|/\sqrt A$ by its derivative. Send $A\to\infty$ and use $`V_\kappa-C_\kappa(t)=\|\Delta_t\mathcal J\|^2/2`$. This proves [(O2)](#eq-o2) in the stated finite nonzero regime. The same proof works for arbitrary fixed negative $u_0$ by evenness.

<a id="sec-18-2"></a>

### 18.2 The two ends of the function

The function $F$ is smooth and strictly increasing from $-1$ to $1$. Its derivative is $2(x\coth x-1)\operatorname{csch}^2 x$, extended continuously at zero. Hence its translation differences are continuous in $L^2$, with norm at most $`|d|\,\|F'\|_2`$. Its difference from the sign function belongs to $L^2$. As $|d|\to\infty$ the squared norm of a translation difference is therefore asymptotic to $4|d|$, as for the sign function. It is bounded by $4|d|$ at all displacements by total variation and supremum. Since $\mathbb E|v-w|=\pi/3$ this proves the second line of [(O3)](#eq-o3), and [(S1)](#eq-s1) gives [(O2)](#eq-o2) if $\kappa t\to\infty$ and $\kappa^2t\to0$.

At zero the translation difference divided by its displacement converges to $F'$ in $L^2$. Hence, with $I=1/3-\pi^2/45$ evaluated in [the instantaneous variance calculation](#sec-8),

```math
      \lim_{u\to0}\frac{H(u)}{u^2}
       =\frac1{32}\mathbb E(v-w)^2\|F'\|_2^2
       =\frac1{32}\cdot\frac{\pi^2}{6}\cdot 8I
       =\frac{\pi^2}{24}I .
```

<a id="sec-18-3"></a>

### 18.3 No missing short-time weight

It remains to justify the relative assertion when $u=\kappa t\to0$, even if $t$ itself tends to zero or grows. Let $\rho_\kappa$ be the pushforward under $x=\omega/\kappa$ of $`\omega^2\,d\mu_\kappa(\omega)/\kappa^3`$. By the instantaneous variance calculation, its total mass tends to $m=\pi^2 I/12$. For each fixed $a>0$, [Section 18.1](#sec-18-1) gives

```math
  \int \operatorname{sinc}^2(ax/2)\,d\rho_\kappa(x)
          =\frac{2(V_\kappa-C_\kappa(a/\kappa))}{\kappa a^2}
          \ \longrightarrow\ \frac{2H(a)}{a^2}.
```

The right side tends to $m$ as $a\downarrow0$. The measures are therefore tight in the limit. Indeed for $|x|\ge4/a$ the kernel is at most $1/4$, so the limit superior of the mass there is at most $(4/3)(m-2H(a)/a^2)$. Consequently for **varying** $u\to0$, the integral of $\operatorname{sinc}^2(ux/2)$ tends to $m$ by uniform convergence on compact intervals. This proves [(O2)](#eq-o2) also in this regime. The three cases suffice by subsequences.

The same conclusion for the second moment is

```math
      V_\kappa-M_2(t)/t^2
                 \ \sim\ 2\kappa\int_0^1(1-b)H(b\kappa t)\,db .
```

Indeed [(O2)](#eq-o2) is uniform in relative error on $0<s\le t$ along the stated sequences, since a violating sequence of such $s$ would also satisfy $\kappa^2s\to0$. Integrate with the nonnegative triangular kernel.

<a id="sec-19"></a>

## 19. Closed onset formula and the spectrum of the current derivative

We evaluate the function in [the onset theorem](#sec-18). Set $J=1$. For $u\ne0$,

<a id="eq-e1"></a>

```math
 \boxed{\displaystyle
   H(u)=\frac1{24}\left[
      (1+u^{-2})\big(\pi u\coth(\pi u)-1\big)-\frac{\pi^2}{3}\right].}
                                                                  \tag{E1}
```

Use $H(0)=0$. The microscopic torque $i[H_\kappa,\mathcal J]$ has spectral measure $\omega^2 d\mu_\kappa(\omega)$. The finite measures obtained by dividing this measure by $\kappa^3$ and rescaling $x=\omega/\kappa$ converge weakly on the full real line to the density

<a id="eq-e2"></a>

```math
  \boxed{\displaystyle
      r(x)=\frac{x^2}{24}
        \left[\frac{1}{4\sinh^2(|x|/2)}+\log(1-e^{-|x|})\right] ,
         \qquad r(0)=\frac1{24}.}                                \tag{E2}
```

In particular, away from zero, the current spectral measure rescaled on this frequency axis and divided by $\kappa$ converges vaguely to $`r(x)\,dx/x^2`$. This does not assert a density of the prelimit measure. The order-one current mass has much lower typical frequency, of order $\kappa^2$, by [the threshold estimates](#sec-9).

<a id="sec-19-1"></a>

### 19.1 Fourier calculation

In this section the Fourier transform uses $e^{-ikx}$ and inverse measure $dk/(2\pi)$. For $F(x)=(x\coth x)'$ from [(O1)](#eq-o1),

<a id="eq-e3"></a>

```math
            \widehat{F'}(k)=\frac{\pi^2 k^2}{2\sinh^2(\pi k/2)} .
                                                                  \tag{E3}
```

One proof uses the elementary partial fractions

```math
            x\coth x=1+2\sum_{n\ge1}\frac{x^2}{x^2+\pi^2 n^2}.
```

For example this follows by taking the cosine series of $\cosh(xy)$ on $0\le y\le1$ and evaluating at $y=1$. The constant coefficient is $\sinh x/x$ and the others are $2(-1)^n x\sinh x/(x^2+\pi^2n^2)$. After two derivatives the partial-fraction series converges in $L^2(dx)$ since the $n$th term has norm $O(n^{-3/2})$ by dilation. For $a=\pi n$ the twice-differentiated term has transform $2\pi a k^2 e^{-a|k|}$ by the transform of $(x^2+a^2)^{-1}$. Sum the geometric derivative to obtain [(E3)](#eq-e3), with value two at zero.

Write $d=v-w$ for the difference of the two independent velocities in [(O1)](#eq-o1). Its density is $(\pi-|d|)/\pi^2$ on $[-\pi,\pi]$. By Plancherel for translation differences, equivalently integrating $F'$ over the displacement,

```math
       H(u)=\frac1{16}\mathbb E\int_{\mathbb R}
            \frac{1-\cos(kdu)}{k^2}|\widehat{F'}(k)|^2
                                               \frac{dk}{2\pi}.
```

Changing variables to $x=kd$ for $d\ne0$ gives

<a id="eq-e4"></a>

```math
   H(u)=\int_{\mathbb R}\frac{1-\cos(ux)}{x^2} r(x)\,dx,\qquad
   r(x)=\frac1{16\pi^3}\int_0^\pi
              d(\pi-d)|\widehat{F'}(x/d)|^2\,\mathrm d d .
                                                                  \tag{E4}
```

For $x>0$, substitute $y=\pi x/d$ to get

<a id="eq-e5"></a>

```math
 \begin{aligned}
       r(x)&=\frac{x^2}{64}\int_x^\infty
                    (y-x)\operatorname{csch}^4(y/2)\,dy\\
           &=\frac{x^2}{24}\sum_{n\ge1}(n-1/n)e^{-nx}.
 \end{aligned}                                                    \tag{E5}
```

Indeed $\operatorname{csch}^4(y/2)=\frac83\sum_{n\ge1}(n^3-n)e^{-ny}$, so the interchange of integral and sum is positive. Summing [(E5)](#eq-e5) proves [(E2)](#eq-e2), including the continuous value at zero. The total mass is $(\zeta(2)-\zeta(4))/6$. Substituting in [(E4)](#eq-e4) gives

```math
 H(u)=\frac1{12}\sum_{n\ge1}
                    (1-n^{-2})\frac{u^2}{n^2+u^2}.
```

Apply the same partial fractions at $\pi u$, using $\sum n^{-2}=\pi^2/6$. This proves [(E1)](#eq-e1).

<a id="sec-19-2"></a>

### 19.2 Identification of the spectral limit

Use the measures $\rho_\kappa$ of [Section 18.3](#sec-18-3) of the onset proof. They are symmetric and tight with uniformly bounded total mass for small $\kappa$. For each fixed $u$ the bounded continuous test function $(1-\cos(ux))/x^2$, defined as $u^2/2$ at zero, has integral tending to $H(u)$ by [(O2)](#eq-o2). Thus any weak subsequential limit has the same transform as [(E4)](#eq-e4). Two derivatives in $u$ give the cosine transform of the finite measure, using bounded second derivative of the test function. Uniqueness of Fourier transforms of finite measures gives [(E2)](#eq-e2) and convergence of the whole family. To recover the current measure on tests compactly supported off zero, divide the test by $x^2$.

<a id="sec-20"></a>

## 20. The first profile correction in the crossover regime

Use the spin normalization, Fourier sign and $J=1$ of [the one-spin proof](#sec-14). Write $s=\sqrt2 S_0^+$, so $`\|s\|=1`$. Let $\nu_0$ be the uniform probability measure on $[-\pi/2,\pi/2]$ from [the velocity law](#sec-15). A pair $v,w$ without other qualifications has product law $\nu_0\otimes\nu_0$. The microscopic generator at fixed macroscopic momentum $p$ is

```math
          G_t=itL_\kappa(p/t).
```

For fixed $p\in\mathbb R$, $u\ge0$, put $C_t(u,p)=(s,e^{uG_t}s)$. We obtain the expansion

<a id="eq-c1"></a>

```math
 \begin{aligned}
 C_t(u,p)&=\int e^{ipuv}\,d\nu_0(v)+\lambda^2 C_2(u,p)+o(\lambda^2),\\
 C_2(u,p)&=-\frac12\int_0^u
     \mathbb E\frac{(e^{ip(u-a)v}-e^{ip(u-a)w})
                    (e^{ipav}-e^{ipaw})}{|v-w|}\,da .
 \end{aligned} \tag{C1}
```

The meaning is the following nested limit, which does not assume existence of a crossover function at fixed positive $\lambda$. For each $\lambda>0$ take the limit superior of the absolute error as $t\to\infty$ and $\kappa\sqrt t\to\lambda$. That limit superior divided by $\lambda^2$ tends to zero as $\lambda\downarrow0$. The quotient in the integral is bounded near $v=w$ and extends by zero. In particular

```math
                    C_2(u,p)=\frac{\pi u^3}{36}\,p^2+O_u(p^4)
```

by $\mathbb E|v-w|=\pi/3$ and reflection symmetry. This last statement expands the coefficient function only.

We use the one-spin cyclic space, its ordered products and a graph approximation in which the velocity polynomial has fixed finite degree at the first limit. Two applications of Duhamel's identity make the only required two-slot evolution one at $\kappa\sqrt t\to0$. In particular no self-adjointness assumption about an infinite interacting hierarchy enters [(C1)](#eq-c1).

<a id="sec-20-1"></a>

### 20.1 The evaluation action of the three microscopic generators

Use normalized Cartesian spin slots $e_b=2S_0^b$, $1\le b\le3$. Define the Hermitian matrices $T^a e_b=i\sum_c\epsilon_{abc}e_c$, the spin-one commutator representation. There is an isometric one-slot space

```math
        \mathcal V=L^2(\nu_0)\otimes\mathbb C^3\ \subset\ \mathcal K
```

in the anchored zero fiber. Its constant vectors are the normalized spins, and the three operators $`D_*^a=[\mathcal J_*^a,\cdot]`$ of the inverse-square point act on it by multiplication by $v T^a$. Here $`\mathcal J_*^a`$ has coefficients $1/r$ as in [(V1)](#eq-v1).

Indeed the trace proof of [(L4)](#eq-l4) applies jointly to all three components. The same derivation on the parameters gives the same commutator equation [(L3)](#eq-l3) for each component by rotations, so polynomial words in all components and total spins have constant trace. The estimates and passage to the line in [(L5)](#eq-l5)–[(L6)](#eq-l6) are unchanged for any fixed finite word of commutators, including mixed components. In the separated-field evaluation, dropping the two-body terms leaves the same velocity $v_j$ multiplying $T^a$ at each site $j$ for every component $a$. Thus every matrix element between normalized spin slots of every word in the three generators is the integral of the corresponding word in $vT^a$. Applying this to the Gram matrices proves the isometry on polynomial-generated vectors. These include all polynomial spin slots since a positive or negative eigenvector of $T^3$ gives every power of $v$ and these vectors can be rotated to span the three spin directions at each degree. Density and closure prove the assertion. The zero-fiber vector of the left-anchored inverse-square current of component $a$ is $v e_a/2$, by $`D_*^3 S^+=\mathcal J_*^+`$ and spin rotation.

<a id="sec-20-2"></a>

### 20.2 Products at fixed total momentum

We spell out the finite-degree limit used below. Use ordered macroscopic positions with one translation removed. In the $n$-slot space the amplitudes are tensors in $\mathcal V^{\otimes n}$ on $x_1<\cdots<x_n$ with simultaneous translation phase

```math
           F(x_1+a,\ldots,x_n+a)=e^{ipa}F(x_1,\ldots,x_n).
```

Use Lebesgue measure in the $n-1$ gaps, or equivalently fix $x_1=0$. Take a Hilbert direct sum over $n\ge1$. This removes the factorial of an unordered presentation. Initially use bounded smooth profiles of compact support in the gaps away from all coincidences, with finite-word spin-slot approximants. The same construction works for slots anywhere in $\mathcal K$. Sample the gaps at integer positions divided by $t$, with factor $t^{-(n-1)/2}$. Multiply the translated word representatives at the ordered positions and pass to the $p/t$ fiber. Equivalently use the first center at zero, taking its translates with the indicated phase. For fixed finite anchored shapes and separated profiles this is asymptotically isometric by the lattice Riemann sum. Each resulting word decomposes uniquely into its separated clusters. For two finite lists of lifts, fixed diameters and sufficiently large $t$, distinct cluster counts are orthogonal and like clusters pair in order. The inner products of all such lists converge by the same argument.

A microscopic family represents a limiting vector if it is approximable in these norms by finite lists as in [the two-slot proof](#sec-16), [Section 16.4](#sec-16-4). In particular a finite collection of represented vectors has convergent Gram matrix. Discontinuous bounded profiles off a null set of positions may be sampled directly when Riemann integrable with compact support. Cutting out a neighborhood of the diagonals and then approximating by smooth functions gives the same representatives for fixed finite shapes by counting lattice points. In the convergence of expressions below the total microscopic degree is always bounded at a fixed polynomial degree. Every limiting slot needed then has an approximation by finite words of bounded degree. This follows initially from the size bound for the microscopic commutators in [(V1)](#eq-v1) and is preserved by each of the finite operations below.

For a finite list in charge $+1$ we will need the one-slot vector $s=(e_1+i e_2)/\sqrt2$, constant in $v$, and the two slots $s$ and $e_3$. In the latter case the position of the positive slot can be set to zero, with the position $r$ of the neutral slot running over both signs. This is an isometric reparametrization of the two corresponding ordered charge sectors. The velocity variables are $v$ of the positive slot and $w$ of the neutral slot. The free anti-self-adjoint generator in these coordinates is

<a id="eq-c2"></a>

```math
        G_1=ipv,\qquad G_2=ipv+(w-v)\partial_r .                  \tag{C2}
```

The free two-slot unitary is $e^{ipv a}b(r+(w-v)a,v,w)$ on an amplitude $b$.

We will use that this unitary is the microscopic strong limit on these two slots for $\kappa\sqrt t\to0$. This is a direct variant of [(A4)](#eq-a4)–[(A9)](#eq-a9). To see all changes, include a total momentum $p/t$ by taking the fiber of the product with its first factor at zero. The momentum $k$ of the relative Fourier weight now gives the two factors at $(p-k)/t,k/t$ in [(A5)](#eq-a5), since a shift of the first anchor by $a$ contributes $e^{-ipa/t}$. All phase estimates in [(A4)](#eq-a4) are unchanged. The two charges are distinct, so the exchanged pairing still vanishes. Polynomial velocity slots $v^m e_b$ are realized by rotating linear combinations of [(V6)](#eq-v6), with the sign $(-1)^m$ inserted if using $s^-$, so both slots have physical generators $i(p-k)v$ and $ikw$. For a neutral slot the approximants may be projected to charge zero, since the microscopic generator preserves this charge. The limiting generator is precisely [(C2)](#eq-c2) by relative Fourier inversion. Products with compact relative frequency support and polynomial velocity factors form a core by boundedness of the velocities and spectral truncation in the relative frequency. The lifted graph convergence and polygonal evolution argument [(A8)](#eq-a8)–[(A9)](#eq-a9) apply verbatim. The lifts used there represent the same gap-space vectors, by truncating the fixed-degree one-slot limiting vectors first to finite-word shapes in [(A4)](#eq-a4), and then using the Riemann sum for the resulting smooth separation weights. This proves the indicated free-limit assertion for every represented pair family by density.

<a id="sec-20-3"></a>

### 20.3 Actions with a fixed number of slots

Let $\phi$ be the cutoff of the finite-range $Q(t)$ in [(V4)](#eq-v4), equal to one near zero and zero beyond two. Let $D_t=[Q(t),\cdot]$ at $p/t$, and put

```math
                      R_t=[G_t,D_t].
```

For the limit $t\to\infty$, $\kappa\sqrt t\to\lambda$ with $0<\lambda\le1$, these actions on fixed-degree separated profiles converge to

<a id="eq-c3"></a>

```math
              D_\lambda=D_0+\lambda C,\qquad
              R_\lambda=\lambda B .                             \tag{C3}
```

Here $D_0=\sum_j v_j T_j^3$ on $n$ slots, and $C,B$ each have just a raising and a lowering part between neighboring slot counts. Both are symmetric there, with each lowering block the adjoint of the raising block. On an old slot at $x$ of velocity $v$ the raising rule of $C$ is to insert a slot at $y$ with new velocity $w$ and apply

<a id="eq-c4"></a>

```math
          \frac12\operatorname{sgn}(y-x)\phi(|y-x|)
                         \sum_{a,b}\epsilon_{3ab} T_x^a\otimes e_b.
 \tag{C4}
```

The new slot is inserted in its position in the ordered list. Sum over the choices of old slot and insertion. This means the output is evaluated as a function of all the positions, with the input evaluated on those preceding the insertion, using the simultaneous translation phase if the first position changes. For $B$ the rule is the same with the scalar $\operatorname{sgn}(y-x)\phi(|y-x|)$ replaced by

<a id="eq-c5"></a>

```math
                            (w-v)\phi'(|y-x|).                    \tag{C5}
```

This is differentiation away from collisions by the free transport of the two coordinates. The derivative of the discontinuous sign at zero is excluded.

We give the convergence argument in some detail. All operator-norm errors below are on fixed bounded-size microscopic sectors. The estimates for commutators with two- and three-site sums in [Section 14.1](#sec-14-1) of [the velocity proof](#sec-14) apply. Writing $\tau=\tanh\kappa$, the difference between the kernel of $Q(t)$ and the sum of $1/r$ and $\tau\phi(r/t)$ tends to zero in the one-offset square norm. Indeed $\tau(\coth(\kappa r)-1)\phi(r/t)\to1/r$ pointwise and is bounded by $1/r$. The $1/r$ commutator can first be cut to any fixed microscopic range with arbitrarily small sector error. A fixed-range commutator acts on each separated cluster individually, giving the zero-momentum one-slot commutator in the limit. Any shift of a cluster anchor is bounded at fixed range and has vanishing effect on the smooth macroscopic profile and phase. The square-sum bound then removes the cutoff. This gives $D_0$.

For $`R_t=\operatorname{ad}_{it[H,Q(t)]}`$ the relevant three-site operator, up to a sector error tending to zero, has the following approximation. Write $\mathcal J_{x,M}^a=\sum_{l=1}^M l^{-1} C_{x,x+l}^a$ for the truncated inverse-square current. First take $t\to\infty$ and then $M\to\infty$. The approximating operator before the commutator is

<a id="eq-c6"></a>

```math
  \frac{\lambda}{\sqrt t}
       \sum_{x,y}[-\phi'(|y-x|/t)]
                  (\boldsymbol{\mathcal J}_{x,M}\times S_y)^3 .   \tag{C6}
```

For a verification use the triple coefficients of [Section 14.3](#sec-14-3) of the velocity proof. For $a,b\ge1$, $c=a+b$, the first coefficient before multiplying by $t$ is

```math
      h_a w_b(\phi_c-\phi_b)
         +h_c\big[w_a(\phi_a-\phi_c)+w_b(\phi_b-\phi_c)\big],
 \qquad w_a=\tau\coth(\kappa a),\quad \phi_a=\phi(a/t).
```

It multiplies $-(C_{ij}\times S_k)^3$ at positions $i<j<k$ with gaps $a,b$. The other coefficient interchanges the gaps and multiplies $-(C_{jk}\times S_i)^3$. The $h_c$ terms after multiplying by $t$ have square sum at most $C t^2\sum_{c>t}c^{-4}(1+c\kappa^2)=o(1)$. The part $a\ge t/2$ of the first term has square sum $O(t^{-1}(1+t\kappa^2))$ by the same estimates as in [(V4)](#eq-v4). For $M<a<t/2$ it is bounded in squared norm after multiplication by $t$ by

```math
       C t(\kappa+1/t)^2\sum_{a>M}a^2 h_a^2 \le C/M .
```

For fixed $a$ the nonzero differences involve $t/2\le b\le 2t$. Here $`\sqrt t\, w_b\to\lambda`$ uniformly, $a h_a\to1/a$, and $t(\phi_c-\phi_b)=a\phi'(b/t)+O_a(t^{-1})$. Changing the anchoring of the large distance by $a$ is immaterial. These limits prove [(C6)](#eq-c6) in the two-offset square norm and hence on bounded-size sectors.

We explain once the passage from such macroscopic commutators to the insertion and its adjoint. Use finite-word shapes in separated profiles and fixed microscopic ranges. The acting operator comprises pairs of fixed local factors with a bounded macroscopic weight of compact support times $t^{-1/2}$. One local factor must overlap an input cluster. If the other is far from every cluster it inserts its own zero-fiber vector, and the overlapping factor acts by its translation-summed commutator on the given cluster. Summing over the bounded relative displacements that overlap gives that local commutator, since microscopic shifts of the weight, profile and phase vanish in the Riemann sum away from the diagonals. The inserted position has the extra normalization $t^{-1/2}$. Nonzero commutators on the overlapping cluster have zero trace, so it does not disappear. The contribution with the two acting centers within a fixed microscopic distance is negligible by the fixed-sector square bound. Positions of the new center within $\delta t$ of any old cluster have norm $O(\sqrt\delta)$ for the insertion part by counting, at fixed input shapes and bounded profile. One may thus restrict first to macroscopically separated output centers and then remove the additional restriction.

When both factors hit different old clusters the coefficient still has the extra $t^{-1/2}$. If both clusters survive this part tends to zero by counting, with only boundedly many microscopic offsets per cluster. If one disappears, a free sum over its position remains. For each assignment of surviving shapes and fixed surviving positions, this gives precisely a Riemann sum with measure $1/t$, since the lower slot count removes another factor $t^{-1/2}$ from the normalization. It converges in norm by bounded compact supports and Riemann integration. Both clusters cannot disappear in a commutator, since the coefficient of the identity on their union is zero. The limiting contraction is the adjoint of the insertion, by pairing against finite separated test profiles and microscopic symmetry of the commutators. These counts work also for the signed weight in [(C4)](#eq-c4), which is smooth on separated positions. If the first cluster disappears, its position is summed relative to the new first center with the indicated momentum phase. The count and the adjoint argument are unchanged.

The $1/2$ in [(C4)](#eq-c4) is the normalization of the inserted spin. In [(C6)](#eq-c6) the current at an old slot acts by $v T^a$ and a new current contributes $w e_a/2$ as $M\to\infty$. Exchanging the two factors in the cross product reverses the sign. Hence [(C6)](#eq-c6) gives $(v-w)[-\phi'(|y-x|)]$ times the tensor factor, as in [(C5)](#eq-c5). A one-slot commutator with a finite-range current converges to the corresponding $`D_*^a`$ on any bounded-size sector, by the square bound. Together with [Section 20.1](#sec-20-1) this proves [(C3)](#eq-c3)–[(C5)](#eq-c5). The estimates just used imply strong convergence on each fixed bounded-size represented family of the required types, by finite-shape approximation. Indeed the microscopic operators are uniformly bounded on that sector, and all the limiting velocity polynomials and their products have finite degree representatives. For an adjoint contraction the local slot action uses the same spin or current commutator on the retained cluster and a pairing with the spin or current of the removed cluster. Thus the entire limiting action preserves the indicated velocity-slot spaces.

On $n$ slots $`\|D_0\|\le C n`$, and the two off-diagonal operators on this sector have norm at most $C(n+1)^{3/2}$. To verify the latter bounds, choose the old interacting slot in at most $n$ ways. For each slot the extra position has a bounded integration interval and the spin and velocity matrices are bounded. Summing squares over the disjoint possible ordered positions of the inserted slot costs only the integral over that interval. Forgetting which slot was inserted costs at most $\sqrt{n+1}$ by Cauchy-Schwarz. This proves the raising estimate, and the lowering estimate follows by adjoints.

#### 20.3.1 The two particular blocks

On the single positive slot write $F(v)$ for an amplitude multiplying $s$. Put $d=v-w$ and

```math
                 c(r)=-\frac i2\operatorname{sgn}(r)
                            \phi(|r|)e^{ipr}.
```

On the ordered pair with positive slot first in the charge convention of [(C2)](#eq-c2), the raising parts are

<a id="eq-c7"></a>

```math
            C_{21}F=c(r)F(w),\qquad
            B_{21}F=(G_2 C_{21}-C_{21}G_1)_{\rm reg}F.            \tag{C7}
```

The subscript denotes differentiation on the two open half-lines. Indeed $[C_{ij}^3,S_i^+]=i S_i^3 S_j^+$, so the old slot becomes neutral and the inserted slot positive. The phase of the old position gives $e^{ipr}$, while its displacement to the new position is $-r$. Formula [(C5)](#eq-c5) now gives the second equality. On this charge pair $D_0$ multiplies by $v$ and on the single positive slot also by $v$ of that slot. The relevant lowering blocks in [(C7)](#eq-c7) are $C_{12}=C_{21}^\dagger$, $B_{12}=B_{21}^\dagger$. All adjoints in this section use the trace Hilbert norm, which in the displayed two-slot coordinates is $`L^2(dr\,d\nu_0(v)d\nu_0(w))`$.

<a id="sec-20-4"></a>

### 20.4 Polynomial trajectories and their defects

At fixed $n$ the vector $D_t^n s$ represents $X_n=D_\lambda^n s$, and its $G_t$ image represents $Y_n$ determined by

<a id="eq-c8"></a>

```math
        X_0=s,\quad Y_0=ipv\,s,\qquad
        X_{n+1}=D_\lambda X_n,\qquad
        Y_{n+1}=D_\lambda Y_n+\lambda B X_n .                   \tag{C8}
```

Indeed $G_t s$ converges to the stated one-slot vector by [(V5)](#eq-v5), whose domination is independent of $\kappa\sqrt t$ as long as $\kappa\to0$. The other assertions follow by the commutator identity and [Section 20.3](#sec-20-3) on each fixed finite number of occupied sites. The commutators are taken first on finite ranges and then by bounded-size sector convergence. In particular $G_t$ itself is not being applied to a mere norm approximation.

For $0<\lambda<e^{-1}$ choose $N=\lceil|\log\lambda|\rceil$ and let

```math
 \begin{aligned}
       X_t(a)&=\sum_{n=0}^N (ipa)^n D_t^n s/n!,\\
       h_t(a)&=(\partial_a-G_t) X_t(a).
 \end{aligned}
```

At the first limit the two families are represented by

```math
          X(a)=\sum_{n=0}^N(ipa)^n X_n/n!,\qquad
          h(a)=\partial_a X(a)-\sum_{n=0}^N(ipa)^nY_n/n! .
```

All these limits hold uniformly for bounded $a$ at fixed $\lambda$, in the sense of uniform approximation by finite lists, since the coefficients are fixed polynomials in $a$. The vectors $X_n,Y_n$ are polynomials in $\lambda$ of degree at most $n$. In $X,h$, one may retain powers through two and replace their coefficient sums by the corresponding infinite series, with norm error $o(\lambda^2)$ uniformly for bounded $a$.

Here are bounds justifying that step. A coefficient of power $r$ in [(C8)](#eq-c8) uses at most $r+1$ slots at every intermediate step and contains $r$ off-diagonal factors. Its norm is bounded by

```math
       C_p^{\,n+1}(n+1)\binom nr(r+1)^{n+r/2}
```

using the sector bounds and allowing the marked $B$ factor in $Y_n$. After multiplying by the exponential series coefficients and including a possible time derivative, the absolute sum in $n\ge r$ is bounded by

```math
       C^{r+1}(r+1)^{3r/2}/r! .
```

Indeed $(n+1)^2$ can be absorbed in a fixed exponential in $n+1$ and the sum in $n-r$ then contributes at most $e^{C(r+1)}$. The constants here can depend on the bounded time interval and on $p$. For $3\le r\le N$ the resulting sum with the factors $\lambda^r$ is $O((C\lambda\sqrt{N+1})^3)=o(\lambda^2)$. For $r\le2$ the discarded factorial tails at $N$ are smaller than any fixed power of $\lambda$. These estimates do not assert convergence of the infinite series at any fixed positive $\lambda$.

Use $F_a(v)=e^{ipav}$, viewed also as a one-slot amplitude. By [(C7)](#eq-c7)–[(C8)](#eq-c8), the order-zero term of $X$ is $F_a$, and the order-one term is the two-slot amplitude

<a id="eq-c9"></a>

```math
                 b_a(r,v,w)=c(r)\frac{F_a(v)-F_a(w)}{v-w}.
 \tag{C9}
```

Indeed in $X_n$ the single insertion produces $c(r)\sum_{j=0}^{n-1}v^j w^{n-1-j}$. Quotients at equal velocities use continuous extensions. The order-zero term of $h$ vanishes. Its order-one term is

<a id="eq-c10"></a>

```math
                         H_a=(\partial_a-G_2)_{\rm reg} b_a .       \tag{C10}
```

To verify this, induct on [(C8)](#eq-c8) using [(C7)](#eq-c7) away from $r=0$. Multiplication by $v$ commutes with both free generators. On the two open half-lines the order-one term of $Y_n$ therefore equals $G_2$ applied to that of $X_n$.

We need just the **single-slot** part at order two. If $P_a$ denotes this part of $X$, then that of $h$ is

<a id="eq-c11"></a>

```math
                           (\partial_a-G_1) P_a .                 \tag{C11}
```

In fact integration by parts on the two half-lines gives

```math
        C_{12}(G_2 b)_{\rm reg}+ B_{12} b=G_1 C_{12} b
```

for a piecewise smooth compactly supported $b$ with $b(0+)+b(0-)=0$. The endpoint terms cancel because $c(0+)=-c(0-)$. Every order-one pair in $X_n$ has exactly this property. Using [(C8)](#eq-c8) and the just-proved order-one identity for $Y_n$ thus gives the order-two single-slot assertion by induction. No higher slot can feed a single slot in two off-diagonal operations starting from one. The coefficient series at the indicated orders and their regular derivatives converge by the same factorial bounds, or directly by [(C9)](#eq-c9). In particular $P_0=0$.

<a id="sec-20-5"></a>

### 20.5 Propagation of the defect and scalar response

Put $U_t(a)=e^{aG_t}$. The exact identity

<a id="eq-c12"></a>

```math
       U_t(a)s=X_t(a)-\int_0^a U_t(a-b)h_t(b)\,db                \tag{C12}
```

holds for either sign of $a$. Since the first-order defect is a two-slot profile, only the free limit of [Section 20.2](#sec-20-2) is needed for it. In the nested limits the first-order correction of $U_t(a)s$ to $F_a$ is

<a id="eq-c13"></a>

```math
         o_a=b_a-\int_0^a e^{(a-b)G_2} H_b\,db .                 \tag{C13}
```

Here the letter $o_a$ denotes an amplitude. The error after division by $\lambda$ tends to zero in the represented-vector sense. For clarity, for the $F_a$ subtraction one can take any fixed microscopic one-slot lifts of the profiles with the required accuracy at the first limit, for instance the corresponding fixed vectors in the anchored space, which is common to all momenta.

We detail the limit order in [(C13)](#eq-c13). At each fixed $\lambda$ the family $h_t(b)/\lambda$ is represented by $h(b)/\lambda$, which approaches $H_b$ in norm as $\lambda\downarrow0$, uniformly on the bounded interval. For each accuracy approximate $H_b$ uniformly by a finite list of separated two-slot profiles with continuous scalar coefficients, using continuity in $b$ and compactness of the interval. The error against the lifted list at the first limit is bounded by the limiting approximation error plus $`\sup_b\|h(b)/\lambda-H_b\|`$. By unitarity the same error bound times the interval length holds in the integral. For the finite list the free limit applies in the nested sense as well. Indeed if its error against any fixed finite-list approximation of the free evolution stayed too large in the nested limit, one could choose $\lambda_j\downarrow0$, $t_j\to\infty$ and $|\kappa_j\sqrt{t_j}-\lambda_j|<1/j$ still violating that bound. This contradicts the simultaneous free limit of [Section 20.2](#sec-20-2), uniform on bounded time intervals. The same approximation argument applies to $(X_t(a)-F_a)/\lambda$ by [(C9)](#eq-c9). These facts prove [(C13)](#eq-c13) and allow inner products of the first-order corrections with $h_t(b)/\lambda$. They use no bounds uniform in a growing microscopic degree before the first limit.

The amplitude [(C13)](#eq-c13) is explicit. For $d=v-w\ne0$, transport on the two open half-lines and the jump of $b_a$ give

<a id="eq-c14"></a>

```math
 o_a(r,v,w)=
 \begin{cases}
 -i\,\operatorname{sgn}(d)\,e^{ipv r/d}
           \dfrac{F_{a-r/d}(v)-F_{a-r/d}(w)}{d},
                     &0<r/d<a,\\[2mm]
 +i\,\operatorname{sgn}(d)\,e^{ipv r/d}
           \dfrac{F_{a-r/d}(v)-F_{a-r/d}(w)}{d},
                     &a<r/d<0,\\[2mm]
 0,&\text{otherwise}.
 \end{cases}                                                     \tag{C14}
```

To check this integrate the derivative of $e^{(a-b)G_2} b_b$ along the free characteristic from $b=0$ to $b=a$. Away from zero the derivative is the integrand of [(C13)](#eq-c13). If the separation crosses zero, the jump is $-i[F_b(v)-F_b(w)]/d$ from negative to positive and its negative in the reverse direction. The crossing time is $a-r/d$. This gives [(C14)](#eq-c14). In particular

```math
            \|o_a\|^2=\mathbb E\frac{2}{|v-w|}
                 \int_0^{|a|}\big[1-\cos(p(v-w)b)\big]\,db .
```

There is no dependence on the auxiliary cutoff in this amplitude.

Finally take the inner product of [(C12)](#eq-c12) at $u\ge0$ with the initial vector, putting the remaining propagator on the first factor of the inner product,

```math
       C_t(u,p)=(s,X_t(u))-\int_0^u(U_t(a-u)s,h_t(a))\,da .
```

In the integral the single-slot order-zero term pairs with the single-slot part of $h$ in [(C11)](#eq-c11). It contributes exactly $(s,P_u)$ at order two by integration of $(F_{a-u},P_a)$, canceling the same term from the endpoint. The remaining contribution at order two is

```math
                   -\int_0^u(o_{a-u},H_a)\,da .
```

Indeed the one-slot and two-slot subspaces are orthogonal, and the first-order correction in [(C13)](#eq-c13) multiplied by the first-order defect is sufficient because the order-zero defect vanishes. All remaining errors are $o(\lambda^2)$ by the uniform estimates above.

Using [(C10)](#eq-c10) and integrating by parts in time and on the two open half-lines leaves only the boundary expression

```math
 \int_0^u \mathbb E\left[(w-v)
     \big(\overline{o_{a-u}(0-)} b_a(0-)
                       -\overline{o_{a-u}(0+)} b_a(0+)\big)\right] da .
```

Indeed $o_{a-u}$ solves the free equation on each side, is continuous at the propagating edge of its support since $F_0(v)-F_0(w)=0$, and the time endpoints vanish by $b_0=o_0=0$. These integrations can be made at each fixed $v\ne w$, then integrated in velocities. The amplitudes are bounded on the time interval by the elementary divided-difference estimate, and $G_2$ involves $(w-v)\partial_r$, which compensates the narrow support for nearly coincident velocities. Substituting $b_a(0\pm)=\mp i[F_a(v)-F_a(w)]/(2d)$ and [(C14)](#eq-c14) gives precisely [(C1)](#eq-c1).

The argument yields a response coefficient around the inverse-square limit. For a fixed nonzero $\lambda$ the commutator and defect construction on finite products still has the norm limits in [(C3)](#eq-c3) and [(C8)](#eq-c8). Passing to a full interacting propagator would require control beyond these finite-degree statements, in particular control of successive transitions through collision surfaces. No KPZ scaling limit is inferred here.

<a id="sec-21"></a>

## 21. Exact longest-wavelength correlation on a finite ring

Bulchandani and Ha report a finite-size formula in [Eq. (81) and the discussion below it](https://arxiv.org/pdf/2407.08727#page=12). We prove it here using the [rational trace identity](#sec-15). The model in this section is the periodic inverse-square endpoint.

For any $N\ge2$ use the full normalized trace $\varpi_N=2^{-N}\operatorname{Tr}$, $S_j^a=\sigma_j^a/2$, zero field and

```math
 H_N=J(\pi/N)^2\sum_{i<j}
    \frac{\mathbf S_i\cdot\mathbf S_j}{\sin^2(\pi(j-i)/N)},\qquad
 s_N^a(q)=N^{-1/2}\sum_{j=1}^N e^{-\mathrm i qj} S_j^a .
```

Here $\mathrm i^2=-1$ and $S_j^\pm=S_j^1\pm\mathrm i S_j^2$. Define

```math
 C_N(q,t)=\varpi_N\left(s_N^3(q)^\dagger
                      e^{\mathrm i t H_N}s_N^3(q)e^{-\mathrm i t H_N}\right).
```

Then for every real time and $q=\pm2\pi/N$,

<a id="eq-b1"></a>

```math
 \boxed{\displaystyle
 C_N(q,t)=\frac1{4N}\sum_{j=1}^N
     \cos\left(\frac{2J\pi^2t}{N^2}\left(j-\frac{N+1}{2}\right)\right).}
 \tag{B1}
```

In the notation of [Eq. (17) of the same paper](https://arxiv.org/pdf/2407.08727#page=5), take $k_j=-\pi+2\pi(j-1)/N$ and $e_0(k)=J(k^2-\pi^2)/4$. For $q=2\pi/N$ the arguments in [(B1)](#eq-b1) equal $[e_0(k_j+q)-e_0(k_j)]t$. The endpoint values $e_0(\pm\pi)$ agree. Spatial reflection handles the opposite momentum, including for odd $N$.

<a id="sec-21-1"></a>

### 21.1 Removing the momentum by a spin rotation

Take $q=2\pi/N$ and $z_j=e^{-\mathrm i qj}$. Let $U=\prod_j e^{-\mathrm i q j S_j^3}$. Thus $U S_j^+ U^{-1}=z_j S_j^+$. In the notation of [(L2)](#eq-l2)–[(L3)](#eq-l3) at these parameters,

```math
 H_N=-J(\pi/N)^2G,\qquad
 p_i=0,\qquad Q=\mathrm i\sum_{i<j} \mathfrak r_{ij} C_{ij}^3,\qquad
 [G,Q]=0 .
```

Indeed $\partial Q=0$ at this point because every $p_i$ vanishes. Write $E_{ij}=S_i^+S_j^-$ for $i\ne j$ and define

```math
 T=\sum_{i<j}(E_{ij}+E_{ji})
   =\mathbf S_{\rm tot}^2-(S_{\rm tot}^3)^2-N/2,\qquad K=Q+T/2 .
```

Since $C_{ij}^3=\mathrm i(E_{ij}-E_{ji})/2$, one has the exact identity

<a id="eq-b2"></a>

```math
 U^{-1}GU-G
 =\sum_{i<j}\big[(1-\mathfrak r_{ij})E_{ij}+(1+\mathfrak r_{ij})E_{ji}\big]
 =2K .
 \tag{B2}
```

For example the first coefficient is $g_{ij}(z_j/z_i-1)/2=1-\mathfrak r_{ij}$. Both $K$ and $S_{\rm tot}^+$ commute with $G$ by rotational invariance and [(L3)](#eq-l3). By the same invariance the transverse trace pairing of $s_N^+(q)$ with its evolution equals $2C_N(q,t)$. Conjugating that trace by $U^{-1}$ and using [(B2)](#eq-b2) therefore gives

<a id="eq-b3"></a>

```math
 2N C_N(q,t)=\varpi_N\left(S_{\rm tot}^-
       e^{-2\mathrm i J(\pi/N)^2t\,\operatorname{ad}_K}S_{\rm tot}^+\right),
 \qquad \operatorname{ad}_K X=[K,X].
 \tag{B3}
```

<a id="sec-21-2"></a>

### 21.2 A directed path in the trace

Every Taylor coefficient in [(B3)](#eq-b3) is a linear combination of traces of words in $Q$ and the total spin components. The trace identity of [Section 15.1](#sec-15-1) of [the velocity law](#sec-15) allows us to evaluate each at the common origin of the ratios. There $\mathfrak r_{ij}=-1$ for $i<j$ and $p_j=j-(N+1)/2$. The operator in the commutator becomes

```math
 K_0=\sum_{j=1}^N p_j S_j^3+\sum_{i<j}E_{ij}.
```

This is a trace calculation at each order, so no self-adjointness of $K_0$ is needed.

We claim that

<a id="eq-b4"></a>

```math
 \varpi_N\left(S_i^-\,\operatorname{ad}_{K_0}^{\,n}S_j^+\right)
                   =\tfrac12\delta_{ij}p_j^n
 \qquad(n\ge0).
 \tag{B4}
```

Expand the nested commutators. A chosen $E_{ab}$ with $a<b$ transfers one unit of spin charge from $b$ to $a$. More precisely the adjoint action of each $S_\ell^3$ assigns local charge $\delta_{\ell a}-\delta_{\ell b}$ to $E_{ab}$, and charges add under products and nonzero commutators. A nonzero trace requires zero total charge at every site, by invariance under independent rotations around the third axis. The diagonal field terms carry no local charge.

Thus the chosen transfers, counted with multiplicity, must have net flow from $j$ to $i$ of one unit if $i\ne j$ and zero net flow if $i=j$. All edges go to strictly smaller indices. In the latter case no edges are possible. In the former case the only possible transfers form a single decreasing path from $j$ to $i$. Indeed the largest active vertex has no incoming edge and must emit exactly one, and the assertion follows by continuing along the path. In particular $j$ occurs in a single transfer. Before the first transfer the operator is a scalar multiple of $S_j^+$. A nonzero first transfer must therefore be $E_{aj}$, giving

```math
                         [E_{aj},S_j^+]=-2 S_a^+ S_j^3 .
```

The $S_j^3$ factor then persists because no further transfer touches $j$ and the diagonal field there commutes with it. Its trace vanishes, with $i\ne j$. Only the no-transfer contribution survives, which proves [(B4)](#eq-b4). Summing the entire exponential series in finite dimension gives [(B1)](#eq-b1), since the $p_j$ are symmetric about zero.

#### 21.2.1 Collective raising operators of arbitrary degree

There is an exact triangular representation for higher correlations. Write $X=s_N^+(2\pi/N)$, $Y=S_{\rm tot}^+/\sqrt N$, $y=J(\pi/N)^2t$ and $X(t)=e^{\mathrm i tH_N}X e^{-\mathrm i tH_N}$. For any $1\le r\le N$,

<a id="eq-b4a"></a>

```math
 \varpi_N\big((X^\dagger)^r X(t)^r\big)
 =\varpi_N\big((Y^\dagger)^r e^{-2\mathrm i y K_0}Y^r e^{2\mathrm i y K_0}\big).
 \tag{B4a}
```

Apply the rotation and trace identity in [(B3)](#eq-b3) to the powers of total raising and lowering operators, which still commute with $G$. In the basis of up-spin sets ordered by the sum of their positions, $K_0$ has diagonal $`\sum_{j\ {\rm up}}p_j`$ and every transfer strictly decreases that sum.

One must retain the transfers for higher powers. With several sources an earlier transfer can create a factor $B$ at a destination $a$, so $[E_{aj},B S_j^+]$ can contain $\tfrac12[S_a^+,B]$ times the identity at $j$. For instance at $N=3,r=2$ the correlation divided by its equal-time value is $\cos(2y)$. Indeed the Hamiltonian in these units is $\tfrac23(\mathbf S_{\rm tot}^2-9/4)$, with eigenvalues $\pm1$. The two allowed transitions start at zero or one up-spin. The all-down or all-up end is fully symmetric, and the other end has nonzero momentum $2q$ up to sign, hence total spin $1/2$. The two directions have equal weight by spin reversal and reflection. Keeping only the diagonal field in [(B4a)](#eq-b4a) would give $(1+2\cos(2y))/3$.

<a id="sec-21-3"></a>

### 21.3 Higher harmonics

The literal substitution $q=2\pi m/N$ in the finite difference of the periodic dispersion does not work in general. For $N=4,m=2$ put $y=J(\pi/4)^2t$. One finds

```math
 4C_4(\pi,t)=\tfrac14+\tfrac13\cos(2y)+\tfrac5{12}\cos(4y),
```

whereas that substitution gives $(1+\cos(4y))/2$. To check the first formula, write $\mathbf A=\mathbf S_1+\mathbf S_3$, $\mathbf B=\mathbf S_2+\mathbf S_4$. In units of $J(\pi/4)^2$ the Hamiltonian is $(\mathbf A+\mathbf B)^2-(\mathbf A^2+\mathbf B^2)/2-3/2$. The observable up to sign and normalization is $X=A^3-B^3$ with $\operatorname{Tr}X^2=16$. The sectors with only one triplet have weight $4$ in this trace and give a constant. In the two-triplet sector $X$ is odd under interchange and links total spin one to zero or two, with gaps two and four. In the total singlet $`\|X|0\rangle\|^2=4\langle0|(A^3)^2|0\rangle=8/3`$ by isotropy. Both orientations of this transition give weight $16/3$ and the remaining weight is $20/3$.

There is a common scaling limit for **every** nonzero $q_N=2\pi m_N/N\to0$ with integer $m_N$, including diverging $|m_N|=o(N)$. If $J q_N t_N\to a\in\mathbb R$, then

<a id="eq-b5"></a>

```math
                 4 C_N(q_N,t_N)\longrightarrow
                       \operatorname{sinc}(\pi a/2).
 \tag{B5}
```

Here is a direct finite-ring proof. Put $`L_N=\operatorname{ad}_{H_N/J}`$, $`D_N=\operatorname{ad}_{J_N^3}`$ with $J_N^3$ as in [(L4)](#eq-l4), and $s=s_N^+(q_N)$. These two generators commute because $J_N^3=(\pi/N)Q$. With the negative Fourier sign used in this section, one has

<a id="eq-b6"></a>

```math
                         \|(L_N+q_N D_N)s\|_2
                                  \le C|q_N|^{3/2}.
 \tag{B6}
```

In fact orient each bond by its shorter positive displacement $r\le N/2$, choosing one orientation for a tie. Write
$h_r=(\pi/N)^2\csc^2(\pi r/N)$ and $d_r=(\pi/N)\cot(\pi r/N)$. For $q=q_N$ and $j=i+r$ modulo $N$, suppress the common factor $N^{-1/2}e^{-\mathrm i qi}$. The contributions to $L_Ns,D_Ns$ respectively are

```math
 h_r(e^{-\mathrm i qr}-1)(S_i^3 S_j^+-S_i^+S_j^3),\qquad
 \mathrm i d_r (S_i^3 S_j^+-e^{-\mathrm i qr}S_i^+S_j^3).
```

The bounds $h_r\le C/r^2$, $|d_r|\le C/r$ and $|rh_r-d_r|\le Cr/N^2$ follow from the trigonometric formulas, the last by Taylor expansion at zero and boundedness away from zero. The coefficients after combination are $O(q^2)$ for $r\le1/|q|$, using $|q|\ge2\pi/N$, and $O(|q|/r)$ for larger $r$. Squaring and summing over the mutually orthogonal bond supports proves [(B6)](#eq-b6).

Commutation and unitarity bound the norm difference between $e^{\mathrm i J t_N L_N}s$ and $e^{-\mathrm i J t_N q_N D_N}s$ by $C|J t_N||q_N|^{3/2}\to0$. The spectral measures of $D_N$ in $`\sqrt2\,s`$ converge weakly to [(L1)](#eq-l1). Indeed the cutoff argument of [Section 15.3](#sec-15-3) of [the velocity law](#sec-15) applies to every fixed moment, with the only change that the finite interval trace pairings carry phases $e^{\mathrm i q_N j}$ at fixed displacements $j$. These tend to one. Uniform bounds on each even moment imply tightness and passage of every moment to any weak limit, and [(L1)](#eq-l1) is determined by its moments. Hence the characteristic functions converge also at the varying argument $-J q_Nt_N$ by tightness. This proves [(B5)](#eq-b5) by isotropy.

<a id="sec-21-4"></a>

### 21.4 Fixed-degree correlations at all long wavelengths

In the same limit as [(B5)](#eq-b5), every fixed positive integer $r$ satisfies

<a id="eq-b7"></a>

```math
 \frac{\varpi_N\!\left((s^\dagger)^r e^{\mathrm i t_N H_N}s^r e^{-\mathrm i t_N H_N}\right)}
      {\varpi_N((s^\dagger)^r s^r)}
       \longrightarrow \operatorname{sinc}(\pi a/2)^r .
 \tag{B7}
```

The denominator is $(r!)^2\binom Nr/(2N)^r\to r!/2^r$ by expanding into distinct-site subsets. Left and right multiplication by $s$ have norm at most $C_b$ from the tracial space of words of size at most $b$ to size at most $b+1$. Indeed, separate insertion, deletion and unchanged-size terms. For insertion each output has at most $C_b$ choices of inserted site and label, while the sum of squared coefficients per input is bounded by the $N^{-1/2}$ normalization. Deletion is the adjoint of insertion with the conjugate letters. Unchanged-size terms have at most $C_b$ choices in both directions. Thus Leibniz's rule gives [(B6)](#eq-b6) with $s^r$ and constant $C_r$, so the evolution may again be replaced by $e^{-\mathrm i Jt_N q_N D_N}$.

Conjugate $s^r$ back to $Y^r$ by the site rotations with angle $q_N j$. The conjugated $D_N$ differs from $D_N$ by a commutator whose norm on each bounded-size sector is at most

```math
 C_b\left(\sum_{l\le N/2}\frac{|e^{\mathrm i q_N l}-1|^2}{l^2}\right)^{1/2}
 \le C'_b\sqrt{|q_N|}.
```

This is the counting estimate [(L5)](#eq-l5) applied to the individual Pauli tensors. The full generators have bounded sector norms for each fixed size, so telescoping any fixed power gives the same moments in the limit. At $Y^r$, apply the polynomial trace identity and [(L5)](#eq-l5) exactly as in [(L4)](#eq-l4)–[(L6)](#eq-l6). Omitting the bilocal part costs $O_{n,r}(N^{-1/2})$ for the moment of order $n$. In the remaining diagonal field, every $r$-site subset gives an orthogonal eigenoperator with eigenvalue the sum of its $r$ fields. All have the same squared coefficient and norm. Thus normalized moments converge to those of a sum of $r$ independent uniform variables on $[-\pi/2,\pi/2]$, since sampling a fixed number of fields without replacement differs from independent draws by a collision probability $O_r(1/N)$. This limiting law has compact support. The moment argument of [(B5)](#eq-b5) completes the proof.

<a id="sec-22"></a>

## 22. Polynomial dependence of every frequency moment on ring size

This proof concerns the periodic inverse-square chain. It uses a rational deformation to control poles before taking sums over the sites. Write $\mathrm i^2=-1$ and use the spins, $\mathfrak r_{ij},g_{ij},p_i,G,\partial$ of [the trace identity](#sec-15). For an integer $d$ put

```math
 S_d^a=\sum_j z_j^d S_j^a,\qquad
 Q^a=\sum_i p_i S_i^a+\mathrm i\sum_{i<j}\mathfrak r_{ij} C_{ij}^a,\qquad
 \mathcal D=\partial+\tfrac12\operatorname{ad}_G ,
 \quad \operatorname{ad}_G X=[G,X].
```

The subscripts on the left of the first definition indicate modes. Site operators on the right carry their site indices. The components include $S^\pm=S^1\pm\mathrm i S^2$. At $z_j=e^{-2\pi\mathrm i j/N}$ the physical Hamiltonian is $H_N=-J(\pi/N)^2G$ and the wave number of $S_m^+$ is $2\pi m/N$ with the negative Fourier sign. For $n\ge0$ and $1\le m<N$, define

<a id="eq-m1"></a>

```math
 M_n(N,m)=\frac2N\varpi_N\!\left(S_{-m}^-
                 (-\operatorname{ad}_G)^n S_m^+\right)
       \quad\text{at these roots of unity}.
 \tag{M1}
```

Here $\varpi_N$ is the full normalized trace, so $M_0=1$. These are the moments of the probability measure for the normalized spin correlation $4C_N(2\pi m/N,t)$ of [the finite-ring calculation](#sec-21), in frequency units $J(\pi/N)^2$. This follows by spin isotropy and the normalization of $S_m^+$. For each fixed positive integer $m$, **$M_n(N,m)$ agrees on every integer $N>m$ with a polynomial in $N$ of degree at most $n$**.

<a id="sec-22-1"></a>

### 22.1 A derivation on the modes

In this section the $z_j$ are arbitrary distinct nonzero parameters. By rotation of [(L3)](#eq-l3) one has $\mathcal D Q^a=0$, and $\mathcal D S_0^a=0$ as well. For $m\ge1$,

<a id="eq-m2"></a>

```math
 \mathcal D S_m^+
  =m[Q^3,S_m^+]+m S_m^3 S_0^+
    +2\sum_{a=1}^{m-1}(m-a)S_{m-a}^3 S_a^+
    -\frac{m^2}{2}S_m^+ .
 \tag{M2}
```

Indeed the derivative $\partial S_m^+=m\sum_j p_j z_j^m S_j^+$ equals the contribution to $m[Q^3,S_m^+]$ of the one-site terms of $Q^3$. For $i\ne j$ the coefficient of $S_i^3S_j^+$ in the difference on the left after subtracting the commutator is, with $x=z_i,y=z_j$,

```math
 \tfrac12g_{ij}(y^m-x^m)+m\mathfrak r_{ij}x^m
 =m x^m+2\sum_{a=1}^{m-1}(m-a)x^{m-a}y^a .
```

This follows by multiplying by $(x-y)^2$ and collecting powers. Extending the two mode products to all pairs adds the diagonal $m^2 S_m^+/2$ since $S_i^3 S_i^+=S_i^+/2$. This proves [(M2)](#eq-m2). Its spin rotations suffice for all other components since the rotated raising operators span the complexified three-dimensional spin space.

It follows by the product rule that $(-2\mathcal D)^n S_m^+$ is a linear combination of words in $Q^a$ and nonnegative modes $S_d^a$, with total mode index exactly $m$. At the roots of unity all $p_j$ vanish. The derivative $\partial$ therefore evaluates to zero on any rational expression regular there. Applying this at every step gives the identity

<a id="eq-m3"></a>

```math
 \big[(-2\mathcal D)^n S_m^+\big]_{\rm roots}
       =\big[(-\operatorname{ad}_G)^n S_m^+\big]_{\rm roots}.
 \tag{M3}
```

The derivative in [(M2)](#eq-m2) must be retained before specialization.

<a id="sec-22-2"></a>

### 22.2 Removing poles in the trace

For a nonempty finite set $R$ of labels let every sum and normalized trace be restricted to those labels, with independent variables $(z_j)_{j\in R}$. Define

<a id="eq-m4"></a>

```math
 F_{n,m,R}(z_R)=
     \varpi_R\big(S_{-m}^-(-2\mathcal D)^n S_m^+\big),
     \qquad F_{n,m,\varnothing}=0 .
 \tag{M4}
```

This function is a symmetric Laurent polynomial. Each monomial $z^\alpha$ in it satisfies

<a id="eq-m5"></a>

```math
               \sum_j\alpha_j=0,\qquad
               \sum_{\alpha_j>0}\alpha_j\le m .
 \tag{M5}
```

To prove this, by [(M2)](#eq-m2) it is enough to consider traces of words with one $S_{-m}^-$, nonnegative modes of total index $m$ and any number of $Q^a$. Symmetry follows by relabelling spins and parameters simultaneously, and homogeneity gives the first part of [(M5)](#eq-m5). Besides the coordinate hyperplanes, the only possible poles are collisions $z_i=z_j$. Fix one such pair and work near a generic point of this hyperplane. Write $P=P_{ij}$ for its swap and $\Pi_\pm=(1\pm P)/2$. The pair contribution to $Q^a$ is

```math
 \mathfrak r_{ij}\left(\tfrac12(S_i^a-S_j^a)+\mathrm i C_{ij}^a\right)
         =\mathfrak r_{ij}(S_i^a-S_j^a)\Pi_- .
```

Indeed $[P,S_i^a]=2\mathrm i C_{ij}^a=-(S_i^a-S_j^a)P$. This contribution has only the block from the antisymmetric to the symmetric subspace because $S_i^a-S_j^a$ reverses swap parity. It has at most a simple pole. Once it is removed, the remaining part of each $Q^a$ is regular and commutes with $P$ at coincidence. The same regularity and commutation hold for every mode. In particular all their regular off-diagonal blocks vanish to first order or higher in $\delta=z_i-z_j$.

Conjugate every matrix in the word by $B=\delta\Pi_++\Pi_-$, replacing $A$ by $BAB^{-1}$. The singular block gains a factor $\delta$, and the reverse block is divisible by $\delta$ before conjugation. Thus the new matrices are regular, and the trace is unchanged away from the hyperplane. This removes the possible pole along each irreducible diagonal factor, proving Laurent polynomiality.

Finally scale the parameters in an arbitrary subset by a common real factor $t\to\infty$, keeping the rest fixed and starting at generic values. Every $\mathfrak r_{ij}$ remains bounded, the negative mode stays bounded and each nonnegative mode grows at most as $t^d$. Thus the trace grows at most as $t^m$. For a Laurent polynomial this bounds the sum of exponents on each subset by $m$, proving the other part of [(M5)](#eq-m5).

<a id="sec-22-3"></a>

### 22.3 Number of site labels

Define the exact-support contribution for each $r\ge1$ by

<a id="eq-m6"></a>

```math
 f_{n,m,r}(z_1,\ldots,z_r)=
       \sum_{R\subseteq [r]}(-1)^{r-|R|} F_{n,m,R}(z_R),
         \qquad [r]=\{1,\ldots,r\}.
 \tag{M6}
```

It inherits symmetry and [(M5)](#eq-m5). Moreover $f_{n,m,r}=0$ for $r>n+1$.

For this last assertion expand [(M4)](#eq-m4) using the **original** derivation $\mathcal D$. Count all labels ever introduced in a summand, even those absent from the final Pauli word. Starting at one site, applying $\partial$ to the scalar coefficient can introduce at most one more site via a summand of $p_i$. Indeed the differentiated variable must already occur. A nonzero bond commutator in $`\operatorname{ad}_G`$ must meet the occupied sites and therefore introduces at most one new label as well. After $n$ steps at most $n+1$ labels have appeared. The final $S_{-m}^-$ cannot add a label to any nonzero trace, since a new label would have one traceless spin and no other factor there. The normalized trace removes all dependence on unused sites. Every resulting summand on a given set of labels therefore occurs identically in every larger set. Inclusion-exclusion in [(M6)](#eq-m6) retains only those using all $r$ labels. This proves the assertion.

<a id="sec-22-4"></a>

### 22.4 Summation at the roots

Let $\Pi_r$ be the partitions of $[r]$. For $\pi\in\Pi_r$ let $`\operatorname{CT}_\pi f`$ be the constant term in the independent variables $Z_B$ after setting $z_i=Z_B$ for $i\in B\in\pi$ in the Laurent polynomial $f$. Then

<a id="eq-m7"></a>

```math
 \boxed{\displaystyle
 M_n(N,m)=\frac2N
  \sum_{r=1}^{n+1}\frac1{r!}
  \sum_{\pi\in\Pi_r}
       N^{|\pi|}
       \left[\prod_{B\in\pi}(-1)^{|B|-1}(|B|-1)!\right]
       \operatorname{CT}_\pi f_{n,m,r} .}
 \tag{M7}
```

Indeed [(M6)](#eq-m6) inverts by summing over all nonempty subsets. By symmetry, summing over $r$-element subsets is the same as summing over ordered injections from $[r]$ and dividing by $r!$. Expand the requirement of distinct labels by inclusion-exclusion on partitions. The coefficient in brackets counts permutations with the given cycle partition, weighted by their signs. For any assignment the sum of such signs over permutations preserving it is zero if any two labels coincide and one otherwise. This proves the expansion, also for $r>N$ when the injection sum vanishes.

For each block $B$ and each monomial of $f_{n,m,r}$, the exponent of $Z_B$ lies between $-m$ and $m$ by [(M5)](#eq-m5). Summing over all $N$th roots therefore gives $N$ precisely at exponent zero and zero otherwise, since $N>m$. This gives [(M7)](#eq-m7) via [(M3)](#eq-m3). Finally $1\le|\pi|\le r\le n+1$ proves the claimed degree bound after division by $N$.

<a id="sec-23"></a>

## 23. The inverse-square chain at all wave numbers

Consider the Haldane–Shastry ring with the conventions of [the longest-wavelength calculation](#sec-21), $J>0$, zero applied field and infinite temperature. Let $q_N=2\pi m/N$ with $0\le m<N$, and $q_N\to q\in[0,2\pi]$. We obtain for every fixed real time

<a id="eq-h1"></a>

```math
 \boxed{\displaystyle
    \lim_{N\to\infty} C_N(q_N,t)
       = \frac14\,\operatorname{sinc}\!\left(\frac{Jq(2\pi-q)}4 t\right).}
                                                                    \tag{H1}
```

Equivalently, the normalized frequency measure tends weakly to the uniform probability law on $[-E(q),E(q)]$, where $E(q)=Jq(2\pi-q)/4$. At either zero of the half-width the limiting measure is the unit mass at zero. The assertion includes wavelengths of order the lattice spacing. The formula is for the endpoint $\kappa=0$ only. At every fixed positive $\kappa$ the large-scale velocity law is instead concentrated at zero, as shown in [the Drude proof](#sec-3).

We prove this by polynomiality in both ring size and mode number. The mechanism in the last step is particularly restrictive. With suitable normalization, the $n$th moment has total degree at most $2n$ in $(N,m)$ and degree at most $n$ in $N$. Its part of highest possible total degree must therefore vanish to order $n$ at zero wave number, and by reflection at the other end of the Brillouin zone. This determines the entire shape once we know the moment at long wavelengths.

<a id="sec-23-1"></a>

### 23.1 The finite-size input

Use [the finite moment reduction](#sec-22). In its notation the moments of the normalized spin spectral measure are $(J\pi^2/N^2)^n M_n(N,m)$. The normalization is by the equal-time value $1/4$. For $1\le m<N$ the reduction gives

<a id="eq-h2"></a>

```math
 M_n(N,m)
 =\frac2N\sum_{r=1}^{n+1}\frac1{r!}
       \sum_{\mathcal P\in\Pi_r} \operatorname{Mob}(\mathcal P)N^{|\mathcal P|}
                           \operatorname{CT}_{\mathcal P} f_{n,m,r}.
                                                                    \tag{H2}
```

Here $\Pi_r$ is the set of partitions of the $r$ labels, $\operatorname{Mob}(\mathcal P)=\prod_{B\in\mathcal P}(-1)^{|B|-1}(|B|-1)!$, and the constant term identifies all variables within each block before taking the constant term in the remaining independent variables. The functions $f_{n,m,r}$ are Laurent polynomials. The upper bound $n$ on the degree in $N$ is already explicit in [(H2)](#eq-h2).

We claim that with $b=|\mathcal P|$ the constant term in [(H2)](#eq-h2) is a polynomial in the positive integer $m$ of degree at most $2n+1-b$. This claim requires a separate argument because the individual rational terms before cancellation need not admit the identifications in $\mathcal P$.

<a id="sec-23-2"></a>

### 23.2 Connected rational terms and the cost of poles

For this step use the **unreduced** differential expression in the moment proof. Expand $(-2\mathcal D)^n S_m^+$ in its elementary terms, before using any identities that split $m$ into smaller harmonics. For every nonvanishing term of the trace paired with $S_{-m}^-$ the parameter dependence is a constant times

<a id="eq-h3"></a>

```math
 m^a (z_i/z_j)^m
    \prod_{e\in E} R_e(z_{\ell_e}/z_{k_e}) .                     \tag{H3}
```

The endpoints $i,j$ may agree. The edges $e$ form a connected multigraph on all $r$ labels after the subset subtraction defining $f_{n,m,r}$. The factors are $\mathfrak r(x)=(x+1)/(x-1)$, $g(x)=\mathfrak r(x)^2-1$, or iterated logarithmic derivatives of either. A factor with $d$ derivatives has cost $a_e=1+d$ for $\mathfrak r$ or $2+d$ for $g$. Then

<a id="eq-h4"></a>

```math
                        a+\sum_e a_e\le 2n .                     \tag{H4}
```

Indeed start from a single spin at label $i$. A commutator adds one factor $g$ on a bond meeting the spin support, else it vanishes. The derivative $\partial=\sum_\ell p_\ell z_\ell\partial_{z_\ell}$ introduces one $\mathfrak r$ on an edge touching a differentiated label and either a power of $m$ or one logarithmic derivative. This preserves connectivity and increases cost by at most two. The final trace vanishes if the factor at $j$ is at a new site by itself. Keep every label ever used even when a letter is subsequently erased. Terms on fewer labels cancel in the subset subtraction by inclusion-exclusion, since the trace is normalized at unused sites. One can expand every spin commutator in a Pauli basis while doing this bookkeeping. The case of a single vertex and no edges is allowed.

Every factor is regular at zero and infinity and has a pole of order at most $a_e$ at one. It follows that its series about zero has a constant term followed, at powers $l\ge1$, by a polynomial in $l$ of degree at most $a_e-1$. This also holds after reversing an edge, by $\mathfrak r(1/x)=-\mathfrak r(x)$ and $g(1/x)=g(x)$. A further logarithmic derivative increases the bound by one. These facts follow directly from geometric series.

Choose distinct real numbers $h_i$ on the labels. Set

```math
                        z_i=Z_{B(i)} e^{\epsilon h_i}
```

with $B(i)$ the block of $i$, and take the coefficient of $\epsilon^0$. In the sum this is exactly the desired identification since the sum is Laurent polynomial. Work with distinct ordered radii for the $Z_B$. Coefficient extraction in $\epsilon$ can be done on these tori because only same-block edges have poles as $\epsilon\to0$. If their total cost is $c_0$, their product has pole order at most $c_0$. Remove those edges and expand the other factors to the required finite order. Expanding $e^{\epsilon m(h_i-h_j)}$ can contribute further powers of $m$, and expanding each other edge can contribute logarithmic derivatives. The **sum** of the extra powers and derivatives is at most $c_0$. Thus every resulting term still satisfies [(H4)](#eq-h4), now with the remaining edges on the $b$ blocks and their updated costs. Those edges still connect the blocks.

<a id="sec-23-3"></a>

### 23.3 A polynomial count of flows

Orient every remaining edge so its ratio has modulus less than one. The graph is directed acyclic because of the strict order of radii. Expand all edge factors in their absolutely convergent series. Split edges into inactive ones using their constant term and active ones carrying strictly positive integer powers $l_e$. Write $E_+$ for the latter and $c$ for the number of connected components of their undirected graph, including isolated vertices. The constant term requires the incidence equations on the active graph

<a id="eq-h5"></a>

```math
               \mathsf B l=m(\mathbf e_{B(j)}-\mathbf e_{B(i)}),
                                                                    \tag{H5}
```

where the column of $\mathsf B$ is numerator minus denominator. Each flow is weighted by a polynomial of total degree at most $\sum_{e\in E_+}(a_e-1)$, in addition to $m^a$. If the two endpoints agree, the only nonnegative flow is zero by acyclicity. In all cases the feasible nonnegative flows are bounded at fixed $m$. For example successive cuts in the ordering of the vertices have all crossing edges oriented the same way and their total flow is at most $m$.

We record the counting fact with its justification. The nonnegative polytope at $m=1$ has dimension at most $|E_+|-b+c$, the dimension of the kernel of the incidence matrix. Its vertices are integral. Indeed edges of a positive undirected cycle, including a two-edge cycle of parallel edges, allow a flow perturbation of both signs while preserving the constraints. The support of a vertex is therefore a forest, and solving at leaves gives integer entries. Strict positivity on active edges is enforced by inclusion-exclusion of the zero-coordinate faces.

For a lattice polytope of dimension $d$ and a polynomial weight of degree $l$ the weighted count in its $m$-fold dilation is polynomial in positive integers $m$ of degree at most $d+l$. Here is a direct verification. Triangulate with the vertices, for example by recursively coning the facets not containing the first vertex in a fixed ordering, always using the induced order on faces. Intersections are faces, so inclusion-exclusion reduces to simplices. For vertices $v_0,\ldots,v_d$ lift them to $(v_j,1)$. Every lattice point in their cone decomposes uniquely as a lattice point in their half-open parallelepiped plus a sum of nonnegative integer multiples of the lifted vertices, by removing the integer parts of the unique coefficients. At each of the finitely many parallelepiped points the remaining weight is a polynomial in the multiples, of degree at most $l$. Expand it in products of binomials $\prod_j\binom{m_j}{l_j}$. The height generating series for this product is

```math
              \frac{z^{h+\sum l_j}}{(1-z)^{d+1+\sum l_j}},
```

where the initial height $h$ lies between zero and $d$. Its coefficient at $m$ equals the polynomial $\binom{m-h+d}{d+\sum l_j}$ even at small nonnegative $m$, since there it vanishes when required. This proves the counting fact, including for lower-dimensional faces. Empty polytopes contribute zero. The restriction to positive $m$ allows strict-coordinate inclusion-exclusion even when distinct faces collapse at dilation zero.

The degree of the weighted count from [(H5)](#eq-h5), including $m^a$, is consequently at most

```math
   a+\sum_{e\in E_+}(a_e-1)+|E_+|-b+c
       = a+\sum_{e\in E_+}a_e-b+c
       \ \le\ 2n+1-b .
```

For the final inequality at least $c-1$ inactive edges, each costing at least one, are needed to connect the components. This also covers an empty active set. We have proved the claim after [(H2)](#eq-h2), and hence the joint polynomiality

<a id="eq-h6"></a>

```math
       M_n(N,m)=P_n(N,m),\qquad
       \deg_N P_n\le n,\quad \deg_{\rm total} P_n\le2n
                    \quad (1\le m<N).                            \tag{H6}
```

<a id="sec-23-4"></a>

### 23.4 Determining the leading part

Reflection gives $P_n(N,m)=P_n(N,N-m)$ as a polynomial identity. Indeed take all positive integer values of $m,N-m$ independently and use the equality on that grid. Write $P_n^{[2n]}$ for the homogeneous part of degree $2n$, possibly zero. By [(H6)](#eq-h6) it is divisible by $m^n$. Reflection implies divisibility by $(N-m)^n$ as well. Thus for a constant $c_n$,

<a id="eq-h7"></a>

```math
                  P_n^{[2n]}=c_n m^n(N-m)^n.                     \tag{H7}
```

All odd moments vanish by time reversal of the tracial pairing combined with reflection. To compute the even ones, fix each positive integer $m$ and let $N\to\infty$. The spectral probability distribution in units $J\pi^2/N$ has moments $M_n(N,m)/N^n$. By [(B5)](#eq-b5) of [the finite-ring Euler limit](#sec-21) its characteristic functions converge to $\operatorname{sinc}(mu)$ at argument $u$, by taking $t_N=uN/(J\pi^2)$. This is the uniform law on $[-m,m]$. Convergence of every moment follows from the bounded higher even moments supplied by [(H6)](#eq-h6) at fixed $m$. Equivalently, take weakly convergent subsequences using the bounded second moment, identify them by the characteristic functions and then truncate powers with the higher moments. Consequently for even $n$ the polynomial coefficient of $N^n$ is exactly $m^n/(n+1)$ at every positive integer $m$. Comparing its highest $m$ power with [(H7)](#eq-h7) gives $c_n=1/(n+1)$.

Finally let $m/N\to x=q/(2\pi)$. Terms of degree less than $2n$ vanish upon division by $N^{2n}$. The limiting physical moments for even $n$ are

```math
                  \frac{(J\pi^2 x(1-x))^n}{n+1} .
```

At $m=0$ the spin is conserved and the conclusion at $x=0$ still holds. The moments determine a unique probability measure by compact support, as in [the velocity proof](#sec-15), and passage to weak limits uses the same higher-moment bounds. This proves [(H1)](#eq-h1).

The result also gives the infinite-line answer directly. Truncation of the ring exchange and the line exchange at distance $M$ changes each fixed physical moment by $O_n(M^{-3/2})$ in unit exchange, by the bounded-size sector argument of [(V3)](#eq-v3) and [(L5)](#eq-l5). At fixed $M,n$, the support of the nested commutators lies within $nM$ of the first site. As in the last step of the velocity proof they lift to the line, with fixed displacement phases tending to those at $q$, and the coefficients tend to $1/r^2$. Removing the cutoff identifies the moments with those in the line fiber at momentum $q$, and the same compact-support argument identifies its measure. This last statement uses the Fourier fiber definition of the spin correlation and requires no absolute convergence assumption on a spatial sum at the inverse-square point.

<a id="sec-24"></a>

## 24. A residue proof of the box law

Use unit exchange and $z_j=\exp(-2\pi\mathrm i j/N)$ on the
Haldane–Shastry ring. Write

```math
 \begin{aligned}
  X_m^a&=\sum_j z_j^m S_j^a,\qquad
  \mathfrak r_{ij}=(z_i+z_j)/(z_i-z_j),\\
  g_{ij}&=4z_i z_j/(z_i-z_j)^2,\qquad
  G=\sum_{i<j}g_{ij}\mathbf S_i\cdot\mathbf S_j,\\
  Q^3&=\mathrm i\sum_{i<j}\mathfrak r_{ij}(\mathbf S_i\times\mathbf S_j)^3,
     \qquad
  M_n(N,m)=\frac2N\varpi_N\big(X_{-m}^-(-\operatorname{ad}_G)^n X_m^+\big).
 \end{aligned}
```

Here $\varpi_N$ is normalized trace and the physical Hamiltonian is
$-(\pi/N)^2G$. We give the joint polynomial degree bound directly
on the roots without the differential deformation of the moments
or a count of flows. For the zero-field size degree we use a
mode commutator and the [one-spin velocity law](#sec-15). We use labels [(L1)](#eq-l1)–[(L5)](#eq-l5) from that calculation and [(B7)](#eq-b7) from [the finite-ring calculation](#sec-21).

<a id="sec-24-1"></a>

### 24.1 Eliminating one root at a time

For every $n$ there is a single polynomial in the two variables
$N,m$ of total degree at most $2n$ giving $M_n(N,m)$ on the full
domain $1\le m<N$.

To see this, expand the nested commutator into Pauli letters and
group terms according to their equality pattern of site labels.
Each bond must touch the current support to give a nonzero term.
Keep all labels ever used, including any erased letter. The graph
of these $n$ bonds on the labels is connected. The final probe
cannot introduce a new site since it would have zero trace there.
Thus the site sum in each pattern runs over injective assignments
of graph vertices to roots, weighted by the product of $n$ edge
factors $g(z_i/z_j)=4(z_i/z_j)/(z_i/z_j-1)^2$ and a phase
$(z_s/z_b)^m$ from the input at $s$ and probe at $b$. All other
coefficients are independent of $m,N$. One can use the ordered
bond sum with a prefactor $1/2$ to avoid any ordering constraint
on the site labels. By common rotation fix $z_b=1$, canceling
the normalization $1/N$. If $s=b$ the phase is one.

Eliminate vertices other than $b$ one at a time, leaving $s$
until last if distinct. Every current edge factor has the form
of an iterated Euler derivative of $g(x)$, regular and vanishing
at both zero and infinity. Give it budget $2+d$ for $d$ derivatives,
an upper bound for its pole order at one. Initial total budget is
$2n$. For the vertex to eliminate write its root as $z$. Omit
the phase from the remaining product and use the kernel

```math
                    \frac{N z^{a-1}}{z^N-1}\,dz,\qquad
        a=N\ \text{for an ordinary vertex},\qquad
        a=m\ \text{for the phase vertex}.
```

Its residue at a root is that root to the power $a$. There is
no pole at zero. At infinity the kernel coefficient is $O(1/z)$
and at least one incident edge vanishes there by connectivity.
The desired sum over unoccupied roots is therefore minus the sum
of the residues at the occupied roots. This also holds when
there are no unoccupied roots.

At an occupied root $z_j$ put $z=z_j e^u$. The kernel becomes

```math
 z_j^a\,\frac{N e^{au}}{e^{Nu}-1}\,du .
```

The factor $z_j^a$ equals one under our elimination order.
The coefficient of $u^{l-1}$ in the fraction is a polynomial
of degree at most $l$ in $N,m$ by the Taylor series of
$v/(e^v-1)$. The edges joining the removed vertex to $j$
are Laurent series with total pole order at most their summed
budget $d_0$. Their coefficients are constants. Taylor expansion
of the other incident edges to total order $h$ adds exactly $h$
Euler derivatives, with signs depending on orientation.
Taking a residue requires $l+h\le d_0$. Thus the degree of
the scalar polynomial coefficient plus the budget of surviving
edges never increases. This includes a merger with a vertex
not adjacent to the one removed, in which case $d_0=0$.
Contraction preserves connectivity, deleting loops and keeping
all parallel edges. Iterating to the one remaining vertex proves
the assertion. Injective sums on more than $N$ vertices cause no
exception, since the elimination formula is applied conditionally
on each injective assignment of the remaining vertices.

This degree argument holds verbatim for **centered longitudinal**
modes in a homogeneous product state proportional to
$\exp(h X_0^3)$, with $p=e^h/(1+e^h)$ and their equal-time variance in the normalization.
Each local spin at the two external insertions is replaced by
$S_j^3-\varpi^{(p)}(S_j^3)1$ so neither can act as a lone new probe.
The local trace coefficients then depend on $h$ only.

<a id="sec-24-2"></a>

### 24.2 The degree in size at zero field

At the roots one has $[G,Q^3]=0$. Directly, the three-site terms
cancel by the addition identity in the proof of [(L3)](#eq-l3), and the
one-site coefficient is proportional to $\sum_{j\ne i}g_{ij}\mathfrak r_{ij}$,
zero by pairing opposite displacements. Spin rotations give the
same statement for the other axes.

For an integer $m\ge1$ we have exactly

<a id="eq-dg1"></a>

```math
 [G,X_m^+]=2m[Q^3,X_m^+]+2m X_m^3 X_0^+
      +4\sum_{a=1}^{m-1}(m-a)X_{m-a}^3 X_a^+ - m^2 X_m^+ .       \tag{Dg1}
```

Indeed for the coefficient of $S_i^3S_j^+$, $i\ne j$, the
difference after removing the first term follows from

```math
  \frac{4x(x^m-1)}{(x-1)^2}
        -2m\frac{x+1}{x-1}
    = 2m+4\sum_{a=1}^{m-1}(m-a)x^a,\qquad x=z_j/z_i .
```

The diagonal terms added in forming the products give $m^2 X_m^+$
since $S^3 S^+=S^+/2$. Rotations of [(Dg1)](#eq-dg1) suffice for all axes.

Write $Y_a^b=X_a^b/\sqrt N$. On the tracial spaces of words with
at most a fixed number of occupied sites both left multiplication
by $Y_a^b$ and $`N^{-1}\operatorname{ad}_{Q^b}`$ have bounded norm,
increasing the number of occupied sites by at most one. For the
former this is the insertion, deletion and unchanged-site count
in the proof of [(B7)](#eq-b7). For the latter use [(L5)](#eq-l5) since the square
sum of the bond coefficients at one site is $O(N^2)$.

For fixed $m,n$ we claim

<a id="eq-dg2"></a>

```math
 \left\|
    \left(\frac{\operatorname{ad}_G}{N}\right)^nY_m^+
    -\left(\frac{2m\operatorname{ad}_{Q^3}}{N}\right)^nY_m^+
 \right\|_2=O_{m,n}(N^{-1/2}).                                 \tag{Dg2}
```

Indeed [(Dg1)](#eq-dg1) divided by $N\sqrt N$ gives the first step, the
products having coefficients $O_m(N^{-1/2})$ in normalized modes.
For induction commute $`\operatorname{ad}_G`$ through every
$`\operatorname{ad}_{Q^b}`$, and use Leibniz's rule on products
of modes. This produces a bounded number of terms at fixed $m,n$
involving only normalized modes with indices at most $m$ and
normalized commutators. To see the norm bound without requiring
multiplication by a general trace-$L^2$ vector, first express each
term as a string of operations of left multiplication by normalized
modes and normalized commutators, applied to the identity.
Commuting $`N^{-1}\operatorname{ad}_G`$ through such an expression
uses [(Dg1)](#eq-dg1) at a left multiplier. Left multiplication by a commutator
$[Q^b,Y]$ is itself the commutator of $`\operatorname{ad}_{Q^b}`$
with left multiplication by $Y$. Thus one stays in this class
with length bounded in terms of $n$ only. Every term involving
the error part of [(Dg1)](#eq-dg1) retains at least one factor $N^{-1/2}$,
whereas the pure first term iterates as displayed. This proves [(Dg2)](#eq-dg2).

It follows that $M_n(N,m)=O_{m,n}(N^n)$ at every fixed positive
integer $m$. Since the function is already polynomial in both
variables, each coefficient of $N^j$ with $j>n$ vanishes at all
positive $m$ and hence identically.

In addition the normalized commutator on the right of [(Dg2)](#eq-dg2) has
limiting moments given by the uniform law on $[-m,m]$. Indeed
$(\pi/N)Q^3$ is the ring velocity generator in [(L4)](#eq-l4). The same
limiting moments hold in $Y_m^+$ as in $Y_0^+$ because at fixed
bond cutoff and fixed moment only finitely many displacement
phases occur and they tend to one. Removing the cutoff costs
$O_n(\text{cutoff}^{-1/2})$ uniformly in $N$ by [(L5)](#eq-l5).
Using [(L1)](#eq-l1) and the factor $2m/\pi$, for even $n$ the coefficient
of $N^n$ in $M_n$ is therefore $m^n/(n+1)$.

<a id="sec-24-3"></a>

### 24.3 Extracting all wave numbers

The degree-$2n$ part is divisible by $m^n$ by the size bound.
Reflection $m\mapsto N-m$ is a polynomial identity on the
two independent positive integers $m,N-m$. Thus the same part
is divisible by $(N-m)^n$. For even $n$ it must be
$[m(N-m)]^n/(n+1)$, using the coefficient just computed.
Odd moments vanish by isotropy, reflection and the tracial
pairing. Restoring the energy units gives precisely the moments
of the uniform law of half-width $J q(2\pi-q)/4$ at every
$q=\lim 2\pi m/N$. The limiting law is moment determinate and
the bounded higher even moments give tightness and passage
of moments as in [the all-momentum argument](#sec-23).

<a id="sec-25"></a>

## 25. Every filling at infinite temperature

The longitudinal formula equation [(H1)](#eq-h1) in fact holds throughout the family of infinite-temperature product states with any fixed filling, after replacing the amplitude $1/4$ by the static susceptibility. The proof here gives a second way to determine the leading coefficient in [(H7)](#eq-h7), independent of the propagation argument or a preliminary Euler limit.

Let the one-site density matrix be diagonal in the third spin with probabilities $p,1-p$ for up and down. Put $s=p-1/2$, $\chi_p=p(1-p)$, $Z_j=S_j^3-sI$ and use the product state $\varpi^{(p)}$. This is a grand-canonical state with a dimensionless magnetic bias held fixed as inverse temperature goes to zero. Take

```math
 \mathcal Z_m=\sum_{j=1}^N z_j^m Z_j,\qquad z_j=e^{-2\pi\mathrm i j/N},
 \qquad C_{N,p}(q_N,t)=
      \frac1N\varpi^{(p)}(\mathcal Z_{-m}\,\alpha_t(\mathcal Z_m)).
```

For $0<p<1$ and $1\le m<N$ the normalized longitudinal moments

```math
   M_{n,p}(N,m)=\frac{1}{N\chi_p}\,
       \varpi^{(p)}\big(\mathcal Z_{-m}(-\operatorname{ad}_G)^n
                                         \mathcal Z_m\big)
```

are in exactly the frequency convention of [(M1)](#eq-m1). Since the state commutes with $G$ the spectral measure is positive of unit mass after normalization by $\chi_p$. We show that for $q_N=2\pi m/N\to q\in[0,2\pi]$,

<a id="eq-z1"></a>

```math
 \boxed{\displaystyle
 \lim_{N\to\infty}C_{N,p}(q_N,t)
      =\chi_p\,\operatorname{sinc}\left(\frac{Jq(2\pi-q)}4 t\right).} \tag{Z1}
```

The two pure polarizations give zero connected correlations identically. The law of the normalized frequency converges weakly as in [(H1)](#eq-h1).

<a id="sec-25-1"></a>

### 25.1 Polynomiality with a bias

Both degree bounds of [(H6)](#eq-h6) remain valid. In [the moment argument](#sec-22) apply rotations of the **operator** identity [(M2)](#eq-m2) to get the uncentered third spin formula. The scalar subtracted in $\mathcal Z_m$ contributes a scalar power sum under the parameter derivative. When expanding [(M4)](#eq-m4) one can use the uncentered spin at the starting site even with a centered final probe. Indeed applying the differential derivation to the difference produces a scalar times the identity, whose pairing with the centered probe vanishes. The same holds on each subset of the labels. The final probe of negative index may stay centered, since the added scalar power sum at index $-m$ has the same homogeneity and growth estimates. In the pole-removal argument the product density matrix commutes with every permutation and hence with the conjugating matrix at each collision. The trace with this insertion is unchanged by the conjugation. Permutation symmetry, [(M5)](#eq-m5), the exact-support subtraction and [(H3)](#eq-h3)–[(H6)](#eq-h6) now hold with the new normalization. In particular the last probe is centered in the chosen state, so cannot add a fresh label to any nonzero trace. These arguments use no invariance under global spin rotations of the biased state.

<a id="sec-25-2"></a>

### 25.2 A tree calculation at fixed mode index

Consider the coefficient of $N^n$ in the moment polynomial for any positive integer $m$. From [(H2)](#eq-h2), with $2$ replaced by $1/\chi_p$, only $r=n+1$ and the discrete partition into singletons can contribute. We therefore take a constant term in $n+1$ distinct variables, without identifying any of them. Use the raw expansion of $(-2\mathcal D)^n$ as in [(H3)](#eq-h3). At every step a new label must appear. Thus the graph on the labels starts at the initial site $i$ and acquires one new vertex by one edge at each step. It is a tree. A derivative applied to an existing rational factor may change its value but introduces a new edge through the coefficient $p_\ell$ of the differentiated label $\ell$, as in [(H4)](#eq-h4). No edge is repeated.

Choose any ordering of radii for the constant term, and let $j$ be the final probe position. On a tree, the only possible flow in [(H5)](#eq-h5) has zero magnitude off the unique simple path from $i$ to $j$. For $i=j$ it is zero everywhere. Each exchange commutator introduces a $g$ factor. It has zero constant term in either orientation, still true after any number of logarithmic derivatives. Hence **every exchange edge must lie on the simple path**. In particular at most one exchange edge can touch the original site $i$.

If any exchange commutator occurs, the first such commutator must touch the original spin since earlier operations were only parameter derivatives. It changes its third component to a transverse one by the elementary bond commutator. No subsequent exchange can touch that site, and a diagonal probe and diagonal density have zero trace with this single transverse factor. This eliminates the entire contribution from terms with commutators. This argument concerns the coefficient of $N^n$ only.

In the remaining terms, the spin stays at $i$ and therefore $j=i$ by centering. A derivative of an existing $\mathfrak r$ has zero constant term, so at every step the derivative must hit $z_i^m$. Only the star with $n$ new leaves attached to $i$ survives, giving scalar $(-2m p_i)^n$ restricted to distinct leaves. The pairing of the two spins is $\chi_p$. In a fixed order of radii the constant terms of $\mathfrak r_{ik}$ are $+1$ when the radius of $i$ is larger than that of $k$ and $-1$ when it is smaller. For a fixed center $i$ the $n!$ assignments of all distinct leaves to derivative steps have the same product, and the $n+1$ center choices give signs $(-1)^l$, $0\le l\le n$. Including the factor $1/2$ in $p_i$ at each step and the factorial from [(H2)](#eq-h2) gives

<a id="eq-z2"></a>

```math
      [N^n]M_{n,p}(N,m)
       =\frac{(-m)^n n!}{(n+1)!}\sum_{l=0}^{n}(-1)^l
       =\begin{cases}
               m^n/(n+1),& n\ \text{even},\\
               0,& n\ \text{odd}.
         \end{cases}                                             \tag{Z2}
```

Here $[N^n]$ denotes polynomial coefficient extraction at fixed $m$. This calculation also covers $n=0$.

Reflection still gives invariance under $m\mapsto N-m$. Thus [(H7)](#eq-h7) and [(Z2)](#eq-z2) prescribe the full part of degree $2n$. The moment argument of [Section 23.4](#sec-23-4) of the all-wave-number proof yields [(Z1)](#eq-z1), including the conserved mode $m=0$. More generally for any integers $1\le m<N$ with $m/N\to0$,

```math
 \frac{M_{n,p}(N,m)}{(Nm)^n}
 \longrightarrow
       \begin{cases}1/(n+1),&n\ \text{even},\\0,&n\ \text{odd}.\end{cases}
```

Indeed the other monomials $N^a m^b$ have $a<n$ and $a+b\le2n$. After division they are bounded by $(m/N)^{n-a}$ for $m\ge1$. This proves the finite-ring longitudinal Euler limit at every filling. None of these results identifies a transverse structure factor at nonzero polarization.

<a id="sec-26"></a>

## 26. Transverse spin at arbitrary magnetic bias

Use the Haldane–Shastry ring and the sign of the Fourier modes
in [the moment proof](#sec-22). The product state $\varpi^{(p)}$
has up probability $p$ and down probability $1-p$. Write
$s=p-1/2$, $a=2s$, and

```math
  S_m^\pm=\sum_{j=1}^N z_j^m S_j^\pm,\qquad
  z_j=\exp(-2\pi\mathrm i j/N),\qquad
  E(q)=Jq(2\pi-q)/4 .
```

For $0<p<1$ let $U$ have the beta distribution of parameters
$1+a,1-a$, and put $X=2U-1$. Its density on $(-1,1)$ is

```math
     \frac{1}{2\,\mathrm B(1+a,1-a)}
                    \left(\frac{1+x}{1-x}\right)^a .
```

For any sequence $0\le m<N$ with $2\pi m/N\to q\in[0,2\pi]$ and
any fixed $t$,

<a id="eq-x1"></a>

```math
 \boxed{\displaystyle
   \lim_{N\to\infty}\frac1N
        \varpi^{(p)}\big(S_{-m}^-\,\alpha_t(S_m^+)\big)
       =(1-p)\,\mathbb E e^{\mathrm i t E(q)X}.}                  \tag{X1}
```

The normalized frequency law converges weakly to the law of $E(q)X$.
The reversed choice of signs follows by interchanging $p,1-p$,
so the prefactor becomes $p$ and $X$ is reflected. At $p=1/2$
this reduces to the uniform law. At $p=0$ the raised-spin law
is the single mass at $-E(q)$, while at $p=1$ the raised-spin
correlator vanishes. The bias enters the state only. Time evolution
in [(X1)](#eq-x1) has no Zeeman term.

<a id="sec-26-1"></a>

### 26.1 The degree bounds

For $0\le p<1$ and $1\le m<N$ replace the trace moments [(M1)](#eq-m1) by

```math
 M_{n,p}^+(N,m)=
    \frac{1}{N(1-p)}
      \varpi^{(p)}\big(S_{-m}^-\,(-\operatorname{ad}_G)^n S_m^+\big).
```

Here $H_N=-J(\pi/N)^2G$. Positivity and unit mass of the normalized
spectral measure follow since the state commutes with $H_N$ and
$\varpi^{(p)}(S_j^-S_j^+)=1-p$. Equations [(M2)](#eq-m2) through [(M7)](#eq-m7) apply with
this product state and normalization. Indeed the probe $S_j^-$
has zero one-site expectation, the product density commutes with
the swap and with the collision conjugation, and all spin rotations
used in [(M2)](#eq-m2) are operator identities. No rotation of the state is
required. The joint degree proof [(H2)](#eq-h2) through [(H6)](#eq-h6) also applies,
so $M_{n,p}^+$ has degree at most $n$ in $N$ and total degree at
most $2n$ in $N,m$. Reflection remains valid at each $p$.
Odd moments need not vanish in this pairing.

<a id="sec-26-2"></a>

### 26.2 What survives on a tree

As in [the longitudinal argument](#sec-25), the coefficient
of $N^n$ uses only the constant term on $n+1$ distinct labels,
prior to any identifications, divided by $(n+1)!(1-p)$. Expand
$(-2\mathcal D)^n S_m^+$ in the original derivation. At every
step a new vertex must be introduced by one edge. The resulting
tree starts at the site $i$ of $S_i^+$, and the final probe is at
some vertex $j$. Fix any strict ordering of the radii of the
variables. Every factor is expanded in the ratio of the smaller
to the larger radius.

There are two independent constraints on a nonzero constant term.

* The exponents on the edges are uniquely determined by the
  external powers $z_i^m z_j^{-m}$. They are zero off the
  unique simple path $i\to j$, and on that path they require
  the ratio $(z_{\rm next}/z_{\rm previous})^m$ at each step.
  Thus the radii strictly decrease along the path. Every exchange
  edge lies on the path, since its factor $g$, even after Euler
  differentiation, has zero constant term.
* Local spin charge also has to balance. Expand each exchange
  into its diagonal and two transfer terms. Each transfer contributes
  a unit of charge at one endpoint and its negative at the other,
  while the derivative edges carry no spin charge. A trace in the
  diagonal product state vanishes unless all site charges balance.
  Thus every edge of the path must be a transfer, by cutting the
  tree at that edge and summing the charges on one component.
  When $i=j$ the path is empty and there are no exchanges.

It follows that the exchanges are exactly the path, taken in order
as new vertices are added. In the commutator at an active vertex
$v$, for a new site $w$ the spin factor is

```math
 -[\mathbf S_v\cdot\mathbf S_w,S_v^+]
                =S_v^3S_w^+-S_v^+S_w^3 .
```

Only the first term transfers the charge. It leaves a single
$S_v^3$ whose one-site expectation is $s$. The terminal probe
contributes $1-p$, canceled by the normalization. The edge series
$g=4\sum_{l\ge1}l(z_w/z_v)^l$ gives $4m$ on the specified power.
Thus a transfer has weight $4ms$.

The derivative edges need a product-rule check. Fix the final
edge powers just described, and use the convergent series in the
given ordering of radii **before** applying the Euler derivatives.
Differentiation preserves each edge power. At any intermediate
stage the selected monomial of the factors already present,
including the initial $z_i^m$ and excluding the final probe, is
$z_v^m$ times a constant, where $v$ is the current endpoint of
the exchange path. The earlier transfer powers telescope, and
every off-path edge has power zero. Thus the sum of all Leibniz
terms of the next $-2\partial$ can only attach a new leaf at
$v$. Its coefficient for a new label $w$ is $-m$ times the
constant term of $\mathfrak r_{vw}$. This is $-m$ if the radius of $v$
is larger, and $+m$ otherwise. This calculation includes all
ways to differentiate earlier exchange factors. It also rules
out further branches from the derivative leaves.

<a id="sec-26-3"></a>

### 26.3 Averaging the orders of the radii

Specify $k$ transfers and nonnegative numbers $d_0,\ldots,d_k$
of derivative steps at the successive path sites, with
$\sum d_b=n-k$. This determines the temporal sequence of operations.
Each assignment of the $n+1$ distinct labels to the initial vertex
and successive new vertices is counted once. The factor
$1/(n+1)!$ therefore amounts to averaging a uniformly random
order of their radii. Generate the order by independent uniform
variables on $(0,1)$ attached to the vertices. Write
$u_0,\ldots,u_k$ for the path variables. They must occur in
decreasing order, and each derivative leaf at $u_b$ contributes
the conditional mean $m(1-2u_b)$. We obtain

<a id="eq-x2"></a>

```math
 \begin{aligned}
 [N^n]M_{n,p}^+(N,m)&=m^n c_n,\\
 c_n&=\sum_{k=0}^n(4s)^k
    \int_{1>u_0>\cdots>u_k>0}
       \sum_{d_0+\cdots+d_k=n-k}
              \prod_{b=0}^k(1-2u_b)^{d_b}\,d\mathbf u .
 \end{aligned}                                                    \tag{X2}
```

The sum over the $d_b$ is symmetric in the path variables, so
one can integrate over the whole cube and divide by $(k+1)!$.
In particular $c_0=1$ and $c_1=2s$.

In the generating series for the $c_n$ each path vertex now
contributes $`\int_0^1 [1-z(1-2u)]^{-1}\,du=\operatorname{arctanh}(z)/z`$.
Therefore

<a id="eq-x3"></a>

```math
 \begin{aligned}
   \sum_{n\ge0}c_n z^n
     &=\sum_{k\ge0}\frac{(4sz)^k}{(k+1)!}
              \left(\frac{\operatorname{arctanh}z}{z}\right)^{k+1}\\
     &=\frac{[(1+z)/(1-z)]^a-1}{2az} .
 \end{aligned} \tag{X3}
```

At $a=0$ take the continuous limit. For $|a|<1$ this is
$\mathbb E(1-zX)^{-1}$. Indeed put $r=2z/(1+z)$ and use
$\mathbb E U^b=(1+a)_b/(2)_b$ with rising factorials from the
beta integral. The required series is

```math
     \frac1{1+z}\sum_{b\ge0}\frac{(1+a)_b}{(2)_b} r^b
       =\frac{(1-r)^{-a}-1}{a r(1+z)}
```

by the binomial series. At $a=-1$ the result is $1/(1+z)$,
giving the single mass at $-1$ in normalized units.

Finally the two degree bounds and reflection imply that the
homogeneous degree-$2n$ part is $c_n[m(N-m)]^n$ exactly as in
[(H7)](#eq-h7). This includes odd $n$. Multiplication by $(J\pi^2/N^2)^n$
and passage to the limit therefore give all the moments
$E(q)^n c_n$. Compact support of the identified law and the
higher even moment bounds justify weak convergence. At $m=0$
the total spin commutes with $G$. This completes [(X1)](#eq-x1).

<a id="sec-27"></a>

## 27. Sources and scope

[Physics Commons PC-2169](https://openrsi.foundation/openrsi-physics/commons/p/PC-002169/) asks about infinite-temperature, zero-polarization transport in the hyperbolic Inozemtsev chain in the thermodynamic limit. Our main results concern the full product trace. The inverse-square endpoint calculations also allow arbitrary diagonal product states. All width claims specify a moment and the time statistic used. The proofs require neither completeness of a scattering basis nor a hydrodynamic closure.

<a id="sec-27-1"></a>

### 27.1 The chain and the origin of the question

* Bulchandani and Ha, [Hydrodynamics of spin transport in the Haldane-Shastry chain](https://arxiv.org/pdf/2407.08727#page=3), Eqs. (2)–(5), relate the current to the conserved rapidity operator at the inverse-square endpoint. Their [discussion on p. 13](https://arxiv.org/pdf/2407.08727#page=13) asks what happens along the interpolation.
* Anand et al., [Robustness of Kardar-Parisi-Zhang-like transport in long-range interacting quantum spin chains](https://arxiv.org/abs/2602.15933v2), Figs. 1(d) and 3, provide the direct numerical comparison. See also [the supplement on the crossover](https://arxiv.org/pdf/2602.15933v2#page=24) and [finite-polarization Drude fits](https://arxiv.org/pdf/2602.15933v2#page=28). The slow approach near the inverse-square limit makes extrapolation at small $\kappa$ especially delicate. Our threshold theorem locates the first order-one loss of normalized current memory up to constants. It does not locate a later transition into a specific scaling regime such as KPZ.
* In the same 2024 paper, [Bulchandani and Ha, Eqs. (78)–(81)](https://arxiv.org/pdf/2407.08727#page=12) predict a uniform velocity distribution and report an empirical longest-wavelength formula. Their [next page](https://arxiv.org/pdf/2407.08727#page=13) explicitly leaves a derivation of (81) for future work. We establish the infinite-temperature longitudinal prediction in the sense of characteristic functions and weak convergence of the frequency distributions, including biased product states. We prove (81) at every finite size in the zero-field trace and also derive a formula across the full Brillouin zone in the thermodynamic limit. This gives no pointwise assertion at a real-space front.
* Peysson, [Finite temperature structure factor in the Haldane–Shastry spin chain](https://arxiv.org/pdf/cond-mat/0302333#page=11), uses a form-factor expansion. The dynamic result in [Fig. 3](https://arxiv.org/pdf/cond-mat/0302333#page=12) includes two- and four-particle contributions. Our [all-momentum result](#sec-23) concerns the full spectral measure at infinite temperature and uses the finite-size frequency moments. The compact support and the uniform shape are both consequences of the moment argument. One cannot deduce that shape at lattice momenta by extrapolating the small-wave-number formula alone.
* De La Rosa Gomez, MacKay and Regelskis, [How to fold a spin chain](https://arxiv.org/pdf/1610.01523#page=6), Eqs. (4.5)–(4.6), give the exchange and the bilocal level-one Yangian with an orientation convention for its odd kernel. The generator is known. We retain and estimate the boundary terms in a finite interval and use the ordered two-spin term and a cubic operator built from it.
* Klabbers, [Thermodynamics of Inozemtsev's elliptic spin chain](https://arxiv.org/pdf/1602.05133#page=6), Eqs. (11)–(12), gives asymptotic Bethe equations for magnons. The change of spatial kernel used here concerns the action of the symmetry on operators. It does not determine a thermal spinon scattering matrix.
* Inozemtsev, [two-magnon solution, Eqs. (26)–(28)](https://www1.jinr.ru/Pepan/v-34-2/v-34-2-2.pdf#page=12), gives the hyperbolic scattering wave and energy. We verify the needed eigenfunctions directly in [the spectral support argument](#sec-13). The transfer from an infinite-temperature spectral gap to a constraint on few-spin-flip matrix elements is proved in [the projection argument](#sec-12).
* [A theory of quasiballistic spin transport](https://arxiv.org/pdf/2503.15756#page=2), Sec. II and Appendix A, discusses bounds from the instantaneous current variance and conditions for exact current conservation. We compute [the bare-current variance and the longer interval obtained using the Yangian](#sec-8). Nonconservation of the current by itself would leave its projection onto other conserved vectors undetermined.

<a id="sec-27-2"></a>

### 27.2 Projection and transport inequalities

* Prosen, [Lower bounds on high-temperature diffusion constants from quadratically extensive almost conserved operators](https://arxiv.org/pdf/1310.8629#page=2), Eqs. (2)–(7), uses boundary commutators and a propagation bound. We work with finite-range cutoffs of the charge in a translation-sum Hilbert space and time-average the separated endpoints. The argument does not assume existence of an ordinary Green–Kubo integral.
* Doyon, [Diffusion and superdiffusion from hydrodynamic projections](https://arxiv.org/pdf/1912.01551#page=24), Theorem 4.1 and Sec. 4.3, develops general lower bounds. [Appendices G and H](https://arxiv.org/pdf/1912.01551#page=59) discuss Prosen-type charges and a conditional width-exponent bound of $2/3$. That argument uses scaling and spacetime hypotheses, including the invariance discussed near (225). The unconditional lower bound in our proof is weaker than $2/3$.
* [Doyon's hydrodynamic projection theorem](https://arxiv.org/pdf/2011.00611#page=12), Eqs. (22)–(25), and [Ampelogiannis and Doyon on the linearised Euler equation](https://arxiv.org/pdf/2112.12747#page=34) are background for the conserved-space description. We derive the strong ballistic-scale limit for the spin vectors directly. The identification of the spin velocity measure uses the model-specific ordered-area identity.

<a id="sec-27-3"></a>

### 27.3 Related results for nearest-neighbor XXX

The endpoint has an extensive literature. These references are important for the scope of the claims.

* [Carmelo, Prosen and Campbell](https://arxiv.org/abs/1407.0732) and [Carmelo and Prosen](https://arxiv.org/abs/1611.08582) address zero-field spin stiffness and the absence of ballistic transport. Our object is the zero-frequency atom **after** taking the thermodynamic limit. Interchanging this limit and a finite-volume frequency projection would require justification.
* [Medenjak, Karrasch and Prosen](https://arxiv.org/abs/1702.04677) and [Ilievski et al.](https://arxiv.org/abs/1806.03288) study diffusion bounds and divergence using the curvature of ballistic transport in nearby sectors. [Carmelo and Sacramento](https://arxiv.org/pdf/2509.08741#page=6) also discuss divergence for the isotropic endpoint. We make no claim to have first predicted or argued for anomalous XXX transport.
* [Hexagon 2612.04305v1, Theorems 1.1–1.3 and Remark 1.2](https://hexagonmath.org/pdf/2612.04305v1#page=4), with Toru Tanaka listed as human sponsor and submitter, gives a microscopic lower bound on the **positive part** of the XXX second moment at selected dyadic times, and a variance estimate for a spin ramp. See [its discussion of scope and method](https://hexagonmath.org/pdf/2612.04305v1#page=5). This is the closest recent comparison for the two-end method. We did not run its formalization. Our observable is the signed moment, equal to a spatially summed current variance per site. It is different from the variance at a single cut. Our lower bound concerns every sufficiently long averaging interval starting at zero, with additional estimates on exceptional times. We derive it directly for the exponentially decaying hyperbolic exchange.

<a id="sec-27-4"></a>

### 27.4 Search record

The Commons catalog and all-state issue search were checked by problem number and model name. Related threads on [power-law exchange](https://github.com/OpenRSI-Foundation/physics-commons/issues/4087), [exchange fitting](https://github.com/OpenRSI-Foundation/physics-commons/issues/4584) and [second-neighbor perturbations](https://github.com/OpenRSI-Foundation/physics-commons/issues/4863) target other Hamiltonians or perturbation questions. Their conclusions are not used. We searched for Inozemtsev Drude weights, Yangian bounds, inverse-square crossover and microscopic spin superdiffusion, including recent preprints. We also checked [the microscopic spinon construction issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/3576), which addresses the eigenbasis and length-changing maps. Our calculation of thermal matrix elements does not use those maps. A second search for arbitrary-wave-number inverse-square structure factors and transverse correlations at fixed filling included recent manuscripts. We did not find the fixed positive $\kappa$ results or the full-momentum longitudinal and transverse formulas stated here. The search cannot exclude all independent work.

<a id="sec-28"></a>

## 28. Research record for PC-2169

*The following record describes the original submission on 22 December. References in the record to the layout or the README refer to the archived version.*

The dates below are 22 December 2026 in UTC+08. Intervals refer to work in a parallel autonomous AI session and overlap. This record is separate from a session export.

* 07:32–07:35. Read the problem, identified prior work in the catalog and searched all GitHub issue states. Opened the posed paper, the numerical update and the survey. Considered truncating the nondecaying Yangian kernel at a distance of order the inverse range parameter squared. A uniform derivative estimate suggested a current-memory window. Separate investigations started on how to exclude a ballistic projection, how to exploit two well-separated factors of the derivative, and related literature.
* 07:34–07:39. Developed a leftmost-site Fourier representation for Pauli words. The key estimate controls the momentum dependence of the generator by the terms moving the endpoint. This made it possible to compare the integrated current at small momentum with its zero-momentum value without postulating a scaling function. Used it also for the ballistic-scale propagation of conserved modes. An independent derivation used the ordered spin area and approximated the two evolved fields successively in the trace Hilbert space. Checked the finite-interval boundary term, signs and product limits.
* 07:36–07:45. Compared the thermodynamic-limit setting to the nearest-neighbor XXX literature, including Prosen-type bounds, conditional scaling arguments, the December positive-moment result on Hexagon, and Euler projection results. Checked the source for the hyperbolic Yangian and the convention for its kernel. Derived the comparison with the instantaneous current derivative.
* 07:38–07:44. Explored an identity coupling the signed moment to three-spin words. Derived a cubic spin operator from the ordered bilocal operator times total spin, with an independent calculation of the two-site and four-site contractions. Removed configurations with nearby sites in the leading term, averaged the remaining products at a common time shorter than the separation, and used orthogonality across diameter scales for a quantitative subballistic bound. Recorded separate all-time and density-one consequences of the current estimate.
* 07:42–07:48. Assembled the main proofs. Rechecked the separated-product estimates, the endpoint truncation, and the signs of the three-site identities. Compared commutators to direct rational Pauli multiplication for three lengths, the nearest-neighbor limit and two hyperbolic couplings. All tests in the algebra script passed. These finite checks concern identities and do not verify the asymptotic estimates.
* 07:46–07:54. Developed a local version of the cubic identity with a variable weight. Combined the scales before estimating derivatives. Used fractional lattice shifts and a summed derivative norm to avoid growth with the number of spectators. Independently checked the short-bond collisions with nonconstant weights, the signs of the two orientations, the order of scale choices and the restoration of the long bonds. Explored single-scale Pauli tensors as an alternative. Simple exponential-in-span trial tensors failed consistency checks at low order. No conclusion on optimality follows from those failed trials.
* 07:51–07:58. Reworked all coefficient bounds with the spatial and temporal scale given by the inverse square of the small parameter. Obtained both threshold bounds and the two-sided order of the spectral tail below a small multiple of the inverse range. Extended the spatial primitive to weights with a translation phase and to a separated spectator. Derived the uniform long-wavelength and single-cut estimates.
* 07:57–08:02. Revisited the predicted inverse-square spin velocity law and examined Lax-pair approaches. Constructed a commutator with the truncated third Yangian component acting on raising and lowering spins. Bounded its failure to commute with the Hamiltonian in fixed occupied-site sectors. Used a discrete Hilbert transform to control the uncut inverse-square generator. Developed a two-slot limit, separating disjoint Pauli words from products with hidden coincidences. An initial route to the velocity moments via strictly distinct-site paths produced additional terms on contractions. Replaced that route by a rational deformation of finite-spin traces.
* 08:00–08:04. Checked the deformation at the common origin of consecutive position ratios and at roots of unity. Independently compared finite matrix moments and the differential identity. Used the norm change of the ordered area to calculate the linear coefficient of the current loss and its spectral counterpart. Retaining the full smooth residual of the bilocal kernel then gave a scaling function at times of order the range. Its curvature at the origin matches the instantaneous variance, allowing a tightness argument also for shorter times.
* 08:04–08:10. Rechecked the rational trace identity, finite-ring cotangent moments and short-time coefficient. Prepared finite matrix tests through nine sites for the velocity law. Applied a one-winding twist to the Hamiltonian, then used a triangular representative inside the trace to prove the longest-wavelength formula of Bulchandani and Ha. Checked the zero-field convention against the paper. A literal extension to larger wave numbers fails already at size four.
* 08:06–08:13. Explored the first departure from the ballistic velocity profile at nonzero spatial momentum. Used ordered spin slots, two applications of Duhamel's formula and a regular derivative on the two open half-lines. This yielded a coefficient in a nested small-parameter limit. Considered a full interacting hierarchy but did not establish its self-adjointness. Rechecked the finite twist on higher powers of a helical spin mode. A proposed no-transfer simplification for all powers failed at three sites and power two. Retained the triangular formula and a test of all powers through size eight.
* 08:10–08:15. Used the rational parameter vector field on a spin mode of positive integer degree. The commutator with the rational exchange leaves a sum of products of modes with the same total degree after removing the spin-rotation term. Noticed that conjugating by a multiple of the symmetric two-spin projection plus the antisymmetric projection removes the collision singularity within the trace. Counting the labels introduced by a derivation then gave polynomial dependence on ring size. Independently evaluated the Fourier transform of the initial-loss profile and obtained its closed form and the full limiting spectrum of the current derivative. Checked the real-space integral, spectral integral, spectral mass and profile curvature by numerical quadrature.
* 08:14–08:19. To control the degree in mode number, expanded at unequal radii, keeping track of pole orders through identifications of spin labels. The surviving coefficient sums count weighted integer flows on acyclic graphs. Combined the two degree bounds and reflection to obtain the full limiting frequency law. Checked the fourth moment at several sizes through 1024 by direct summation of pair and triple coefficients. Separate matrix checks and modular calculations tested higher moments. The term of maximal degree in ring size at fixed mode number has a tree expansion. This reduces the leading coefficient at arbitrary longitudinal polarization to a signed star count. Rechecked the result against existing infinite-temperature and long-wavelength calculations.
* 08:19–08:25. Rechecked the weighted path expansion independently and separated the dependence on the polarization from the degree computation. Wrote the transverse result and an alternative residue bound. Derived an integrated one-cut lower bound from the frequency inequality. Rechecked the live problem and searched contributions and all issue states for overlap. No earlier submission to this problem was identified. Reviewed the distinction between the signed moment, transport of a single mode and the central profile.
* 08:21–08:29. Tested the spectral-gap implication against localized wave packets. Wrote out the transfer to polarized states and scattering solutions at nonzero and zero total momentum. A direct finite-sum check of the two-flip equation at six values of the range parameter gave maximum absolute residual below 2.20e−13. Parallel internal reviews covered the rational mode identities, the real-time crossover analysis and the fixed-parameter estimates. Excluded a higher-order exploratory crossover calculation from this version.
* 08:21–08:32. Reproduced the seven commands listed in the README and reviewed the recorded outputs. At sizes 2 through 19 the longitudinal interpolation tests through moment eight gave ranks 6, 15, 28 and 45 and zero residuals modulo 232792561. The transverse test covers sizes through 15 and orders one to six at three biases. The independent onset quadratures agreed at five arguments, with total limiting torque mass about 0.09376847. Assembled the guide to the separate arguments, the problem statement and scope for expert assessment.
