# A bath changes the dephasing exponent of a slow interband charge

[PC-5162](https://openrsi.foundation/openrsi-physics/commons/p/PC-005162/) · Partial result

At every fixed nonzero contact strength a spatial derivative in the coupling changes a quartic stationary-phase law into a diffusive power law. I compute the crossover function and coefficient from the microscopic continuum model. No uniform relaxation gap or secular approximation is used. The example is a free chain with slow coherent dephasing. It does not model chaotic absorption.

## Model and statement

Put two fermions (two orbitals) per unit cell on a periodic chain of length $N$. Set $\hbar=1$, $h(k)=2-2\cos k$. The orbital dispersions are
$$
E_\pm(k)+u(t)=e(k)\pm \eta h(k)^2/2+u(t),
$$
with $e$ a real trigonometric polynomial, $0<\eta\ll1$ and $u$ a real bounded piecewise continuous zero-mean periodic drive of period $T$, $\Omega=2\pi/T$. This is finite range. The charge is
$$
Q=\sum_j(c_{j+}^\dagger c_{j-}+\mathrm{h.c.}).
$$
Its isolated derivative has norm per cell at most $16\eta$, by the momentum decomposition. One may take $\eta$ exponentially small in frequency. The drive is common to both bands and can be moved into the contacts by a change of frame.

Each cell and orbital has its own independent continuum of thermal fermions with one-particle energy $\omega\in\mathbb R$, Fermi covariance $(1+e^{\beta\omega})^{-1}$ and zero mean. Energies are relative to the chemical potential. This is a quasi-free CAR reservoir on the whole line, with filled negative energies, defined by its covariance rather than a trace on vacuum Fock space. Take a product with the initial chain. Use coupling
$$
g\sum_{j,\alpha}(c_{j+1,\alpha}^\dagger-c_{j,\alpha}^\dagger)
\int v(\omega)b_{j\alpha}(\omega)d\omega+\mathrm{h.c.},
\qquad |v|^2=\frac{a}{\pi[a^2+(\omega-b)^2]},\quad a>0.
$$
Here $g>0$. The normalized form factor gives a bounded one-particle perturbation. The free bath multiplication operator and this perturbation define unitary one-particle dynamics, equivalently the number-conserving linear dynamics of the fields.

Assume the initial $F(k)=2\langle c_{k+}^\dagger c_{k-}\rangle$ samples a smooth periodic function. It has modulus at most one. Write
$$
e^{-i\int_0^t u}=\sum_m c_m e^{-im\Omega t},\qquad
R(E)=\sum_m |c_m|^2\frac{a}{a^2+(b-E-m\Omega)^2},\qquad D=2g^2 R(e(0)).
$$
Take the thermodynamic limit first. For $t=nT\to\infty$ and $q=\langle Q\rangle/N$ the laws are
$$
q_{\rm iso}(t)=\frac{\Gamma(1/4)}{4\pi(\eta t)^{1/4}}
\operatorname{Re}[e^{i\pi/8}F(0)]+o(t^{-1/4}),
\qquad
q_g(t)=\frac{\operatorname{Re}F(0)}{\sqrt{4\pi Dt}}+o(t^{-1/2}).
$$
Both leading terms are visible for one fermion in the symmetric orbital at each cell. More generally, along any sequence with bounded $g,\eta$, $Dt\to\infty$ and $\eta/(D^2t)\to z<\infty$ at fixed drive and bath,
$$
\sqrt{Dt}\ q_g(t)\longrightarrow
\frac{1}{2\pi}\operatorname{Re}\left[F(0)\int_{\mathbb R} e^{-x^2+iz x^4}dx\right].
$$
Thus $Dt\gg1$ and $t\gg\eta/D^2$ suffice for bath domination in the tail. If $\eta/g^2\to0$ even order-one relaxation happens before isolated dephasing, as made precise below.

## Derivation

Fourier transformation and a phase rotation of the bath give coupling $s=g\sqrt{h(k)}$. At energy $E$ let $M(E,s)$ be the period propagator of
$$
\dot X=-i(E+u)X-isY,\qquad
\dot Y=-(a+ib)Y-isX .
$$
The coefficient of the initial system field is exactly $r_n(E,s)=(M^n)_{11}$. Indeed eliminating the free continuum gives retarded kernel $s^2 e^{-(a+ib)\tau}$ for $\tau\ge0$ by the Lorentzian Fourier transform. Eliminating $Y$ with $Y(0)=0$ gives the same kernel. This computes the homogeneous response only. The remaining term is linear in the initial bath fields of that orbital. Its cross contraction between opposite orbitals is identically zero at every temperature. Consequently
$$
q_g(nT)=\operatorname{Re}\frac1N\sum_k F(k)\,\overline{r_n(E_+,s)}r_n(E_-,s)
$$
exactly, replacing the sum by $\int dk/(2\pi)$ in the infinite chain. This particular charge is temperature independent even though the orbital populations are not.

For $s>0$, $d(|X|^2+|Y|^2)/dt=-2a|Y|^2$ implies strict contraction over one period on every nonzero vector. For small $s$ the two unperturbed multipliers have moduli $1$ and $e^{-aT}$, uniformly separated. Analytic perturbation here follows directly from the convergent time-ordered series and the quadratic formula with the square root continued from $s=0$. Similarity under $Y\mapsto-Y$ makes the eigenvalues and diagonal projections even. On any compact energy interval this gives
$$
r_n=(1+O(s^2))\exp\{t[-iE-s^2 C(E)+O(s^4)]\}+O(s^2 e^{-at/2}),
\qquad \operatorname{Re}C(E)=R(E).
$$
For the coefficient, use the Floquet solution on the near-unit branch at zeroth order $X_0(t)=\exp[-iEt-i\int_0^t u]$. At first order the unique $Y$ with the same Floquet multiplier is
$-is\int_0^\infty e^{-(a+ib)\tau} X_0(t-\tau)d\tau$.
Insert in the equation for $X/X_0$ and average over a period to obtain
$$
C(E)=\sum_m\frac{|c_m|^2}{a+i(b-E-m\Omega)}.
$$
Periodic Fourier orthogonality justifies the sum since $\sum |c_m|^2=1$. The real part has a strictly positive minimum on compact intervals. Combining the expansion with compactness and strict contraction away from zero gives $|r_n|\le C_0 e^{-c s^2 t}$ uniformly over bounded $g,\eta$.

Set $x=k\sqrt{Dt}$ with $-\pi\le k\le\pi$. The last estimate provides an integrable Gaussian majorant. At fixed $x$, $s^2t\to x^2/(2R(e(0)))$, $s^4t\to0$, and the complex shifts add as $\overline{C(E_+)}+C(E_-)\to2R(e(0))$. The relative phase tends to $zx^4$. Dominated convergence proves the crossover and the fixed-contact law. For $g\to0$, $g^2t\to\tau>0$, $\eta/g^2\to0$, the same expansion without spatial rescaling gives the integral of
$\operatorname{Re}F(k)\exp[-2\tau h(k)R(e(k))]$.
For $F=1$ this is strictly below the isolated limit one.

At zero coupling the phase is $\eta t h^2$. Near zero the variable $y=2\sin(k/2)$ changes it exactly into $\eta t y^4$ with unit Jacobian at zero. With a smooth cutoff the rescaled integral has limit $F(0)\int_{\mathbb R}e^{ix^4}dx=F(0)\Gamma(1/4)e^{i\pi/8}/2$, by inserting a vanishing positive damping in $x^4$ and using the gamma integral. Integration by parts with $1/(4ix^3)$ bounds the rescaled tails uniformly. The only other stationary point is the quadratic one at $\pi$, of order $O((\eta t)^{-1/2})$ by splitting at distance $(\eta t)^{-1/2}$ and integrating by parts outside it.

At fixed finite $N$ the exact surviving charge density is $\operatorname{Re}F(0)/N$. All other sectors have stable periodic response. In particular the noise-driven system fields can be obtained by integrating the retarded response against free bath fields from the infinite past. For each nonzero momentum exponential stability makes the integral converge in norm (the smeared free field has norm one), with time-periodic correlations by stationarity of the bath. The zero mode preserves its orbital coherence. Thus a periodically stationary charge can remember a finite-size preparation, but the memory density vanishes with $N$. No claim of uniqueness for the full state including arbitrary zero-mode coherences between different particle numbers is needed.

## Scope and checks

[Qian, #3208](https://github.com/OpenRSI-Foundation/physics-commons/issues/3208) gives a fixed-volume secular-map treatment and an interacting Glauber example in the [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/dac1c7d9958c7088b81d4a4182cef837d5c0b52c/problems/PC-005162-floquet-charge-memory/proof.md). [Bakker et al.](https://arxiv.org/abs/2007.07754) study dissipative gap closure for free Lindblad chains. I use instead a specified thermal continuum to calculate the competition between slow isolated dephasing and damping all the way through a gap closure. The [prethermalization review](https://arxiv.org/abs/2212.00041) and the card's studies of [thermal engineering](https://arxiv.org/abs/2604.01291) and [stabilization](https://arxiv.org/abs/2607.16391) motivate the question. General interacting heating and arbitrary reservoirs remain open here.

Run `python -I -B -X utf8 check.py` for a square wave $u=\pm A$, $F=1$, $e=e_0$. The script compares exact half-step matrix exponentials with a truncated Fourier sum and the predicted density prefactor. This is a numerical consistency check. The card uses expert review.
