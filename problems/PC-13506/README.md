# PC-13506 · How longitudinal strain changes the onset of transport by a bubble chain

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013506/) · [Work log](log.md) · [Checks](check.py) · [Output](check_output.txt)

**Partial result for gate screening.** Consider an impenetrable quantum gas of charged liquid bubbles on the center line of a wide insulating crystal. Model the host's longitudinal displacement as a static scalar field on the two-dimensional strip. I obtain a linear onset of the charge stiffness for constrained mean strain and a square-root onset for freely relaxing mean strain at the **same finite width**. The distinction comes from a uniform elastic mode. Removing it while retaining only the distance-dependent pair potential would miss the linear regime. In a second limit, when the bubble spacing diverges more slowly than the strip width, I prove a different coefficient of the quantum energy, controlled by inverse-square repulsion.

[Spivak and Kivelson, Fig. 9 and the discussion of Eq. (33)](https://arxiv.org/pdf/cond-mat/0510422) suggest that widely separated Fermi-liquid bubbles enter first, become mobile, and can carry magnetic polarons. Here the first isolated charged excitation is **assumed** to be a bubble. The results below concern equilibrium density and the clean, intrinsic Drude response in this sector. They do not establish which excitation actually enters first, a two-terminal conductance, or the spin order of the electronic system.

## 1. Reduction of the strip elasticity

Use axial coordinate $x$ of reference period $L$, transverse coordinate $-W/2<y<W/2$, and $N$ bubbles with coordinates $X_j$ on the central line. Throughout, $W$ is large compared with the microscopic bubble diameter. The effective mass $M>0$ and transported charge $q_B\ne0$ are parameters. Take a bosonic hard core of diameter $a>0$, no lattice pinning or particle conversion in the bulk, and a repulsive gate-screened tail $D/|x|^3$ with $D\ge0$ outside the core. This idealizes the core and intermediate distances. Unscreened Coulomb interactions are excluded. Their long-wavelength cost can be quite different, as in [Schulz's one-dimensional Coulomb gas](https://arxiv.org/abs/cond-mat/9301007).

Keep the axial displacement $u$ of the surrounding crystal, with free lateral boundaries $\partial_y u=0$. Write $u=ex+v$ with $v$ periodic along $x$. The elastic energy to be minimized at fixed bubble positions is
$$
 \mathcal E=\frac12\int \left[A(\partial_xu)^2+B(\partial_yu)^2\right]\,dx\,dy
       -P\sum_j\partial_x u(X_j,0)+\frac{K LW}{2}e^2.
$$
Here $A,B>0$ are compression and shear stiffnesses of this scalar model, $P\ne0$ is an axial elastic dipole, and $K\ge0$ describes resistance to uniform strain. For fixed strain impose $e=0$ instead. Compare the homogeneous strain coupling of [Clouet et al., Eqs. (2)–(3)](https://arxiv.org/pdf/0809.1520#page=8). The scalar projection and boundary conditions are model choices. All energies, densities and couplings refer to undeformed coordinates. This is an instantaneous interaction model for the bubbles. Phonon inertia, plastic rearrangements and strain dependence of $M,D,a$ are omitted.

Define
$$
 b=\frac{\pi}{W}\sqrt{\frac BA},\qquad
 g=\frac{P^2}{2\pi\sqrt{AB}},\qquad
 \sigma=\frac{K}{A+K}.
$$
Use $\sigma=1$ for fixed strain. The resulting quantum Hamiltonian after shifting the one-bubble gap is
$$
 H_{N,L}=-\frac{\hbar^2}{2M}\sum_i\partial_{X_i}^2+
 \sigma gb\,\frac{N^2}{L}
 +\sum_{i<j}\sum_{m\in\mathbb Z}
 \left[\frac{g b^2}{\sinh^2(b r_{ijm})}+\frac D{|r_{ijm}|^3}\right],
 \qquad r_{ijm}=X_i-X_j+mL .                                      \tag{1}
$$
The wave function vanishes when any pair reaches core separation $a$. The hyperbolic inverse-square interaction has appeared in integrable gases, for example [this model](https://arxiv.org/pdf/cond-mat/9307021#page=2). Here the core and dipolar term are kept and no Bethe ansatz for (1) is assumed.

**Uniform mode.** For clarity, smear the axial point density to $f(x)$ of integral $N$, with nonoverlapping smooth bumps of unit integral. The $y$-independent periodic displacement has derivative of zero mean. Its minimum contribution is
$$
 -\frac{P^2}{2AW}\int f^2\,dx+\frac{P^2N^2}{2AWL}.
$$
Indeed the optimal derivative is $P(f-N/L)/(AW)$. The first term is a one-body energy. The affine strain contributes $(A+K)LW e^2/2-PNe$, whose minimum is $-P^2N^2/[2(A+K)LW]$. Adding gives exactly the uniform term of (1), since $gb=P^2/(2AW)$. For example a spring of fixed stiffness $k$ opposing an end displacement $Le$ has $K=kL/W$ and therefore approaches the fixed-strain case as $L/W\to\infty$. This conclusion requires the end restraint to act on that mode.

**Other transverse modes.** At $y=0$ only the even nonconstant Neumann modes couple. Their squared normalized amplitudes are $2/W$ and their inverse axial decay lengths are $s_n=2nb$ for $n\ge1$. The axial Green function on the infinite line for mode $n$ is $\exp(-s_n|x|)/(2As_n)$. Completing the square in the field with two derivative sources gives the pair energy $P^2$ times the second derivative of this Green function, weighted by $2/W$. The sign follows because the mixed source derivatives are $-\partial_x^2$ and minimization contributes a minus sign. Away from the source this gives
$$
 \frac{P^2}{AW}\sum_{n\ge1}2nb\,e^{-2nb|x|}
   =\frac{g b^2}{\sinh^2(bx)} .
$$
Periodize the result in $x$. One can first truncate the transverse series, subtract the position-independent single-source energies, and shrink the axial bumps before removing the mode cutoff. Distinct bubbles stay separated, so the remaining series converge absolutely. Contact terms do not enter. The convention in (1) also omits self-images from nonconstant modes. Their contribution per particle tends to zero, bounded by a constant times $g/L^2$ since $\sinh t\ge t$ for $t\ge0$. The extensive uniform term is retained.

## 2. Energy and onset

Put $\rho=N/L$ for **bubble line density**, $c=\pi^2\hbar^2/(6M)$ and
$$
 \lambda(h)=\frac{1+\sqrt{1+4Mh/\hbar^2}}2 .
$$
Write $E_{N,L}$ for the ground energy in (1). As $N\to\infty$ and $\rho a\to0$ with $a,M,g,D$ fixed, the following estimates hold uniformly along the indicated sequences,
$$
 \frac{E_{N,L}}{L}=\sigma gb\rho^2+
 \begin{cases}
 c\rho^3[1+o(1)] & \rho/b\to0,\\
 c\lambda(g)^2\rho^3[1+o(1)] & b/\rho\to0.
 \end{cases}                                                       \tag{2}
$$
In the second regime one can keep $L\gg W$ by growing $N$ sufficiently fast. The strip width is large in microscopic units in both regimes. The two limits compare it with the mean spacing of the **bubbles**.

Let $\delta$ be the chemical potential gain per bubble measured from the isolated gap, including the one-body shift. At fixed $W$ consider the particle number minimizing $E_{N,L}-\delta N$, taking long rings before $\delta\downarrow0$. Every limiting density obeys
$$
 \rho\sim
 \begin{cases}
 \delta/(2\sigma gb),& \sigma>0,\\
 \sqrt{\delta/(3c)},&\sigma=0.
 \end{cases}                                                       \tag{3}
$$
Negative $\delta$ gives vacuum. Equation (3) refers to $\delta$, so a comparison in gate voltage requires a smooth nonzero conversion slope at onset.

To see this without differentiating an asymptotic remainder, the kinetic lower bound below gives $E_{N,L}/L\ge\sigma gb\rho^2+c\rho^3(1-N^{-2})$ for $N\ge1$. Relative to vacuum, a minimizing density thus has size at most $O(\delta)$ for fixed positive $\sigma$, and $O(\sqrt\delta)$ for $\sigma=0$, apart from $N=1$. Trial integers approaching the densities in (3) give a strictly negative energy per length of order $\delta^2$ or $\delta^{3/2}$, respectively. Nonnegativity of $E_{N,L}$ therefore bounds the scaled densities away from zero for sufficiently long rings. Use (2) on these compact scaled ranges. Dividing by the corresponding energy scale leaves the functions $\sigma gb x^2-x$ for $x=\rho/\delta$ and $cx^3-x$ for $x=\rho/\sqrt{\delta}$. Both have unique positive minimizers, giving (3).

If instead $b/\sqrt{\delta/c}\to0$ as $\delta\downarrow0$, with the long-ring limit taken first at each width, the same argument applied to the second regime gives $\rho\sim\sqrt{\delta/(3c)}/\lambda(g)$. The uniform penalty is then lower order at the trial and minimizing densities.

Couple a uniform vector potential $\mathcal A$ only to bubble charge by the substitution $p_i\mapsto p_i-q_B\mathcal A$. The current per length at zero field is proportional to the conserved total momentum, and its change at fixed momentum is $-\rho q_B^2\mathcal A/M$. Thus the coefficient of the zero-frequency delta in the real optical conductivity is $\pi q_B^2\rho/M$. This is a transport prediction of the continuum Hamiltonian with immobile background, even if the particles have strong positional correlations. The term $N^2/L$ acts only on total number. It can change the gate response while leaving every fixed-$N$ wave function intact. The gate exponent alone would therefore be insufficient evidence of a new local dynamical universality class.

## 3. Comparison states on a ring

For $h\ge0$ consider point hard-core particles on a ring of length $\ell$ with pair interaction $h\sum_m(x+m\ell)^{-2}=h(\pi/\ell)^2\csc^2(\pi x/\ell)$ and vanishing wave function at coincidence. The equality follows from the partial fractions of the cotangent. The [Sutherland comparison gas](https://arxiv.org/pdf/cond-mat/9504108#page=2) has ground energy
$$
 E_{\rm S}(h,\ell)= c\,\lambda(h)^2 N(N^2-1)/\ell^2.                \tag{4}
$$
For a direct check take the positive product of $|\sin(\pi(x_i-x_j)/\ell)|^{\lambda(h)}$ over pairs. Its log derivative in $x_i$ is $\lambda(h)(\pi/\ell)\sum_{j\ne i}\cot(\pi(x_i-x_j)/\ell)$. In the sum of the squared derivatives, each unordered triple contributes $-2$ inside the common prefactor by the cotangent addition rule. Using $\cot^2=\csc^2-1$ and taking the second log derivatives cancels the pair potential since $\hbar^2\lambda(\lambda-1)/M=h$. The constant is (4). Dividing a test function by this positive product and integrating by parts leaves a nonnegative weighted gradient form after subtracting (4). This proves the lower bound first away from collisions and then by form closure. The product itself has finite form energy and admits cutoffs at coincidences since $\lambda\ge1$.

Even if the spinless bubbles are fermions, the energy per length differs from the bosonic hard-core answer by at most $N\hbar^2\pi^2/(2ML^3)$. Taking the modulus of any fermionic wave function gives the bosonic lower bound. For an upper bound multiply a real bosonic ground state by $\prod_{i<j}\operatorname{sgn}\sin(\pi(X_i-X_j)/L)$, constant on each ordered sector. For even $N$ restore periodicity by an additional phase $\exp(i\pi\sum_j X_j/L)$. Only this last factor costs kinetic energy, giving the stated bound. This observation does not treat spin exchange.

Two uses of (4) will be helpful. Extension of hard-core wave functions by zero into forbidden regions permits lower comparison with point particles on $\ell=L$. For an upper comparison, require all gaps to exceed a possibly larger diameter $d\ge a$, $\rho d<1$. In cyclic order subtract $d$ from every gap. The reduced circumference is $\ell=L-Nd$, and the translation-invariant product in (4) can be pulled back to the original coordinates and set to zero outside this smaller domain. These are [hard-rod coordinates](https://arxiv.org/pdf/0705.4377#page=1). Inside an ordered sector they are shifts $x_i=X_i-(i-1)d$. Cyclic relabeling changes the reduced configuration only by relabeling and a common translation. The Jacobian of the gap change is one, and integrating the tagged origin gives the common factor $L/\ell$ in all translation-invariant norms and energy integrals. Thus the normalized kinetic energy is unchanged by the pullback. In each oriented lift around the ring, the distance to any distinct particle increases by at least $d$. This comparison includes every image of a distinct particle and excludes self-images on both rings.

## 4. Spacing large compared with the elastic range

By positivity of the pair potentials and (4) with $h=0$, the kinetic energy alone gives the asserted lower bound. Use the trial state with $d=a$ and $h=0$ and put $y=N/(L-Na)$. In absolute square this is the filled free-fermion determinant on the reduced ring by the Vandermonde identity. The conditional density of another particle at separation $x$ there is
$$
 y\left[1-\left|\frac1N\sum_{j=0}^{N-1}e^{2\pi i j x/\ell}\right|^2\right]
 \ \le\ y\min(1,k y^2 x^2),\qquad k=4\pi^2 .
$$
Indeed integrating out all other variables in the two determinants via orthogonality gives the product of the two one-point densities minus the squared modulus of the projection kernel. The bound follows by expanding the square as a double sum and using $1-\cos t\le t^2/2$.

Each pair potential is decreasing with absolute distance. Unfold the periodic sum with the periodic conditional density, count both directions with factor $1/2$, and use the added distance $a$. This bounds the pair energy per original length by
$$
 \rho y\int_0^\infty\min(1,k y^2x^2)
 \left[\frac{gb^2}{\sinh^2(b(x+a))}+\frac{D}{(x+a)^3}\right]dx
 \ \le\ \rho y^3\left[\frac{k g\pi^2}{6 b}
 + D\left(k\log(1+1/(ay))+\frac12\right)\right].                \tag{5}
$$
For the first term use $\int_0^\infty t^2/\sinh^2(t)\,dt=\pi^2/6$ by the same positive exponential series as in §1. For the other term split at $1/y$, bound $x^2/(x+a)^3$ by $1/(x+a)$ on the left and use $x^{-3}$ on the right. The kinetic trial contribution per length is $c\rho^3(1-N^{-2})/(1-\rho a)^2$. Equation (5) is $o(\rho^3)$ if $\rho/b\to0$, as required. At fixed width the interaction error bound is of order $\rho^4[1+|\log(a\rho)|]$.

## 5. Spacing small compared with the elastic range

The trivial bound $b^2/\sinh^2(bx)\le1/x^2$ gives a useful upper comparison. Choose $d=\sqrt{a/\rho}$ and $h=g+D/d$ in the compressed trial state. Every original pair distance $r$ in the image sum exceeds $d$, so $D/|r|^3\le(D/d)/r^2$. The pair energy is therefore bounded by that of the trial product on the reduced ring. After removing the uniform term, the total energy per length is at most
$$
 c\,\lambda(g+D/d)^2\rho^3(1-N^{-2})/(1-\rho d)^2 .               \tag{6}
$$

For the lower bound one must control the cumulative weakening of the inverse-square interaction over all pairs. Let $U$ be the total periodized pair potential with coefficient $g$ in (4) at $\ell=L$ and $U_b$ the hyperbolic part of (1). For $x>0$,
$$
 0\le x^{-2}-b^2/\sinh^2(bx)\le \frac{4b^2}{(1+bx)^2}.
$$
For $0<t=bx<1$ use $\sinh^2 t\le t^2/(1-t^2)$ by comparing the coefficients of $(\cosh(2t)-1)/2$. For $t\ge1$ simply drop the subtracted term.

Let $d_i$ be the successive actual gaps, continued periodically, and $r_{i,k}=d_i+\cdots+d_{i+k-1}$. Counting only the positive direction from each particle includes exactly the required periodic pair sum when $k$ runs over the positive integers excluding multiples of $N$. Restore those multiples only for the upper bound on the error. For $N\ge2$, Jensen's inequality for $(1+x)^{-2}$ gives
$$
 \begin{aligned}
 U-U_b
 &\le 4g\sum_{k\ge1}\sum_i\frac{b^2}{(1+b r_{i,k})^2}
 \le 4g\sum_i\sum_{k\ge1}\frac{b^2}{(1+kb d_i)^2}\\
 &\le4gb\sum_i\frac1{d_i}
 \le4b\sqrt{gN U}.
 \end{aligned}                                                     \tag{7}
$$
For each $k$ the cyclic average of the $k$ individual gap contributions gives the second bound. Next use the decreasing integral test. Finally every nearest forward gap contributes to $U$.

For $0<\eta<1$, the last expression is at most $\eta U+4gNb^2/\eta$. Dropping the dipolar term and retaining at least $1-\eta$ of the kinetic operator gives the following bound per length after removing the uniform term,
$$
 (1-\eta)c\lambda(g)^2\rho^3(1-N^{-2}) -4g\rho b^2/\eta .            \tag{8}
$$
Take $\eta=b/\rho$ when $b<\rho$. Combining (6) and (8) proves the second regime in (2). The estimate uses no assumption of uniform spacing or frozen positions.

## 6. A conditional threshold for a competing polarized channel

The pressure also furnishes a comparison with a second **uniform** branch. This is a way to separate the isolated bubble energy from the mass effect in the polaron scenario of [Spivak and Kivelson, §V](https://arxiv.org/pdf/cond-mat/0510422). Let $H=\sigma gb$ and write $\mathcal P_M(\delta)$ for the long-ring pressure $\sup_N(\delta N-E_{N,L})/L$ at fixed width.

**Existence of the pressure.** Here is a short argument using $a>0$. Let $p_L=\sup_N(\delta N-E_{N,L})/L$, bounded between zero and $\max(\delta,0)/a$ for large rings. Choose $L$ with a maximizing $N>0$ and a normalized translation-invariant nonnegative ground state $\psi$ (average a nonnegative ground state over translations). Cut at the seam by multiplying by the product $\chi$ of smooth one-particle factors between zero and one, vanishing near the seam and equal to one outside a band of length $a/2$ around it. The expected number in that band is $\rho a/2\le1/2$, so $\|\chi\psi\|^2\ge1/2$. At most one particle is there at a time, so $|\nabla\chi|^2\le C/a^2$. Testing the eigenvalue equation against $\chi^2\psi$ gives a normalized energy increase of
$$
 \frac{\hbar^2}{2M}\frac{\int |\nabla\chi|^2|\psi|^2}{\|\chi\psi\|^2}=O(1).
$$

Tile a larger ring of length $T$ with $m=\lfloor T/(L+a)\rfloor$ such cut intervals separated by gaps of at least $a$. Use the symmetrized product with $N$ particles per copy. Supports for different assignments of particles to intervals are disjoint. The new uniform energy $H(mN)^2/T$ is at most $m H N^2/L$. For local interactions keep all direct within-copy pairs, dropping their old positive images. To bound extra interactions unfold the tiled ring to the right. From the $j$th particle counting back from a copy's right end the distances to particles outside that copy are at least $ja,(j+1)a,\ldots$. The potential at distance $r\ge a$ is at most $(g+D/a)/r^2$. Thus the additional cost per copy is $O(\sum_{j=1}^N 1/j)$, even if self-images are included in this upper estimate. Consequently
$$
 \liminf_{T\to\infty}p_T\ \ge\
 \frac{L p_L-O(1+\log(1+L/a))}{L+a}.
$$
Take $L$ along a sequence realizing $\limsup p_L$. If the pressure vanishes along that sequence, existence is immediate. Otherwise $N>0$ eventually and this proves existence as well.

**Competing pressures.** Equation (2) gives, for small positive $\delta$,
$$
 \mathcal P_M(\delta)=
 \begin{cases}
 \delta^2/(4H)-c\delta^3/(8H^3)+o(\delta^3), & H>0,\\
 2\delta^{3/2}/(3\sqrt{3c})+o(\delta^{3/2}), & H=0 .
 \end{cases}                                                       \tag{9}
$$
For $H>0$ maximize just $\delta\rho-H\rho^2$ to upper bound that part by $\delta^2/(4H)$, and evaluate the remaining $-c\rho^3[1+o(1)]$ at the true minimizing density using (3). Trial density $\delta/(2H)$ gives the reverse bound to the same order. For $H=0$ substitute (3) directly.

Suppose the polarized channel costs $\Delta>0$ per length in the absence of bubbles and reduces the isolated gap by $\varepsilon>0$. Give it parameters $M_F,H_F$ and otherwise the same class of interactions. Its net pressure is $\mathcal P_{M_F}(\delta+\varepsilon)-\Delta$, evaluated with its own parameters. At the unpolarized threshold $\delta=0$ the critical cost is therefore given by (9) with $\delta=\varepsilon$ and the polarized parameters. For example, as $\varepsilon\downarrow0$ a cost below the leading term by a fixed relative margin guarantees that this branch already wins at some negative $\delta$. A cost above it by a fixed relative margin excludes this branch up through $\delta=0$. These conclusions follow from the monotonicity and uniform continuity of the finite-ring pressures, whose slopes are bounded by $1/a$ due to the core. For a strictly positive cost, onset on a winning polarized branch requires a nonzero density, at least $\Delta/(\delta+\varepsilon)$ when competing with vacuum. A mass change alone at unchanged isolated gap cannot preempt the continuous onset in this comparison. At fixed positive $H$ its pressure effect first appears at cubic order.

This is a test given independent spin energetics. It does not calculate $\Delta$ or $\varepsilon$, nor exclude inhomogeneous magnetism, small moments, or isolated magnetic clouds already present on the reference branch.

## Scope and checks

The conclusion concerns a quantum chain embedded in a particular static two-dimensional elastic model. It suggests comparing gate response with the strain relaxation of the crystal, and checking whether the actual spacing is above or below $1/b$. The dipole $P$ must be nonzero for the constrained-strain effect. No calculation here selects the boundary condition of real reservoirs. A different two-dimensional elastic tensor, a compensating background strain, screening of the bubble charge by the host, a lower competing excitation, or quantum dynamics of the host could change the predictions. In particular a single-species mass cannot decide ferromagnetism or the 0.7 anomaly.

Run `python -B -I -X utf8 check.py` here with Python 3 and its standard library. The [output](check_output.txt) tests finite transverse sums with their exact remainder, the constrained uniform mode with a finite spring, the convex gap estimate, and the local eigenvalue in (4). The table evaluates analytical bulk bounds after subtraction of the uniform term, divided by $c\rho^3$, for $\hbar=M=a=D=1$, $g=2$. In the first columns $b=1$, and in the last columns $b=\rho^2$. The limiting coefficients in these units are 1 and 4. The examples illustrate dimensionless estimates and do not set the width of an experimental gutter. No fitted data or official checker is used.
