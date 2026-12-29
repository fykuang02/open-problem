# PC-4354 H18 · A leading d-wave mode at filling 7/8

Partial result for [H18, weak repulsion at doping 1/8](https://openrsi.foundation/openrsi-physics/hubbard-2d/H18/).
Feng-Yuan Kuang, Huazhong University of Science and Technology.
We use nearest-neighbor hopping $t=1$ and $\epsilon(k)=-2(\cos k_x+\cos k_y)$.
The new comparison is between the **entire** d-wave channel and
all competing spatial symmetries. The simple leading eigenvalue is
isolated by explicit bounds. We give separate consequences for a
finite-temperature observable of the interacting Hubbard model and
for an effective pairing functional. The strongest result for the
original model is the [exponential-temperature extension](EXPONENTIAL.md),
which uses intermediate estimates from Part I of Bai's manuscript.
The independent power-law temperature result does not require them.

## 1. The certified coefficient

Use the free zero-temperature Fermi curve $F=\{\epsilon=\mu_*\}$
at density $7/8$ including both spins. The [density calculation](DENSITY.md)
gives $0.118279790396268330275<-\mu_*/2<0.118279790396268330276$.
Denote the one-spin static Lindhard function by $\chi$ and use the
unnormalized one-spin surface measure $d\sigma=d\ell/((2\pi)^2|\nabla\epsilon|)$.
For the integral operator with kernel $\chi(k+k')$ on $L^2(F,d\sigma)$,
[the full-curve proof](SPECTRUM.md) gives

$$
 \boxed{\lambda_1=-\kappa,\qquad
 0.007577<\kappa<0.009059,\qquad
 \inf\operatorname{spec}(K|_{\psi_1^\perp})>-0.003894.}
$$

The lowest eigenvalue is simple. Its unit eigenfunction $\psi_1$ has
$B_{1g}$ symmetry, even under each coordinate reflection and odd under
exchange of the two coordinates. Its squared overlap with the normalized
$\cos k_y-\cos k_x$ exceeds $0.91$. The comparison includes the odd
spatial modes, and is unchanged by repulsion in the constant mode.
In the normalization of [Raghu, Kivelson and Scalapino, equations (5)–(10)](https://arxiv.org/pdf/1002.0591)
the second-order eigenproblem gives $110<\alpha_2=1/\kappa<132$.
The d-wave prediction is earlier numerical work. The finite
certificate here proves separation on the continuum curve.

The [four-arc argument](ARCS.md) also proves attraction with explicit
margins over a chemical-potential and temperature interval. The global
comparison at $\mu_*,T=0$ needs the finer singular-integral enclosures
and Hilbert-Schmidt error bounds of [SPECTRUM.md](SPECTRUM.md).
They control functions varying arbitrarily within each panel.

## 2. The original repulsive Hubbard model

**Exponential temperatures, using #8618 Part I.** Let $L=\log(1/T)$.
Take the thermodynamic limit at each positive temperature with
spin-summed mean density $7/8$. For sufficiently small $a,T_1>0$
and $0<U$, $e^{-a/U}\le T\le T_1$, the
[proof with external RG inputs](EXPONENTIAL.md) gives a simple
frequency-even $B_{1g}$ bottom mode of the exact particle-particle
irreducible vertex at zero total momentum and frequency. For the
operator with full pair weight $T\sum_\omega dk\,|G_U(k,\omega)|^2$
over all momenta and Matsubara frequencies it gives

$$
 0.007576<\frac{-\lambda_1}{U^2L}<0.009060,\qquad
 \frac{\operatorname{gap}}{U^2L}>0.003681 .
$$

The same bounds with $U^2$ in the denominator hold for the
lowest-frequency average on the free Fermi curve. The full
Bethe-Salpeter inverse precedes the projection. The proof uses
[a six-leg count](SIX.md), [external sources and amputation](SHELLS.md),
[scalar ladder subtraction](LADDER.md) and
[a weighted operator estimate](EXPONENTIAL.md). The normalized
remainder after subtracting a positive constant kernel is
$O(UL)+o(1)$. The parameters $a,T_1$ are implicit.

**Independent power-law result.** In the thermodynamic Gibbs state at
density $7/8$, test the fully amputated connected opposite-spin
four-point function at zero total pair momentum on the fixed free
curve $F$. Average over the two lowest signed fermionic frequencies
on each pair and take the Hermitian part. The precise observable,
including an alternative static transfer, is in [VERTEX.md](VERTEX.md).
There exists $c>0$ such that for $T\downarrow0$ and
$0<U\le cT^{3/2}$ its lowest eigenvalue is
$$
 -\kappa U^2+o(U^2).
$$
It is simple, of $B_{1g}$ symmetry, with separation exceeding
$0.00368\,U^2$ eventually. The statement also holds on the zero-mean
compression. [AMPUTATION.md](AMPUTATION.md) computes the first two
coefficients and the cancellation of the external self-energy terms.
[VERTEX.md, §§2–6](VERTEX.md) proves the thermodynamic remainder
estimate by a tree expansion, centering, and a separate momentum
estimate for the first orders. One must keep the nonstatic and
static bubbles distinct at zero transfer. The convergence used for
the nonstatic bubble is in surface mean square.
[DYNAMIC.md](DYNAMIC.md) bounds the dynamic correction by
$6|\Omega|^{1/4}$ in Hilbert-Schmidt norm on the curve.
[IRREDUCIBLE.md](IRREDUCIBLE.md) proves the exact inverse and
the simple full-frequency leading eigenvalue
$-\kappa U^2L+o(U^2L)$ in this power-law range, without any RG input.

**Chemical potential.** Independently of the expansion, every
supporting chemical potential for the spin-summed density $7/8$
lies in $(-0.25,-0.224)$ for $0\le U\le0.006$ and $0\le T\le10^{-4}$
by [PRESSURE.md](PRESSURE.md). The [centered fluctuation bound](FLUCTUATION.md)
also yields $|\mu-\mu_*-7U/16|\le\sqrt{26U^2+34T^2}$ for
$0\le U,T\le10^{-3}$. These are statements about the original
model, including its zero-temperature pressure.

## 3. A separate second-order BCS functional

Consider the precise **effective model** of [BCS.md](BCS.md) on the
full momentum torus, with interaction kernel
$U+U^2\chi_{\nu,T}(k+k')$ and fixed mean density $7/8$. One may use
the free chemical potential for the bubble or any of the supporting
potentials above as $U,T\to0$. The proof gives an explicit pairing
trial state and a strictly positive free-energy gain even at zero
temperature. The [asymptotic analysis](ASYMPTOTIC.md) gives the
following consequences of the channel separation.

* Let $T_{\rm pair}$ denote the supremum of temperatures up to
  $10^{-4}$ with free energy below the normal minimum. Then
  $U^2\log T_{\rm pair}\to-1/\kappa$.
* At zero temperature the energy gain $D$ satisfies
  $U^2\log D\to-2/\kappa$. The relative $L^1$ mass of the anomalous
  density outside $B_{1g}$ tends to zero in the sense of
  [equation (10)](ASYMPTOTIC.md).
* For sufficiently small $U>0$, everywhere in the interval
  $132\le U^2\log(1/T)\le328$, every minimizer in the unrestricted
  inversion-even class has a nonzero pair field with **exact**
  $B_{1g}$ symmetry and is unique up to overall phase.
  [UNIQUENESS.md](UNIQUENESS.md) sharpens ASYMPTOTIC §7 by using
  only the even complement of the test harmonic, since
  $132(0.007577)>1$ and $328(0.003040)<1$.

For background on the variational criterion and weak-coupling
surface operators see [Hainzl, Hamza, Seiringer and Solovej](https://arxiv.org/abs/math-ph/0703086)
and [Frank, Hainzl, Naboko and Seiringer](https://arxiv.org/abs/0704.3564).
The density constraint, torus dispersion and interaction in this
calculation are specified in the linked proofs.

## 4. Scope relative to H18

The official [H18 listing](https://openrsi.foundation/openrsi-physics/hubbard-2d/H18/)
credits [Xinyi Bai, #8618](https://github.com/OpenRSI-Foundation/physics-commons/issues/8618)
with exponential-scale Fermi-liquid control and a ground-state
pair-density upper bound. The [linked manuscript](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/PROOF.md#L150)
identifies an attractive d-wave eigenvalue as a separate question.
Only the exponential extension in §2 uses its RG estimates.
The precise dependency on intermediate lemmas is listed in
[SHELLS.md](SHELLS.md). We have not independently verified all
of that external manuscript and use no Part II result.

The scale $e^{-a/U}$ is still higher than $e^{-c/U^2}$ at fixed
positive $a,c$ and small $U$. The error bound used here does not
extend to the latter range. We do not identify the full interacting
pairing kernel there with the effective model of §3.
Consequently neither a nonzero Hubbard ground-state order parameter
nor a Hubbard transition temperature has been proved.

## 5. Reproduction

From this directory run

~~~text
python -IBO verify_all.py
~~~

[Proof review and dependencies](AUDIT.md) · [Recorded output](check_output.txt) · [Full-curve checker](check_spectrum.py).
Eight checks use standard Python alone, including the
[45 Grassmann algebra tests](audit_legs.py), the
[dynamic bound](check_dynamic.py) and the
[new scale and spectral tolerances](check_exponential.py).
The full-curve checker uses NumPy for storage and Numba for the
integer loops. The recorded run used Python 3.14.0, NumPy 2.4.3 and
Numba 0.67.0. There are 4,718,592 transfer rectangles with 256
integration bins each. Every machine square-root proposal is tested
by integer squares. The unaccelerated loop can be selected with
`python -IBO check_spectrum.py --plain`, which is substantially slower.
No precomputed eigenvalues, tensor downloads or optimization output
are needed. The scripts verify finite inequalities. The analytic
arguments, including the reduction to the curve, the remainder and
the thermodynamic and low-temperature limits, require separate review.
