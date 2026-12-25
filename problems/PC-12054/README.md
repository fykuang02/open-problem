# The complete hopping hierarchy leaves exactly a bilocal two-body quotient

[PC-12054](https://openrsi.foundation/openrsi-physics/commons/p/PC-012054/) asks about first-order deformations of a chosen commuting hierarchy. I prove completeness for one species of lattice fermions and **every nonconstant finite-band dispersion** in the following setting. The chosen hierarchy matters.

## 1. Setting and classification

Use translation-invariant bulk sums of finite-support even CAR polynomials, including for the corrections. Scalar densities are allowed and counted as a trivial charge. Let $Q_f$ have one-particle symbol the Laurent polynomial $f(z)$, $z=e^{ik}$. For $z^r$ this is $\sum_x c_x^\dagger c_{x+r}$. Take the full hierarchy of these charges (Hermitian real and imaginary combinations), including number $Q_1$. Let $H_0=Q_h$, $h$ nonconstant and real on the circle. We complexify for the proof. The operators also give local spin operators in the bulk Jordan–Wigner description.

**Theorem.** The admissible perturbations are the span of charges, commutators $i[X,H_0]$ with local extensive $X$, and the commutators with ordered bilocals of pairs of the quadratic charges. Boosts are dispensable. Modulo charges and local commutators, the complexified quotient is precisely the space of symmetric Laurent polynomials in two variables. No terms with three or more particles in and out are needed in representatives of that quotient.

In fact testing first-order commutation with $H_0$ for just the number, first and second harmonics already suffices (both Hermitian parts of each harmonic). The tests may use separate corrections. Whenever they pass, there are corrections for the full hierarchy that commute with each other through first order in the sense of the question.

## 2. Necessary conditions in local symbol rings

Normal order. For a term with $a$ creations and $b$ annihilations, use outgoing variables $z_i$ and incoming $w_i$ with $\prod z_i=\prod w_i$ from translation invariance. The amplitude $V_{a,b}$ is a Laurent polynomial, separately alternating. Conversely any such polynomial gives a finite-range density. Indeed monomials specify placements relative to a common origin, translating all placements multiplies by a power of the product relation, and antisymmetrizing implements the CAR. This is a faithful bulk symbol description because ordered normal monomials at distinct placements modulo a common translation are independent, after ordering within each list. In the two-body sector use the ordinary two-particle matrix element of the quartic part with the total momentum delta removed.

The action of $[Q_f,\cdot]$ multiplies by $\delta f=\sum f(z_i)-\sum f(w_i)$. There is no degree mixing. Admissibility requires
$$
               \delta h\,(\Delta Q_f)_{a,b}=\delta f\,V_{a,b}.             \tag{1}
$$
For $a\ne b$ take $f=1$. Since $\delta f=a-b$, the perturbation there is already a local commutator, including when $\delta h$ vanishes identically. The sectors $a=b=0,1$ are scalar or quadratic charges.

For $a=b=m\ge2$, divide both amplitudes in (1) by the two Vandermonde factors, one on each list. This gives symmetric Laurent polynomials. To justify the division even on the product relation, lift to Laurent polynomials before quotienting, antisymmetrize separately, clear negative powers by products of variables, and use ordinary Vandermonde divisibility. Conversely symmetric coefficients are unique since the product relation defines an integral domain and neither Vandermonde is zero there.

Write $P=\prod z_i=\prod w_i$. By the fundamental theorem on symmetric polynomials the coefficient ring is
$$
 R_m=\mathbb C[P,P^{-1},e_1,\ldots,e_{m-1},u_1,\ldots,u_{m-1}],
$$
where $e_j,u_j$ are the two lists of elementary symmetric functions. These parameters are independent: over the complex numbers any two monic polynomials with the prescribed nonzero shared root product can be split into nonzero roots. Also $\delta h$ is nonzero in $R_m$. Vary two roots at fixed product $p$, holding all others equal between lists. Constancy of $h(x)+h(p/x)$ for all $x,p$ would force $h$ constant by comparing powers of $x$.

For $m\ge3$ use $f(z)=z,z^2$ in (1). The multipliers $e_1-u_1$ and $e_1^2-u_1^2-2(e_2-u_2)$ are coprime. In the factorial ring $R_m$ each prime power dividing $\delta h$ must therefore divide the reduced coefficient of $V$. Restoring the Vandermondes gives a local commutator. This step is why the three-body and higher sectors cannot supply additional classes.

## 3. The two-body exceptional sector

Let $s=z_1+z_2$, $t=w_1+w_2$. Write
$$
 \delta f=(s-t)D_f(s,t,P),\qquad
 V_{2,2}=(z_1-z_2)(w_1-w_2)K(s,t,P).
$$
The first equality follows by taking the divided difference of the symmetric pair sum. Since $D_z=1$, testing (1) with $f=z$ forces
$$
                         K=D_h A,\qquad A\in R_2.                        \tag{2}
$$
Conversely the corrections obtained by replacing $D_h$ with $D_f$ satisfy (1) and the mutual equation $\delta f\,\Delta Q_g=\delta g\,\Delta Q_f$ identically. A local commutator corresponds precisely to $A$ divisible by $s-t$. Thus the quotient coordinate is $A(s,s,P)$, an arbitrary symmetric Laurent polynomial in $z_1,z_2$. Evaluation is after division in the polynomial ring, so zeros of $D_h$ do not lose information.

## 4. Ordered bilocals span that entire quotient

Use a charge density with one-particle vertex $F_f(z,w)=(f(z)+f(w))/2$ times the translation phase $(w/z)^x$ at site $x$. This is the symmetric placement of the two ends of each hopping density. Use
$$
 X_{fg}=\frac12\sum_{x<y}\{q_x(f),q_y(g)\}.
$$
A different convention for coincident densities changes only a local sum. For completeness, the commutators with quadratic charges are local. Normal-order contractions between the two densities require bounded separation, so those terms give a local quadratic charge. In the quartic part the oriented contribution to the kernel of $X_{fg}$ is
$$
 B(z_1,z_2;w_1,w_2)=F_f(z_1,w_1)F_g(z_2,w_2)\sum_{d>0}(w_2/z_2)^d
$$
with independent unnormalized antisymmetrizations on the outgoing and incoming pairs. The two orders of the densities contribute equally to the normal-ordered quartic part. In the commutator the series is multiplied by $\delta h$ (or $\delta f'$ for any other charge) which contains the factor $s-t$. With $\xi=w_2/z_2=z_1/w_1$,
$$
 s-t=(z_1-w_1)(1-z_2/w_1),\qquad
 (1-\xi)\sum_{d>0}\xi^d=\xi.
$$
Hence the series cancels exactly coefficientwise, leaving a Laurent polynomial. This avoids evaluating infinite generators on a finite periodic chain.

For $i[X_{fg},H_0]$ the quotient coordinate in (2) is
$$
 i\,\frac{f(z_1)g(z_2)-f(z_2)g(z_1)}{z_1-z_2}.                          \tag{3}
$$
Indeed multiply the antisymmetrized $B$ by $-i(s-t)$, divide by the two Vandermondes and evaluate at $w_j=z_j$. For distinct $z_1,z_2$ the two exchange terms vanish since the corresponding denominators are regular. In the direct term $(s-t)\xi/(1-\xi)$ reduces to $-z_1(1-z_2/w_1)$ and tends to $-(z_1-z_2)$. Simultaneous interchange gives the opposite sign. The identity extends by Laurent polynomiality.

Multiplication of any symmetric Laurent polynomial by $z_1-z_2$ makes it alternating, hence a finite linear combination of wedges of two Laurent monomials. Equation (3) proves surjectivity. Subtracting the resulting bilocal commutators leaves only charges and local commutators by Sections 2 and 3. Conversely a common local generator gives corrections by the Jacobi identity. For an ordered bilocal, the same kernel calculation for each $f'$ gives corrections with the common divided-difference factor as in Section 3. Charges themselves need no corrections. Hermitian generators suffice by taking Hermitian parts of the decomposition in a real basis of Hermitian charges. A boost of a quadratic charge with the above density contributes only a quadratic charge, as can also be seen by commuting the one-body position operator with $h$. This proves the theorem.

## 5. Why specifying the hierarchy is consequential

For $h=z+z^{-1}$, $D_h=(P+1)/P$. For the reduced hierarchy spanned by number and $f_j=z^j-(-1)^j z^{-j}$, $j\ge1$, each $D_{f_j}$ vanishes at $P=-1$. Indeed the pair sum then vanishes identically. Thus **every** local number-conserving quartic kernel qualifies for this reduced hierarchy: multiply it by $D_f/D_h$ to obtain mutually compatible corrections. But even bilocals of the full quadratic hierarchy give quartics divisible by $D_h$, by Section 4. For example the nearest-neighbor density interaction $\sum_x n_x n_{x+1}$ has reduced kernel proportional to $P^{-1}$, by antisymmetrizing the two neighboring sites. It is outside that span and fails the full-hierarchy test. This is a hierarchy-dependent distinction, with the reduced positive result already anticipated by the earlier XX analysis.

[Surace and Motrunich](https://arxiv.org/abs/2302.12804) give the deformation construction. [The free-fermion AGP paper, Sections 3.3–3.4](https://arxiv.org/pdf/2402.12979) treats quartic weak breaking in the XX model for half of the charges and discusses a counterexample to generation by the usual long-range deformations. The claim here concerns the **full** quadratic hierarchy, arbitrary finite-band nonflat dispersion, arbitrary finite degree and the exact bilocal quotient. This does not settle interacting integrable chains, multiband chains or deformations beyond first order.

Run `python -I -B check.py` with SymPy for [sample exact identities](output.txt). They test the harmonic recurrence and the momentum-space bilocal normalization.
