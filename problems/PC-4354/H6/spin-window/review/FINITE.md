# Verification of the radial identities

This is a guide to the finite part of the proof. The vectors, operator lists, quadrature and algebra routines are those of Jiewen Wang's [version a80b5e8](https://github.com/wjw12/hubbard-2d-certificates/tree/a80b5e8f57cd0a2eaf5614f7740dfa2da1aa0a41/H06-pair-decay-temperature). The new zero-parameter identities and interpolation are described in the [main proof](../README.md). The analytic input to the following calculation is the charged test derived in [NEUTRAL.md](NEUTRAL.md), Sections 2 and 4. Only its finite global parameter $\mu$ and its exact symmetry-averaged limit state are used.

## 1. The scalar quadrature and its signs

Let $s_j,v_j$ be the seven dyadic node and weight pairs in the pinned checker, $v_0=1/64$, and $\eta_0=10^{-9}$. Set $d_j(z)=1-s_j+s_jz$ and
$$
\Phi(z)=-\log z-v_0(1-z)-\sum_jv_j(1-z)/d_j(z).
$$
The checker verifies $0<s_j<1$ and positive weights. Multiplication of $\Phi'(z)$ by $z\prod_jd_j(z)^2>0$ gives
$$
P(z)=(-1+zv_0)\prod_jd_j(z)^2+z\sum_jv_j\prod_{i\ne j}d_i(z)^2.
$$
All coefficients of $P(5/4+t)$ are nonnegative. All coefficients of $(1+t)^{15}P((3/4)/(1+t))$ are nonpositive. These are finite rational polynomial checks in the quadrature routine. Thus a lower bound on $[3/4,5/4]$ extends to all positive $z$.

In this central interval use $y=1-z$ and $m_l=v_0{\bf1}_{l=0}+\sum_j v_j s_j^l$. The series is $\sum_{k\ge1}(1/k-m_{k-1})y^k$. Since the checked sum of the weights is less than two, every coefficient has absolute value at most two. The routine checks
$$
\sum_{k=1}^{40}\frac{|1/k-m_{k-1}|}{4^k}
+\frac{2}{4^{41}(1-1/4)}\le\eta_0 .
$$
In particular $\Phi(z)\ge-\eta_0$, as needed for the energy–entropy test. This bound also allows auxiliary tuples with zero entries. For single-column data use the exact scalar inequality of NEUTRAL.md weakened by subtracting $\eta_0\omega(P^\dagger P)$ on its right.

## 2. From quadratic tests to an identity

Work after symmetrization. For a subgroup $G$ of the square group and real character $\chi:G\to\{\pm1\}$, the test operator built from $P$ is $\sum_{g\in G}\chi(g)gP$. Use the same map for its auxiliaries. By invariance the direct quadratic term, divided by $|G|$, is
$$
\sum_{g\in G}\chi(g)\,\omega(P^\dagger gP).
$$
The reverse quadratic term uses $(gP)P^\dagger$ in that order. The commutator term replaces the right factor $P$ in the direct term by $[H,P]$. All three follow by grouping the double sum at fixed relative group element. Thus each row of a real coefficient matrix defines a valid test. Summing over rows produces its Gram matrix. The upstream group and charge checks are needed for this interpretation.

For $[N,P]=-hP$, the expression on the nonnegative side of such a test is a commutator term plus the following squares with coefficients, listing the version with auxiliaries $Z_j$.

| Square | Coefficient |
| --- | --- |
| $P^\dagger P$ | $h\mu-T(x-\eta_0+v_0)$ |
| $PP^\dagger$ | $Tv_0 e^x$ |
| $(P-Z_j)^\dagger(P-Z_j)$ | $Tv_j/s_j$ |
| $Z_j^\dagger Z_j$ | $-Tv_j$ |
| $Z_j Z_j^\dagger$ | $Tv_je^x$ |

Expanding the difference square gives precisely the cross term of the test. The one-column version uses just $h\mu-T(1+x-\eta_0)$ and $Te^x$. Increasing any coefficient, including a negative one, preserves the lower bound zero. To enclose $e^x$ for $|x|\le12$ let $y=|x|/16$, sum the series through degree fifteen and bound its remainder by twice the next term because $y\le3/4$. Take the sixteenth power of the upper endpoint for $x\ge0$, or the reciprocal of the sixteenth power of the lower endpoint for $x<0$. All rounding is upwards, first on the exponential and then on each square coefficient, in units of $2^{-60}$ and $2^{-24}$ respectively.

## 3. Algebra and scale

The pinned algebra uses ordered creation lists followed by ordered annihilation lists. Moving an annihilator past a creator gives the contraction minus the exchanged product. Sorting each list separately gives the two permutation signs, with duplicates in either list giving zero. Only incident hopping bonds and on-site terms need enter a commutator with $H$, since every Hamiltonian term is even. The local generator, current and horizontal hopping density have the signs in [ROTATION.md](ROTATION.md), Section 2. In particular the translation sum in the checker centers the outer operator. Section 4 there justifies shifting to the inner one. Square symmetry then gives the factor of two for the diagonal density.

Normal-ordered **real** monomials have equal means under taking the adjoint in the conjugation-invariant state. General complex operators would give conjugate means. Translation, signed axis permutations and spin interchange are also valid after symmetrization. Charge and spin-projection mismatch give zero. Invariance under total-spin rotations gives $\omega([S^+,A])=0$. The only nonzero one-field replacements are $c^\dagger_\downarrow\mapsto c^\dagger_\uparrow$ and $c_\uparrow\mapsto-c_\downarrow$. Applying the ordinary commutator product rule to neutral monomials one spin step below zero projection, followed by sorting, yields precisely the rational relations used for spin elimination. It is immaterial whether these exhaust all valid relations. Every elimination is an equality of expectations.

The Gram vectors have denominator $2^{34}$, giving the common scale $2^{92}$ after the square-coefficient factor $2^{24}$. A stationary multiplier needs a shift of 58 bits at this scale. The split Gram computation is safe even for a difference of two vector entries. Its absolute value is below $2^{43}$, the signed high part after shifting 17 bits is at most $2^{26}$ in absolute value, and the low part is below $2^{17}$. Each dot product has at most 400 terms. Even $400\cdot2^{52}<2^{61}$, and the two mixed products together are below $2^{54}$. The scaled recombination uses Python integers.

The first pass accumulates matrix entries by 30-bit parts. [replay.py](replay.py) instead sums the sparse table entries with arbitrary-precision Python integers, applies stationary multipliers separately and reduces the residual in rational arithmetic. For the zero-parameter identity it uses the full upstream energy routine at $T=0$, whereas [anchor.py](../anchor.py) explicitly keeps only the commutator and $h\mu$ term. Both passes share the pinned operator construction, symmetry reduction and vector data. Their comparison tests the arithmetic and parameter conventions, with the analytic and algebraic interpretation supplied above. Neither a floating optimizer's feasibility tolerance nor an extrapolation of the printed decimal bounds enters the result.

The residual uses $-r_1+\sum_{M\ne1}|r_M|$ because $-Q$ is decomposed into nonnegative tests, terms of zero mean and the residual, and each remaining monomial is a product of contractions. In the unbounded cell use the finite endpoint $-1$ before reduction. Its excess over the true expression is $(-1-\mu)P^\dagger P\ge0$ for $h=1$. No error estimate growing with $|\mu|$ is needed.
