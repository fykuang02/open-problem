# Finite rings. Continuation from the regular XXX endpoint

Here is a separate argument for the input to the [thermodynamic proof](README.md). It uses the finite Bethe ansatz, the spin transfer matrix and a nonsingular model of a single algebraic curve. No Hubbard norm determinant or assumption of zero-dimensional fibres for the entire Hubbard system is needed. Compare [Goldbaum, §§3–4](https://arxiv.org/pdf/cond-mat/0403736).

Fix an even ring $L\ge 6$, $N=2M\le L$, $M$ odd, $N\ge6$. These restrictions suffice for the thermodynamic sequences. For every $U>0$ there is a symmetric, strictly ordered real solution with consecutive centered numbers for which the ground energy in the balanced sector is $-2\sum_j\cos k_j$. We only need the **energy** identity, including at possible zeros of a particular choice of unnormalized vector.

## 1. The endpoint

Write $t=4/U$, $x_a=t\Lambda_a$, $\theta_b(z)=2\arctan(z/b)$. The equations in the main proof become
$$
 L k_j+\sum_a\theta_1(t\sin k_j-x_a)=2\pi I_j,\qquad
 \sum_j\theta_1(x_a-t\sin k_j)-\sum_b\theta_2(x_a-x_b)=2\pi J_a ,
 \tag{F1}
$$
with $I_j=j-(N+1)/2$, $J_a=a-(M+1)/2$. At $t=0$ the second equation is precisely the periodic antiferromagnetic XXX ground-number equation on $N$ sites with $M$ down spins. The first equation then has $k_j^0=2\pi I_j/L$ since the sum of the spin equations gives $\sum_a\theta_1(x_a)=0$.

The [spin interpolation](oddxxz.md) proves the finite spin energy identification by continuation from XX, and the [spin endpoint lemma](spin.md) proves that the real ground roots are unique in their ordered class, symmetric and regular, with nonzero Bethe vector. Both proofs apply also to the parity twist used in [the one-electron comparison](odd.md). For background on conventional ground labels see [Kozlowski, (0.7) and discussion](https://arxiv.org/pdf/1508.05741#page=3). The spin-only elementary argument avoids relying on homogeneous Bethe completeness or a norm determinant.

The full Jacobian in $k,x$ at the chosen point is block triangular with other diagonal block $L\,\mathrm{Id}$. So there is a unique local analytic branch in $t$. Reflection with reversal of the labels shows it is symmetric.

## 2. Starting with the actual Hubbard ground energy

For small $t>0$ the coordinate vector on this branch is an eigenvector whenever nonzero. Use the standard [nested coordinate formula, Eqs. (2)–(10) in Göhmann and Korepin](https://arxiv.org/pdf/cond-mat/9908114#page=4), undoing their constant interaction shift. Only the wavefunction formula and eigenvalue are used.

In the limit $t\downarrow0$ the factor at down-spin position $y$ in (6) there tends to
$$
 \frac{2i}{x+i}\left(\frac{x-i}{x+i}\right)^{y-1}
$$
and (7) tends to the product of $(x_a-x_b-2i)/(x_a-x_b)$ in the indicated permutation order. Equations (5)–(7) of Göhmann and Korepin are the inhomogeneous XXX Bethe spin wave in coordinates, with the scaled inhomogeneities $t\sin k_{Pj}$. Their limit above is precisely the homogeneous XXX coordinate vector, independent of the charge permutation. Equation (S2) in the [spin lemma](spin.md) verifies the coordinate formula and the nonzero normalization explicitly. Equivalently each term is the usual coordinate product of magnon waves of opposite momentum with the two-body interchange ratio, times a common nonzero normalization. Reversing the momentum convention amounts to complex conjugation of the real-root wave. Thus the limiting vector on strictly increasing sites $r_1<\cdots<r_N$ is the nonzero XXX ground spin wave on those ordered labels times the determinant $\det(e^{ik_j^0r_l})$. Doubly occupied configurations have vanishing limit by coinciding determinant columns.

In increasing site order that determinant has a fixed phase and is nowhere zero: the centered momenta cancel the Vandermonde phase and the remaining factors are $2i\sin(\pi(r_l-r_j)/L)$ for $j<l$. The Marshall sign on the ordered spin positions is $(-1)^{\sum y_a}$ up to a constant, since a nearest-neighbour exchange reverses this sign also around the even spin ring. Reordering creation operators to group the down spins first gives the sign $(-1)^{\sum_a(y_a-a)}$. Thus the limiting vector in species order has a common phase and strictly positive magnitudes on **every** no-double-occupancy configuration.

In this species-ordered basis the real Hubbard matrix has nonpositive off-diagonal entries including the wrapping hops because both populations are odd. Its configuration graph is connected. The normalized balanced ground vector is strictly positive. Its squared mass on configurations with double occupation tends to zero, since the kinetic energy is bounded at fixed size and there is a trial configuration of zero expectation. Consequently its overlap with the indicated Bethe vector is nonzero for all sufficiently small positive $t$. Indeed any subsequential limit of the ground vector is nonnegative of norm one on the sector where the limiting Bethe vector is strictly positive after a phase choice. Orthogonality for distinct eigenvalues now proves the claimed energy identity on an open arc.

## 3. Why the real arc covers every positive coupling

Exponentiate (F1), put $q_j=\tan(k_j/2)$, so that $e^{ik_j}=(1+iq_j)/(1-iq_j)$ and $\sin k_j=2q_j/(1+q_j^2)$. The other factors are also rational since $e^{i\theta_b(y)}=(b+iy)/(b-iy)$. Each right-hand phase is $1$ or $-1$. Equating the product of the numerators to that sign times the conjugate product for real variables gives a single real polynomial equation per row (take the imaginary or real part respectively). All denominators are nonzero at real finite variables. Linearization at the chosen point is the logarithmic linearization times nonzero row and column factors.

The zero set therefore has one smooth one-dimensional germ there, also after complexification. Take **only** the irreducible algebraic curve through this point, defined over the reals by uniqueness under conjugation. Take its projective closure and nonsingular projective model, as in [Stacks Project, §53.2, Theorem 53.2.6](https://stacks.math.columbia.edu/tag/0BXX). Normalization is an isomorphism at smooth points. The real locus on this model is a compact smooth one-manifold without boundary, hence a union of circles. The coordinate functions are meromorphic, and $t$ is a local coordinate at our point $P$, with a simple zero. Symmetry of the roots is a rational identity on the curve since it holds on an open arc.

Follow the positive side of $P$ around its circle up to the next zero or pole of $t$. On this open arc the other coordinates stay finite and obey (F1) with the same labels. Here are details excluding premature exits.

* Up to a first pole, use the principal $k_j=2\arctan q_j$ and continuity of the integer labels. Strict orders cannot change, since coinciding roots would give identical left sides for distinct labels.
* For bounded $t\ge0$, the spin equation for the largest root has left side at least $N\theta_1(x_M-t)-(M-1)\pi$. At $x_M-t\to+\infty$ this tends to $(M+1)\pi$, greater than $2\pi J_M=(M-1)\pi$. The smallest root is likewise bounded.
* A pole of $q_j$ would give $k_j\to\pm\pi$. The spin contribution to its charge equation tends to zero by symmetry. But $|2\pi I_j|<L\pi$. These bounds hold also on approaching a zero of $t$.

Thus even a singular point in the affine projection causes no obstruction on the normalized curve. Along the open arc the two energies remain equal by the real analytic identity theorem: $-2\sum\cos k_j$ is analytic there, as is the simple Perron–Frobenius ground energy evaluated at $4/t$. This bypasses possible zeros of the wavefunction. No monotonicity of $t$ along the arc is asserted.

It remains to exclude returning to another zero of $t$. At any such endpoint all coordinates have finite limits, so (F1) gives another ordered real XXX solution $x^*$ with the same $k_j^0$. By symmetry $\sum_a\theta_1(-x_a)=0$ identically. Taylor expansion only in the increment $t\sin k_j$ therefore gives
$$
 k_j=k_j^0-\frac{2t}{L}\sin k_j^0
          \sum_a(1+(x_a^*)^2)^{-1}+o(t).
$$
This works even at a multiple zero, without differentiating any spin root. The linear energy coefficient is
$$
 -\frac4L\sum_j\sin^2 k_j^0 \sum_a(1+(x_a^*)^2)^{-1}.
$$
It must equal the coefficient on the initial arc because both are the same ground energy for arbitrarily small positive $t$. The charge prefactor is nonzero. The spin energy thus equals the XXX ground energy, forcing exactly the initial ordered spin roots by §1. This is the same smooth affine point, with just one preimage $P$. A positive arc cannot approach $P$ from its other side since $t$ has a simple zero there. This rules out a second zero.

The endpoint is consequently a pole. Continuity from zero to positive infinity proves coverage of **every** $t>0$. Finally any integer-spin multiplet contains weight zero, so for even particle number the balanced minimum equals the unrestricted minimum. This establishes the finite input used in the main proof.
