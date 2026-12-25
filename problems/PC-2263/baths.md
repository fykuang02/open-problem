# End contacts as a static variational problem

This part makes the steady-state question precise for a particular rotation-covariant contact at infinite temperature. The unit of time is set by $J=1$. Take $N\ge2$ and the open Hamiltonian. Write $D=i[H,\cdot]$, $s=S_1^a-S_N^a$, $j_i=(\mathbf S_i\times\mathbf S_{i+1})^a$ and
$$
 Q_{[l,r]}=\sum_{l\le i<k\le r}(\mathbf S_i\times\mathbf S_k)^a.
$$
Use real Hermitian words, normalized trace inner product, and density matrices relative to that trace. For the two independent Poisson resets of rate $\Gamma>0$, replace the spin at site $1$ by a spin with density $1+\mu S^a$ and the one at site $N$ by a spin with density $1-\mu S^a$. In each reset the rest has the reduced density before resetting. The imposed difference of magnetizations is $\mu/2$. All formulas below are for derivatives at zero bias at each fixed $N$.

Let $B_i$ project onto Pauli words touching site $i$ and put $g=B_1+B_N$. The steady density is $1+\mu X+O(\mu^2)$ where
$$
 (D+\Gamma g)X=\Gamma s,\qquad \omega(X)=0.                    \tag{B1}
$$
Indeed the Schrödinger Hamiltonian term is $-D$ and the derivative of the two reset sources is $\Gamma s$. The left side is invertible on trace-zero words. An element of its kernel has $gX=0$ by skew symmetry, hence $DX=0$. If an operator commutes with $H$ and is the identity on site 1, the coefficients of the three Pauli matrices there force it to commute with all spins on site 2. Induction gives a scalar. Ordinary finite-dimensional perturbation then gives (B1). Taking spin inner products yields
$$
 j=\langle X,j_i\rangle=\Gamma(1/4-\langle X,S_1^a\rangle)
   =\Gamma(1/4+\langle X,S_N^a\rangle),\qquad
 D_{\rm eff}=2(N-1)j .                                         \tag{B2}
$$
The coefficient uses the imposed gradient. Subtracting the two contact drops from the imposed difference replaces $1/j$ by $1/j-4/\Gamma$ in the resistance formula.

## A minimum over currents

On the traceless even words (an even number of nonidentity factors) set
$$
 \mathcal A=\{Y: DY\in{\rm ran}\,g,\quad\langle Y,j_1\rangle=1\},
 \quad A(Y)=\langle Y,gY\rangle,\quad
 C(Y)=\langle DY-4s,g^+(DY-4s)\rangle,
$$
with $g^+$ the Moore–Penrose inverse. Every such $Y$ has unit overlap with all currents by continuity tested on interior spins. The following formula requires no extrapolation from a bulk time scale.
$$
 \boxed{\displaystyle
 \frac1j=\frac4\Gamma+\frac{\Gamma}2 F_N(\Gamma^2),\qquad
 F_N(x)=\min_{\mathcal A}\{A(Y)+x^{-1} C(Y)\}.}                 \tag{B3}
$$

To prove this, write $X=e+o$ according to the parity of the word length. A commutator on a bond changes the length by one when nonzero, by Pauli multiplication. Hence $De+\Gamma go=\Gamma s$ and $Do+\Gamma ge=0$. For any traceless even $Y$ with $DY\in{\rm ran}\,g$,
$$
 \Gamma\langle Y,ge\rangle+\Gamma^{-1}\langle DY,g^+De\rangle
 =\langle DY,s\rangle=2\langle Y,j_1\rangle .                   \tag{B4}
$$
Here $o=s-\Gamma^{-1}g^+De$ modulo the kernel of $g$. The identity on the right follows from $DS_1^a=-j_1$ and $DS_N^a=j_{N-1}$. The quadratic form on the left is positive definite on the stated space by the scalar-kernel argument. Also $Y_0=8Q_{[1,N]}$ lies in $\mathcal A$ by
$$
               DQ_{[1,N]}=s/2,\qquad \|j_i\|_2^2=1/8.           \tag{B5}
$$
The first identity follows bond by bond from the calculation in (L5) of [the bulk argument](lower.md). Thus $e$ is nonzero by (B4), and $j>0$ on taking $Y=e$. The minimizer of the left quadratic form at fixed unit flux is $e/j$ with minimum $2/j$. On $\mathcal A$ the endpoint one-spin part along the chosen axis of $DY$ equals $4s$ by skew symmetry. Its squared norm is 8. This gives (B3).

## Contact-independent spectrum

There are nonnegative weights $w_i$ and positive $\kappa_i$, determined by the *closed* finite-chain commutator and endpoint word counts, such that
$$
 F_N(x)=16+\sum_i w_i\frac{\kappa_i}{\kappa_i+x},
 \qquad \sum_i w_i\le16(N-2).                                   \tag{B6}
$$
Here and below zero weights may be omitted. The two prescribed end currents force $A\ge16$ by orthogonality, counting the sole bond twice for $N=2$. This minimum is attained. For $N=2$ use $Y_0$. For $N\ge3$ take
$$
 Y_\infty=8(j_1+j_{N-1}+Q_{[2,N-1]}).
$$
Indeed the part of $DY_\infty$ with neither endpoint comes from the commutator of the interior Hamiltonian with its ordered charge and the interior one-spin terms on the two end bonds. They cancel by (B5), also for a one-site interior. The cross terms with a different bond still touch an endpoint. Only the two displayed end currents contribute to $A$. At the opposite extreme $A(Y_0)=16(N-1)$ and $C(Y_0)=0$.

For a construction of the spectrum, translate the constraint by $Y_0$. On the resulting homogeneous space $\mathcal U$ the cost $C$ is the form $K(Z)=\langle DZ,g^+DZ\rangle$. First minimize $K$ over the directions of $\mathcal U$ annihilated by $g$. This gives a positive semidefinite form on $\mathcal U/(\mathcal U\cap\ker g)$, where $A$ is a metric. Diagonalize that form in this metric, with eigenvalues $\kappa_i\ge0$. If $Z$ has coordinates $z_i$ and the linear functional $\langle Y_0,gZ\rangle$ has coefficients $v_i$, the remaining cost is
$$
 16(N-1)+2\sum_i v_i z_i+\sum_i(1+\kappa_i/x)z_i^2 .
$$
Minimizing at $x=\infty$ gives $16(N-1)-\sum_i v_i^2=16$. Minimizing for positive $x$ now gives (B6) with $w_i=v_i^2$ for positive modes. Zero eigenvalues can absorb some weight. No simplicity or nondegeneracy of the Hamiltonian spectrum is assumed.

Consequently the sought $D_{\rm eff}\asymp N^{1/2}$ at **one or all fixed positive** reset rates is equivalent to the following estimate using just the static pair of forms:
$$
                  \sum_i w_i\min(1,\kappa_i)\asymp\sqrt N.       \tag{B7}
$$
Indeed $\kappa/(\kappa+x)$ and $\min(\kappa,1)$ are comparable with constants depending only on $x$. This equivalence also survives replacing the unbiased dissipator $g$ by a positive self-adjoint one comparable to it as a form with constants uniform in $N$, preserving word parity and with linear source given by that dissipator applied to $s$. The kernel and range agree, the inverses on the range are comparable, and the *unsplit* minimum giving $2/j$ is comparable by (B4). These hypotheses cover independent longitudinal and transverse positive damping on the end spins with the indicated linear bias.

## Quantitative limits of the estimate

For instance, for all $N$
$$
 \frac1{8\Gamma(N-1)+4/\Gamma}\le j
      \le\frac1{8\Gamma+4/\Gamma}.                               \tag{B8}
$$
With $\Gamma=cN^{-1/2}$ the imposed-gradient coefficient is rigorously of order $\sqrt N$. The rate-dependent contact resistance alone has this order. This observation gives no proof of (B7). For fixed rates, (B8) gives only constant to linear bounds for the coefficient.

The ordered charge in (B5) uses the spin-half bond algebra and the particular nearest-neighbor Hamiltonian beyond global rotation invariance. For example, adding an exchange spanning a third site gives uncancelled terms from that intervening spectator. The static reduction (B3) alone does not justify a hydrodynamic closure, and the growth in (B7) remains an open estimate.

## The strong-contact trial

For $N\ge4$,
$$
 C(Y_\infty)=8(N-3),\qquad
 1/j\le 8\Gamma+4(N-2)/\Gamma .                                 \tag{B9}
$$
The left residual divided by 8 is the selected component of
$$
 \mathbf j_1\times\mathbf S_3+\mathbf j_2\times\mathbf S_1+
                  \sum_{k=4}^{N-1}\mathbf j_1\times\mathbf S_k .
$$
Here the first two terms sum to $\mathbf S_3(\mathbf S_1\cdot\mathbf S_2)-\mathbf S_1(\mathbf S_2\cdot\mathbf S_3)$. Its component contains four orthogonal products of three spins with coefficients of modulus one. Each further summand also has four, on a different support. The reflected end contributes the same squared norm on disjoint word sets. All these terms have $g=1$. For $N=3$ there is a single triple with $g=2$ and $C=2$. Thus $\Gamma\asymp\sqrt N$ also produces $D_{\rm eff}\asymp\sqrt N$ using the imposed gradient. Combining (B8)–(B9) gives the sharp equivalents $j\sim\Gamma/4$ for $N\Gamma^2\to0$ and $j\sim1/(8\Gamma)$ for $N/\Gamma^2\to0$.

[Small-chain check](check_baths.py) compares a direct generator solve with the independent constrained minimum and tests both trials.
