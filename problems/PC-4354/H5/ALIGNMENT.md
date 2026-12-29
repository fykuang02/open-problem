# Making global pair order at small energy cost

Use the hypotheses and notation of [the main note](README.md). Fix $1\le a<2$,
$\ell=\lfloor s^{-a}\rfloor$, $m=\ell^2$ and $\epsilon=s^2/m$.
Here $m^{-2}\le 4\epsilon$ for small $s$. Write $W=\sum_i B_i$ and
$A=W^\dagger W/V^2$. All constants may depend on $a$. In particular,
they may depend on the lower bound in the imported block theorem.

**Claim.** For every sufficiently small $s>0$ and every sufficiently large
even $M$ there is a normalized real vector with both spin counts exactly
$N_0$, supported on the spectral interval $[E,E+C V\epsilon]$ of the
original Hamiltonian, on which $\langle A\rangle\ge c_1>0$.

## A measurement with a smooth, outcome-dependent phase

Start with the translation average $\rho$ of a canonical ground state.
Pack $\lfloor M/\ell\rfloor^2$ disjoint squares of side $\ell$. They cover
at least a quarter of the plaquettes. Leave the residue untouched.
In each square $R$ choose $\theta_i$ between 0 and $\pi/2$, equal to
zero on the perimeter and to $\pi/2$ at lattice distance at least
$\lambda\ell$ from the perimeter. Interpolate linearly in that distance.
The constant $\lambda>0$ is small and fixed. Define on this square

$$
 T=m^{-1}\sum_{i\in R}\sin(\theta_i)B_i,\quad
 X=(T-T^\dagger)/(2\mathrm i),\quad
 K_\sigma=\cos(\pi/4+\sigma\eta X),\quad
 U_\sigma=\exp\left(\mathrm i\sigma\sum_{i\in R}\theta_i N_i/2\right).
$$

Here $N_i$ counts both spins and $\sigma=\pm1$. Use the two Kraus
operators $U_\sigma K_\sigma$ and take the product of the channels on the
disjoint squares. They are even in the fermions, so products and their
adjoints have the ordinary commuting-support rules. Write $\rho'$ for the
output. It lies in the exact zero spin-count-difference sector. Choose
$\eta>0$ fixed with $2\eta\|X\|\le1$, e.g. $\eta=1/32$.

The untwisted operation has adjoint

$$
 \mathcal D_R(O)=\sum_\sigma K_\sigma O K_\sigma
 =\tfrac12\sum_\sigma e^{\mathrm i\sigma\eta X}O e^{-\mathrm i\sigma\eta X}.
$$

In particular the channel preserves trace. Removing the rim changes the
block average by at most $8(4\lambda+4/\ell)$ in norm, so the imported
lower bound gives $\langle T^\dagger T\rangle_\rho\ge c/2$ after first
choosing $\lambda$ and then taking $s$ small. Number symmetry gives
$\langle X^2\rangle_\rho\ge c/8$. Since
$U_\sigma^\dagger B_i U_\sigma=e^{\mathrm i\sigma\theta_i}B_i$,
the output real part of the unweighted block average is

$$
 m^{-1}\operatorname{Re}\sum_{i\in R}\langle B_i\rangle_{\rho'}
 =-\sum_\sigma \sigma\langle K_\sigma X K_\sigma\rangle_\rho
 =\langle X\sin(2\eta X)\rangle_\rho\ \ge\ \eta c/8.
$$

Indeed the cosine term vanishes under the global rotation
$e^{\mathrm i\pi N/2}$, which negates $B_i$ and interchanges the two
$K_\sigma$. All channels outside the indicated support drop out by
unitality of their adjoints. The residue still has zero mean. Consequently
$\operatorname{Re}\langle W\rangle_{\rho'}/V\ge\eta c/32$ and
$\langle A\rangle_{\rho'}\ge(\eta c/32)^2$.

## Energy accounting

For an even observable $O$ on at most two plaquettes, only those
plaquettes enter either commutator in $[X,[X,O]]$. Its norm is at most
$C\|O\|/m^2$. Taylor's formula with integral remainder for the two
unitary conjugations shows $\|\mathcal D_R(O)-O\|\le C\|O\|/m^2$.
The same estimate holds for the product, by telescoping and contraction.
The local Hamiltonians commute with the twists. On a hopping monomial
within one square the twist produces a phase with angle
$\pm\sigma(\theta_i-\theta_j)/2$. The sine contribution vanishes in
expectation because the global rotation above fixes the monomial and
interchanges the measurement operators. The cosine differs from one by
$O(1/m)$, multiplying the original expectation of size $O(s)$ by the
parity estimate in the main note. Across different squares or into the
residue both angles are zero. Including the factor $s$ on every weak
link gives

$$
 V^{-1}(\operatorname{Tr}H\rho'-E)\le C(m^{-2}+s^2/m)\le C'\epsilon.
$$

This is an upper bound before number restoration. No canonical lower
bound on this intermediate energy was used.

## Mean drift, fluctuations and exact repair

Let $L=N_\uparrow$. For both $L$ and $L^2$ all outcome-dependent twists
drop out. Thus their output moments are exactly those of the uniform
mixture of the products $D=\prod_R\exp(\mathrm i\sigma_R\eta X_R)$
with independent random signs. For the restriction $L_R$,
$\|[X_R,L_R]\|\le C$ and $\|[X_R,[X_R,L_R]]\|\le C/m$ by the single-cell
charge relation and commutation at different cells. Taking odd and even
parts in the sign and using the integral remainder gives

$$
 D^\dagger L D-L=\sum_R(\sigma_R F_R+G_R),\quad
 \|F_R\|\le C,\qquad \|G_R\|\le C/m .
$$

Since the input has $L=N_0$, the absolute mean drift is at most $CV/m^2$.
The root mean square deviation from $N_0$ is at most
$C(\sqrt{V/m}+V/m^2)$, by averaging the square of the signed sum and
then using the triangle inequality for the drift. This needs no
decorrelation between squares in the input. The same bounds hold for the
down spin. In particular a nonzero density drift at fixed $s$ is allowed.

Dephase in both counts, preserving $H$ and $A$. Condition on each pair
of counts, and for each spin separately move one particle per step toward
$N_0$. At current count $k$ use

$$
 \tau\longmapsto k^{-1}\sum_j c_j\tau c_j^\dagger\quad(k>N_0),\qquad
 \tau\longmapsto(4V-k)^{-1}\sum_j c_j^\dagger\tau c_j\quad(k<N_0).
$$

The sum runs over all $4V$ modes of this spin. These maps preserve trace
on the indicated sector. For any even $O$ on a bounded number of modes
and neutral in both spins, the first step changes its expectation by
$k^{-1}\sum_j\langle c_j^\dagger[O,c_j]\rangle$ and the second has
the analogous formula with creation exchanged with annihilation.
Only supported modes contribute and both denominators are at least
$3V/2$. Thus the per-step bound is $C\|O\|/V$. By linearity and summing
absolute coefficients the same $O(1/V)$ estimate holds for $H/V$ and
$A$, including distant pairs. Averaging the number of steps gives an
error $O(m^{-2}+1/\sqrt{Vm})$ in each quantity. For fixed $s$ take
$M$ sufficiently large. The resulting canonical state $\tau$ has
$\operatorname{Tr}H\tau-E\le C V\epsilon$ and
$\operatorname{Tr}A\tau\ge c_2>0$.

## Sharp spectral cutoff and a source test

For the projection $P$ onto $[E,E+K V\epsilon]$ in this sector the lost
weight is at most $C/K$. Projecting a purification and normalizing gives
trace norm distance at most $2\sqrt{C/K}$ after restriction back to the
system. Since $\|A\|\le64$, one fixed large $K$ retains at least
$c_1=c_2/2$. The largest eigenvalue of the real compression $PAP$ gives
the claimed real vector.

In particular **every** canonical ground state of
$H-gW^\dagger W/V$ has $\langle A\rangle\ge c_1/2$ if
$g\ge 2K\epsilon/c_1$. Compare its energy with that vector and use
$H\ge E$ in the sector. This last corollary changes the Hamiltonian.
At fixed $s$ it does not justify sending $g$ to zero.
