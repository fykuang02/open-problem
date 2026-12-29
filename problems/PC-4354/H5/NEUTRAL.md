# Many low levels with the original two spin counts

Use the notation of [the main note](README.md). For every fixed
$0<a<2$, sufficiently small $s>0$, every sufficiently large even $M$
at that $s$, and each integer $\ell_0\le \ell\le s^{-a}$, let
$m=\ell^2$. There are at least

$$
 c\,V/m\quad\text{eigenvalues in}\quad [E,E+C s^2/\ell]
$$

in the **same balanced sector**, counting multiplicity. In fact for
each individual ground vector the span in that interval obtained by
applying the local probes below and projecting has at least this dimension.
The total energy window has no volume factor. Degeneracy of the lowest
eigenvalue is allowed and included. Constants are independent of $M,s,\ell$.

## Separated squares with a definite phase commutator

Fix a pure ground vector $\Omega$, without averaging it. Use $S_i^\pm$
from the main note. For an $\ell$-square $R$ and any translate define
$T_R=m^{-1}\sum_{i\in R}S_i^-$.
The translation average of $\|T_R\Omega\|^2$ is at least $b_0>0$.
Choose a sufficiently large constant integer $k$ and divide a sub-square
of side $kr$ into $k^2$ smaller squares of side $r=\lfloor\ell/k\rfloor$.
Use $\ell_0$ large enough that replacing the full average by this
sub-square average costs at most $b_0/4$ in squared norm. Indeed the
discarded fraction is at most $2k/\ell$ and all local norms are at most
one. Expand the squared norm of the new average. Terms with the small
squares equal or adjacent (including diagonals) contribute at most
$9/k^2$ in absolute value. Fix $9/k^2\le b_0/4$. Thus some fixed
ordered pair $R_1,R_2$ of small squares at separation at least $r$
satisfies, with $T_j=r^{-2}\sum_{i\in R_j} S_i^-$,

$$
 \operatorname{avg}_x\operatorname{Re}
 \langle\Omega,T_{1+x}^\dagger T_{2+x}\Omega\rangle\ge b_0/2 .
$$

Here the subscript $j+x$ denotes translation of $R_j$. A fraction at
least $b_0/4$ of translations have real part at least $b_0/4$.
In the enlarged square of side $3\ell$ concentric with the original one
the translation average of $\sum_i\langle Q_i\rangle_\Omega$ is at most
$C s^2 m$. Markov's inequality leaves a fixed positive fraction with
both the correlation lower bound and $\sum_i\langle Q_i\rangle_\Omega
\le C' s^2m$ in the enlarged square. Greedily select $n\ge c V/m$
such translates whose enlarged squares have distance greater than two.
Each selection rules out at most $C m$ translations. We can require
$M>12\ell$ throughout.

## Two probes per translate

In one selected translate, suppress the translation index. Let $f$
equal one on the first small square and decrease linearly to zero at
sup-norm distance $r$ from it, truncating at zero. It vanishes on the
second. Define the self-adjoint, count-preserving probes

$$
 D=\tfrac12\sum_i f_i N_i,\qquad Z=T_1^\dagger T_2,\qquad
 J=\mathrm i(Z-Z^\dagger).
$$

They obey $[D,Z]=Z$ and
$\langle[D,J]\rangle_\Omega=2\mathrm i\operatorname{Re}\langle Z\rangle_\Omega$.
For either self-adjoint probe $L$, its excitation moment is

$$
 F(L)=\langle L\Omega,(H-E)L\Omega\rangle
     =\tfrac12\langle[L,[H,L]]\rangle_\Omega\ge0 .
$$

The on-cell sum commutes with both probes. For $D$, the double
commutator on a hopping monomial costs $(f_i-f_j)^2/4\le C/r^2$.
For $J$, a first commutation on a fixed edge differentiates one
endpoint in one of the normalized sums, giving $O(r^{-2})$. A second
one gives $O(r^{-4})$. Explicitly, a normalized sum commuted with
another such sum costs $O(r^{-2})$, and commuted with a bounded
endpoint operator also costs $O(r^{-2})$. Apply the product rule to
each term of the first commutator. These edge contributions are still
odd under either endpoint parity. The sum of the square roots of the
endpoint defect probabilities in the enlarged square is $O(sm)$ by
Cauchy-Schwarz. The parity estimate, $r\asymp\ell$ and the factor $s$
in $H$ now yield

$$
 F(D)\le C s^2,\qquad F(J)\le C s^2/\ell^2 .
$$

## Counting dimensions

Write $D(u)=\sum_h u_h D_h$ and $J(u)=\sum_h u_h J_h$ for the $n$
translates and any real unit vector $u$. The mixed double commutators
between different translates vanish by separation, so the same two
energy bounds hold for these sums. Their commutator expectation has
modulus at least $b_0/2$, as the individual contributions have the
same sign and weights $u_h^2$.

Let $\Pi$ be the sector projection onto $[E,E+\Delta]$.
If $\Pi D(u)\Omega=0$, the spectral theorem gives

$$
 \tfrac12|\langle[D(u),J(u)]\rangle_\Omega|
 \le \|(1-\Pi)D(u)\Omega\|\ \|(1-\Pi)J(u)\Omega\|
 \le \sqrt{F(D(u))F(J(u))}/\Delta .
$$

Choosing $\Delta=C_1s^2/\ell$ with $C_1$ large contradicts the
commutator bound. Thus $u\mapsto\Pi D(u)\Omega$ is real-linearly
injective. The complex dimension of its complex span is at least $n/2$.
One can center every $D_h$ by subtracting its expectation without
changing the proof, so this span can also be taken orthogonal to
$\Omega$. No thermodynamic differentiability, choice of chemical
potential, or uniqueness of the ground state is needed.
