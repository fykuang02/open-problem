# Arbitrary correlations on up to 41 active spin orbitals

Use the notation of [WICK.md](WICK.md). Let $P$ project onto the
natural orbitals with $0<p_i<1$, $r=\operatorname{Tr}P$ and $F=PGP$.
These are spin orbitals, with no restriction on spin mixing or spatial
support. We show
$$
  8\delta-h(R+T)\le 0.361\,r,\qquad h=1.90466341.                 \tag{1}
$$
In particular, at $n=7/8$ any state with $r\le41$ has
$E/V>-0.759574$. This excludes an arbitrary many-body state on such
an active space with all other orbitals frozen in a single occupation
pattern. The argument applies to pure and mixed states.

## Compressing the fluctuation operators

Let $\Pi$ fix the occupations of the inactive natural orbitals to
their values $0$ or $1$. The density operator is supported on $\Pi$,
since each wrong-occupation projector has expectation zero. Order the
active modes first and identify $\Pi$'s range with their Fock space.
Write $\mathcal E(X)$ for the compression of $X$ to this space.
All active $c_i,c_i^\dagger$ commute with $\Pi$.

Use the site column $c_x$ of two annihilators. Rotate
$[c_x,D]-\operatorname{adj}(G_x)c_x$ to the natural basis and call
the resulting entries $d_i$. Put
$$
 d'_i=\mathcal E(d_i),\qquad
 a_i=\langle\{d'_i,d_i'{}^\dagger\}\rangle,\qquad
 s_i=\sqrt{p_i(1-p_i)}\qquad(i\text{ active}).
$$
Compression preserves both contractions with $c_i^\dagger$ and can
only decrease the two squared norms defining $a_i$. Hence the
two Gram inequalities of [ACTIVE.md](ACTIVE.md) give
$$
 0\le a_i\le1/4,\qquad
 8\delta\le4\sum_{i\ {\rm active}}s_i\sqrt{a_i}.                   \tag{2}
$$
Indeed the two contractions have opposite signs, with common squared
modulus at most both $p_i\langle d_i'{}^\dagger d'_i\rangle$
and $(1-p_i)\langle d'_i d_i'{}^\dagger\rangle$. Inactive
contractions vanish. We next bound the **sum** of the compressed norms.

Let $c$ be the column of active annihilators and $l_x=L_x c$ the
active part of $c_x$. Then $L_xL_x^\dagger=P_x$ and
$\sum_x L_x^\dagger L_x=I_r$. Define
$D(l)=l_1^\dagger l_2^\dagger l_2 l_1$. For the frozen Slater state
the on-site density is $G_x-F_x$. Expansion gives
$$
 \mathcal E(D(c_x))=D(l_x)+l_x^\dagger
       \operatorname{adj}(G_x-F_x)l_x+\det(G_x-F_x).
$$
The two terms with one inactive creation and one inactive annihilation
on the same spin give the two diagonal entries of the adjugate. The
two exchanged contractions have a minus sign. Terms changing inactive
particle number vanish, and the wholly inactive contribution is the
Slater determinant. Since the $2\times2$ adjugate is linear, the
column of $d'_i$ is
$$
 d'=\sum_x[c,D(l_x)-l_x^\dagger\operatorname{adj}(F_x)l_x].
                                                               \tag{3}
$$
If $P_x$ is singular, $D(l_x)=0$ by antisymmetry. Also
$0\le F_x\le P_x$ implies
$L_x^\dagger\operatorname{adj}(F_x)L_x=0$ in this case.

At a nonsingular site write $l_x=A b$ where $AA^\dagger=P_x$ and
$b$ is a column of two orthonormal active modes. This is done by
whitening with $P_x^{-1/2}$ and choosing a unitary basis so their
one-body matrix is $M=\operatorname{diag}(\mu,\nu)$.
Thus $F_x=AMA^\dagger$,
$D(l_x)=\det(P_x)D(b)$ and
$A^\dagger\operatorname{adj}(F_x)A=\det(P_x)\operatorname{adj}(M)$.
The last identity follows by inversion for positive definite $M$
and by continuity at the boundary. As $b=A^{-1}L_x c$, (3) becomes
$$
 d'=\sum_x L_x^\dagger u_x,\qquad
 u_x=\det(P_x)(A^{-1})^\dagger
 \begin{pmatrix}(b_2^\dagger b_2-\nu)b_1\\
                 (b_1^\dagger b_1-\mu)b_2\end{pmatrix}.             \tag{4}
$$
Use $u_x=0$ at singular sites. In (4) the modes $b$ can differ at
different sites and need no mutual orthogonality across sites.

The stacked matrix of the $L_x$ is an isometry. Its adjoint contracts
the squared norms of the column in (4) in the positive semidefinite
inner product $\langle\{X,Y^\dagger\}\rangle$ (linear in $X$).
Consequently $\sum_i a_i\le\sum_x S_x$, where $S_x$ sums the two
expected diagonal anticommutators of $u_x$. Before the matrix factor
in (4), the expected anticommutator matrix is
$\operatorname{diag}(\nu(1-\nu),\mu(1-\mu))$ by the CAR and the
diagonality of $M$. Writing $w_j=(A^\dagger A)_{jj}$ gives
$$
 S_x=\det(P_x)\,[w_1\mu(1-\mu)+w_2\nu(1-\nu)].
$$
Set $y=\operatorname{Tr}P_x=w_1+w_2$ and
$t=\operatorname{Tr}F_x/y=(w_1\mu+w_2\nu)/y$ when $y>0$.
Concavity and $\det P_x\le y^2/4$ now give
$$
 S_x\le y^3 t(1-t)/4.                                            \tag{5}
$$
This holds trivially at singular sites with $t=0$ if $y=0$.

## A cubic moment and the overlap with time reversal

Take $z=0.355$ and set
$$
 q(p)=1+\frac{(1-2z)(p-z)}{3z(1-z)},\qquad
 Q=q(0)P+[q(1)-q(0)]F.
$$
The positive affine function $q$ satisfies
$[t(1-t)]^{1/3}\le[z(1-z)]^{1/3} q(t)$ by the tangent inequality
for a concave function. Since $\operatorname{Tr}Q_x=yq(t)$,
(5) gives a cubic bound. On each site the diagonal block of
$Q+\widetilde Q$ is $(\operatorname{Tr}Q_x)I_2$. Applying scalar
Jensen to the spectral measure in each site-spin vector yields
$$
 \sum_i a_i
 \le\frac{z(1-z)}4\sum_x(\operatorname{Tr}Q_x)^3
 \le\frac{z(1-z)}4
   \big(\operatorname{Tr}Q^3+3\operatorname{Tr}Q^2\widetilde Q\big).
                                                                    \tag{6}
$$
Indeed the sum of cubes is at most
$\frac12\operatorname{Tr}(Q+\widetilde Q)^3$. Expansion under the
trace uses cyclicity, reality of the mixed traces and the involution
on matrices. There is no commutativity assumption.

Let $H_{ij}=|\langle i,\Theta j\rangle|^2$ on the active indices.
It is symmetric since $\Theta^2=-I$, with row sums $\rho_i\le1$
by orthonormality. In particular
$T\ge\sum_{ij}H_{ij}p_i p_j$, by dropping nonnegative terms from
the full natural basis. Also
$\operatorname{Tr}Q^2\widetilde Q=\sum_{ij}H_{ij} q(p_i)^2 q(p_j)$.

## Scalar certificate

Take $B=0.955$, $c_*=Bz(1-z)/4$ and define
$$
 \psi(v)=\max_{0\le a\le1/4}(4\sqrt{va}-Ba)
 =\begin{cases}4v/B&16v\le B^2,\\
                 2\sqrt v-B/4&16v>B^2,\end{cases}
 \qquad e(p)=\psi(p(1-p))-hp(1-p).
$$
Use (2), charge $B\sum_i a_i$ to (6), and subtract $h(R+T)$.
With
$$
 f(p)=e(p)+c_*q(p)^3,\qquad
 g(p,p')=\tfrac12[e(p)+e(p')+c_*(q(p)+q(p'))^3]-hpp'
$$
the resulting bound reads
$$
 8\delta-h(R+T)\le
 \sum_i(1-\rho_i)f(p_i)+\sum_{ij}H_{ij}g(p_i,p_j).
$$
This follows by expanding the cube in $g$ and using symmetry of $H$.
The nonnegative coefficients sum to $r$.

Run [check_compression.py](check_compression.py) with Python 3.
It proves $f,g<0.361$ on their full domains $[0,1]$ and $[0,1]^2$,
respectively, which proves (1). For each of 2048 equal closed cells,
the maximum of $v=p(1-p)$ is at its endpoint nearer $1/2$.
The function $\psi(v)-hv$ is increasing on $[0,1/4]$ since both
branch derivatives of $\psi$ are at least $2>h$. The increasing
$q$ is bounded at the right endpoint and the negative product in
$g$ uses both left endpoints. Thus only integer upper bounds for the
one-dimensional terms and the cube indexed by the sum of cell indices
are needed. All upper bounds round upward, with the square root
enclosed by integer squaring. The program checks every unordered
cell pair, including equal cells, then applies the first witness
from [check_energy.py](check_energy.py) to (1).
