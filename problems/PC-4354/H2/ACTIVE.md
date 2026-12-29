# Arbitrary correlations in a set of spin orbitals

With the conventions of [WICK.md](WICK.md) write $p_i$ for the natural
occupations (the eigenvalues of $G$), $s_i=\sqrt{p_i(1-p_i)}$, and
$$
 R=\sum_i s_i^2,\qquad
 m_{\rm eff}=\frac{(\sum_i s_i)^2}{R},\qquad
 r=\#\{i:0<p_i<1\}.
$$
Set $m_{\rm eff}=0$ for $R=0$. Cauchy-Schwarz gives $m_{\rm eff}\le r$.
These are spin orbitals. The choice of basis can mix sites and spins.

## A two-sided bound

For every state, pure or mixed,
$$
 \boxed{\quad |\delta|=\left|\sum_x\det G_x-\langle D\rangle\right|
       \le \tfrac14\sum_i s_i .\quad}                           \tag{1}
$$

To see this, let $c$ be the column of annihilators and use the column
of fields
$$
 d=[c,D]-\bigoplus_x\operatorname{adj}(G_x)c.
$$
The second term denotes the block diagonal matrix acting on the
column $c$. By a two-spin unitary rotation at each site we may
diagonalize $G_x$. Such a rotation leaves $D$ invariant and both
field columns transform identically. With $a,b$ the two distinct
modes of one site, let $u_a=\langle n_a\rangle$. In these coordinates
$d_a=(n_b-u_b)c_a$. The canonical anticommutation relations give
$$
 \langle\{d_a,c_j^\dagger\}\rangle=0,\qquad
 A_{aj}:=\langle\{d_a,d_j^\dagger\}\rangle
     ={\bf1}_{a=j}\,u_b(1-u_b).
$$
Indeed at different sites odd operators anticommute. For distinct
spins on one site the first anticommutator is $-c_b^\dagger c_a$ and
the second is $(u_a+u_b-1)c_b^\dagger c_a$, both zero in expectation.
On the diagonal the two operators are $n_b-u_b$ and $(n_b-u_b)^2$.
In particular $0\le A\le I/4$. Summing the local products gives
$$
 \sum_a\langle c_a^\dagger d_a\rangle
    =2\left(\langle D\rangle-\sum_x\det G_x\right)=-2\delta.
$$

Now apply the same unitary to both columns to use natural orbitals.
Their summed product is unchanged. With $z_i=\langle c_i^\dagger d_i\rangle$
we also have $z_i=-\langle d_i c_i^\dagger\rangle$. Thus
$$
 |z_i|^2\le p_i\langle d_i^\dagger d_i\rangle,\qquad
 |z_i|^2\le (1-p_i)\langle d_i d_i^\dagger\rangle.
$$
Weighting these by $1-p_i,p_i$ and adding proves
$$
 8|\delta|\le4\sum_i s_i\sqrt{A_{ii}}\le2\sum_i s_i .          \tag{2}
$$
This avoids division by any occupation at the endpoints.

For $U=8$, combining (2) with (1) of WICK.md yields
$$
 E\ge VB(h,b;n)+hR-2\sqrt{m_{\rm eff}R}
 \ge VB(h,b;n)-m_{\rm eff}/h .
$$
The witness $h=1.91741331$ in [check_energy.py](check_energy.py)
therefore requires $m_{\rm eff}>28.54$ whenever $E/V<-0.7601$
and $n=7/8$. In particular the bound excludes $r\le28$.
[Compression to the active space](COMPRESSION.md) strengthens the
conclusion on $r$ by keeping information on $A$ and $T$.

## Active space and products

A certainly occupied or certainly empty orbital factors off. For
example if $\langle n_i\rangle=1$, the density matrix has support in
the kernel of the projection $1-n_i$, as seen by taking the squared
Hilbert-Schmidt norm of $(1-n_i)\sqrt{\rho}$. The argument for
occupation zero is identical. In a basis ordered by the full, active
and empty subspaces this leaves one arbitrary state on the active
orbitals with a frozen Slater determinant on the rest. Conversely
such a construction with $k$ active modes has $r\le k$.

For a product of states of fixed number on mutually orthogonal mode
spaces, the deficit is additive when each factor is evaluated with
all its complementary modes empty. Indeed the one-body matrices add.
In the normal-ordered four-field expression for a double occupancy,
terms with different creation and annihilation counts in some factor
vanish. With one creator and one annihilator in each of two different
factors, reordering the fields into the two even products gives the
direct and exchange contractions, including the exchange minus sign.
These are exactly the mixed terms of $\det G_x$.
Also $R$ is additive and $T$ is at least the sum of the corresponding
factor quantities by positivity of the cross traces. This allows the
arbitrary active-space estimates to be combined with
[the AGP estimate](OVERLAP.md). No spatial separation is required.

## A circuit consequence

Start from a Slater determinant and interleave orbital rotations with
number-conserving operators supported on sets of $k_j$ spin orbitals,
normalizing any nonzero final vector. The supported operators need not
be unitary and the sets may overlap. Then
$$
                  r\le 2\sum_j k_j .
$$
Indeed, if $F$ is a certainly filled subspace and $W$ contains all
occupied modes ($W^\perp$ is empty), a supported operator on $S$
preserves full occupation on $F\cap S^\perp$ and vacuum on
$(W+S)^\perp$ because it commutes with those number operators.
Thus the difference $\dim W-\dim F$ grows by at most $2\dim S$.
It starts at zero and is unchanged by orbital rotations.

The same conclusion holds with general one-body transformations in
place of orbital rotations, acting by their exterior powers. For an
invertible map $L$, the vector contains the top wedge of $LF$ and
lies in the exterior algebra of $LW$. Resolving the other factors
orthogonally to $LF$ preserves these statements. Singular maps follow
by approximation whenever the final vector is nonzero, since an upper
bound on $\operatorname{rank}G(I-G)$ is closed. In particular one
on-site double-occupancy filter counts as $k_j=2$. A product of such
filters over the whole lattice counts each site separately.
