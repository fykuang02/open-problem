# A local correction by phases of the observed record

Here and in the weak-interaction arguments use dimensionless time $t=\gamma t_{\rm phys}$, hopping $j=J/\gamma$ and interaction parameter $u=U/\gamma$. The number of sites in this argument is $n$, with either open or periodic boundary conditions. Write
$$
 H_u=H_0+uV,\qquad V=\tfrac14\sum_{k\sim l} Z_k Z_l,\quad Z_k=2n_k-1
$$
with bonds counted once. Constants are uniform in $n$ and can be chosen locally uniformly in $j$. The periodic case uses the original fermion operators.

## 1. Statement and record memory

Attach to each site a classical variable $m_k$ initially zero. On measuring $Z_k$ write the result $b=\pm1$ to $m_k$. Also at independent rate $\beta$ reset it to zero. These auxiliary coins can be tossed by the observer. They do not influence any physical operation. We permit multiplication of each outcome operator by a phase computable from this enlarged record.

For a matrix-valued function $A(m)$ of the memory, the joint Heisenberg generator is
$$
 {\cal G}_u A=i[H_u,A]+\sum_k
 \left(\sum_{b=\pm1} P_{k,b}A(m^{k:b})P_{k,b}-A(m)\right)
 +\beta\sum_k(A(m^{k:0})-A(m)),
 \qquad P_{k,b}=(I+bZ_k)/2 .
$$
The superscript means replacement at site $k$. This formula follows directly by conditioning over a short time interval.

**Lemma.** For some fixed finite $\beta$ there exist a self-adjoint observable $A(m)$ and a real scalar function $\phi(m)$ with
$$
 {\cal G}_0 A=V-\phi(m) I. \tag{P1}
$$
Moreover $A$ is a sum of terms $A_I$ supported on intervals $I$ (cyclic intervals on a ring), with even fermionic parity and using memory only in $I$, satisfying
$$
 \sup_x\sum_{I\ni x} e^{c |I|}\sup_m\|A_I(m)\|_{\rm op}\le C \tag{P2}
$$
for constants $c,C>0$ independent of size. In particular $\|A\|,\|[V,A]\|\le C'n$ and each measurement or reset changes the corresponding observable by bounded local cost
$$
 \sup_{m,k,b}\|A(m^{k:b})P_{k,b}-P_{k,b}A(m)\|\le C',
 \qquad\sup_{m,k}\|A(m^{k:0})-A(m)\|\le C'. \tag{P3}
$$
Indeed only terms containing $k$ contribute, and disjoint even terms commute. The scalar can contain a constant of order $n$, which only affects a common phase.

The role of the memory is to handle the part of the interaction that is diagonal in occupations. Integrating the free Lindblad semigroup on the entire observable space would involve slow density modes.

## 2. Local matrix estimates in fixed Majorana degree

Let ${\cal L}={\cal G}_0$ on memory-independent observables. Take two Hermitian Majoranas per site, $c_k+c_k^\dagger$ and $i(c_k^\dagger-c_k)$. Ordered products with phases making them Hermitian form an orthonormal basis for normalized Hilbert–Schmidt inner product. Each basis vector has operator norm one. We use degrees two and four, exactly the indicated number of distinct Majoranas.

The commutator with the quadratic $H_0$ preserves each degree. Commuting a bilinear past a basis monomial either gives zero or replaces one of its indices by the other index in the bilinear, since only an odd intersection contributes. Thus the matrix of $i[H_0,\cdot]$ is skew-adjoint, with uniformly bounded absolute row and column sums and moves one index at most one lattice step. The dissipative part is diagonal. At site $k$ it is ${\cal D}_k B=(Z_kBZ_k-B)/2$, with eigenvalue minus one for a single Majorana there and zero otherwise.

In degree four let $\Pi$ select the diagonal basis elements $Z_k Z_l$, $k<l$. Write $O=I-\Pi$ on this space. On the range of $O$ the real part of ${\cal L}_{oo}=O{\cal L}O$ is at most $-2I$, since at least two sites have single indices. Hence the inverse exists with Hilbert space norm at most $1/2$. We will use its exponential spatial locality. For index sets $I,J$ of the same degree, let $d(I,J)$ be the least total site distance over bijections of the indices, allowing the two Majorana types at the same site to have zero distance. Balls of radius $h$ have cardinality at most $C(1+h)^4$ in these spaces.

For a fixed column $J$ conjugate ${\cal L}_{oo}$ by the diagonal weights $e^{a d(I,J)}$. The norm of the perturbation is at most $C_j(e^a-1)$ by the row and column bounds. For sufficiently small fixed $a>0$ the inverse of the conjugated matrix has uniformly bounded norm by a geometric series. Reading column $J$ gives
$$
 |({\cal L}_{oo}^{-1})_{I J}|\le C e^{-a d(I,J)} . \tag{P4}
$$
This proof needs no spectral gap for diagonal densities.

For matrices between index sets of a fixed degree use the maximum over columns $J$ of the sum of $e^{a' d(I,J)}|B_{I J}|$ over $I$, with fixed $0<a'<a$, as a norm. It is submultiplicative by the triangle inequality and (P4) is bounded in it by the ball count. In degree two the operators ${\cal L}^{(k)}={\cal L}-{\cal D}_k$ are uniformly bounded in the analogous norm. Thus, with $\eta=1+\beta$ sufficiently large,
$$
 R_k=\eta(\eta I-{\cal L}^{(k)})^{-1}=I+O_j(1/\eta) \tag{P5}
$$
in the weighted column norm, uniformly in $k,n$.

## 3. Exact cancellation

For real coefficients $c_{kl}=c_{lk}$ with $c_{kk}=0$ set
$$
 D(m)=\frac{\eta}{2}\sum_{k<l}c_{kl}m_km_l\,I,\qquad
 B_k=\frac12 R_k\sum_{l\ne k}c_{kl}Z_l .
$$
Straight substitution gives
$$
 {\cal G}_0\left(D+\sum_k m_k B_k\right)
   =-2\eta D+\sum_k \{Z_k,B_k\}/2. \tag{P6}
$$
Indeed differentiating the memory pair gives the loss $-2\eta$ and replaces one variable at a time by $Z_k$ at unit rate. The coefficient of $m_k$ from the other summand is $({\cal L}^{(k)}-\eta)B_k$. Overwriting at the same site yields $\sum_b b P_{k,b} B_k P_{k,b}=\{Z_k,B_k\}/2$.

The last sum in (P6) consists only of a scalar $s_c I$ and a degree-four matrix $Y_c$. An anticommutator with $Z_k$ kills degree-two monomials sharing one Majorana, produces a scalar when both are shared, and otherwise adds the two indices at $k$. Identify the coefficient vector $c$ with $\sum_{k<l}c_{kl}Z_k Z_l$. As a map from the diagonal degree-four space,
$$
 c\longmapsto Y_c=c+O_j(1/\eta)
$$
in the weighted column norm. Indeed the two ordered choices for each input pair contribute half each at leading order. The remaining weighted sum is bounded by (P5), since reattaching the two unchanged indices at the memory site cannot increase the matching distance.

Put $A_0=-{\cal L}_{oo}^{-1} OY_c$ on the off-diagonal subspace. Then $Y_c+{\cal L}A_0$ is diagonal and its map from $c$ is
$$
 c\longmapsto \Pi Y_c-\Pi{\cal L}{\cal L}_{oo}^{-1} OY_c
             =c+O_j(1/\eta).
$$
By a second geometric series it is invertible in the weighted column norm for fixed sufficiently large $\eta$. Choose $c$ so that this diagonal observable equals $V$. All maps preserve Hermiticity. With $A=D+\sum m_k B_k+A_0$ and $\phi(m)I=2\eta D(m)-s_c I$, (P1) follows.

Finally perform the construction separately for each input bond of $V$ and sum. For each bond the sum of coefficient magnitudes with weight exponential in distance from that bond is bounded uniformly, by the preceding column estimates. For terms $m_k B_k$ the label $k$ is retained as two indices for this distance estimate even if a later anticommutator would vanish. The triangle inequality and (P5) give the same bound for those terms and for the memory pairs. A term of total displacement $h$ can be supported on an interval obtained by enlarging the bond by $h$ on both sides. For a given site at most $2h+4$ original bonds have such an enlargement containing it. Summing over $h$ with a sufficiently smaller exponential weight proves (P2). This completes the lemma.
