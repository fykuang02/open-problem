# Off-shell creation and a finite boundary formula for the range-four constrained XXZ transfer matrix

Partial result for PC-3639. I use the corrected, rescaled $b=0$ Lax convention and local reduction of [Chen, #7519](https://github.com/OpenRSI-Foundation/physics-commons/issues/7519), especially [Sections 1 and 4 of the fixed proof](https://github.com/Schuture/physics-commons-solutions/blob/d46dcf7a6a5f979dcd575ba0738ab6cdd00d95ef/swarm/PC-003639/solution.md). That work gives the on-shell eigenvalue and raises an already on-shell state, but its periodic raising combination cannot simply be iterated from the vacuum.

Here are two extensions for generic rapidities.

1. An entry combination of the actual five-dimensional monodromy, followed by removing one output vacuum site, creates an arbitrary new root **off shell**. Starting with $L+n$ empty sites gives $n$ particles on $L$ sites, with a periodic projection only at the end.
2. The periodic transfer action on this family is the wanted term plus a closed sum of boundary attachments to shorter vectors of the same family. At most three output bits are external to the middle word. The corrections vanish by the usual Bethe equations.

This is a length-changing construction on the generated vectors. It does not give a fixed-length two-operator RTT commutation rule on the whole Hilbert space. There is no map to the ordinary XXZ chain. The medium-range Lax operator is used at every creation and in the transfer calculation. See [Corcoran et al.](https://arxiv.org/abs/2405.15848), the [matrix product approach](https://arxiv.org/abs/0706.2178) and [related medium-range algebra](https://arxiv.org/abs/2611.29351) for context.

## 1. Conventions and local ingredients

List sites in increasing order starting at 0, multiplying the site at 0 on the right. Use the auxiliary order $000,001,010,100,101$, numbered 0 through 4. Put $g=1-av+v^2$. With $e_{ij}$ the auxiliary matrix units, the local blocks (output, input) are
$$
\begin{aligned}
P_0&=e_{00}+g e_{21}-v e_{22}-vg e_{31}+g e_{32},&
Q_0&=e_{10}+g e_{42},\\
P_1&=g(e_{03}+e_{24}),&
Q_1&=g e_{13},
\end{aligned}
$$
where $P_y$ has input zero and $Q_y$ input one. Write $T_m(v)$ for this monodromy on $m$ sites and $t_m=\operatorname{tr}T_m$. All products of two adjacent input-one blocks vanish, as do adjacent output-one blocks. For a periodic trace the same holds across the cut. Thus unrestricted input amplitudes on adjacent pairs can be ignored in either calculation, cyclically for the trace and internally for open entries.

For an ordered list $\mathbf z$ of distinct nonzero roots let $Z=\prod z_i$ and set
$$
S(x,y)=-\frac yx\frac{1+ay+xy}{1+ax+xy},\qquad
l(z)=\frac{g^2(1-av-vz)}{z^2(v+z)},\qquad
m(z)=\frac{g^2(1+az-vz)}{vz(v+z)} .
$$
Work away from poles and zero normalizing factors. In particular $m(z)=l(z)S(-v,z)$. Use
$$
EX_i=z_i^{-1}X_iE,\qquad X_i^2=0,\qquad X_iX_j=S(z_i,z_j)X_jX_i\quad(i\ne j).
$$
Set $X=\sum X_i$, $B=XE$. In normal order (descending indices, all $E$ on the right) the functional $\omega$ is zero unless every label is present, and $\omega(X_n\cdots X_1 E^r)=Z^{r-1}$. The empty list has value one on every power of $E$. These rules are consistent by reciprocal scattering and scalar exchanges. For an open word $y$ without adjacent ones let $\Psi_r(\mathbf z;y)$ be $\omega$ of the product using $E,B$ for bits $0,1$, respectively, in the stated order. The open vector is zero on forbidden words. Let $\Pi$ impose the extra cyclic exclusion. This convention gives the sum of plane waves with factor $S(z_i,z_j)$ if the larger label $j$ precedes $i$ in increasing site order.

Set $A_y=P_y E+Q_y B$. Here are the local identities from Chen used below, written with $F$ for the left intertwiner:
$$
R=\begin{pmatrix}1&0\\X&0\\X_2'&1\\X_3'&-g/v\\X_4'&-gX/v\end{pmatrix},
\qquad F=\begin{pmatrix}1&0&0&0&0\\Y&-g/v&1&0&0\end{pmatrix},
$$
$$
X_2'=\sum_i\frac{g X_i}{v+z_i},\quad X_3'=\sum_i\frac{g(1-av-vz_i)X_i}{z_i(v+z_i)},\quad
X_4'=g^2 X\sum_i\frac{X_i}{z_i(v+z_i)},\quad Y=\frac gv\sum_i\frac{z_iX_i}{v+z_i}.
$$
Then $FR=I$ and
$$
M_0=FA_0R=\operatorname{diag}(E,-vE),\qquad
M_1=FA_1R=\begin{pmatrix}\sum_i l(z_i) X_i E&-g^2E/v\\0&-v\sum_i m(z_i) X_i E\end{pmatrix}.
$$
Also $A_0=RM_0F+N$ with $N A_0=N A_1=NR=FN=0$. Indeed $N$ is the outer product $(g/v)(0,0,0,1-av,gX)^t(-EX,E,0,0,0)$. Thus for any internally allowed word $w$,
$$
F A(w)R=M(w).
$$
Here $A(w), M(w)$ are ordered products and the empty product is identity. To see the formula, split each zero, annihilate each remainder on its right, then sandwich each isolated one. No trace cyclicity or root equations have entered.

## 2. Iteration without the Bethe equations

For an input on $r+1$ sites define a map to $r$ sites by
$$
\mathcal C_r(v)={}_0\langle 0|\left((T_{r+1})_{02}-(g/v)(T_{r+1})_{03}\right).
$$
The bra selects an empty physical output at site 0 and discards that site. Relabel the rest starting at 0. I claim
$$
\boxed{\mathcal C_r(v)\Psi_{r+1}(\mathbf z)
=g^2 Z\prod_i l(z_i)\ \Psi_r(-v,\mathbf z).}
$$
Indeed, with auxiliary unit columns $e_i$,
$$
A_0(e_2-(g/v)e_3)=R_{\cdot,1}(-vE),\qquad e_0^t=F_{0,\cdot}.
$$
The amplitude for output $y$ reduces to $\omega(M(y)_{01}(-vE))$. The final $E$ supplies $Z$. In the upper triangular product exactly one occupied site uses the upper right entry. If its position is $j$ it contributes $-g^2/v$, with $(-v)^j$ from earlier sites. Each original root gives $l(z_i)$ and, if earlier than $j$, the extra factor $S(-v,z_i)$ from $m/l$. This is precisely the insertion of the first label $-v$ in the plane-wave sum. Multiplying by $-vZ$ proves the formula. Forbidden adjacent outputs already vanish. This proof needs no cyclic permutation through a boundary.

Consequently insert roots from last to first, dividing by the displayed scalar at each step. Equivalently the normalized creators on ordered root lists obey scalar exchange: interchanging two neighboring labels $x,y$ in the final list multiplies the swapped vector by $S(x,y)$ to give the original one, directly from the inversion factors. The intermediate states are open and may violate the **cyclic** exclusion. Projecting at every step is not part of the construction.

## 3. Periodic transfer action before imposing equations

Let $L\ge4$ and
$$
\beta_i=z_i^{-L}\prod_{j\ne i} S(z_j,z_i),\qquad
\sigma(X_i)=\beta_iX_i,\quad \sigma(E)=E.
$$
For homogeneous products of total $E$-degree $L$, with $U$ of $E$-degree $k$, normal ordering gives
$$
\omega(VU)=Z^k\omega(\sigma(U)V).
$$
For $U=X_i$ the factor from moving it to the left is exactly $\beta_i$. For $U=E$ use the defining value of $\omega$. The general rule follows by successive moves. This is the off-shell replacement for the on-shell cyclic lemma.

Take an allowed cyclic output $y$. Split it in increasing site order as $u\,w\,h$ where $k=|u|=1+y_1$ and $|h|=y_{L-1}$. Both end bits of $w$ are zero and $w$ is nonempty. Define a two-by-two matrix depending just on the short exterior words
$$
D(u,h)=\sigma(F A(u))\,A(h)R-\sigma(M(u))\, M(h).
$$
With $\Lambda=\prod_i l(z_i)+(-v)^L\prod_i m(z_i)$ the exact action is
$$
\boxed{\langle y|(t_L(v)-\Lambda)\Pi\Psi_L(\mathbf z)\rangle
=Z^k\sum_{i,j=0}^1\omega\left(D(u,h)_{ji} M(w)_{ij}\right).}
$$

**Proof.** In the five-dimensional trace the middle product $A(w)$ can be replaced by $R M(w)F$ inside $A(h) A(w) A(u)$. Every split zero has a site to its right since $k\ge1$, so the exceptional nilpotent at physical site 0 is never discarded. Apply the twisted rule to the rightmost factor $F A(u)$ entry by entry. The resulting two-dimensional contraction has coefficient $\sigma(F A(u)) A(h)R$. On the other hand the trace of $M(h) M(w) M(u)$ under $\omega$ is exactly $\Lambda\Psi_L(\mathbf z;y)$ by triangularity. Applying the same twisted rule to $M(u)$ and subtracting gives the formula. The cyclic input projection in the first trace is automatic by the input blocks.

**Closure on generated vectors.** This contraction does not require a new many-body eigenproblem. Normalize each entry $D_{ji}$ into terms $c_I X_I E^{k+|h|}$ with $X_I$ descending. The active auxiliary rows of $F$ carry degrees $0,1$ minus the auxiliary occupation number, and columns of $R$ carry the auxiliary occupation number minus $0,1$ respectively. Conservation of auxiliary plus physical occupation thus gives degree $|I|=\#1(u h)+j-i$ for $D_{ji}$ (row $j$, column $i$). The same follows for the reduced matrices. In a cyclic output $u,h$ together contain at most two ones. Thus at most three labels actually suffice.

Write $J$ for the complementary ordered sublist, $r=|w|$. Replace each such term inside $\omega$ by
$$
c_I\prod_{t\in I}z_t^{L-1}
\prod_{\substack{t\in I,\ s\notin I\\t<s}}S(z_t,z_s)
\quad\text{times}\quad
\begin{cases}
\prod_{z\in J}l(z)\,\Psi_r(J;w)&ij=00,\\
(-v)^r\prod_{z\in J}m(z)\,\Psi_r(J;w)&ij=11,\\
-(g^2/v)\prod_{z\in J}l(z)\,\Psi_r(-v,J;w)&ij=01,\\
0&ij=10 .
\end{cases}
$$
The prefactor follows by moving all $E$'s through the complementary labels and ordering the two disjoint sets, using $\omega(X_n\cdots X_1 E^L)=Z^{L-1}$. The upper right case is the same insertion as in Section 2. Thus the formula uses only vectors made by the creators with fixed exterior bits attached and the middle end zeros selected. The choices of exterior bits are disjoint since the split rule uses $y_1$ and $y_{L-1}$.

Finally $D$ vanishes for $\beta_i=1$ for every $i$: then $F A(u) A(h)R=M(u)M(h)$ because the joined word across the seam has no adjacent ones. Hence its coefficients, viewed as polynomials in the twists, lie in the ideal generated by $\beta_i-1$. Canceling the twists yields the sufficient Bethe equations
$$
z_i^L=\prod_{j\ne i} S(z_j,z_i)
$$
and the eigenvalue $\Lambda$ for every nonzero projected state. Necessity for singular or degenerate vectors and completeness are not claimed.

## 4. Checks and scope

[check.py](check.py) uses exact modular arithmetic and no packages. It forms the physical monodromy directly on basis states and independently evaluates the normal-ordered boundary formula on every allowed output of the displayed cases. This includes five input roots, a nontrivial two-root on-shell case and direct tests of open creation. [Output](check_output.txt) is a check on signs, order and normalization. The proof is algebraic. The unrestricted interacting problem, fixed-length exchange and general other medium-range models remain open here.

## Reproduction

Run `python -B -I -X utf8 check.py` from this directory with Python 3.14 and assertions enabled. Only the standard library is required. Compare with the [saved output](check_output.txt). See the [work log](log.md) for the checks and their scope.
