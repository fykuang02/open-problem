# Explicit commutator bounds

Use the conventions of the [main note](README.md). Take $4\mid L$, $L\ge8$ and any grid momentum $q$. Write $B=B_q$, $X=(B+B^\dagger)/2$, $K=H-\nu\mathcal N$, $J=i[K,X]$. We prove

$$
 \|[B,B^\dagger]\|\le 1/(2V),\quad
 V\|[X,[K,X]]\|\le C_\nu=\frac{813}{200}+\frac{\sqrt{1+(4-\nu)^2}}2,
 \qquad V\|[J,[K,J]]\|\le D_\nu=3072(10+|4-\nu|)^3. \tag{4}
$$

The Fourier reduction and three-orbital change of basis follow [our H14 calculation](../H14/SPECTRUM.md). Here the interaction strength and the nested commutator are different. In particular, terms changing particle number by four must be retained.

## One-body term

Up to a scalar, $K$ is the sum of the hopping plus $(4-\nu)\mathcal N$ and $2\sum_x P_x$, with parity $P_x=(1-2n_{x\uparrow})(1-2n_{x\downarrow})$. Set $\varepsilon_l=-2(\cos l_1+\cos l_2)$, $t=-q-l$ and $d_l=\cos l_1-\cos l_2$. With $c_x=V^{-1/2}\sum_l e^{ilx}c_l$, fermionic reordering gives
$$
 B=V^{-1}\sum_l f_l c_{l\uparrow}c_{t\downarrow},\qquad f_l=(d_l+d_t)/(2\sqrt2).
$$
Different $l$ use disjoint spin orbitals. For a pair annihilator $A_l=c_{l\uparrow}c_{t\downarrow}$ one has $[A_l,A_l^\dagger]=1-n_{l\uparrow}-n_{t\downarrow}$ of norm one. Let $S_j$ be the grid average of $f_l^2(\varepsilon_l+\varepsilon_t)^j$, $a=\cos^2(q_1/2)$, $b=\cos^2(q_2/2)$. The two shifted cosines have independent grid averages with moments $0,1/2,0,3/8$ through degree four by discrete Fourier orthogonality. Consequently

$$
 S_0=(a+b)/4,\quad S_1=0,\quad S_2=3(a^2+b^2)-4ab,\qquad
 \overline{f^4}=3(a^2+b^2+4ab)/32.
$$
Here $S_0\le1/2$, $S_0 S_2\le1$ by homogeneity, since at $(1,z)$ the deficit $4(1-S_0S_2)$ is $(1-z)(3z^2+2z+1)$. This proves the first bound of (4). For the one-body part of the second bound, each pair contributes $f_l^2(\varepsilon_l+\varepsilon_t+8-2\nu)[A_l,A_l^\dagger]/(2V^2)$ before multiplication by $V$. Cauchy-Schwarz bounds the scaled norm by $\sqrt{S_0(S_2+4(4-\nu)^2 S_0)}/2\le\sqrt{1+(4-\nu)^2}/2$.

## Interaction and a six-mode certificate

Write $VB=\sum_{ij}U_{ij}c_{i\uparrow}c_{j\downarrow}$. The symmetric matrix $U$ joins opposite sublattices. By the Fourier representation, $UU^\dagger$ is diagonal in a plane-wave basis with eigenvalues $f_l^2$. Its first two powers have constant diagonal $S_0,\overline{f^4}$ respectively. At site $x$ keep the $x$ mode and use the normalized row of $U$ as the first annihilation mode $u$ on the other sublattice, separately for each spin. If the row vanishes there is nothing to bound. Under $c'=Sc$ the coefficient becomes $\overline S U S^\dagger$ and hence remains symmetric. The row of $u$ has a real $x$ entry $r=\sqrt{S_0}$ and its remaining part can be made one nonnegative entry $s$ by rotating the original sublattice off $x$. Call this third mode $v$. The squared norm of the $x$ row of the transformed $UU^\dagger$ is $r^2(r^2+s^2)$, from the single entry in the $x$ row of the transformed $U$. Thus
$$
 r^2\le1/2,\qquad r^2s^2=\overline{f^4}-S_0^2=(a^2+b^2+8ab)/32\le 5/16 .
$$

Let $A=F+F^\dagger$, $T=G+G^\dagger$ with $F=x_\uparrow u_\downarrow+u_\uparrow x_\downarrow$ and $G=u_\uparrow v_\downarrow+v_\uparrow u_\downarrow$. Then $2VX=rA+sT+$ terms with neither $x$ nor $u$. They commute with $P_x A$. Since $P_x$ anticommutes with $A$ and commutes with $T$,
$$
 V^2[X,[2P_x,X]]=P_x(-2r^2A^2+rs[T,A]).
$$
The norm is convex separately in the two coefficients. It is even in the second by conjugating with parity at $v$, and even in the first by also taking an overall minus sign. Thus the corner $r^2=1/2$, $rs=\sqrt5/4$ bounds the entire rectangle.

For $M=P_x(-4 A^2+\sqrt5[T,A])$, [verify.py](verify.py) uses the six occupation bits in order $x,u,v$, up before down, to check the annihilating polynomial
$$
 z(z^2-1)(z^2-16)(z^2-25)
 [(z^2-69)^2-144z^2]
 [(z^3-84z)^2-(12z^2-240)^2].
$$
The matrix is Hermitian. The polynomial has no real root with $|z|\ge813/50$, since after the shift $z=y+813/50$ each displayed factor has strictly positive coefficients, and roots come in opposite pairs. This certifies $\|M\|/4<813/200$. Summation over sites proves the second part of (4).

## Higher derivative

For an expansion in even local terms, let mass be the sum of term norms and incidence the largest sum at one site. The commutator of two expansions of sizes $s_A,s_B$ (maximum numbers of sites per term) has size at most $s_A+s_B-1$, mass at most $2s_A$ times the mass of $A$ times the incidence of $B$, and incidence at most $2(s_A+s_B)$ times the two incidences multiplied. These follow by summing over intersecting supports.

Both $B$ and $X$ have size 2, mass at most 1 and incidence at most $2/V$. Indeed the normalized bond singlet has norm one by its action on the bond occupation spaces, and each undirected bond has coefficient at most $1/(2V)$ in magnitude. For $K$ use the recentered site terms $2P_x+(4-\nu)(n_x-1)$, ignoring constants. The incidence is at most $h=10+|4-\nu|$. Thus $J$ has size 3, mass at most $4h$ and incidence at most $16h/V$. The commutator $[K,J]$ has size 4 and mass at most $24h^2$. One last commutation with $J$ gives $8\cdot24\cdot16 h^3/V$, as required.
