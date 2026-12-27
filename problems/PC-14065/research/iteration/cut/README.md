# A three-spin approximation to the total current in the XXX chain

[Translation fibers](../../yangian/README.md) · [Spin Schur complement](../../push/infrared.md) · [Lanczos masses](../../advance/lanczos/README.md) · [Exact arithmetic check](check.py)

Use the exchange-one XXX chain, $S=\sigma/2$, and normalized infinite-temperature trace. Write $L_k=[H,\cdot]$ in the momentum fiber $k$ with words anchored at their first occupied site. The two norms used below are the zero-momentum fiber norm $\|\cdot\|_0$ and the ordinary tracial norm $\|\cdot\|_2$. In a fiber, one representative of each translated Pauli word is an orthonormal basis vector. Put
$$
 D=iL_0,\qquad J_r=(S_0\times S_r)^z,\quad j=J_1,\qquad
 m_{\rm tot}(s)=(j,s^2(s^2+L_0^2)^{-1}j)_0.
$$

The following bounds come from an explicit approximation of $j$ by derivatives of local three-spin densities.
$$
 \limsup_{s\downarrow 0} \log(1/s)\,m_{\rm tot}(s)\le \frac14 ,
 \qquad
 \limsup_{T\to\infty}\frac{\sqrt{\log T}}T R_J(1/T)\le 1 ,
 \qquad
 \liminf_{x\to\infty}\frac{\mathcal M(x)}{x\log x}\ge\frac14 .             \tag{1}
$$
Here $R_J$ and $\mathcal M$ refer to the **single physical bond**. In particular the zero-frequency atom of the total-current spectrum vanishes and $V(T)=O(T/\sqrt{\log T})$ for the weak-step transfer. The bounds apply at zero background field. They do not determine the superdiffusive exponent or the coefficient $A$.

## 1. An exact identity in the zero-momentum fiber

Choose real $f_n$ supported on $2\le n\le R$ with $f_2=1$, and put $\delta_m=f_m-f_{m+1}$ for $m\ge2$. Consider the finite density
$$
 A_R=\sum_{n=2}^R f_n\sum_{a=1}^{n-1}
 \big[(S_0\cdot S_a) S_n^z-S_0^z(S_a\cdot S_n)\big].
$$
The identity is
$$
 \|A_R\|_0^2=\frac1{16}\sum_{n=2}^R(n-1)f_n^2,\qquad
 \|j+2D A_R\|_0^2=\frac1{16}\sum_{m=2}^R(4m-1)\delta_m^2 .               \tag{2}
$$

The tensor of each triple in spin units is
$T_{abc}=\delta_{ab}\delta_{cz}-\delta_{az}\delta_{bc}$ with squared Euclidean norm $4$. Distinct site patterns are orthogonal, and a product of $q$ spins on distinct sites has squared tracial $L^2$ norm $4^{-q}$. This proves the first equality. The commutator only yields two- and four-site products. On a bond with both sites occupied, the spin-half identity gives
$$
 i[S_i\cdot S_{i+1},S_i^a S_{i+1}^b]
 =\frac14\sum_c\varepsilon_{abc}(S_i^c-S_{i+1}^c).
$$
For $a=1$ in the **site sum** of $A_R$, the left pair gives $(J_n-J_{n-1})/4$ after translating the two-spin words to their anchored representatives. The right pair for $a=n-1$ gives the same expression. At $n=2$ both bonds contribute. Hence
$$
 (D A_R)_{\text{two sites}}=\frac12\sum_{n=2}^R f_n(J_n-J_{n-1})
 =-\frac12j+\frac12\sum_{m=2}^R\delta_m J_m .
$$
The two-site contribution to the squared residual is $\sum_m\delta_m^2/8$.

For a bond with only one site occupied use $i[H,S_i]=J_{i-1}^{\rm vec}-J_i^{\rm vec}$ with $J_i^{\rm vec}=S_i\times S_{i+1}$. Each adjacent pair in a resulting ordered quadruple has two possible parent triples, obtained by deleting either member of the pair. These parents have opposite signs and the same expanded tensor. If the pair consists of the two inner sites their spans agree and cancel. If the leftmost pair is adjacent and the final span is $n$, the coefficient is $f_{n-1}-f_n=\delta_{n-1}$. For an adjacent rightmost pair it is $-\delta_{n-1}$. The two expanded tensors, before the relative minus sign, are
$$
 U_{abcd}=\sum_x\varepsilon_{xab}T_{xcd},\qquad
 W_{abcd}=\sum_x T_{abx}\varepsilon_{xcd}.
$$
They obey $\sum U^2=\sum W^2=8$ and $\sum UW=-2$. Indeed $U_{abcd}=\varepsilon_{cab}\delta_{dz}-\varepsilon_{zab}\delta_{cd}$ and $W_{abcd}=\delta_{ab}\varepsilon_{zcd}-\delta_{az}\varepsilon_{bcd}$. Each end is adjacent in $n-2$ patterns of span $n\ge3$, and both are adjacent in exactly one. Thus the squared four-site residual at span $n=m+1$ is
$$
 4\cdot 4^{-4}\big[16(n-2)+4\big]\delta_m^2
 =\frac{4m-3}{16}\delta_m^2 .
$$
Adding the two-site term proves (2), including the last possible span $R+1$.

## 2. A logarithmic bound and the absence of a zero-frequency atom

Since $\sum_{m=2}^R\delta_m=1$, weighted Cauchy–Schwarz minimizes (2) at
$$
 h_R=\sum_{m=2}^R\frac{16}{4m-1}=4\log R+O(1),\qquad
 \delta_m=\frac{16}{(4m-1)h_R},\qquad f_n=\sum_{m=n}^R\delta_m .
$$
For this choice
$$
 \|j+2D A_R\|_0=h_R^{-1/2},\qquad \|A_R\|_0=O(R/\log R).
$$
For the second estimate use $f_n\le C(1+\log(R/n))/\log R$ and sum over the dyadic ranges of $n/R$. Projecting onto the kernel of $L_0$ kills $D A_R$ exactly. Taking $R\to\infty$ shows $\mathbf 1_{\{0\}}(L_0)j=0$.

For the quantitative estimate, write $n_0=S_0^z$, $\chi=1/4$, $Q=1-|n_0\rangle\langle n_0|/\chi$, $G_k=Q L_kQ$ on the orthogonal complement. Both $A_R$ and $j$ are in this complement. Use the same anchored coefficients at all momenta. The fiber bound $\|L_k-L_0\|\le 3|k|$ follows by counting the terms moving the leftmost site, as in the linked fiber proof. In particular $G_k$ is self-adjoint there since the couplings to $n_0$ are bounded and of finite rank. Define
$$
 p(k,s)=(j,s^2(s^2+G_k^2)^{-1}j)_k .
$$
Using $\|s(s^2+G_k^2)^{-1/2}\|\le1$ and $\|sG_k(s^2+G_k^2)^{-1/2}\|\le s$ yields
$$
 \sqrt{p(k,s)}
 \le \|j+2iG_k A_R\|_k+2s\|A_R\|_k
 \le h_R^{-1/2}+(6|k|+2s)\|A_R\|_0 .                             \tag{3}
$$
At $k=0$, $n_0$ is conserved and $p(0,s)=m_{\rm tot}(s)$. Set $u=\log(1/s)$ and $R=\lfloor1/(su^2)\rfloor$ for small $s$. Uniformly for $|k|\le su^2$ the second term is $O(1/u)$ and $h_R\sim4u$. This gives $p(k,s)\le (1+o(1))/(4u)$, proving the first part of (1).

## 3. Passage to the cut and to the two Lanczos ratios

Let $d_k=2\sin(k/2)$ and $m_k(s)=(j,s^2(s^2+L_k^2)^{-1}j)_k$ for the full generator. The [spin Schur complement](../../push/infrared.md) gives
$$
 m_k(s)=\frac{p(k,s)}{1+d_k^2p(k,s)/(\chi s^2)}.
$$
Indeed, multiplication of each Pauli word by $(-1)^{\#\text{ occupied sites}}$ anticommutes with $L_k$ and $G_k$ on their respective domains, and fixes $j$. Consequently the $j$ matrix element of $(s-iG_k)^{-1}$ is $p(k,s)/s$, and the corresponding full matrix element is $m_k(s)/s$. Eliminating $n_0/\sqrt\chi$ from $s-iL_k$ adds $d_k^2|j\rangle\langle j|/(s\chi)$ to $s-iG_k$ by continuity. The scalar inversion formula gives the displayed identity.

The right side is increasing in $p$. The bond weight $m(s)=\int m_k(s)\,dk/(2\pi)$ receives $O(s/u^2)$ from $|k|>su^2$ by $m_k(s)\le\chi s^2/d_k^2$. For the remaining momenta substitute the uniform bound $p_+=(1+o(1))/(4u)$ from (3), then enlarge the integration domain. The elementary full-torus integral gives
$$
 m(s)\le\frac{p_+}{\sqrt{1+4p_+/(\chi s^2)}}+O(s/u^2)
 \le (1+o(1))\frac{s}{8\sqrt u}.
$$
As $\|j\|_2^2=1/8$, $R_J(s)=8m(s)/s^2$. The transfer $V(T)=\|\int_0^T U_vj\,dv\|_2^2$ satisfies $V(T)\le R_J(1/T)$ by comparison of the two spectral multipliers. These give the second assertion of (1) and the transfer bound.

Finally let $b_j$ denote the **ordinary tracial** Lanczos coefficients starting at the normalized bond current. With $w_i=\prod_{k=1}^i b_{2k-1}^2/b_{2k}^2$, $x_n=\sum_{i<n}1/(b_{2i+1}^2w_i)$, and $\mathcal M(x)=\sum_{x_i\le x}w_i$, the [linear trial estimate](../../advance/lanczos/README.md) implies
$$
 \mathcal M(x)\ge T^2\left(\frac1{R_J(1/T)}-\frac1x\right).
$$
Take $T=x\sqrt{\log x}/2$ so $\log T\sim\log x$. The right side is at least $(1/4-o(1))x\log x$. This holds on the entire curve and by left limits at each jump. Consequently both cumulative masses $\sum_{i<n}w_i$ and $\sum_{i\le n}w_i$ have lower limit at least $1/4$ after division by $x_n\log x_n$.

Run `python -I -B check.py` to check (2) at seven cutoffs by direct rational Pauli multiplication. The program forms all derivatives before translating and combining the output words. The proof for arbitrary $R$ is independent of these finite tests.
