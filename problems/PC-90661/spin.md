# Spin endpoint. An elementary nonvanishing and regularity argument

Use $N\ge5$, $M=\lfloor N/2\rfloor$, $\eta=(-1)^N$. The [spin interpolation](oddxxz.md) produces real centered roots at XXX for the ground energy. Here we prove the three extra properties needed in the [Hubbard continuation](finite.md), for both parities. Only elementary spin Bethe algebra is needed. In particular a completeness hypothesis, a norm determinant and a genericity assumption on the homogeneous chain are unnecessary.

## 1. Conventions and the off-shell identity

Write $\lambda_a=x_a/2$. On $N$ spin-half sites put
$$
 \begin{pmatrix}A(z)&B(z)\\ C(z)&D(z)\end{pmatrix}_0
 =\prod_{j=N,\ldots,1}((z-i/2)I+iP_{0j}),\qquad
 \tau_\eta(z)=A(z)+\eta D(z)
$$
where the subscript denotes the auxiliary spin, $P$ swaps spins, and $|0\rangle$ is all up. Use $a(z)=(z+i/2)^N$, $d(z)=(z-i/2)^N$, $f(v,w)=1+i/(v-w)$. For a list $\Lambda$ of distinct real rapidities let $v=\prod_{\lambda\in\Lambda}B(\lambda)|0\rangle$ and $v_j$ omit its $j$th factor. The $B$ operators commute. The [diagonal-twist action, Theorem 3.1](https://arxiv.org/pdf/1804.00597#page=6), in polynomial normalization with $c=i$, gives
$$
\begin{aligned}
 \tau_\eta(z)v&=T(z)v+
 B(z)\sum_j\frac{i}{\lambda_j-z}\,
 E_j v_j,\\
 E_j&=-a(\lambda_j)\prod_{b\ne j}f(\lambda_b,\lambda_j)
 +\eta d(\lambda_j)\prod_{b\ne j}f(\lambda_j,\lambda_b),\\
 T(z)p(z)&=a(z)p(z-i)+\eta d(z)p(z+i),\qquad
 p(z)=\prod_j(z-\lambda_j).
\end{aligned}\tag{S1}
$$
The identity is linear in the two diagonal twist entries, so the $A$ action alone follows by setting the second entry to zero. For $M$ roots, $E_j=0$ is equivalent to the exponentiated spin equation at $t=0$ of (F1) with centered labels: $(x+i)/(x-i)=-e^{-i\theta_1(x)}$, and the two-root ratio uses $\theta_2$. Conversely we use the particular logarithmic labels supplied by the interpolation. The $E_j$ are locally nonsingular row multiples of the logarithmic residuals to first order. At a solution $T$ is polynomial.

## 2. Nonvanishing at arbitrary distinct real roots

Suppose $v=0$ for a list of length $m$ with $1\le m\le M$, not necessarily on shell. Apply (S1) with only the $A$ entry. Then
$$
 B(z)\sum_j\frac{c_j}{z-\lambda_j}v_j=0,\qquad
 c_j=i a(\lambda_j)\prod_{b\ne j} f(\lambda_b,\lambda_j)\ne0 .
$$
On the space with $m-1$ down spins $B(z)$ is injective for generic $z$: its leading coefficient is $i S^-_{\rm tot}$ at degree $N-1$, injective because the input weight $N/2-(m-1)$ is strictly positive. This last assertion follows also from $\|S^-\psi\|^2-\|S^+\psi\|^2=2\langle S^z\rangle_\psi$. A maximal minor therefore has nonzero leading term. The rational vector after $B(z)$ must be identically zero. Residues force all $v_j=0$. Iteration contradicts nonvanishing of the vacuum.

For clarity, at down-spin positions $y_1<\cdots<y_m$, the component of $v$ divided by $\prod_j(\lambda_j+i/2)^N$ is
$$
 \sum_{\pi}\prod_{b<c} f(\lambda_{\pi_c},\lambda_{\pi_b})
 \prod_b\frac{i}{\lambda_{\pi_b}+i/2}
 \left(\frac{\lambda_{\pi_b}-i/2}{\lambda_{\pi_b}+i/2}\right)^{y_b-1}.
 \tag{S2}
$$
This is the homogeneous version of the nested spin amplitude in [Göhmann and Korepin, (5)–(7)](https://arxiv.org/pdf/cond-mat/9908114#page=4). One verification is to split off the last site. In the all-up last-site component each $B(z)$ contributes its factor $z+i/2$ times the shorter-chain $B$. For a down last site, assign $\lambda_j$ to it. Its coefficient on the shorter-chain vector omitting $j$ is
$i(\lambda_j-i/2)^{N-1}\prod_{b\ne j}(\lambda_b+i/2) f(\lambda_j,\lambda_b)$.
Indeed multiply the product by one new $B(z)$ on the left. On the old down component the multiplier from the last site is $z-i/2$. On the old up component the down output comes from $iD_{\rm shorter}(z)$. In its action (S1) the direct term assigns $z$ to the last site and each exchange term updates the multiplier for an old assignment $j$ to
$(z-i/2)+i(\lambda_j+i/2)/(\lambda_j-z)=(z+i/2)f(\lambda_j,z)$.
This proves the recursion and (S2) by induction.

## 3. Uniqueness of the ground roots and regularity

The transfer matrices at different $z$ commute by the rational exchange relation, since the two identical twists commute with the auxiliary swap. The operator
$$
 \frac{i}{2}\tau_\eta'(i/2)\tau_\eta(i/2)^{-1}-\frac N2 I
$$
is precisely the twisted spin Hamiltonian of [the interpolation](oddxxz.md) at XXX. Indeed at $i/2$ the product gives $i^N$ times a cyclic shift with diagonal twist. Differentiating omits one swap. Multiplication by the inverse shift gives the adjacent swap divided by $i$ and conjugates the seam swap by the twist on one leg. Since $P=2\mathbf S_j\cdot\mathbf S_{j+1}+1/2$, the stated normalization follows. On (S1) eigenvectors the energy is $-2\sum_a(1+x_a^2)^{-1}$ by taking the logarithmic derivative at $i/2$, where $T(i/2)\ne0$.

The twisted ground vector is simple in this sector by the sign argument in the interpolation. Consequently any two ordered solutions with the ground energy yield the same $T$. Two polynomial solutions $p,q$ of (S1) for this $T$ of degree at most $M$ are proportional. In fact their discrete Wronskian $W(z)=p(z)q(z-i)-q(z)p(z-i)$ obeys
$$
 \eta d(z)W(z+i)=a(z)W(z).
$$
For $\eta=-1$ the leading terms rule out nonzero $W$. For $\eta=1$ comparison at the next power forces degree $N$, whereas $\deg W<2M\le N$. Thus $W=0$ and the rational quotient is periodic and constant. This proves uniqueness for ordered ground roots and hence their symmetry by reflection.

Finally let a variation lie in the kernel of the spin Jacobian. Then all $\delta E_j=0$ and differentiating (S1) gives
$$
 (\tau_\eta(z)-T(z))\delta v=(\delta T(z))v .
$$
Projection onto the simple ground space forces $\delta T=0$ since $\tau_\eta$ commutes with the Hermitian spin Hamiltonian and preserves this weight. The equation holds for generic $z$, sufficient for the rational identity. Now $\delta p$ satisfies the same linear difference equation as $p$, with degree below $M$, hence vanishes by the Wronskian argument. Simple roots force every variation to be zero. This proves the required spin Jacobian is invertible.
