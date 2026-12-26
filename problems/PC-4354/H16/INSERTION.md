# Site insertion below $U/t=12$

This is the local input for [the charge-gap proof](PROOF.md). Use $t=1$, $11.996\le u\le12$, $\bar a=0.078549266$ and $D_i=(n_i-1)^2/2$. All terminating decimals are rational. Write $E_s(R)$ for the minimum of $H_R$ at $|R|+s$ particles, where $|s|\le |R|$. Both constructions start with a normalized minimizer $\phi$ on $R$. Number conservation gives the full eigenvector equation $H_R\phi=E_s(R)\phi$.

We use the geometry and two-site contractions of [Bai, Lemmas 3–5](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md#L89-L227), abbreviated B. No assumption about the spin or the sign of neighboring charge differences is needed.

The two-site commutator estimate in Section 2 adapts [Damböck's second-moment argument, Section 1](https://github.com/JD-AI-Research-Labs/physics-commons-pc90655/blob/d1b2eda96c280640807e757ff547e9f38ccacd8a/proof.md) to Bai's auxiliary operators and takes the bound jointly over the two neighbor sets.

## 1. A new site with all four neighbors present

Let $x\notin R$ and $N=N_R(x)$ have size four. The required estimate is
$$
E_s(R)-E_s(R\cup\{x\})\ge \rho,\qquad
\rho=4\bar a+(12-u)/2 .
\tag{S}
$$
For each spin define
$$
b_\tau=\sum_{j\in N}c_{j\tau},\quad
w_k=|\{j\in N:j\sim k\}| \ (k\in R),\quad
z=\sqrt{\sum_{k\in R} w_k^2}.
$$
The weights vanish on $N$ and $z^2\le20$ by B, Lemma 3. In detail the four axial sites two steps from $x$ have weight at most one and the four diagonal sites at most two. For $z>0$ set $a_\tau=z^{-1}\sum_{k\in R}w_k c_{k\tau}$. This is one normalized spatial orbital orthogonal to the four neighbors, with two spin modes. If $z=0$ add an uncoupled auxiliary orbital in the vacuum.

Define
$$
\begin{aligned}
V&=\sum_\tau(c^\dagger_{x\tau}b_\tau+b^\dagger_\tau c_{x\tau}),&
J&=\sum_\tau(b^\dagger_\tau a_\tau+a^\dagger_\tau b_\tau),\\
H_{\rm loc}&=u\sum_{j\in N}D_j-\frac z4 J,&
Y&=I+0.079V+0.0062(V^2-4I).
\end{aligned}
$$
Here $V$ denotes a hopping operator only in this section. The factor $1/4$ follows from $\{b_\tau,b_\tau^\dagger\}=4$. Indeed
$$
[-T_R,b_\tau]=\sum_{k\in R}w_k c_{k\tau}=za_\tau=[-zJ/4,b_\tau].
$$
The number terms on $R\setminus N$ commute with $b_\tau$. Thus $H_R-H_{\rm loc}$ commutes with $b_\tau$ and its adjoint, and also with the operators at $x$ since it is even. In particular it commutes with $Y$.

Place one electron of spin $\sigma$ at $x$, giving $\phi_\sigma=c_{x\sigma}^\dagger\phi$, and take the trial vector $Y\phi_\sigma$. It has the correct $|R|+s+1$ particles. Since $Y=(4876I+395V+31V^2)/5000$ has positive leading coefficient and discriminant $395^2-4\cdot31\cdot4876=-448599<0$ in the numerator, neither trial vector vanishes. Let $\mathcal P_x(A)=\frac12\sum_{\sigma}\langle\sigma|A|\sigma\rangle_x$ denote a partial matrix element in the two singly occupied states, with the modes at $x$ ordered last. With $E=E_s(R)$ the spin average of the shifted energy numerators is
$$
\begin{aligned}
&\frac12\sum_\sigma \langle Y\phi_\sigma,(H_{R\cup\{x\}}-E+\rho)Y\phi_\sigma\rangle
=\langle\phi,M(u,z)\phi\rangle,\\
&M(u,z)=\mathcal P_x\left(
Y(H_{\rm loc}+uD_x-V+\rho I)Y-\tfrac12\{Y^2,H_{\rm loc}\}
\right).
\end{aligned}
$$
To verify the identity replace $E$ by the symmetrized action of $H_R$ on the bra and ket. The part $H_R-H_{\rm loc}$ then cancels by commutation. The order of the modes in the partial matrix element produces at most a common sign on each fixed-number input, which cancels in the expectation. Projection onto the same state at $x$ leaves only words with an even number of operators at $x$, so any parity string from intervening spectator modes cancels. The matrix $M$ acts on just five spatial orbitals and is tensored with the identity on all remaining modes.

**Exact sign test.** The matrix is affine in $u,z$. Changing the sign of $z$ is conjugation by $(-1)^{n_a}$ with $n_a=\sum_\tau a_\tau^\dagger a_\tau$. Thus it suffices to show $-M>0$ for $z=\sqrt{20}$ at $u=11.996,12$. Convex combinations cover the full rectangle including the physical range of $z$.

[check_site.py](check_site.py) uses occupation bits $0,\ldots,4$ for spin up and $5,\ldots,9$ for spin down, with the collective orbital at bits $4,9$ and the new site at $10,11$. A hop changes both endpoint bits if they differ and picks up $(-1)$ to the number of occupied modes strictly between them. Write $K=10^9$ and $P=5000Y$. With $H=K H_{\rm loc}$ and $G=K(H_{\rm loc}+uD_x-V+\rho I)$ the code computes the sum of the two singly occupied diagonal blocks of
$$
-2PGP+HP^2+P^2H .
$$
This is $-4K\cdot5000^2 M$. To clear the square root, take the congruence by the positive diagonal $(\sqrt{20})^{n_a}$. Only a term involving $J$ changes the collective occupation, by exactly one, and it occurs at most once. Consequently a matrix element with occupancies $i,j$ is obtained by substituting $z=1$ in the operator expression and multiplying by $20^{\max(i,j)}$. This gives integers.

The verifier checks symmetry and the separate spin counts on the remaining ten modes. Each endpoint has 36 blocks of maximum dimension 100 with total dimension 1024. The symmetric Bareiss recursion checks the exact divisions and positivity of every leading principal minor. By Sylvester's criterion $-M>0$. At least one spin trial therefore has energy below $E-\rho$, proving (S).

## 2. Insert a neighboring pair

Let $x,y\notin R$ be adjacent. Write $N_x,N_y$ for their neighbor sets in $R$, with $a=|N_x|$, $b=|N_y|$ and $0\le b\le a\le3$ after relabeling, $d=a+b$ and $r$ the number of edges between those sets. They are disjoint and $0\le r\le\min(2,b)$. We claim
$$
E_s(R)-E_s(R\cup\{x,y\})\ge G,\qquad G=\bar a(d+1)+0.155 .
\tag{D}
$$

**A collective bound.** Fix a spin $\tau$, a new site with $m$ neighbors in $R$, and let $b_0=\sum_{j\in N}c_{j\tau}$, $q_0=\sum_{k\in R\setminus N}\gamma_k c_{k\tau}$ with real coefficients. Put $Z=[H_R,b_0]+q_0$. With $w_k$ defined for this site as in Section 1, the CAR give
$$
Z=\tfrac u2\sum_{j\in N}(1-2n_{j\bar\tau})c_{j\tau}
+\sum_{k\in R\setminus N}(w_k+\gamma_k)c_{k\tau}.
$$
All the opposite-spin number operators commute with the displayed spin-$\tau$ modes and the squared onsite signs are one. Therefore, writing $E=E_s(R)$,
$$
\begin{aligned}
&\langle b_0\phi,(H_R-E)b_0\phi\rangle+
\langle b_0^\dagger\phi,(H_R-E)b_0^\dagger\phi\rangle+
\langle b_0^\dagger q_0+q_0^\dagger b_0\rangle_\phi\\
&=\operatorname{Re}\langle b_0^\dagger Z-b_0 Z^\dagger\rangle_\phi\\
&\le\sqrt{\langle\{b_0,b_0^\dagger\}\rangle_\phi\,\langle\{Z,Z^\dagger\}\rangle_\phi}
=\sqrt{m\left(mu^2/4+\sum_{k\in R\setminus N}(w_k+\gamma_k)^2\right)}.
\end{aligned}
$$
Here $\{b_0,q_0^\dagger\}=0$ and the inequality is Cauchy–Schwarz on $(b_0\phi,b_0^\dagger\phi)$ and $(Z\phi,-Z^\dagger\phi)$. It uses no positivity of $H_R-E$ outside charge $s$.

**Trial and contraction.** Use the normalized singlet and symmetric doublon-holon states $|S\rangle,|D\rangle$ of B, Lemma 5(2), with the signs fixed by $T_{xy}|S\rangle=2|D\rangle$. Set $g=\cos\theta\,|S\rangle+\sin\theta\,|D\rangle$ and $\chi=\cos\varphi\,|S\rangle+\sin\varphi\,|D\rangle$. If $V_\partial$ is the sum of hopping operators from the two new sites to $R$, take
$$
|g,\phi\rangle+\alpha V_\partial|\chi,\phi\rangle .
$$
Both terms have $|R|+2+s$ particles and the first term has two particles on the pair, whereas the second has one or three. The norm squared is at least one.

Let $b_{p\tau}$ sum annihilators over $N_p$, $p=x,y$. Set $S_2=\sin(2\varphi)$ and
$$
X=2\sin(\theta+\varphi)/\alpha+1-(u/2+G)S_2 .
$$
Expanding the numerator for $H_{R\cup\{x,y\}}-E+G$ as in [B, Lemma 5(2)](https://github.com/wwwbxy123/physics-commons-solutions/blob/a3376d31fcf539d5010167232508d6ebc1b2d8d1/pc-90655/PROOF.md#L185-L222) gives $B+\alpha^2\mathcal E$, where
$$
\begin{aligned}
B={}&u\sin^2\theta-2\sin(2\theta)+G-2\alpha d\cos(\theta-\varphi)
+\alpha^2[(u/2+G-S_2)d-2S_2r],\\
\mathcal E={}&\tfrac12\sum_{p,\tau}\big(
\langle b_{p\tau}\phi,(H_R-E)b_{p\tau}\phi\rangle+
\langle b_{p\tau}^\dagger\phi,(H_R-E)b_{p\tau}^\dagger\phi\rangle\big)\\
&+X\sum_\tau\langle b_{x\tau}^\dagger b_{y\tau}+b_{y\tau}^\dagger b_{x\tau}\rangle_\phi.
\end{aligned}
$$
For the cross term involving $H_R-E$ the identity used here is
$$
\langle b_{x\tau}(H_R-E)b_{y\tau}^\dagger-b_{y\tau}^\dagger(H_R-E)b_{x\tau}\rangle_\phi
=\langle\{b_{x\tau},[H_R,b_{y\tau}^\dagger]\}\rangle_\phi=-r .
$$
The onsite term vanishes by disjointness and the hopping term counts the edges. The first equality only uses the eigenvalue equation on both sides. The other contractions factor even operators on the pair and the environment and are independent of $s$.

For $b>0$ use the auxiliary forms $q_x=(2Xa/d)b_{y\tau}$ and $q_y=(2Xb/d)b_{x\tau}$ in the collective bound. For $b=0$ take both zero. The added terms sum to the required cross expectation after the factor $1/2$. The sum of the two squared coefficient norms is bounded by
$$
T=W_a+W_b+4rX+4abX^2/d,\qquad (W_0,W_1,W_2,W_3)=(0,3,8,13)
$$
with last term zero if $d=0$. Indeed the norms of the uncorrected two-step coefficients are bounded in square by B, Lemma 3, and their sums on the opposite neighbor sets are each exactly $r$. Cauchy–Schwarz over the two sites now bounds the numerator above by
$$
B+\alpha^2\sqrt{d(du^2/4+T)} .
$$

**Exact endpoint test.** Take
$$
\tan(\theta/2)=67657/10^6,\quad
\tan(\varphi/2)=-32508/10^6,\quad
\alpha=69412/10^6 .
$$
All trigonometric factors are rational. For $b>0$,
$$
T=W_a+W_b-r^2d/(ab)+\tfrac{4ab}d\left(X+\tfrac{rd}{2ab}\right)^2 .
$$
The constant outside the square is nonnegative for every allowed triple, as checked in [check_dimer.py](check_dimer.py). The radical is a Euclidean norm of an affine vector in $u$, also when $b=0$. Since $B$ is affine, the total bound is convex. At both $11.996$ and $12$ the verifier checks $B<0$ and $B^2>\alpha^4d(du^2/4+T)$ for all 19 triples, including $d=0$. This proves (D) throughout the interval.

## 3. Reassembling a deleted set

Take a maximum matching of a deleted set $W$ and restore its pairs first, using (D). Each contributes $\bar a$ times its newly restored edges plus $0.155\ge0.151+(12-u)$. The unmatched sites are independent by maximality. Each consequently has **all four neighbors present** when inserted with (S). The number of restored edges is $4|W|-e(W)$, with $e(W)$ the induced edge count. The sector $s$ is feasible throughout if $|s|\le|\Lambda\setminus W|$. Summing yields
$$
E_s(\Lambda\setminus W)-E_s(\Lambda)
\ \ge\ \bar a(4|W|-e(W))+0.151\,\nu(W)+\tfrac12(12-u)|W|.
$$
The last term cancels the full onsite deficit on the marked path, irrespective of its length. Since $c(12)$ is the positive root of $48c^2+149c-12=0$, the integer check at $\bar a$ gives $\bar a>c(12)$. This supplies the lower-coupling case of the vacancy estimate in [the proof](PROOF.md).
