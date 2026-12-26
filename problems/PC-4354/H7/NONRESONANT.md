# H7. Nonresonant shells with a summable bound

This supplement addresses Case 2 of Section H in [the weak-coupling proof](WEAK.md). [Part I of the quadratic estimate](QUADRATIC.md) supplies the resonant estimate and the spectral projection used below. Part II there records explicit constants for all the estimates in this note.

## 1. Setting and objective

Use the notation of the preceding note. The free sea fills the negative energies of $\xi=\epsilon-\mu_0$, with a fixed regular $\mu_0\in(-4,0)$. Let $\nu_0$ be its finite-volume density per spin. The $a_i$ below are excitation annihilators, so that they are physical annihilators above the sea and physical creators in the sea. The free excitation vacuum is the filled sea. Let
$$
e=V^{-1}\sum_{i,\sigma}\|a_{i\sigma}\phi\|^2 .
$$
For the near-ground-state packet, $\limsup e=O(U)$ by splitting at energy $U$, using $p_U=O(U)$ and $\limsup h_L=O(U^2)$. We may use the spectral projection of Part I.1 throughout here, calling this normalized projected vector $\phi$. The projection changes expectations of uniformly bounded operators by $o(1)$, and only the already established window inequality (D1) needs to be used afterwards. Constants below are independent of the window and of $U,t$ in their stated ranges. Take $V\to\infty$ at fixed positive $U$ and fixed shell size $t$ **before** summing the resulting bounds. All shell estimates below are for upper limits. We suppress vanishing finite-volume errors. There are only finitely many shells at each fixed $U$.

Write $S_t=\{p:|\xi(p)|\le t\}$. A field is a freely weighted Fourier restriction of a single physical spin and creation type to a subset of $S_t$ on one side of the sea. In site coordinates its coefficient matrix is a convolution $L(x-z)$ with Fourier multiplier bounded by one and supported on $S_t$ or $-S_t=S_t$. Then $\|L\|\le1$, $\sum_z|L(z)|^2\le p_{t,L}$, $\|L\|_\infty\le p_{t,L}$, and the fermion field at one site has norm at most $\sqrt{p_{t,L}}$. For an excitation annihilation field $A$, Parseval gives $V^{-1}\sum_x\|A_x\phi\|^2\le e$.

Let $D=V^{-1/2}\sum_x e^{ik\cdot x} D_x$ where $D_x$ is a product of three such fields, normally ordered with respect to the excitation vacuum. Two fields with the same excitation type have mutually orthogonal subspaces in the application. Define
$$
M=\mathcal D-\nu_0\widehat N,\qquad
\mathcal D=\sum_x n_{x\uparrow}n_{x\downarrow}.
$$
In the application $O=c_j^\dagger D$ conserves total particle number. Our estimates are
$$
\|D\phi\|+\|D^\dagger\phi\|+
\|[M,D]\phi\|+\|[M,D^\dagger]\phi\|
\ \le\ C\left(t^{7/6}+\sqrt{tU}\right).
\tag{1}
$$
Here and below the upper limit of the whole left side is intended. The estimate applies uniformly to the damped fields in the Laplace representation after their scalar exponential prefactors have been taken out. We first give a geometric bound, then handle the commutator by using independent copies of the fields.

## 2. Triple shell geometry

For any choice of signs the uniform bound
$$
\limsup_{L\to\infty}\sup_k
 V^{-2}\#\{p,r\in S_t\mid k\pm p\pm r\in S_t\}
\le C t^{7/3}
\tag{2}
$$
holds for $0<t\le8$. For small fixed $t$, choose a maximizing subsequence with $k$ converging. The grid probability measures of $(p,r)$ converge weakly to Haar measure. Including $k$ as a third coordinate converging to its limit allows the closed-set upper bound for the three shell constraints. Thus it suffices to prove the continuum estimate. When $t$ is bounded away from zero one may increase $C$ and use the bound one.

In a small fixed neighborhood of the free Fermi curve the velocity is bounded above and below by positive constants. So is the absolute curvature of every level curve, since its numerator up to constants is
$$
\cos p_1\sin^2 p_2+\cos p_2\sin^2 p_1
=(\cos p_1+\cos p_2)(1-\cos p_1\cos p_2)>0 .
$$
By the implicit function theorem and compactness, a fixed finite collection of charts with bounded lengths and derivatives suffices for the nearby levels. By the coarea formula the two level parameters for $p,r$ cost $O(t^2)$. For fixed levels write $p=p(u),r=r(v)$ in arc length. For each $u$, the length of $v$ with $|\det(p'(u),r'(v))|\le b$ is $O(b)$ by the curvature bounds, since the tangent angle changes monotonically on each chart at a rate bounded above and below in modulus. Otherwise, at every allowed point at least one partial derivative of $\epsilon(k\pm p(u)\pm r(v))$ has magnitude $\ge c b$ by the lower velocity bound and the determinant condition. The second derivatives are uniformly bounded. Cover the parameter rectangles by $O(b^{-2})$ squares of side $c'b$, with $c'$ sufficiently small. In each square containing such a point, one fixed partial derivative has magnitude $\ge cb/2$ with fixed sign throughout. The area in the shell in that square is $O(b\cdot t/b)=O(t)$. Take $b=t^{1/3}$ to obtain $O(t^2(b+t/b^2))$ as claimed.

In particular, suppose three scalar kernels on pairs of sites are Fourier multipliers in $[0,1]$ supported in $S_t$. The double sum of their entrywise product, times $e^{ik\cdot(x-y)}$, divided by $V$, is bounded by (2), also if any kernels are transposed. This follows by summing each Fourier expansion and using momentum conservation. The same absolute upper bound applies to complex multipliers of modulus at most one.

## 3. Three independent fields

Here is a useful bound that does not require differentiating an operator norm. Let $A,B$ be linear excitation annihilation fields in two distinct copies of the electron algebra, and let
$$
W_x=\sum_z L(x-z)d_z
$$
in a third copy, with $d_z$ a local odd operator of norm at most one, either a physical creation or annihilation operator or one of those multiplied by $n_{z,\bar\sigma}-\nu_0$. Include any global sign in $d_z$. These three copies obey the joint CAR, including anticommutation between odd operators in different copies. Their joint state $\Phi$ can be entangled. Assume each copy has excitation density $O(U)$ in the indicated upper-limit sense.

Write $K_A(x,y)=\{A_x,A_y^\dagger\}$ and define $K_B$ likewise. Both are positive contractions with Fourier multipliers as in Section 2. The operator matrix
$$
R_{xy}=\{W_x,W_y^\dagger\}
=\sum_z L(x-z)\overline{L(y-z)}\{d_z,d_z^\dagger\}
$$
satisfies $0\le R\le K_W\otimes I$, $K_W=LL^\dagger$. The same holds with both matrices transposed in **site indices** because the formula is a sum of rank-one scalar kernels times positive operators bounded by one. In particular $\|W_x\|^2\le p_{t,L}$. The entries of $R$ commute with the first two copies. For the next calculation absorb $e^{ikx}$ into $W_x$, which merely conjugates $R,K_W$ by site phases. The phase shift is included in (2).

For $P_x=A_xB_x$ or $P_x=A_x^\dagger B_x$, put $Q=V^{-1/2}\sum_x W_xP_x$. We claim
$$
\max(\|Q\Phi\|^2,\|Q^\dagger\Phi\|^2)\le C(tU+t^{7/3}).
\tag{3}
$$
The anticommutator is
$$
\{Q,Q^\dagger\}=
V^{-1}\sum_{x,y}\left[P_y^\dagger R_{xy}P_x+
 W_x[P_x,P_y^\dagger]W_y^\dagger\right].
$$
The first term costs at most $V^{-1}\sum_x\|P_x\Phi\|^2\le p_{t,L}e_B=O(tU)$ using the transpose bound for $R$ and $e_B=V^{-1}\sum_x\|B_x\Phi\|^2$. For $P=AB$ the bracket is
$$
K_A(x,y)K_B(x,y)-K_A(x,y)B_y^\dagger B_x-K_B(x,y)A_y^\dagger A_x.
$$
For $P=A^\dagger B$ it is
$$
K_B(x,y)A_x^\dagger A_y-K_A(y,x)B_y^\dagger B_x .
$$
For the scalar vacuum term, **take the expectation first**. The scalar site matrix $(\langle W_x W_y^\dagger\rangle)_{xy}$ is bounded above by $(\langle R_{xy}\rangle)_{xy}\le K_W$ since the difference in the first comparison is the transpose of the scalar Gram matrix of $W_x\Phi$. We need no positivity under partial transposition of an arbitrary operator matrix. Pair this scalar inequality with the positive transposed Schur product of $K_A,K_B$ in the sum. The result is $O(t^{7/3})$ by (2). For the positive $A_x^\dagger A_y$ term use the Gram bound on $A_x W_x^\dagger\Phi$, which costs $O(tU)$ because $A$ anticommutes with $W^\dagger$.

For a reversed term of the form $-K(x,y)B_y^\dagger B_x$ with $K$ a positive contraction, move the $B$ fields to the two outer sides. The resulting signed factor between them is
$$
-W_xW_y^\dagger=W_y^\dagger W_x-R_{xy}.
$$
The $-R$ contribution is nonpositive by Schur product positivity with $K^T$ and site transpose of $R$. The remaining term has a Gram bound on $W_x B_x\Phi$, again $O(tU)$. The argument with $A$ and $B$ interchanged is identical. This proves (3). The reversal of site indices here matters.

## 4. Compression to the physical fields

Start with the original state $\phi$ and two auxiliary copies in the free sea. Rotate the three families of physical electron modes by a fixed real orthogonal matrix with first column $(1,1,1)^T/\sqrt3$, equal for all momenta and both spins. Each of the rotated copies has excitation density $e/3$ in this state. The same real transformation rotates the excitation operators. For any normally ordered word of degree $d$ in the rotated excitation fields, compression to the auxiliary vacuum yields $3^{-d/2}$ times the word in the original fields with all copy labels erased. Indeed every term containing an auxiliary operator has zero vacuum expectation because all auxiliary creators stand to the left of all auxiliary annihilators. External fermionic signs are the ordinary CAR signs and the all-original term has positive coefficient. In formulas, let $J$ adjoin the two free seas, with the physical modes ordered first. If the colons denote normal ordering in the excitation vacuum and $\widetilde F$ denotes a rotated field, then
$$
J^\dagger {:}\widetilde F_1\cdots\widetilde F_d{:} J
=3^{-d/2}{:}F_1\cdots F_d{:}.
$$
In particular $\|{:}F_1\cdots F_d{:}\,\phi\|$ is at most $3^{d/2}$ times the lifted norm on $J\phi$. Linearity allows the sum over sites and all fields of the same degree before the norm is taken. The copies may be correlated. No factorization of their state is used.

Consequently any normally ordered cubic in (1) is covered by (3) after assigning its three factors to distinct copies, taking an adjoint if necessary to leave at most one creator. One may move $W$ between the other factors **in the disjoint copies** with only an overall sign. For commutator terms replacing one factor by $[M,C_x]$, the replacement has the form $W_x$ above with a centered cubic $d_z$. Its three excitation factors are already normally ordered after expanding the down- or up-spin density about the finite sea. In fact the only internal contraction is the mean occupation of the opposite spin, exactly $\nu_0$. The normally ordered degree-five term with the remaining two linear fields external to the cubic is thus covered by (3) after multiplying the norm bound by $3^{5/2}$. This uses the same compression argument, reordering external creators to the left and external annihilators to the right. The case with two external creators follows by taking the adjoint. Compression is a bound on vectors and on the adjoint vectors since it is orthogonal projection after adjoining the auxiliary vacuum.

There can also be contractions **between** the replacement and the two physical fields. Their treatment is essential. By taking adjoints at the outset, it suffices to inspect $D_x=ABC$ and $D_x=A^\dagger BC$ with $A,B,C$ excitation annihilators. With $W$ denoting a commutator replacement, in $ABC$ only $A W C$ and $A B W$ need rearranging. Their expansions are
$$
 A W C=-W A C+\{A,W\}C,\qquad
 A B W=W A B-\{A,W\}B+\{B,W\}A+[A,\{B,W\}].
$$
For $A^\dagger BC$ only $A^\dagger B W=A^\dagger\{B,W\}-A^\dagger W B$ needs a rearrangement. The term $A^\dagger\{B,W\}$ can be handled by taking its adjoint. The cubic correction terms are treated below. The final double contraction in $ABW$ is linear, with a coefficient kernel that is the pointwise product of the three convolution kernels. Its normalized Fourier sum at $k$ is a single mode operator times a coefficient bounded by (2), since each commutation at site $z$ introduces one kernel from $x$ to $z$. For fixed physical spin and creation type, the first anticommutator can hit at most one of the three local factors of the replacement, since their pairs of spin and creation type are all distinct. The second contraction likewise hits at most one remaining field. The scalar centering term cannot survive both contractions. Hence there is at most one such linear term with unit sign. This is $O(t^{7/3})$ in norm.

## 5. Corrections involving a local quadratic

The remaining products have the form
$$
Z=V^{-1/2}\sum_{x,z}e^{ik\cdot x} L_1(x-z)L_2(x-z) J_z C_x .
$$
Here $C$ is a linear excitation annihilator and $J_z$ is a bounded onsite even quadratic centered in the free sea. Indeed, commuting a physical linear field through the cubic $d_z$ gives a signed centered density, a spin flip, a pair field or zero, by the onsite CAR. Complex conjugation or transposition of a kernel preserves all support and norm bounds. Setting $C'_z=\sum_x e^{ik\cdot x}L_1(x-z)L_2(x-z) C_x$, its coefficient matrix has norm at most $p_{t,L}$ by the $\ell^1$ bound on the product, and its output is supported on a momentum translate of $S_t$. Hence for a scalar orthogonal projection $P$ onto this translate, of rank at most $Vp_{t,L}$,
$$
K_{C'}\le p_{t,L}^2 P,\qquad
\sup_z\|C'_z\|^2\le p_{t,L}^3,\qquad
V^{-1}\sum_z\|C'_z\phi\|^2\le p_{t,L}^2 e .
$$
The second estimate uses the constant diagonal of $P$.

Separate $J$ and $C'$ into two independent rotated copies as in Section 4, compressing a normally ordered cubic. There is no cross contraction since $C'$ annihilates excitations on the right. With copies separated,
$$
\{Z,Z^\dagger\}=V^{-1}\sum_{z,w}
\left[J_z K_{C'}(z,w) J_w^\dagger+
 (C'_w)^\dagger[J_w^\dagger,J_z] C'_z\right].
$$
The second term only occurs at $w=z$ and costs $O(t^2U)$. For the first term use the following estimate for any centered onsite quadratic $J$ and scalar orthogonal projection $P$ of rank at most $Vp_{t,L}$,
$$
V^{-1}\sum_{z,w} P(z,w)
\langle J_z J_w^\dagger\rangle_\Phi\le C(p_{t,L}+e).
\tag{4}
$$
For a scalar Gram matrix $G_{zw}=\langle J_z J_w^\dagger\rangle$ the sum in (4) before division by $V$ is $\operatorname{tr}(P^{\mathsf T}G)$. The transpose of a scalar orthogonal projection is again an orthogonal projection with the same rank. To prove (4), normal order $J_w^\dagger$ in excitation fields. Terms containing a rightmost annihilator cost $O(e)$ by contraction of $P$ on the site-indexed vector and Parseval. For a pair of creators, separate the two annihilation fields of its adjoint, $A,B$, each obtained by restriction to a side of the free sea. They can be taken mutually orthogonal by splitting into spin and sea labels. The Gram matrix of $A_w^\dagger B_w^\dagger\Phi$ equals the vacuum Gram matrix plus the Gram matrix for the pair annihilators with indices reversed, minus two positive Schur products of one-field occupation matrices and scalar kernels. This follows from the $AB$ bracket in Section 3. The vacuum term is a positive contraction since it is the Schur product of two positive contractions with diagonal at most one. Its trace against the projection costs at most $\operatorname{rank}P$. The reversed Gram matrix costs at most its trace, bounded by $Ve$. The sum of a fixed number of terms is handled by Cauchy applied after the projection. This proves (4) without assuming translation invariance of $\Phi$.

It follows that $\|Z\Phi\|^2+\|Z^\dagger\Phi\|^2\le C t^2(t+U)$ in the copied system. Compression gives the same order in the physical system. Together with (2) and (3) this proves (1), including all normal-order corrections.

## 6. Summation for the nonresonant shells

For Section H, Case 2, use $[M,O]=[M,c_j^\dagger]D+c_j^\dagger[M,D]$. The first commutator on the right has norm bounded by one by the onsite CAR. Combining (1) with the Laplace damping factor $e^{-st/8}$ from that section gives
$$
\limsup_L\|[\mathcal D,Y]\phi\|\le C(t^{1/6}+\sqrt{U/t}),
$$
since $[M,Y]=[\mathcal D,Y]$ by number conservation of $Y$. To justify passage through the integral, write $O_s=e^{-s\eta T}Oe^{s\eta T}$. It preserves particle number and has doublon bandwidth at most four. Section H gives the uniform integrable bound $\|[M,O_s]\|\le20\sqrt3\,p_{t,L}e^{-st/8}$ at fixed $t,U$. The vector bound (1) is uniform in the normalized damped weights. Apply the reverse Fatou inequality to the integrand norms using that majorant, or first integrate the finite-volume bounds with their common scalar exponential. Near stationarity as in Section F then gives
$$
\limsup_L|\langle c_j^\dagger D\rangle_\phi|
\le C U(t^{1/6}+\sqrt{U/t}).
$$
The dyadic sum over $8\ge t\ge 8w$ with $w=K U$ is $O(U)$ since both series are geometric, the first controlled by the upper endpoint and the second by the lower one. There are a bounded number of products per layer. The near-sea residual has norm $O(U)$. Together with the summable resonant bound of Part I of the quadratic estimate this gives $\limsup_L\sup_{j\in W}|\langle c_j^\dagger d_j\rangle_\phi|\le C U$ with a constant uniform as $U\downarrow0$. Substituting in (D1) and sending $\alpha$ and the window fraction successively to zero at fixed $U$ gives $\limsup_L D_q(L)\le C' U^2$ for every sequence $1\le q=o(V)$. Part II of [QUADRATIC.md](QUADRATIC.md) supplies a conservative explicit coefficient.
