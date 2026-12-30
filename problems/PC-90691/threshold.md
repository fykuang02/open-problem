# Excluding the threshold atom

Use [Spectral inputs](spectrum.md) and [Radial operators](radial.md) with the assumptions of the [statement](README.md). Recall $\lambda=\Delta+2$, $p=2\Delta$, $\psi=\partial_1\partial_2|z\rangle|_{z=0}$, $G_0=\{1,\rho_3,\rho_{12},\rho_3\rho_{12}\}$ and $V=\ker(D-\lambda)\cap\mathcal H_-^{--}$. We prove $V=\mathbb R\psi$.

## 1. Compression to the threshold

Let $\mathcal P$ be the cone of nonnegative finite linear combinations of products of folded smears $u_i(f)$ of total charge odd under spin flip, $\rho_1$ and $\rho_2$, multiplied by a bounded nonnegative Lipschitz function of finitely many $\widetilde R$. All tests have compact support in the open quadrant $Q$ inside the unit ball. The tilde overlaps are invariant under the three charge operations. Write $P_V$ for the orthogonal projection onto $V$ and
$$
 \mathcal K=\overline{\{P_V[A]:A\in\mathcal P\}}\subset V .
$$
This is a convex cone invariant under $G_0$ because the two generators map the folded variables to the same family with no minus signs and transport the filters. Its linear span is dense in $V$. In fact, with filter one, nonnegative smears approximate the folded point vectors with distinct orbits. Their span is dense in the charge sector by applying the charge projection after inverting the four-by-four transform for a generic tuple, as in Bai (5.11)–(5.13).

For $A,B\in\mathcal P$, $0<t\le1$, [Radial (1)](radial.md) gives $\langle [A],t^D[B]\rangle\ge0$ since inversion and inward dilations preserve the nonnegative test class. On this charge sector $t^{-\lambda}t^D$ converges strongly to $P_V$ by the spectral theorem, even with accumulation at $\lambda$. It follows that any two vectors in $\mathcal K$ have nonnegative inner product. The group average $P_G x$ of $x\in\mathcal K$ lies in the cone, and retaining the diagonal terms gives $\|P_G x\|^2\ge\|x\|^2/4$. By [Spectral (3)](spectrum.md) there is a choice of sign $e_0=\pm\psi/\|\psi\|$ in the cone for which
$$
 P_G x=\langle x,e_0\rangle e_0,\qquad
 \langle x,e_0\rangle\ge\tfrac12\|x\|\quad(x\in\mathcal K).
 \tag{1}
$$

Use $Z=Z(f)$ for the test $f$ of [Fourfold §3](fourfold.md) and let $\theta$ be real. Put
$$
 F=\frac{1}{|G_0|}\sum_{g\in G_0}
             U_g\frac{1+\sin(\theta Z)}2,\qquad
 M=4^\lambda P_V L_F|_V .
$$
The annular operator is bounded by [Radial (4)](radial.md). Both $M$ and $I_V-M=4^\lambda P_V L_{1-F}|_V$ carry $\mathcal K$ into itself. Indeed for $A\in\mathcal P$, the vector $P_V L_F t^{-\lambda}t^D[A]$ belongs to the cone because its representative before projection is the folded product dilated by $t/4$ times the additional positive filter rescaled by $1/2$, with a positive scalar factor. Take the strong limit and then close the cone. The same argument applies to $1-F$.

Here is a useful argument avoiding finite multiplicity or compactness of a base of extreme rays. The operator $M$ commutes with $P_G$, so $P_G M=a P_G$ on $V$ for $a=\langle M e_0,e_0\rangle\in[0,1]$. For $x\in\mathcal K$ and $n\ge1$ put
$$
 x_k=\binom nk M^k(I_V-M)^{n-k}x,\qquad 0\le k\le n .
$$
All $x_k$ belong to the cone, $\sum x_k=x$, and $\sum(k/n)x_k=Mx$ by polynomial identities. By (1) each norm is at most $2\langle x,e_0\rangle$ times the corresponding binomial probability with parameter $a$. Thus
$$
 \|(M-aI_V)x\|
 \le 2\langle x,e_0\rangle\sqrt{a(1-a)/n}.
$$
Let $n$ tend to infinity, then use density of the span. This proves $M=aI_V$, even without a self-adjointness condition on $M$. It adapts the cone argument of [Goel, Lemma 2.4](https://hexagonmath.org/pdf/2612.07009v1#page=8) and [Bai Theorem 6.1, Step 3](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md).

## 2. Rotation by $\pi/4$

Let $g_*$ be rotation about $e_3$ through $\pi/4$. The test $f$ is $G_0$-invariant and changes sign under $g_*$, and $R=\rho_1\rho_2$ commutes with these transformations. Thus the average defining $F$ is unnecessary and $U_{g_*} Z=-Z$. If $u\in V$ is any unit vector fixed by $U_{g_*}$, its diagonal element of $L_{\sin(\theta Z)}$ vanishes by rotation covariance. Scalarity on $V$ after compression, using $L_1=4^{-D}$, forces
$$
 \langle\psi,L_{\sin(\theta Z)}\psi\rangle=0
 \qquad(\theta\in\mathbb R).                                  \tag{2}
$$
This avoids differentiating phase coefficients of a hypothetical unknown vector. Only the known one-spin derivative $\psi$ will be differentiated against the phase.

## 3. Recovering the linear response

Use $H_R,J_R$ as in [Fourfold §1](fourfold.md).
Choose a signed smooth $g$ supported in a small ball strictly inside the punctured unit ball for which
$$
 \int g(z)P(z)\,dz=\partial_{12}P(0)
 \quad\text{for all polynomials of degree at most }13.
$$
To construct it invert the moment Gram matrix of monomials through degree 13 against a smooth bump positive on a ball, then multiply the resulting polynomial by that bump. Set $X_t=t^{-\Delta-2}\mathcal S_t\Phi(g)$ for $0<t<1$. Taylor expansion in the radial Hilbert space gives
$$
 [X_t]=t^{-2}\int g(z)|tz\rangle\,dz
       =\psi+O(t^{12}),\qquad \|X_t\|_4=O(t^{-\lambda}).
 \tag{3}
$$
The first estimate uses the one-spin Gram kernel and the moment rule. The second follows from invariance of the field law.

For $0<\theta<1$ replacing $\psi$ by $[X_t]$ in $\theta^{-1}\langle\psi,L_{\sin(\theta Z)}\psi\rangle$ costs at most $Ct^{12}/\theta$ by (4) of Radial. For the resulting expression use the representative formula
$$
 \langle [X_t],L_F[X_t]\rangle
 =\mathbb E[(I\mathcal S_{1/2}X_t) F (\mathcal S_{1/2}X_t)] .
$$
Here (3) of Radial is rescaled by 2 in the real diagonal pairing. The substitution $F=\sin(\theta Z)/\theta\mapsto Z$ costs at most $C\theta t^{-2\lambda}$. To justify this, $|\sin y-y|\le 2|y|^2$ and $\|Z\|_4$ is finite. For the latter use ordinary spatial mollification of the four mirror pairs in the fourth moment. In each Wick matching the variables of the four pairs have degree two after collapsing each pair to one volume coordinate. Edges within a pair cost a bounded factor since opposite sides are separated. The remaining graph is a disjoint union of cycles, including doubled edges. On each edge the shifted two-point function has uniformly bounded Hilbert–Schmidt norm on the compact volume sets since $2p<3$. The integral of the cycle is bounded by the product of those norms by repeated Cauchy–Schwarz, uniformly in fixed mollifier shifts. Integrate the shifts and pass to the $L^2$ limit using Fatou. Hölder and (3) prove the stated cost.

Choose $t=\theta^{1/8}$. Both errors tend to zero since $2\lambda<11/2$. The ordinary expectation after substitution equals
$$
 2^{-p}t^{-4}\int f(x)\iint g(z)g(w)
                          H_R(tz/2,tw/2,x)\,dz\,dw\,dx .
$$
All insertions are separated for small $t$. Taylor expansion and the moment rule give the limit $4^{-\lambda}\int f(x)J_R(x)\,dx$. By [Fourfold (4)](fourfold.md) this is strictly negative, contradicting (2). Consequently **there is no nonzero vector in $V$ fixed by rotation by $\pi/4$**.

## 4. Classification at the threshold

Only spins 0, 1, 2 can occur in $V$ by the angular floors in [Spectral §1](spectrum.md). At spin 0 the signs $--$ occur only on pseudoscalars. At spin 1 they occur only on the third component in the axial representation $v\mapsto(\det g)gv$. All these vectors are fixed by the rotation just considered, hence absent.

Spin 2 of spatial parity $-$ at $\lambda$ is absent even before imposing the two signs. To see this apply $K_i$ to smoothed multiplets of this type and project onto $\lambda-1=\Delta+1<2$. The output has parity $+$ and spins $1,2,3$. Spins $2,3$ have larger floors. Odd internal spin-1 axial vectors have floor $\lambda$ since their third components lie in the two-reflection $--$ sector, with other components obtained by rotation. Thus all three $K_i$ projections vanish. Since $\lambda<3$, the divergence inequality recalled in Spectral kills the original projection too. This passes to the closure by density. Finally spin 2 of parity $+$ yields just $\mathbb R\psi$ in $V$ by [Spectral (3)](spectrum.md). This proves the [theorem](README.md) in the non-Wick case.
