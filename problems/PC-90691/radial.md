# Bounded insertions from individual spheres

Work under (C) and (L) of the [statement](README.md). We write $B_r=\{|x|<r\}$, $Q=\{x_1,x_2>0\}$, and $\mathcal A=\{1/2<|x|<2\}$. The claim to prove is that the characteristic function of a smeared mirror overlap in $\mathcal A$ gives a contraction from the radial Hilbert space into itself. The time-zero multiplication argument is elementary. The issue is that the unsmoothed overlap need not exist on a single sphere.

## 1. Field and radial quotient

For a real continuous compactly supported test $f$ put
$\Phi_k(f)=r_k^{-3}b_k\sum_x f(x/r_k)\sigma_x$.
All joint moments converge to the integrals of $S_n$ against the tests. Indeed on compact sets the rescaled lattice kernel $b_k^2 G$ has bounded normalized square sums, with uniform small-distance integrability by (L) and separated-point convergence. Cauchy–Schwarz gives the corresponding first-power estimates. In any Wick pairing, a near collision of paired endpoints costs a small first-power sum. If they are not paired, sum out their two partners first and the restricted volume tends to zero. Away from all collisions use ordinary uniform convergence. Wick domination is the current pairing bound recalled in [Spectral inputs](spectrum.md).

These moments give a real linear random field $\Phi$ in the sense of random variables modulo almost-sure equality. In detail the finite-dimensional laws are tight, higher moments give uniform integrability, and every limiting linear combination obeys
$$
 \mathbb E\,\Phi(f)^{2m}\le(2m-1)!!\left(c\iint
            |f(x)f(y)||x-y|^{-p}\,dx\,dy\right)^m .
$$
Hence it has exponential moments of every order. Moment determinacy and consistency give the field by the extension theorem, with linearity in $L^2$ from second moments. Polynomials in tests from an open set are dense in $L^2$ of its field sigma algebra. Indeed the Taylor sums for exponentials of linear combinations converge in $L^2$ by this bound, and characters determine finite measures. We use completed sigma algebras. Tests for radial operations have compact support away from zero.

Write $I,\mathcal S_b,U_g$ for the measure-preserving transformations of fields induced in distribution by
$$
 \Phi(x)\mapsto |x|^{-p}\Phi(\iota x),\qquad
 \Phi(x)\mapsto b^\Delta \Phi(bx),\qquad \Phi(x)\mapsto\Phi(gx).
$$
These expressions are shorthand for change of variables on smears. Here $b>0$ and $g\in O(3)$. The laws are invariant by (C), so these operations extend to isometries acting on functions of the field by the same substitutions, respecting products and bounded functional calculus. In particular $I\mathcal S_b=\mathcal S_{1/b}I$. We also use the internal spin flip.

For $X$ measurable in the punctured unit ball and in $L^2$, let $[X]$ be its radial vector. For polynomials in smears this is the integrated point vector. Its inner products are
$$
 \langle [X],[Y]\rangle=\mathbb E[\overline X\, IY],
 \qquad \|[X]\|\le \|X\|_{L^2}.
$$
The assertion for polynomial smears follows by integration of the point kernel. Coincident labels form a null set, and integrability for the vector integrals follows by Wick bounds on compact sets separated from their inversions. Completion extends the map to all such $X$. The range is dense by approximation of separate points. Also $[\mathcal S_b X]=b^D[X]$ for $0<b\le1$. We complexify only where phases are used. These constructions need no identification of the quotient with a subspace of a sphere sigma algebra.

## 2. Volume overlaps and filtered positivity

For the reflections $\rho_i$ write $R=\rho_1\rho_2$. For a smooth real test $\varphi$ compactly supported in $x_1>0$, put
$$
 R_1(\varphi)=\int \varphi(x)\Phi(x)\Phi(Rx)\,dx,
 \qquad
 R_{1,k}(\varphi)=r_k^{-3}b_k^2\sum_x \varphi(x/r_k)
                        \sigma_x\sigma_{R x}.
$$
Define the continuum integral as an $L^2$ limit, mollifying both spins at scale $\varepsilon$ by smooth probability densities supported in $\varepsilon$ balls. For $\varphi$ supported in $Q$ put
$$
 \widetilde R(\varphi)=R_1(\varphi)+R_1(\varphi\circ\rho_2).
$$
For a test $f$ invariant under $\rho_1,\rho_2$ supported away from their fixed planes, write
$$
 Z(f)=\int f(x)\Phi(x)\Phi(Rx)\,dx=2\widetilde R(f|_Q).
$$
The restriction is extended by zero outside $Q$. The integral is linear in the test. It also makes sense for tests away from the third axis, without the invariances, by a partition into open half-spaces interchanged with their opposites by $R$. Only the symmetric tests displayed above are used as filters.

Here are the integration details. Opposite-half-space points in the mollification are uniformly apart. For two mirror pairs at $x,y$ the Wick majorant of their four-point function is bounded by a constant and a constant times the sum of the two same-side distances to the power $-2p$, by $2ab\le a^2+b^2$. The integral on $|x-y|\le\delta$ is $O(\delta^{3-2p})$ uniformly for smoothing radii at most $\delta/4$, by translating $y$ for each pair of shifts. Off the diagonal use uniform convergence. Thus all cross second moments converge to the same integral and the limit exists. The discrete second moments have the same limit by (L). For mixed moments with two separated smears the same argument uses first powers of the two-point kernel, or the square bound. This includes one lattice overlap and two lattice smears. In particular for each fixed mollification the continuum inner products and the limiting lattice inner products against its finite Riemann sums agree. Taking the limits of those sums and then the mollification gives convergence in distribution jointly with any finite list of smears, by approximation with errors tending to zero in $L^2$. All bounds work for any compact support in the stated half-space.

The overlap belongs to the sigma algebra of every open set containing both supports. It transforms with the product of the two usual conformal factors under dilation, inversion and coordinate symmetries that transport $R$. For example if a rotation $g$ about the third axis carries such a test into another such test, $U_g Z(f)=Z(f\circ g^{-1})$ by change of variables in the full integral. Also
$$
 IR_1(\varphi)=R_1(|\,\cdot\,|^{2p-6}\varphi\circ\iota),
 \qquad
 \mathcal S_b R_1(\varphi)=R_1(b^{p-3}\varphi(\cdot/b)).
$$
For inversion, compare the transformed and ordinary mollifications by their mixed second moments. The transformed centers are the inverted points and the shifts are $O(\varepsilon)$. Each change of variables is uniformly bi-Lipschitz on the compact support, so the same near-diagonal bound applies by changing variables for one point. The limiting kernel has the displayed factors by substitution.

Let $u_i(f)$ for $i=0,1,2,3$ be the rows of
$$
 \frac12\begin{pmatrix}
 1&1&1&1\\
 1&1&-1&-1\\
 1&-1&1&-1\\
 -1&1&1&-1
 \end{pmatrix}
$$
applied to $\Phi(f),\Phi(f\circ\rho_2),\Phi(f\circ\rho_1),\Phi(f\circ\rho_1\rho_2)$ with $f\ge0$ smooth supported in $Q$. For any product $W$ of such variables and any bounded nonnegative Lipschitz function $H$ of finitely many $\widetilde R$,
$$
 \mathbb E[W H]\ge0 .                                           \tag{1}
$$
Indeed [Bai Theorem 3.1(3)(a)](https://github.com/wwwbxy123/physics-commons-solutions/blob/587d86d031fe69d92e23f7e29b370c3ae7f7bd1e/pc-90691/proof.md) applies before passage to the limit. The discrete $\widetilde R$ are functions of the absolute folded spins, the permitted filters there. In fact for the four original orbit spins $(a,b,c,d)$ in the indicated column order the discrete integrand is $ad+bc=(u_0^2-u_1^2-u_2^2+u_3^2)/2$. The joint convergence above and uniform second moment of $W_k$ prove (1). This is the passage in Bai Theorem 6.1 Step 2 with (L) in place of a global power envelope.

## 3. Fields on a single sphere

For continuous $g$ on the unit sphere define
$$
 \Phi_r(g)=\int_{S^2}g(n)\Phi(rn)\,dn,
$$
where $dn$ is surface area. Take ordinary smooth radial averages concentrating at $r>0$, with the volume Jacobian removed, then pass to $L^2$. On any compact positive range of radii,
$|rn-sm|^2=(r-s)^2+rs|n-m|^2\ge c_0|n-m|^2$.
Since $p<2$, the right-side singularity in the two-point bound is integrable on the sphere. Wick domination for any finite list of these smears gives convergence of all mixed moments, by integrating each paired singularity separately. One-sided approximants give the same variable. Thus $\Phi_r(g)$ belongs both to the inside and outside sigma algebras at this radius, and depends continuously on radius in every finite $L^q$. The same proof works jointly in uniformly converging angular tests. Inversion and rescaling give
$$
 I\Phi_r(g)=r^{-p}\Phi_{1/r}(g),\qquad
 \mathcal S_b\Phi_r(g)=b^\Delta\Phi_{br}(g).
$$

If $h$ is any measurable function of finitely many sphere fields at radius one with $|h|\le1$, then $Ih=h$ and
$$
 \|[X]\|^2-\|[hX]\|^2
   = \|[(1-|h|^2)^{1/2}X]\|^2\ge0 .                            \tag{2}
$$
The vectors in (2) exist by one-sided approximability and boundedness. Thus this multiplication descends to a contraction on the quotient. Only sphere fields used in the formula need to be fixed by inversion. No assertion is made for the full germ at radius one.

For bounded $F$ in $\mathcal A$ define provisionally
$$
 L_F[X]=[(\mathcal S_{1/4} X)(\mathcal S_{1/2} F)] .          \tag{3}
$$
If $F$ is a finite product of sphere factors of modulus at most one at radii $1/2<r_1<\cdots<r_n<2$, (3) is a contraction. Start with $[X]$, dilate by $(1/2)/r_1$, multiply by the first factor rescaled by $1/r_1$ so it is now at radius one, then dilate by $r_1/r_2$ and continue. After the last multiplication dilate by $r_n/2$. These identities on representatives give exactly (3), with every step a contraction. Factors at equal radius can be combined. If uniformly bounded such products converge in probability to $F$, then (3) still gives a contraction, since multiplication of a fixed $L^2$ variable by their differences tends to zero in $L^2$ by truncating that variable.

## 4. Angular smoothing before radial multiplication

For $R_1(\varphi)$ with test supported in $\mathcal A\cap\{x_1>0\}$, choose a continuous rotationally invariant angular probability kernel $k_\varepsilon(n,dn')$ supported in $|n'-n|\le\varepsilon$ with a smooth density $k_{\varepsilon,n}$. Define
$$
 R_{1,\varepsilon}=\int r^2 dr\int dn\,\varphi(rn)
                 \Phi_r(k_{\varepsilon,n})\Phi_r(k_{\varepsilon,Rn}).
$$
The integral exists by $L^4$ continuity and is an $L^2$ limit of finite sums of products at common radii. We claim that $R_{1,\varepsilon}\to R_1(\varphi)$ in $L^2$.

In the four-point test for two such regularizations sum the Wick upper bound as in §2. For radial-angular base points $x,y$ within $\delta$ and angular cutoffs at most $\delta/8$, the displaced points are within $2\delta$ on a common side. After discarding the original near-diagonal indicator in favor of this enlarged indicator, each displaced point integrated in unrestricted base volume has bounded density: the angular kernel preserves surface measure and the radius is unchanged. The same bound holds when one regularization is an ordinary spatial mollification by a probability density. Thus the same-side power $-2p$ contributes at most $C\delta^{3-2p}$. For fixed angular cutoff the four-point expression itself follows by the limiting radial averages of §3. First hold that cutoff fixed for the radial limit, when the paired angular singularities are integrable by $p<2$. Then use the volume bound just proved to let the angular cutoff vanish. Separated points use continuity as before. The limits of the two squares and the cross term agree, proving the claim.

Consequently for real $\theta$ and $Z$ any finite real sum of the indicated annular overlaps, $F=e^{i\theta Z}$ is a limit in probability of finite products of sphere factors of modulus one. In the finite sums take the exponential of each summand and group at equal radii. By §3,
$$
 \|L_{\exp(i\theta Z)}\|\le1,\qquad
 \|L_{\sin(\theta Z)}\|\le1.                                  \tag{4}
$$
The second inequality follows by subtracting the two phases and dividing by $2i$. Real linear combinations use (3) by linearity. In particular $L_1=4^{-D}$, and $L_{(1\pm\sin(\theta Z))/2}$ are contractions. No norm bound for the unbounded $L_Z$ is claimed. This distinction is used in [the threshold argument](threshold.md).
