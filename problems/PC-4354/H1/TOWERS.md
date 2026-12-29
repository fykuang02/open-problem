# Linked spectral windows from a canonical pair weight

## Statements

Take the periodic square at $t=1$, $t'=0$, $U=8$, $V=L^2$, $4\mid L$, $N=7V/8$. All energies are **total** energies. The analytic estimates apply in particular along the $16\mid L$ sequence used for the H1 periodic squares. Symbols in this supplement are local. Define

$$
\Delta_x=\frac1{4\sqrt2}\sum_{|a|=1}\eta_a
(c_{x\uparrow}c_{x+a,\downarrow}-c_{x\downarrow}c_{x+a,\uparrow}),\qquad
B=V^{-1}\sum_x e^{iq\cdot x}\Delta_x,\qquad X=B^\dagger B ,
$$

where $\eta_a$ is $+1$ on horizontal and $-1$ on vertical bonds. The H1 choice is $q=0$. The argument also applies to any grid momentum $q=q_L$.

Let $\psi$ be a unit canonical ground vector of energy $E$ with $\langle X\rangle_\psi\ge p>0$. The claims hold for every such pure vector, with the count $N-2j$ at level $j$. If the source also has definite spin counts, spin $S$ and momentum $k$, each count decreases by $j$, $S,S_z$ are preserved, and the momentum is $k-jq$ with translation acting by $c_x\mapsto c_{x+y}$ and eigenvalue $e^{ik\cdot y}$. To obtain all labels starting with a mixed or unlabeled ground state, one may select a normalized labeled pure component of at least the input weight because $X$ commutes with the labels. In this option $\psi$ denotes the selected component throughout, including in $w_0=\psi$. Without selection take the source space below to be the entire $N$ sector.

For bounded real $\mu$ let

$$
J=H-\mu\widehat N,\qquad d=E-\mu N-\min\sigma(J)\ge 0,\qquad
\alpha=\sqrt{(d+1)/V}.
$$

The minimum is over the full Fock space. The canonical ground state need not be a ground state of $J$. Constants $C,c>0$ may depend on $p$ and the bound on $|\mu|$. Here $p$ is fixed, $j$ is integral and the constants are uniform in $L,q,R$ and the source. For sufficiently large $V$ the following hold.

1. For $|j|\le cV$ there are unit vectors $u_j$ and a slope $|v|\le C$ such that
$$
 |\langle H\rangle_{u_j}-E-jv|\le C(1+j^2)/V .
$$
In particular the sum of sector minima at $j,-j$ minus $2E$ is bounded **above** by $2C(1+j^2)/V$. No lower bound on this difference is asserted.

2. Let $1\le R\le\sqrt V$ be an integer and put $b=(R^2/V)^{1/3}$. There are a real slope $s$ with $|s|\le C$, $|s+2\mu|\le C(\alpha+b/R)$ and unit vectors
$$
 w_j\in {\bf1}_{[E+js-Cb,E+js+Cb]}(H)\mathcal H,\qquad |j|\le R .
$$
One can also require **$w_0=\psi$** by enlarging the half-width only at $j=\pm1$ to $C(b+\alpha)$. If the ground space in the source sector is one-dimensional and the next energy there exceeds $E+Cb$, the first construction already has $w_0=\psi$ up to phase.

3. An alternative construction with **$w_0=\psi$** uses the prescribed centers $E-2j\mu$ and half-widths $C(|j|\alpha+j^2/V)$ at $0<|j|\le cV$.

In all constructions every adjacent transition inside the stated range has modulus at least $\sqrt p/3$ for $B$ from level $j$ to $j+1$. The destinations are true spectral subspaces in statements 2 and 3, possibly above the sector bottoms. Statement 2 gives shrinking total-energy windows for $R=o(\sqrt V)$, including the exact source if $d=o(V)$. When $d\le D_*\sqrt V$ the extra width for the exact source can be absorbed into $Cb$ for $R\ge V^{1/8}$, allowing $C$ to depend on $D_*$. Statement 3 gives shrinking windows for $R=o(\sqrt{V/(1+d)})$. None of these conclusions proves the positive pair-weight hypothesis.

## Commutator estimates

For an even local expansion use the sum of term norms as mass and the largest such sum incident on a site as incidence. If two expansions $A,D$ have maximal sizes $s_A,s_D$, the mass of $[D,A]$ is at most $2s_A$ times the mass of $A$ times the incidence of $D$. Its incidence is at most $2(s_D+s_A)$ times the product of incidences, by assigning the test site to either factor. Its size is at most $s_D+s_A-1$. Disjoint even terms commute.

The normalized bond singlet has norm one. On the two-particle subspace it maps the unit singlet to the vacuum, on the three-particle subspace it is a scaled isometry of norm $1/\sqrt2$, and it maps the filled bond to a unit vector. Combining orientations gives $2V$ bond coefficients bounded by $1/(2V)$ for $B$. Thus $B,B^\dagger$ have mass at most one, incidence at most $2/V$, and $X$ has mass at most one, incidence at most $4/V$, size at most four. Both $H,J$ have bounded incidence and size two.

Call a family regular here if each fixed iterated derivative by commutators with $H,J$ is uniformly bounded, and commutators between any two such derivatives of the families used are $O(1/V)$, including order zero. These facts follow for $B,B^\dagger,X$ from the incidence estimates. They persist under products, adjoints, fixed linear combinations, derivatives and fixed smooth functions of bounded self-adjoint members. For the last claim, extend the function with compact support. In Fourier inversion each derivative of $e^{itA}$ is a finite sum of Duhamel integrals of products of unitaries and bounded derivatives of $A$, with at most polynomial growth in $|t|$. Commuting two such words gains $O(1/V)$ by Leibniz and another Duhamel integral. The polynomial costs integrate against rapidly decaying Fourier transforms. Here all such functions are fixed independently of later shrinking resolutions.

Two estimates will be used. Let $D$ be either $J-\min\sigma(J)$ globally or $H-E$ restricted to the source labels, with $A=A^\dagger$ regular and preserving the space in question. For $\Pi_u={\bf1}_{D\le u}$ one has

$$
 \|\Pi_u[D,A]\Pi_u\|\le C\sqrt{u/V},\qquad
 \|[D,A]\Pi_u\|\le C\sqrt{(1+u)/V}.
$$

Indeed set $C_A=i[D,A]$. Expanding $e^{-itA}D e^{itA}\ge0$ with second derivative norm at most $C/V$ gives $\pm C_A\le Q=D/t+Ct/(2V)$ for every $t>0$. Optimization on the compressed space gives the first estimate. For the second let $\xi$ be a maximizing unit eigenvector of $\Pi_u C_A^2\Pi_u$ in its range with eigenvalue $z=\|C_A\Pi_u\|^2$. Then

$$
 \langle C_A\xi,D C_A\xi\rangle
 =z\langle\xi,D\xi\rangle+\tfrac12\langle[C_A,[D,C_A]]\rangle_\xi
 \le uz+C'/V .
$$

This uses $D\xi\in\operatorname{Ran}\Pi_u$. From $-Q\le C_A\le Q$ one has $|\langle x,C_A y\rangle|^2\le\langle x,Qx\rangle\langle y,Qy\rangle$ by conjugation by $Q^{-1/2}$, adding a positive scalar if necessary. Use $x=C_A\xi,y=\xi$, $t=\sqrt{(1+u)V}$ and $r=u/t+Ct/(2V)$. Then $z^2\le r^2z+C'r/(Vt)$, which gives the claim. Both estimates extend to non-Hermitian regular operators that together with their adjoints preserve the relevant space by taking real and imaginary parts. In particular $\|[J,A]\psi\|\le C\alpha$ for any such full-space $A$.

## Two-sided shift

Put $Y=BB^\dagger$. Choose smooth nonnegative $h$, zero below $p/16$, equal to $x^{-1/2}$ for $x\ge p/8$, with $\sqrt x h(x)\le1$ on $[0,1]$. Set $T=B h(X)$, $g(x)=xh(x)^2$. Then $T^\dagger T=g(X)$ and $TT^\dagger=g(Y)$ by singular values, including the kernel. Write $U_j=T^j$ and $U_{-j}=(T^\dagger)^j$ for $j\ge0$.

For $Z=X,Y$, $m\ge1$ and $M=4/\sqrt p$,

$$
 \|(Z\,\cdot-\cdot\,X)^m U_j\|
 \le m!(24M/V)^m { |j|+m \choose m }
 \le [24M(|j|+m)/V]^m .
$$

To verify this, $\operatorname{ad}_X^m$ on either $B$ or $B^\dagger$ costs at most $m!(24/V)^m$ in mass, since at step $n$ size is at most $2+3n$ and the multiplier at most $8(2+3n)/V$. On $T$ or $T^\dagger$ use that $h(X)$ commutes with $X$, with norm at most $M$. At order zero use the contraction bound. For $\mathcal L(S)=YS-SX$ use $\mathcal L(S)=[X,S]+(Y-X)S$. The expansion of $\mathcal L^n(I)$ has size at most $3n$ since $Y-X=[B,B^\dagger]$ has size at most three and mass at most $8/V$. The multiplier for the next step is at most $(24n+8)/V$. Hence $\|\mathcal L^m(I)\|\le m!(24/V)^m$. Finally $\mathcal L(AB)=\mathcal L(A)B+A[X,B]$. Start with $I$ and distribute the $m$ derivatives among it and the $|j|$ factors. Each weak composition contributes at most $m!(24M/V)^m$ including its multinomial coefficient. The $Z=X$ case follows identically.

On the block from $X\ge p/2$ to $Z\le p/4$ the inverse Sylvester map has norm at most $4/p$, by integrating $-e^{tZ}A e^{-tX}$ on that block from zero to infinity. Iterating yields

$$
 \|{\bf1}_{Z\le p/4}U_j{\bf1}_{X\ge p/2}\|\le
 [96M(|j|+m)/(pV)]^m.
$$

For $m=\lfloor pV/(768M)\rfloor$ and $|j|\le m$ this is at most $4^{-m}$. Use $c=p/(1536M)$ so $|j|\le cV$ leaves room for an extra step at both ends for large $V$. Thus if $\phi$ is a unit vector supported on $X\ge p/2$ and $z_j=U_j\phi$, then uniformly

$$
 \|z_j\|=1+O(e^{-\lambda V}),\qquad
 Tz_j=z_{j+1}+O(e^{-\lambda V}),\quad
 T^\dagger z_j=z_{j-1}+O(e^{-\lambda V})
$$

for some $\lambda>0$. For the inverse steps use $g(Y)$ or $g(X)$ on the neighboring vector. The norm losses telescope and the factor from the number of steps is absorbed by decreasing $\lambda$. This proves nonemptiness of all the stated sectors without assuming it. Since $h(X)X=\sqrt X$ above $p/4$,

$$
 |\langle z_{j+1},Bz_j\rangle|\ge\sqrt p/2-O(e^{-\lambda V}).
$$

## Rayleigh estimates and prescribed centers

Take a smooth $0\le F\le1$ vanishing below $3p/4$ and equal to one above $7p/8$. Then $\|F(X)\psi\|^2\ge p/8$ since $0\le X\le1$. Normalize $F(X)\psi$ to $\phi$. Its excess energy is $O(1/V)$ by the double commutator with $H$. For $z_j=U_j\phi$ and $a_j=\langle z_j,H z_j\rangle$,

$$
 a_{j+1}+a_{j-1}-2a_j
 =\langle[T^\dagger,[H,T]]\rangle_{z_j}+O(V e^{-\lambda V})
 =O(1/V).
$$

Here $\langle\cdot\rangle_{z_j}$ denotes the unnormalized form. Both middle products use $g(X)$ or $g(Y)$ on $z_j$ at an end of the product. Taking $v=(a_1-a_{-1})/2$ gives a bounded slope by boundedness of $[H,T]$. Sum the second differences and normalize $z_j$ to obtain claim 1.

For claim 3 apply the global derivative estimate to $F(X),T,T^\dagger$ on $\psi$. Using regularity to move $F(X)$ past a derivative shows $\|(J-E+\mu N)\phi\|+\|[J,T]\phi\|+\|[J,T^\dagger]\phi\|\le C\alpha$. Moving a derivative through $|j|$ factors of the shift costs at most $C|j|/V$. Telescoping now gives

$$
 \|(H-E+2j\mu)z_j\|\le C\big((1+|j|)\alpha+j^2/V\big).
$$

For $j\ne0$ project onto the windows in claim 3 with a sufficiently large constant and normalize. The projection and exact-source step are justified below.

## Fine windows with an adaptive slope

Define $K_0=T^\dagger[H,T]$, $K=(K_0+K_0^\dagger)/2$. These operators preserve the source labels. They are bounded and regular. On any vectors $z_j$ in the shift estimate one has $[H,g(Z)]z_j=O(1/V)$ for $Z=X,Y$. Indeed take a smooth $W$ supported above $p/8$ and equal to one above $p/4$. Then $[H,g(Z)]W(Z)=(1-g(Z))[H,W(Z)]$. Commute the two factors on the right, using regularity and exponential leakage. Since $K_0-K_0^\dagger=[H,g(X)]$ and $K_0+T[H,T^\dagger]=[T^\dagger,[H,T]]+[H,g(Y)]$, we have

$$
 [H,T]z_j=TKz_j+O(1/V),\qquad
 [H,T^\dagger]z_j=-T^\dagger Kz_j+O(1/V).
$$

For instance the leftover $(1-g(Y))[H,T]z_j$ in the first equality is bounded by commuting the factors once again. Also $K_0=T^\dagger[J,T]-2\mu g(X)$, so on the source $\phi$ above one has $\|(K+2\mu)\phi\|\le C\alpha$.

Now $D=H-E\ge0$ on the source labels only. Take $u>0$ and $\chi\in C_c^\infty(\mathbb R)$ with $0\le\chi\le1$, $\chi=1$ on $[0,1/2]$ and $\chi=0$ on $[1,\infty)$. Then

$$
 \|[K,\chi(D/u)]\|\le C/\sqrt{Vu}.
$$

On $D\le2u$ apply the Fourier commutator inequality to the compressed $K$ with cost $C/u$ times the first compressed derivative estimate. For the off-diagonal block from $[0,u]$ to $(2^n u,2^{n+1}u]$, $n\ge1$, the inverse Sylvester map applied to the compressed derivative costs at most $C\sqrt{2^{n+1}u/V}/((2^n-1)u)$. Sum the geometric tail and the adjoint blocks.

Put $\delta=b/R$, so $(V\delta^2)^{-1}=b$. Take a real smooth bump $f$ supported in $[-1,1]$ with $\int f^2=1$. Measure $K$ by $\phi_s=\delta^{-1/2}f((K-s)/\delta)\phi$. Choose smooth $0\le G\le1$ vanishing below $p/2$ and equal to one above $2p/3$. Then

$$
\begin{aligned}
 &\int\|\phi_s\|^2ds=1,\qquad \|(K-s)\phi_s\|\le\delta\|\phi_s\|,\\
 &\int\langle\phi_s,D\phi_s\rangle ds\le Cb,\qquad
 \int\|(1-G(X))\phi_s\|^2ds\le C/(V\delta)^2,\\
 &\int |s+2\mu|^2\|\phi_s\|^2ds\le C(\alpha+\delta)^2 .
\end{aligned}
$$

The last inequality follows from the spectral theorem and the bound on $(K+2\mu)\phi$. For the second line, Plancherel in $s$ represents each integral as the average for $e^{itK/\delta}\phi$ with even probability weight $|\widehat f(t)|^2dt$ in the unitary convention. For the energy, the linear term cancels and the second derivative in rotation angle is $O(1/V)$. For the other estimate use $G(X)\phi=\phi$ and $[K,G(X)]=O(1/V)$.

With probability density $\|\phi_s\|^2$, select a nonzero outcome satisfying all three average bounds up to a fixed factor after normalization, by the union bound and Markov's inequality. Write $\xi$ for its normalized state. Take $u=A b$ with a sufficiently large fixed $A$ and $\xi'=\chi(D/u)\xi$. Then $\|\xi'-\xi\|^2\le2\langle D\rangle_\xi/u\le1/16$. Also $\|(1-G(X))\xi\|=O(1/(V\delta))=o(1)$ uniformly. Thus $\|G(X)\xi'\|\ge1/2$. Normalize this last vector to $\phi'$. Its exact support is in $X\ge p/2$. The commutator with $\chi(D/u)$, regularity and the full-output derivative bound for $G(X)$ on $D\le u$ give

$$
 \|D\phi'\|\le C(u+\sqrt{(1+u)/V})\le C'b,\qquad
 \|(K-s)\phi'\|\le C(\delta+(Vu)^{-1/2}+1/V)\le C'\delta .
$$

Use $z_j=U_j\phi'$ now. By telescoping $\|(K-s)z_j\|\le C(\delta+|j|/V)$. Inducting in both directions with the two shift derivative identities yields

$$
 \max_{|j|\le R}\|(H-E-js)z_j\|\le C(b+R\delta+(R+R^2)/V)\le C'b .
$$

These last norms use the Hamiltonian on each destination sector, with no positivity assumption there.

## Projection and exact source

Every residual estimate permits projection with loss at most $\sqrt p/1000$ in norm, by choosing a sufficiently large constant for the specified half-width. The spectral theorem gives this bound for each vector separately, uniformly in $j$. After normalization the change from $z_j$ is at most $3\sqrt p/1000$ for large $V$. Hence adjacent moduli are at least $0.48\sqrt p$ by the shift estimate and $\|B\|\le1$. This finishes the unanchored construction.

For the exact source, let $P_{\pm1}$ be the spectral projections in levels $\pm1$, with the enlarged windows if needed. Applying the full-space estimate to $B,B^\dagger$ gives

$$
 \|(H-E+2\mu)B\psi\|+\|(H-E-2\mu)B^\dagger\psi\|\le C\alpha.
$$

In claim 2 shift the centers by at most $C(\alpha+\delta)$, while in claim 3 they already agree. Since $\|B\psi\|^2\ge p$ and $\|B^\dagger\psi\|^2\ge p-8/V$, both $\|P_1 B\psi\|$ and $\|P_{-1}B^\dagger\psi\|$ are at least $0.9\sqrt p$ after enlarging the constants.

Keep all previous projected vectors $w_j$ with $|j|\ge2$. Put $w_0=\psi$. In level 1 use the unit directions of $P_1B\psi$ and $P_1B^\dagger w_2$. The second vector before normalization has norm at least $0.48\sqrt p$ by testing against the old $w_1$. Align the phases of these two unit directions to make their inner product nonnegative, and normalize their sum. This has overlap at least $1/\sqrt2$ in modulus with each. In level $-1$ do the same with $P_{-1}B^\dagger\psi$ and $P_{-1}B w_{-2}$. If level 2 is absent use just the first direction on each side. Since $0.48/\sqrt2>1/3$, every required transition holds. The replacement needs no overlap between $\psi$ and the original filtered source.
