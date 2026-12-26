# Comparing two nearest-neighbour lattices by regrouping pairs of sites

Let $A=(a,d,w)$ and $B=(c,b,w)$ be positive coupling vectors. Take even $N\ge4$ and $M\ge3$. The first torus has side lengths $(2N,N,M)$ and the second $(N,2N,M)$. Write $\mathcal E_A$ and $\mathcal E_B$ for their weighted graph Laplacian forms, with each undirected edge contributing its coupling times the squared difference of the test function. No factor of inverse temperature is included.

Use coordinates $(2u+r,y,z)$ on the first torus, with $u,y\in\mathbb Z/N$, $r=0,1$ and $z\in\mathbb Z/M$. Identify vertices by either map
$$
\begin{aligned}
 P_0(2u+r,y,z)&=(u,2y+r,z),\\
 P_1(2u+r,y,z)&=(u,2y+(r\mathbin{\oplus}(u\bmod 2)),z).
\end{aligned}
$$
Here $\oplus$ is addition modulo two. The second map reverses the pair in every odd column. Both are bijections. A comparison means
$$
 \mathcal E_A(f\circ P_j)\le\mathcal E_B(f)
 \qquad\text{for every real test function }f.
 \tag{1}
$$

## Exact thresholds for the two maps

For (1) to hold for all such tori, one must have $c>a/2$. Put
$$
 \varepsilon=2c/a-1,\qquad
 H(k,d)=2d+k/2+\sqrt{k^2/4+4d^2}.
$$
Given $c>a/2$, the following conditions are necessary and sufficient.

| Map | Condition |
|---|---|
| $P_0$ | $b\ge H((2+1/\varepsilon)a,d)$ |
| $P_1$ | $b\ge\max\{H(a,d),\ a(1/\varepsilon+1-\varepsilon)/2\}$ |

For example, $A=(1,1,1)$ and $B=(3/4,5,1)$ satisfy (1) for $P_1$. The first map requires $b\ge4+2\sqrt2$ in this example, while the second requires only $b\ge(5+\sqrt{17})/2$. Neither vector dominates the other under a permutation. Sharpness here concerns the quadratic-form comparison for these specific maps over arbitrarily large tori. It gives no converse for the ordering of spin observables.

**Common transitivity.** In the first coordinates use the translations in $y,z$ and the simultaneous reflection $(x,y)\mapsto(1-x,-y)$, where $x=2u+r$. The reflection sends $(u,r)$ to $(-u,1-r)$ and acts in both second coordinate systems as $(u,v)\mapsto(-u,1-v)$, where $v$ is the second coordinate of the image. The translation $y\mapsto y+1$ acts by $v\mapsto v+2$. For $P_0$ add $x\mapsto x+2$, which acts by $u\mapsto u+1$. For $P_1$ add $(x,y)\mapsto(x+2,-y)$, which acts by $(u,v)\mapsto(u+1,1-v)$. Even $N$ makes the parity flip valid across the wrap. Each generator preserves both weighted graphs. These generators move $u$ freely, interchange the two parities of $x$ by the reflection, and allow arbitrary remaining translations in $y,z$. They give a common transitive group for each map, as required for the spin comparison.

The third-direction forms cancel pointwise in $z$ after summing over the other sites. It suffices to work on one two-dimensional layer. Conversely, functions independent of $z$ test the two-dimensional inequality. All real quadratic inequalities below are equivalent to their Hermitian versions by taking real and imaginary parts separately.

## The map with fixed order

Write $f_r(u,y)=f(u,2y+r)$, $m=(f_0+f_1)/2$, $h=(f_0-f_1)/2$. Let $\Delta$ denote a forward difference and $T$ a forward shift, with the shifted variable as subscript. Use $E_{Ax},E_{Ay},E_{Bx},E_{By}$ for the unweighted directional forms. With the counting norm in $(u,y)$,
$$
\begin{aligned}
 E_{Ax}&=4\|h\|^2+\|\Delta_u m+h+T_u h\|^2,\\
 E_{Bx}&=2\|\Delta_u m\|^2+2\|\Delta_u h\|^2 .
\end{aligned}
$$
Set $D=f_0-f_1$, $U=T_y f_0-f_1$. Then
$$
 E_{By}=\|D\|^2+\|U\|^2,\qquad
 E_{Ay}=\|U-D\|^2+\|U-T_yD\|^2.
$$
Young's inequality with parameter $\varepsilon$ yields
$$
 aE_{Ax}\le c E_{Bx}+k\|D\|^2,\qquad k=(2+1/\varepsilon)a .
$$
The remaining cost is at most $k\|D\|^2+2d(\|U\|+\|D\|)^2$. The larger eigenvalue of the two-by-two matrix with diagonal $k+2d,2d$ and off-diagonal $2d$ is $H(k,d)$. This proves sufficiency.

For necessity write $s_\theta=4\sin^2(\theta/2)$ and use frequencies $\theta,\phi$ dual to $u,y$. In the $(f_0,f_1)$ basis the difference of the forms has equal diagonal entries $2(b-a)+c s_\theta-d s_\phi$ and upper off-diagonal entry $a(1+e^{-i\theta})-b(1+e^{-i\phi})$. Positivity on all even tori implies positivity at every frequency by density. At zero it requires $b\ge a$. The determinant is
$$
 (b-a)[(4c-a)s_\theta+(b-4d)s_\phi]
 +(c s_\theta-d s_\phi)^2-ab s_{\theta-\phi}.
$$
Its quadratic term at zero must be nonnegative in every direction. Reversing the sign of one variable gives the equivalent matrix condition
$$
 R=\begin{pmatrix}
 (b-a)(4c-a)-ab & -ab\\
 -ab & (b-a)(b-4d)-ab
 \end{pmatrix}\succeq0 .
$$
The first diagonal term forces $b>a$ and $c>a/2$, and the second implies $b>4d$. Expanding gives
$$
 \det R=2a\varepsilon(b-a)[b^2-(k+4d)b+2kd].
$$
The bracket is negative at $b=2d$, so $b$ must be at least the larger root $H(k,d)$.

## The map with alternating order

For this proof divide all couplings by $a$ and reuse $b,c,d$ for the rescaled values. Thus $a=1$. Change to the orthonormal pair coordinates
$$
 m=(f_0+f_1)/\sqrt2,\qquad h=(f_0-f_1)/\sqrt2,\qquad
 (Sh)(u,y)=(-1)^u h(u,y).
$$
The within-pair edge has difference of magnitude $\sqrt2|h|$. The edge to the next pair uses the same second-coordinate parity at both ends, giving
$$
\begin{aligned}
 E_{Ax}&=2\|h\|^2+\tfrac12\|\Delta_u m-S\Delta_u h\|^2,\\
 E_{Ay}&=\|\Delta_y m\|^2+\|\Delta_y h\|^2,\\
 E_{Bx}&=\|\Delta_u m\|^2+\|\Delta_u h\|^2,\\
 E_{By}&=2\|h\|^2+\tfrac12\|\Delta_y m+(1+T_y)h\|^2 .
\end{aligned}
\tag{2}
$$
In particular $S$ acts **after** the forward difference in the first line.

Set $p=c-1/2$, $q=b/2-d$, $t=s_\phi$. Multiplication by $(-1)^u$ interchanges the two frequencies $\theta$ and $\theta+\pi$. In the order $(m_\theta,m_{\theta+\pi},h_\theta,h_{\theta+\pi})$, with the common $\phi$ suppressed, the Hermitian block of $cE_{Bx}+bE_{By}-E_{Ax}-dE_{Ay}$ is
$$
 \mathcal L=
 \begin{pmatrix}
  \mathrm{diag}(\alpha_\theta,\alpha_{\theta+\pi})&C\\
  C^*&\mathrm{diag}(\delta_\theta,\delta_{\theta+\pi})
 \end{pmatrix},\qquad
 C=\begin{pmatrix}
 -ib\sin\phi&i\sin\theta\\
 -i\sin\theta&-ib\sin\phi
 \end{pmatrix},
 \tag{3}
$$
where
$$
 \alpha_\theta=p s_\theta+qt,\qquad
 \delta_\theta=p s_\theta+4b-2-(b/2+d)t .
$$
For example the upper right entry of $C$ is $(e^{-i\theta}-1)(-e^{i\theta}-1)/2=i\sin\theta$. All frequencies can again be tested by density.

**Necessary conditions.** At $\phi=0$, the minor on $m_\theta,h_{\theta+\pi}$ forces $p>0$ since the off-diagonal entry is nonzero for $0<\theta<\pi$. Divide its determinant by $s_\theta$ and take $\theta\to0$ to obtain $p(4p+4b-2)\ge1$. Equivalently, with $\varepsilon=2p$,
$$
 b\ge (1/\varepsilon+1-\varepsilon)/2 .
$$
At $\theta=0$ the minor on $m_0,h_0$ gives $b\ge1/2$ and, after division by $t$ and passage to zero,
$$
 (b/2-d)(4b-2)-b^2=b^2-(1+4d)b+2d\ge0 .
$$
The quadratic is negative at $1/2$, so this requires $b\ge H(1,d)>1$.

**Sufficiency at the boundary.** Fix $b>1$. Increasing $c$ or decreasing $d$ adds a nonnegative form. It therefore suffices to test the smallest permitted $c$ and largest permitted $d$ simultaneously. Write $e=2c-1$ at this boundary and $L=1-e^2$. The two equalities give
$$
 b=(1/e+1-e)/2,\qquad
 d=\frac{b(b-1)}{4b-2}=\frac{L^2-e^2}{8eL}.
$$
Here $0<e<(\sqrt5-1)/2$, so $L>0$ and $d>0$. Put $X=\sin^2\theta$. The determinant of (3) simplifies to
$$
 \boxed{\displaystyle
 \det\mathcal L=[LX-dt(dt+2e)]^2+4d^2t^2(L-2edt).}
 \tag{4}
$$
To verify the expansion put $A_0=2p+qt$, $B_0=2p+4b-2-(b/2+d)t$, $Z^2=4p^2(1-X)$ and $R=b^2t(1-t/4)+X$. The two diagonal blocks have entries $A_0\mp Z,B_0\mp Z$ with $Z=2p\cos\theta$. Expansion along the first two rows gives
$$
 \det\mathcal L=(A_0 B_0-R+Z^2)^2-Z^2(A_0+B_0)^2+4Z^2 X .
$$
Substitute $2p=e$, $4b-2=2L/e$ and $8edL=L^2-e^2$. In descending powers of $X$ the coefficients are $L^2$, $-2Ldt(dt+2e)$ and $d^2t^2(d^2t^2+4-4edt)$, giving (4).

For $0<t\le4$, $L-2edt\ge L-8ed=e^2/L>0$. Thus the determinant does not vanish. At $\theta=0$ the block splits into two two-by-two matrices. The first has leading entry $qt>0$ since $q(4b-2)=b^2$, and determinant $d^2t^2>0$. The second is the first plus $4pI$. Both are positive definite. Continuity of the eigenvalues in $\theta$ proves positive definiteness for the whole frequency circle at this $t$. Continuity as $t\downarrow0$ gives positive semidefiniteness at zero as well. Undoing the normalization proves the second row of the table.
