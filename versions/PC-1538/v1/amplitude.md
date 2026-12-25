# A leading Green function with a uniform exponential error

There is a stronger description of the off-axis result. Define the Fourier coefficients by $[z^j w^n]$ on the unit torus, and write $r=\max(|j|,|n|,|j+n|)$. Use $D$ from [Eq. (6)](solution.md), $a=a_\beta$ from [Eq. (15)](theorem.md), and the positive determinant limit $E$ in [the axial analysis](axis.md). Then
$$
 \boxed{\displaystyle C(j,n)
   =E(1-x^2)^2 [z^j w^n]\,\frac1{D(z,w;x)}
     +O_\beta(e^{-3ar}).}                                      \tag{24}
$$
This is an absolute error, allowing oscillations of the leading term. The proof uses (19)–(22) from [the sharpness argument](sharp.md) and the more precise corner estimate in [the axial analysis](axis.md). It is independent of section 3 of the sharpness argument.

In the direction $(-l,2l)$ the leading coefficient is positive. With $d=4$ at $m^2=3$ and $d=2$ otherwise, (24) gives
$$
 C(-l,2l)\sim K_\beta (2l)^{-1/d} e^{-2la},\qquad K_\beta>0 .      \tag{25}
$$
Thus the change in the minimizing transverse momentum affects even the algebraic factor.

## 1. Remove the one-mode part by a finite difference

Write $\mathcal C(z,w)=\sum C(j,n)z^jw^n$ and $B=D\mathcal C$. The series for $\mathcal C$ converges in a neighborhood of the unit torus by (14). We prove
$$
 |[z^jw^n]B|\le C_\beta e^{-3ar}.                               \tag{26}
$$
In the joint eigenbasis from (19) the eigenvalue divided by the Perron value is $-(B_0/B_1)b_z$ for a singleton of momentum $z$. Every other odd eigenvalue has relative modulus at most $(B_0/B_1)e^{-3a}$, including zero eigenvalues. Here $B_i$ are the cylinder products, distinct from the function $B$. Split the spin weights in that basis into singleton and other contributions, arbitrarily within coincident joint eigenspaces with the prescribed multiplicities. Put all zero eigenvalues in the other part, also when a formal singleton has zero modulus. Pass along a common subsequence to weak limits of the two positive measures on momentum and complex relative eigenvalue. Their momentum marginals together have bounded density $G_0(z)=\sum_j C(j,0)z^j$ by (22) and (14). Write $A(z)$ for the density of the singleton part with respect to normalized angular measure.

For $n\ge0$ the $n$-th row Fourier series $\sum_j C(j,n)z^j$ is the density of the momentum measure weighted by the $n$-th power of the relative eigenvalue, as follows by inserting $S^{-j}$ in the cylinder expectation. For $n<0$ use the conjugate power of order $|n|$ by inversion symmetry and reality. Thus the singleton contribution at real Fourier angles equals
$$
 A(z)\left(\sum_{n\ge0}(-b_z w)^n+
       \sum_{n\ge1}(-\overline{b_z}/w)^n\right)
 =A(z)\frac{1-q_z^2}{(1+b_z w)(1+\overline{b_z}/w)} .           \tag{27}
$$
Choose a common set of full angular measure for these countably many row identities. The other part has row coefficients in $w$ bounded by $\|G_0\|_\infty e^{-3a|n|}$. Multiplication by $D=cL(z)(1+b_z w)(1+\overline{b_z}/w)$ leaves the singleton term supported at row zero. Since this multiplier shifts row indices by at most one, the Fourier coefficients of $B$ are bounded by $C_\beta e^{-3a|n|}$. Both factors of $B$ are invariant under the triangular lattice symmetries, proving (26).

It follows that $B$ is analytic on the domain
$$
 \max(|\log |z||,|\log|w||,|\log |w/z||)<3a.                    \tag{28}
$$
Indeed the dual support function of the graph-distance unit ball is the maximum of the absolute values of the linear form on the three step directions. Also $B(z,w)=B(z,z/w)$ by reflection. For unit $z$ with $q_z>e^{-3a}$ both roots of $D$ in $w$ are inside (28). By (27) and normal convergence of the remaining Laurent series on compact subannuli of $e^{-3a}<|w|<e^{3a}$, the value of $B$ at either root is
$$
 A(z)cL(z)(1-q_z^2)                                              \tag{29}
$$
for almost every such $z$. We now determine this value, including the normalization.

## 2. Following the two roots to an axial branch point

Use $z=e^{i\theta}$ and $R=\sqrt z+1/\sqrt z=2\cos(\theta/2)$, continuing from $\theta=2\pi/3$ so that $R=1$. Put $w=\sqrt z\,v$. At complex values of these variables the determinant reads
$$
 D=c\,[1+m^2+R^2+R(v+1/v)].
$$
Follow $R=1+iy$ for $0\le y\le m$. The two roots in $v$ are $-e^{\pm h}$ where
$$
 \cosh h=1+\frac{m^2-y^2}{2(1+iy)}.
$$
They coalesce at $v=-1$ at the final point. They and the circle $|v|=1$ stay strictly inside the domain of $B$ throughout the path. To see this, write $\theta/2=\xi-i\eta$ with $\eta\ge0$. Then $2\cos\xi\cosh\eta=1$ and $2\sin\xi\sinh\eta=y$, so $\eta$ increases from zero. At the endpoint $z$ is a root of the discriminant in (A3) and has modulus $1/|x|$. Thus $2\eta\le-\log |x|<2a$ by (A1). In addition
$$
 \cosh|\operatorname{Re}h|
 =\tfrac12(|\cosh h-1|+|\cosh h+1|)
 \le 1+m^2/2,
$$
so $|\operatorname{Re}h|\le 2\operatorname{arsinh}(m/2)<2a$. The three absolute logarithms in (28) are bounded by $2\eta$ and $\eta+|\operatorname{Re}h|$. For $y<m$ the roots are distinct and off the unit circle, since $\operatorname{Re}\cosh h>1$.

Let $b(z)$ be the common value of $B(z,\sqrt z\,v)$ at the two roots. It is analytic near this path including the endpoint. Away from coalescence this follows by simple roots and reflection $v\leftrightarrow 1/v$. At the endpoint an analytic function invariant under that reflection is locally an analytic function of $v+1/v$, by expanding in the even powers of $\log(-v)$. The map from $R$ to $z$ is nonsingular there. In particular
$$
 \frac{B(z,\sqrt z\,v)-b(z)}{D(z,\sqrt z\,v;x)}
$$
has removable singularities at the two roots, including the merger, by division in the variable $v+1/v$. Its integral over $|v|=1$ with normalized angular measure is an analytic function $J(z)$ near the path.

Write $H(z)=\sum_j C(j,0) z^j$. Starting on the real Fourier arc near $\theta=2\pi/3$, integrate $B/D$ on this circle. The integral of $1/D$ was evaluated in (A3)–(A4). Hence by continuation along the path up to the merger,
$$
 H(z)=\frac{b(z)}{(1-x^2)^2\sqrt{p(z)p(1/z)}}+J(z),             \tag{30}
$$
where $p(z)$ is the quadratic polynomial of (A3) and the root is positive on the initial Fourier arc. The [refined axial estimate](axis.md) says that
$$
 H(z)-\frac{E}{\sqrt{p(z)p(1/z)}}
$$
is analytic past this endpoint. In fact choose $|x|<r_0<\sqrt{|x|}$ in the axial remainder, then the difference is analytic in $r_0^2<|z|<r_0^{-2}$. The discriminant has a simple zero at the endpoint. A nonzero analytic numerator of any finite vanishing order divided by its square root cannot be analytic there. Comparison in (30) therefore forces $b(z)\equiv E(1-x^2)^2$ near the endpoint, and all the way back to $R=1$.

On the real arc, $q_z>e^{-3a}$ is equivalent to $\operatorname{arcosh}((1+m^2+R^2)/(2R))<3a$ for $R=|1+z|>0$. The allowed values of $R$ form an interval containing 1 because $2\operatorname{arsinh}(m/2)<2a$. The roots stay simple and inside (28) along this interval. Continue the identity along the upper half of the unit circle and use conjugation on the other half. We have proved $b(z)=E(1-x^2)^2$ wherever (29) is needed.

## 3. Error and asymptotic power

For $q_z>e^{-3a}$, substituting (29) into (27) gives exactly $E(1-x^2)^2/D$ for the singleton part. Where $q_z\le e^{-3a}$, both that part and the proposed replacement have row coefficients bounded by $C_\beta e^{-3a|n|}$ since $A$ is bounded and $cL(1-q_z^2)$ is bounded away from zero. The remaining spectrum obeys the same estimate everywhere. Taking Fourier coefficients in $z$, then using lattice symmetry of the difference, proves (24).

At $(j,n)=(-l,2l)$ the phases cancel. The Green function term of (24) is
$$
 \frac{E(1-x^2)^2}{2\pi}\int_{-\pi}^{\pi}
 \frac{q_{e^{i\theta}}^{2l}}{cL(e^{i\theta})(1-q_{e^{i\theta}}^2)}
 \,d\theta .
$$
Put $f(\theta)=-\log q_{e^{i\theta}}$. Its minima satisfy $R=\min(2,\sqrt{1+m^2})$. For an interior value of $R$ the minima are quadratic because the stationary point in $R$ is nondegenerate and $dR/d\theta\ne0$. At $R=2$ the change in $R$ is quadratic in $\theta$ and the derivative of $f$ in $R$ is negative for $m^2>3$, zero with positive second derivative for $m^2=3$. Thus at each minimum $\theta_i$ we have $f=a+\gamma_i(\theta-\theta_i)^d+o(|\theta-\theta_i|^d)$ with $\gamma_i>0$ and $d$ as in (25). More explicitly, expanding $R=2\cos(\theta/2)$ and then the inverse hyperbolic cosine gives
$$
 \gamma_i=\begin{cases}
 (3-m^2)/(8m\sqrt{1+m^2}),&m^2<3,\\
 1/(64\sqrt3),&m^2=3,\\
 (m^2-3)/(32\sinh a),&m^2>3.
 \end{cases}
$$
Rescaling by $(2l)^{1/d}$ near each minimum and dominating by $e^{-\gamma_i |v|^d/2}$ gives (25), with
$$
 K_\beta=\frac{E(1-x^2)^2}{2\pi}
 \sum_i \frac{\int_{\mathbb R}e^{-\gamma_i v^d}\,dv}
  {cL(e^{i\theta_i})(1-q_{e^{i\theta_i}}^2)} .
$$
The rest of the circle is exponentially smaller by compactness and continuity of $q$.
