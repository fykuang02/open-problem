# Two-scale phonon diffusion by inverse occupations and compensated compactness

For [PC-7156](https://openrsi.foundation/openrsi-physics/commons/p/PC-007156/) I prove strong convergence for both targets on the periodic spatial interval, **conditional on uniform positive lower and finite upper kinetic bounds**. The amplitude in the linear limit can tend to zero at any rate relative to the Knudsen parameter. The bounds and existence of kinetic solutions on the macroscopic time interval are not proved here. No uniform derivative bounds on these solutions or bounded collision row masses are required.

See [Germain, La and Menegaki, Section 9](https://arxiv.org/abs/2606.01358) for the limits and [Bricmont and Kupiainen](https://arxiv.org/abs/math-ph/0703014) for a result in higher dimensions. The spatial compactness argument uses the [Murat–Tartar div-curl lemma](https://media.accademiaxl.it/memorie/S5-VXXIX-P1-2-2005/Tartar395-453.pdf).

## Assumptions and result

Use normalized torus measures, $\psi=(1,\omega)^T$, $v=\omega'$ and $\Delta u=u_0+u_1-u_2-u_3$. Assume $\omega$ is even and smooth, $v\ne0$ almost everywhere and $1,\omega$ are independent, as for the stated pinned example. Write $F_a=(a\cdot\psi)^{-1}$ where $a=(\gamma,\beta)^T$ has positive denominator. Use the symmetric four-wave measure $d\Gamma$ including the scattering weight, with absolutely continuous coordinate marginals in the sense that null sets pull back to null sets. Use the detailed-balance form
$$
 \int \phi C(f)\,dk=\tfrac14\int \Pi f\, \Delta\phi\,\Delta(1/f)\,d\Gamma,
 \qquad \Pi f=\prod_{j=0}^3 f_j .
$$
Here $\Delta\psi=0$. Use the densely defined closed collision form on $\mathcal V=\{u\in L^2:\Delta u\in L^2(d\Gamma)\}$ and assume the gap
$$
 \|u-\mathcal P u\|_2^2\le C\|\Delta u\|_2^2,
 \qquad \mathcal P=\operatorname{proj}_{\operatorname{span}\psi}.
$$
This is the stated linearized gap in inverse variables: at the constant occupation 1 the form of the negative linearization is $\|\Delta u\|^2/4$. At any other bounded positive equilibrium the weights are equivalent and multiplication by $F_a$ identifies the quotient norms. The form is closed by almost-everywhere subsequence convergence and the marginal hypothesis.

Let $h\downarrow0$ and solve $h^2\partial_t f+h v\partial_x f=C(f)$ on a fixed interval $[0,T]$. Assume the weak formulation against $\mathcal V$ tests, conservation laws, $0<c\le f\le C$ uniformly and the entropy inequality at almost every time with dissipation
$$
 \mathcal H(f)=\iint[f/F_*-1-\log(f/F_*)]\,dk\,dx,\qquad
 \mathcal H(f(t))+\frac1{4h^2}\int_0^t\int\!\int
                 \Pi f\,|\Delta(1/f)|^2d\Gamma\,dx\,ds\le\mathcal H(f(0)).
$$
Here $F_*=F_{a_*}$ is spatially constant. The inequality is equality for sufficiently regular solutions by testing with $1/F_*-1/f$. Denote amplitude by $s$ (distinct from the integration variable).

* Nonlinear case $s=1$. Prepare $f(0)\to F_{a_{\rm in}(x)}$ in $L^2$. Then $f\to F_{a(t,x)}$ strongly in spacetime $L^2$ on any such interval carrying a smooth positive solution of
$$
 \partial_t m(a)+\partial_x(K(a)\partial_x a)=0,\qquad m(a)=\int\psi F_a\,dk.       \tag{1}
$$
* Linear case $s=s(h)\to0$, $s>0$. Prepare $(f(0)-F_*)/s\to-F_*^2\psi^T b_{\rm in}$ in $L^2$ with bounded initial profile. Then $(f-F_*)/s\to-F_*^2\psi^T b$ strongly in spacetime $L^2$, where
$$
 A_*\partial_t b=K(a_*)\partial_x^2 b,\qquad A_*=\int F_*^2\psi\psi^T dk.         \tag{2}
$$
This includes $s=\epsilon$, $h=\epsilon^B$ for every $B>0$.

For relative perturbations $f=F_a(1+g)$ let $L_a g=F_a^{-1} C'(F_a)[F_a g]$. In form notation
$$
 \langle u,-L_a g\rangle=\tfrac14\int \Pi F_a\,\Delta(u/F_a)\Delta(g/F_a)d\Gamma .
$$
The transport matrix in both statements is
$$
 K_{ij}(a)=\langle vF_a\psi_i,(-L_a)^{-1}vF_a\psi_j\rangle                         \tag{3}
$$
on the complement of the kernel. Parity gives orthogonality to $F_a\psi$. This matrix is positive definite since $v\ne0$ almost everywhere. On compact positive parameter sets it is smooth and uniformly elliptic. Indeed in variables $g/F_a$ the form acts on the fixed quotient $\mathcal V/\operatorname{span}\psi$, where the gap gives coercivity. The weights and the right hand sides vary smoothly in operator norm. Local inversion by a Neumann series proves smoothness.

## Microscopic remainder and macroscopic compactness

Write $u=(f-F_*)/s$, $q=(1/f-1/F_*)/s$. By the uniform bounds, $\mathcal H(f(0))=O(s^2)$ and $u,q$ are bounded in $L^\infty_t L^2_{x,k}$. The gap gives
$$
 q=\psi^T b_h+h r_h,\qquad
 \|r_h\|_{L^2_{t,x}\mathcal V}\le C .
$$
We can and do choose the coefficients so $a_h=a_*+s b_h$ lies in a common compact convex positive parameter set. Here are details of this adjustment. First project $1/f$ onto the invariants. The resulting function $p$ ranges over a compact family of smooth functions. Whenever its distance in $L^2$ from $1/f$ is small enough, it is pointwise between $1/(2C)$ and $2/c$: otherwise a uniformly sized interval violates the original bounds by a fixed margin, by equicontinuity. Else replace $p$ by $1/F_*$. This replacement increases the approximation error by at most a constant factor, and leaves the collision difference unchanged. Enlarge the fixed parameter set to include $a_*$. Consequently $b_h$ is bounded in spacetime $L^2$. Exactly,
$$
 u=(F_{a_h}-F_*)/s-h f F_{a_h}r_h,\quad
 J_h=h^{-1}\int v\psi u\,dk=-\int v\psi f F_{a_h}r_h\,dk .
$$
The equilibrium flux vanishes by parity. Hence $J_h$ is bounded in $L^2$ and $m_h=\int\psi u\,dk$ satisfies $\partial_t m_h+\partial_x J_h=0$.

For each fixed $\phi\in\mathcal V$,
$$
 h\partial_t\int\phi u+\partial_x\int v\phi u
        =\tfrac14\int \Pi f\,\Delta\phi\,\Delta r_h\,d\Gamma                       \tag{4}
$$
with right side bounded in $L^2_{t,x}$. In coordinates $(t,x)$ pair one component $(m_{h,i},J_{h,i})$ with $(\int v\phi u,-h\int\phi u)$. The former has zero divergence and the latter has curl bounded in $L^2$, hence precompact locally in $H^{-1}$. The div-curl lemma gives distributional convergence of their scalar product to the product of weak limits along weakly convergent subsequences. The term multiplied by $h$ vanishes in $L^1$. The range $v\mathcal V$ is dense in $L^2$ by boundedness of $v$, density and absence of a positive-measure zero set. Approximate $\psi_i$ by $v\phi$ in that range. Cauchy–Schwarz controls the product error uniformly. Thus $m_{h,i}^2$ tends distributionally to the square of the weak limit. This yields strong local $L^2$ convergence, extending to both temporal endpoints by the $L^\infty_t L^2_x$ bound.

The moments differ from $(m(a_h)-m(a_*))/s$ by $O(h)$ in $L^2$. The negative Jacobian $A(a)=\int F_a^2\psi\psi^T$ is uniformly positive definite on the convex parameter set. Thus at $s=1$ inverse Lipschitz continuity gives strong convergence of $a_h$, hence of $f$. At $s\to0$, $a_h\to a_*$ in measure and
$$
 (m(a_h)-m(a_*))/s=-\left(\int_0^1 A(a_*+\xi s b_h)d\xi\right)b_h .
$$
The matrices in parentheses have uniformly bounded inverses converging in measure to $A_*^{-1}$. Applying them to the strongly converging moment quotients gives strong convergence of $b_h$ to $b$. The analogous equilibrium difference identity and the remainder bound give strong convergence of $u$. This step requires no comparison of $s$ and $h$.

## Identifying the flux

Write $F$ for the limiting equilibrium and $U$ for the limit of $u$. Pass to a subsequence with almost everywhere convergence of $f$ and weak convergence of $r_h$ in $L^2_{t,x}\mathcal V$ to $r$. The coordinate marginal property transfers convergence to the four entries on the resonance set. Thus the bounded product weights times any fixed square-integrable test converge strongly by dominated convergence. Passage in (4) gives
$$
 \partial_x\int v\phi U\,dk
   =\tfrac14\int \Pi F\,\Delta\phi\,\Delta r\,d\Gamma .                           \tag{5}
$$
In particular $a$ in (1), or $b$ in (2), belongs to $L^2_t H^1_x$. Indeed choose two fixed tests with $v\phi_i$ sufficiently close to $\psi_i$. The map taking the equilibrium parameters to those two moments has Jacobian uniformly close to $-A$, hence is inverse Lipschitz on the convex set, and its output has square-integrable derivative by (5). The linear case uses the analogous constant matrix.

Put $y=a$ or $b$. Then $\partial_x U=-F^2\psi^T\partial_x y$. In (5) use $\phi=z/F$ pointwise in $(t,x)$ for the form domain of $-L$. This is legitimate by first taking (5) for a countable dense set in the separable graph space $\mathcal V$ and extending at almost every point. It gives
$$
        (-L)(F r)=-vF\psi^T\partial_x y .
$$
The undetermined kernel component is even. The weak flux limit is $-\int v\psi F^2 r\,dk=K\partial_x y$. Passing in conservation including the initial data gives (1) and (2). This explains the absence of a cubic drift even for arbitrarily large $B$.

## Uniqueness on the stated intervals

The constant-coefficient equation has uniqueness by its energy identity. For (1) compare the weak limit $a$ to a smooth solution $z$ with the same initial density on a compact positive parameter range. Enlarge the compact convex range if needed. Denote $\Phi(a)=\int\log(a\cdot\psi)\,dk$, so $\nabla\Phi=m$ and $\nabla^2\Phi=-A$. Then
$$
 E=\int[\Phi(a)-\Phi(z)-(a-z)\cdot m(a)]\,dx\asymp\|a-z\|_2^2 .
$$
Writing $d=a-z$ and differentiating gives
$$
 E'=-\langle d,\partial_t m(a)-\partial_t m(z)\rangle+
 \int\left[\partial_t z\cdot(m(a)-m(z))-d\cdot\partial_t m(z)\right]dx .
$$
The last integral is $O(E)$ by Taylor expansion and symmetry. The first term is
$-\int d_x^T[K(a)d_x+(K(a)-K(z))z_x]dx$, bounded above by $C E$ by ellipticity, smoothness and Young's inequality. For the chain rule, $m(a)$ lies in $L^2_t H^1_x$ with time derivative in $L^2_t H^{-1}_x$ and hence has continuous $L^2_x$ traces. The integrand as a function of the density has derivative $-d$ on the compact image by the smooth local inverse. Extend it smoothly to a neighborhood with cutoff and use time mollification. The gradients converge in $L^2_t H^1_x$ by bounded second derivatives, strong convergence in this space and dominated convergence on the fixed limiting spatial derivative. This justifies the duality pairing and trace evaluation. Gronwall now yields coincidence and removes the subsequence.

Run `python -I -B -X utf8 check.py` with NumPy for an [algebra check](output.txt) on a discrete resonant model. It tests the sign, kernel, two response matrices and inverse-variable identity. The proof above is independent of that model.
