# PC-9445. A Yangian test of the entire spin profile through fourth cumulants

**Partial result.** In the half-filled infinite-temperature Hubbard chain at each fixed finite $U>0$, I give an exact sum rule and a scaling inversion. Any continuous integrable limiting spin profile $F$ determines the scaling function of a signed, spatially summed connected four-spin response. In return, its one-sided diagonal determines the **squared cumulative contrast** of $F$. For a nonnegative profile this recovers the whole profile, including both tails. In particular discarding that connected response is inconsistent with *any* such unit-mass profile, including a stationary KPZ profile. This does not rule out KPZ, which need not have vanishing connected responses. I do not compute the cumulants independently or prove convergence.

## Conventions

Set the hopping to one by changing energy and time units. Let
$$
 H=\sum_j h_j+U\sum_j V_j,\quad
 h_j=-\sum_\sigma(c^\dagger_{j\sigma}c_{j+1,\sigma}+\mathrm{h.c.}),
 \quad V_j=(n_{j\uparrow}-1/2)(n_{j\downarrow}-1/2).
$$
The chemical potential shift commutes with our observables. Write $S_i^a=c_i^\dagger\sigma^a c_i/2$ for the three spins $X_i,Y_i,Z_i$, $\omega$ for the product normalized trace, $\chi=\omega(Z_i^2)=1/8$, and use $A(t)=e^{itH}Ae^{-itH}$. Put
$$
 f_t(m)=\omega(Z_0 Z_m(t))/\chi,\qquad
 s_t(m)=\sum_n\operatorname{sgn}(m-n)f_t(n).
$$
The sign at zero is zero. Reflection gives even $f_t$, odd $s_t$. Spin conservation gives $\sum f_t=1$. No positivity of the individual lattice values is assumed. At every finite time the sums converge by finite-range locality. Bessel's inequality on the orthonormal spins $Z_j/\sqrt\chi$ gives $\sum f_t^2\le1$.

For centered variables let $\kappa(A,B,C,D)$ denote the trace of the ordered product minus all three pair products, retaining order inside each pair. For $x<y$ define
$$
\begin{aligned}
 \chi^2 K_t(z-x,z-y)={}&
 \sum_i\operatorname{sgn}(z-i)\sum_{A=X,Y}
 \kappa(X_x,X_y,A_i(t),A_z(t))\\
 &-\sum_i\operatorname{sgn}(x-i)
 \kappa(X_i,Z_x,X_y,Z_z(t))\\
 &-\sum_i\operatorname{sgn}(y-i)
 \kappa(X_x,X_i,Z_y,Z_z(t)).
\end{aligned} \tag{1}
$$
All sums are over the infinite chain **at fixed time**. The sole large-distance spectator can be isolated by localizing the evolved observables (for the first sum move the first two spins to time $-t$). The tracial product property then gives exponential convergence. No uniform truncation at the profile width is assumed.

## The profile criterion

Choose $R=\ell(t)\to\infty$, for example a specified constant times $t^{2/3}$. Along any sequence suppose the signed measures $\sum_m f_t(m)\delta_{m/R}$ converge against smooth compactly supported tests to an even continuous integrable density $F$ of integral one. Define $S(u)=2\int_0^u F(w)\,dw$. On the open half-plane $u>v$,
$$
 \frac1R\sum_{m>n} K_t(m,n)\,\delta_{(m/R,n/R)}
 \ \longrightarrow\ k(u,v)\,du\,dv,
$$
in distributions, with
$$
 k(u,v)=-F(u)(1+S(v))+F(v)(1-S(u)). \tag{2}
$$
In particular define $d(w)=\lim_{\delta\downarrow0} k(w+\delta,w)$ **after** the weak scaling limit. Then
$$
 d=-2FS,\qquad S(u)^2=-2\int_0^u d(w)\,dw,\qquad
 \int_0^\infty d(w)\,dw=-1/2. \tag{3}
$$
These follow by differentiation and normalization. The trace can be taken by first averaging in small boxes strictly inside $u>v$, then approaching the diagonal. A coincident-site fourth moment gives a different observable. If $F\ge0$, its right tail for $u\ge0$ is
$$
 \int_u^\infty F(w)\,dw=
 \tfrac12\left(1-\sqrt{-2\int_0^u d(w)\,dw}\right).
$$
Thus, within the class of such limiting profiles, a necessary and sufficient test for equality to a proposed nonnegative shape in the same width convention is equality of this diagonal function, assuming the actual profile too is nonnegative. For signed profiles (2) still gives the full two-coordinate prediction. The no-factorization consequence concerns the *summed* cumulants. Pointwise local Gaussian approximations alone do not control their sums.

## Exact finite-time identity

Use the [Hubbard spin Yangian](https://arxiv.org/abs/hep-th/9310158), with the following open-chain cutoff:
$$
 Q=\mathcal J+U\sum_{i<j}(X_iY_j-Y_iX_j),\quad
 \mathcal J=\sum_i j_i,\quad
 j_i=-i(c_i^\dagger\sigma^3c_{i+1}-c_{i+1}^\dagger\sigma^3c_i)/2.
$$
In a finite open interval $i[H,Q]$ consists only of bounded endpoint terms. For clarity, the kinetic commutator of $\mathcal J$ telescopes to endpoint densities by the one-particle shift identity. The on-site interaction commutes with every spin. For each hopping bond the spin sum on its two sites commutes with it, canceling every cross term with an external spectator. On that bond direct canonical anticommutation gives
$$
 i[h_i,X_iY_{i+1}-Y_iX_{i+1}]
 =-i[V_i+V_{i+1},j_i].
$$
One can check this on the two-particle subspace, where both sides interchange the normalized spin triplet of weight zero with the symmetric doublon vector, annihilating the orthogonal complement (creation order site first, then up before down). Other particle sectors give zero.

Take the trace of $[Q,X_x X_y Z_z(t)]/i$. At the late insertion one can replace $[Q,Z_z(t)]$ by $[Q,Z_z]\,(t)$ in the thermodynamic limit at fixed time. Indeed the error integrates commutators of the endpoint terms with the evolved local spin and vanishes by [finite-range propagation](https://arxiv.org/abs/math-ph/0603064). Individual spectator sums in the trace converge by the same localization as in (1), uniformly in the cutoff for fixed times. The commutator divided by $i$ of the bilocal sum with $Z_z$ is $\sum_i\operatorname{sgn}(z-i)(X_iX_z+Y_iY_z)$, and with $X_x$ it is $-\sum_i\operatorname{sgn}(x-i) X_iZ_x$.

Put $B_j^A=[\mathcal J,A_j]/i$ and
$$
 E_t(m,n)=\frac{\omega((B_x^X X_y+X_x B_y^X)Z_z(t)
               + X_x X_y B_z^Z(t))}{U\chi^2},
 \qquad m=z-x,\quad n=z-y .
$$
Removing all pairings in the trace gives exactly
$$
 K_t(m,n)=-f_t(m)(1+s_t(n))+f_t(n)(1-s_t(m))-E_t(m,n). \tag{4}
$$
Indeed the early terms before the overall minus give $f_t(m)-f_t(n)$ since $x<y$. In the late sum only $X$ contributes to the cross-time pairings, yielding $s_t(m)f_t(n)+s_t(n)f_t(m)$. All other pairings vanish by the distinct sites or spin isotropy.

## Why the local part disappears

Let $\varphi$ be a smooth test with compact support inside $u>v$. Pair $E_t$ with this test at scale $R$ with the normalization $1/R$ of (2). By translation invariance average over $\lfloor R\rfloor$ choices of $z$. The result is a sum over $x,y,z$ in boxes of size $O_\varphi(R)$ with prefactor $O(1/(UR^2))$. Extend the smooth function $\varphi(c-a,c-b)$ times smooth box cutoffs to a larger periodic cube in $a=x/R,b=y/R,c=z/R$, using cutoffs equal to one on all contributing triples. The Fourier coefficients are absolutely summable independently of $R$. Each mode therefore reduces the three sums to a product of three bounded-coefficient sums of translates of centered, fixed-support operators, the last evolved in time. Box indicators may be included in the coefficients.

Each such single sum has tracial $L^4$ norm $O(\sqrt R)$, unchanged by evolution. In its fourth moment a separated singleton has zero trace by independence, leaving only $O(R^2)$ tuples with no isolated support. All operators are even in the fermions. Hölder with exponents $4,4,2$ bounds each triple by $O(R^{3/2})$, proving a uniform $O_\varphi(1/(U\sqrt R))$ bound for the pairing. This argument requires fixed nonzero interaction.

## Weak convergence of the products

For a smooth compactly supported $g$, oddness reduces the test of $\sum_m s_t(m)\delta_{m/R}/R$ to the positive $m$ sum with $g_o(u)=g(u)-g(-u)$. There
$$
 s_t(m)=\sum_{|n|<m}f_t(n)+ f_t(m).
$$
After summing first over $m$, the test on $f_t(n)$ equals
$\int_{|n|/R}^\infty g_o(u)\,du+O_g(R^{-1})$ on $O_g(R)$ indices and zero outside. This is a smooth even compactly supported test, since $g_o$ is odd. The error vanishes by the $\ell^2$ bound. The limiting pairing is $\int Sg$ by integration in reverse order.

The products in (4) use separate coordinates. Tensor products of the convergent distributions converge against joint smooth tests. For instance on fixed compacts the families are equicontinuous by uniform boundedness on the Fréchet space of tests supported there. Expand a joint test by a smooth periodic Fourier series with separate cutoffs. The equicontinuity bounds give only polynomial growth on the modes, outweighed by rapid decay. Applying this to (4) proves (2).

## Prior work and check

[Our PC-3087 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/5071) used the bilocal charge for width and transient bounds. Equations (1)–(4) instead test the spatial shape at fixed interaction by a three-insertion commutator. Compare [Fava et al.](https://arxiv.org/abs/2005.05984) and [Moca et al., Sec. V.2](https://arxiv.org/abs/2306.11540) for the physical setting and numerical KPZ tests.

Run `python check.py` with NumPy and SciPy. The first test uses a four-site open fermion calculation with all spin and number sectors to check cancellation of the interacting commutator and the endpoint correction to the finite-box Ward identity. A second test checks the sign and normalization of (3) using an analytic trial profile. Neither calculation assumes a Hubbard scaling form.
