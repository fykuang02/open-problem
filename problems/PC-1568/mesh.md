# Appendix M. Uniform spatial error and truncation of the input law

Fix a period $P>0$ and a horizon $T<\infty$, $T\ge0$. On $\mathbb T_P=\mathbb R/P\mathbb Z$ and on its cyclic grid of $N\ge3$ points, respectively, solve

$$
\begin{aligned}
i q_t+q_{xx}+2|q|^2q&=0, & q(0)&=q_0,\\
i\dot v_j+\Delta_h v_j+|v_j|^2(v_{j+1}+v_{j-1})&=0,
& v_j(0)&=q_0(jh),
\qquad h=P/N .
\end{aligned}
$$

Here $\Delta_h f(x)=(f(x+h)-2f(x)+f(x-h))/h^2$ with the analogous grid convention. In terms of the scaled lattice variables, $v_j=u_j/h$. Write $j_h(x)$ for a nearest grid index on the circle, breaking ties by a fixed convention.

**Claim.** Both solutions exist globally. For $0<h\le1$,

$$
\sup_{\|q_0\|_{H^1}\le B}\ \sup_{|t|\le T}\ \sup_{x\in\mathbb T_P}
|v_{j_h(x)}(t)-q(x,t)|\le C_{B,P,T}h^{1/4}.
\tag{M1}
$$

The proof gives an explicit upper bound in (M9) below. This is the spatial error for exact lattice trajectories. It applies to an ensemble calculation in lattice coordinates and requires no linear evolution of scattering data. For unbounded input laws we restrict the initial integrals before discretizing. Section 5 gives the resulting tail bounds.

## 1. Continuum estimates

Set $\kappa_k=2\pi k/P$, $\lambda_k=(1+\kappa_k^2)^{1/2}$ and use

$$
\widehat f_k=P^{-1}\int_0^P f(x)e^{-i\kappa_k x}\,dx,\qquad
\|f\|_{H^s}^2=P\sum_k\lambda_k^{2s}|\widehat f_k|^2,\qquad
A=\left(P^{-1}\sum_k\lambda_k^{-2}\right)^{1/2}.
$$

Thus $\|\widehat f\|_{\ell^1}\le A\|f\|_{H^1}$ and samples use the continuous representative. For integers $s\ge1$,

$$
\|f_1 f_2 f_3\|_{H^s}
\le 3^{s-1} A^2 \sum_{a=1}^3
\|f_a\|_{H^s}\prod_{b\ne a}\|f_b\|_{H^1}.
\tag{M2}
$$

Indeed $\lambda_{k_1+k_2+k_3}\le\sum_a\lambda_{k_a}$ by the triangle inequality. Raise to the power $s$ using convexity, put the weighted factor in $\ell^2$ in each convolution and sum translates against the other two $\ell^1$ factors. Complex conjugation preserves these bounds.

The free group $U(t)=e^{it\partial_x^2}$ acts by phases, hence is strongly continuous and unitary on each $H^s$. For $\|f\|_{H^s},\|g\|_{H^s}\le L$, (M2) and three successive factor replacements bound the Lipschitz constant of $2|f|^2 f$ by $6\cdot 3^s A^2 L^2$ in $H^s$. The map

$$
f(t)\longmapsto U(t)q_0+2i\int_0^t U(t-\tau)|f(\tau)|^2 f(\tau)\,d\tau
$$

is a contraction of the closed ball of radius $L=2\|q_0\|_{H^s}+1$ in $C([-\delta,\delta],H^s)$ into itself if $\delta\,6\cdot 3^s A^2 L^2<1/2$. Restarting gives uniqueness and continuation while the norm stays bounded.

For $H^5$ data the local solution is $C^1$ in $H^3$ by its equation. Define $X=\|q\|_2$, $Y=\|q_x\|_2$. Periodic integration by parts gives

$$
\frac{d}{dt}X^2=2\operatorname{Re}\int\bar q\, i(q_{xx}+2|q|^2q)=0,\qquad
\frac{d}{dt}\left(Y^2-\int |q|^4\right)
=-2\operatorname{Re}\int\overline{(q_{xx}+2|q|^2q)}\,q_t=0.
$$

Integrate the derivative of $|q|^2$ from a point at or below its spatial mean and use Cauchy–Schwarz. This yields

$$
\|q\|_\infty^2\le X^2/P+2XY,\qquad
Y^2\le Y(0)^2+X^4/P+2X^3Y .
$$

For nonnegative $a,b$ put

$$
G(a,b)=a^3+\sqrt{a^6+a^4/P+b^2}.
$$

Solving the quadratic inequality with $\|q_0\|_{H^1}\le B$ gives

$$
Y\le Y_c=G(B,B),\qquad
\|q\|_{H^1}\le H=(B^2+Y_c^2)^{1/2},\qquad
\|q\|_\infty\le S=(B^2/P+2BY_c)^{1/2}.
\tag{M3}
$$

By (M2), the integral equation and Gronwall,

$$
\|q(t)\|_{H^s}\le\|q_0\|_{H^s}
\exp(2\cdot3^s A^2 H^2 |t|),\qquad 1\le s\le5.
$$

At $s=5$ this rules out any finite endpoint of existence. For $H^1$ data use Fourier projections of the initial datum. The projected data have norm at most $B$ in $H^1$. Their full continuum solutions are Cauchy in $C([-T,T],H^1)$ since the difference of any two is bounded there by their initial $H^1$ distance times $\exp(18 A^2 H^2 T)$. This follows by the same integral equation with the $s=1$ Lipschitz bound. Passing to the limit gives the unique global solution, both conservation laws and (M3), since $H^1$ convergence implies uniform convergence in space.

**Correction to the growth estimate.** For $R=\|q_0\|_{H^1}$ the energy argument gives $\|q(t)\|_{H^1}=O_P((1+R)^3)$. The quadratic bound needed below is for the pointwise amplitude. Taking $B=R$ in (M3) gives

$$
\|q(t)\|_\infty^2\le D_P(1+R)^4,\qquad
D_P=P^{-1}+2\left(1+\sqrt{2+P^{-1}}\right),
\tag{M4}
$$

because $G(R,R)\le(1+\sqrt{2+P^{-1}})(1+R)^3$. The proof uses no quadratic bound on the full $H^1$ norm.

## 2. Uniform grid estimates

Write $\mathcal S_h f=(f(jh))_j$, $D_h w_j=(w_{j+1}-w_j)/h$, $\|w\|_{2,h}^2=h\sum_j |w_j|^2$. For $f\in H^1$,

$$
\|\mathcal S_h f\|_{2,h}\le\|f\|_2+h\|f'\|_2,\qquad
\|D_h\mathcal S_h f\|_{2,h}\le\|f'\|_2.
\tag{M5}
$$

On each interval $[jh,(j+1)h]$, $|f(x)-f(jh)|^2\le h\int_{jh}^{(j+1)h}|f'|^2$. Integrate and sum for the error of the piecewise constant left endpoint extension, whose $L^2$ norm is the sample norm. Evaluating at the right endpoint and summing after division by $h$ gives the second bound. For any grid vector,

$$
\|w\|_\infty^2\le P^{-1}\|w\|_{2,h}^2+2\|w\|_{2,h}\|D_h w\|_{2,h}.
\tag{M6}
$$

Indeed, start at a site with $|w_j|^2$ at or below its grid average. Sum absolute increments of the squares along a path of at most one period. They are bounded in total by $h\sum_j |D_h w_j|(|w_j|+|w_{j+1}|)$, giving (M6).

Let $X_h=\|v\|_{2,h}$, $Y_h=\|D_hv\|_{2,h}$ and $W_j=v_{j+1}+v_{j-1}$. On the local ODE trajectory,

$$
\dot v_j=ih^{-2}\big((1+h^2|v_j|^2)W_j-2v_j\big),\qquad
M_h=h^{-1}\sum_j\log(1+h^2|v_j|^2),\qquad
J_h=\sum_j\operatorname{Re}(\bar v_jv_{j+1}).
$$

The sum $\sum_j\bar v_j W_j=2J_h$ is real. Consequently

$$
\dot M_h=(2/h)\operatorname{Re}\sum_j i\bar v_jW_j=0,\qquad
\dot J_h=\operatorname{Re}\sum_j\overline{\dot v_j} W_j
=(2/h^2)\operatorname{Re}\sum_j i\bar v_j W_j=0 .
$$

Each $1+h^2|v_j|^2\le e^{hM_h}$, so the finite dimensional trajectory extends globally. For a bound uniform in the mesh, fix $0<h\le h_0\le1$. Since $x/(1+x)\le\log(1+x)\le x$ for $x\ge0$, (M5) implies

$$
M_h\le X_h(0)^2\le L_0=(1+h_0^2)B^2,\qquad
X_h^2\le e^{hM_h}M_h\le a^2=L_0 e^{h_0 L_0}.
$$

Expanding $Y_h^2$ shows that the conserved quantity $E_h$ has the two expressions

$$
E_h=2M_h/h^2-2J_h/h
=Y_h^2-\frac{2}{h^3}\sum_j\left(h^2|v_j|^2-\log(1+h^2|v_j|^2)\right).
$$

Since $0\le x-\log(1+x)\le x^2/2$, the subtracted term lies between zero and $h\sum_j|v_j|^4$. Hence $E_h\le Y_h(0)^2\le B^2$ and (M6) gives

$$
Y_h^2\le B^2+X_h^4/P+2X_h^3Y_h,\qquad
Y_h\le Y_d=G(a,B),\qquad
\|v\|_\infty\le K=(a^2/P+2aY_d)^{1/2}.
\tag{M7}
$$

Here $K\ge S$. All constants in (M7) hold simultaneously for the whole initial ball. We will only use this grid estimate at a fixed cutoff $B$.

## 3. An explicit comparison with the continuum

Let $p$ be the full continuum solution with initial data projected onto modes $|k|\le m$, $m\ge1$. The projection is made once at time zero. Write

$$
b_m=B/\lambda_{m+1},\qquad
F_s=B\lambda_m^{s-1}\exp(2\cdot 3^s A^2 H^2 T),\quad 2\le s\le5.
$$

Parseval gives $\|p(0)-q_0\|_2\le b_m$ and $\|p(0)\|_{H^s}\le B\lambda_m^{s-1}$. Thus $\|p(t)\|_{H^s}\le F_s$ by Section 1. Both $p,q$ obey (M3). On a pointwise ball of radius $S$, the map $z\mapsto2|z|^2z$ is $6S^2$-Lipschitz by factoring its difference. Duhamel in $L^2$ and Gronwall yield $\|p(t)-q(t)\|_2\le e^{6S^2T} b_m$. By (M5),

$$
\|\mathcal S_h(p(t)-q(t))\|_{2,h}
\le e^{6S^2T}b_m+2hY_c,\qquad
\|\mathcal S_h(p(0)-q_0)\|_{2,h}\le b_m+hB .
$$

For the second estimate the derivative of the initial Fourier tail has norm at most $B$.

Write $\mathcal N_h(w)_j=|w_j|^2(w_{j+1}+w_{j-1})$ and $z=\mathcal S_h p$. The residual $i\dot z+\Delta_h z+\mathcal N_h(z)$ is exactly the sample of

$$
\rho=(\Delta_h-\partial_x^2)p+h^2|p|^2\Delta_h p .
$$

The multiplier $d_h(\kappa)=2(\cos(h\kappa)-1)/h^2$ satisfies $|d_h|\le\kappa^2$ and $|d_h+\kappa^2|\le h^2|\kappa|^4/12$ by the sine bound and Taylor's theorem. Therefore the linear part of $\rho$ and its derivative have $L^2$ bounds $h^2 F_4/12$ and $h^2 F_5/12$. The nonlinear part has $L^2$ norm at most $h^2 S^2 F_2$ and $H^1$ norm at most $3h^2 A^2 H^2 F_3$ by (M2) and $\|\Delta_h p\|_{H^1}\le\|p\|_{H^3}$. By (M5),

$$
\|\mathcal S_h\rho\|_{2,h}\le
\mathcal R_{h,m}=h^2\left[\frac{F_4+hF_5}{12}+S^2 F_2+3h A^2 H^2 F_3\right].
\tag{M8}
$$

This argument samples an already estimated continuous residual and imposes no frequency support condition on $p(t)$ for $t\ne0$.

For grid vectors $v,z$ of sup norm at most $K$, expand $\mathcal N_h(v)-\mathcal N_h(z)$ by first replacing the squared modulus, then the neighbor sum. The respective $\ell^2_h$ bounds are $4K^2\|v-z\|_{2,h}$ and $2K^2\|v-z\|_{2,h}$, using shift invariance. The grid Laplacian is self-adjoint by cyclic summation, so its free group is unitary in this norm. Duhamel for the difference of the two grid equations and (M8) give, with $\tau=|t|$ and $\sigma=\operatorname{sgn}t$,

$$
\|v(t)-z(t)\|_{2,h}
\le b_m+hB+\tau\mathcal R_{h,m}
   +6K^2\int_0^\tau\|v(\sigma s)-z(\sigma s)\|_{2,h}\,ds .
$$

After Gronwall and adding back the sampled continuum difference,

$$
\|v(t)-\mathcal S_hq(t)\|_{2,h}
\le L_{h,m}=e^{6K^2 T}(b_m+hB+T\mathcal R_{h,m})
           +e^{6S^2 T}b_m+2hY_c .
$$

The forward difference of this grid error has norm at most $Y_d+Y_c$ by (M5) and (M7). Apply (M6) and integrate $q_x$ along a shortest arc from $x$ to $j_h(x)h$. The result is

$$
|v_{j_h(x)}(t)-q(x,t)|
\le \epsilon_{h,m}=
\sqrt{L_{h,m}^2/P+2L_{h,m}(Y_d+Y_c)}+\sqrt{h/2}\,Y_c .
\tag{M9}
$$

Take $h_0=1$ and $m=\lfloor h^{-1/2}\rfloor$. Then $b_m\le BP\sqrt h/(2\pi)$ and $F_s=O_{B,P,T}(h^{-(s-1)/2})$. In order, the four terms in (M8) are $O(h^{1/2}),O(h),O(h^{3/2}),O(h^2)$. Thus $L_{h,m}=O(h^{1/2})$ and (M9) proves (M1). For bounding a single mesh one may use $h_0=h$ and any integer $m\ge1$ in (M9).

## 4. Bounded input laws and observables

Let the initial datum be a Borel random variable in $H^1$. The continuum solution map is continuous on each bounded ball by Section 1. The grid solution depends continuously on its initial samples by the ODE and the bounds in Section 2. For a translation invariant input law, uniqueness and translation equivariance preserve homogeneity in the continuum and cyclic shift invariance on the grid. Restricting to $\mathcal A_B=\{R\le B\}$ preserves both symmetries because $R$ is translation invariant. Denote the unnormalized integral by $\mathbb E_B Z=\mathbb E[\mathbf 1_{\mathcal A_B} Z]$.

For any product of $d\ge1$ field values or their conjugates, replace its factors one at a time by the corresponding nearest grid values. The error in $\mathbb E_B$ is at most $d K^{d-1}\epsilon_{h,m}$, uniformly in the positions and times. This covers the mean intensity, the second intensity moment and the correlations

$$
C_{q,B}(r,t)=\mathbb E_B[q(r,t)\overline{q(0,t)}],\qquad
C_{I,B}(r,t)=\mathbb E_B[|q(r,t)|^2|q(0,t)|^2]
$$

of degrees $2$ and $4$, respectively. For a fixed Fourier index $k$, approximate $P^{-1}\int_0^P C(r,t)e^{-i\kappa_k r}\,dr$ by the normalized grid sum with the corresponding lattice correlation. On the cell centered at $jh$ the phase changes by at most $|\kappa_k|h/2$, by periodicity also across the seam. The error is at most

$$
d K^{d-1}\epsilon_{h,m}+K^d|\kappa_k|h/2 .
$$

For intensity laws, let $\phi$ be bounded and continuous on $[0,\infty)$. On $[0,K^2]$ approximate it by a polynomial $p_\eta$ with uniform error at most $\eta$. For instance rescale to $[0,1]$ and take Bernstein polynomials. Their values are expectations at the fraction of successes in $n$ independent Bernoulli trials. The variance is at most $1/(4n)$, so uniform continuity and Chebyshev's inequality give uniform convergence. The case $K=0$ uses a constant. If the polynomial lattice expectation is evaluated to absolute error $\delta$, the total error relative to $\mathbb E_B\phi(|q(x,t)|^2)$ is bounded by

$$
\delta+\eta+\omega_{\phi,[0,K^2]}(2K\epsilon_{h,m}),
$$

where $\omega$ denotes the modulus of continuity on the indicated interval. This compares the tests before taking the approximation limit, so growing polynomial degrees require no mesh bound uniform in degree. For a polynomial observable computed directly one adds its time and arithmetic errors to its spatial bound.

## 5. Unbounded laws with a finite eighth moment

Assume $M_8=\mathbb E(1+R)^8<\infty$. For each $B$ the calculation uses **restricted** initial integrals of the sample polynomials, including the constant polynomial with integral $\mathbb P(\mathcal A_B)$. We assume access to them at the required precision, directly from the prescribed law or via the restricted spectral data in [the inverse argument](inverse.md). If conditional moments are supplied, multiply them by this probability, with zero contribution for a null event. We do not infer these integrals from unrestricted field moments.

First take the mesh, polynomial and time approximation errors to zero at fixed $B$. Then send $B$ to infinity. Indeed (M4) bounds the discarded part of any degree $1\le d\le4$ product by

$$
D_P^{d/2}\mathbb E\!\left[\mathbf 1_{\{R>B\}}(1+R)^{2d}\right]\longrightarrow0
$$

by dominated convergence. This estimate is uniform in space and time, so it also works for normalized Fourier integrals. For bounded intensity tests the error is at most $\|\phi\|_\infty M_8/(1+B)^8$. No expectation of a mesh bound growing exponentially in $B$ is taken.

For homogeneous laws a known upper bound on $M_8$ even gives explicit rates for the discarded products. Let $\mathcal T_B=\{R>B\}$. Translation invariance of the restricted law, Tonelli's theorem, conservation of mass and (M4) give

$$
\begin{aligned}
\mathbb E[\mathbf 1_{\mathcal T_B}|q(x,t)|^2]
&=P^{-1}\mathbb E[\mathbf 1_{\mathcal T_B}\|q_0\|_2^2]
\le \frac{M_8}{P(1+B)^6},\\
\mathbb E[\mathbf 1_{\mathcal T_B}|q(x,t)|^4]
&=P^{-1}\mathbb E\left[\mathbf 1_{\mathcal T_B}\int_0^P |q(y,t)|^4\,dy\right]\\
&\le P^{-1}D_P\,\mathbb E[\mathbf 1_{\mathcal T_B}(1+R)^6]
\le \frac{D_P M_8}{P(1+B)^2}.
\end{aligned}
\tag{M10}
$$

Hölder's inequality on the restricted measure gives the same bounds for products of two and four factors, respectively, including separated points. Thus (M10) also controls the missing correlations and their individual Fourier coefficients. The normalized fourth moment $\mathbb E|q|^4/(\mathbb E|q|^2)^2$ follows by taking the ratio after computing the two full moments whenever the mean intensity is positive.

The bounded tests in Section 4 determine the intensity probability measure, including atoms, by weak convergence. For a density readout use the tests $\phi_{y,\alpha}(s)=\alpha/(\pi((y-s)^2+\alpha^2))$ at fixed $\alpha>0$. Complete all preceding limits before letting $\alpha\downarrow0$. The kernels integrate to one and their mass outside any fixed neighborhood of zero vanishes, giving weak recovery by dominated convergence against bounded continuous functions. If the law has a density $g$, extend it by zero to the real line. At a Lebesgue point $y$, put $F(r)=\int_{-r}^r|g(y-z)-g(y)|\,dz=o(r)$. For any $\xi>0$ choose $r_0$ so that $F(r)\le\xi r$ up to $r_0$. Integration by parts against the decreasing radial kernel $k_\alpha(r)=\alpha/(\pi(r^2+\alpha^2))$ bounds the local convolution error by $\xi\int_0^{r_0}k_\alpha(r)\,dr\le\xi/2$. Outside this interval the error is bounded by $k_\alpha(r_0)\|g\|_1+2|g(y)|\int_{r_0}^\infty k_\alpha(r)\,dr$, which tends to zero. This proves the asserted density limit where applicable. No existence of a density or convergence of all untruncated high moments is required.

