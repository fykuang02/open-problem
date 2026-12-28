# A resonant cube-root cusp in the integrated rapidity profile

Partial result for [PC-10191](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10191). The result is a prediction **inside forced Euler generalized hydrodynamics**, plus a bound on the diffusive current evaluated on these profiles. It concerns two filled rapidity intervals, with an optional smooth rounding of their edges. It gives neither a microscopic hydrodynamic limit nor a test of deviations from hydrodynamics.

## 1. Predictions and conventions

Let $\hbar=m=1$ and let $x$ have period $2\pi$. For a physical trap $A\cos(2\pi X/\ell)$ use $x=2\pi X/\ell$ and $t=2\pi t_{\rm phys}/\ell$. The period $\ell$ can be arbitrarily large at fixed density. Initially the filling is spatially uniform on the two seas
$$
 [-b,-a]\cup[a,b],\qquad 0<a<b .
$$
Thus the center magnitude is $(a+b)/2$ and the peak width is $b-a$. We study
$$
 P(\lambda,t)=\frac1{2\pi}\int_0^{2\pi}\rho(x,\lambda,t)\,dx,\qquad
 \widehat P(k,t)=\int e^{-ik\lambda}P(\lambda,t)\,d\lambda .
$$

**Result.** Fix $a,b$. For every **finite** repulsion $c>0$ outside at most a discrete set depending on $a,b$ (including all sufficiently large $c$ in the result), and then every sufficiently small $A>0$, the following happens before any breaking of the edge graphs.

* At any fixed generic time, the four initial jumps open into pairs of ordinary square-root edges. The Fourier **amplitude** has order $k^{-3/2}$ in band RMS. One can take any fixed $0<t<T$ independent of $A$.
* Near the first transit time $T=2\pi/v_b$ of the fastest initial dressed edge there is a time
$$
 t_c=T+A\tau_*(c)+O_c(A^2),\qquad
 T=\frac{2\pi}{b}\left(1+\frac{2(b-a)}{\pi c}+O(c^{-2})\right),
 \qquad \tau_*(c)=-\frac{2\pi}{b^3}+O(c^{-1}).
 \tag{1}
$$
There the two outer edges each generate a **cube-root** singularity of $P$ and the band RMS amplitude has order $k^{-4/3}$. This comes from a change from two to four extrema per outer graph. The rapidity scale at this special time is $A^2$, compared with $A$ at generic times.
* Rounding each initial edge over a scale $\delta$ cuts off the cubic asymptotic at $k\delta$ of order one, with explicit form factor (8). In particular the range $A^{-2}\ll k\ll\delta^{-1}$ survives in the sharp limit $\delta\ll A^2$. Detuning time by order $A(kA^2)^{-2/3}$ gives an Airy crossover. The two width parameters $b-a$ and $\delta$ play different roles.

At a possible exceptional coupling we still prove an enhancement at some $t_c=T+O_c(A)$, with amplitude of order either $k^{-4/3}$ or $k^{-5/4}$ for the sharp preparation. The second possibility corresponds to fourth-order stationarity. The Airy formula and its uniform detuning window above are only asserted in the nonexceptional case.

Here band RMS at $K$ means $(K^{-1}\int_K^{2K}|\widehat P(k,t)|^2dk)^{1/2}$. The limiting powers quoted for sharp edges are at fixed small $A$. They are not claims about a universal inverse-square spectrum. The initial sharp profile itself has high harmonics. The new features are the exponents, the transit-time change of singularity and its resolution by edge rounding. No lower bound on a turbulent cascade follows.

[Chen, #7559](https://github.com/OpenRSI-Foundation/physics-commons/issues/7559) numerically studied smooth Gaussian peaks in diffusion-corrected GHD and discussed a free trapping criterion. The resonant mechanism here occurs at arbitrarily weak trap strength without trapping the centers in the free model. For the hard-rod motivation see [Biagetti, Cecile and De Nardis](https://arxiv.org/abs/2307.05379). Our starting equations use [forced GHD](https://arxiv.org/abs/1611.08225), [zero-entropy edge dynamics](https://arxiv.org/abs/1704.04151) and the [trapped-gas diffusion formula](https://arxiv.org/abs/2007.04861).

## 2. A controlled expansion of the moving edges

Write $r^0=(-b,-a,a,b)$ and $\sigma_j=(-1)^j$ for $1\le j\le4$. Let $w$ be a smooth even probability density supported in $[-1,1]$. With $du$ on that interval set
$$
 n(\lambda)=\sum_j\sigma_j\int w(u){\bf1}_{\lambda<r_{j,u}}du,\qquad
 r_{j,u}(x,0)=r_j^0+\delta u .
$$
At $\delta=0$ drop the auxiliary label. Use
$$
 K(\theta)=\frac{c}{\pi(c^2+\theta^2)},\quad
 D=(1-Kn)^{-1}1,\quad U=(1-Kn)^{-1}\lambda,\quad
 v=U/D,\quad \rho=nD/(2\pi).
$$
Here $K$ denotes convolution, $n$ multiplication, and the bare kinetic energy is $\lambda^2/2$. All dressing is local in $x,t$. Each level satisfies
$$
 \partial_t r_{j,u}+v(r_{j,u})\partial_x r_{j,u}=A\sin x.             \tag{2}
$$
This gives the forced filling equation by differentiating the indicators, also distributionally at zero rounding. Dressing then gives the conservative equation $\rho_t+(v\rho)_x+A\sin x\,\rho_\lambda=0$. Indeed, for $F=A\sin x$, $(1-Kn)(D_t+U_x+F D_\lambda)=K[D(n_t+v n_x+F n_\lambda)]$ by integration by parts. All products with moving interfaces use the smooth dressed factors.

For clarity the perturbations below are uniform on a fixed interval $0\le t\le T_0$, say $T_0=4\pi/b+1$, for $1/c$, $|A|$, $|\delta|$ sufficiently small. Here are local-existence and differentiability details.

1. Take all edges in fixed disjoint small neighborhoods of their initial values and all spectral arguments in a slightly larger compact interval. Write each integral in $Kn$ as a weighted sum of integrals between the two endpoints of each sea at label $u$. After affine changes to fixed integration intervals these formulas are smooth in the endpoint functions with the supremum norm, as maps applied to smooth spectral functions (allowing one more spectral derivative per differentiation). The kernel and every fixed derivative in the spectral argument are $O(1/c)$ there. The inverse exists by a convergent Neumann series and $D\ge1$. Smooth dependence to any fixed order follows also by differentiating the multiple integrals in that series. At fixed order $m$ the $l$-fold term is bounded by $C_m(1+l)^{2m}(C/c)^l$ on shrinking the neighborhood if needed. Hence the velocities, including evaluations on the graphs, are smooth maps of the label functions with bounded derivatives, also at $1/c=0$.
2. Freeze the velocities at the last iterate of (2) and solve by periodic characteristics, starting with constant graphs. The $C^0$ displacement from initial values is at most $|A|T_0$. If the previous slopes have supremum $M$, the next slopes are bounded by $|A|T_0 e^{C M T_0}$, so all are at most $2|A|T_0$ for small enough $|A|$. The difference of two successive iterates in supremum norm is bounded by $2C|A|T_0^2$ times the preceding difference, hence converges geometrically. For the $m$th spatial derivative, differentiating transport leaves the new highest derivative times a coefficient bounded by $C_m|A|$, the previous highest derivative times a coefficient bounded by $C_m|A|$, and bounded lower products. Integration and induction give uniform bounds through any prescribed finite order for sufficiently small $A$. Interpolation gives convergence through one fewer order. Differentiating in parameters gives the same transport with an extra bounded linear term from the derivative of the speed times the slope. Difference quotients converge by subtraction, the mean value formula and Gronwall, using one spare spatial derivative at each step. This supplies the joint Taylor expansions, including spatial derivatives used below. For a fixed small choice of parameters, higher spatial regularity also follows successively from the linear highest-derivative estimate in integral form by Gronwall.
3. At fixed label the common field $v(x,t,\lambda)$ is smooth. Along the corresponding characteristic, $\partial_u r$ evolves by multiplication by $-v_\lambda\partial_x r$, so $\partial_u r/\delta$ is positive and bounded above and below, with smooth extension to zero. At $\delta=0$ one has
$$
 r_{j,u}=r_j+\delta u\,L_j(x,t)+O(\delta^2),\qquad
 L_j=\exp\left(-\int_0^t v_\lambda(x_s,s,r_j)\,\partial_x r_j(x_s,s)\,ds\right) .
 \tag{3}
$$
Indeed changing the sign of $\delta$ and reflecting the label leaves the common field unchanged. Its first parameter derivative is zero. The integral is along the unrounded characteristic ending at $x$.

At $A=0$, $\delta=0$, denote the velocities by $v_j$, with $v_b=v_4$. They tend to $r_j^0$ at $c=\infty$. Uniform expansion of the kernel gives $D=1+2(b-a)/(\pi c)+O(c^{-2})$, $U=\lambda+O(c^{-2})$ by symmetry. This proves the expansion of $T$.

## 3. Loss of the first harmonic and recovery of a second

First take $\delta=0$. Write $\mathcal V_i(r)$ for the endpoint velocity with the given four sharp edges, including evaluation at $r_i$. Write $V_{ij}=\partial_{r_j}\mathcal V_i(r^0)$. Expansion of (2) by transport gives
$$
 r_i=r_i^0+A f_i + A^2 h_i+O(A^3),\quad
 f_i(x,t)=\frac{\cos(x-v_i t)-\cos x}{v_i},
$$
$$
 h_i(x,t)=-\sum_j V_{ij}\int_0^t
 (f_j\,\partial_x f_i)(x-v_i(t-s),s)\,ds.                           \tag{4}
$$
In particular the half width away from transit is $2A|\sin(v_i t/2)/v_i|+O(A^2)$. For fixed $0<t<T$ all four sinusoids are nonzero since the inner velocities have smaller absolute value. The two extrema of each are simple and persist. At $T$ the first-order term vanishes identically on the two outer graphs. For bounded $\tau$ define
$$
 g(x,\tau)=\frac{r_4(x,T+A\tau)-b}{A^2}
 =\tau\sin x+Q(x)+O(A),\qquad Q=h_4(x,T).                             \tag{5}
$$
This extends smoothly to $A=0$. The function $Q$ is constant plus a second harmonic by (4). In the free limit $V_{4j}={\bf1}_{j=4}$, $v_4=b$, and integration over a full period gives
$$
 Q(x)=B\sin(2x),\qquad B=\frac{2\pi/b}{2b^2}.
$$
Thus at $A=1/c=0$, $\tau=-2B$, the spatial derivative $g_x$ has a double zero at zero, $g_{xxx}=-6B$ there, and $g_{x\tau}=1$. Its two other zeros have $\cos x=-1/2$ and are simple. The implicit function theorem on $(g_x,g_{xx})$ gives an exact point $(x_c,\tau_c)$ of double stationarity, with $\tau_c=\tau_*(c)+O_c(A)$, $\tau_*(c)=-2B+O(c^{-1})$. This gives (1) with $t_c=T+A\tau_c$ at large $c$. For $\tau$ slightly below $\tau_c$ there are two simple extrema and slightly above there are four, by the signs of the two displayed derivatives and compactness away from the old zeros. Symmetry gives $r_1(x,t)=-r_4(-x,t)$. The two inner edges have ordinary extrema throughout a neighborhood of this event.

At a simple extremum of an edge the occupied length changes by a nonzero constant times the square root of the distance in rapidity on one side. At $(x_c,t_c)$ the inverse of the edge graph instead has a real cube-root term. Its coefficient in $P$ is nonzero because the local occupied-length coefficient has magnitude $(6/|r_{4,xxx}|)^{1/3}$, multiplied by $D(x_c,t_c,r_4)/(4\pi^2)>0$. The other portions of the same edge can add at most square-root terms and smooth terms. At the generic times with only two extrema per edge their levels are distinct on each edge, and different edges stay separated.

**Extension in the coupling.** At fixed $c>0$ use any $T_0>T+1$. The solution estimates in Section 2 apply with constants depending on $c$. On the compact rapidity interval $I$ the operator $Kn$ has supremum norm at most $\sup_{\theta\in I}\int_I K(\theta-y)dy<1$. This also gives smooth dependence in the endpoint functions. More explicitly, on $C^m(I)$ the inverse is bounded for each $m$ since the integral is smoothing after the first application. Derivatives through a fixed order $l$ of the endpoint integrals as an operator on $C^m(I)$ are continuous in operator norm for $m>l$ by evaluation at moving endpoints. For fixed sharp endpoints dependence on $c$ is real analytic by local analytic inversion. Dressing also proves that velocity increases strictly. In fact,
$$
 D(\theta)v'(\theta)=1+\int K'(\theta-y)n(y)D(y)(v(y)-v(\theta))\,dy .
$$
At any first loss of strict derivative positivity on $I$ in continuation from $1/c=0$ the integral would be nonnegative everywhere, so the derivative would still be strictly positive. This compact-interval argument suffices since $n$ is supported in $I$. Parity of the initial filling then gives $0<v_3<v_4$.

Write $Q=q_0+p\sin(2x)+q\cos(2x)$. The coefficient $p$ from (4) is real analytic in $c>0$ and tends to $B>0$, so its zeros are isolated. In fact $q>0$ at every finite coupling. To see this, set $u_j=v_j/v_b$. Integration over the transit gives the closed coefficient
$$
 v_b^3(p+iq)=\pi V_{44}
 +\sum_{j=2,3} \frac{V_{4j}(e^{-2\pi i u_j}-1)}
 {2i u_j(1-u_j)(2-u_j)} .
$$
Indeed the coefficient of the second harmonic in (4), in the convention $\operatorname{Im}[(p+iq)e^{2ix}]$, uses the integral of $e^{i(1-u_j)z}-e^{i(2-u_j)z}+e^{2iz}-e^{iz}$ over $0\le z\le2\pi$, multiplied by $V_{4j}/(2u_j v_b^3)$. The $j=1$ term integrates to zero. Differentiating the dressing at fixed observation rapidity $b$ gives for $j\ne4$
$$
 V_{4j}=\sigma_j K^{\rm dr}(b,r_j^0)\frac{D(r_j^0)}{D(b)}(v_j-v_b),
 \qquad K^{\rm dr}=(1-Kn)^{-1}K .
$$
Every kernel in this Neumann series is positive. Thus $V_{42}<0$, $V_{43}>0$, and the two imaginary parts are strictly positive since $u_2<0<u_3$ and $0<|u_j|<1$ for the inner edges.

For $p\ne0$ the double-stationarity equations at $A=0$ require $\cos x\ne0$. Eliminating $\tau$ gives $\cos x\,Q''+\sin x\,Q'=0$, or
$$
 p(\tan^3 x+3\tan x)+2q=0.
$$
There are exactly two possible $x$ modulo $2\pi$, differing by $\pi$. They give opposite nonzero times $\tau=-Q'/\cos x$ since the nonconstant second harmonic cannot have $Q'=Q''=0$. At the negative time $\tau_*(c)$, $g_{xxx}=3\tau_*(c)\cos x$ is nonzero, and $g_{x\tau}=\cos x\ne0$. There are two simple extrema for very negative $\tau$, and four at zero. The single negative transition thus has one double stationary point and two simple ones. The implicit-function and compactness arguments above apply at this $c$. We do not need to decide whether $p$ actually has zeros.

**If $p=0$.** The limiting derivative is $\cos x(\tau-4q\sin x)$. Near $\tau=-4q$ there is a transition from two to four extrema, via a triple zero of this derivative at $x=3\pi/2$ with $g_{xxxx}=-12q$. Fix a small time interval bracketing this value of $\tau$. At sufficiently small $A>0$ the counts at its two ends persist. Therefore some intermediate $\tau$ has a nonsimple zero of $g_x$, by compactness and persistence of simple zeros. All nonsimple zeros in this interval must lie near $3\pi/2$, since the only other limiting zero outside that neighborhood is simple. In this neighborhood $g_{xxxx}$ stays strictly negative, so by Rolle's theorem there are at most three zeros of $g_x$ counted with multiplicity. At the transition there is just one nonsimple zero, of multiplicity two or three. In the latter case the inverse length develops a one-sided fourth-root term of nonzero magnitude. This gives the exceptional alternative stated above.

## 4. Fourier amplitude, time detuning and rounding

Let $\chi$ be a smooth cutoff supported near $b$, identically one around all the outer positive edge levels under discussion and separated from all other edges. Write $\widehat P_+$ for the transform after multiplication by $\chi$. Integration by parts in rapidity gives
$$
 \widehat P_+(k,t)=\frac{i}{4\pi^2 k}\int dx\int w(u)
 D(x,t,r_{4,u})e^{-ik r_{4,u}}du+O(k^{-2}),\qquad k>0 .                \tag{6}
$$
Indeed each label contributes a single interval endpoint and the twice differentiated smooth integrands are bounded uniformly. For the other edges insert their respective signs. Partitioning the full support this way leaves a smooth remainder. At simple extrema stationary phase gives the $k^{-3/2}$ terms. The squared band average adds their positive diagonal contributions at leading order because the levels are distinct and cross terms gain one power by integration.

At a sharp isolated stationary point of order $d=3$ or $4$, the local integral in (6) instead has order $k^{-1/d}$. Indeed a smooth real coordinate change reduces the phase to its central value plus $\pm y^d$ with nonzero Jacobian, by factoring out the power of the displacement. The leading integral over the real line is $2\Gamma(1/d)/d$ times $\cos(\pi/(2d))$ for odd $d$ or $e^{\mp i\pi/(2d)}$ for even $d$, by exponential regularization. The reflected contribution has the opposite nonzero central rapidity, so band averaging gives the stated powers also at a possible exceptional coupling.

For fixed nonexceptional sharp trap parameters write
$$
 R(x,t)=r_4(x,t),\quad \beta=g_{xxx}(x_c,\tau_c),\quad
 H=g_{x\tau}(x_c,\tau_c),\quad \alpha=(2/|\beta|)^{1/3},\quad M=kA^2 .
$$
Let $M\to\infty$, $t=t_c+A s M^{-2/3}$ and $k\delta=\xi$. Uniformly for $s,\xi$ in compact sets with $\xi\ge0$, put $R_c=R(x_c,t_c)$, $D_c=D(x_c,t_c,R_c)$ and $L_c=L_4(x_c,t_c)$ in the unrounded solution. Then
$$
 \widehat P_+(k,t)=
 \frac{i e^{-ik R(x_c,t)}D_c}{4\pi^2 k M^{1/3}}
 \left[ 2\pi\alpha\,{\rm Ai}(\operatorname{sgn}(\beta)\alpha H s)
 \,\widehat w(\xi L_c)+o(1)\right].                                  \tag{7}
$$
Here $\widehat w(y)=\int e^{-iyu}w(u)du$. At the exact transit bifurcation with sharp preparation,
$$
 \widehat P(k,t_c)=
 2 C_* k^{-1} M^{-1/3}\sin(k R_c)+o(k^{-1}M^{-1/3}),\qquad
 C_*=\frac{D_c\alpha\,{\rm Ai}(0)}{2\pi}>0.                           \tag{8}
$$
With rounding and bounded $k\delta$, multiply the main term of (8) by $\widehat w(k\delta L_c)$. In particular (8) gives the asserted RMS after averaging the squared sine. At a generic time the simple stationary phase terms acquire analogous edge form factors.

For the proof use (3) under (6). With $\xi$ bounded the extra phase to leading order is $\xi u L_4$, with error $O(k\delta^2)$ in smooth norms. The new amplitude tends near $x_c$ to $D_c\widehat w(\xi L_c)$. Put $x=x_c+M^{-1/3}y$. After subtraction of the exact central phase, Taylor expansion gives $\beta y^3/6+Hsy+o(1)$ on bounded $y$ intervals. The oscillatory integral of the exponential with minus this phase is the Airy factor of (7) by scaling. For a direct tail bound, outside $|x-x_c|\le J M^{-1/3}$ in a small fixed neighborhood, $|g_x|\ge C|x-x_c|^2$ and $|g_{xx}|\le C'|x-x_c|$ for $J$ sufficiently large compared to bounded $s$. Integration by parts costs at most $O(M^{-1/3}J^{-2})$ there. Other stationary points are simple and cost $O(M^{-1/2})$. All these bounds are uniform as $A$ decreases, since (5) is regular and the limiting critical points have the stated nondegeneracy. Inner-edge terms cost $O((kA)^{-1/2})$ before the factor $1/k$. Reflection supplies the conjugate edge contribution in (8).

Beyond the rounding scale, the leading endpoint integral in (6) is $O_N((k\delta)^{-N})$ for every fixed $N$ by integration by parts in the label, using (3) and the uniform positive lower bound on $\partial_u r/\delta$. Expanding the endpoint formula to any fixed order gives the same estimate on each endpoint amplitude, with a final remainder $O_m(k^{-m})$ for arbitrary $m$. Thus at fixed $\delta>0$ there is no literal cusp. This argument does not assign a sharp universal cutoff frequency to arbitrary smooth initial tails.

## 5. What diffusion does and does not show

For the sharp solutions the conventional diffusion flux vanishes in the following weak sense. Evaluate the GHD flux of [Bastianello et al., p. 3](https://arxiv.org/pdf/2007.04861#page=3) on the **rounded Euler** profiles at the same time. Its rapidity $L^1$ norm is $O(\delta)$ uniformly on our time interval. Indeed the linear transform $\mathcal R=2\pi D^{-1}(1-nK)$ sends $\partial_x\rho$ to $\partial_x n$, whose norm is uniformly bounded by integrating $|\partial_x r_{j,u}|$ over labels. On a fixed compact interval containing the seas, $\mathcal R^{-1}$ is bounded on $L^1$ by the column-sum contraction of $nK$ and boundedness of $D$. The transformed diffusion matrix has off-diagonal kernel proportional to
$$
 -\left(K^{\rm dr}_{\theta,\lambda}/D_\theta\right)^2
 \rho_\theta(1-n_\theta)|v_\theta-v_\lambda|,\qquad K^{\rm dr}=(1-Kn)^{-1}K,
$$
and its diagonal is given by the corresponding column integral with bounded squared ratios of $D$. Hence both contributions have $L^1$ operator norm $O(\delta)$ on that interval because $\rho(1-n)$ is supported on the four layers of total width $O(\delta)$ and all other factors are bounded. No output outside the interval is needed since the input is supported there and the off-diagonal output carries $\rho(1-n)$. This proves the estimate and the spatial derivative of the flux vanishes distributionally in the sharp limit.

In particular the sharp graphs solve the forced equation with that weak zero-entropy prescription for the diffusive term. A small residual in this sense does **not** prove stability of the finite-entropy diffusive evolution at high Fourier numbers. A comparison to actual quantum dynamics, behavior after breaking, and the proposed intermediate-to-late crossover remain open.

## Reproduction

Run `python -B -I -X utf8 check.py` with the standard library. The [diagnostics](check.py) use two quadrature orders for (4) at $a=1,b=2$, solve the double-zero equations for the limiting $\tau_*(c)$ and check a localized cubic Fourier integral. They do not certify a finite threshold in $c$ or $A$. [Output](check_output.txt) · [Work log](log.md).
