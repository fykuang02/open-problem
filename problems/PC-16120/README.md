# PC-16120 · A diverging window of diffusive sound in a weakly scattered gas

**Partial result.** For a one-dimensional gas with a continuum of velocities, weak, fixed-range stochastic triple collisions and nonzero sound self-coupling, I obtain directly from the microscopic equilibrium process a Gaussian sound peak in a joint limit with
$$
  1\ll gt\ll \frac{1}{g\log(1/g)}.
$$
Here $g$ is a collision rate, the mass, temperature and number density are one and the interaction range is one. The leading sound diffusivity is $1/(g\lambda_3)$, with an explicit angular factor $\lambda_3$. The result concerns the equilibrium two-point function, weakly in the comoving spatial coordinate. It resolves a growing portion of the intermediate regime. It does not prove a nonlinear KPZ limit or locate the end of this regime. I give the later scales **conditional** on a scalar fluctuating closure in Section 5.

## 1. Model and theorem

Use a circle of length $L>4$ with equilibrium Poisson intensity $dx\,M(dv)$, where $M$ is standard normal. Equal hard points exchange velocities on contact, equivalently free particles pass through one another for all unlabeled observables. At $g=0$ every velocity population is conserved. Independently of the velocities, each unordered triple of particles undergoes jumps at instantaneous rate $gK(x_1,x_2,x_3)$, where
$$
 K=\tfrac23\,\mathbf1_{\{\text{all three fit inside some arc of length one}\}}.
$$
The rate per tagged particle averaged over equilibrium is $g$, since $\int K(0,x,y)\,dx\,dy=2$. At a jump rotate the velocity triple around $(1,1,1)$ by an independent angle $\theta$ from any fixed even distribution with
$$
 \lambda_3=\tfrac29(1-\mathbb E\cos 3\theta)>0.
$$
Evenness ensures invariance under relabeling and reversibility of the collision rule. This perturbation is translation and Galilean invariant and conserves total momentum and energy. Position trajectories are continuous and contact relabelings cause no problem because the rates only use positions. Conditional on particle number there is no explosion by boundedness of the total rate. The equilibrium law is stationary under both streaming and jumps by volume preservation and orthogonality, respectively. The process is stochastic even for a deterministic angle.

Let $h_j$ be the probabilists' Hermite polynomials divided by $\sqrt{j!}$. For a Fourier wave number $k\in(2\pi/L)\mathbb Z$ use the centered observable
$$
 F_f=L^{-1/2}\left(\sum_j e^{ikx_j} f(v_j)-\mathbb E\sum_j e^{ikx_j} f(v_j)\right).
$$
Its equilibrium norm is $\|f\|_{L^2(M)}$. Put
$$
 r=r_\sigma=\frac{h_0+\sigma\sqrt3 h_1+\sqrt2 h_2}{\sqrt6},\qquad
 c=\sigma\sqrt3,\qquad D=\lambda_3^{-1},\qquad \sigma=\pm1 .
$$
For $g$ small write $s=gt,\ q=k/g$ and
$$
 \Delta=\sqrt{g\log(2/g)+L^{-1}}.
$$
For $|q|\le 1$ the microscopic transition semigroup satisfies
$$
 \left\|\mathbb E[F_r(t)\mid \text{initial state}]-e^{(icq-Dq^2)s}F_r(0)\right\|_2
 \le C\left[|q|+s(|q|^3+|q|\Delta)\right]. \tag{1}
$$
The constant can depend on the angle law. This is a statement about conditional means. The noise of the actual process has not been suppressed.

Take $s\to\infty$ with $s\Delta^2\to0$ and $Lg/\sqrt s\to\infty$. For $k\sqrt s/g\to z$, multiplying the stationary covariance $\mathbb E[F_r(t)\overline{F_r(0)}]$ by $e^{-ikct}$ gives the limit $e^{-Dz^2}$. Thus the sound correlator tested in $(x-ct)/\sqrt{t/g}$ has limiting density $(4\pi D)^{-1/2}\exp(-x'^2/(4D))$ in that coordinate $x'$. Indeed the Fourier spacing there tends to zero, (1) is uniform for bounded $z$, and every mode covariance is bounded by one. Fourier inversion against Schwartz tests on the expanding, recentered circle follows by a Riemann sum and an integrable tail bound. No positivity of the finite-time real-space covariance is required.

## 2. Projected collisions and a polynomial approximation

Let $A$ be the generator of free motion and $C$ the collision generator with $g=1$. In time $s$ the generator is $\mathcal L=A/g+C$. In equilibrium the part of $CF_f$ linear in the centered Poisson field is $F_{Qf}$ up to an $O(|k|)$ error in norm, for fixed polynomials $f$. Explicitly,
$$
 Q f(v_1)=\mathbb E_{v_2,v_3,\theta}
 \sum_{j=1}^3 [f((R_\theta v)_j)-f(v_j)] .
$$
Here the two velocities use $M$. To see this, add a particle at $(x_1,v_1)$ and average the change in $CF_f$. Only triples containing it contribute. Integration of the two others has weight $K/2$ by unordered counting. Replacing their phases by $e^{ikx_1}$ costs $O(|k|)$ by finite range. The identification of this add-one average with the linear kernel also follows from the expansion in Section 3. For $f$ in the span of $h_0,h_1,h_2$, the **entire** $CF_f$ is $O(|k|)$ since replacing the three phases by a common phase gives zero on each triple.

Orthogonality of $R$ and the generating function $e^{uv-u^2/2}$ give
$$
 Q h_n=-\lambda_n h_n,\quad
 \lambda_0=0,\quad
 \lambda_n=1-\mathbb E\sum_{j=1}^3(R_\theta)_{j1}^n\quad(n\ge1).
$$
Indeed the conditional expectation of $h_n((Rv)_j)$ is $R_{j1}^n h_n(v_1)$. The column consists of $(1+2\cos(\theta+2\pi j/3))/3$ in some order for $j=1,2,3$. Thus $\lambda_1=\lambda_2=0$ and $\lambda_3$ is as displayed. For all $n\ge4$ there is a common positive lower bound $1-\mathbb E\sum_j R_{j1}^4$ since nonpermutation angles have positive probability. This excludes any extra square-integrable conserved additive velocity charge. It says nothing about a uniform gap for the many-particle generator.

Let $P$ project onto the first three Hermites and $V$ multiply by $v$. On this subspace $PVP$ is tridiagonal with zero diagonal and successive off-diagonals $1,\sqrt2$. In particular $PVP r=cr$, and $(1-P)Vr=h_3$. Construct polynomials $b,d$ from
$$
 Q b=-(V-c)r,\qquad Qd=Dr-(V-c)b .
$$
First set $(1-P)b=h_3/\lambda_3$. The solvability condition in direction $r$ for the second equation is exactly $D=1/\lambda_3$. Determine $Pb$ orthogonal to $r$ by inverting $P(V-c)P$ on that complement within $P$, then take $Pd=0$. The degree is at most four. For $f=r+iq b+(iq)^2d$ and $\mu=icq-Dq^2$,
$$
 \|(Q+iqV-\mu) f\|_{L^2(M)}\le C |q|^3. \tag{2}
$$
One cannot just discard the rest of the collisions. For example the part of $CF_{h_3}$ orthogonal to linear observables has variance about $0.32739$ at $k=0$ for uniform angles, independent of $L$.

## 3. Averaging the nonlinear terms without a closure hypothesis

Write $\nu=dx\,M(dv)$ for the one-particle intensity and use centered Poisson multiple integrals $I_j(H)$ with symmetric kernels on $j$ points, with ordered distinct tuples in the uncentered sum. The following details give all estimates needed here.

* Expand each centered integral by replacing each argument's measure by particles minus intensity, keeping all particle indices distinct. The resulting centered integrals of positive degree have zero mean, and $\langle I_i(H),I_j(B)\rangle=\mathbf1_{i=j}\,j!\langle H,B\rangle_{L^2(\nu^j)}$. Indeed, expectation of the sum over ordered distinct particles is integration against product intensity, by conditioning on the Poisson count. In a product, identifying particles from the two tuples gives partial pairings. Unpaired arguments cancel by subtraction of intensity. Only full pairings remain. For the unordered triple sum of a symmetric function $U$, reversing the expansion shows that the kernel of order $j$ is $\int U\,d\nu^{3-j}/(j!(3-j)!)$, leaving the first $j$ coordinates free.
* For $CF_w$ with $w=b+iqd$, let $R$ be its degree two and three parts. The constant part vanishes by invariance. In the preceding formula $U=L^{-1/2}K\sum_j e^{ikx_j}\mathbb E_\theta[w((R_\theta v)_j)-w(v_j)]$. The two kernels are supported where the positions fit in an arc of length one, and bounded in modulus by $C L^{-1/2}(1+\sum_j |v_j|^4)$. This gives uniform norm bounds by the isometry, and proves the phase error estimates of Section 2 by the same argument with an extra factor $|k|$.
* On each fixed finite sum of degrees through $m$, $\|CH\|_2\le C_m\|H\|_2$ uniformly in $L$. To justify it, $C$ maps such polynomials of the point measure to degrees at most $m+2$, since each changed tuple uses at least one particle of the selected triple. Its symmetric Dirichlet form on $H$ is half the mean sum of $K|\Delta H|^2$ over unordered triples and angles. Remove the three selected particles, integrating them instead against $\nu^3/6$ with the remaining configuration an independent Poisson file. This identity follows by conditioning on the count and shifting it by three. Inserting the three points into $I_j$ adds a sum over nonempty subsets of them of centered integrals on the remaining arguments, with coefficients bounded in terms of $j$, by multilinear expansion. In the change of $H$, terms with no inserted point cancel. Bound the squared sum by the number of terms times the sum of squares. Pre- and post-rotation squared terms have the same integral since $K$ is position only and Gaussian velocities are rotation invariant. The isometry on remaining arguments and bounded marginals of $K$ over any zero, one or two unused points give $-\langle H,CH\rangle\le C_m\|H\|_2^2$. Applying Cauchy–Schwarz for this form against degree at most $m+2$ proves the claimed norm bound by duality. All arguments can first be made on bounded kernels on the finite circle and extended by the same estimates, or directly on the polynomially bounded kernels here.

Free streaming $U_u=e^{u A}$ transports all arguments simultaneously and preserves degrees. For $u\ge0$,
$$
 |\langle R,U_u R\rangle|\le C\left((1+u)^{-1}+L^{-1}\right). \tag{3}
$$
Indeed in each degree the positions initially lie within one of each other. This region has volume at most $C L$. For overlap after streaming, $u(v_1-v_2)$ must lie within two of a multiple of $L$. The Gaussian law of this difference of velocities weighted by any fixed polynomial growth is bounded by $C e^{-c_0 z^2}\,dz$ in $z=v_1-v_2$. For $u\ge1$ summing intervals of length $4/u$ spaced by $L/u$ against this bound gives $C(u^{-1}+L^{-1})$ by comparison with the Gaussian integral. For $u<1$ use the norm bound. This estimate uses a genuine pair or triple and would fail for a first-degree term.

Set $H=1/g$, and define the observables
$$
 B=\int_0^H (1-u/H)U_u R\,du,\qquad
 \bar R=H^{-1}\int_0^H U_u R\,du .
$$
Then $AB=-R+\bar R$ by strong continuity and integration by parts. By (3) integrated over the square $[0,H]^2$,
$$
 \|\bar R\|_2+g\|B\|_2+g\|CB\|_2\le C\Delta . \tag{4}
$$
Here the collision bound uses only degrees through three. The generator identities for $B$ hold on each fixed-number sector by bounded perturbation of free motion there, and hence in the full equilibrium space by the displayed square-integrable bounds (truncate the particle count and use closedness).

## 4. Microscopic estimate

Take $\widetilde F=F_f+iqg B$. The streaming derivative of the correction cancels $iqR$ and leaves $iq\bar R$. Equation (2), the $O(|k|)$ phase errors, and (4) give
$$
 \|(\mathcal L-\mu)\widetilde F\|_2\le
 C(|q|^3+|k|+|q|\Delta),\qquad
 \|\widetilde F-F_r\|_2\le C|q|.
$$
Both the stationary transition operator and the scalar $e^{\mu s}$ are contractions. Integrate the derivative of $e^{(s-u)\mathcal L}e^{\mu u}\widetilde F$ and use $|k|=g|q|$ to get (1).

The same method identifies the decay of a velocity moment at zero wave number. Set $r$ aside, take $w=h_n$ for fixed $n\ge3$, $k=0$ and use $F_w+gB$ with $R$ now from $CF_w$. The residual at eigenvalue $-\lambda_n$ is $O_n(\Delta)$, by the same estimates with a fixed higher polynomial weight in (3). Integrating the scalar exponential bounds the error by $C_n\Delta/\lambda_n$ plus the two corrector norms, uniformly for $s\ge0$. Thus the equilibrium normalized autocorrelation is $e^{-\lambda_n gt}+O_n(\Delta)$. A nonzero floor of that order is allowed by the estimate. The rate for $h_3$ supplies exactly the inverse sound diffusivity in kinetic units.

## 5. What this tells us about later scales

In the three-field local Maxwell description let the fields in the first three Hermites be density $\rho$, momentum $m$ and $h=(2e-\rho)/\sqrt2$ with energy density $e$. The streaming currents, obtained by integrating $v h_j(v)$, are
$$
 m,\quad \rho+\sqrt2 h,\quad
 \sqrt2 m+3mh/\rho-\sqrt2 m^3/\rho^2 .
$$
Homogeneous collision transfer has zero mean in this ensemble by invariance of a common shifted Maxwell law under the rotations. The static susceptibility at the reference state is the identity. In direction $r_\sigma$ the coefficient of the squared field projected back on that direction is $G_\sigma=3(r_\sigma)_2^2(r_\sigma)_1=\sigma/\sqrt2$, using indices starting at zero.

**Conditional matching.** Suppose the comoving sound mode is eventually described by a stationary scalar Burgers equation with this $G_\sigma$, microscopic-scale diffusivity parameter $D_s=D/g$ inherited to leading order from the intermediate window, and unit static susceptibility,
$$
 \partial_t u=D_s\partial_x^2u-G_\sigma\partial_x(u^2)
    +\sqrt{2D_s}\,\partial_x\xi ,
$$
where $\xi$ is unit space-time white noise. Then $x=\ell X,\ t=\tau T,\ u=\ell^{-1/2}U$ makes the diffusion coefficient and magnitude of the nonlinearity one at
$$
 \ell=(D_s/G_\sigma)^2,\qquad \tau=D_s^3/G_\sigma^4 .
$$
Thus uniform angles give $\ell=81/(2g^2)$ and $\tau=729/(2g^3)$ in this convention. Half-turns have the same equilibrium, conserved fields, mean collision rate and Euler coupling but give **one half** the proved intermediate diffusivity and hence one quarter and one eighth of the conditional length and time, respectively. Normalizing coefficients does not define a sharp transition. The theorem does not propagate the intermediate coefficient to $t\asymp g^{-3}$, control the interaction of fluctuating modes there, or show that this scalar description takes over. In particular the wide gap beyond $gt\ll1/(g\log(1/g))$ is open.

## Context and reproduction

[Doyon et al.](https://kclpure.kcl.ac.uk/ws/portalfiles/portal/322160147/PhysRevX.15.010501.pdf) discuss the weak-breaking problem. [Łebek and Panfil](https://arxiv.org/pdf/2410.23209) use a kinetic equation to estimate a later sound crossover. [Santra, Łebek and Panfil](https://arxiv.org/pdf/2603.02158) use relaxation-time kinetics. [Lepri et al.](https://arxiv.org/pdf/2101.04568) study a related one-dimensional multiparticle collision model with walls, and [Fu et al.](https://arxiv.org/pdf/2508.15566) study the diatomic gas. [Kundu, Dhar and Sabhapandit](https://arxiv.org/pdf/1909.01698) use free trajectories for equal hard points. The work here concerns a specific fixed-range rotation process in equilibrium and estimates its two-point function without assuming a kinetic closure.

Run `python -B -I -X utf8 check.py` with NumPy and SciPy. The code integrates actual triple increments by Gaussian and angular quadrature, tests the conditional first projection through degree seven, checks both polynomial equations, and compares a 36-mode kinetic exponential with the leading comoving answer at $s=1/(Dq^2)$. The last test only checks the kinetic algebra. For the residual variance at $k=0$ let $a$ be the angularly averaged increment of the triple sum of $h_3$ and $b_{12}=\mathbb E[a\mid v_1,v_2]$. The degree-three and degree-two contributions from Section 3 sum to
$$
 \frac{4/3}{6}\mathbb E[a^2]+\frac{56/27}{2}\mathbb E[b_{12}^2],
$$
where $\int K^2(0,x,y)dx\,dy=4/3$ and $\int(\int K(0,x,y)dy)^2dx=2(2/3)^2\int_0^1(2-x)^2dx=56/27$. The quadratures integrate these polynomials exactly up to roundoff. See [output](check_output.txt).
