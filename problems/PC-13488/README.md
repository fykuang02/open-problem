# A resonant term invisible to the static elastic covariance at dilute order

**PC-13488, partial result.** I give an absolute Rayleigh coefficient for strong, dilute bond disorder. Two ensembles match the first and second moments of both the affine and the relaxed linear responses, including their mixed moments, yet have different coefficients. The missing statistic here is the small-margin tail of a local stability test on the Hessian. All coefficients below are derivatives at zero concentration. The host is a scalar spring solid, so this is a test of a closure for fluctuating elasticity. It does not establish its accuracy for structural glasses.

[Kapteijns et al.](https://arxiv.org/abs/2008.08337) relate elastic fluctuations to damping. [Cui and Wang](https://arxiv.org/abs/2605.09962) give a weak-disorder calculation and [Lerner and Bouchbinder](https://arxiv.org/abs/2605.04986) discuss a dispersion scale. [Flenner and Szamel](https://arxiv.org/abs/2406.18667) and [Szamel and Flenner](https://arxiv.org/abs/2505.04026) discuss distributed damping and defects, including the soft-mode mechanism. The idea of resonant losses is established. My result separates the two contributions in one solvable microscopic disorder law and constructs an exact static moment match that changes just the resonant part.

## Microscopic definition and order of limits

Put one unit mass and one scalar displacement $u_i$ per site on the three-dimensional simple cubic lattice, spacing one. Let $L$ be the Hessian of $\sum_{\langle ij\rangle}(u_i-u_j)^2/2$. At a defect on a bond with incidence vector $b$ subtract $\kappa (b^T u)^2/2$ from the energy. A positive fourth-order term on that bond can bound its individual potential below without changing the Hessian. Allow locally negative curvature. Write
$$
 G(z)=b^T(L-z^2)^{-1}b,\qquad h=\kappa^{-1}-G(0)>0 .
$$
The only symmetry zero mode in a periodic box is removed. In volume $N$ the static bond Green function is $(1-1/N)/3$ by the trace identity $\sum_b bb^T=L$ and symmetry. Its bulk limit is $1/3$. Thus every single softened bond defined with $h=\kappa^{-1}-1/3>0$ leaves a strict minimum modulo uniform displacement by the rank-one criterion. With general positive host Hessian on the constrained space, that criterion reads $1-\kappa b^T L^{-1} b>0$.

Use probability $c$ per unoriented bond, marks $h$ as specified below, and differentiate the disorder-averaged propagator and its inverse at $c=0$ in finite volume. Only single defects enter. For instance one can revert unstable multisite proposals to the host without changing this derivative. Then take the bulk limit for $\Im z>0$, take the outgoing real-frequency boundary value, and finally let frequency go to zero. No interchange with a finite-concentration limit is assumed. Multiple nearly critical defects need not be jointly stable.

Let $\lambda(q)=4\sum_{i=1}^3\sin^2(q_i/2)$. Write the inverse averaged propagator as $\lambda(q)-z^2-\Sigma(q,z;c)$. The rank-one inverse formula gives
$$
 (L-\kappa bb^T-z^2)^{-1}-(L-z^2)^{-1}
   =\frac{R_0 b b^T R_0}{\kappa^{-1}-G(z)},\qquad R_0=(L-z^2)^{-1}.
$$
Summing over defect locations and orientations, the squared bond-plane-wave matrix elements sum to $\lambda(q)$. Differentiating the inverse cancels the outer propagators. In the bulk,
$$
 \left.\partial_c\Sigma\right|_0
 =\lambda(q)\,\mathbb E\big[(h-\Delta(z))^{-1}\big],\qquad \Delta(z)=G(z)-G(0).
$$
For an undamped host wave of frequency $\omega=\sqrt{\lambda(q)}$ define the first-order **energy** linewidth by $\Gamma_1=\Im(\partial_c\Sigma|_0)/\omega$ on shell. This is twice the first-order imaginary frequency shift in magnitude, by linearizing the denominator at the positive frequency. The corresponding amplitude decay rate has an extra factor $1/2$.

## Acoustic continuum and the soft-margin contribution

With normalized integration over the Brillouin cube $[-\pi,\pi]^3$ set
$$
 W(z)=\int\frac{d^3q}{(2\pi)^3}\frac1{\lambda(q)-z^2},\qquad
 G(z)=\frac{1+z^2W(z)}3.
$$
The latter follows by cubic symmetry. At the outgoing boundary
$$
 \Delta(\omega+i0)=a+id,\qquad
 a\sim A\omega^2,\quad d\sim D\omega^3,\qquad A=W(0)/3,\qquad D=1/(12\pi).
$$
Indeed, near the origin the change $p_i=2\sin(q_i/2)$ gives the denominator $|p|^2-z^2$ and a smooth Jacobian $1+O(|p|^2)$. The imaginary part of $W$ is the radial shell integral with $\pi\delta(|p|^2-\omega^2)$, hence $\omega/(4\pi)+O(\omega^3)$. The real part tends to $W(0)$ by radial principal value integration. Explicitly the angular mean Jacobian on a small fixed ball is analytic in the squared radius. Subtract its value at radius $\omega$ in the radial difference $W(z)-W(0)$. The remaining quotient is bounded after extracting $\omega^2$, and $\mathrm{PV}\int_0^R (r^2-\omega^2)^{-1}dr=(2\omega)^{-1}\log((R-\omega)/(R+\omega))$ stays bounded. Outside that ball convergence is regular.

Suppose the margin density near zero is $\rho(h)\sim C h^{3/2}$, allowing $C=0$ in the sense $\rho(h)=o(h^{3/2})$. Arbitrary mass away from zero is allowed. I obtain
$$
 \boxed{\lim_{\omega\downarrow0}\frac{\Gamma_1(\omega)}{\omega^4}
  =D\,\mathbb E[h^{-2}]+\pi C A^{3/2}.}                       \tag{1}
$$
For the proof divide the imaginary resonant factor $d/((h-a)^2+d^2)$ by $\omega^3$. On $h\ge2a$ it is bounded by a constant times $h^{-2}$, which is integrable. This gives the first term. On $0<h<2a$ substitute $h=a+ds$. The resulting integral is
$$
 \int_{-a/d}^{a/d}\frac{\rho(a+ds)}{\omega^3(1+s^2)}\,ds.
$$
Its integrand is bounded by a constant times $(1+s^2)^{-1}$ and has pointwise limit $C A^{3/2}/(1+s^2)$. This gives the second term. Taking the pointwise fixed-defect limit inside the full mark average would miss it. The same local integral applies to other hosts whenever the bond Green expansion holds with positive $A,D$, with their own incident-wave matrix elements.

At the threshold $h=0$ the static displacement $L^{-1}b$ is a zero solution of the softened operator in infinite volume. It is square summable since its Fourier amplitude is $O(1/|q|)$ at the origin. For $h>0$ the resonance parameter $\omega_r=\sqrt{h/A}$ has density asymptotic to $2 C A^{5/2}\omega_r^4$ when $C>0$. These are centers of soft bond resonances at leading order, not additional exact localized eigenvectors inside the acoustic continuum.

## Identical static second-order information

Apply a uniform scalar strain with bond increment $e$ on the marked orientation. The relaxed inhomogeneous displacement in the bulk is $e L^{-1} b/h$ in a sign convention with defect energy $-\kappa(e+b^Tu)^2/2$. The extra force dipole $\kappa(e+b^T u)$ equals $e/h$ and the relaxed energy change is $-e^2/(2h)$. Thus the entire linear relaxed displacement and bond-stress change fields are deterministic profiles times $\tau=1/h$, while the unrelaxed force and affine stiffness changes are proportional to $\kappa$. In finite volume replace $\tau$ by $1/(h+1/(3N))$ before the bulk limit. Since $E\tau^2<\infty$, the mark moments converge by domination. Profile sums for a displacement at a fixed site are square summable by the same Fourier estimate, with gradients even more regular. The translated mean displacement vanishes on each torus, and the uniform stress average is determined by the energy curvature. At first order in $c$, covariances use products of single-defect changes because the host is deterministic. This is a statement about linear response fields and their fixed linear coarse grainings.

Fix a margin scale $H>0$. Compare

* **Soft** marks $h=Ht$ with density $(5/2)t^{3/2}$ for $0<t<1$.
* **Gapped** marks at three nodes chosen below.

To match $\mathbb E[\tau^i\kappa^j]$ for $i+j\le2$, take the three-point Gaussian quadrature of the measure
$$
 d\nu(t)=\frac{(5/2)t^{-1/2}}{(1+3Ht)^2}\,dt,\qquad 0<t<1.
$$
If its nodes and weights are $t_k,b_k$, put probability $b_k t_k^2(1+3Ht_k)^2$ at $h=Ht_k$. Indeed after extracting $d\nu$, every desired integrand is a constant times $t^{2-i}(1+3Ht)^{2-j}$ of degree at most four. The Gaussian rule is exact through degree five, has positive weights and strictly interior nodes. To recall why, the monic orthogonal cubic has three sign changes in the support by orthogonality to lower degrees. Dividing a test polynomial by it leaves a quadratic remainder and an orthogonal multiple. Interpolation at the roots integrates the remainder exactly, and integrating squared Lagrange basis polynomials gives positive weights. The constant observable verifies normalization.

Both laws give $\mathbb E[\tau^2]=5/H^2$. The gapped coefficient in (1) is $5D/H^2$, and the soft one exceeds it by $5\pi A^{3/2}/(2H^{5/2})$. At $H=1/3$ these are approximately 1.194 and 4.187 for the gapped and soft totals. Mixtures vary the additional coefficient continuously at fixed static means and covariances. This demonstrates why even a measured nonaffine covariance may need a separately resolved near-instability tail.

## Checks and limits

The code solves two one-defect tori directly, computes the bulk constant by integrating one momentum analytically and using a triangular change of variables for the other two, and constructs the moment matches at four different margin scales. For a check of the singular averaging step it uses the leading $\Delta=A\omega^2+iD\omega^3$, compares the elementary integral with a quadrature resolving the pole, then checks the small-frequency limits. This last check isolates the averaging step and does not compute the exact finite-frequency lattice response.

The setting is dilute scalar elasticity with engineered bond statistics. The result does not exclude theories using higher elastic statistics, frequency-dependent disorder or the full Hessian. A quantitative test on vector structural glasses prepared across different stabilities and an analysis of hybridized defects at nonzero density remain to be done.

## Research record

[PC-13488](https://openrsi.foundation/openrsi-physics/commons/p/PC-013488/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. The NumPy script solves finite softened tori, evaluates the bulk static Green function and compares the moment-matched defect ensembles at four margin scales. For the resonance integration check it uses the asymptotic local Green expansion.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
