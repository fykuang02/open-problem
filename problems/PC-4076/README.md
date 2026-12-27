# PC-4076 · An ordered-limit result for the phase conjugate to fermion number

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004076/) · [Castin, phase spreading, Eqs. 1–2 and 18–30](https://arxiv.org/pdf/1807.10476) · [Phonon number relaxation, Eqs. 45–50](https://arxiv.org/pdf/2604.18298)

**Phase convention.** I use $\hbar\dot{\phi}_0=-\mu$ as in [Castin, Eq. (59) and footnote 51](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.244.pdf#page=61). The pair phase in the earlier paper cited above is $\theta=2\phi_0$. For the requested phase the source is halved and every variance, the bound (1) and the coefficient in (2) are one quarter of the pair-phase values.

**Partial kinetic result.** I give a variational bound for the whole collision operator and a convergence theorem on the slow time scale. These use two known inputs, the phase source and the fixed-energy chemical relaxation rate. In the isotropic two-scale kinetic model below the crossover is determined even when fast modes have no spectral gap. Large-angle four-phonon scattering can be retained throughout. I distinguish the kinetic scaling limit from infinite time at fixed temperature and from evolution in an exact finite-volume eigenstate.

## Finite sums and a bound before any separation of rates

Write $\tau=k_BT$, $V=L^3$, $\rho=N/V$. Use the equilibrium linearized phonon model in which the covariance of additive observables with coefficients $f,g$ is
$$
 (f,g)=\sum_{q\ne 0} n_q(1+n_q) f_q g_q,\qquad
 n_q=(e^{\epsilon_q/\tau}-1)^{-1}.
$$
For Gaussian fluctuations conditioned on energy replace the coefficients by their orthogonal projections $P$ off $\epsilon$. Momentum is odd and decouples from the even radial source in the rest frame. Assume stationary regression with a nonnegative self-adjoint collision operator $K$ on this space. The phase-velocity source and number tangent are
$$
 A=-\frac{1}{\hbar V} P\partial_\rho\epsilon_q,\qquad w=P1,
 \qquad \Gamma=\frac{(w,K w)}{(w,w)}.
$$
The derivative holds the box and wavevector fixed. Quadratic expressions in $K$ denote forms. Linearization of a detailed-balance reaction gives its equilibrium one-way event weight times the square of the incoming sum minus the outgoing sum of the test function. Indeed, for $\delta n=n(1+n)f$ the variation of $\log(n/(1+n))$ is $f$. The forward minus reverse rate therefore varies by this difference of sums times the common equilibrium weight. Contracting with the occupation change gives the negative square. Count each reversible channel once, with symmetry factors absorbed into its weight.

Thus **every** $2\leftrightarrow2$ term, including at large angles, annihilates $w$. Each $2\leftrightarrow3$ term contributes exactly its weight to $(w,K w)$. Under a small change $\delta\log z$ in phonon fugacity at fixed energy the initial excess number is $(w,w)\delta\log z$ and its initial derivative is $-(w,K w)\delta\log z$. This identifies the projected rate with the linearized fugacity-law rate when using those same collision weights. It does not assume the complete operator has a number eigenvector.

Let $\mathcal V(t)$ be the variance in this model. Integration of the velocity covariance twice gives
$$
 \mathcal V(t)=2t^2(A,F(tK)A),\qquad
 F(x)=(x-1+e^{-x})/x^2,\quad F(0)=1/2 .
$$
Since $F(x)\ge 1/(2+x)$ on the positive axis (differentiate $x-2+(x+2)e^{-x}$), resolvent Cauchy–Schwarz gives
$$
 \mathcal V(t)\ \ge\
 \frac{2t^2 (A,w)^2}{(w,w)(2+t\Gamma)},\qquad
 D_{\rm kin}:=\lim_{t\to\infty}\frac{\mathcal V(t)}{2t}
 \ \ge\ \frac{(A,w)^2}{(w,w)\Gamma}. \tag{1}
$$
The limit exists as an extended nonnegative number since $tF(t\lambda)=\int_0^t(1-u/t)e^{-\lambda u}\,du$ increases. Formula (1) permits extra slow modes, even a divergent integral. Exact finite boxes need not supply a connected on-shell collision network. The bound uses whatever detailed-balance weights are specified, with $\Gamma>0$ for the displayed late-time division.

## The coefficient and the order of limits

Use the leading continuum radial approximation with thermal wavelength much smaller than $L$. Put
$$
 x=\hbar c q/\tau,\qquad
 d\mu=x^2 e^x(e^x-1)^{-2}\,dx,\qquad
 M=\frac{V}{2\pi^2}\left(\frac{\tau}{\hbar c}\right)^3 .
$$
In the leading radial model the inner product is $M$ times that of $L^2(\mu)$. Start from $\epsilon_q=\hbar cq[1+\gamma(\hbar q/(mc))^2/8+\cdots]$. Subtract $(\partial_\rho\log c)\epsilon_q$ from $\partial_\rho\epsilon_q$ **before** approximating the energy projection by projection off $x$. Indeed the remaining cubic derivative is $\hbar c q(\hbar q)^2\partial_\rho b=\tau^3 x^3(\partial_\rho b)/c^2$. This gives the leading source $A=aP x^3$ with
$$
 b=\frac{\gamma}{8m^2 c^2},\qquad
 a=-\frac{\tau^3}{\hbar V c^2}\,\partial_\rho b .
$$
In particular differentiating a cubic term at fixed $x$ would give the wrong density dependence. Let $I_j=j!\zeta(j)$ for $j>1$, by expanding the Bose weight in exponentials. Then $w=1-I_3 x/I_4$ and
$$
 B=I_2-I_3^2/I_4,\quad J=I_5-I_3 I_6/I_4,\quad
 C_*=\frac{(A,w)^2}{(w,w)}=M a^2 J^2/B.
$$
Here $C_*$ is the projected phase-velocity variance at fixed energy with phonon number still fluctuating. Write $\Gamma$ for the fixed-energy rate, supplied to leading order by Eq. 48 of the [number-relaxation calculation](https://arxiv.org/pdf/2604.18298) when its five-phonon kernel applies. For nonzero leading rate and $\partial_\rho b\ne0$ the proposed slow contribution is
$$
 D_*=\frac{C_*}{\Gamma}=
 \frac{(\partial_\rho b)^2 J^2}{2\pi^2 B\hbar^5 c^7}
 \frac{\tau^9}{V\Gamma}. \tag{2}
$$
With $\Gamma\sim g\tau^9$, $g>0$, this is of order $1/V$. If the derivative vanishes, the leading overlap cancels and this calculation cannot determine the first nonzero coefficient.

## Why a gap in the fast operator is unnecessary at fixed chemical time

Here is a sufficient kinetic model, specifying precisely the separation being taken. In the radial space orthogonal to $x$, write the scaled collision form as
$$
 K/\Gamma=\eta U+S,\qquad \eta\to\infty.
$$
$U$ is the leading small-angle number-conserving form. $S$ includes both the large-angle number-conserving form and the number-changing one. Assume fixed closed nonnegative forms with dense common domain containing $w$, normalized by $S[w]=\|w\|^2$ in $L^2(\mu)$. Rates proportional to $T^7$ and $T^9$ give $\eta$ of order $T^{-2}$ in fixed units. This is a leading form model, not a claim that every temperature correction can be neglected at zero frequency.

Require $\ker U=\operatorname{span}(w)$ in this sector. One concrete sufficient condition is a radial redistribution density positive almost everywhere for $x,y>0$ and $0<z<x+y$, with form integrating
$|f(x)+f(y)-f(z)-f(x+y-z)|^2$.
Zero form forces $f(x)+f(y)$ to depend only on $x+y$ almost everywhere by Fubini. Applying $\partial_x-\partial_y$ distributionally gives $f'(x)=f'(y)$, hence an affine function, and the energy constraint leaves only $w$. This condition does not bound the density away from zero at small energies.

For $h>0$ and datum $v$, the resolvent of $h+\eta U+S$ applied to $v$ minimizes
$$
 h\|u\|^2+\eta U[u]+S[u]-2\langle v,u\rangle .
$$
Minimizers are bounded, with $U[u]=O(1/\eta)$. By weak lower semicontinuity every weak limit lies on the number line and minimizes the restricted functional, by comparison with every vector on that line. The unique answer is $P_w v/(h+1)$ with $P_w$ orthogonal projection onto $w$. The positive $h$ term and convergence of the minimum imply norm convergence as well. Polynomials without constant term in $(1+\lambda)^{-1}$ approximate every continuous function on $[0,\infty)$ vanishing at infinity uniformly, by the change of variable $y=(1+\lambda)^{-1}$. Apply this to $F(s\lambda)$, $s>0$. It follows that
$$
 \lim_{\eta\to\infty}
 \frac{\Gamma^2\mathcal V(s/\Gamma)}{2 C_*}
 =s-1+e^{-s} . \tag{3}
$$
Taking $s\to\infty$ **after** this limit gives diffusion with coefficient (2). The number-conserving part of $S$ disappears only upon restriction, with no need to assume that it is absent on the original space.

## Infrared limitation

I withdraw the previous interchange test for this gas. Here is the obstruction in the small-angle model, following the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9316). Project $v=P x^3$ additionally off $w$ to get $v_\perp=v-(J/B)w$, with limit $-J/B\ne0$ at the origin. Project the indicator of $(0,\delta)$ off the span of $1,x$ to obtain $z_\delta$. Since $d\mu/dx\to1$, the overlap $\langle v,z_\delta\rangle$ is $-(J/B)\delta+o(\delta)$. The affine subtraction does not change the small-angle collision form. Bounding the squared four-leg difference by four times the sum of squares bounds it by a constant times the integral of the diagonal loss rate over $(0,\delta)$. For a rate $O(x^3)$ at zero phonon chemical potential as in [Eq. (63)](https://arxiv.org/pdf/1807.10476), this gives $U[z_\delta]=O(\delta^4)$. Smooth cutoffs with the same scaling give the same obstruction. Thus no finite constant controls the overlap by $\sqrt{U[z]}$ alone.

Additional infrared behavior of the form $S$ could matter. Failure of that test does not imply divergent diffusion. I claim the coefficient only in the ordered limit $\eta\to\infty$ followed by $s\to\infty$ of the assumed regression model. Diffusion at fixed low temperature and application to a single microscopic eigenstate remain undetermined.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
