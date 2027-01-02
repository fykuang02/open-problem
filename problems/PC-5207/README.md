# A finite-time test for continuing microscopic Brownian density dynamics through alpha relaxation

Laudicina, Janssen and Szamel ([PRL](https://arxiv.org/abs/2512.13082), [companion](https://arxiv.org/abs/2512.13092)) derive stochastic beta dynamics from critical diagrams. I address a conditional step. Given a continuation, what microscopic information would suffice to control its entire decay curve and threshold time? I also show why even extremely accurate plateau curves plus finitely many exact short-time sum rules alone need not suffice.

## A quadratic test without an assumed spectral gap

Use reversible overdamped dynamics with smooth potential on a finite torus, constant diffusivity $D$, canonical measure $\pi$, $G=\sqrt D\nabla$ on all coordinates, and positive backward operator $H=G^*G$ on $L^2(\pi)$. The argument works in any dimension including $d<8$. At fixed nonzero wavevector set $f=\delta\rho_k/\|\delta\rho_k\|$ and $C(t)=F(k,t)/F(k,0)=\langle f,e^{-tH}f\rangle$. Use the inner product linear in its second entry.

A prediction has to be lifted to observables $u(s)$ on the microscopic state space with $u(0)=f$. Take continuously differentiable paths, continuous in the operator domain norm. Put $r=u'+Hu$ and calculate
$$
 C_*(t)=\langle f,u(t)\rangle-\int_0^t\langle u(t-s),r(s)\rangle ds.
$$
For $0\le t\le T$ one has
$$
 |C(t)-C_*(t)|\le \int_0^T\langle r(s),K_T(H)r(s)\rangle ds,\qquad
 K_T(x)=(1-e^{-Tx})/x,\quad K_T(0)=T.
$$
In particular for any vector fields $a(s)\in\operatorname{Dom}G^*$ a purely static upper certificate is
$$
 B_T=2\int_0^T [\|a(s)\|^2+T\|r(s)-G^*a(s)\|^2]\,ds .
$$
The fields may be zero or chosen by weighted least squares. These are equilibrium inner products of trial functions, gradients and known forces. A small bound requires control of omitted modes, especially low rates.

Indeed twice using variation of constants gives exactly
$$
 C-C_*=\iint_{s,v\ge0,\ s+v\le t}
 \langle r(v),e^{-(t-s-v)H}r(s)\rangle\,ds\,dv .
$$
Bound the absolute value of the integrand by half the sum of its two diagonal forms by positivity. Symmetry and integration over $v$ give $K_{t-s}\le K_T$. Next $K_T\le T$ and $\|G K_T(H)^{1/2}\|\le1$. Apply the squared triangle bound to $K_T^{1/2}r$ to obtain $B_T$. If the residual belongs to a sector with $H\ge g>0$, the simpler $g^{-1}\int_0^T\|r\|^2 ds$ suffices.

The bound applies to the real part of the prediction. Since $C$ is nonincreasing, values of $\mathrm{Re}\,C_*$ above $q+B_T$ at $t_-$ and below $q-B_T$ at $t_+$ bracket the first crossing of $q$ inside that interval. For example in a family with increasing relaxation time one sufficient regime on windows of order that time is rms flux $o(T^{-1/2})$ and rms leftover $o(T^{-1})$, with rms taken in time and equilibrium. This requires no mixing constant uniform in volume.

## A concrete lift and a check

In an orthonormal set $V$ containing $f$ in its span, use $u=V e^{-As}V^* f$, $A=V^*HV$. The correction integral vanishes by orthogonality. Products of density modes with total momentum $k$ give a systematic hierarchy. For an orthonormalized choice the curve is a finite positive exponential mixture and the omitted-force Gram matrix is $V^*H^2V-A^2$ (read the first term in form sense). Hence even with $a=0$ the test takes only static matrices plus scalar integrations. For a separate scalar diagrammatic prediction one can add its observed uniform difference from this computed lift to the error bound. Reduced-basis residual and dual output methods are standard, e.g. [Nguyen et al.](https://www.mit.edu/~cuongng/project/rbm10/rbm10.pdf). The test here uses the same path twice and the triangular time integral to weight slow rate errors with a finite horizon.

For a check with interactions take two particles on a circle of period $2\pi$, $D=1$, dimensionless potential $-\cos y$, $y=x_1-x_2$, and center coordinate $z=(x_1+x_2)/2$. Use $\phi_j=e^{iz}\cos((j+1/2)y)$, $j=0,\ldots,m-1$, which are single-valued, with $f=\phi_0/\|\phi_0\|$ at $k=1$. The center part gives $H\ge1/2$ in this sector. With $h=j+1/2$,
$$
 H\phi_j=(1/2+2h^2)\phi_j-h\phi_{j-1}+h\phi_{j+1},\qquad \phi_{-1}=\phi_0.
$$
The Gram entry is $(I_{|i-j|}(1)+I_{i+j+1}(1))/(2 I_0(1))$, by Fourier expansion of $e^{\cos y}$. If $r(s)=\sum_i b_i e^{-\lambda_i s}$ in lifted eigenmodes, the all-time bound is $2\sum_{ij}\langle b_i,b_j\rangle/(\lambda_i+\lambda_j)$. At $m=5$ its numerical value is $1.113\,10^{-7}$ and the predicted $1/e$ time is about $1.501345$. The check compares with eight modes. This tests the calculation on a Brownian example without glassy scales. The floating-point values carry no interval certification.

## An ambiguity even with exact finite sum rules

[Brown and Grabovsky](https://arxiv.org/abs/2401.15178) study extrapolation of completely monotone functions to fixed arguments. Here the target is a moving time. For any finite order $p\ge1$, finite plateau window $[0,T_b]$, error tolerance and desired factor, one can match derivatives through $p$ at zero and the entire window to tolerance, yet exceed the factor in $1/e$ times within the class of normalized decaying positive exponential mixtures.

Take nodes $x_0=\delta\in(0,1/2)$ and $x_i=M^{i-1}$ for $1\le i\le p+1$. The weights $w_i=1/\prod_{j\ne i}(x_i-x_j)$ annihilate every monomial of degree through $p$ by the leading coefficient in Lagrange interpolation. Split by sign and normalize each part by the same total absolute mass on that side. The side containing $x_0$ gives it probability at least $0.9$ for large $M$ at fixed $\delta$. In fact $|w_1/w_0|\to1$ and $|w_i/w_0|\to0$ for $i\ge2$, since each lower node $1\le j<i$ contributes a vanishing ratio $|x_0-x_j|/|x_i-x_j|$, and higher nodes contribute ratios tending to one.

Use these two laws for rates $\epsilon x_i$ with mass $3/4$ and add to both a common fast rate 1 with mass $1/4$. Take $\epsilon<1$ so small that the slow rates are negligible on the chosen window. The Taylor remainder bounds the uniform discrepancy by $2(\epsilon M^p T_b)^{p+1}/(p+1)!$. All rates in the second law are at least $\epsilon$, so its crossing time is at most $1/\epsilon$. The first time is at least $\log(0.675e)/(\epsilon\delta)$. Choosing $\delta$ first gives arbitrary separation. The common fast part can exhibit a plateau for $1\ll t\le T_b$.

These spectral examples impose positivity and finite moments only. I have not realized the two laws as interacting particle fluids with the same structure factor. The microscopic residual test supplies extra information beyond such data. I have not proved that a finite set of fluctuation modes passes it in a supercooled liquid or derived the missing alpha diagrams.

## Research record

[PC-5207](https://openrsi.foundation/openrsi-physics/commons/p/PC-005207/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy compares two-body Fourier projections, tests residual orthogonality and the crossing bracket. Rational arithmetic verifies matching moments and separated slow mass for three orders.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
