# PC-90750 · A two-sublattice pressure bound for Lebwohl–Lasher order

**Partial result on [Beyond (b)](https://openrsi.foundation/openrsi-physics/commons/p/PC-090750/).** For three-component directors with precisely the interaction $P_2$ of the question, in **every spatial dimension $d\ge192$**, there is a positive finite inverse temperature at which
$$
 \psi'(\beta^+)-\psi'(\beta^-)>3d\cdot0.0007.
$$
This leaves dimensions 3 through 191 open here. [Biskup and Chayes, Theorem 2.6](https://arxiv.org/pdf/math/0207242) proved a jump in sufficiently high dimension. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/5783) discusses the size of the error compared with the mean-field barrier. The quantitative steps below are a conditional entropy upper bound and a **positive** correction to both product trial pressures. All constants in the final comparison are certified by rational arithmetic.

## 1. Normalization and infrared input

Put $Q=ss^{\mathsf T}-I/3$ in the five-dimensional space of traceless symmetric matrices with the Frobenius product denoted by a dot. Then $|Q|^2=2/3$, the diameter is $\sqrt2$, and $P_2(s\cdot t)=3Q(s)\cdot Q(t)/2$. Write $J=3d\beta$. The exponent is $J/(2d)$ times the sum of tensor products $Q_x\cdot Q_y$ over unordered bonds. Let $p(J)=\psi(J/(3d))$, and let $H$ denote the average of the $2d$ neighbours' tensors at the origin. Let
$$
 P(k)=d^{-1}\sum_j\cos k_j,\qquad I_d=\int\frac{P^2}{1-P}\,\frac{d^dk}{(2\pi)^d}
$$
on the Fourier cube $[-\pi,\pi]^d$.

At each differentiability point $J>0$ we may use a translation-invariant equilibrium state with
$$
 m=\mathbb E Q_0,\qquad p'(J)=e=\tfrac12\mathbb E Q_0\cdot H,\qquad
 V=\mathbb E|H-m|^2\le 5 I_d/J. \tag{1}
$$
For clarity, the selection here matters since a rotational mixture could have $m=0$. Approach $(J,0)$ in coupling and uniform tensor field by points of joint pressure differentiability, dense by convexity. There take weak limits of periodic even tori. They are translation-invariant Gibbs states since the interaction is bounded, continuous and local. Joint differentiability fixes the energy and field derivatives for every equilibrium state by the variational principle. In particular the spatial mean of $Q$ converges in mean square to its expectation by ergodic decomposition, since the translation-ergodic components are also equilibrium states. Apply the zero-sum infrared bound of [Biskup and Chayes, Eqs. (3.20)–(3.24)](https://arxiv.org/pdf/math/0207242#page=20) in each of five orthonormal directions with weights equal to the neighbour average minus a large box average. A uniform field changes only the one-site measure. Take the torus limit first, then increase the averaging box. Dominated convergence with the integrable bound $4/(1-P)$ gives the variance inequality. Finally take a convergent subsequence of these states as the field tends to zero and the coupling tends to $J$. Local expectations pass to the limit, the Gibbs property persists, and differentiability in $J$ gives (1).

The conditional mean of $Q_0$ given $H$ is $\nabla F(JH)$, where $F(A)=\log\int e^{A\cdot Q}\,d\sigma$. Its Hessian as a function of the field is a covariance bounded by $\tfrac12 I$ by the diameter bound on each directional variance. Subtract the constant $\nabla F(Jm)$ when computing the covariance with $H$. Monotonicity of the gradient and its Lipschitz bound give, with $r=\sqrt{3/2}|m|$,
$$
 \frac{r^2}{3}\le e\le \frac{r^2}{3}+\frac{J V}{4}
 \le \frac{r^2}{3}+\frac54 I_d. \tag{2}
$$

## 2. Pressure upper bound

Put $G(x)=\log\int_0^1 e^{x(3t^2-1)/2}\,dt$. For every tensor $A$,
$$
 F(A)\le G(\sqrt{2/3}|A|).
$$
Indeed, at fixed norm the maximum is attained at eigenvalues $(x,-x/2,-x/2)$ with $x=\sqrt{2/3}|A|$. For a standard three-dimensional Gaussian $g$, the generating function of $g^{\mathsf T}Ag$ is
$$
 [1-2z^2\operatorname{tr}A^2-(8/3)z^3\operatorname{tr}A^3]^{-1/2}.
$$
Coefficient by coefficient its expansion is bounded above by replacing the cubic trace by its largest absolute value, attained with positive sign by this eigenvalue triple. This extremum follows by Lagrange multipliers, since stationary eigenvalues obey the same quadratic, and sign reversal negates the cubic trace. Dividing each moment by the positive Gaussian radial moment gives the spherical comparison. The spherical exponential series converges absolutely.

Use $x\in\{0.94,0.98,1.02\}$. The certificate in Sec. 5 verifies $G'(x)\le Cx$ and the global quadratic majorant
$$
 G(y)\le G(x)+G'(x)(y-x)+C(y-x)^2/2,\qquad C=0.24,\quad y\ge0.
$$
Take $A$ parallel to $m$ with $\sqrt{2/3}|A|=x$, so $A\cdot m=xr$. At $m=0$ choose any direction. With $y=\sqrt{2/3}|A+B|$, the linearization error of the norm, $y-x-\sqrt{2/3}\,(A/|A|)\cdot B$, equals $[(2/3)|B|^2-(y-x)^2]/(2x)$. Hence for centered random $B$,
$$
 \mathbb E F(A+B)\le G(x)+C\mathbb E|B|^2/3.
$$

Apply the chain rule for relative entropy against independent uniform spins in a large box, revealing even sites first. Each even site's entropy cost is at least $A\cdot m-F(A)$. For each interior odd site use the field $A+J(H-m)$ in the entropy inequality, measurable from already revealed neighbours. The cost is at least
$$
 A\cdot m+J\mathbb E Q_0\cdot(H-m)-\mathbb E F(A+J(H-m)).
$$
Discard the nonnegative costs on the odd boundary. In the pressure variational principle the covariance term then cancels exactly against its energy contribution. Dividing by volume and using (1) gives
$$
 p(J)\le J r^2/3-xr+G(x)+\frac{5C}{6}J I_d. \tag{3}
$$

## 3. Improving the trial pressures

Take product trials with field $A_o$ of eigenvalues $(x_o,-x_o/2,-x_o/2)$, for $x_o=0$ or $1.95$. Write $m_o$ and $\Sigma$ for the tensor mean and covariance. Rotational invariance about the axis gives $m_o=r_o Q(\text{axis})$ with $r_o=G'(x_o)$. The trial lines are
$$
 L_o(J)=Jr_o^2/3-x_o r_o+G(x_o).
$$
Keep independent even sites from the trial and use the exact conditional law with field $JH$ on the odd sites. This is a valid trial on each even torus. Its gain per site is half the expected relative entropy from the original one-site trial to that conditional law,
$$
 \tfrac12\left[\mathbb E F(JH)-F(A_o)-(Jm_o-A_o)\cdot m_o\right].
$$
By convexity it is at least $(\mathbb E F(JH)-F(Jm_o))/2$. Here $h=H-m_o$ is the mean of $n=2d$ independent centered tensors $X$.

For $6.70\le J\le6.90$, $\sqrt2|Jm_o-A_o|\le0.06$ for both trials. Under a field change $v$, the density ratio is bounded below by $\exp(-\sqrt2|v|)$. Taking the infimum of the second moment about a constant shows that the same comparison holds for each directional variance. Thus at $Jm_o+tJh$, the Hessian dominates $0.94(1-t\sqrt2 J|h|)\Sigma$. Taylor's integral formula shows the gain is at least
$$
 \frac{0.94J^2}{4}\left[\mathbb E h\cdot\Sigma h-
 \frac{\sqrt2 J}{3}\mathbb E |h|(h\cdot\Sigma h)\right].
$$
Put $T=\operatorname{tr}\Sigma=2(1-r_o^2)/3$, $U=\operatorname{tr}\Sigma^2\ge T^2/5>0.059$. Then $\mathbb E h\cdot\Sigma h=U/n$. In the fourth moment expansion, only two pairs or four equal indices contribute, giving
$$
 n^3\mathbb E |h|^2(h\cdot\Sigma h)=
 \mathbb E |X|^2(X\cdot\Sigma X)
 +(n-1)(TU+2\operatorname{tr}\Sigma^3)
 \le [2+(n-1)5/3]U.
$$
Here $|X|\le\sqrt2$ and $\|\Sigma\|\le1/2$. Cauchy–Schwarz weighted by $h\cdot\Sigma h$ bounds the relative subtraction in the square brackets by $\frac{\sqrt2 J}{3}\sqrt{(5/3+2/n)/n}<0.22$ for $n\ge384$. We have proved
$$
 p(J)\ge\max_o L_o(J)+\frac{0.94\cdot0.78\cdot6.70^2\cdot0.059}{8d}
 \quad(6.70\le J\le6.90). \tag{4}
$$
Outside this interval use just the product lines.

## 4. Bounding the integral

For $d\ge192$, $I_d\le1/(2d)+2/d^2$. Indeed by symmetry $I_d=\mathbb E P^2+\mathbb E[P^4/(1-P^2)]$. The first term is $1/(2d)$. On $|P|\le1/2$ the remaining contribution is at most $4\mathbb E P^4/3\le1/d^2$ by expanding independent centered cosines. The exponential moment of one cosine is $\sum_{j\ge0}(u^2/4)^j/(j!)^2\le e^{u^2/4}$. Thus $\mathbb P(|P|>1/2)\le2e^{-d/4}$. Also
$$
 \mathbb E(1-P^2)^{-2}\le2\mathbb E(1-P)^{-2}
 \le 2d^2\,\mathbb E(2R^2)^{-2}=5d^2/2,
$$
where $R=\max_{1\le j\le5}|k_j|/\pi$ has distribution function $t^5$ on the unit interval and $1-\cos k\ge2k^2/\pi^2$. Hence the tail contributes at most $\sqrt5\,d e^{-d/8}\le1/d^2$ by Cauchy–Schwarz. The last comparison holds at 192 and improves thereafter.

## 5. Finite certificate and the jump

[Code](check.py) · [Output](check_output.txt) · [Record](log.md). Run `python -B -I -X utf8 check.py` with the standard library. All decisions use integer or rational inequalities. To reproduce the bounds for $G$, evaluate the moments of $t^{2a}$ under the unnormalized weight $e^{3xt^2/2}$ by summing
$$
 \sum_{j=0}^{100}\frac{(3x/2)^j}{j!(2j+2a+1)},\qquad a=0,1,2.
$$
For $0\le x\le10$ the omitted terms total at most $2\cdot15^{101}/101!$. Ratios bound the mean and variance of $P_2$. Logarithms use the positive odd series in $(z-1)/(z+1)$ with geometric tail and the correction $-x/2$. On a grid of spacing $0.04$, $G''<0.231$. As the third centered moment has absolute value at most $1.5G''$, taking the nearest grid point gives $G''\le0.231/(1-0.03)<0.24$ throughout. For $y\ge10$ the majorants of Sec. 2 exceed $y$ by their values and slopes at 10, while $G(y)\le y$.

The two product lines intersect at $J_c\in(6.81218,6.81220)$. On the intervals $[0.202,0.212]$, $[0.212,0.220]$ and $[0.220,0.230]$ use respectively $x=0.94,0.98,1.02$ in (3). The difference of the lower and upper bounds is concave in $r$ on each interval. For fixed $r$ the product envelope minus (3) decreases up to $J_c$ and increases thereafter, by direct slope comparison. Therefore check each endpoint in $r$ at $J_c$ with the gain (4), and at 6.70 and 6.90 without the gain. At $d=192$ the smallest margin exceeds $0.00005$. The errors at the outer endpoints decrease in $d$. At the intersection the coefficient of $1/d$ in the error in (3) exceeds that in the gain, so the net error also decreases. This excludes the entire closed range $0.202\le r\le0.230$.

By (2), at differentiability points $e$ avoids the interval between $0.202^2/3+5I_d/4$ and $0.230^2/3$, of width greater than $0.0007$. The derivative at zero is zero by the independent state, and slopes tend to $1/3$ at infinity by the bond upper bound and product trials concentrated in arbitrarily small fixed caps. Convexity forces a jump across the gap at some positive finite $J$. Indeed, take the supremum of differentiability points with low slope and approach it from each side by differentiability points. Finally convert the slope jump by the factor $3d$. The proof controls the energy derivative and does not classify the phases.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
