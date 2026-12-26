# PC-7514 · The half-gap transition on oblique two-tori

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-007514/) · [Chen, Liu and Saloff-Coste](https://www.numdam.org/item/10.5802/afst.1183.pdf) · [AIM counterexample recorded by Clopen](https://clopen.solutions/OP-01345/)

Use normalized measure on two angles of period $2\pi$. Write $\alpha(c,b)$ for the sharp constant with energy
$$
 E(f)=\int (f_x^2-2cf_x f_y+b f_y^2),\qquad 0\le c\le1/2,\quad b\ge1.
$$
This is the usual planar reduction in gap units. Select a shortest dual vector as the first, complete it to a basis, reduce the component of the second along the first modulo integers and choose its sign. After scaling the first length to one this gives exactly the displayed domain. Conversely the Fourier eigenvalues $(i-cj)^2+(b-c^2)j^2$ have minimum one off zero. For $|j|=1$ minimize over the nearest integer to $cj$, and for $|j|\ge2$ use $b-c^2\ge3/4$.

**Result.** There is a convex nondecreasing threshold $b_*(c)$ for equality $\alpha=1/2$, with equality exactly for $b\ge b_*(c)$. Moreover:

* On the rhombic line $b=1$ equality holds exactly for $0\le c\le c_0$, where $0<c_0\le 1/\sqrt{10}$.
* For every $c>0$, $b_*(c)<1+c^2$. Thus the sharp half-gap branch extends strictly beyond the Schur complement bound.
* When $c>c_0$, a nonconstant optimizer exists at $b=b_*(c)$, and $\alpha(c,b)$ has a corner there as a function of $b$. Its left derivative is positive and its right derivative zero.

[Denis Titov, #8956](https://github.com/OpenRSI-Foundation/physics-commons/issues/8956), gives an effective general formula. [Sections 6–7 of that proof](https://github.com/DTitovAI/physics-commons-research/blob/395c058b97e5fc8160e634fabb53dc8bd5178877/pc-7514-flat-torus/proof.md) obtain the Schur branch and a transition on $c=1/2$ at $h_*=b_*(1/2)-1/4>0.83$, with $h_*\le1$. Here the upper inequality is strict and the transition is nondifferentiable. I do not compute the exact threshold curve or the sharp values off the equality branch.

## 1. Endpoints and convexity

Test $1+\epsilon\cos x$ to see $\alpha\le1/2$. The set of equality is the intersection of the half-spaces $2E(f)\ge\operatorname{Ent}(f^2)$, hence closed, convex and upward closed in $b$. Extending to negative $c$ gives symmetry by reflection in $y$. Thus once the threshold is finite it is convex and nondecreasing for $c\ge0$.

We need strictness of the circle inequality on nonconstants. For a density $p$ of mean one use the circle heat flow $p_s$ and set $g=\sqrt{p_s}$. For $s>0$ integration by parts gives
$$
 I(s)=4\int(g')^2,\qquad I'(s)=-8\int\left((g'')^2+\frac{(g')^4}{3g^2}\right)\le-2 I(s),
$$
using $g_s=g''+(g')^2/g$ for the time derivative and the circle Poincaré inequality. The inequality is strict for nonconstant $p$, since no nonzero Fourier mode disappears at finite time. With $p=f^2/\int f^2$ and $f\in H^1$, the convolution Cauchy–Schwarz inequality gives $I(s)\le 4\int(f')^2/\int f^2$ even when $f$ has zeros. Integrate the exponential decay and use $\operatorname{Ent}(p)=\int_0^\infty I(s)\,ds$, by heat dissipation and continuity at zero. This yields $\operatorname{Ent}(f^2)\le 2\int(f')^2$ with strict inequality for nonconstants. A real $H^1$ circle function of constant modulus is constant.

At $b=1+c^2$, decompose entropy in $y$ and then $x$. The first term costs at most $2\int f_y^2$, and the second at most $2\int(f_x-c f_y)^2$, since
$$
 \left|\frac{d}{dx}\|f(x,\cdot)\|_2\right|\le\|f_x(x,\cdot)-c f_y(x,\cdot)\|_2
$$
by periodic integration by parts and the norm derivative rule. This is Titov's Schur estimate. Equality would force almost every fibre to be constant by strictness, and then the same in $x$. Thus the endpoint has no nonconstant optimizer.

## 2. A uniform obstruction to small optimizers

Put $F(f)=E(f)-\operatorname{Ent}(f^2)/2$. For mean-zero $v$ small in $H^1$,
$$
 F(1+v)=Q(v)-\frac13\int v^3+\frac1{12}\int v^4+
              \frac14\left(\int v^2\right)^2+O(\|v\|_{H^1}^5),
 \qquad Q(v)=E(v)-\int v^2 .
 \tag{1}
$$
This Taylor expansion is valid without a uniform pointwise bound. For $(1+t)^2\log(1+t)^2$ the remainder after degree four is bounded by $C|t|^5$ globally, by continuity at $t=-1$ and growth at infinity. Use the two-dimensional $H^1$ embedding in $L^5$ and expand the scalar normalization separately.

First work at $b=1,\ 0\le c<1/2$. By independent translations the first-frequency component can be written $p=A\cos x+B\cos y$. Write $v=p+w$ with $w$ perpendicular to constants and the entire first eigenspace. Then $Q(w)\ge c_1\|w\|_{H^1}^2$ locally uniformly in this parameter range, by ellipticity and the spectral separation. As $\int p^3=0$, (1) gives
$$
 F(1+v)=Q(w)-\int p^2 w+\frac1{12}\int p^4+
 \frac14\left(\int p^2\right)^2+
 o\big((A^2+B^2)^2+\|w\|_{H^1}^2\big).
 \tag{2}
$$
For example the mixed fourth-order term $O(\|p\|_\infty^3\|w\|_2)$ is little-oh by the quadratic inequality for products, and mixed cubic terms with at least two $w$ factors are controlled by Sobolev embedding.

On the complement write $Q(w)=\langle w,Dw\rangle$ and let $P$ project onto that complement. Completing the square gives $Q(w-w_0)$ with $w_0=D^{-1}Pp^2/2$, plus the quartic expression
$$
 \frac1{12}\int p^4+\frac14\left(\int p^2\right)^2
 -\frac14\langle Pp^2,D^{-1}Pp^2\rangle
 =\frac{A^4+B^4}{12}-\frac{c^2 A^2B^2}{1-4c^2}.
 \tag{3}
$$
Indeed the modes $\cos 2x,\cos 2y,\cos(x+y),\cos(x-y)$ have respective amplitudes in $p^2$ of $A^2/2,B^2/2,AB,AB$ and eigenvalues in $D$ of $3,3,1-2c,1+2c$. This is a Fourier use of the [quartic perturbation criterion, Proposition 2.1](https://airr.science/papers/ARR-2026-3KR3HH5HFS904BYJ/versions/v1/). Keeping the positive square in (2) also gives a stability conclusion.

For $c>1/\sqrt{10}$ below $1/2$, (3) is negative at $A=B\ne0$. Take $w=w_0$ and small amplitudes. At $c=1/2$ use the positive cubic moment of $\cos x+\cos y+\cos(x+y)$ in (1) instead. Both give $\alpha<1/2$. In the other direction, on any compact subinterval of $[0,1/\sqrt{10})$ the quartic dominates a positive multiple of $(A^2+B^2)^2$. Since $\|w_0\|_{H^1}\le C(A^2+B^2)$, the retained square and quartic dominate the scale of the little-oh in (2). This proves strict positivity of $F$ for all sufficiently small nonzero $v$, uniformly on such subintervals.

For $b>1$ the only shortest pair is $(\pm1,0)$. The same calculation uses only $p=A\cos x$, and (3) reduces to $A^4/12$. The resulting strict local positivity holds uniformly near **every** point with $b>1$ in the parameter domain.

## 3. Passing from local to global

Consider converging parameters and nonnegative tests $f_j$ with $\int f_j^2=1$ and $F_j(f_j)\le0$. Taking absolute values permits this restriction. They are bounded in $H^1$ because
$$
 \operatorname{Ent}(f_j^2)\le\log\int f_j^4
 \le C+4\log(1+\|\nabla f_j\|_2)
$$
by Jensen under $f_j^2$ and Sobolev embedding, whereas the energies dominate a uniform positive multiple of the squared gradient norm. A subsequence converges weakly in $H^1$ and strongly in $L^4$, hence with entropy convergence. Its limit satisfies $F\le0$. If the limit is constant, it is one. The energy bound then gives strong $H^1$ convergence to one, and division by the means puts the tests into the form used in (1).

At $(c,b)=(0,1)$ only constants give $F\le0$ by Section 1. If strict violations occurred arbitrarily close along $b=1$, the compactness argument would force them into the uniform positive neighbourhood of Section 2, a contradiction. Hence $c_0>0$. Convexity and closedness give the asserted interval and (3) gives the upper bound on $c_0$. The identical argument near each $(c,1+c^2)$ with $c>0$ uses the simple shortest pair and rules out strict violations approaching that point from below. This proves $b_*(c)<1+c^2$.

Finally, for $c>c_0$ take strict violations as $b$ increases to $b_*(c)>1$. Local positivity now forbids a constant limit. Thus the limiting nonconstant $f$ has $F(f)=0$ and positive entropy. It must depend on $y$ by the strict circle inequality. For $1\le b<b_*(c)$, testing this same function gives
$$
 \alpha(c,b)\le\frac12-(b_*(c)-b)\frac{\int f_y^2}{\operatorname{Ent}(f^2)}.
$$
The infimum of affine quotients is concave in $b$. Thus at the interior threshold the left derivative is at least the displayed positive slope, while the right derivative vanishes.

[Fourier checks](check.py) · [Output](check_output.txt) · [Research record](log.md). Run `python -B -I -X utf8 check.py` with SymPy.

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
