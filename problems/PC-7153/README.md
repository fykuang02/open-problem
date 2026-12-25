# Robust collision invariants from finitely many resonance patches

[PC-7153](https://openrsi.foundation/openrsi-physics/commons/p/PC-007153/) asks for classification on the pinned effective four-phonon branch. See [Aoki, Lukkarinen and Spohn, Eq. (4.9)](https://arxiv.org/pdf/cond-mat/0602082) and [Germain, La and Menegaki, Section 7.2](https://arxiv.org/pdf/2606.01358). Wavenumbers have period $2\pi$.

**Prior result.** The classification asked for is already in [veridiscoverLab, *Collision invariants of a pinned chain and macroscopic transport in truncated wave kinetics*, September 9, 2026](https://veridiscover.org/papers/resonance-kinetics.pdf). Their Theorems 2.1, 2.7 and 2.10 give the measurable classification, a positive gap and a closed-form realization. The smoothing and compactness ideas below overlap with that work. I give an alternative local velocity argument for the base case and address stability under changes of dispersion, exponent and available collisions. No priority is claimed for the fixed-dispersion classification.

## Result

Fix $0<\delta<1/2$ and write $w(x)=\sqrt{1-2\delta\cos x}$ and $v=w'$. There are finitely many open rectangles $U_i=I_i\times J_i$ in the coordinates $(x,z)$ and positive constants $c,C$ with the following property.

* For **every** real periodic dispersion $W$ with $\|W-w\|_{C^1}<c$, use on each rectangle the regular collision continued from the effective branch for $w$. Thus $t_i=x+y_i-z$ and $W(x)+W(y_i)=W(z)+W(t_i)$. No parity assumption on $W$ is needed.
* Keep measurable subsets $E_i\subset U_i$ with $\sum_i |U_i\setminus E_i|<c$. Require at least half of each incoming row to remain, meaning $|\{z:(x,z)\in E_i\}|\ge |J_i|/2$ for a.e. $x\in I_i$. In particular one may use the entire rectangles.
* For $1\le p\le\infty$ and $g\in L^p$ put $D_i g=g(x)+g(y_i)-g(z)-g(t_i)$. Then
$$
\inf_{a,b}\|g-a-bW\|_p
\le C\max_i \|D_i g\|_{L^p(E_i,dx\,dz)} . \tag{1}
$$

The same constants work for all these choices together. In particular a measurable function finite a.e. satisfying the identity on the retained sets must equal $a+bW$ a.e. This gives a fixed finite collection of measurement regions, including for sufficiently small further-neighbour perturbations of the pinned dispersion. It imposes no restriction on other branches the perturbation might produce. The proof gives neither explicit sizes for the patches nor a constant uniform at the endpoints of the parameter interval.

Sections 1–4 concern $w$. Section 5 proves (1).

## 1. The branch and its regular patches

For $x\ne z$ choose lifts with $x-z=2d\in(0,2\pi)$. Put $D(u)=w(u+d)-w(u-d)$. The energy condition is
$$
D((x+z)/2)=D(y+d).
$$
The first preimage gives the permutation $y=z$. There is precisely one other preimage away from extrema. Indeed $D'=0$ requires $v(u+d)=v(u-d)$. Squaring, using $v(k)=\delta\sin k/w(k)$, and removing the case $\cos(u+d)=\cos(u-d)$ gives
$$
\cos u\cos d=\delta(\cos^2 u+\cos^2 d).
$$
The removed case forces $\sin u=0$, where the velocities have opposite nonzero signs. When $\cos d\ne0$ the two ratios $\cos u/\cos d$ are $r$ and $1/r$, where $r=2\delta/(1+\sqrt{1-4\delta^2})<1$. Equal signs require $\cos^2u\le\cos^2d$. Thus only $\cos u=r\cos d$ works, and it does give equal velocities. For $\cos d=0$ the same formula gives the two points with both velocities zero. This proves there are exactly two critical points, one maximum and one minimum. The coincident-preimage set is null by taking coordinates $(u,d)$. This describes the unique effective solution in the coordinates of the question.

Call a patch regular here when it is nonpermutational and the four velocities are pairwise distinct. The energy equation has nonzero derivative $v(y)-v(t)$ in $y$, and on this chart
$$
y_z=\frac{v(z)-v(t)}{v(y)-v(t)},\qquad
t_z=\frac{v(z)-v(y)}{v(y)-v(t)} .
$$
Both are nonzero. Each local coordinate change below is smooth. The collision equation on such patches is insensitive to changing representatives on a one-dimensional null set. The same holds for the whole branch up to product null sets. For example, for fixed $y,t$ the above preimage argument with the pairs exchanged gives a smooth inverse off critical values, and the vanishing of $y_z$ or $t_z$ can also be excluded almost everywhere as follows. If $v(z)=v(t)$, each $z$ has at most two candidate $t$. For fixed $z,t$ the incoming energy $w(x)+w(z+t-x)$ is a nonconstant real analytic function of $x$. Its derivative cannot vanish identically since that would require $v(x)=v(z+t-x)$ for all $x$, forcing $z+t=0$ or $\pi$ from the zeros of $v$, both impossible. If $v(z)=v(y)$ and $z\ne y$, there are again finitely many candidates and $w(x)-w(x+y-z)$ is nonconstant. Fubini gives the assertion.

## 2. A transverse patch over every incoming wavenumber

First suppose $v(x)$ is a regular value, including zero. Each such value in the range is taken at exactly two distinct points $x,y_0$. On the positive half-circle put $U=w(x)^2$, which increases strictly. Then
$$
v(x)^2=\frac12-\frac14\left(U+\frac{1-4\delta^2}{U}\right).
$$
The negative half follows by reflection. Zero has preimages $0,\pi$. With $V=w(y_0)^2$ we have $UV=1-4\delta^2$ and
$$
a=v'(x)=\frac{V-U}{4\sqrt U},\qquad
b=v'(y_0)=\frac{U-V}{4\sqrt V}.
$$
In particular $ab<0$ and $a+b>0$. 

Take $z=x+h$ and $t=y-h$. Divide the resonance by $h$ and extend through zero using
$$
\int_0^1 v(x+sh)\,ds=\int_0^1 v(y-sh)\,ds.
$$
The implicit function theorem gives a smooth $y(h)$ through $y_0$ since $b\ne0$, with $y'(0)=(a+b)/(2b)$. Relative to $v(x)$ the first-order coefficients of the four velocities in the order $x,y,z,t$ are
$$
0,\quad (a+b)/2,\quad a,\quad (a-b)/2 .
$$
These are pairwise distinct by the two strict inequalities above. Every sufficiently small nonzero $h$ gives a regular patch through $(x,x+h)$.

The two remaining $x$ have $\cos x=r$. Use the exact resonance
$$
(x,\pi-x)\longrightarrow(-x,\pi+x).
$$
The incoming velocities have the same sign but unequal magnitudes because $0<r<1$. The outgoing velocities are their negatives. These are regular patches as well.

## 3. Smoothing

Take a small product rectangle $I\times J$ inside any such patch and average the collision equation in $z$ against a smooth probability density compactly supported in $J$. For almost every $x\in I$ this represents $g(x)$ as the integral of $g(z)+g(t)-g(y)$ against that density. For each of $y,t$ change the integration variable to the argument of $g$. On a slightly smaller rectangle the derivative in $z$ is bounded away from zero and the coordinate map is injective in $z$. The resulting kernels extended by zero are smooth because the density has compact support in the chart. Thus the right hand side is smooth even for $L^1$ data. The local representatives agree on overlaps by continuity. The preceding section covers the entire circle.

With this smooth representative the equation holds pointwise on every regular patch by continuity. We only need the regular patches and limits taken from inside them.

## 4. Rigidity in velocity space

Let $f=g'$. At each regular quartet the gradients of momentum and energy conservation in four independent variables are independent. Their common level set is locally the graph used above. The additive defect of $g$ vanishes there. Its differential is therefore a linear combination of the two constraint differentials. Cancelling the signs gives
$$
f(k)=A+Bv(k)\qquad(k=x,y,z,t)
$$
with the same coefficients for this quartet.

For any regular velocity use the forward family in Section 2. Divide $g(x+h)-g(x)=g(y(h))-g(y(h)-h)$ by $h$ and take the limit. This gives $f(x)=f(y_0)$. Consequently $f=F\circ v$ over the entire open velocity interval, with $F$ smooth there by local inversion. Now, for arbitrarily small nonzero $h$, the values of $F$ at the three distinct arguments $v(x),v(y(h)),v(x+h)$ lie on one line. Their second divided difference is zero. All three arguments tend to $v(x)$, so $F''(v(x))/2=0$. This includes zero velocity. The open interval is connected, hence $F$ is affine throughout. Continuity handles the extrema. Integrating $g'=A+B w'$ around the circle gives $A=0$. The converse follows from energy conservation.

## 5. Uniformity, including incomplete observations

### Choose a finite family once

Choose finitely many regular smoothing rectangles whose incoming intervals cover the circle. Shrink them as necessary so their closures lie in regular charts with the injectivity and derivative bounds of Section 3. One may use the **uniform** average on each $J_i$ for the compactness step. The smaller smooth weights of Section 3 remain available for proving smoothness of exact invariants.

Let $\psi_i$ be a smooth partition of unity subordinate to the incoming intervals. Define
$$
K_0 g(x)=\sum_i\psi_i(x)\frac{1}{|J_i|}
\int_{J_i}[g(z)+g(t_i)-g(y_i)]\,dz
$$
using the unperturbed branches. This operator is compact on $L^1$. For the two composed terms, consider approximating the uniform densities by smooth compactly supported densities differing by at most $\epsilon$ in $L^1$. To justify operator-norm approximation on $L^1$, we also need derivatives in $x$. Differentiating the collision gives
$$
(y_i)_x=\frac{v(t_i)-v(x)}{v(y_i)-v(t_i)},\qquad
(t_i)_x=\frac{v(y_i)-v(x)}{v(y_i)-v(t_i)} .
$$
These are nonzero too. However the $g(z)$ term is independent of $x$ and an approximation to its sharp weight need not converge in operator norm. Keep that finite-rank term unchanged and smooth only the two composed terms. Integrating each of their absolute errors first in $x$, with the above change of variables, bounds their $L^1\to L^1$ operator error by $O(\epsilon)$. Thus compactness follows.

Every exact invariant on this family belongs to the fixed space of $K_0$, a finite-dimensional space by compactness of its unit ball. If the joint kernel of these defects contains a noninvariant, Sections 3 and 4 give a regular rectangle on which that element fails the identity on a set of positive measure. Add this rectangle with the same closure and derivative requirements. Each addition strictly reduces the dimension. This produces a finite family whose joint $L^1$ kernel for $w$ is precisely $\operatorname{span}(1,w)$. Keep the original partition for averages, giving any added charts weight zero.

### Stability of the charts

On each fixed closure, the derivative of the resonance equation in $y$ is bounded away from zero. For $W$ close in $C^1$ there is a unique nearby continuation of the branch. Indeed take a narrow tube in $y$ about the original graph, with derivative of constant sign bounded away from zero and opposite signs of the equation at the two ends. The same properties hold after perturbation. The mean value theorem gives uniform convergence of the roots as $W\to w$, and implicit differentiation gives convergence in $C^1$. In particular $z\mapsto y_i,t_i$ are still injective with Jacobians bounded above and below, using small coordinate intervals. All three pullbacks of $g$ appearing in the average have uniformly bounded integrals of their absolute values over each $z$ row, by a constant times $\|g\|_1$. Pullbacks of $g(x)$ satisfy the analogous bound on the rectangle as a whole.

### A contradiction sequence

Suppose no such $c,C$ existed. We could then find dispersions $W_n\to w$ in $C^1$, total deleted areas tending to zero, exponents $p_n\in[1,\infty]$ and functions $g_n$ with
$$
\|g_n\|_{p_n}=1,\qquad
\int g_n=\int g_n W_n=0,\qquad
\max_i\|D_{i,n}g_n\|_{L^{p_n}(E_{i,n})}\to0 .
$$
Indeed subtract the moment projection onto $1,W_n$ using their invertible Gram matrix, which preserves the defect, then divide by the resulting norm, at least the original distance. The $L^1$ norms are uniformly bounded by Hölder.

Let $K_n$ use the perturbed maps and uniform averages on each retained row, renormalized by its retained length. Then
$$
\|K_n g\|_\infty\le C_1\|g\|_1,\qquad
\|g_n-K_n g_n\|_{p_n}\to0.
$$
The first follows from the uniform row bound. The second follows by averaging the defect and Jensen's inequality, with row denominators bounded below by half the fixed lengths. The constants are uniform even as $p_n$ approaches either endpoint.

Write $g_n=u_n+e_n$ with $u_n=K_ng_n$ uniformly bounded and $\|e_n\|_1\to0$. Let $L_n$ be the perturbed average using all rows without deletions. Then
$$
\|(K_n-L_n)g_n\|_1\to0.
$$
On $e_n$ this follows from the two row bounds. On $u_n$ the difference of averages of a bounded function is bounded by twice its supremum times the removed fraction, whose integral tends to zero. This step handles the possibility that the retained sets have no interior and very irregular boundaries.

Also $\|L_n-K_0\|_{L^1\to L^1}\to0$. To see this, keep the unchanged $g(z)$ term and approximate the other two row weights smoothly as before. The error estimate in $x$ is uniform for all large $n$. For fixed smooth compact weights, changing the variable $z$ to $y_i$ or $t_i$ gives uniformly converging continuous kernels by $C^1$ convergence of the maps and their local inverses, with zero extension across the moving endpoints. This proves the operator convergence.

It follows that $g_n-K_0g_n\to0$ in $L^1$. Take a subsequence converging in $L^1$ to $g$ by compactness. All pullbacks converge in $L^1(U_i)$ to the unperturbed pullbacks of $g$, first by the uniform integral bounds for the error $g_n-g$ and then by approximating $g$ by continuous functions. Vanishing of the defects on the retained sets implies vanishing of the limiting defects on the full rectangles by absolute continuity of the integral and the small deleted area. Hence $g\in\operatorname{span}(1,w)$. The two moment conditions force $g=0$. Finally $\|K_ng_n\|_\infty\to0$ by the row bound, contradicting normalization even for varying $p_n$. This proves (1).

For a finite a.e. measurable exact solution on the retained sets, choose $M$ so that $\{|g|>M\}$ has sufficiently small measure. In every original averaging rectangle the three arguments $z,y_i,t_i$ hit this set on a union of row lengths smaller than $|J_i|/2$ by the same change of variables. For almost every incoming $x$ one can thus use a retained collision where all three values are bounded by $M$ and the identity holds. This gives $|g(x)|\le3M$ a.e. and (1) applies.

[check.py](check.py) solves the secant equation numerically and tests transversality at representative regular and extremal charts. [Output](output.txt). The stability theorem uses exact estimates.
