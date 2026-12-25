# A single limiting thermal component and the possible acoustic defect

For [PC-7154](https://openrsi.foundation/openrsi-physics/commons/p/PC-007154/) write $x=\xi/2\in(0,\pi)$, $w=\sin x$ and integrate in $dx$ throughout. The endpoints represent one point. Assume bounded initial data positive almost everywhere with $\int\log f(0)>-\infty$, including all data bounded away from zero. No smallness or restriction on the energy ratio is imposed.

**Partial theorem.** Every global bounded-on-finite-intervals solution has a **single** spectrum $F=1/(a+bw)$ with $a>0,\ a+b>0$ such that
$$
 \int w|f(t)-F|\to0,\qquad
 f(t)\,dx\rightharpoonup F\,dx+m\delta_0,\qquad
 \int\log f(t)\to\int\log F.
 \tag{1}
$$
Here $m=\int f(0)-\int F\ge0$. Thus energy is fully retained, and failure of convergence in ordinary $L^1$ is equivalent to a positive zero-mode atom. Further, if $T_*<\infty$ is a maximal lifetime, then
$$
 \int_0^{T_*}\int\sqrt w\,f(t)^2\,dx\,dt=\infty.
 \tag{2}
$$
In particular a uniform bound on this spatial moment along the maximal trajectory implies global existence and $L^1$ convergence to the spectrum specified in the question. Uniform $L^p$ control for $p\ge2$ implies convergence in all finite $L^q$ with $1\le q<p$. Neither the absence of finite-time blow-up nor $m=0$ without a further hypothesis is asserted.

See [Germain, La and Menegaki](https://arxiv.org/abs/2409.01507) for perturbative stability, and [their review](https://arxiv.org/abs/2606.01358), especially Sections 6–8, for the homogeneous equation, entropy and resonance geometry. The proof below uses compactness of reciprocal occupations at small dissipation and an estimate to prevent loss of log entropy at the acoustic ends.

## 1. Bounds on the collision measure

Use subscripts $0,1,2,3$ for $x,y,z,h$ and write $d\mu=dx\,d\mu_x$ for the nontrivial delta measure multiplied by $w_0w_1w_2w_3$. Constants absorb the angular normalization. It is symmetric in the incoming pair, in the outgoing pair and under interchange of pairs.

For fixed $x,z$ we have $h=x+y-z\pm\pi$ on nontrivial collisions. The equation for $y$ is $\sin y+\sin(x+y-z)=\sin z-\sin x$. There are at most two roots in the open interval and
$$
 (\cos y-\cos h)^2
 =4\cos^2((x-z)/2)-(\sin x-\sin z)^2
 =(\cos x+\cos z)^2+4\sin x\sin z .
$$
Consequently the density of the $x,z$ marginal is bounded by $C\sqrt{w(x)w(z)}$. This applies to **any crossed pair**. In particular all single marginals are bounded. Row estimates are understood almost everywhere.

With $M=\|f(t)\|_\infty$ the gain is bounded by $M\int(f_2^2+f_3^2)d\mu_x$. Gronwall applied to the integral equation and the given continuation criterion prove (2). We also need the lower estimate
$$
 \partial_t f(t,x)\ge -A(t,x)f(t,x),\qquad
 A=\int f_1(f_2+f_3)d\mu_x,\qquad
 \int A\,dx\le C M_0^2,
 \tag{3}
$$
where $M_0=\int f$ is conserved, as is $E_0=\int wf$, by pair symmetries. The last estimate uses the crossed pairs $y,z$ and $y,h$. On finite time intervals of existence $A$ is also bounded pointwise in essential supremum.

Put $g=1/f$, $\Delta=g_0+g_1-g_2-g_3$,
$$
 D(f)=\int f_0f_1f_2f_3\Delta^2\,d\mu,\qquad S(f)=\int\log f.
$$
Then $S(t)-S(s)=\tfrac14\int_s^t D(f(r))\,dr$. Indeed positivity and finite log entropy persist by (3). Integrate the pointwise logarithmic derivative first in time. Its four expanded terms have bounded negative terms on finite intervals and integrable positive terms by the resulting logarithm identity and $\log^+ f\le f$. Symmetrizing now gives the square. Since $S$ is bounded above by Jensen, $D$ is integrable over a global trajectory and
$$
 \sup_t\int \log^+ g(t)\le M_0-S(0).
 \tag{4}
$$

## 2. Compactness at times of vanishing production

Take any sequence $f_j=f(t_j)$ with $t_j\to\infty,\ D_j\to0$. On each compact interior interval in $x$ use finitely many small rectangles in $x,y$ representing regular collisions. For instance take $x+y<\pi$ with small positive $y$ and
$$
 z,h=\frac{x+y+\pi}{2}\ \pm\arccos\left(\frac{\sin x+\sin y}{2\cos((x+y)/2)}\right).
$$
They are distinct and interior for sufficiently small positive $y$ at every fixed interior $x$. On each closed rectangle $d\mu$ has smooth strictly positive density and $y\mapsto z,h$ have derivatives bounded away from zero. Indeed $z_y=(\cos y-\cos h)/(\cos z-\cos h)$ and no incoming angle equals an outgoing one on this branch.

By (4) and the bounded inverse Jacobians, choose $B\ge1$ so large that for every $j,x$ on a rectangle at least half the $y$ interval has $g_j(y),g_j(z),g_j(h)\le B$. On this subset, if $g_j(x)>6B$, the dissipation integrand before the measure is at least $g_j(x)/(4B^3)$. Covering compacts gives
$$
 \int_K g_j\,\mathbf1_{\{g_j> C_K\}}\le C'_K D_j.
 \tag{5}
$$
On any regular compact patch $\Delta_j\to0$ in $L^1(dx\,dy)$. To see this, apply (5) on a compact containing all four projections. Where all four reciprocals are below the resulting fixed cap the squared defect is controlled by $D_j$. The complement has vanishing area and the four terms are integrable there with vanishing integrals, by (5) and bounded projection densities.

Average the defect identity with a smooth probability cutoff inside the $y$ interval. It writes $g_j(x)$ up to vanishing $L^1$ error as an average of $g_j(z)+g_j(h)-g_j(y)$. Changing variables in each term gives smooth compactly supported kernels with uniformly bounded derivatives on smaller rectangles. Hence by (5) these averages are precompact there. A diagonal extraction gives $g_j\to g$ locally in $L^1$ and almost everywhere, with $g$ smooth by the same identity. The collision identity holds on every regular patch first almost everywhere by substitution and then everywhere by smoothness. Fatou gives $\int 1/g\le M_0$, so $g>0$ almost everywhere.

For clarity here is a short classification that uses no endpoint regularity assumption. For small $u>0$ and fixed $\alpha>0$ take the quartet
$$
 (u,Y,Z,\pi-\alpha u),\quad
 Y=\arccos\frac{\sin u-\sin(\alpha u)}{2\sin((1+\alpha)u/2)}
       -(1+\alpha)u/2,\qquad Z=Y+(1+\alpha)u.
 \tag{6}
$$
These are regular and $Y(0,\alpha)=2\arctan\sqrt\alpha$ by smooth extension. Thus
$$
 g(u)-g(\pi-\alpha u)=g(Z)-g(Y)
 =u(1+\alpha)g'(2\arctan\sqrt\alpha)+O(u^2).
$$
The right side is smooth down to $u=0$ locally also in $\alpha$. Differentiating in $\alpha$ at one and dividing by $u$ shows $g'(\pi-u)$ has a finite limit. At $\alpha=1$ the identity then gives equal endpoint values and one-sided first derivatives exist. Taking first coefficients for every $\alpha$ gives
$$
 g'(2\arctan\sqrt\alpha)=
 \frac{g'(0)+\alpha g'(\pi)}{1+\alpha}.
$$
This is affine in $\cos x$, with the constant term zero by equality of endpoint values. Hence $g=a+bw$. Nonnegativity and integrability of $1/g$ exclude zeros including at the endpoints.

In fact $f_j\to F=1/g$ in $L^1_{\rm loc}$. On each rectangle the three partners converge in measure to their limiting reciprocals **uniformly in the choice of $x$** in the sense of the $y$-measure of the bad set, by substitution. Since $g(x)$ is bounded below there, when $g_j(x)$ is smaller than a fixed sufficiently small threshold, at least half the $y$ interval has $|\Delta_j|$ bounded below and all partner reciprocals bounded above. This uses the limiting collision identity. Thus $D_j$ bounds a positive constant times the integral of $f_j$ on that tail. The bounded part converges by truncation. By $M_0<\infty$ and $w\to0$ at both ends this proves weighted $L^1$ convergence, so $\int wF=E_0$.

## 3. No missing logarithmic entropy

Write $G=\log^+ g_j$ and $d(x)=\int f_0 f_1 f_2 f_3\Delta_j^2\,d\mu_x$ for the current sequence element. For (6) with $u=x$ small and $2\le\alpha\le3$, both $Y,Z$ stay in a fixed compact interior interval and their derivatives in $\alpha$ are bounded above and below by positive constants. The Jacobian $|\cos Z-\cos(\pi-\alpha x)|$ is also bounded above and below. Therefore the row measure on this chart dominates $c x^2\,d\alpha$. By (4) one may ensure $g_j(Y),g_j(Z)\le B$ on a set of $\alpha$ of length at least $3/4$ for every such $x$, increasing $B$ once.

Write $W=f_0f_1f_2f_3\Delta_j^2$. On this good set,
$$
 G(x)\le C_B+G(\pi-\alpha x)+\log(1+W).
$$
Indeed if $g_j(x)>2(g_j(\pi-\alpha x)+B)$ then $W\ge g_j(x)/(4B^2 g_j(\pi-\alpha x))$, and otherwise the claim is immediate. Averaging and using Jensen gives
$$
 G(x)\le C_B+\tfrac43\int_2^3 G(\pi-\alpha x)d\alpha+
 \log(1+C d(x)/x^2).
$$
Reflect all angles for the other end. Let $T_j(\epsilon)$ be the integral of $G$ over both end strips of width $\epsilon$. The substitution costs at most $1/2$, and
$$
 T_j(\epsilon)\le \tfrac23 T_j(3\epsilon)
       +C\epsilon(1+|\log\epsilon|).
 \tag{7}
$$
For the last term use $\log(1+C d/x^2)\le 2|\log x|+\log(1+C d)$ and Jensen with $\sup_j D_j<\infty$. Taking the supremum over $j$ then the limit $\epsilon\downarrow0$ in (7), finiteness from (4) forces a zero limit. On interior compacts $\log^+ g_j$ converges in $L^1$ by (5). The positive logs of $f_j$ are uniformly integrable everywhere by the mass bound and sublinear growth. Thus $S(F)=\lim_{t\to\infty}S(f(t))$.

There is at most one such $F$ given $E_0,S(F)$. For two distinct candidates strict concavity gives
$$
 S(F_2)-S(F_1)< a_1\int(F_2-F_1)
$$
by equal energy. Equal entropy would force both strictly larger and strictly smaller mass upon interchanging the indices. Hence the compactness conclusion at good times is independent of subsequence.

## 4. All times and the zero-mode alternative

For any sequence $t_j\to\infty$ choose $s_j\le t_j$ with $t_j-s_j\to0$ and $D(f(s_j))\to0$. For instance take intervals ending at $t_j$ of length the square root of the dissipation tail from $t_j-1$ plus $1/j$, eventually at most one, and use averaging. By (3) with $U_j(x)=\int_{s_j}^{t_j}A(r,x)\,dr$,
$$
 f(t_j)\ge f(s_j)e^{-U_j},\qquad \|U_j\|_1\to0 .
$$
Therefore $\int w(F-f(t_j))_+\to0$ using the weighted convergence at $s_j$ and boundedness of $F$. Energy conservation gives the other half. This proves (1), since local convergence and conserved mass identify the weak limit on the torus. With $m=0$ the same reasoning using equal masses gives ordinary $L^1$ convergence. A bound on $\int\sqrt w f^2$ makes the family uniformly integrable by Cauchy–Schwarz and integrability of $w^{-1/2}$. Interpolation gives the stated $L^q$ conclusions. This topology avoids imposing a value at the collisionless acoustic point.

## Reproduction

Run `python -I -B -X utf8 check.py` using standard Python. [The check](check.py) tests the crossed Jacobian, the dilation chart and the pointwise log estimate over several scales. [Output](output.txt) records the tests. No long-time extrapolation is used.
