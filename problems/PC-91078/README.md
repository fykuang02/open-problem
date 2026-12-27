# PC-91078 · A quantitative bound on the reservoir coefficient from finite-scale shape

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091078/) · [Zhang and Cui, #9553](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553) · [their proof](https://github.com/DelicateNorman/quiet-exclusion-networks/blob/2417cf1770c0fa02d21f7d456daeda1d171de849/proof.tex) · [Soga, #10221](https://github.com/OpenRSI-Foundation/physics-commons/issues/10221) · [Soga's analysis](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91078)

**Partial result.** Write $H(s)=\mu([0,s])$ and $h(s)=s^{-3/2}H(s)$. I prove, for all $0<s\le1$,
$$
 \left|h(s)-\tfrac23\sqrt{E/C}\right|
 \le K\left(\sup_{0\le t\le1}\left|s^{-3/2}H(st)-t^{3/2}h(s)\right|\right)^{4/27}.
$$
Thus closeness of the **shape** on a single interval to a power law controls the absolute coefficient. I do not prove that the discrepancy on the right tends to zero.

Soga's [#10221](https://github.com/OpenRSI-Foundation/physics-commons/issues/10221) already gives a quadratic tail estimate, saturation on tangents and the qualitative criterion involving two dilations. These subsume my initial qualitative argument. I use the quadratic estimate here and give the details needed for the boundary bound. The additional result is the finite-scale inequality in Section 4, obtained by controlling a weak-equation residual and the influence of the outer edges. It requires neither absolute continuity of the design nor passage to a tangent. For background on exclusion noise see [Derrida et al.](https://arxiv.org/abs/cond-mat/0310453) and [Akkermans et al.](https://arxiv.org/abs/1306.3145).

## 1. Inputs and tests

I use the continuum results of Sections 4–8 of the linked proof, subject to review. The minimizing measure has full support, no endpoint atoms and $H(r)\asymp r^{3/2}$. There is a continuous symmetric kernel $f$ vanishing on the perimeter, with
$$
 \int f_x(x,y)^2\,dx\le C \quad\text{for every }y,\qquad
 \text{equality for }\mu\text{-almost every }y .
$$
Its weak equation, by symmetrization of their (4), is
$$
 \int f_x g_x\,dx\,d\mu(y)+\int f_y g_y\,dy\,d\mu(x)
       =2\int g(t,t)\,dt . \tag{1}
$$
In particular $|f(x,y)|\le\sqrt{C\min(x,y)}$. The same identities hold for
$$
 f_r(x,y)=f(rx,ry)/\sqrt r,\qquad \mu_r(dy)=r^{-3/2}\mu(r\,dy)
$$
on the enlarged square. Either side of (1) acquires the same factor under the change of variables.

We can use continuous tests zero on the boundary, with bounded one-dimensional section energies in both directions. Indeed, bilinear grid interpolation converges uniformly and retains those bounds by one-dimensional averaging of derivatives and convex combination. For each fixed section the derivatives converge weakly in ordinary $L^2$ since the uniform limit fixes the weak derivative. Apply dominated convergence to the section pairings. The finite sums of tensor hats themselves are admissible by separate one-dimensional $H^1_0$ approximation. The same argument works for compactly supported tests on a quadrant, vanishing on its axes.

## 2. The off-diagonal input

Here are details of the quadratic tail property also established by Soga. There are constants $K,d>0$ such that with $T=1/r$, for $0<L<T$, $0\le y\le dL$,
$$
 \int_L^T |(f_r)_x(x,y)|^2\,dx\le K(y/L)^2,\qquad
 |f_r(L,y)|\le K y/\sqrt L . \tag{2}
$$
The pointwise estimate extends to $y\ge dL$ by increasing $K$ and using the section bound. All constants below can depend on the two mass bounds and $C$.

It suffices to work on a single strip $L\le x\le\min(2L,T)$. Rescale by $L$ using Section 1, so $L=1$, write $f,\mu$ for the rescaled pair on $[0,T']$ with $T'=T/L>1$, and choose $0<d<a<1/4$, $b>6$. Take $a$ small and $b$ large so $\mu((2a,1/2))$ and, if $T'>b$, $\mu((3,b/2))$ are bounded below by fixed positive constants. This follows by subtracting the upper and lower cumulative power bounds at separated radii strictly inside each interval. Use the source-free rectangle $[a,\beta]\times[0,d]$ with $\beta=\min(b,T')$. Subtract the bilinear interpolant of the corners, a solution of the homogeneous equation. Its horizontal slope is $O(y)$ and the residual data on each edge vanish at the corners with derivative norm squared at most $C$ by subtraction of the chord.

Here is the separation argument in detail. For a vertical edge use the Dirichlet string basis $e_i$ on $(0,d)$ normalized in $L^2(\mu|_{(0,d)})$, with
$$
 \int e_i' v'\,dy=\lambda_i\int e_i v\,d\mu .
$$
The inclusion from $H^1_0$ with derivative norm is compact, injective by full support and has dense range. The compact spectral theorem gives this basis and the derivative Parseval formula $\sum_i\lambda_i u_i^2=\int|u'|^2$ for data $u=\sum_i u_i e_i$. Any endpoint atoms of a restricted string are omitted. The zero-boundary tensor tests have zero tangential derivative on that edge, so atoms there do not contribute. The extension from the left edge is
$$
 \sum_i u_i e_i(y)h_i(x),\qquad h_i''=\lambda_i h_i\mu
$$
in distributions on $(a,\beta)$, with $h_i(a)=1,h_i(\beta)=0$. Minimize $\int |h'|^2+\lambda_i\int h^2d\mu$ at these endpoints. Truncation gives $0\le h_i\le1$, so $h_i$ is convex and decreasing. This series converges uniformly by the derivative tail bound in $y$. It also converges in the two weighted energies since testing the minimum against the straight chord costs at most $1/(\beta-a)+\lambda_i\mu((a,\beta))$. The modal equations give the source-free equation against products of zero-boundary tests. Construct the right and upper extensions in the same way. The lower trace is zero. When $\beta=T'$ the right extension vanishes.

To see that these extensions recover the residual, pair the difference with every tensor of the two Dirichlet string bases. Its coefficient in the product speed measure times the sum of the eigenvalues is zero by the two one-dimensional identities. Boundary traces vanish, the required sections are in $H^1_0$ almost everywhere by energy convergence, and the tensor tests extend by zero. Full support and continuity give pointwise equality.

For the upper extension each vertical profile rises convexly from 0 to 1, so is at most $y/d$. Orthogonality in the horizontal derivative therefore bounds its horizontal energy by $C(y/d)^2$. For the left extension the Green kernel on $(0,d)$ gives
$$
 |e_i(y)|\le y\lambda_i\mu((0,d))^{1/2},\qquad
 \sum_i1/\lambda_i\le d\mu((0,d)).
$$
Indeed the kernel is bounded by $y$ and $\|e_i\|_{L^2(\mu)}=1$. For the sum apply Bessel to point evaluation in the derivative norm with orthonormal family $e_i/\sqrt{\lambda_i}$ and integrate in the design measure.

The left profile has slope of magnitude at most $1/a$ at $2a$ by convexity. Integrate $h_i''=\lambda_i h_i\mu$ between $2a$ and $1/2$, using monotonicity of $h_i$, to get $h_i(1/2)\le K/\lambda_i$. Convexity now bounds $|h_i'|$ by $2K/\lambda_i$ for $x\ge1$. If the right extension is present, its increasing profile similarly has slope at most $2/b$ at $b/2$. The mass between $3$ and $b/2$ bounds its value at $3$ by $K/\lambda_i$ and hence its slope for $x\le2$ by $K/\lambda_i$. One-sided derivatives suffice for all these estimates. Thus either side contributes horizontal slope at most
$$
 K y\sum_i |u_i|\le K y\left(\sum_i\lambda_i u_i^2\sum_i1/\lambda_i\right)^{1/2}.
$$
This also justifies summing the differentiated series on the strip. Together the four terms prove the strip bound. Undo the scaling and sum at $L,2L,\ldots$ to obtain the first part of (2). On each strip starting at $l$ the total variation in $x$ is at most $K y/\sqrt l$ by Cauchy–Schwarz. Summing back from the zero trace at $T$ proves the second part.

## 3. Reference kernel

For any $c>0$ the equation on the quadrant with design $p(dy)=c\sqrt y\,dy$ and zero axis data has the explicit solution
$$
 F(x,y)=\frac{\sqrt{\max(x,y)}}c A\left(\frac{\min(x,y)}{\max(x,y)}\right).
$$
As in Section 9 of the proposal, substitution gives the ODE off the diagonal. The coefficient of $-c\sqrt y F_{xx}$ on the diagonal is $2A'(1)-A(1)/2=1$, and the transposed term contributes the other unit. These identities follow row by row by integration by parts, with no contribution from the axes. For every $y>0$ direct integration gives
$$
 \int_0^\infty |F_x(x,y)|^2\,dx=E/c^2. \tag{3}
$$
For $x\ge y$ we have $|F(x,y)|\le K y/\sqrt x$ and $|F_x(x,y)|\le K y/x^{3/2}$ since $A(0)=0$ and $A'$ is bounded. Here $c$ will stay in a fixed compact subinterval of $(0,\infty)$.

## 4. A bound at a single scale

For any $0<s\le1$ set $h(s)=s^{-3/2}H(s)$ and define the discrepancy
$$
 D_s=\sup_{0\le t\le1}\left|s^{-3/2}H(st)-t^{3/2}h(s)\right|.
$$
I claim there is a constant $K$, independent of $s$, such that
$$
 \boxed{\left|h(s)-\tfrac23\sqrt{E/C}\right|\le K D_s^{4/27}.} \tag{4}
$$
This compares the amplitude with the **shape alone** on the interval ending at $s$. For instance a discrepancy of order $s^\alpha$ for some $\alpha>0$ implies an amplitude error of order $s^{4\alpha/27}$. An equivalent upper bound uses the discrepancy of $H(st)/H(s)$ from $t^{3/2}$ since $h$ is bounded above and below. No derivative of $H$ is assumed. This is an a priori estimate, without an optimized constant.

**Change of scale.** Take $B\ge 4$, $r=s/B$, $m=\mu_r$, $c=3h(s)/2$, and let $p$ denote the measure $c\sqrt y\,dy$. These positive $c$ are in a fixed compact subinterval of $(0,\infty)$. Use the explicit $F$ of Section 3 for this value of $c$, without any convergence assumption. Write $W=f_r-F$ and extend $f_r$ by zero off its square. Both kernels have uniform section bounds on the whole quadrant. On $[0,B]$,
$$
 \sup_{z\le B}|(m-p)([0,z])|= B^{3/2}D_s,\qquad
 (m+p)([0,z])\le K z^{3/2}.
$$
Here and below $K$ can increase, independently of $s,B$. Write $a_m$ for the bilinear form on the left of (1) restricted to $[0,B]^2$ with design $m$.

**Control of the residual.** For every continuous, zero-boundary test $g$ on this square with both families of section energies bounded by a fixed constant,
$$
 |a_m(W,g)|=|(a_p-a_m)(F,g)|\le K B^{3/2}\sqrt{D_s}=:J. \tag{5}
$$
The constant may depend on the common section bound. To see this, extend $g$ by zero. It is uniformly $1/2$-Hölder in each coordinate. Put $G(u)=A(u)$ for $u\le1$ and $G(u)=\sqrt u A(1/u)$ for $u>1$. On the open half-line $\nu=G''$ is a signed measure with an atom of weight $-1$ at 1 and otherwise a locally bounded density, bounded near zero and $O(u^{-5/2})$ at infinity by the ODE and $A(0)=0$. In particular $\int(1+u)\,d|\nu|<\infty$. Integration by parts in $x$ gives
$$
 Q(y)=\int_0^B F_x g_x\,dx
   =-\frac{1}{c\sqrt y}\int_0^\infty g(yu,y)\,d\nu(u),\qquad y>0 .
$$
The boundary term vanishes. Since $|g(yu,y)|\le K\sqrt y$, $Q$ is bounded and on $[Y,2Y]$ satisfies
$$
 |Q(y)-Q(z)|\le K\sqrt{|y-z|/Y}.
$$
Indeed the change of arguments costs at most $K(1+\sqrt u)\sqrt{|y-z|}$ before division by $\sqrt y$, and the change in the prefactor obeys the same bound after integration.

The same Hölder estimate holds for arbitrary positive $y,z$ with $Y$ replaced by $\max(y,z)$, by boundedness for separated arguments. The two restricted measures have exactly equal mass since $r=s/B$ and $c=3h(s)/2$. Couple them by matching equal quantiles, using their full mass, and write $\pi$ for this measure on pairs. Then
$$
 \int|y-z|\,d\pi=\int_0^B|(m-p)([0,x])|\,dx\le B^{5/2}D_s,\qquad
 \int\frac{d\pi}{\max(y,z)}\le\int_0^B\frac{dp(z)}z=2c\sqrt B .
$$
The first equality follows by counting pairs straddling each cut. Quantile matching allows crossings in only one direction at each cut. Cauchy–Schwarz thus bounds $\left|\int Q\,d(m-p)\right|$ by $K B^{3/2}\sqrt{D_s}$. The transposed term has the same estimate. This proves (5).

**Controlling the boundary.** Set $b=Mxy/B^{3/2}$ with $M$ fixed large enough that $b\ge |W|$ on the two outer sides by (2) and Section 3. The two functions $w_\pm=(\pm W-b)_+$ vanish on the boundary and have uniformly bounded section energies since each partial derivative of the barrier is bounded by $M/\sqrt B$. As $a_m(b,g)=0$ for zero-boundary tests, the chain rule along sections gives
$$
 a_m(w_\pm,w_\pm)=\pm a_m(W,w_\pm)\le J.
$$
These estimates concern only the positive parts. For the full difference on $[0,L]\times I$ with $I=(1,2]$, $16\le L\le B/2$, use a nonnegative smooth cutoff $\eta=\chi(x/L)\psi(y)$ equal to one there, supported in $U=[0,2L]\times[0,3]$, with $\chi,\psi$ fixed. The section energies of $\eta W$ are uniformly bounded since $|W|\le K\sqrt{\min(x,y)}$. Testing (5) with $\eta W$ and integrating the cutoff terms by parts gives
$$
 \int_I\int_0^L |W_x|^2\,dx\,dm(y)
 \le J+K\int_U W^2\,[L^{-2} dx\,dm(y)+dy\,dm(x)]
 \le K(J+L^{7/2}/B^3). \tag{6}
$$
For the last step bound $W^2$ by a constant times $w_+^2+w_-^2+b^2$. Each $w$ term uses the one-dimensional Poincaré bound from the axis in the Lebesgue variable, costing $4L^2$ in $x$ and $9$ in $y$ times the corresponding energy. The barrier satisfies $b^2\le K x^2/B^3$ on $U$. Integrating yields $O(L/B^3)$ for the first term and $O(L^{7/2}/B^3)$ for the second.

**Recovering the amplitude.** For $B^{3/2}D_s$ small enough, $m(I)$ is bounded below by comparison with $p$. From (6), (2), and Section 3, taking $L\ge 2/d$,
$$
 \int_I\int_0^\infty W_x^2\,dx\,dm(y)
 \le K(J+L^{7/2}/B^3+1/L^2).
$$
For the cross term use the same integration by parts as for $Q$, now on the whole half-line with $W$. There is no term at infinity since $W$ is bounded at fixed $y$ and $F_x$ decays there. Extend $w_\pm$ by zero. For $x>B$, $y\in I$, the inequality $|W|\le w_++w_-+b$ still holds because $|W(x,y)|\le K y/\sqrt x$ by (2) and Section 3, increasing $M$ initially if necessary. On each row $|w_\pm(x,y)|\le\sqrt x\,\|\partial_x w_\pm(\cdot,y)\|_2$. Thus the finite first moment of $|\nu|$ and Cauchy–Schwarz in $m|_I$ give
$$
 \int_I\left|\int_0^\infty F_x W_x\,dx\right|\,dm(y)
 \le K(\sqrt J+B^{-3/2}).
$$
Squaring $(f_r)_x=F_x+W_x$ and using (3) and row saturation for $m$-almost every $y$ now yields
$$
 |C-E/c^2|\le K(J+L^{7/2}/B^3+1/L^2+\sqrt J+B^{-3/2}).
$$
Choose $L=R$, $B=R^{11/6}$ and take $D_s\le R^{-27/2}$. For all sufficiently large $R$, $J\le K R^{-4}$ and the right side is at most $K/R^2$. Since $c$ lies in a fixed positive compact interval, this bounds $|c-\sqrt{E/C}|$ by $K/R^2$. Taking $R=D_s^{-2/27}$ proves (4) for small positive discrepancies. For $D_s=0$ let $R\to\infty$, and for larger discrepancies use boundedness of $h$.

In particular define $\omega(s)=\sup_{0<u\le s,\,1/2\le v\le1}|h(uv)-h(u)|$. Telescoping in dyadic steps gives $D_s\le\sup_{0<t\le1}t^{3/2}(1+|\log_2 t|)\omega(s)$. Thus (4) transfers a bound on local scale oscillations to the amplitude without summing errors over an infinite scale range. Neither decay of this oscillation nor convergence of $h$ is proved here.

[Checks](check.py) · [Output](check_output.txt) · [Record](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, sympy 1.14.0. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
