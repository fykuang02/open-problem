# PC-91078 · No escape of section energy and rigidity of power tangents

**Historical study note · 27 December 2026.** Compare [#10221](https://github.com/OpenRSI-Foundation/physics-commons/issues/10221). The cited work includes a stronger quadratic tail bound and the qualitative endpoint criterion. This earlier version stops at the qualitative result. The later analysis gives a finite-scale error estimate. [Later analysis](../../problems/PC-91078/README.md). The original argument follows for reproducibility. This version is archived without a separate solution issue.

Feng-Yuan Kuang · Huazhong University of Science and Technology · OpenAI GPT-6 via Codex

[Checks](check.py) · [Output](check_output.txt) · [Research log](log.md)

---

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091078/) · [Zhang and Cui, #9553](https://github.com/OpenRSI-Foundation/physics-commons/issues/9553) · [their proof](https://github.com/DelicateNorman/quiet-exclusion-networks/blob/2417cf1770c0fa02d21f7d456daeda1d171de849/proof.tex)

**Partial theorem.** Write $H(r)=\mu([0,r])$. The proposed limit is equivalent to just
$$
 H(2r)/H(r)\longrightarrow 2^{3/2},\qquad H(3r)/H(r)\longrightarrow 3^{3/2}.
$$
In fact, if along any single sequence $r\downarrow0$ the measures $r^{-3/2}\mu(r\,dy)$ converge locally weakly to $c\sqrt y\,dy$, then $c=\sqrt{E/C}$. In particular any existing limit of the ratio in the problem has the stated value. I do not prove that all tangents have this form.

The main estimate prevents the loss of derivative energy raised in Section 9 of the proposal. Its proof uses a one-dimensional eigenfunction expansion on rectangles missing the diagonal, including for singular designs. For background on the chain and geometry see [Derrida et al.](https://arxiv.org/abs/cond-mat/0310453) and [Akkermans et al.](https://arxiv.org/abs/1306.3145).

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

## 2. An off-diagonal estimate

For $0<L<1$, consider
$$
 [a,b]\times[0,d]=[L/2,\min(3L,1)]\times[0,L/4].
$$
There is no source in the rectangle. I claim
$$
 \int_L^{\min(2L,1)}\!\!\int_0^{d/2}|f_{xy}|^2\,dy\,dx
 \le 200 C/L. \tag{2}
$$
All mixed derivative norms here use Lebesgue measure on **both** coordinates. Subtract the bilinear interpolant of the four corners. This solves the homogeneous equation itself. Its mixed norm squared is the squared top-corner difference divided by $(b-a)d$, at most $C/d$. The residual data on each edge vanish at the corners and have derivative norm squared at most $C$ by subtracting the straight chord.

Here is the separation argument in detail. For a vertical edge use the Dirichlet string basis $e_i$ on $(0,d)$ normalized in $L^2(\mu|_{(0,d)})$, with
$$
 \int e_i' v'\,dy=\lambda_i\int e_i v\,d\mu .
$$
The inclusion from $H^1_0$ with derivative norm is compact, injective by full support and has dense range. The compact spectral theorem gives this basis and the derivative Parseval formula $\sum_i\lambda_i u_i^2=\int|u'|^2$ for data $u=\sum_i u_i e_i$. Any endpoint atoms of a restricted string are omitted. The zero-boundary tensor tests have zero tangential derivative on that edge, so atoms there do not contribute. The extension from the left edge is
$$
 \sum_i u_i e_i(y)h_i(x),\qquad h_i''=\lambda_i h_i\mu
$$
in distributions on $(a,b)$, with $h_i(a)=1,h_i(b)=0$. Minimize $\int |h'|^2+\lambda_i\int h^2d\mu$ at these endpoints. Truncation gives $0\le h_i\le1$, so $h_i$ is convex and decreasing. This series converges uniformly by the derivative tail bound in $y$. It also converges in the two weighted energies since testing the minimum against the straight chord costs at most $1/(b-a)+\lambda_i\mu((a,b))$. The modal equations give the source-free equation against products of zero-boundary tests. Construct the right and upper extensions in the same way. The lower trace is zero. When $b=1$ the right extension vanishes.

To see that these extensions recover the residual, pair the difference with every tensor of the two Dirichlet string bases. Its coefficient in the product speed measure times the sum of the eigenvalues is zero by the two one-dimensional identities. Boundary traces vanish, the required sections are in $H^1_0$ almost everywhere by energy convergence, and the tensor tests extend by zero. Full support and continuity give pointwise equality.

At distance at least $l$ from the active edge the slope of a decreasing convex unit profile has magnitude at most $1/l$ and its total variation in value is at most one, so its integrated squared derivative there is at most $1/l$. For the vertical edges take $l=L/2$, and for the upper edge take $l=d/2$. Orthogonality of the derivatives of the edge modes gives bounds $2C/L,2C/L,8C/L$ for the three squared mixed norms. Adding the bilinear term and using the four-term square inequality proves (2), even with 64 in place of 200.

On this strip $f_x(\cdot,y)$ thus has an absolutely continuous representative in $y$ with values in horizontal $L^2$. Its trace at zero vanishes by the trace of $f$, and continuity of $f$ identifies the weak horizontal derivative at every height. By Cauchy–Schwarz and summing the strips at $L,2L,\ldots$,
$$
 \int_L^1 |f_x(x,y)|^2\,dx \le 400 C y/L,\qquad 0\le y\le L/8 . \tag{3}
$$
In particular this estimate persists on **all** enlarged squares with upper endpoint $1/r$.

## 3. Identifying a homogeneous tangent

Take the asserted sequence with limit $p(y)dy=c\sqrt y\,dy$. The two-sided mass bound gives $0<c<\infty$. By the uniform section bounds, a further subsequence converges uniformly on compact squares to a kernel $F$ with the same section inequalities. Equation (1) passes to the limit for smooth compact tests vanishing on the axes. Indeed integrate by parts in the Lebesgue variable first, so only values of the kernel occur. The extension of tests in Section 1 still applies.

The solution is necessarily
$$
 F(x,y)=\frac{\sqrt{\max(x,y)}}c A\left(\frac{\min(x,y)}{\max(x,y)}\right).
$$
As in Section 9 of the proposal, substitution gives the ODE off the diagonal and the derivative jump gives the specified boundary condition at 1. For example the contribution of $-p(y)F_{xx}$ on the diagonal is $2A'(1)-A(1)/2=1$. The formula has zero axis data and bounded section energies $E/c^2$ by direct integration. For uniqueness take the difference of the two solutions on $[0,B]^2$. On the two outer edges its modulus is bounded by $K\sqrt B$ by the uniform section estimates. Subtract the harmonic barrier $K(x+y)/\sqrt B$ and test with the positive part, extended by zero. This test has bounded section energies and vanishing boundary data. Both weighted gradient integrals of the positive part vanish, and the same holds for the other sign. Let $B$ tend to infinity.

## 4. Recovering saturation

For a smooth nonnegative compact cutoff $\eta$ on the closed quadrant insert $g=\eta f_r$ in (1). This gives
$$
 \int\eta |(f_r)_x|^2\,dx\,d\mu_r(y)
 +\int\eta |(f_r)_y|^2\,dy\,d\mu_r(x)
 =2\int \eta(t,t) f_r(t,t)\,dt
 +\tfrac12\int\eta_{xx}f_r^2\,dx\,d\mu_r(y)
 +\tfrac12\int\eta_{yy}f_r^2\,dy\,d\mu_r(x).
$$
The right side converges to that for $F$. Each energy is separately lower semicontinuous by testing its linear gradient pairing against continuous smooth functions and completing squares. The pairing converges by integration by parts, and smooth functions are dense in the weighted $L^2$ of the limiting measure on compact sets. Thus **each** energy converges.

Take $\eta=\chi_L(x)\psi(y)$ with $0\le\chi_L\le1$, one up to $L$, zero past $2L$, and $\psi\ge0$ supported on $[1,2]$, nonzero. The first energy differs from $C\int\psi\,d\mu_r$ by at most $(800C/L)\int\psi\,d\mu_r$ for $L\ge16$ by (3) and saturation. First pass to the subsequence limit, then let $L\to\infty$. Since $\int\psi p>0$, this gives $E/c^2=C$.

Finally, the two dilation limits imply $H(tr)/H(r)\to t^{3/2}$ first for $t=2^i3^j$ with arbitrary integers $i,j$, then for all $t>0$ by monotonicity and density. Any subsequential limit $h$ of $H(r)/r^{3/2}$ consequently gives the tangent with $c=3h/2$, so the preceding result fixes $h$. The reverse implication is direct. A failure would therefore require persistent relative oscillation under at least one of the two dilations.

[Checks](check.py) · [Output](check_output.txt) · [Record](log.md)
