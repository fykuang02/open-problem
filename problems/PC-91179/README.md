# PC-91179 · The diffraction bound for a winding band of variable width

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-091179/) · [Proposal by Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/10627) · [Their proof, Sections 4–6](https://github.com/DelicateNorman/dark-disk-interface/blob/273010194565097701b7934ced8d058880082e1c/proof.md)

**Partial result.** The proposed $K\le\pi s$ holds for any filling $0<f<1$ for one band bounded by two absolutely continuous graphs over a circle in any flat two-torus, including bands with winding. Equality within this class forces straight parallel boundaries and the corresponding fundamental harmonic must be visible at the gap. The result also holds for a specified class with many bands in Section 4. No visibility of a shortest reciprocal vector is required. The general finite-perimeter question at $f_*=2/(\pi\sqrt3)$ remains open.

The original proposal proves the layer case, a shortest-visible-vector criterion and a general, weaker $4f(1-f)$ bound on $\pi s/K$. Here both sides of the band may deform by a large amount and independently. I use the first vertical harmonic of each slice. Its modulus can vary arbitrarily within the constraints below. Its phase still has to travel far if the diffraction disk is empty.

## 1. Coordinates and the harmonic

Choose orthonormal coordinates so the periods are $(0,H)$ and $(L,\sigma)$, $H,L>0$. The shear $\sigma/H$ need not be rational. On each vertical circle let the phase occupy the arc from $a(x)$ to $b(x)$ with absolutely continuous lifts satisfying
$$
 0<b(x)-a(x)<H,\qquad
 (a,b)(x+L)=(a,b)(x)+(\sigma+jH)(1,1)
$$
for an integer $j$. Put $q=2\pi/H$, $c=(a+b)/2$, $\ell=b-a$. For $u=\mathbf1_E$,
$$
 F(x)=\frac1H\int_0^H u(x,y)e^{-iqy}\,dy
     =\frac{\sin(\pi\ell(x)/H)}{\pi}\, e^{-iqc(x)}.
$$

Its multiplier across a cell is $e^{-iq\sigma}$. Its Fourier frequencies are $p_m=(2\pi m-q\sigma)/L$. Each coefficient $L^{-1}\int_0^L F(x)e^{-ip_m x}\,dx$ is exactly the film coefficient at reciprocal vector $(p_m,q)$. Define
$$
 \lambda=\min_{\widehat F(p_m)\ne0}|p_m|.
$$
Since $F$ never vanishes, the minimum exists. In particular $K\le\sqrt{q^2+\lambda^2}$ even if some purely horizontal peak occurs earlier.

## 2. A phase-variation lemma

Let $F=A e^{i\phi}$ have a continuous positive $L$-periodic amplitude, an absolutely continuous phase with periodic derivative and a constant unit multiplier across a cell. Let $\lambda$ be the distance of the occupied frequencies to zero as above. Then
$$
 \int_0^L|\phi'|\,dx\ge L\lambda. \tag{1}
$$

First suppose $F$ is periodic over $T=mL$ for an integer $m$. Its Fourier series on the longer circle has the same occupied frequencies, by summing the geometric series of multipliers. The case $\lambda=0$ is immediate. Otherwise $d=T\lambda/(2\pi)$ is a positive integer. For almost every $\theta$ the real function $\operatorname{Re}(e^{-i\theta}F)$ is not identically zero. It has no harmonics below order $d$ in absolute value and thus at least $2d$ cyclic sign changes. This is the [Sturm–Hurwitz principle](https://arxiv.org/abs/math/0308159). For completeness, if there are only $2r<2d$ sign changes, place a point $x_j$ at each transition, using a point in the zero arc if necessary. The product of the $2r$ factors $\sin(\pi(x-x_j)/T)$ is periodic of degree at most $r$, and up to sign agrees in sign with the function wherever nonzero. Their integral pairing is strictly positive, contradicting orthogonality. The empty product covers the one-sign case.

Count zeros on the half-open circle $[0,T)$. The one-dimensional area formula for the absolutely continuous real function $\phi$ gives
$$
 \int_0^T|\phi'|\,dx
 =\int_0^\pi \#\{x:\phi(x)=\theta+\pi/2\bmod\pi\}\,d\theta
 \ge 2\pi d.
$$
Indeed the count is over all the indicated real levels, and positivity of $A$ identifies the counted points with projection zeros. Divide by $m$ to obtain (1). For arbitrary multiplier use $e^{i\epsilon x}F$ with $\epsilon\to0$ chosen so the new multiplier is a root of unity. Every frequency shifts by $\epsilon$, so the new minimum is at least $\lambda-|\epsilon|$ and the phase variation increases by at most $L|\epsilon|$. Taking the limit proves (1).

## 3. Interface cost, rigidity and a deficit estimate

Write $\langle \cdot\rangle$ for the cell average in $x$ and $h(v)=\sqrt{1+v^2}$. Apply (1) to $\phi=-qc$, then use convexity twice:
$$
 \pi s=q\,\Big\langle\frac{h(a')+h(b')}{2}\Big\rangle
 \ \ge q\langle h(c')\rangle
 \ \ge qh(\langle|c'|\rangle)
 \ \ge\sqrt{q^2+\lambda^2}\ \ge K.
$$
The first identity uses the ordinary arclengths of the two graphs. In particular, if both slopes are bounded by $B$, the lower bound on $h''$ on this interval gives
$$
 \pi s-K\ \ge\ \frac{q}{2(1+B^2)^{3/2}}
 \left(\left\langle(\ell'/2)^2\right\rangle+
     \operatorname{Var}_x(|c'|)\right).
$$
This follows by applying the same two Jensen steps after subtracting $v^2/[2(1+B^2)^{3/2}]$ from $h$.

Equality in the main bound implies $a'=b'$ a.e. and $q|c'|=\lambda$ a.e. In particular $A$ is constant and $F$ is Lipschitz. To exclude reversals of slope use Parseval in the shifted Fourier basis (integration by parts has no endpoint term):
$$
 \sum_m(p_m^2-\lambda^2)|\widehat F(p_m)|^2
 =\langle|F'|^2-\lambda^2|F|^2\rangle=0.
$$
Only frequencies with $|p_m|=\lambda$ survive. Constant modulus forces just one, since a sum of two distinct exponentials with nonzero coefficients has nonconstant modulus. The lifted center is therefore affine. Conversely for a straight band of constant width, the indicator is a function of $y-c'x$ alone, with nonzero first harmonic. Thus $K=q\sqrt{1+c'^2}=\pi s$.

## 4. Several intervals with missing vertical harmonics

Suppose each vertical slice consists of $m\ge2$ strict arcs with absolutely continuous ordered lifted endpoints $a_j,b_j$, with strictly positive gaps including at the seam. Assume for each $1\le k<m$ that **all** reciprocal coefficients with vertical component $kq$ vanish. Completeness in the horizontal shifted basis and continuity imply that each corresponding slice coefficient vanishes everywhere. Consequently the two unit-circle endpoint sets
$$
 \{e^{-iq a_j}\}_{j=1}^m,\quad \{e^{-iq b_j}\}_{j=1}^m
$$
have identical power sums through order $m-1$. Newton's identities give matching intermediate coefficients in their two monic polynomials $\sum_{k=0}^m d_k z^k$. Their constant terms must be different since the roots are disjoint. A monic polynomial with all roots on the unit circle satisfies $d_{m-k}=d_0\overline{d_k}$ by reflection of the roots. Subtracting the two relations shows that all intermediate coefficients vanish.

Thus the endpoints are two interlacing regular $m$-gons in each slice. The film descends to the torus with vertical period $H/m$ and the same shear. A cyclic relabeling over $L$ only adds an integer multiple of this reduced period to both endpoints of the single reduced band. Its perimeter and area are both divided by $m$. Its gap is unchanged by the subperiod, since the unreduced film has coefficients only on the reduced reciprocal lattice, with identical normalized values there. Section 3 now applies, including rigidity. A dark disk alone does not enforce the full rows of zeros used here.

## 5. A primitive square cell with an invisible shortest shell

Take $L=H=1$, $\sigma=0$, $\ell=f_*$ and $c(x)=2\min(x,1-x)$ on the unit cell, extended periodically. A translation period has to carry each occupied arc onto the next one, so it preserves the derivative of $c$ a.e. The two slope intervals force an integer horizontal translation and hence an integer vertical one. The cell is primitive.

All nonzero horizontal harmonics vanish at vertical index zero by constant width. The vertical first harmonic at horizontal index zero vanishes because $c$ goes uniformly around the circle in each direction. But
$$
 \int_0^1 e^{-2\pi i(c(x)+x)}\,dx
 =\int_0^{1/2}(e^{-6\pi i x}+e^{-2\pi i x})\,dx=-4i/(3\pi).
$$
Thus $K=2\pi\sqrt2$ while $\pi s=2\pi\sqrt5$. This example falls outside the shortest-visible and parallel-layer tests. The gap here follows from exact cancellations. The accompanying code checks the example and the estimates, without inferring zeros from a numerical tolerance.
