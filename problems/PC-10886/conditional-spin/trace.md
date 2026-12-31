# Consequences for subsequences, pressure and densities

Use the notation and equations of the [lattice proof](README.md). Write $X_R=M_R/s_R$. All lengths use the integer lattice and $d$ denotes the dimension of the observation, while the ambient dimension is always three.

## 1. What follows from (S) alone

**Subsequential spin fields.** On $\mathbb R^3$ put $\Phi_R=(R^3\sqrt{g(R)})^{-1}\sum_i\sigma_i\delta_{i/R}$. They are tight locally in $H^{-s}$ for each $s>3/2$, and every subsequential field limit is non-Gaussian. Indeed for a smooth cutoff $\chi$ compactly supported inside a fixed torus chart and Fourier modes $e_j$ of modulus one, (S) and the covariance row sum give $E|\Phi_R(\chi e_j)|^2\le C_\chi$ independently of $j,R$. Sum against $(1+|j|^2)^{-s'}$ with $3/2<s'<s$ and use compact Sobolev embedding on that torus. Take nested cutoffs equal to one on growing cubes and use a diagonal extraction, with compatibility on overlaps by the smooth tests. For the unit cube indicator take uniformly bounded smooth approximants differing only in a boundary strip of thickness $\epsilon$. The same row sum bounds the mean square approximation error by $C(\epsilon+1/R)$. Thus the normalized cube sums converge on each such field subsequence to the corresponding $L^2$ extension, by the triangle inequality and convergence on fixed smooth tests. The nondegeneracy and subquadratic log moment bound below exclude a Gaussian law. This compactness observation is included to specify exactly what is available without full-sequence convergence.

Every subsequential weak limit $X$ of $X_R$ has positive variance, is non-Gaussian, and has an entire density $f$, strictly positive on $\mathbb R$. Along the same subsequence,
$$
 \sup_{k\equiv R^d\bmod2}\left|\frac{s_R}{2}\Pr(M_R=k)-f(k/s_R)\right|\longrightarrow0 .\tag{4}
$$
Tightness, uniform exponential integrability at any fixed parameter and the variance bounds follow from the covariance sum and (S). For $t\ge1$ and $R$ sufficiently large depending on $t$, choose $r$ with $t s_r/s_R\asymp1$ by dyadic crossing. Then
$$
 c t^{d/(d-a)}
 \ \le\ c' (R/r)^d
 \ \le\ F_R(t/s_R)\ \le\ C (R/r)^d
 \ \le\ C' t^{d/(d-b)} . \tag{5}
$$
Use the upper bound in §2 and integrate the lower variance bound there twice. The upper exponent is below two, excluding a nondegenerate Gaussian even on subsequences. In $d=3$ a box variable on a subsequential field limit is measurable as a linear $L^2$ extension by smooth approximation, as detailed below. Gaussianity of the field would imply Gaussianity of this variable.

Take $h=0$, $r=R$ in (3). The Fourier transform with scaled argument $u=t/s_R$, extended by zero outside its inversion interval, is bounded at infinity by $e^{-c|t|^{d/(d-a)}}$. This proves (4) and entire extension by dominated convergence. The same assertion holds along converging sequences of the block variables in (2) under any fixed exterior configurations varying with size, since (2) gives tightness and (3) is uniform. For positivity we use the two-block method of [Xu, §§9–12](https://nextrxiv.org/papers/NR-2026.1742). Take two nonadjacent interior blocks of side $l=\lfloor R/5\rfloor$ and condition on their exterior. At scale $s_R$, the conditional lattice masses of the sum of the two blocks times $s_R/2$ are bounded below on every fixed compact interval of allowed normalized targets, uniformly for large $R$. Otherwise choose a violating sequence and extract limits of both block laws, their scale ratio $s_l/s_R\asymp1$, and the targets. Fourier inversion of the product gives at that target a convolution of two nonzero nonnegative entire densities, strictly positive since their real zero sets are discrete. Finally the exterior contribution divided by $s_R$ is tight by the covariance sum for a subset. Restrict it to a sufficiently large fixed compact interval of probability at least one half. The conditional target then has the required parity automatically, proving strict positivity by (4).

## 2. Identification of the square

Here are sufficient **additional** inputs for the remaining conclusions.

* The normalized volume fields $(R^3\sqrt{g(R)})^{-1}\sum_i\sigma_i\delta_{i/R}$ converge in distribution against smooth compact tests. Also $g(\lfloor u R\rfloor)/g(R)\to u^{-2\Delta}$ for every $u>0$, with $0<\Delta<1$.
* For the planar identification only, use $b>1/2$ in (S) and
$$
 |G(z+v)-G(z)|\le C |v|g(|z|)/|z|
 \quad (0<|v|\le |z|/2). \tag{G}
$$
The references in [audit.md](audit.md) include Huang's 2026 preprint. No numerical value of $\Delta$ is assumed. The only inputs needed *after* identification are weak convergence of $X_R$ and regular variation as stated above.

For a bounded region and bounded test weights the normalized second moment of the bulk sum over a subset is bounded by a constant times its site count divided by $R^3$, by the covariance row sum. This permits box indicators by smooth approximation in the limit, even along a convergent subsequence of bulk fields. For the plane define
$$
 T_j=\frac{\sum_{x,y=1}^R \sigma_{(x,y,j)}}{R^2\sqrt{g(R)}} .
$$
By translation invariance and (G), for $1\le j\le R$,
$$
 E|T_j-T_0|^2\le C(j/R)^{2-2b}. \tag{6}
$$
Indeed the displacement sum in one row up to $2j$ is bounded by $Cj^2g(j)$. For the rest, a dyadic shell of radius $l$ costs $Cjl g(l)\le Cjl g(R)(R/l)^{2b}$. Sum the geometric bound and divide by $R^2g(R)$. By Jensen the plane variable can therefore be replaced at $L^2$ cost $O(\epsilon^{1-b})$ by its average over the first $\lfloor\epsilon R\rfloor$ layers. For fixed $\epsilon$ the latter has a bulk limit, and the slab averages of that limit are Cauchy in $L^2$ by (6) and joint convergence (or lower semicontinuity). This identifies the plane variable as a mean-square trace. The argument also works for bounded, piecewise smooth planar weights. See also [Huang, Hexagon 2612.02399v2, §18.3.2](https://hexagonmath.org/pdf/2612.02399v2#page=112) for recovery of the planar square by thin layers. We do not claim priority for identifying the trace.

## 3. A pressure with a finite-window error

At fixed $h\ge0$ the limit $\psi(h)=\lim_{L\to\infty}L^{-d}F_L(h)$ exists and
$$
 0\le L^d\psi(h)-F_L(h)\le C h s_L. \tag{7}
$$
For the lower comparison tile by $L$-boxes and use FKG on their exponentials. The unused sites have exponential moment at least one. Thus the limit equals the supremum of the ratios, finite by bounded spins. For the upper comparison work first on exact multiples of $L$. For any fixed exterior of a single 3D block its log generating function for the observed sum differs from $F_L(h)$ by at most $Chs_L$, by integrating the single-site mean comparison of §1 in the lattice proof. Remove one exponential factor at a time by conditioning, as remaining factors involve only exterior spins. Pass to the limit along multiples. This step works for the plane because the 3D blocks underlying distinct squares are disjoint.

Let $F(t)=\log E e^{tX}$, $p=d/(d-\Delta)$ and $q=d/\Delta$. There exists $0<P<\infty$ such that
$$
 r^d\psi(t/s_r)\longrightarrow Pt^p,\qquad
 0\le Pt^p-F(t)\le C t \qquad(t>0). \tag{8}
$$
For $d=3$ the pressure limit in (8) also follows from [Goel, Hexagon 2612.03270v3, Theorem 1.3](https://hexagonmath.org/pdf/2612.03270v3#page=3), which includes derivatives. At fixed field, removing the crossing bonds costs $O(R^2)$ in log weight, so the volume pressure here is the ordinary pressure difference. If $S_R$ denotes the Gaussian-test normalization there, $s_R/S_R\to\sqrt{c_\sigma}$ in the notation of the cited spin-field limit, and the power $p$ here equals $1+p_{\rm Goel}$. The resulting coefficient is $M c_\sigma^{-p/2}/p$. We make no novelty claim for the bulk limit. The finite-window comparison (7) also applies to planar marks.

To see this first set $t=1$ and use (7) at $L=Ar$ for an arbitrary positive integer $A$. Every accumulation value of $r^d\psi(1/s_r)$ belongs to the interval
$$
 \big[A^{-d}F(A^{d-\Delta}),\
 A^{-d}F(A^{d-\Delta})+C A^{-\Delta}\big]
$$
by regular variation, weak convergence and the uniform exponential bounds. Taking $A=1$ gives boundedness and strict positivity. Letting $A$ diverge proves uniqueness of $P$, and $P=\lim_{A\to\infty} A^{-d}F(A^{d-\Delta})$. For general $t>0$ sandwich $t/s_r$ between reciprocal scales with lengths $\lfloor (t^{-1/(d-\Delta)}\pm\epsilon)r\rfloor$, using monotonicity of the pressure and regular variation. Now (7) at $L=r$ proves (8).

## 4. Exact moderate targets

Along all $r\to\infty$, $R/r\to\infty$,
$$
 \frac1V F_R(z/s_r)\longrightarrow Pz^p\quad(\Re z>0)
 \tag{9}
$$
locally uniformly with all derivatives. Indeed (7) gives a real-axis error at most $C z s_R/(V s_r)\le C z (r/R)^a$ relative to $r^d\psi(z/s_r)$ for real $z>0$. The Lee–Yang argument in §2 of the lattice proof gives locally bounded analytic functions after division by $V$, so (9) follows by normal families. If $k/(V s_r)\to y>0$ for allowed integers, the exact saddle satisfies $h s_r\to u=(y/(pP))^{1/(p-1)}$ by strict convexity and derivative convergence. In particular $v/(V s_r^2)\to p(p-1)Pu^{p-2}$. Equation (1) gives
$$
 \frac1V\log\left(\frac{s_R}{2}\Pr(M_R=k)\right)
 \longrightarrow -K y^q,\qquad K=(p-1)P(pP)^{-q}. \tag{10}
$$
Indeed $\log(s_R/\sqrt v)=O(1+\log V)$ by (S). Omitting the lattice normalization in (10) can be wrong when $V$ grows slowly. In the plane the speed is $(R/r)^2$ and the exponent $q$ is $2/\Delta$. The volume counterparts use $(R/r)^3$ and $3/\Delta$.

## 5. The density far from zero

For $x\to+\infty$, set $F'(t)=x$, $w=F''(t)$. Then
$$
 f(x)=\frac{e^{F(t)-tx}}{\sqrt{2\pi w}}
 \left[1+\frac{F^{(4)}(t)}{8w^2}
       -\frac{5 F^{(3)}(t)^2}{24w^3}+O(t^{-2p})\right]. \tag{11}
$$
In particular the bracket is
$$
 1+\frac{(2-p)(2p-1)}{24 p(p-1)P}t^{-p}+o(t^{-p}).
$$
Also $\log f(x)=-K x^q+O(x^{q-1})$.

For the proof the finite moment generating functions of $X_R$ converge locally uniformly on $\mathbb C$ by the common exponential bounds. Hurwitz gives the same zero-free half-plane for the limit, and (8) with the analytic argument of (9) gives $F(tz)/t^p\to Pz^p$ with derivatives there as $t\to\infty$. In particular $x\sim pPt^{p-1}$ increases without bound and $w\sim p(p-1)Pt^{p-2}$. For **each fixed large** $t$ take lattice targets closest in the correct parity to $s_R F'(t)$. The corresponding exact saddle satisfies $hs_R\to t$. Take $r=\lfloor R t^{-1/(d-\Delta)}\rfloor$ so $hs_r\to1$, $V\to t^p$. The error bound in (1) holds throughout a fixed tilt interval and all sufficiently large $V$. Pass to $R\to\infty$ using (4) and derivative convergence, retaining the uniform inequality on the error, then let $t\to\infty$. Substitution yields the displayed simplified correction. Finally (8) sandwiches $\sup_{t\ge0}(tx-F(t))$ between $K x^q$ and $K(x+C)^q$, and the log variance contributes only $O(\log x)$. Symmetry covers the negative tail. No relative asymptotic with just the monomial $K x^q$ in the exponential is asserted.
