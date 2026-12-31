# Local moderate deviations for critical Ising plane and volume magnetization

Research note for [3D Ising B2](https://openrsi.foundation/openrsi-physics/ising-3d/B2/), PC-10886. 31 December 2026.

Under (S) below, we prove tightness of the critical spin fields, non-Gaussianity of every subsequential limit and local results on precise conditioning. No convergence to a unique critical field is used in these claims. The observation window is a square **inside** the full three-dimensional critical state, or an ordinary observation cube. The main result is a relative expansion for the probability of a *single allowed magnetization* as the window grows and the tilting field goes to zero. The first correction comes from two cumulants. The proof controls every frequency through the span-two lattice cutoff. It requires neither a mass gap under tilt nor uniqueness of a scaling limit.

The [conditional field theorem](bridge.md) shows that at an exact moderate magnetization, fluctuations around the spatially varying tilted means converge to white noise with its constant mode removed. A [quantitative local bound](rate.md) holds on each fixed partition. Both proofs use the spatial bounds below and do not require uniqueness of the critical field.

[Other consequences](trace.md) include a plane trace, its plane pressure, the logarithmic rate on each moderate scale, and an expansion for the density far from its center. The assertions with a unique limit explicitly use an extra input. This is progress on distributional properties. The full B2 existence and uniqueness claim is not independently established here. [Context and checks](audit.md) distinguish prior work.

## Inputs and notation

Use the infinite-volume zero-field free critical nearest-neighbour ferromagnetic Ising state on $\mathbb Z^3$, spins $\pm1$, interaction $\beta_c\sum_{\langle i,j\rangle}\sigma_i\sigma_j$ with each bond counted once. A tilt $h$ adds $hM_R$ to this log weight. Set $d=2$ or $3$ and
$$
 D_R=\{1,\ldots,R\}^d\times\{0\}^{3-d},\quad
 M_R=\sum_{x\in D_R}\sigma_x,\quad F_R(h)=\log E e^{hM_R},
 \qquad s_R=R^d\sqrt{g(R)},
$$
where $G(x)=E\sigma_0\sigma_x$, $g(R)=G(Re_1)$. The only spatial inputs for this file are, with max norm and $1\le l\le R$,
$$
 G(x)\asymp g(1\vee |x|),\quad
 c(R/l)^{2a}\le g(l)/g(R)\le C(R/l)^{2b},\quad
 0<a<b<1,\qquad m^+_R\le C\sqrt{g(R)}. \tag{S}
$$
Here $m_R^+$ is the central magnetization in $[-R,R]^3$ with plus exterior. The cited 3D estimates allow $1/2<a<b<3/4$. The argument uses only (S) and standard Ising inequalities following the references in [audit.md](audit.md). In particular $2b<d$. Constants may depend on (S), the model and any fixed compact tilt range.

## Theorem

Take integers $1\le r\le R$, $V=(R/r)^d$, $A\le h s_r\le B$ for fixed $0<A<B$. For an attainable integer $k\equiv R^d\bmod 2$ choose $h$ by $F_R'(h)=k$. All derivatives in the formula are at this exact saddle. Write $v=F_R''$, $\kappa_j=F_R^{(j)}$. As $V\to\infty$, uniformly,
$$
 \boxed{\displaystyle
 \Pr(M_R=k)=\frac{2e^{F_R(h)-hk}}{\sqrt{2\pi v}}
 \left[1+\frac{\kappa_4}{8v^2}
 -\frac{5\kappa_3^2}{24v^3}+O(V^{-2})\right].} \tag{1}
$$
Here $v\asymp V s_r^2$ and $|\kappa_j|\le C_j V s_r^j$ for $j\ge1$. The two displayed correction terms are $O(V^{-1})$. Symmetry covers negative $k$. For example, the theorem applies to any allowed $k$ with $k/s_R\to+\infty$ and $k/R^d\to0$, as shown below. The exact $F_R$ must be used in the exponential to claim a relative error.

## 1. Conditional block estimates

A block of side $l$ is a 3D cube over the whole observed $d$-square or $d$-cube of that side, centered in the unobserved coordinate if $d=2$. Rounding the center by half a step is harmless. Denote its observed sum by $Y$. Fix arbitrary exterior spins. At zero tilt,
$$
 |E_\tau Y|\le C s_l,\quad
 c s_l^2\le\operatorname{Var}_\tau Y\le C s_l^2,\quad
 E_\tau e^{u(Y-E_\tau Y)}\le e^{C u^2 s_l^2}\quad(u\in\mathbb R). \tag{2}
$$

Indeed the Ding–Song–Sun comparison bounds spin covariances with arbitrary boundary and fields above by the free zero-field ones, hence by $G$ using Griffiths monotonicity. They are nonnegative by FKG. Summing dyadic shells gives $\sum_{|z|\le Cl,\,z\in\mathbb Z^d}G(z)\le C' l^d g(l)$ since $2b<d$. Integrate the variance bound twice to obtain the centered exponential estimate. Boundary effects on a single mean with *any common real internal field* are bounded by $2m_j^+$ at distance $j+1$ from the exterior. Indeed restrict to an interior centered cube of radius $j$, take the extreme boundary conditions by monotonicity, and use Ding–Song–Sun for their difference. For $j=0$ use 2. This applies also to comparison with a marginal of the infinite state with the same fields on the block. At most $Cl^{d-1}$ observed sites have each depth, and $b<1$, giving the first estimate of (2).

For the lower bound take a centered observed sub-block $W$ of side $n=\lfloor\epsilon l\rfloor$ and use $Z=\sum_W\sigma_i/s_n$. In the infinite untilted state $\operatorname{Var} Z\ge c_0>0$ by (S). In both states the third central moment of $Z$ is bounded uniformly under any tilt $uZ$ by the centered exponential estimate. For both systems,
$$ E_u Z-E_0 Z=u\operatorname{Var}_0 Z+O(u^2). $$
The two increments differ by at most $C\sqrt{g(l)/g(n)}\le C'\epsilon^a$ by the interior mean comparison, applied at $u$ and 0. First choose $u>0$ small and fixed, then $\epsilon$ small, to get $\operatorname{Var}_{\tau} Z\ge c_0/2$. FKG gives $\operatorname{Var}_\tau Y\ge s_n^2\operatorname{Var}_\tau Z\ge c_\epsilon s_l^2$. Bounded sizes follow by finite energy.

All three bounds of (2), with centering updated, remain true under a tilt $|h|s_l\le B'$ for each fixed $B'$. The mean follows by integrating the upper variance bound. For the lower variance take two independent copies under zero tilt. The squared difference of $Y/s_l$ retains a positive expectation on the event that both normalized values lie in a fixed compact interval by (2) and the fourth moment bound. There the likelihood ratios to pass to the tilted law are uniformly bounded below by (2).

## 2. Pressure and cumulants

For the whole window, $F_R(h)\le C V$ when $|h|s_r\le B'$. Tile by disjoint 3D blocks of side $r$ along the observed directions, extending the covering past the far edges and retaining just the marked portions there. A partial block has the same upper estimates and mean bound as (2). Conditional on its exterior the exponential moment of its marked sum is at most a constant. Iterating by removing factors gives the bound even for adjacent blocks. For $A\le hs_r\le B$, FKG in the original tilted law and total variance for each full block give
$$
 F_R''(h)\ge \lfloor R/r\rfloor^d c_B s_r^2\ge c'_B V s_r^2 .
$$
This lower bound holds down to $h=0$.

The Lee–Yang theorem gives a zero-free right half-plane for $Ee^{zM_R}$. In a finite free approximation give all unmarked sites a common positive field, let it tend to zero and then take the infinite-volume limit by Hurwitz. Compact convergence for the latter follows from finite support of $M_R$ at fixed $R$, and the limit is positive on the positive axis. Use the branch real there. On a disk of radius $A/(2s_r)$ around $h$ its real part is at most $C V$, while $F_R(h)\ge0$. Borel–Carathéodory and Cauchy estimates give the derivative bounds in the theorem, with a uniform analytic Taylor remainder on a smaller disk.

For the example following (1), the saddle exists uniquely by strict convexity and full support. It tends to zero by integrating the lower variance bound with $r=1$ on fixed bounded intervals. Also $hs_R\to\infty$ by the untilted global covariance upper bound, which holds at every field. Pick $r$ dyadic at the first crossing $hs_r\ge1$. Adjacent dyadic ratios are bounded by (S), $r\to\infty$, and $R/r\to\infty$ since the last dyadic below $R$ has $hs_l\to\infty$.

## 3. Full Fourier band

Under the real tilt write $\phi_h(u)=E_h e^{iuM_R}$. For $|h|s_r\le B$, some $\delta,c>0$ give
$$
 |\phi_h(u)|\le
 \begin{cases}
 e^{-c V (|u|s_r)^2} & |u|s_r\le\delta,\\
 e^{-c V (|u|s_r)^{d/(d-a)}} & |u|s_r>\delta,\quad |u|\le\pi/2 .
 \end{cases} \tag{3}
$$

Indeed, for any $l\le r$ the local tilt satisfies $|h|s_l\le C B$. From the second and fourth moments of the independent difference $Y-Y'$ in the tilted conditional law, Taylor's inequality for cosine gives
$$
 |E_{\tau,h}e^{iuY}|^2=E_{\tau,h}\cos(u(Y-Y'))\le 1-c (u s_l)^2
 \quad (|u|s_l\le\delta).
$$
Pack at least $c(R/l)^d$ full nonadjacent blocks by skipping every other block along each observed axis. Conditional independence given their exterior proves the first line with $l=r$. For the second, start at $r$ and repeatedly halve with integer floor until $|u|s_l\le\delta$. If successful, $|u|s_l\asymp1$ since adjacent ratios are bounded. Then $|u|s_r\le C(r/l)^{d-a}$, which proves (3). If unsuccessful, $|u|s_1>\delta$. Use a checkerboard independent set of at least $R^d/2$ observed sites conditioned on all others. Finite energy gives modulus at most $\exp(-cR^d\sin^2 u)$, sufficient since $s_r\le C r^{d-a}$. The argument works for arbitrary fixed exterior of the large block.

## 4. Inversion with the first correction

By span two, after extracting $e^{F_R(h)-hk}$ the probability is
$$
 \frac1{\pi\sqrt v}\int_{-\pi\sqrt v/2}^{\pi\sqrt v/2}
 E_h e^{iw(M_R-k)/\sqrt v}\,dw .
$$
By (3) the part $|w|>V^{1/20}$ is smaller than any power of $1/V$. Indeed the first line is Gaussian in $w$ and integrating the second line costs at most $C\sqrt V\int_\delta^\infty e^{-cV t^{d/(d-a)}}dt$. The latter estimate avoids a factor growing with $r$.

In the remaining integral the log integrand equals
$$
 -w^2/2+\sum_{j=3}^5 (iw)^j\kappa_j/(j!v^{j/2})+O(V^{-2}|w|^6).
$$
Each summand beyond the quadratic has size $O(V^{1-j/2}|w|^j)$. Expand its exponential through total order $V^{-3/2}$, with pointwise error at most $C V^{-2}(1+|w|^{20})$ times the Gaussian since the perturbation on this interval is uniformly bounded. All half-integer odd orders vanish by symmetry. Gaussian moments 3 and 15 for powers four and six produce (1). This argument gives a controlled asymptotic error with unspecified uniform constants and no numerical fits.

The first script uses the standard library. The optional independent floating-point cross-check uses NumPy 2.4.3 and SciPy 1.17.1. It checks field comparisons on a cube and convolutions of independent interacting cubes. It does not simulate the critical field.

## Reproduction and review

Run from this directory with Python 3.14. These are supporting checks for expert review. They do not certify the infinite-volume arguments.

```text
python -I -B check.py
python -I -B independent.py
```

[Recorded output](checks-run.txt) · [Research log](log.md) · [Redacted research trajectory](trace/README.md)
