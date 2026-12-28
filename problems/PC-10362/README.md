# Perimeter limits for planar plasma windows approaching a disk

Feng-Yuan Kuang · Huazhong University of Science and Technology

[Physics Commons PC-10362](https://openrsi.foundation/openrsi-physics/commons/p/PC-010362/) · Partial result, infinite volume

## The conclusions

Fix one planar bulk limit $P$ in the setting of [Lachièze-Rey, Theorem 4.1 and Corollary 4.1](https://arxiv.org/pdf/2606.22940). Use unit intensity and write $V(W)=\operatorname{Var}_P N(W)$. There is a finite positive number $C_P$ with the following properties.

* If $P$ is isotropic, the unaveraged variance divided by perimeter tends to $C_P$ for every smooth strictly convex window of positive curvature whose width has nonzero derivative almost everywhere. This includes every fixed noncircular ellipse. In particular, this applies at **all fixed inverse temperatures** to limit points at the center of the circular uniform background. Rotation invariance there passes from the finite systems to every subsequential limit.
* More precisely, let $E_{R,d}$ have semiaxes $R,R+d$ with $0<d\le R$. In the same isotropic case,

$$
 \frac{V(E_{R,d})}{|\partial E_{R,d}|}
   = C_P+O_P\!\left(d^{-1/2}+\frac{\log R}{R}\right),\qquad R\ge2.       \tag{1}
$$

Thus an arbitrarily slowly diverging **absolute** excess of one semiaxis suffices, even with aspect ratio tending to one. There is no averaging of centers, radii or window orientations in this assertion.

* With bounded excess tending to a constant, a specific Bessel multiplier determines whether convergence holds. At zero excess, even without isotropy, disk convergence is equivalent to Fourier decay of one finite positive radial measure. The mean-square obstruction is exactly computable in terms of its atoms.

This leaves open the key plasma-specific decay at low temperatures, equality of coefficients between distinct limit points, and the finite-particle problem. In particular the subscript in $C_P$ matters.

## Spectral input and normalization

Use angular wave numbers, $\widehat f(k)=\int e^{-ik\cdot x}f(x)\,dx$, and absorb normalization into the covariance spectral measure $S$ so that

$$
 \operatorname{Var}_P\sum_{x\in P} f(x)=\int|\widehat f(k)|^2 S(dk).
$$

Here the sum refers to the random point configuration of law $P$. The formula extends from smooth tests to the indicators used below by mollification. On the spatial side use the finite local second moment and zero expected count on the boundary. Fatou first gives spectral integrability, then bounded convergence with the integrable majorant $|\widehat{1_W}|^2$ gives equality.

The sole special spectral input from Corollary 4.1 is $S(B_t)=O(t^4)$ at zero (unchanged in order by convention). At infinity $S(B_t)=O(t^2)$ follows from stationarity and local second moments. Indeed test against $t^2 f(tx)$ with $f$ smooth, compactly supported, and Fourier modulus at least one on $B_1$, possible by rescaling a bump. For $t\ge1$, $\mathbb E N(B_{b/t})^2=O_b(t^{-2})$. In the double count of pairs, bound the second member's distance from the first by $2b$. The expected resulting measure of first members is translation invariant and locally finite, hence a constant times area. This proves the stated spectral growth.

Define $\nu$ on the positive half-line by

$$
 \int g(r)\,d\nu(r)=\int g(|k|)|k|^{-3} S(dk),\qquad C_P=2\int d\nu.
$$

There is no mass at zero. Dyadic summation gives $\nu((0,t])=O(t)$ for $t\le1$ and $\nu([t,\infty))=O(1/t)$ for $t\ge1$. In particular $\int r^{-1/2}d\nu<\infty$. Also $C_P>0$, since zero variance for all bounded test sets is impossible for an integer count in a disk of mean strictly between zero and one.

## Disks and the exact obstruction

Write $D(R)=V(B_R)/(2\pi R)$. The disk transform is $2\pi R J_1(Rr)/r$. Using $xJ_1(x)^2=(1-\sin(2x))/\pi+O(1/x)$ for $x\ge1$ yields

$$
 D(R)=2\pi\int Rr J_1(Rr)^2\,d\nu
 = C_P-2\int\sin(2Rr)\,d\nu +O_P((\log R)/R).                      \tag{2}
$$

The bounded contribution per unit measure at $r<1/R$ has total error $O(1/R)$. Integrating $1/(Rr)$ above that cutoff costs $O((\log R)/R)$ by the two tail bounds. These estimates hold regardless of directional dependence of $S$.

If $D(R)$ converges, its limit is $C_P$ by taking a Cesàro mean of (2). More precisely,

$$
 \lim_{T\to\infty}\frac1T\int_1^T |D(R)-C_P|^2\,dR
       = 2 \sum_{r>0}\nu(\{r\})^2.                                \tag{3}
$$

Indeed, in the product of two sines only the diagonal survives averaging, with weight $1/2$, and dominated convergence applies to the product measure. Atomlessness suffices for mean-square convergence. For pointwise convergence the exact condition is that $\nu$ be Rajchman, meaning $\int e^{itr}\,d\nu\to0$ as $|t|\to\infty$.

Here is an argument that also handles complex multipliers below. For a finite complex measure $\mu$ supported on $(0,\infty)$ suppose $\operatorname{Im}\int e^{itr}d\mu\to0$ as $t\to+\infty$. The difference of $\mu$ and its conjugate reflected through zero then has transform tending to zero in the positive direction. This one-sided property passes to multiplication by any integrable density relative to the total variation. It holds first for finite sums of characters by translation of frequency, then by $L^1$ approximation. Density follows by duality and uniqueness of Fourier transforms of finite measures. Restrict to the positive half-line to recover $\mu$, then multiply by the conjugate phase to recover $|\mu|$. Reality gives decay also in the negative direction for $|\mu|$. Conversely decay of $|\mu|$ implies decay of the transform of $\mu$ by the same approximation. This proves the disk equivalence with $\mu=\nu$.

## Ellipses and the transition at bounded excess

For isotropic $P$, the angular part at each frequency is uniform. Write $\langle\cdot\rangle$ for normalized angular integration, $a=1+d/R$ and $\lambda(\theta)=(\cos^2\theta+a^2\sin^2\theta)^{1/2}$. The perimeter of the reference ellipse of axes $1,a$ is

$$
 L_a=2\pi\langle\lambda\rangle=2\pi a^2\langle\lambda^{-3}\rangle.
$$

The first identity follows by parametrization, the second by integrating $\lambda+\lambda''=a^2\lambda^{-3}$. The Fourier transform is the disk transform evaluated at radial frequency $r\lambda$ times $a$. Squaring and using the same Bessel estimate as for (2), uniformly since $1\le\lambda\le2$, gives

$$
 \frac{V(E_{R,d})}{R L_a}
 = C_P-2\int
   \frac{\langle\lambda^{-3}\sin(2Rr\lambda)\rangle}{\langle\lambda^{-3}\rangle}
 \,d\nu+O_P((\log R)/R).                                      \tag{4}
$$

For $q=rd\ge1$ the angular average in the numerator is $O(q^{-1/2})$ uniformly. To see this, remove intervals of radius $\delta=q^{-1/2}/4$ around the four axes. On the complement the phase derivative is $q(a+1)\sin(2\theta)/\lambda$. Integrate by parts once. Boundary terms cost $O(1/(q\delta))$ and the derivative of the amplitude divided by the phase derivative has integral of the same order, by integrating $O(1/(q\sin^2(2\theta)))$ there. The omitted arcs cost $O(\delta)$. The trivial bound suffices for $q<1$. Integration using $\int r^{-1/2}d\nu$ proves (1).

If instead $d\to c\in[0,\infty)$, for each fixed $r$ one has $2Rr(\lambda-1)\to 2cr\sin^2\theta$ uniformly. Dominated convergence applied after factoring out the unit phase $e^{2iRr}$ gives

$$
 \frac{V(E_{R,d})}{R L_a}=C_P-2\operatorname{Im}
 \int e^{2iRr} e^{icr}J_0(cr)\,d\nu(r)+o(1).
$$

Here $\langle e^{-icr\cos(2\theta)}\rangle=J_0(cr)$. By the argument following (3) the limit exists exactly when $|J_0(cr)|\nu$ is Rajchman. Equivalently the restriction of $\nu$ to the complement of the zeros of this multiplier must be Rajchman, since inverse weighting there is integrable against the weighted measure. In particular two finite excesses with disjoint radial zero sets give convergence for both precisely when disks converge.

The diverging excess condition cannot be dropped on the basis of the spectral bounds alone. A uniformly translated square lattice of unit spacing followed by an independent uniform rotation is stationary and isotropic. The Fourier series in the translation variable gives unit spectral mass at each nonzero reciprocal vector $2\pi m$ before rotation, by Parseval. After rotation each such mass lies uniformly on its circle. Both growth bounds hold but $\nu$ has an atom $4/(2\pi)^3$ at $2\pi$. It defeats disk convergence and every fixed excess with $J_0(2\pi c)\ne0$. This example is not a Coulomb limit claim.

## Other smooth shapes

Let $\Omega$ be bounded, convex with smooth boundary and strictly positive curvature. For a direction $u$ let $h(u)$ be the support function, $w(u)=h(u)+h(-u)$ the width and $\rho_\pm$ the radii of curvature at normals $\pm u$. With $t\ge1$,

$$
 |\widehat{1_\Omega}(tu)|^2 =
 \frac{2\pi}{t^3}\left[\rho_++\rho_-
     -2\sqrt{\rho_+\rho_-}\sin(tw(u))\right]+O_\Omega(t^{-4}).    \tag{5}
$$

Indeed the divergence theorem gives $i/t$ times the boundary integral with amplitude $u\cdot n$ and phase $-u\cdot x$. One-dimensional stationary phase gives leading terms inside that integral

$$
 \sqrt{2\pi/t}\left[\sqrt{\rho_+}e^{-ith(u)+i\pi/4}
                 -\sqrt{\rho_-}e^{ith(-u)-i\pi/4}\right].
$$

The remainder there is $O(t^{-3/2})$ uniformly by compactness and strictly positive curvature. Squaring gives (5), including the sign. With $t=Rr$, scaling the squared transform by $R^4$ and dividing by $R|\partial\Omega|$ gives the same integrated error as in (2), using the area bound on the transform below $Rr=1$.

For isotropic $P$, $\langle\rho_\pm\rangle=|\partial\Omega|/(2\pi)$, giving the main term $C_P$. If the derivative of angular width is nonzero almost everywhere, the pushforward of $\sqrt{\rho_+\rho_-}\,d\theta$ by $w$ is absolutely continuous. Indeed change variables on each of the countably many intervals where its derivative is nonzero. The oscillatory term therefore vanishes for each fixed $r>0$ by Riemann–Lebesgue, then after integrating by dominated convergence. This proves the first assertion. Alternatively, if the disk limit holds, integrate in $r$ first using the Rajchman condition. This proves the same limit for **all** such positively curved smooth convex windows, including constant width, in the isotropic case.

## Comparisons and checks

[Kim and Torquato](https://arxiv.org/pdf/1610.03922) study orientational averages and common scaling for convex windows. [Janáček](https://arxiv.org/abs/math/0703415) studies asymptotics for randomly positioned lattice counts. Here the focus is pointwise convergence and the transition as the two axes approach equality, without assuming an integrable correlation moment or a spectral density. In the uniform-background high-temperature regime the correlation estimates of [Boursier and Leblé](https://arxiv.org/abs/2611.17174) supply much more information about the state. The present argument does not extend those estimates to larger inverse temperature.

For unit-intensity Ginibre, $S(dk)=(1-e^{-|k|^2/(4\pi)})\,dk/(2\pi)^2$, from the truncated pair function $-e^{-\pi |x|^2}$. Accordingly $C_P=\pi^{-1}\int_0^\infty (1-e^{-r^2/(4\pi)})r^{-2}\,dr=1/(2\pi)$ by integration by parts. [check.py](check.py) verifies the normalization by quadrature and compares (4) against direct Bessel integration for a single radial atom of unit mass in $\nu$. See [output](check_output.txt). The shell is a test of the formulas only. None of these calculations assumes or verifies spectral decay in a cold plasma.
