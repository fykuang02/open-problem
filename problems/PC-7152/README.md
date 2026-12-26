# PC-7152 · A resonant kinetic limit with random canonical kicks on narrow wave-number bands

**A special construction.** I give a real, scalar, finite-range mechanical chain and external random kicks for which the averaged normal-mode occupations converge uniformly on a positive interval of kinetic time to a nonlinear resonant four-phonon equation. The kicks preserve every band total exactly. The limiting equation has no direct forcing term. They restore conditional spherical symmetry at the start of each flight, which is essential to this proof.

The kicks are nonlocal in real space. The potential has a specially chosen quartic vertex with a zero on the exchange branch and a smooth large-amplitude cutoff. These features make the model narrower than the usual quartic spring chain. I do not obtain the limit for ordinary local noise, the unforced system or a general interaction.

## 1. Microscopic dynamics and result

Take integer $R\to\infty$, $\epsilon=R^{-1}$, periodic length $L=R^{12}$, and momenta $k\in(2\pi/L)\mathbb Z$ modulo $2\pi$. Use unitary discrete Fourier transforms and let $\omega(k)=4-\cos k$. The Hamiltonian between kicks is
$$
 H=\tfrac12\sum_k\big(|\widehat p_k|^2+\omega_k^2|\widehat q_k|^2\big)
       +\epsilon\,V_4(q^\flat),
$$
$$
 V_4(q)=\frac1{24L}\sum_{b_1+\cdots+b_4=0}
       G(b_1,b_2,b_3,b_4)\prod_{i=1}^4\widehat q_{b_i},
 \qquad G(b)=\prod_{i<j}(1-\cos(b_i+b_j)).
$$
Here $q,p$ are real. Expanding the finite trigonometric polynomial gives a real sum of translated products of four coordinates with shifts of at most three sites. The harmonic part also has finite range. For a fixed smooth odd function $\theta$ equal to the identity on $[-1/2,1/2]$ and zero off $[-1,1]$, put $q_j^\flat=A\theta(q_j/A)$ with $A=\delta\epsilon^{-1/2}$. Use any sufficiently small fixed $\delta>0$. The cutoff bounds the nonlinear force per site by $C\epsilon A^3$ and its Jacobian in Euclidean operator norm by $C\epsilon A^2$ by finite range. Moreover $|\epsilon V_4(q^\flat)|\le C\delta^2\sum q_j^2$ by bounding two of the four factors and using the quadratic inequality on the other two. Thus one can take $H$ uniformly coercive. The cutoff will be inactive with probability tending to one throughout the kinetic interval.

The complex canonical variables and occupations are
$$
 a_k=(\sqrt{\omega_k}\widehat q_k+i\widehat p_k/\sqrt{\omega_k})/\sqrt2,\qquad I_k=|a_k|^2.
$$
There are $L$ unconstrained complex variables, since $\widehat q_k=(a_k+\overline{a_{-k}})/\sqrt{2\omega_k}$ and likewise for $p$ by subtraction. Their Poisson brackets are $\{a_k,\bar a_j\}=-i\delta_{kj}$. The free motion is $a_k(t)=e^{-i\omega_kt}a_k(0)$.

Partition $[0,2\pi)$ into $R$ equal consecutive bands with $d=R^{11}$ modes each. At time zero and after each flight of duration $S=\log R$, multiply the vector in each band by a fresh independent Haar unitary of size $d$. This state-independent law is a random linear canonical impulse, implementable by a quadratic instantaneous Hamiltonian using a Hermitian logarithm of the unitary. It changes no band mean $w_B=d^{-1}\sum_{k\in B} I_k$. With the anharmonicity turned off these means are constant for all time.

Let $f_0$ be any continuous strictly positive periodic function. Set the initial $w_B$ equal to its grid average in the band. Time zero is understood after the first kick. Then for some $\tau_*>0$ independent of $R$,
$$
 \sup_{0\le\tau\le\tau_*}\max_k
 \big|\mathbb E I_k(\tau/\epsilon^2)-f(k,\tau)\big|\longrightarrow0.
 \tag{1}
$$
The function $f$ solves $\partial_\tau f=C(f)$ with initial condition $f_0$. To specify the operator let
$$
 n=k+l-m,\qquad
 U(k,l,m,n)=\frac{G(k,l,-m,-n)}{4\sqrt{\omega_k\omega_l\omega_m\omega_n}},\qquad
 B_f=f_m f_n(f_k+f_l)-f_k f_l(f_m+f_n),
$$
where subscripts on $f$ indicate evaluation. The collision term is
$$
 C(f)(k)=\frac12\int_0^{2\pi}
 \left.\frac{U^2 B_f}{|\sin k-\sin m|}\right|_{l=\pi-k,\ n=\pi-m}
 \frac{dm}{2\pi}. \tag{2}
$$
Set the fraction to zero at the exceptional zero denominators. The kernel is bounded and continuous as shown below. The operator is locally Lipschitz on continuous functions with the sup norm, so a bounded positive solution exists at least locally by the integral equation and positivity of the initial minimum. Pair symmetry conserves the integrals of $f$ and $\omega f$, since on the support the two pair frequencies sum to eight on both sides. For $f_0(k)=1+0.4\cos(2k)$ one has $C(f_0)(0)<0$. Indeed $f_0(m)=f_0(\pi-m)<f_0(0)=f_0(\pi)$ almost everywhere and the vertex is nonzero there. The resulting change over a sufficiently small fixed $\tau>0$ is bounded away from zero independently of $\epsilon$.

## 2. One flight, uniformly over bounded band means

Condition on the history just before a kick with $\max_B w_B\le M$ for fixed $M$. The independent post-kick vectors are uniform on complex spheres of radii $\sqrt{dw_B}$, allowing radius zero. In particular their phases are independent uniform angles on nonzero coordinates. In this section $P$ denotes an unspecified fixed power of $1+\log R$, allowed to increase between estimates. A negligible error will mean $O(R^{-m})$ for every fixed $m$.

**Good free trajectories.** With negligible exceptional probability the free real-space $q,p$ coordinates stay below $C\log R$ in absolute value for $0\le t\le S$. Each coordinate at fixed time is a real linear form in the sphere variables with bounded coefficient norm, since $3\le\omega\le5$. For a sphere of radius $r$ in real dimension $D$, a unit projection has even moments $r^{2j}(2j-1)!!/[D(D+2)\cdots(D+2j-2)]$, by separating radius and direction in a standard Gaussian. Its moment generating function is bounded by $\exp(r^2u^2/(2D))$. Independence gives a Gaussian tail with constants depending only on $M$ for each linear form. Take the union over sites and a mesh of spacing $L^{-1}$, using that the free time derivative is bounded by $C\sqrt{LM}$ pointwise.

On that event the true trajectory is bounded by $C'\log R$ and stays in the quartic region. Indeed the free propagator has $\ell^\infty$ operator norm at most $C(1+t)^2$ there and for all other times. Each of its four Fourier symbols has two derivatives bounded by that quantity, so the absolute sum of Fourier coefficients has the same bound by summing the inverse-square tail. Sampling the symbols just folds those coefficients. The Duhamel error up to the first crossing of twice the free bound is at most $C\epsilon S(1+S)^2(\log R)^3$, too small for a crossing.

Write the real trajectory as $z(s)$, the free propagator as $D(s)$, and the unscaled quartic vector field as $F$. Uniformly on this event it has coefficients
$$
 z_0(s)=D(s)z(0),\quad
 z_1(s)=\int_0^s D(s-u)F(z_0(u))\,du,\quad
 z_2(s)=\int_0^s D(s-u)F'(z_0(u))z_1(u)\,du
$$
with $z=z_0+\epsilon z_1+\epsilon^2 z_2+O_{\infty}(\epsilon^3 P)$. This follows by substitution twice, using the local cubic Taylor formula and the preceding $O_\infty(\epsilon P)$ estimate. Both coefficients have maximum norm at most $P$. In the **mean over a band**, the expansion through order two of the squared occupations has remainder at most $C\epsilon^3 P L/d$: use Euclidean norms bounded by $\sqrt L$ times the real-space maximum and Cauchy–Schwarz.

One can remove the factor $L/d$ from the error **in expectation** as follows. The expansion through order **three** instead has remainder at most $C\epsilon^4 P L/d$, by the same substitution with
$$
 z_3(s)=\int_0^s D(s-u)
 \big[F'(z_0(u))z_2(u)+\tfrac12 F''(z_0(u))[z_1(u),z_1(u)]\big]du.
$$
For the third coefficient of a mode occupation the expectation is bounded by $P$ uniformly in $k$. To see this, expand the coefficient in the free initial $a,\bar a$ variables. Each cubic vertex carries a factor $L^{-1}$, a bounded multiplier and a signed wave-number conservation condition. A product contributing to the third coefficient has three vertices, eight leaves and the fixed root momentum $k$ on each of two trees, one possibly a single leaf. Phase matching pairs the leaves into four opposite pairs with equal mode labels. The four labels have at least one independent linear constraint from the momentum of the first tree: its number of leaves is odd, so some pair connects the two trees. Such a label has coefficient $+1$ or $-1$ if the four pairs are given independent dummy labels, even if two labels happen to coincide. This leaves at most $L^3$ choices per pairing. Internal labels are fixed recursively, the time volumes are at most $S^3$ and the expected paired products are bounded by fixed moments of the spheres. Thus the third-order contribution is $O(\epsilon^3 P)$, and $\epsilon^4 L/d=\epsilon^3$. All expansions here refer to the uncut polynomial coefficients. On the exceptional free event they grow at most polynomially in $R$ by the initial norm bound. The actual flow does too, since the cut force is bounded per site and the free Euclidean propagator is uniformly bounded. Consequently taking unrestricted expectations preserves the claimed accuracy.

**Conditional concentration.** On the good event the derivative of the actual flow in Euclidean norm is bounded uniformly, and differs from the free derivative by $O(\epsilon P)$. Indeed the variation equation has a perturbed coefficient of size $C\epsilon(\log R)^2$ along the trajectory, so use Duhamel and Gronwall in the free frame. On the exceptional event the global Jacobian bound gives at most $e^{C S}$ times a constant, polynomial in $R$. Thus for a band mean at the flight end the full gradient with respect to the post-kick input has $L^{16}$ norm at most $C P\sqrt L/d=C P R^{-5}$. This follows by differentiating $d^{-1}$ times a squared projection norm.

We record the probability inequality used here. For this product of spheres and real smooth $Y$,
$$
 \|Y-\mathbb EY\|_{16}\le C_M \big\|\,|\nabla Y|\,\big\|_{16}.
$$
For exponent two the sphere Poincaré constant is $r^2/(D-1)$: restrictions of homogeneous harmonic polynomials of degree $j$ have Laplacian eigenvalue $-j(j+D-2)/r^2$ by polar coordinates, and they span densely by the decomposition of polynomials into harmonics times powers of radius and polynomial approximation. The decomposition follows inductively from applying the Laplacian to $|x|^{2l}$ times a harmonic polynomial of degree $j$, which gives the same polynomial times $2l(2j+D+2l-2)|x|^{2l-2}$. Conditional variance and Jensen tensorize this bound with constant at most $M$ for our radii. Iteration on $(Y-\mathbb EY)^{p/2}$ for $p=4,8,16$ and Hölder give the displayed inequality: the $p$th centered moment is bounded by the square of the $p/2$ moment plus $C_M p^2\|Y-\mathbb EY\|_p^{p-2}\|\,|\nabla Y|\,\|_p^2$. This uses the ordinary ambient gradient as an upper bound for tangential derivatives.

By Markov's inequality the probability that a given endpoint mean differs from its conditional expectation by more than $R^{-3}$ is at most $P R^{-32}$. Also, for each $k$ and each intermediate time $s$, the complex random variable $a_k(s)-e^{-i\omega_ks}a_k(0)$ is centered by global sign symmetry. Its gradient has $L^2$ norm at most $\epsilon P$ by the derivative comparison. The exponent-two inequality then gives
$$
 \left|\mathbb E I_k(s)-w_{B(k)}\right|\le C\epsilon P,\qquad 0\le s\le S, \tag{3}
$$
by Cauchy–Schwarz, uniformly under this conditioning.

## 3. The collision operator from the microscopic Hamiltonian

Use the free interaction picture for the first two polynomial coefficients. At time $t$ the Hamiltonian $V_t$ is the unscaled quartic evaluated on free evolution. The second coefficient for $I_k$ is
$$
 \int_{0<s<t<S}\big\{\{I_k,V_t\},V_s\big\}\,ds\,dt .
$$
This follows by integrating the pullback evolution once more after the linear term $\int_0^S\{I_k,V_t\}\,dt$. Every surviving monomial in $V_t$ has only one sign at each mode because a simultaneous $a_j,\bar a_j$ would force $G=0$. Thus the first coefficient averages to zero. In the second, the two monomials must be conjugates by phase symmetry.

For four distinct labels and two plus signs, choose $k,l$ unbarred and $m,n$ barred with $k+l=m+n$. The collected monomial is $U M e^{-it\Delta}/L$ with $M=a_k a_l\bar a_m\bar a_n$ and $\Delta=\omega_k+\omega_l-\omega_m-\omega_n$. The 24 permutations cancel the factorial. Since $\{I_k,M\}=iM$ and
$$
 \{M,\bar M\}=-i[I_m I_n(I_k+I_l)-I_k I_l(I_m+I_n)],
$$
adding both time orders of conjugate labels gives the product of the bracketed gain minus loss and $L^{-2} U^2|\int_0^S e^{it\Delta}dt|^2$. In a band the moment of $j$ distinct occupations equals $w_B^j d^j/[d(d+1)\cdots(d+j-1)]$ by normalized independent complex Gaussians. Repeated powers introduce only the corresponding factorials. Hence distinct-label cubic moments differ from products by $O_M(1/d)$.

Define $w(k)=w_{B(k)}$, $K_S(x)=S\,\operatorname{sinc}^2(Sx/2)$ with $\operatorname{sinc}(t)=\sin(t)/t$ by continuity at zero, and
$$
 C_{L,S}(w)(k)=\frac1{2L^2}\sum_{l,m} U^2 K_S(\Delta) B_w,\quad n=k+l-m.
$$
The factor $1/2$ removes the two orders of $m,n$. With $\mathcal P$ denoting grid averaging over each band, the expected end-of-flight means satisfy
$$
 \mathbb E w^{\rm next}
 =w+\epsilon^2 S\left[\mathcal P C_{L,S}(w)
 +O_M\left(S/d+S/L+1/S\right)\right]+O_M(\epsilon^3 P). \tag{4}
$$
Indeed $K_S\le S$. For fixed $k$ only $O(L)$ repeated-label terms occur, because imposing a repetition besides the signed conservation equation leaves at most one free sum (opposite repeated signs have zero vertex). Multiplicities are bounded. All remaining sign channels are off resonance by at least $3\min\omega-\max\omega=4$, so contribute $O(1/S)$ inside the brackets. They too pair with their conjugates. The remainder was controlled in Section 2.

## 4. Uniform resonance limit and time iteration

Let $P_0=k+l$ modulo $2\pi$, and put $D=\cos(k-P_0/2)-\cos(m-P_0/2)$. Then $\Delta=-2\cos(P_0/2)D$. The two factors $1-\cos(k-m)$ and $1-\cos(k-n)$ of $G$ have product $D^2$, by the difference of cosines. In particular $U^2\le C D^4$.

First replace the double sum by the normalized double integral for continuous data $f$. The weights $U^2 K_S(\Delta)$ have derivatives bounded by $C(1+S)^2$, by the time-integral formula. Quadrature against a constant has error $O((1+S)^2/L)$ uniformly in $k$. The continuum row masses are bounded independently of $S\ge1$. Indeed take $v=S(P_0-\pi)$ with $P_0\in[0,2\pi]$. The rescaled integrand including $dP_0$ is bounded by
$$
 C D^4\min(1,C/(v^2 D^2))\,dv\le C'(1+v^2)^{-1}dv .
$$
The same holds for data bounded in sup norm with a changed constant. This proves bounded discrete row mass and thus uniform local Lipschitz continuity of $C_{L,S}$ on bounded profiles, including step functions. For any equicontinuous bounded family $f$, quadrature against $B_f$ now costs only the preceding weight error times a constant plus a constant times its modulus of continuity on one mesh cell.

At fixed $v$ the sinc factor tends to $\operatorname{sinc}^2(v(\sin k-\sin m)/2)$ uniformly on compact sets of the variables. Its $v$ integral is $2\pi/|\sin k-\sin m|$ off the zero set, by Parseval on an interval. At zero difference the limiting weighted integrand is identically zero. The majorant gives uniform convergence of the collision rows to (2) by first truncating $v$, including for the equicontinuous family of solutions over a compact time interval. This also proves continuity at the exceptional points.

Use step size $\Delta\tau=\epsilon^2 S$ up to $\tau_*$. Stop at the first band mean exceeding $M>\sup f+1$. For all preceding steps, (4) and concentration give a perturbed Euler scheme with error per step $o(\Delta\tau)$ in maximum norm except on an event of probability at most $P R^{-29}$, by a union bound over at most $C R^3$ band-step tests. Compare with $f$ at the same grid points. Projection and initial band averaging cost a vanishing modulus of continuity (projection of the **drift** is multiplied by the step size). Uniform Lipschitz control gives a recursion $e_{j+1}\le(1+C\Delta\tau)e_j+o(\Delta\tau)$ for the maximum error. Thus the error tends uniformly to zero on success, precluding the stop.

For any history, total Euclidean amplitude is at most $C\sqrt L(1+R^{5/2})$ throughout the interval: free motion and kicks are unitary in $a$, and the force has norm at most $C\sqrt L R^{1/2}$ over time $O(R^2)$. A single occupation is therefore $O(R^{17})$, so even that worst case on failed histories has vanishing expectation. At intermediate times condition only on past success before the latest kick and apply (3). This proves (1). The cutoff is inactive on success except for the negligible union of free-trajectory exceptions. The forcing has supplied the conditional angular averages but no additional term in (2).

## Sources and independent checks

[Germain, La and Menegaki, Section 14](https://arxiv.org/pdf/2606.01358) pose the microscopic random-forcing problem. [Grande and Hani](https://arxiv.org/pdf/2407.10711) treat driven damped nonlinear Schrödinger dynamics. Their forcing and scaling are different. Here the resonant row is obtained directly from the mechanical force. This argument does not generalize automatically to a vertex nonzero on the exchange branch.

Run `python -B -I -X utf8 check.py` using NumPy and SciPy. For three small lengths the script sums all signed quartic monomials including repetitions in an independent Gaussian ensemble and compares the short-time coefficient at $k=0$ to a direct real-space force-square quadrature. At zero momentum $I_0$ is the oscillator energy divided by $\omega_0$, so its $\epsilon^2t^2$ coefficient is the squared quartic force divided by $2\omega_0$ for the uncut potential. A second check integrates the finite-flight two-to-two row at increasing durations against the explicit limiting integral for the displayed data. See [output](check_output.txt). These checks test constants and do not simulate the growing kinetic interval.

## Related submissions

Our [PC-6273, #5534](https://github.com/OpenRSI-Foundation/physics-commons/issues/5534) treated short-time transfer trees for an FPUT chain, and [PC-7156, #6829](https://github.com/OpenRSI-Foundation/physics-commons/issues/6829) started from kinetic solutions. Here a microscopic band-randomized flow yields its own nonlinear kinetic limit.
