# PC-6670 · Microscopic rate and amplitude for thermal spin orderings in the impenetrable Hubbard chain

**Local research note, partial result.** The onsite spin density in a constrained, interacting hopping chain has a diffusive central peak. At nonzero temperature its two thermal orderings have the same exponential rate on every generic interior ray. Their relative amplitude changes sign. At low temperature we exhibit an interval beyond the first phase crossing where the two rates still agree. The charge reduction is free and the spin ordering is conserved. This leaves the question for interacting fluids with local equilibration, in particular the SYK chain, open.

## Model and result

Take an open chain with local states vacancy, spin up and spin down. Each nearest-neighbor vacancy and occupied site exchange at matrix element $-1$ with the spin carried along. No two occupied sites can exchange. This is the projected Hubbard hopping at infinite repulsion. Set $\hbar=k_B=1$ and lattice spacing one. Take the bulk thermodynamic limit first at inverse temperature $0<\beta<\infty$, chemical potential $\mu_{\rm phys}$ and zero magnetic field. Onsite $S^z$ takes values $0,\pm1/2$. Its mean vanishes. The total spin component is conserved. Write $p$ for the normalized grand canonical state and define

$$
 F(x,t)={\rm Tr}\big(\sqrt p\, S_x^z(t)\sqrt p\,S_0^z\big),\qquad
 C(x,t)=\tfrac12 {\rm Tr}\big(p\{S_x^z(t),S_0^z\}\big).
$$

Hopping preserves the list of spins in their left-to-right order. For each particle number the Hamiltonian is the spinless free hopping matrix on ordered coordinates tensored with the identity on this list. Tracing the spins contributes $2^N$ so the effective chemical potential is $\mu=\mu_{\rm phys}+\beta^{-1}\log 2$. Use one-particle energy $h(k)=-2\cos k-\mu$, velocity $v(k)=2\sin k$, occupation $f=(1+e^{\beta h})^{-1}$ and notation $\langle g\rangle=\int_{-\pi}^{\pi}g(k)\,dk/(2\pi)$. Let $\rho=\langle f\rangle$. The relevant speed here is the maximum charge speed 2.

For $x/t\to u$ with $|u|<2$ define

$$
 L_s(k)=\log(1-f+f e^s),\qquad
 \psi(u,s)=\left\langle (u-v)_+ L_s+(v-u)_+ L_{-s}\right\rangle.
$$

Let $s=s(u)$ minimize $\psi$ over real $s$. It is unique by strict convexity and the opposite limiting signs of $\psi_s$. We have $\psi_s(u,0)=\rho u$ and $s(0)=0$. Put

$$
 I(u)=-\psi(u,s),\qquad
 B(u,s)=\psi-u\psi_u
 =\left\langle {\bf1}_{v>|u|}v(L_s+L_{-s})\right\rangle .
$$

The second expression for $B$ uses reflection. For fixed finite temperature we obtain

$$
 \lim_{t\to\infty}\frac{\log F(x,t)}{t}=-I(u),
 \qquad
 \lim_{t\to\infty}\frac{C(x,t)}{F(x,t)}
 =\cos\!\left(\frac{\beta}{2}[uI'(u)-I(u)]\right)
 =\cos\!\left(\frac{\beta}{2} B(u,s(u))\right).
 \tag{1}
$$

The general thermal ratio in (1) is [Foini, Kurchan and Pappalardi, Eq. (43)](https://arxiv.org/pdf/2605.19450) with $I(u)=\lambda\Phi(u/2)$. Its first zero is their boundary condition (14), where they already discuss the sign change of $C$. The model-specific content is the rate from the minimization above, the leading determinant-normalized amplitude of $F$ below and a microscopic proof of the relation, including control of the complex time shift.

In particular $F$ is eventually positive, $I(u)>0$ for $u\ne 0$ and $t^{-1}\log|C|$ has limit $-I$ away from isolated zeros of the cosine. The functions are real analytic in the open speed interval by splitting the momentum integrals at the regular level sets of $v$ and using $\psi_{ss}>0$. The cosine is 1 at zero. At its zeros the estimate gives $C=o(F)$ and does not fix the next term.

The rate is nonquadratic. Let $\delta=2-u\downarrow0$ at fixed temperature. The negative part of $\psi_s$ has size comparable to $\delta^{3/2}$ for $s\le0$ from the integral of $(v-u)_+$. The positive part has size comparable to $e^s$ since $f$ is bounded strictly between 0 and 1. Thus at the saddle $e^s\asymp\delta^{3/2}$, $\psi_{ss}\asymp\delta^{3/2}$ and $\psi_{us}=O(\sqrt\delta)$. The edge density of velocities is proportional to $\delta^{-1/2}$ and $L_s+L_{-s}=|s|+O(1)$ there. Hence $\psi_{uu}\asymp\delta^{-1/2}|\log\delta|$ dominates $\psi_{us}^2/\psi_{ss}$ and $I''$ is negative near the edge. These estimates take the edge limit after large time.

## Why the determinant measures spin

Let $P_x$ be the projection on lattice sites $\le x$, $Q=P_0$, $P=e^{iht}P_xe^{-iht}$ and $E=e^{-\beta h/2}$. Define

$$
 D(z,x,t)=\det\big[(1+E e^{zP} E e^{-zQ})(1+E^2)^{-1}\big].
$$

In any particle configuration an occupied site $x$ carries label number $N_x$ counting particles up to and including $x$. Inserting spins on the two sides of the thermal trace and averaging the spin list gives $1/4$ times the indicator that both sites are occupied and their two label numbers coincide. The equality is the constant Laurent coefficient of $\exp(zN_x)\exp(-zN_0)$ at the two insertions. The identities $n_x e^{zN_x}=(e^{zN_x}-e^{zN_{x-1}})/(1-e^{-z})$ and its counterpart at 0 impose occupation. Summing over all spinless particle numbers gives the determinant by the trace of exterior powers. Thus in the translation invariant bulk

$$
 F(x,t)=\int_{-\pi}^\pi
 \frac{2D(z,x,t)-D(z,x-1,t)-D(z,x+1,t)}
 {4(1-e^{-z})(1-e^z)}\,\frac{d\phi}{2\pi},
 \qquad z=s+i\phi .
 \tag{2}
$$

Here $s$ may be any real tilt. The singularity is removable. In finite boxes one must keep all four cut pairs until taking the limit. Neutrality and cyclicity give $C=[F(x,t+i\beta/2)+F(x,t-i\beta/2)]/2$.

These expressions have infinite volume limits. The cut commutator $[h,P_x]$ has bounded rank and norm uniformly, so Duhamel integration bounds $\|P-Q\|_1\le |x|+O(|t|)$ and $\|[E,Q]\|_1=O_\beta(1)$ in trace norm. At bounded complex time increments the projection changes by bounded trace norm. Using $e^{zP}=1+(e^z-1)P$, the operator inside the determinant differs from identity by a trace class operator. For fixed times open-box restrictions converge strongly for the bounded propagators and in trace norm for the propagated cut differences by the same finite rank integrals. One can extend the finite one-particle Hamiltonian by zero outside and extend cuts as half-lines. The omitted sites then contribute unit factors. This proves determinant convergence locally uniformly in the complex parameters by Fredholm continuity.

## Extensive term from the moving cuts

Write $A=E e^{zP}E e^{-zQ}$. For real $z$, $1+A$ is similar by $e^{-zQ/2}$ to identity plus a positive matrix. Its inverse is uniformly bounded and $D>0$. These bounds on the inverse persist in a fixed complex neighborhood of any compact real tilt interval by a norm perturbation. With the branch continued from zero,

$$
 \partial_z\log D
 ={\rm Tr}\big[(1+A)^{-1} E e^{zP}(PE-EQ)e^{-zQ}\big].
$$

Replace $PE-EQ$ by $(P-Q)E$ at cost $O(1)$ in this trace. Cycle the cut difference to the front and conjugate everything by $e^{-iht}$. Now the first cut is $P_x$ and the second is the spectral projection $\mathbf1_{X-tv\le 0}$, since the position $X$ in momentum representation is $i\partial_k$.

Center a diagonal matrix element at site $m$ with $m/t\to y$. In the translated frame the two cuts converge strongly to the commuting multipliers $\mathbf1_{y<u}$ and $\mathbf1_{v\ge y}$ for $y\ne u$. For the second, $(X+m)/t-v$ converges on trigonometric polynomials to $y-v$, giving strong resolvent convergence by the resolvent identity on that core. Continuous approximations to the step function suffice as $v$ has no atom at $y$. The bounded inverse also converges strongly by the inverse identity. The summands are uniformly bounded. For $|m|>Mt$ with $M$ sufficiently large, the norm of the cut difference on the site vector is bounded by the hopping series tail $\sum_{j\ge |m|}(2t)^j/j!$ after removing the scalar chemical potential phase. This is summably exponentially small there. Thus the scaled trace converges by dominated convergence on cells of length $1/t$.

For each momentum the differing cuts bound an interval of length $|u-v|$ in $y$. Its contribution is the derivative of $L_s$ or $L_{-s}$ with the appropriate sign. Integrating in the tilt yields

$$
 t^{-1}\log D(z,x,t)\longrightarrow \psi(u,z),
 \qquad
 t^{-1}\|P-Q\|_2^2\longrightarrow\langle |u-v|\rangle>0 ,
 \tag{3}
$$

where the second assertion applies the same trace argument to the squared difference and $\|\cdot\|_2$ is Hilbert-Schmidt norm. Analytic convergence for the first limit is local and uniform near real tilts by the derivative bound and analytic compactness. All these arguments apply to every sequence $x/t\to u$ and hence uniformly on compact interior ray intervals.

## Complex time requires more than the extensive term

For fixed integer $j$ and bounded complex $\tau$, we claim

$$
 \frac{D(z,x+j,t+\tau)}{D(z,x,t)}
 \longrightarrow \exp\{j\psi_u(u,z)+\tau B(u,z)\}.
 \tag{4}
$$

In the conjugated frame centered now at $x$, the first cut is $P_0$ and its perturbation is $e^{ih\tau}P_j e^{-ih\tau}-P_0$, a fixed trace class operator entire in $\tau$. The second cut converges strongly to $\mathbf1_{v\ge u}$. Write the ratio as $\det[1+(A'-A)(1+A)^{-1}]$. Every factor multiplying the fixed trace class difference converges strongly together with its adjoint and is uniformly bounded locally. Thus the ratio converges locally uniformly and its limit is continuous in $u$. For real tilt and time increment it is positive with bounded reciprocal by the reverse perturbation.

To identify the limit, first fix real tilt. If the one-site ratio has limit $r(u)$, telescope over sites between $u_1t$ and $u_2t$ with integer rounding. Equation (3) gives $\int_{u_1}^{u_2}\log r(w)\,dw=\psi(u_2,z)-\psi(u_1,z)$, so $\log r=\psi_u$. The limit $b(u)$ of $\partial_t\log D$ exists by differentiating the analytic time ratio at zero. Integrating at **fixed position** from $t$ to $(1+\eta)t$ gives

$$
 \int_1^{1+\eta} b(u/a)\,da=(1+\eta)\psi(u/(1+\eta),z)-\psi(u,z).
$$

Consequently $b=B$. Integrating again over a fixed real increment, multiplying the site ratios and analytically continuing first in $\tau$ and then in $z$ gives (4). This step controls the thermal shift even though (3) alone would permit large subextensive oscillations.

## Fourier tails and the saddle

A uniform estimate, including the complex shifts, is

$$
 |D(s+i\phi,x+j,t+\tau)|/D(s,x,t)
 \ \le\ \exp\{O(1)-c t\sin^2(\phi/2)\},
 \tag{5}
$$

for compact real tilts, bounded shifts and $t$ sufficiently large along the specified ray. To prove it start in finite volume with
$W=e^{sP/2}E e^{-sQ/2}$ and $W'=e^{i\phi P}W e^{-i\phi Q}$. For $j=\tau=0$ the ratio in modulus equals $|\det M|$, where

$$
 M=(1+W^\dagger W)^{-1/2}(1+W^\dagger W')(1+W'^\dagger W')^{-1/2}.
$$

This follows by cycling the factors in the determinant. The two Gram determinants are equal. This matrix overlaps two isometries formed by normalizing the columns of the block matrices $[1;W]$ and $[1;W']$. Its singular values are at most one. For one-particle dimension $n$, the complementary projection using $[-W^\dagger;1]$ gives

$$
 n-\|M\|_2^2
 =\|(1+WW^\dagger)^{-1/2}(W'-W)(1+W'^\dagger W')^{-1/2}\|_2^2
 \ge c_1\|W'-W\|_2^2 .
$$

Now $\|W'-W\|_2=2|\sin(\phi/2)|\,\|PW-WQ\|_2$. The latter commutator difference is $e^{sP/2}[(P-Q)E+[Q,E]] e^{-sQ/2}$, with norm at least $c_2\|P-Q\|_2-O(1)$ by bounded inverses. For a shifted cut $P'$ replace just the middle $e^{i\phi P}$ in $W'$ by $e^{-sP/2} e^{(s+i\phi)P'} e^{-sP/2}$ in the numerator of $M$. This gives the desired shifted determinant with the original denominator. The resulting change to $M$ is bounded in trace norm, so its squared Hilbert-Schmidt norm changes by $O(1)$. Apply $|\det M|\le\exp[(\|M\|_2^2-n)/2]$ to the modified matrix and pass to the bulk limit using (3).

Let $s_t\to s(u)$ solve $\partial_s\log D(s_t,x,t)=0$. Existence and local uniqueness follow from (3) with two derivatives. At $z=s_t+i\phi$ divide the numerator of (2), evaluated at $t+\tau$, by $D(z,x,t)$. Near the saddle (4) gives the limiting quotient after including the denominator of (2),

$$
 a(u,s)\,e^{\tau B(u,s)},\qquad
 a=\frac14\left[\frac{\sinh(\psi_u/2)}{\sinh(s/2)}\right]^2 .
$$

Here $\psi_u$ has the sign of $s$ for $s\ne0$. At $s=0$ the determinant numerator has an exact double zero since $\partial_z D(0,x,t+\tau)=\rho x$ (conservation and translation invariance, or the trace of $f(P-Q)$). Analytic convergence therefore extends through division by $z^2$ by Cauchy's formula, giving $a=\rho^2/4$. On the scale $\phi=y/\sqrt t$ Taylor expansion of $\log D$ gives the Gaussian factor $e^{-\psi_{ss}y^2/2}$ relative to $D(s_t,x,t)$. The third derivative is $O(t)$. Equation (5) controls the scaled integrals near zero using the bounded analytic quotient, and the remaining contour directly. Hence

$$
 F(x,t+\tau)=
 \big(a e^{\tau B}+o(1)\big)
 \frac{D(s_t,x,t)}{\sqrt{2\pi t\psi_{ss}(u,s)}} .
$$

This proves (1). For $x=O(\sqrt t)$ the exact derivative at zero gives $s_t=-\rho x/(t V)+o(t^{-1/2})$, $V=\langle|v| f(1-f)\rangle$. Thus

$$
 C\sim F\sim\frac{\rho^2}{4\sqrt{2\pi t V}}\exp[-\rho^2 x^2/(2tV)].
$$

The diffusion constant is $V/(2\rho^2)$ and the Gaussian has the conserved weight $\rho/4$.

## First zero and behavior beyond it

At effective half filling $\mu=0$ set $u=b/\beta$ for bounded $b\ge0$ and take low temperature **after** the ray limit. Uniformly on compact $s,b$ intervals,

$$
 \beta\psi_{ss}\to 1/\pi,\qquad \beta B_{ss}\to 1/\pi.
$$

Indeed each tilted logistic derivative concentrates at the two Fermi points. With variable $\beta h(k)$ the speed cancels the Jacobian and the integral of the logistic derivative equals one. For $B$ only the positive velocity Fermi point occurs, with two tilts. Away from fixed neighborhoods of the Fermi points all terms are exponentially small. Since $\rho=1/2$ and $B=B_s=0$ at zero tilt, integration and strict convexity give

$$
 \beta\psi\to bs/2+s^2/(2\pi),\quad s(u)\to-\pi b/2,\qquad
 \beta I,\ \beta B(u,s(u))\to \pi b^2/8 .
$$

Uniform convergence gives a first positive phase zero at $\beta u\to\sqrt8$, or $\beta|a_{\rm ray}|\to\sqrt2$ for $x=2a_{\rm ray}t$. Indeed the phase increases through $\pi/2$ in the limiting expression and stays below it on closed intervals strictly to the left. At $b=3.4$ the limiting ratio is negative and bounded away from zero, as it is in an open neighborhood. Thus no open outer interval of different exponential rates occurs. A positive convolution kernel acting on a sign-changing ray profile need not yield a lower bound obtained by restricting the convolution to a chosen time interval.

One can quantify the cancellation. The exact convolution follows from the spectral weights $2\sqrt{p_i p_j}/(p_i+p_j)={\rm sech}(\beta\omega/2)$ for neutral transitions and the Fourier transform of the hyperbolic secant,

$$
 F(x,t)=\int_{\mathbb R}\frac{C(x,t')}{\beta\cosh(\pi(t-t')/\beta)}\,dt'.
$$

Fix $\beta$ sufficiently large and $u=3.4/\beta$. The cost for $t'=a t$ with $a>1$ is

$$
 H(a)=\pi(a-1)/\beta+a I(u/a),\qquad
 H'(1+)=\pi/\beta-B(u,s(u))<0.
$$

For a small fixed $\eta>0$ there is $\delta>0$ such that on $[1+\eta,1+2\eta]$ the cost is below $I(u)-2\delta$ and the limiting ratio at $u/a$ is strictly negative. The convergence in (1) is uniform there by the sequential ray statements. Hence for all large $t$ this interval contributes a negative term of magnitude at least $\exp[-t(I(u)-\delta)]$. The full convolution is positive with exponent $-I(u)$. Thus the integral over the complement cancels the interval contribution to exponential relative accuracy. This explicitly separates the cost of an individual time interval from the observed decay.

## Relation to earlier work

- The general thermal ratio in (1) is [Foini, Kurchan and Pappalardi, Eq. (43)](https://arxiv.org/pdf/2605.19450) with $I(u)=\lambda\Phi(u/2)$. Its first zero is their boundary condition (14), where they already discuss the sign change of $C$.
- [Gamayun, Hutsalyuk, Pozsgay and Zvonarev](https://arxiv.org/pdf/2301.13840) develop the determinant treatment and central diffusion result for this chain. Their large-scale counting exponent, after continuation of the counting field and adjustment of conventions, gives the function used here. The additional steps are the real-tilt proof, Fourier tail bound, finite complex-time ratios and the fixed-ray spin asymptotics of the two orderings.
- [Qingyun Qian, PC-6670 discussion #7168](https://github.com/OpenRSI-Foundation/physics-commons/issues/7168) already found a ray node without rate splitting for transported color in a harmonic chain and resolved the node in that setting. Here a finite onsite spin observable in an impenetrable quantum lattice gas has a nonquadratic rate. Both examples have conserved labels. This work does not claim a general mechanism for chaotic fluids.

See [checks](check.py), [recorded output](check_output.txt) and [scope and verification record](log.md).

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
