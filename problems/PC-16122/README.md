# PC-16122 · Current statistics through velocity relaxation in a hard-rod file

**Partial solution for an interacting model.** Consider an infinite equilibrium file of equal rods of length $a>0$. Collisions exchange velocities. Between collisions velocities undergo independent Markov changes with generator $\epsilon Q$. We derive the current log generating function at every real counting field in the weak-breaking crossover $s=\epsilon t$. After changing the length scale from $t$ to $\sqrt{t/\epsilon}$, the kinetic limiting function approaches the Brownian hard-rod result with **error $O(1/s)$**, uniformly for counting fields in fixed compact sets. We also give a joint large-$t$, large-$s$ limit without interchanging two hydrodynamic limits.

The rank mapping and the separate unperturbed and Brownian endpoint theories are established methods. The subject here is the interpolation, including multiple relaxation rates, a stationary-gap correction and control away from zero counting field. This does not assume a Gaussian displacement throughout the crossover.

## Assumptions and formula

Use a finite set of at least two distinct velocities, a nonconstant velocity vector $v$, and an irreducible reversible rate matrix $Q$ acting on functions, with stationary probabilities $\pi$. A permutation sends $v$ to $-v$ and preserves $Q$. Let $B=\max|v|$. Give each rod an initial independent velocity with law $\pi$. Initially the centers have the stationary renewal law of spacings $a+\mathrm{Exp}(\nu)$, $\nu>0$, at density $\rho=\nu/(1+a\nu)$. This is the equilibrium Tonks file at that density. We average over positions, velocities and stochastic histories.

At $\epsilon=0$ every velocity population is conserved and transported by integrable collisions. For $\epsilon>0$ irreducibility leaves only total number among these populations. In particular this permits more than two velocities and changes in **speed**, unlike independent sign flips at each fixed speed. The collision rule and identical memoryless transition law let us run independent velocity histories on trajectories that pass through each other in contracted coordinates and sort the points to recover the file. The law is invariant, e.g. by uniform ordered positions and product velocity weights on a ring, with flux matched under velocity exchange at contact, then the equilibrium infinite-volume limit. Only the stated initial law is needed below.

Let $J_t$ count net center crossings to the right through zero. For the rate-one chain $Z$ (generator $Q$) started in $\pi$ put

$$
 U_s=s^{-1}\int_0^s v(Z_r)\,dr,\qquad U_0=v(Z_0).
$$

Write $g>0$ for the spectral gap of $-Q$ and

$$
 D=\langle v,(-Q)^{-1}v\rangle_\pi
   =\sum_{\alpha>0}|\langle v,e_\alpha\rangle_\pi|^2/g_\alpha,
 \qquad -Qe_\alpha=g_\alpha e_\alpha
$$

in an orthonormal eigenbasis off constants. For a symmetric integrable random variable $Y$, use

$$
 A(q)=\nu\,\mathbb E(Y-aq)_+,\quad
 C(q)=A(q)+\nu a q,\qquad q\ge0,
$$

$$
 I_Y(q)=\sup_{\theta\ge0}
 [\theta q-A(q)(e^\theta-1)-C(q)(e^{-\theta}-1)],\quad
 F_Y(\lambda)=\sup_{q\ge0} (|\lambda|q-I_Y(q)).
 \tag{1}
$$

Where $A>0$, the optimizing exponential is $(q+\sqrt{q^2+4AC})/(2A)$. If $A=0$ and $q>0$ set $I_Y(q)=\infty$. Then for fixed real $\lambda$,

$$
 \begin{aligned}
 t^{-1}\log \mathbb E e^{\lambda J_t}&\longrightarrow F_{U_s}(\lambda)
 &&(t\to\infty,\ \epsilon t\to s<\infty),\\
 \sqrt{\epsilon/t}\log \mathbb E e^{\lambda J_t}&\longrightarrow F_G(\lambda)
 &&(\epsilon t\to\infty,\ t/\epsilon\to\infty),\\
 \sqrt{s}\,F_{U_s}(\lambda)&=F_G(\lambda)+O(1/s)
 &&(s\to\infty),\qquad G\sim N(0,2D).
 \end{aligned}\tag{2}
$$

The last error concerns **limiting functions**, without a claim of that error for the finite-time logarithm. In units where $g=1$, the implicit constant can depend on $Q/g,v,a,\nu$ and the counting-field compact set. For general units $s$ can be replaced by $gs$ in the rate bound with adjusted constants.

## Why the threshold moves by the rod length

Index the initial centers so that $x_0<0<x_1$, and set $u_i=x_i-ai$. In free coordinates, rank $i$ at time $t$ corresponds to the center at the sorted free position plus $ai$. Free trajectories have displacement $X=tU_{\epsilon t}$ in law and bounded speed. Thus ranks at any fixed cut are defined by the initial indices and net changes across that cut, with only finitely many relevant crossings on finite windows. The event $J_t\ge m$, integer $m\ge1$, is precisely that rank $1-m$ ends to the right of the free threshold $h=a(m-1)$.

First use a free Poisson process of density $\nu$, split at zero. The signed count $K_t(h)$ of initial left to final right across the two cuts, minus initial right to final left, is a difference of independent Poisson counts of means

$$
 \alpha=\nu\mathbb E(X-h)_+,\qquad \beta=\nu\mathbb E(h-X)_+.
$$

This is Poisson thinning and integration over initial positions. Rank $1-m$ ends to the right of $h$ exactly if $K_t(h)\ge m$.

For the actual stationary file the positive distances $l=-x_0,r=x_1$ have density $\nu e^{-\nu(l+r-a)}{\bf1}_{l+r\ge a}/(a+1/\nu)$ by length bias and a uniform cut in the gap. For $r\ge a$, probability $1/(1+a\nu)$, the free distances $l,r-a$ are independent exponentials. The preceding Poisson construction applies. For $r<a$, condition on $z=a-r$. The free process is Poisson split at $-z$ with an added point at $-z$ of initial rank one, since $l-z$ and subsequent free gaps are independent exponentials. After shifting by $z$, the threshold is $h+z$. The extra initially right point contributes either zero or minus one to the signed count. Since $K_t$ decreases with its threshold,

$$
 \frac{\Pr(K_t(h)\ge m)}{1+a\nu}
 \le \Pr(J_t\ge m)\le\Pr(K_t(h)\ge m).
 \tag{3}
$$

The probability sandwich handles an unbiased stationary cut, without treating a typical gap as an ordinary exponential one.

## From the count to the logarithm

Let $L\to\infty$ with $X/L$ converging in law and first absolute moment to $Y$ (either choice below). For $m/L\to q>0$ the two Poisson means divided by $L$ converge to $A(q),C(q)$. Chernoff's bound gives the upper exponent $-I_Y(q)$, also if $A=0$. For $A>0$, take the two counts to be $\lceil L A e^\theta\rceil$ and $\lfloor L C e^{-\theta}\rfloor$ at the optimizer, adjusting the first upward by $o(L)$ if needed so the difference reaches $m$. Stirling's formula gives the matching lower exponent because the limiting difference is $q$. Apply (3). Reflection makes $J_t$ symmetric.

For positive $\lambda$ sum the upper tail probabilities with geometric weights, using $\mathbb E e^{\lambda(J_t)_+}=1+(e^\lambda-1)\sum_{m\ge1}e^{\lambda(m-1)}\Pr(J_t\ge m)$. The exponent on any compact $m/L$ range is bounded by the supremum in (1), taking subsequences of maximizing terms (at zero use probability at most one). For the remaining terms bound the positive count by the one at $h=0$, of mean $O(L)$, and apply Chernoff with any $\theta>\lambda$. This gives an arbitrarily negative exponent beyond a sufficiently large range. The lower bound uses a single tail and $\mathbb E e^{\lambda J_t}\ge1$. This proves the formula, with the zero and negative fields following immediately. For finite $s$ take $L=t$. Continuity follows from the integrated velocity paths, including the no-jump limit at zero.

## Relaxation spectrum and rate of approach

For finite $s>0$ the characteristic function of $U_s$ is

$$
 \pi^\top \exp(sQ+ik\,\mathrm{diag}(v))\mathbf 1 ,
$$

with $\pi$ written as a column. This follows by conditioning on the first velocity change. It gives all of (1), for example via $\mathbb E|Y-h|=(2/\pi_{\rm circ})\int_0^\infty[1-\Re(e^{-ikh}\phi_Y(k))]\,dk/k^2$ where $\pi_{\rm circ}=3.14159\ldots$. In contrast, just the second displacement moment is

$$
 \mathbb E(\sqrt{s}U_s)^2
 = 2\sum_{\alpha>0}|\langle v,e_\alpha\rangle_\pi|^2
 \left(\frac1{g_\alpha}-\frac{1-e^{-g_\alpha s}}{s g_\alpha^2}\right)
$$

by integration of the stationary velocity correlation. The velocity spectrum controls the crossover, not only its zero-frequency integral $D$.

Here are details of the approximation needed for all counting fields. Write $Y_s=\sqrt{s}U_s$ and $M(z)=Q+iz\,\mathrm{diag}(v)$ for real $z$. At zero, the eigenvalue zero is isolated and simple. For small $|z|$ the resolvent contour around zero gives an analytic projection $P(z)$ and eigenvalue $\ell(z)$. Sign symmetry makes both $\ell(z)$ and $b(z)=\langle1,P(z)1\rangle_\pi$ even and real. The first-order eigenvector correction with mean fixed at one is $i(-Q)^{-1}v$, so

$$
 \ell(z)=-Dz^2+O(z^4),\qquad b(z)=1+O(z^2).
$$

For the complement use a fixed resolvent contour enclosing the negative eigenvalues with $\Re w\le-g/2$. Its contribution to $\langle1,e^{sM(z)}1\rangle_\pi$ is $O(z^2 e^{-gs/2})$, since the scalar resolvent on that contour is even analytic with uniformly bounded second derivatives near zero and the integrated term vanishes at $z=0$. Taking $z=k/\sqrt s$ proves Gaussian convergence. Together with the second moment bound this justifies the second limit of (2), using $L=\sqrt{t/\epsilon}$.

For a small fixed $\delta>0$ and $|k|\le\delta\sqrt s$, the characteristic function error against $e^{-Dk^2}$ is bounded by

$$
 C_*[(k^2+k^4)e^{-Dk^2/2}+k^2e^{-gs/2}]/s.
$$

For $|z|\ge\delta$ the time-one operator norm of $e^{M(z)}$ in $L^2(\pi)$ is uniformly less than one. Indeed it is a contraction by the real part of the quadratic form. Equality on a unit vector would require the entire evolution to stay constant **in velocity space**, impossible for nonconstant $v$. This suffices on compact $z$-ranges. At infinity expand by the number of jumps of $Z$ in unit time. Every fixed path with a jump contributes an oscillatory integral over an ordered time simplex whose linear phase has at least one nonzero derivative, since adjacent velocities differ. These contributions vanish by Fourier decay of integrable functions. The tail is uniformly bounded by a Poisson jump-count tail. What remains is diagonal of modulus $e^{Q_{ii}}<1$. Thus for $|k|\ge\delta\sqrt s$ the characteristic function is exponentially small in $s$ uniformly. Integrating the two bounds with $dk/k^2$ gives

$$
 \sup_h |\mathbb E(Y_s-h)_+ - \mathbb E(G-h)_+|=O(1/s),
$$

since both means are zero. For bounded $|\lambda|$, maximizers in (1) are confined to a common compact $q$-range by the same fixed-$\theta$ Chernoff estimate. There $A_G(q)$ has positive minimum. The optimal $\theta$ stays bounded, so (1) is Lipschitz in the two intensity functions. This proves the last line of (2) using $F_{cY}=cF_Y$ for $c>0$, by rescaling $q$.

## Diffusive interpretation

The limiting function $F_G$ is exactly the annealed integrated-current function for Brownian hard rods with bare diffusivity $D$ in the rescaled clock. Indeed Brownian free endpoints have the displacement $G$ in diffusive units and obey the same rank argument (3). Equivalently this is the diffusive MFT with collective diffusivity $D/(1-a\rho)^2$ and mobility $2D\rho$ in that clock. To see the coefficients, let $m$ denote integrated particle number with $dm=\rho\,dx-j\,dt$ and use $y=x-am$. Then $r=\rho/(1-a\rho)$ and $j_f=j/(1-a\rho)$ in $dm=r\,dy-j_f\,dt$. Substitution into the independent Brownian action with integrand $(j_f+D\partial_y r)^2/(4Dr)$ gives $(j+D\partial_x\rho/(1-a\rho)^2)^2/(4D\rho)$ in physical space. The annealed Poisson initial cost per unit $y$ transforms by the same spatial Jacobian. The displacement of the endpoint in $y$ is essential.

In physical time the bare diffusivity is $D/\epsilon$. The regime $g\epsilon t\gg1$ requires diffusive free length $\sqrt{Dt/\epsilon}\gg\sqrt{D/g}/\epsilon$, or the corresponding typical physical length multiplied by $1+a\nu$. This is an asymptotic scale for fixed $Q,v,a,\nu$, not a universal sharp threshold for arbitrarily varying velocity laws. If $\epsilon t$ is order one, (1) keeps the entire persistent-flight distribution. No general conclusion for deterministic perturbations or other conserved charges is claimed.

## Sources and reproduction

- [PC-16122](https://openrsi.foundation/openrsi-physics/commons/p/PC-016122/) and [the PRX perspective](https://kclpure.kcl.ac.uk/ws/portalfiles/portal/322160147/PhysRevX.15.010501.pdf) for the question.
- [Backscattering hard rods](https://arxiv.org/abs/2604.21553) for the sign-flip setting. [Hard-rod current statistics](https://arxiv.org/abs/2610.03180) for the ballistic rank mapping. [Single-file MFT](https://arxiv.org/abs/2607.14073) for the Brownian endpoint.

Run `python -I -B check.py` with standard Python. The [output](check_output.txt) illustrates $a=1/2,\nu=1$ and two independent signs of amplitudes $1,1/2$ flipping at rates $1,3$. Here $D=1/2+1/24$. The scalar characteristic factors solve $\phi''+2b\phi'+k^2\phi=0$ over unit duration with initial data $1,0$ for flip intensity $b$. The code truncates the odd cosine series of $|x|$ on $[-4,4]$ after 256 and 1024 terms, and illustrates (1) at $\lambda=1$ by a grid search with local refinement. Curvature at zero equals $2A(0)/(1+\nu a)^2$ by expanding (1) at $q=0$. These are numerical diagnostics, not certified global maximizations or an official checker. See [work log](log.md).
