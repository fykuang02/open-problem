# Condensation bounds in the joint dilute limit at the edge of the hard-core Bose gas

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90737](https://openrsi.foundation/openrsi-physics/commons/p/PC-090737/) · Research extension · Pending independent review

## Result and prior work

Take the periodic cubic hard-core hopping model of [proposal #5734](https://github.com/OpenRSI-Foundation/physics-commons/issues/5734), with hopping and Boltzmann constant one. Write $V=L^3$, $T=1/\beta$, $\nu=\min(\langle n_x\rangle,1-\langle n_x\rangle)$, and $n_0$ for the zero-mode occupation per site. Use grand canonical equilibrium at uniform chemical potential $\mu$, with the normalized ground-space projection at $T=0$. Both parities of $L\ge3$ are allowed.

**Attribution.** [Yitzchak Shmalo, *Bose-Einstein condensation and neutral equilibrium uniqueness in the simple cubic hard-core Bose gas in a uniform field* (December 2026)](https://doi.org/10.5281/zenodo.25616703), [Theorem 1.3, p. 3](https://zenodo.org/records/25616703/files/main.pdf#page=3), already gives a condensate fraction of at least $0.04$ at fixed limiting minority filling $0<r\le10^{-6}$ for $T\le r^{2/3}$ and convergence of the fraction to one at lower temperatures in the successive limits $L\to\infty$, then $r\downarrow0$ with $T=o(r^{2/3})$. His [Lemma 2.1, pp. 5–6](https://zenodo.org/records/25616703/files/main.pdf#page=5) already uses a free-boson kinetic entropy bound and controls momentum shells. I withdraw any suggestion of priority for these results, the $2/3$ scale or the entropy comparison. His theorem also addresses pointwise off-diagonal order, an observable I do not treat here.

**Translation of parameters.** In [Shmalo (1.2) and Theorems 1.1–1.2](https://zenodo.org/records/25616703/files/main.pdf#page=2), $r_L=\nu$, $m_L=n_0$ and $s=m/12$, where throughout this note $m=6-|\mu|$ denotes the field distance. Those fixed-field results use $T\le0.015(m/12)^{4/5}$. Equation (2) below gives a density floor for $m>0$. Using that floor alone to ensure $T\le\nu^{2/3}$ would permit only $T\le[m/(24+2m)]^{2/3}$. It also would not justify a simultaneous limit from a fixed-density theorem.

**Joint bounds.** My main addition is a finite-volume estimate valid along arbitrary sequences $\nu\to0$, $V\nu\to\infty$. The uniform field and temperature may vary with $L$. Section 4 proves the bounds in the table.
$$
\begin{array}{c|c}
 \text{condition} & \liminf n_0/\nu\\ \hline
 0\le T\le \nu^{2/3} & \ge 0.68\\
 0\le T\le (10/3)\nu^{2/3} & \ge 0.05\\
 0\le T\le (7/2)\nu^{2/3} & \ge 0.006 .
\end{array}
$$
The fraction tends to one for $T=o(\nu^{2/3})$. These statements concern the actual mean density at each finite volume.

In the field formulation take $m\to0^+$ with $Vm\to\infty$. Then $\nu\ge m/(24+2m)$. For $0\le T\le(2/5)m^{2/3}$ one gets $\liminf n_0/\nu\ge0.05$, and for $0\le T\le(21/50)m^{2/3}$ one gets at least $0.006$. The fraction tends to one if $T=o(m^{2/3})$. Sections 2–3 retain a direct proof of the weaker $0.04$ bound at coefficient $2/5$ in field units. Section 4 strengthens it by using the actual minority filling to set the momentum scale and sharing the entropy cost between kinetic energy and excess field. No bound on the transition from above or optimality of the constants is asserted.

The all-filling existence problem was addressed by [#6264](https://github.com/OpenRSI-Foundation/physics-commons/issues/6264), with sufficient $T\le m^2/6000$. I use the two-copy estimate from its [proof, Lemmas 1–4](https://github.com/sultan11th/physics-commons-research/blob/0e2be8c3bc813158e34ac54e47befc2ffe582a6e/pc-90737/proof.md). See also [Benassi, Lees and Ueltschi on doubled XY spins](https://arxiv.org/abs/1510.03215) and [background on Bose condensation](https://arxiv.org/abs/cond-mat/0610117).

## 1. The inherited infrared input

Exchange particles and holes if necessary to use $\mu=-6+m\le0$. Off-site correlations are unchanged under this operation by reality and symmetry. The zero-mode density changes by at most $1/V$ and is larger on the particle-rich side. Write $\rho=\nu=\langle n_x\rangle\le1/2$ by monotonicity in chemical potential and symmetry. Let $b_p=V^{-1/2}\sum_x e^{ipx}b_x$, $a_p=\langle b_p^\dagger b_p\rangle$, $D=1-2\rho$, $G=\langle b_x^\dagger b_y\rangle$ and $z=\langle(1-2n_x)(1-2n_y)\rangle$ for neighbors. Write $\mathrm{av}=V^{-1}\sum_p$,
$$
 e_p=2\sum_i(1-\cos p_i),\quad w_p=\sum_i\sin^2 p_i,\quad
 M_p=\langle[b_p,[H,b_p^\dagger]]\rangle .
$$
Then $\mathrm{av}\,a=\rho$, $n_0=a_0/V$, $0\le G\le\rho$, and
$$
 M_p=12G+(6-m)D-(6-e_p)z\ge0,\qquad
 \mathrm{av}\,\frac{w_p a_p^2(a_p+D)}{M_p+2T a_p}\le\tfrac34 G .\tag{1}
$$

Here is a verification of (1) following #6264, which credits Misaki for folding and D'Ambrosio for the Gibbs trace comparison. In the double commutator the on-site term is $12G+(6-m)D$ by $[b_x,b_x^\dagger]=1-2n_x$, and each nearest neighbor contributes $-z$. Positivity follows by spectral decomposition since Gibbs weights decrease with energy. For two copies the folded vectors at a site are $00, (10+01)/\sqrt2, i(10-01)/\sqrt2,11$ in occupation notation. The two operators $(b_1+b_2)/\sqrt2,(b_1-b_2)/(i\sqrt2)$ have unit positive entries along the two lowering paths from double occupancy to vacuum through the respective middle states. Their same-channel hoppings sum to the original doubled hopping. On all bonds of direction $i$, twist the two channels by phases $\pm\theta$ and use conjugate phases backwards. The number term is diagonal. In the exponential series after a scalar shift, entrywise absolute values are dominated by the untwisted positive matrix, hence the trace has nonpositive second derivative at zero. Its Duhamel inequality reads
$$
 \int_0^\beta\langle J(v)J\rangle_2\,dv\le4VG,\quad
 J=-2\sum_p\sin p_i(b_{p1}^\dagger b_{p2}+b_{p2}^\dagger b_{p1}).
$$
Time arguments mean conjugation by $e^{vH}$ in each copy. Number and translation symmetry give the integrand $8\sum_p\sin^2 p_i\,g_p(v)g_p(\beta-v)$ with $g_p(v)=\langle b_p^\dagger(v)b_p\rangle$. At fixed $p$, $g$ is log convex by its positive exponential sum. It has endpoints $a,a+D$. For $h(v)=g(\beta-v)$ put $d_-=-g'(0)$, $d_+=-h'(0)$. Then $d_-+d_+=M$ by trace cyclicity and $d_+\ge0$ by convexity. The nonnegative initial negative log slope of $gh$ is therefore at most $M/a$. By symmetry and log convexity, integration gives at least $2a^2(a+D)/(M+2Ta)$, using $(1-e^{-v})/v\ge1/(1+v)$. Summing the three directions gives (1). Work first at positive $T$ so $a>0$.

The elementary inequalities $z\ge1-4\rho$ and $G\le\rho$ give
$$
 0\le M_0\le(24+2m)\rho-m,\qquad
 M_p=M_0+e_pz\le(24+2m)\rho+e_p . \tag{2}
$$
For $m>0$ with $Vm\to\infty$, this implies $\rho V\to\infty$ without any entropy estimate.

## 2. Uniform energy control at a moving edge

Let $E=\mathrm{av}\,e_p a_p$. The Hamiltonian density has expectation $E-m\rho$. Comparing free energy with the vacuum gives $E\le m\rho+TS/V$ with $S$ the Gibbs entropy. Embed the site occupation space isometrically in ordinary boson Fock space, retaining occupancies zero and one. Each expectation of an ordinary $a^\dagger_x a_y$ in the embedded state equals its hard-core counterpart, including $x=y$, by compression. The embedded state has exactly the same entropy. Fourier transformation and entropy subadditivity, followed by the geometric-law entropy bound for each number expectation, give
$$
 S\le\sum_p g(a_p),\qquad g(v)=(1+v)\log(1+v)-v\log v .
$$
Fix any $c>0$ with $T\le t=c m^{2/3}$. At zero momentum use $g(a_0)\le1+\log(1+V\rho)$. At every other momentum use
$t g(v)\le e_pv/2-t\log(1-e^{-e_p/(2t)})$, by maximizing the difference. Hence
$$
 E\le2m\rho+\frac{2t}V[1+\log(1+V\rho)]
 +\frac{2t}V\sum_{p\ne0}-\log(1-e^{-e_p/(2t)}). \tag{3}
$$
The first two terms divided by $\rho m^{2/3}$ vanish. For the last sum divided by $V t^{3/2}$ the limit is $\zeta(5/2)/(2\pi)^{3/2}$. Indeed in the zone $[-\pi,\pi)^3$ put $p=\sqrt t\,q$. The new mesh tends to zero because $L\sqrt t\to\infty$. The summand converges to $-\log(1-e^{-|q|^2/2})$. Since $e_p\ge4|p|^2/\pi^2$, the tails are Gaussian and the origin costs at most $C(1+|\log|q||)$ locally. On the lattice a shell of radius between $j$ and $j+1$ mesh steps has $O((j+1)^2)$ points for $j\ge1$, so the omitted small ball of radius $b$ costs $O(b^3(1+|\log b|))$ uniformly as the mesh tends to zero. Expand the limiting logarithm and integrate the Gaussians. With (2),
$$
 \limsup E/(\rho m^{2/3})\le
 48\,\zeta(5/2)c^{5/2}/(2\pi)^{3/2}. \tag{4}
$$

In particular $E\to0$ implies $\rho\to0$. To see this, take any fixed connected chain of $j$ consecutive sites. The sum of bond forms $n_x+n_y-b_x^\dagger b_y-b_y^\dagger b_x$ there has expectation $(j-1)E/3$ and is positive. On a bond its kernel is spanned by the vacuum and symmetric singleton. A vector in the common kernel is invariant under adjacent swaps and has no adjacent double occupation, hence has at most one particle on the chain. Any limiting local density matrix is supported on that kernel. Thus $\limsup\rho\le1/j$ for every $j$, proving $D\to1$.

## 3. The occupation estimate

For $a>0$ let $\theta_p=(1-e_p/(a^2m^{2/3}))_+$. Then
$$
 \rho-n_0\le E/(a^2m^{2/3})+
 \mathrm{av}_{p\ne0}\,\theta_p a_p ,
$$
where the restricted average retains denominator $V$. Eventually $\theta$ vanishes at every other zero of $w$. By Cauchy–Schwarz and (1) the square of the second term is at most
$$
 \frac{3\rho}{4}\,\mathrm{av}_{p\ne0,\,\theta_p>0}
 \frac{\theta_p^2}{w_p}
 \max\left\{\frac{(24+2m)\rho+e_p}{D},2t\right\} .\tag{5}
$$
In fact $(M+2T v)/(D+v)$ is a convex combination of $M/D$ and $2T$. The additive term $(24+2m)\rho/D$ can be pulled out of the maximum at additive cost $O(\rho^2 m^{1/3})$ in (5), since the average of $1/w$ on this shrinking ball is $O(m^{1/3})$. Rescale $p=m^{1/3}q$. The remaining sum divided by $m$ tends to
$$
 \frac1{2\pi^2}\int_0^a (1-r^2/a^2)^2\max(r^2,2c)\,dr .
$$
Indeed $e_p/m^{2/3}$ and $w_p/m^{2/3}$ tend to $|q|^2$, the support stays bounded, and the singularity $C/|q|^2$ has uniformly small contribution $O(b)$ inside radius $b$ by the same shell count. This also justifies the preceding estimate for the average of $1/w$. Equations (2), (4) and (5) prove
$$
 \limsup\frac{\rho-n_0}{\rho}
 \le \frac{48\,\zeta(5/2)c^{5/2}}{(2\pi)^{3/2} a^2}
 +\sqrt{\frac9{\pi^2}\int_0^a (1-r^2/a^2)^2\max(r^2,2c)\,dr } .
$$
For $c=2/5,\ a=7/5$ the terms are less than $0.211084$ and $0.748890$. The supplied check uses rational enclosures with $\pi>3.14159$ and an integral tail after 100 terms of the zeta sum. If $T=o(m^{2/3})$, first send $c$ to zero at fixed $a$, then $a$ to zero. On the particle-rich side the possible change in the ratio is bounded by $1/(V\nu)\to0$. For zero temperature take the Gibbs limit at fixed finite volume in (2), (3) and the occupation estimate (5) whenever $D>0$, or approximate the trace on the ground space by positive temperatures with vanishing error relative to $m$. This proves both claims.

## 4. Sharpening the estimate using the actual minority filling

Here $\rho=\nu\to0$ and $V\rho\to\infty$ are assumed directly. After the same exchange of particles and holes, use $\mu=-u$ with $u\ge0$ arbitrary, so $m=6-u$ can have either sign. Equation (1) still holds, and its first identity gives
$$
 M_p\le24\rho+(u-6)_++e_p.
$$
In fact $12G\le12\rho$, $6(D-z)\le12\rho$, and $0\le D\le1$.

**Controlling energy and field together.** The grand canonical energy per site is $E+(u-6)\rho$. For $u\le6$ compare with the pure product of one-site vectors $\sqrt{1-\rho}\,|0\rangle+\sqrt\rho\,|1\rangle$. This state has hopping expectation $G_{\rm trial}=\rho(1-\rho)$, hence kinetic energy density $6\rho^2$ and the same field term. For $u>6$ compare with the vacuum. Together these give
$$
 E+(u-6)_+\rho\le 6\rho^2+TS/V.
$$
These are the product and vacuum comparisons also used by [Shmalo, (2.2)](https://zenodo.org/records/25616703/files/main.pdf#page=5). To retain a cost for both quantities set $h=\rho^{2/3}$, $t=ch$ for fixed $c>0$ with $0\le T\le t$. Use Section 2 with
$$
 t g(v)\le\tfrac35 e_pv-t\log(1-e^{-3e_p/(5t)})\qquad(p\ne0).
$$
Define $X=E/(\rho h)$ and $Y=(u-6)_+/h$. Dividing by $\rho h$ and using $L\sqrt h=(V\rho)^{1/3}\to\infty$ gives
$$
 \tfrac25 X+Y\le B(c)+o(1),\qquad
 B(c)=\frac{\zeta(5/2)c^{5/2}}{(12\pi/5)^{3/2}} . \tag{6}
$$
Indeed $6\rho/h\to0$ and the zero mode costs at most $c[1+\log(1+V\rho)]/(V\rho)\to0$. Under $p=\sqrt t\,q$ the Gaussian expansion now integrates $e^{-3j|q|^2/5}$ for $j\ge1$ with weight $1/j$ and measure $d^3q/(2\pi)^3$. The shell bounds of Section 2 apply at this mesh. In particular $X,Y$ stay bounded.

**Depletion.** Use the weight $(1-e_p/(a^2 h))_+$, with $0<a\le4$. As in (5), divide the estimate for $\rho-n_0$ by $\rho$. The kinetic contribution is $X/a^2$. In the remaining square root the maximum uses $(24\rho+Yh+e_p)/D$ and $2t$. Along a subsequence where $X,Y$ converge, write $x,y$ for their limits. Since $\rho/h\to0$ and $D\to1$, the substitution $p=\sqrt h\,q$ and the shell estimate from Section 3 bound the limiting depletion from above by
$$
 \frac{x}{a^2}+
 \sqrt{\frac3{8\pi^2}\int_0^a(1-r^2/a^2)^2\max\{r^2+y,2c\}\,dr}.
$$
Here $h^{3/2}=\rho$ cancels the density divisor. The contribution near $q=0$ is uniformly integrable because $Y$ is bounded. The estimates also apply to ground projections by first taking $T\downarrow0$ at fixed $L,u$ in the finite-dimensional inequalities, with $h,t$ fixed at their ground-state values and $V\rho>0$, $D>0$.

Call the square root at $y=0$ $S_a(c)$. Its radicand grows by at most $ay/(5\pi^2)$, using $\int_0^a(1-r^2/a^2)^2dr=8a/15$. Also $S_a(c)^2\ge a^3/(35\pi^2)$ by retaining $r^2$ in the maximum. By concavity the entire expression is at most
$$
 \frac{5 B(c)}{2a^2}+S_a(c)
 +y\left(\frac{\sqrt{35}}{10\pi\sqrt a}-\frac5{2a^2}\right)
 \le\frac{5 B(c)}{2a^2}+S_a(c), \tag{7}
$$
where (6) bounds $x$ and $35a^3<625\pi^2$ for the chosen range. This bound is independent of the subsequence.

The [rational check](check.py) bounds (7) strictly below $0.32,0.95,0.994$ at $(a,c)=(8/5,1),(39/10,10/3),(4,7/2)$ respectively. This proves the three entries of the table. For $T=o(h)$ first send $c\downarrow0$ at fixed $a$, then $a\downarrow0$ in (7). The occupation sum gives $n_0/\rho\le1$ on the minority-particle side. Conjugation changes this fraction by at most $1/(V\rho)$.

**Back to the field variable.** If $m\to0^+$, $Vm\to\infty$ and $T=O(m^{2/3})$, vacuum comparison gives $E\le m\rho+T\log 2\to0$. The chain kernel argument in Section 2 yields $\rho\to0$, and (2) ensures $V\rho\to\infty$. For $T\le b m^{2/3}$, (2) gives $T/\rho^{2/3}\le b(24+2m)^{2/3}$. Use the strict comparisons
$$
 (2/5)\,24^{2/3}<10/3,\qquad (21/50)\,24^{2/3}<7/2
$$
to obtain the advertised bounds for all such sequences. The little-$o$ conclusion follows by the same substitution.

## Reproduction and disclosure

Run `python -B check.py` with Python 3.10 or later. See the [output](check_output.txt) and [research record](log.md). The program certifies the constants in Sections 3 and 4 and checks the kernel argument on three sites. It does not locate the true critical temperature. Development, checks and writing used OpenAI Codex. The grades of earlier contributions do not apply to this note.
