# H18 · A certified attractive eigenvalue of the second-order singlet kernel

This elementary four-arc test gives explicit bounds for a broad range
of temperatures and bubble parameters. For the full spectral comparison
at the free zero-temperature density see [SPECTRUM.md](SPECTRUM.md).
The interacting positive-temperature result is in [VERTEX.md](VERTEX.md).

## 1. Statement and scope

Take $\epsilon(k)=-2(\cos k_1+\cos k_2)$ on the momentum torus, in units $t=1$. Let
$$
 -0.25\le\mu\le-0.224,\qquad 0\le T\le10^{-4},\qquad
 F_\mu=\{k:\epsilon(k)=\mu\},\qquad
 d\sigma(k)=\frac{d\ell(k)}{(2\pi)^2|\nabla\epsilon(k)|}.
$$
Here $d\ell$ is arc length. The level set is regular and compact. With $f_T(x)=1/(1+\exp(x/T))$, use the **one-spin** static Lindhard function
$$
 \chi_{\mu,T}(q)=\int_{\mathbb T^2}
 \frac{f_T(\epsilon(p)-\mu)-f_T(\epsilon(p+q)-\mu)}
 {\epsilon(p+q)-\epsilon(p)}\,\frac{d^2p}{(2\pi)^2}.
 \tag{1}
$$
Use the continuous divided difference at equal energies for $T>0$ and the limit from positive temperature at $T=0$. On $L^2(F_\mu,d\sigma)$ define the integral operator
$$
 (K_{\mu,T}g)(k)=\int_{F_\mu}\chi_{\mu,T}(k+k')g(k')\,d\sigma(k').
$$
Its real kernel is symmetric. It commutes with the symmetries of the square. The $B_{1g}$ space consists of functions even under both coordinate reflections and odd under coordinate interchange.

**Theorem.** The restriction of $K_{\mu,T}$ to $B_{1g}$ has an eigenvalue strictly below $-0.00103$. The same bound holds with $k-k'$ in the integrand, since $g(-k')=g(k')$. The interval of $\mu$ includes the chemical potential at free density $7/8$ for every indicated $T$. For the repulsive Hubbard model, it even contains any supporting chemical potential at density $7/8$ when $0\le U\le3\cdot 10^{-6}$, as shown in Section 6.

In particular, adding an arbitrary constant kernel and multiplying the second-order kernel by $U^2$ gives a $B_{1g}$ eigenvalue below $-0.00103\,U^2$ for $U>0$. The constant vanishes on this space. At $T=0$ this is exactly the singlet eigenproblem in [Raghu, Kivelson and Scalapino, equations (5)–(8)](https://arxiv.org/pdf/1002.0591), abbreviated RKS. Indeed their $\rho=\int d\sigma=S_F/((2\pi)^2\bar v_F)$ and conjugating to normalized arc length $d\ell/S_F$ multiplies the wave function by $\sqrt{\rho\bar v_F/v_F}$. This gives both velocity weights in their equation (7).

The estimate concerns the explicit second-order operator. The positive-temperature variant uses the same **bare** level set and the finite-temperature divided difference. Evaluating it at an interacting chemical potential still uses the bare band. The result does not estimate the full interacting vertex, prove dominance over other channels or deduce a transition or a nonzero pair density. The sign predicted numerically by RKS is prior work. [H18 #8618](https://github.com/OpenRSI-Foundation/physics-commons/issues/8618) discusses the same chemical-potential interval and lists attraction in the $d$-wave channel among its limitations in [the proof, line 150](https://github.com/wwwbxy123/physics-commons-solutions/blob/fe05cb3e5e9aac02395822e240a893d48a3917d5/pc-4354-h18-v6/PROOF.md#L150). No renormalization-group result is assumed here.

## 2. Exact density representation

Put $w_T(x)=-f'_T(x)$ for $T>0$. It is nonnegative and even, has integral one, and is bounded by $e^{-|x|/T}/T$. By the fundamental theorem of calculus, (1) averages $w_T((1-t)\epsilon(p)+t\epsilon(p+q)-\mu)$ over $0\le t\le1$ and uniform $p$. After translating each component of $p$ and using $u=|1-2t|$, the interpolating dispersion has law
$$
 -2(a\cos p_1+b\cos p_2),\qquad
 a^2=A+(1-A)u^2,\quad b^2=B+(1-B)u^2,
 \quad A=\cos^2(q_1/2),\quad B=\cos^2(q_2/2).
 \tag{2}
$$
Here $u$ is uniform on $[0,1]$. With $\nu_{a,b}(E)$ the probability density in (2), define
$$
 X_q(E)=\int_0^1\nu_{a,b}(E)\,du,\qquad
 \chi_{\mu,T}(q)=\int_{\mathbb R}w_T(E-\mu)X_q(E)\,dE,\qquad
 \int_{\mathbb R}X_q(E)\,dE=1 .
 \tag{3}
$$
It suffices to use $u>0$, so $a,b>0$. All exchanges here involve nonnegative integrands.

Let $s=|E|/2$, $D=(a+b)^2-s^2$, $M=\max(4ab,D)$ and $H=|s^2-(a-b)^2|=|4ab-D|$. For $D<0$ the density is zero. For $D>0$ it is
$$
 \nu_{a,b}(E)=\frac{\mathcal F(\sqrt M,\sqrt H)}{\pi^2},
 \qquad
 \mathcal F(c,d)=\int_0^{\pi/2}\frac{d\theta}
 {\sqrt{c^2\cos^2\theta+d^2\sin^2\theta}} .
 \tag{4}
$$
At $H=0$ the integral is infinite, and at band edges density values can be set by limits from within the band. To verify (4), convolve the two arcsine densities. The four roots are $-a,a,s-b,s+b$. With $r_1<r_2<r_3<r_4$ in sorted order the integral is $1/(2\pi^2)$ times
$$
 \int_{r_2}^{r_3}\frac{dx}{\sqrt{(x-r_1)(x-r_2)(r_3-x)(r_4-x)}} .
$$
The substitution $\sin^2\theta=(r_3-r_1)(x-r_2)/((r_3-r_2)(x-r_1))$ gives twice $\mathcal F$ with squared arguments $(r_3-r_1)(r_4-r_2)$ and $(r_2-r_1)(r_4-r_3)$. In either ordering of the two overlapping intervals these products equal $M,H$, respectively. Coincident roots follow by limits.

For $0<z\le1$ the elementary enclosure
$$
 \log(4/z)-z/2 \le \mathcal F(1,z)\le\log(4/z)+z/2
 \tag{5}
$$
follows by setting $x=\tan\theta$. Split the integral at $1/\sqrt z$ and in the second part substitute $x\mapsto1/(zx)$. The result is twice the integral up to $1/\sqrt z$ of $1/\sqrt{(1+x^2)(1+z^2x^2)}$. Dropping the second factor gives $2\operatorname{arsinh}(1/\sqrt z)$ between $\log(4/z)$ and $\log(4/z)+z/2$. The error from dropping it is bounded by $z^2\int_0^{1/\sqrt z} x^2/\sqrt{1+x^2}\,dx\le z/2$.

### Continuity and the zero-temperature convention

We give details since the singularity at an axial transfer cannot be controlled by a pointwise maximum of the density. For $0.111\le s\le0.126$, the integral defining $X_q(E)$ is jointly continuous in $(q,E)$ on this range. To see this let $\delta=|a-b|$. As a function of $u^2$, $\delta$ is nonincreasing and its downward slope is at least $|A-B|/2$. For example, if $A\le B$, then $a\le b$ and $(1-A)/(2a)-(1-B)/(2b)\ge(B-A)/2$. For $|A-B|<s^2/4$, $\delta\le\sqrt{|A-B|}<s/2$ and $H\ge3s^2/4$. Otherwise, choosing $v$ at $\delta(v)=s$ if possible and $v=0$ if there is no crossing, we obtain
$$
 H\ \ge\ s\frac{|A-B|}{2}|u^2-v^2|\ \ge\ \frac{s^3}{8}|u-v|^2.
$$
When $D>0$, $\max(a,b)>s/2$ and $\min(a,b)\ge u$, giving $2su\le M\le4$. By (4)–(5) a uniform majorant for each parameter choice is $C u^{-1/2}(1+|\log|u-v||)$. The $L^{6/5}$ norms are bounded uniformly in $v$ by Hölder with exponents $3/2$ and $6$ on the two factors. Hence there is uniform integrability. Along converging parameters the integrands converge pointwise except at $u=0$ or a root of $D=0$ or $H=0$ at the limit. The latter sets are finite by the monotonicity in (2) and the preceding slope bound. Uniform integrability now gives continuity. The convolution in (3) converges to $X_q(\mu)$ uniformly in $q$ as $T\downarrow0$, by this continuity on a compact neighborhood of $\mu$ and the unit mass in (3) controlling distant energies. Thus $\chi_{\mu,0}(q)=X_q(\mu)$. In particular the kernel is continuous and the operator compact for $T=0$. For $T>0$ this follows directly from (1).


## 3. Four arcs and the two same-axis estimates

Let $r=-\mu/2\in[0.112,0.125]$, $d=0.144$ radians and
$$
 \gamma(y)=\arccos(\cos y-r),\qquad
 P_\pm=\{(\pm(\pi-\gamma(y)),y): |y|\le d\}.
$$
The two other arcs $R_\pm$ exchange the two coordinates of $P_\pm$. All four are disjoint subsets of $F_\mu$ with identical mass $m$. The elementary bounds used below are
$$
 \cos d>0.989,\quad 0.477<\gamma(y)<0.528,\quad
 \sin\gamma(y)<0.505,\qquad
 m=\int_{-d}^d\frac{dy}{8\pi^2\sin\gamma(y)}
 >\frac{d}{4\pi^2\cdot0.505}.
 \tag{6}
$$
We first bound $X_q(E)$ for **all** $0.111\le s=|E|/2\le0.126$, retaining (6) at the original $\mu$. For each transfer use $A,B,a,b,M,H$ from (2)–(4). In particular $\sqrt M\le2$. Write $D_0=0.989$, $A_0=0.864$, $s_-=0.111$, $s_+=0.126$.

**Opposite arcs on one axis.** For $q=k+k'$ with $k\in P_+$ and $k'\in P_-$, both components have absolute value at most $2d$. Thus $a,b\ge D_0$, $\sqrt M\ge2D_0$, and
$$
 s_-^2-(1-D_0)^2\le H\le s_+^2.
$$
Using (5) with $z=\sqrt{H/M}$ gives
$$
 X_q(E)\le
 \frac{\log(8/\sqrt{s_-^2-(1-D_0)^2})+s_+/(4D_0)}{2\pi^2D_0}
 <0.2212 .
 \tag{7}
$$

**One arc taken twice.** For $k,k'\in P_+$ or $k,k'\in P_-$,
$$
 \sqrt A=\cos((\gamma(y)+\gamma(y'))/2)\in[A_0,0.888],\qquad
 \sqrt B\ge D_0.
$$
Hence $\sqrt M\ge 2\sqrt{A_0D_0}>2\cdot0.924$. The downward slope of $\delta=b-a$ in $u^2$ is at least $(D_0^2-0.888^2)/2>0.094$. With $v$ as in Section 2,
$$
 s_-\cdot0.094\,|u^2-v^2|\le H\le \max(s_+,1-A_0)^2.
$$
The integral of the logarithm at any possible crossing is controlled exactly,
$$
 -\int_0^1\log|u^2-v^2|\,du
 =2-(1-v)\log(1-v)-(1+v)\log(1+v)\le2.
$$
Here $0\log0=0$ and the inequality follows from convexity. Thus (5) implies
$$
 X_q(E)\le
 \frac{\log(8/\sqrt{s_-\cdot0.094})+1+
  \max(s_+,1-A_0)/(4\cdot0.924)}{2\pi^2\cdot0.924}
 <0.2960 .
 \tag{8}
$$
Coordinate symmetry gives the same bounds on the $R$ arcs.

## 4. Cross-axis estimate

For $k\in P_\pm$ and $k'\in R_\pm$ with either choice of signs, both $\sqrt A$ and $\sqrt B$ are between $\sin((0.477-d)/2)>0.165$ and $\sin((0.528+d)/2)<0.330$. Therefore $a+b>s$, $|a-b|\le0.165$ by monotonicity, and
$$
 \sqrt M\le c(u):=2\sqrt{0.330^2(1-u^2)+u^2},\qquad
 H\le\max(s_+^2,0.165^2-s_-^2)=s_+^2.
$$
The integral $\mathcal F$ is decreasing in each argument. Consequently
$$
 X_q(E)\ge\frac{1}{512\pi^2}\sum_{j=1}^{512}
 \mathcal F(c(j/512),s_+)
 \ \ge\ \frac{10562289827}{32000000000}>0.3300 .
 \tag{9}
$$
This is a right-endpoint sum of a decreasing lower bound. For an exact check use the identity
$$
 \mathcal F(c,d')=\int_0^\infty
 \frac{dt}{\sqrt{(t^2+c^2)(t^2+d'^2)}}
 =\mathcal F\left((c+d')/2,\sqrt{cd'}\right).
$$
The first equality follows from $t=c\tan\theta$. For the second use $x=t-cd'/t$, obtaining the integral on the whole line with arguments $c+d'$ and $2\sqrt{cd'}$, then use evenness and homogeneity. Iterate four times with upper rounding in square roots and use $\mathcal F(C,D)\ge\pi/(2\max(C,D))$.

## 5. Finite temperature and the Rayleigh quotient

For $0<T\le10^{-4}$ and $|E-\mu|\le0.002$, (7)–(9) apply. The contribution to (3) from its complement is at most
$$
 e^{-0.002/T}/T\le10^4e^{-20}<0.000021
$$
by the unit mass of $X_q$, and the omitted mass of $w_T$ is at most $2e^{-20}<0.000021$. Thus the two upper bounds increase by at most $\eta=0.000021$ and the lower bound decreases by at most $\eta$. These relaxed bounds are valid also at zero temperature.

Take $g=1$ on $P_+\cup P_-$, $g=-1$ on $R_+\cup R_-$ and zero elsewhere. This is in $B_{1g}$ and $\|g\|^2=4m$. In the numerator there are four ordered pairs of identical arcs, four ordered pairs of opposite arcs on one axis and eight ordered pairs on different axes. By (6)–(9),
$$
 \frac{\langle g,K_{\mu,T}g\rangle}{\|g\|^2}
 \le m(0.2960+0.2212-2\cdot0.3300+4\eta)
 <-0.00103.
 \tag{10}
$$
Compact self-adjointness gives a negative eigenvalue on $B_{1g}$ with the stated bound. The trial function is a symmetry-adapted patch function. This does not identify the eigenfunction with the single harmonic $\cos k_1-\cos k_2$.

## 6. Density and coupling window

This section is self-contained. [PRESSURE.md](PRESSURE.md) further
extends the interacting chemical-potential window to $U\le0.006$.

Write $n_{0,T}(\mu)$ for the free density including both spins. Particle-hole symmetry, (4) and (5) give
$$
 1-n_{0,0}(-2s)=4\int_0^s \nu_{1,1}(-2v)\,dv
 \ \in\ \frac{2s}{\pi^2}
 \left[1+\log(8/s)-s/8,\ 1+\log(8/s)+s/8\right]
$$
for $0<s<2$, since $\sqrt{H/M}=v/2$. In particular
$$
 1-n_{0,0}(-0.226)<0.121,\qquad
 1-n_{0,0}(-0.248)>0.129 .
$$
For $0<T\le10^{-4}$, the inequality $f_T(x)\le e^{-x/T}$ for $x>0$ and its reflected version imply
$$
 n_{0,T}(-0.225)\ge n_{0,0}(-0.226)-2e^{-10},\qquad
 n_{0,T}(-0.249)\le n_{0,0}(-0.248)+2e^{-10}.
$$
These hold at $T=0$ too, with $2e^{-10}<0.0001$.

Let $p_U(\mu)$ be the thermodynamic grand pressure per site at this $T$ for the ordinary onsite repulsion $U n_\uparrow n_\downarrow$. At zero temperature use minus the minimum grand energy per site. The pressure exists by the standard tiling comparison. In detail, cut an open square of side $M$ into squares of side $\ell\mid M$, deleting at most $2M^2/\ell$ bonds of operator norm at most two. The Gibbs variational principle bounds the pressure change per site by $4/\ell$, including the variational minimum at $T=0$. The disconnected pressure factors by additivity since the regional Hamiltonians are even. Common multiples give convergence and the change for periodic boundaries tends to zero. From $0\le U\sum_x n_{x\uparrow}n_{x\downarrow}\le UV$ one gets $p_0-U\le p_U\le p_0$. The free pressure is differentiable with derivative $n_{0,T}$ near this interval, by integration of the Fermi function, or at zero temperature by continuity of the free integrated density.

For any $n\in\partial p_U(\mu)$, convexity and the two difference quotients of step $h=0.001$ imply
$$
 n_{0,T}(\mu-h)-U/h\le n\le n_{0,T}(\mu+h)+U/h.
$$
At $U\le3\cdot10^{-6}$ the upper bound at $\mu=-0.25$ is strictly below $7/8$ and the lower bound at $\mu=-0.224$ is strictly above $7/8$. Convexity therefore yields at least one supporting chemical potential with $7/8\in\partial p_U(\mu)$, and every such potential lies strictly inside the claimed interval. This does not require differentiability of $p_U$. The pressure comparison only locates a parameter of the bare kernel.

## 7. Reproduction

The [integer and rational checker](verify_h18.py) uses the Python 3.10+ standard library.

~~~text
python -I -B -S verify_h18.py
~~~

The code brackets $\pi$ with Machin's formula and alternating series. The rational tangent calculation doubles the angle twice within the positive first quadrant and verifies the final tangent of one after subtraction. The trigonometric bounds are alternating Taylor bounds at positive arguments below one. All exponential lower bounds use positive partial sums, and the one upper bound uses the geometric tail majorant from term 25. Square roots in (9) are rounded upward at scale $10^9$ and each final summand is rounded down to that scale. The code checks the scalar comparisons, while the reduction, compactness and variational argument require mathematical review.
