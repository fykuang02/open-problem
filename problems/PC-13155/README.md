# Two particle bounds on the stress-drop time and an exact disordered-layer limit

[Singh, Ozawa and Berthier, Eq. (1) and Sec. V](https://arxiv.org/pdf/1912.06416) measure a stress-drop duration, with apparent size exponents near 1.72 in two dimensions and 0.96 in three. There are two different motions to consider. Initiating plastic rearrangements along a plane need not take as long as unloading material on either side of it. This distinction matters for interpreting localized failure such as that studied by [Ozawa et al.](https://arxiv.org/abs/2102.05846), and for comparing with propagation in [a discrete elastoplastic model](https://arxiv.org/pdf/2103.06782).

I derive finite-sample inequalities in the original overdamped dynamics. For a stress drop transmitted by bulk elastic unloading outside a bounded number of narrow slabs, the duration has a **quadratic lower bound** under a quantitative endpoint test. Sustained variation of traction across the sample gives a separate quadratic upper bound. I then compute the asymptotic coefficient for a disordered layer chain. Neither the endpoint nor traction conditions have been verified for the particle ensembles.

## Definitions

Let $A=L^{d-1}$, $V=AL$, $N=\rho V$. At fixed cell shape use the lifted trajectories of the pair-interacting particles with $\zeta\dot r_i=F_i=-\nabla_i U$. Write $t_1,t_2$ for the specified threshold times, at $0.99\sigma(0)$ and $1.01\sigma(\infty)$. Use the same endpoints throughout, on trajectories with $\tau=t_2-t_1>0$ and
$$
 \Delta=\sigma(t_1)-\sigma(t_2)>0,\qquad
 E=\frac{U(t_1)-U(t_2)}V=\frac{\zeta}{V}\int_{t_1}^{t_2}\sum_i |\dot r_i|^2\,dt>0 .
$$
Here $\sigma$ is the force virial with the sign for positive loading. Use the shear direction $x$ and gradient $y$. The argument works with fixed Lees–Edwards offset. There is no affine motion in this interval.

## Upper bound directly from pair forces

Let $T(a,t)$ be the signed plane traction at $y=a$. For each interacting pair use the actual interaction image. Count its oriented segment crossings of the plane modulo $L$, weighted by the signed $x$ force per area. Concretely, orient from $i$ to $j$ and count positive for increasing $y$, multiplying by the force on $i$ from $j$ (or reverse the overall sign according to the stress convention). Then
$$
 L^{-1}\int_0^L T(a,t)\,da=\sigma(t),\qquad
 \partial_a T=\pm A^{-1}\sum_i F_{ix}\delta_{y_i\bmod L}.
$$
These follow by integrating the oriented segment and differentiating its two endpoint jumps. They do not depend on which periodic copy represents a particle. Use essential oscillation $R(t)=\sup T-\inf T$, or use half the total variation of $T$ for a stronger test. Periodicity gives $2R\le A^{-1}\sum_i |F_{ix}|$. Thus Cauchy–Schwarz and the energy identity give
$$
 \boxed{\displaystyle \tau\,\overline{R^2}\ \le\ \zeta\rho E L^2/4},\qquad
 \overline{R^2}=\tau^{-1}\int_{t_1}^{t_2} R(t)^2\,dt . \tag{1}
$$
For instance if during a fraction $p>0$ of this interval some cut has traction at least $a>0$ below the instantaneous mean, then $\overline{R^2}\ge pa^2$. The cut may move. This is a sufficient condition to control time spent in near-equilibria, where a small traction variation could allow exceptionally long durations.

## Lower bound from endpoint data

Partition the material at $t_1$ by its $y$ coordinate into $K$ bins of width $h=L/K$, with $N_j\ge cN/K$ in each. Keep these labels fixed. Use periodic bin indices and let $u_j$ be the mean unwrapped $x$ displacement of bin $j$ from $t_1$ to $t_2$. Cauchy–Schwarz in time and over particles gives, with bin averages denoted by angle brackets,
$$
 \tau E\ \ge\ \zeta\rho c\,\langle u^2\rangle . \tag{2}
$$
Assign the endpoint virials to material bins, e.g. half to each endpoint of each bond and divide by $V/K$. Their differences $d_j$ satisfy $\langle d\rangle=\Delta$. No force balance at either time is presumed.

For the endpoint test specify positive transverse compliances $a_j$, preferably from independent small-deformation measurements. Define
$$
 s_j=a_j d_j,\quad D=\langle s\rangle,\quad S^2=\langle s^2\rangle .
$$
A constant choice gives $D=a\Delta$. Identify candidate yielding zones as a nonempty set $B$ of bin indices, a union of $m$ intervals on the cycle. They can include buffers. Outside them measure the local residual
$$
 \eta=\frac1K\sum_{j\notin B}\left|s_j-\frac{u_j-u_{j+1}}{h}\right|.
$$
Small $\eta$ models a bulk elastic response at this resolution. It can fail, e.g. if nonaffinity persists on the bin scale. This is a measurable hypothesis on local differences, without prescribing the size of $u$ or the slip inside $B$.

For every positive integer $r$ put $f=(|B|+2mr)/K$. Then
$$
 \boxed{\displaystyle
 \tau E\ \ge\ \frac{\zeta\rho c h^2 Kr}{2m}
                [D-\eta-S\sqrt f]_+^2 .} \tag{3}
$$

Indeed take $w_j=\min(1,\mathrm{dist}(j,B)/r)$ in cyclic bin distance. The support of $1-w$ occupies fraction at most $f$. At most $2mr$ edges have a nonconstant weight and each step is at most $1/r$. Then
$$
 D-S\sqrt f-\eta
 \le h^{-1}\langle w_j(u_j-u_{j+1})\rangle
 =h^{-1}\langle (w_j-w_{j-1})u_j\rangle
 \le h^{-1}\sqrt{2m/(Kr)}\sqrt{\langle u^2\rangle}.
$$
Apply (2). A large local stress release in an exceptional narrow zone cannot be silently discarded, since it enters $S$.

### Implications for finite-size fits

Assume fixed positive $\rho,\zeta$, $E,S$ bounded above, $c,D-\eta$ bounded below by positive constants, $|B|/K\to0$ and $m=o(K)$. Take $r=\lfloor \epsilon K/m\rfloor$ with sufficiently small fixed $\epsilon$. Then (3) gives $\tau\ge c_1 (L/m)^2$ in **either dimension**. In particular:

* If these conditions with uniform bounds and $m=O(1)$ hold on a fraction bounded below of all events, then $\mathbb E\tau=\Omega(L^2)$. If also $\sup_L\mathbb E[E/\overline{R^2}]<\infty$, (1) implies $\mathbb E\tau=\Theta(L^2)$.
* If instead $\mathbb E\tau=O(L^\beta)$ for $\beta<2$, then the probability of passing the uniform lower-bound tests with $m\le M$ is at most $C M^2 L^{\beta-2}$ (use fixed small upper bounds on $|B|/K$ and $m/K$ to control rounding of $r$). In the illustrative fits above, a nonvanishing passing fraction needs $M$ at least of order $L^{0.14}$ and $L^{0.52}$ respectively. Even a single observed final band can fail the test if much of the stress drop occurs by distributed plastic relaxation.

These are implication tests on the threshold interval itself. Identifying a front in accumulated deformation over a longer interval does not establish their hypotheses.

## Exact coefficient for a one-dimensional disordered layer chain

Here is a solvable fixed-strain example with continuous drag and a single released interface. Take $L$ layers at unit spacing and translation coordinates $u_i$ with drag $\zeta$ per layer per area, indices modulo $L$. Set $u_i(0)=0$. Upon release of the interface between $L$ and 1 the energy per area, up to constants, is
$$
 \sum_{i=1}^{L-1}\frac{G_i}{2}
   \left(u_{i+1}-u_i+\frac{R_0+P}{G_i}\right)^2
   +R_0(u_1-u_L)
$$
with $P,R_0>0$. The interface carries constant residual traction $R_0$, and the sum of the layer displacement differences is fixed at zero. This model assumes instantaneous weakening at one plane and isolates bulk unloading. The other bond tractions are $R_0+P v_i$, so
$$
 \zeta\dot v_i=G_i(v_{i-1}-2v_i+v_{i+1}),\quad
 v_0=v_L=0,\quad v_i(0)=1,\qquad
 \sigma(t)=R_0+\frac P L\sum_{i=1}^{L-1}v_i(t).
$$
Suppose the mean compliance measure satisfies
$$
 L^{-1}\sum_{i=1}^{L-1}G_i^{-1}\delta_{i/L}\ \Longrightarrow\ a\,dx,\qquad 0<a<\infty .
$$
This permits nonperiodic moduli without uniform ellipticity. For $b=R_0/P$ with $0<b<49$, define the decreasing function
$$
 F(s)=\frac8{\pi^2}\sum_{n\text{ odd},\,n>0} n^{-2}e^{-\pi^2 n^2 s} .
$$
The duration obeys
$$
 \frac{\tau}{\zeta a L^2}\ \longrightarrow\
 F^{-1}(0.01b)-F^{-1}(0.99-0.01b)>0 . \tag{4}
$$

**Proof.** In time units $\zeta L^2$, $v_i$ is the survival probability for a walk with generator $L^2 G_i\Delta_{\rm disc}$ killed at $0,L$, where $\Delta_{\rm disc}$ is the unscaled second difference. Average over a uniform start on $0,\ldots,L-1$, with immediate killing at 0. The inverse negative generator in the interior acts as
$$
 B_L f(x)=L^{-1}\sum_{j=1}^{L-1}
 g(x,j/L)G_j^{-1}f(j/L),\qquad g(x,y)=\min(x,y)-xy .
$$
This follows by taking two differences of the piecewise linear kernel. The $n$th lifetime moment for $n\ge1$ is $n! B_L^n1$ by integrating the survival semigroup. The operator norms in supremum norm are uniformly bounded by one quarter of the mass of the compliance measures. For every continuous $f$, $B_L f$ converges uniformly to $B f=a\int g(\cdot,y) f(y)\,dy$, by weak convergence and uniform Lipschitz bounds in $x$. Hence the uniform-start moments converge to $n!\int_0^1 B^n1\,dx$. Uniform exponential moment bounds near zero follow from the same operator norms and ensure uniqueness and convergence in distribution. The sine eigenfunctions of $B$ have eigenvalues $a/(n\pi)^2$, and squared overlaps with the constant function $8/(n\pi)^2$ for odd $n$, zero for even $n$. The limiting moments therefore give the mixture of exponential lifetimes with survival $F(s/a)$. Continuity and strict decrease imply convergence of the two positive threshold times. The initial excess is $P(1-1/L)$ so the first target in excess units tends to $0.99-0.01b$. This proves (4).

For example, at $b=1$ the dimensionless limiting duration is approximately 0.44524346. The accompanying program compares this with lengths 32 through 256 for uniform and alternating compliance, checking both inequalities with the seam as the exceptional bin and each remaining layer assigned its outgoing bond stress.

For random moduli with almost sure measure convergence and uniformly bounded expected powers of order $1+\epsilon$ of total compliance mass, (4) also holds in mean. The upper crossing time divided by $\zeta L^2$ is bounded by the mean walk lifetime divided by $0.01 b$, hence by a constant times the mass. Repeating an identical length-$\ell$ segment with residual seams at both ends $m=L/\ell$ times gives the same formula with $L$ replaced by $\ell$ as $\ell\to\infty$. This realizes the separation scale in (3).

The layer model does not generate an instability or select its location. The original asymptotic exponent in either particle ensemble still requires controlling the endpoint residual, unloading geometry and potentially long pauses.

## Research record

[PC-13155](https://openrsi.foundation/openrsi-physics/commons/p/PC-013155/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. Computes the limiting duration for equal residual and excess stresses. NumPy diagonalization checks finite uniform and alternating layers and both bounds. Uniform samples are also compared with the discrete sine formula. No particle simulation is used.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
