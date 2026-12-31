# Entropy from grazing returns to one line in a rotating trap

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-2563](https://openrsi.foundation/openrsi-physics/commons/p/PC-002563/). Related threads include [#7269](https://github.com/OpenRSI-Foundation/physics-commons/issues/7269) · [#10879](https://github.com/OpenRSI-Foundation/physics-commons/issues/10879).

One straight line, split into two rays with direction labels, suffices for a **sharp positive lower bound** in a family of planar underdamped diffusions. Its three inputs are a signed flux, a total flux and the initial slope of the cumulative next-return rate. Sharpness here refers to these three numbers. More tags on the same line give **exact recovery** for radial polynomials of bounded degree. All observations are successive-pair frequencies with ideal time resolution.

The [two-gap and ring result in #7269](https://github.com/DTitovAI/physics-commons-research/blob/3b91aa9688cdbcc529ad5ad1507eec233e34aae2/pc-2563-crossing-tails/proof.md) uses fast flights across nonzero distances. [Grid recovery in #10879](https://github.com/bochencs/pc2563-underdamped-langevin-waiting-time-entropy-bounds/blob/4c3bcab50223819c08b4939556219a31edc66975/GRID.md) covers much more general periodic forces using increasingly fine position grids. Here the positions are unbounded, the force has rotational symmetry and the calibration comes from very slow normal velocities at one fixed line. No Markov property of the observed event labels is used.

## Model and full rate

In the plane write $J(x,y)=(-y,x)$ and $s=|X|^2$. Use unit mass and Boltzmann constant. Suppose

$$
 dX=V\,dt,\qquad dV=(-\nabla U(X)+\gamma\Omega JX-\gamma V)\,dt+\sigma\,dW,\qquad \sigma^2=2\gamma T .
$$

The two components of $W$ are independent standard Brownian motions. All parameters $\gamma,T>0$, $\Omega\in\mathbb R$ and coefficients of $U(X)=P(s)$ are unknown. Assume $P$ polynomial of arbitrary finite degree and $D(s)=P(s)-\Omega^2s/2\to+\infty$. Use the stationary law with density

$$
 F(X,V)=\frac{g(s)}{\pi}\prod_{i=1}^2\varphi_T(V_i-\Omega(JX)_i),
 \qquad g(s)=e^{-D(s)/T}/\int_0^\infty e^{-D(z)/T}dz ,
$$

where $\varphi_T$ is scalar centered Gaussian density of variance $T$. The conservative flow preserves volume, ordinary energy and angular momentum. Thus it preserves this law, whose exponent is minus the energy less $\Omega$ times angular momentum, divided by $T$. The remaining velocity dynamics preserve the displayed conditional Gaussian.

In detail, set $L=1+D(s)-\min_{z\ge0}D(z)+|V-\Omega JX|^2/2$. It controls $1+|X|^2+|V|^2$ up to a constant. Its drift is $-\gamma |V-\Omega JX|^2+2\gamma T$ and its martingale bracket rate is at most $2\sigma^2 L$. This gives nonexplosion by stopping and taking expectations. For $p\ge2$, stopping and bounding the martingale maximum in $L^p$ by the Burkholder–Davis–Gundy inequality gives

$$
 \mathbb E_{X,V}\sup_{0\le u\le1} L_u^p\le C_p L_0^p ,
$$

since the bracket term is bounded in expectation after raising to $p/2$ by a constant times the expected stopped maximum of $L^{p/2}$, absorbable by Young's inequality. The density above solves the stationary forward equation and defines an invariant probability by nonexplosion and localization (equivalently, the process killed on each bounded smooth domain has time marginals dominated by this density started restricted to the domain, by the forward comparison principle, then take exhaustion).

Under velocity reversal the stationary path log ratio up to time $t$ is the endpoint log-density ratio $\log[F(X_0,V_0)/F(X_t,-V_t)]$ plus

$$
 T^{-1}\left(\int_0^t[-\nabla U(X)+\gamma\Omega JX]\cdot dX-\Delta(|V|^2/2)\right).
$$

For instance, relative to free Brownian velocity with Lebesgue initial measure, which is invariant under path reversal with velocity flip, the midpoint drift action is $\int b\circ dV/\sigma^2-\int |b|^2dt/(2\sigma^2)-\int\mathrm{div}_V b\,dt/2$ with $b=f(X)-\gamma V$. Subtract the reversed action with $b=f(X)+\gamma V$ evaluated on the forward path (the original divergence is the same at reversed states). The velocity increment is unchanged by the two sign changes. This gives the formula, first on bounded path sets by drift truncation, then by exhaustion. The endpoint terms have bounded mean. Conditioning on position now gives the full rate

$$
 \Sigma=\gamma\Omega^2\,\mathbb E_g[s]/T.
$$

## Observable intensities

Record all crossings of $X_1=0$ with sign of $V_1$ and tag for the upper or lower ray (possibly subdivided further). Reversal flips only the sign. Let $\lambda_I=\sum_K\int\nu_{I\to K}(dt)$, $\lambda=\sum_I\lambda_I$. A stationary point process of finite intensity has zero intensity of last events by translation invariance. Thus these row sums count the crossings. For the upper ray sum signed row differences, including subdivisions, to get

$$
 j=\int_0^\infty (-\Omega y)g(y^2)\,dy/\pi=-\Omega/(2\pi).
$$

The formula uses the **flux** $|v|F(0,y;v,w)\,dy\,dv\,dw$ with $v=V_1,w=V_2,y=X_2$. In particular a velocity conditional on being at the line without flux weighting would give the wrong result.

To verify the flux, $V_1$ has a Hölder-$1/4$ norm on a unit interval with finite moments by the preceding estimate, polynomial drift and Brownian regularity. A tangency on the event that this norm is at most $M$ forces $X_1$ at a grid point of mesh $\delta$ to be within $M\delta^{5/4}$ of zero. Its stationary density is bounded, so the union bound goes to zero and then $M$ can increase. Zeros are therefore simple and locally finite. Apply one-dimensional coarea over levels near zero with bounded continuous phase marks vanishing at speeds $|v|\le\epsilon$. Rolle's theorem bounds the number of retained crossings of any level by one plus the fourth power of the Hölder seminorm divided by $\epsilon^4$. At level zero there are a.s. no endpoint hits or tangencies. The crossing sums are continuous there by local inversion and compactness. Passing to the level-zero limit under the expectation proves the flux formula for such marks. Remove the cutoff and extend by measure uniqueness. In particular bin boundaries have intensity zero. The strong Markov property at the successive crossings permits conditioning the next-return law on the crossing state. These times can be taken successively as first hits after departure, by using positive delays tending to zero after each simple zero.

## The short-return constant

Define $p_0=\int F(0,y;0,w)\,dy\,dw$ and

$$
 H(t)=\sum_{I\ {\rm positive},K}\nu_{I\to K}((0,t]),\qquad
 h_0=\lim_{t\downarrow0}H(t)/t.
$$

I claim $h_0=(37/192)\gamma T p_0$. Write $\tau$ for the next return. Flux and $v=\sigma\sqrt{t}\,u$ give

$$
 H(t)/t=\sigma^2\int_{u>0} u F(0,y;\sigma\sqrt{t}\,u,w)
 \Pr_{0,y;\sigma\sqrt{t}\,u,w}(\tau\le t)\,du\,dy\,dw .
$$

At scaled time $tr$ divide $X_1(tr)$ by $\sigma t^{3/2}r$. For $0<r\le1$ this yields $u+r^{-1}\int_0^r B_a\,da$ for a standard Brownian motion plus an error bounded uniformly by $\sqrt t\sup_{a\le t}|b_a|/(2\sigma)$, vanishing in probability at fixed $u,y,w$. Both averages extend to $r=0$. Strict negativity anywhere implies return, while strict positivity throughout excludes it. The supremum of the negative Brownian average has at most countably many atoms. Thus for a.e. $u$ the probability tends by scaling to $\Pr(u^2\tau_1\le1)$, with $\tau_1$ the first positive zero of $r+\int_0^r B_a\,da$.

For domination, return requires $u\le\sup|B|+\sqrt t\sup|b|/(2\sigma)$. The fourth moment of this right hand side is bounded for $t\le1$ by a polynomial in the absolute initial coordinates. After multiplying by $F$ and maximizing over $v$, Gaussian decay absorbs its powers at cost polynomial in $|y|$. Thus an integrable envelope is $C u\min(1,u^{-4})(1+|w|+|y|)^k g(y^2)\varphi_T(w)$. Integration in $u$ yields $h_0=\gamma T p_0\,\mathbb E[1/\tau_1]$.

Use McKean's joint law as stated in [Eq. (2.4), arXiv:2109.05582](https://arxiv.org/pdf/2109.05582#page=10), reversing signs. The density at time $\tau$ and return speed $z>0$ is

$$
 \frac{\sqrt3 z}{\pi\tau^2}e^{-A/\tau}\operatorname{erf}(\sqrt{B/\tau}),\qquad
 A=2(z^2-z+1),\quad B=6z .
$$

For $x=1/\tau$, the integral of $e^{-Ax}\operatorname{erf}(\sqrt{Bx})$ on the positive half-line is $\sqrt{B/(A+B)}/A$ by parts. Apply $-\partial_A$ at fixed $B$ and put $z=r^2$. Then $\pi\,\mathbb E[1/\tau_1]$ is the integral on the positive half-line of

$$
 \frac{6r^4}{C}\left(\frac1{4Q^2}+\frac1{8QC^2}\right)
 =\frac{\sqrt3 r}{24}(Q_-^{-2}-Q_+^{-2})
 -\frac{Q_-^{-1}+Q_+^{-1}}{24}
 +\frac1{12C}-\frac1{4C^2}+\frac1{4C^3},
$$

where $C=1+r^2$, $Q_\pm=C\pm\sqrt3r$, $Q=Q_-Q_+$. The paired terms use whole-line integrals of $r/Q_-^2$ and $1/Q_-$, respectively $2\sqrt3\pi$ and $2\pi$ by completing the square. The last three terms use half-line integrals $\pi/2,\pi/4,3\pi/16$. This gives $37\pi/192$.

## A sharp lower bound with two rays

If $j=0$ the model gives zero dissipation. Otherwise put $a=|\Omega|=2\pi |j|$, $q=a\sqrt{s/T}$, $\phi=\varphi_1$, and define

$$
 G(q)=\phi(q)/q,\qquad B(q)=2G(q)+2\Phi(q)-1 ,
$$

with $\Phi$ standard normal CDF. The total flux is $\pi^{-1}\int g(y^2)\mathbb E|-\Omega y+\sqrt{T}Z|\,dy$ with $Z$ standard normal. Change variables from each ray to $s$ in this and in $p_0$ to obtain

$$
 K=\pi\lambda/a=\mathbb E_g B(q),\qquad
 T p_0=(a/\pi)\mathbb E_g G(q),\qquad \Sigma=\gamma\mathbb E_g q^2 .
$$

$B$ decreases from infinity to one. Let $q_*>0$ solve $B(q_*)=K$. As a function of $q^2$, $B$ has derivative $-\phi(q)/q^3$, strictly increasing. Hence $\mathbb E q^2\ge q_*^2$. As a function of $B$, $G$ has derivative $(1+q^2)/2$, decreasing in $B$, so $\mathbb E G\le G(q_*)$. Combining these inequalities gives

$$
 \boxed{\displaystyle \Sigma\ \ge\ \frac{192\pi h_0}{37a}\,\frac{q_*^3}{\phi(q_*)}}.
$$

This is the infimum for fixed $j,\lambda,h_0$ over the stated polynomial family. Fix $T=1$ and $\Omega=-2\pi j$. Use $D(s)=M(a^2s-c)^2$. For each fixed $c>0$, $q^2$ concentrates at $c$ as $M\to\infty$ with convergence of the three displayed expectations of $B,G,q^2$. Indeed near zero the growth of $B,G$ in $q^2$ is at most inverse square root and Gaussian tails dominate both there and at infinity, uniformly for centers in a compact positive interval. Bracket $q_*^2$ between any two positive centers and use continuity to tune $c=c_M$ for exact $K$ for all large $M$. Every limit point of these centers equals $q_*^2$ by the same uniform convergence. Finally choose $\gamma=192\pi h_0/(37a\mathbb E G)$ to match the slope exactly. These smooth quartic traps approach the bound. This argument does not match the whole waiting-time distribution.

## Exact rate with a known degree cap

Suppose $\deg P\le m$ for known $m\ge1$. On the upper ray split $s=y^2$ into $m+1$ known consecutive intervals of positive length covering the positive axis. Keep the lower ray intact. For $j\ne0$, the ratio of each upper signed flux to $j$ is exactly the corresponding probability under $g$. These masses determine $g$ uniquely. Indeed two distinct candidates have a log ratio polynomial of degree at most $m$. Equal integrals force a zero inside each interval by continuity and positivity, impossible unless the log ratio vanishes identically.

With $g$ now fixed the formula for $\lambda$ is strictly increasing in $T$ by Gaussian convolution with additional nondegenerate centered noise across the kink of absolute value. Solve it for $T$, evaluate $p_0$, and recover $\gamma$ from the slope. This determines $\Sigma$ from the measurements. The argument assumes exact intensities consistent with the model. It gives no finite-sample stability or guarantee for arbitrary nonradial forces.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. The [script](check.py) and [saved output](check_output.txt) test specific steps only. See the [redacted research summary](log.md).
