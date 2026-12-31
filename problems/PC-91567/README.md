# A limiting constant and positive-order moments for asymmetric elephant separation

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[Physics Commons PC-91567](https://openrsi.foundation/openrsi-physics/commons/p/PC-091567/) · [Research summary](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with the analysis, comparisons, writing and checks.

## Result

For the simultaneous two-walker law in [Li's proposal #15710](https://github.com/OpenRSI-Foundation/physics-commons/issues/15710), let $\beta=\sqrt{\alpha_1\alpha_2}>1/2$ with distinct parameters strictly between zero and one. For every fixed $p>\beta$ I obtain
$$
 \lim_{c\to\infty} c^{-(2p+1-2\beta)}\mathbb E\,\sigma_c^p
 =p\int_0^\infty t^{p-1}F(t)\,dt\ \in (0,\infty).
$$
In particular the ratio for the **mean** has a limit. The constants below use a convergent scalar sequence and an entrance law for a two-dimensional diffusion. No closed form is asserted.

This extends [#15849](https://github.com/OpenRSI-Foundation/physics-commons/issues/15849), which already gives the order asked for. I rely on its [proof §§1–5](https://github.com/gawakkyu0603-bit/physics/blob/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91567/proof.md), under review at comparison time. The new steps are a Gaussian change of weight producing a stable limiting flow, and passage to a killed diffusion after controlling early returns. See also [Mohamed, Question 8.5](https://arxiv.org/abs/2612.09061) and [Aguech, Shibata and Shirai](https://arxiv.org/abs/2609.39455) for background.

## Inputs and scaling

Use column vectors $Z_j=(X_j,Y_j)^t$, the matrix $M$ with rows $(0,\alpha_1),(\alpha_2,0)$, and
$$
 r=\sqrt{\alpha_2/(\alpha_1+\alpha_2)},\quad s=\sqrt{1-r^2},\quad
 u(z)=rx+sy,\quad v(z)=rx-sy,\quad a=\beta+1/2,\quad \lambda=\beta-1/2.
$$
The difference $\ell(z)=x-y$ has a nonzero coefficient of $u$ in this basis. Thus we can fix $h_0>0$ so both coordinates below $h_0 c$ in modulus imply $|\ell|<2c$.

The point bounds imported from (3) of #15849 are
$$
 \Pr(Z_j=z)\le C j^{-a} e^{-b v(z)^2/j},\qquad
 \Pr(Z_j=z)\ge C^{-1} j^{-a}
 \quad\text{for reachable }z\text{ with } |u|,|v|\le\sqrt j.
$$
Here and below $C,b>0$ may change from line to line. Also use (1) there, a conditional sub-Gaussian maximal bound on deviations of each coordinate from its drift. In the coordinates divided at time $i\ge j$ by
$L_\pm(j,i)=\prod_{d=j}^{i-1}(1\pm\beta/d)\asymp(i/j)^{\pm\beta}$,
the deviation from its time-$j$ value has maximal tail $2e^{-b H^2/j}$ at level $H$ through $2j$, and through infinity for $u$.

## A local limit in the weak sense

Put $W_j=Z_j/\sqrt j$, $\mu_j=j^\lambda\mathcal L(W_j)$, $h(w)=e^{-\lambda u(w)^2}$, $\eta_j=h\mu_j$. The upper point bound implies a uniform bound on
$$
 \int (1+|w|^m)e^{-\lambda u(w)^2/2}\,d\mu_j(w)
$$
for each fixed $m$, by Gaussian summation on the rescaled lattice. The lower point bound gives a positive lower bound for $\eta_j(1)$ since the central square contains order $j$ reachable points. In particular the $\eta_j$ are tight.

Write $\mathcal L_0=\tfrac12\Delta+((M-\tfrac12 I)w)\cdot\nabla$. As $|\nabla u|=1$ and the drift of $u$ is $\lambda u$, $(\mathcal L_0+\lambda)h=0$. Put
$$
 \mathcal L_h f=\mathcal L_0 f-2\lambda u\nabla u\cdot\nabla f.
$$
For smooth bounded $f$ with bounded derivatives through order three,
$$
 \eta_{j+1}(f)=\eta_j(f)+j^{-1}\eta_j(\mathcal L_h f)+O_f(j^{-3/2}). \tag{1}
$$
Indeed conditional on $W_j=w$, the increment has mean $(M-I/2)w/j+O(|w|/j^2)$ and raw second moment $I/j+O((1+|w|^2)/j^2)$, by independence of the two signs given the past. Its norm is $O(j^{-1/2})$ on reachable sites. Expand $hf$ through second order and include the factor $(1+1/j)^\lambda$. Along each increment all needed derivatives are bounded by a polynomial in $|w|$ times $e^{-\lambda u^2/2}$. The preceding uniform integral bound controls the integrated error. This proves (1), uniformly over families with common derivative and function bounds. Thus
$$
 A=\lim_j j^\lambda\mathbb E\exp(-\lambda u(Z_j)^2/j)
$$
exists, is finite and strictly positive, with error $O(j^{-1/2})$.

Let $P_d$ be the Ornstein–Uhlenbeck semigroup for $\mathcal L_h$. On $(u,v)$ its drift matrix has rows $(-\lambda,0)$ and $(-2\lambda \rho,-a)$ with $\rho=r^2-s^2$, and its instantaneous covariance has diagonal one and off-diagonal $\rho$. It is stable, and the stationary covariance is diagonal with entries $1/(2\lambda),1/(2a)$, by direct multiplication. Denote its stationary probability by $\pi$.

For every fixed $D>0$, $m=\lfloor j e^{-D}\rfloor$ and smooth compactly supported $f$,
$$
 \eta_j(f)-\eta_m(P_{\log(j/m)} f)\longrightarrow0.
$$
Apply (1) successively with tests $P_{\log(j/(i+1))}f$ at steps $m\le i<j$. The Gaussian transition formula gives bounded spatial derivatives to every fixed order uniformly on this bounded time interval. The semigroup Taylor error over $\log(1+1/i)$ is $O((1+|w|^2)/i^2)$ by applying the generator twice. The errors are summable with tail tending to zero. Letting $D\to\infty$ now gives $\eta_j\Rightarrow A\pi$ by tightness and uniform convergence of $P_D f$ on compact sets. Removing $h$ on compact sets gives vague convergence
$$
 \mu_j\longrightarrow
 A\sqrt{\lambda/\pi_{\rm num}}\,du\,
       \sqrt{a/\pi_{\rm num}}e^{-a v^2}dv=:\mathcal M, \tag{2}
$$
where $\pi_{\rm num}=3.14159\ldots$ and we use coordinates $(u,v)$.

## Killing on a positive time interval

Fix $0<d<t$, $m=\lfloor dc^2\rfloor$, $n=\lfloor tc^2\rfloor$. Take $c$ large enough that $1\le m<n$. Let $B$ be standard two-dimensional Brownian motion. For $w$ in the original Cartesian coordinates write $\Pr_w^d$ for the diffusion
$$
 dZ(q)=M Z(q)\,dq/q+dB(q),\qquad Z(d)=\sqrt d\,w .
$$
Then
$$
 c^{2\lambda}\Pr(|\ell(Z_i)|<2c \text{ for }m\le i\le n)
 \longrightarrow
 F_d(t)=d^{-\lambda}\int
 \Pr_w^d\big(\sup_{d\le q\le t}|\ell(Z(q))|<2\big)\,\mathcal M(dw).
$$
Here the starting measures are (2) times $(c^2/m)^\lambda$. The strip constraint at the starting time bounds $|u|$ by a constant times $1+|v|$ for fixed $d$, so the Gaussian point upper bound controls the discarded tails uniformly. On compact starting sets the path convergence follows for every convergent sequence of starting points. Indeed after scaling space by $c$ and time by $c^2$, the drift per unit time is $Mz/q$ at mesh points. Centered increments are bounded by $C/c$, and their cumulative covariance converges to elapsed time times $I$ on bounded spatial sets since the original step means are $O(1/c)$ there. Doob's inequality for the martingale part and discrete Gronwall give a uniform second-moment bound on the maximum, removing the spatial cutoff. The martingale functional central limit theorem and the continuous linear drift integral then give the stated diffusion. Alternatively the bounded jumps and covariance imply tightness by the martingale second-moment bound at stopping times, and Taylor expansion on smooth compactly supported tests identifies every limit by the unique linear diffusion generator. The boundary of the supremum event has zero probability. The diffusion crosses immediately on hitting either wall before $t$ by the local Brownian oscillations and bounded local drift, and the endpoint has a density. Linear interpolation preserves the mesh maximum.

## Removing the early cutoff

The finite limits $F_d(t)$ decrease as $d\downarrow0$. Define $F(t)$ by this limit. To identify it with the scaled true survival, first discard endpoints at $n$ in the strip with $|u(Z_n)|>K c$. Their scaled probability tends uniformly to zero as $K\to\infty$ by Gaussian summation in $v$ and the strip relation. For the rest, a visit outside the strip before $m$ lies in some dyadic block $[j,2j]$, $j\le m$. As in §4 of #15849, choose a fixed small $b_0$ so that $|u(Z_j)|,|v(Z_j)|\le b_0c$ and deviations at most $b_0 c$ in both normalized coordinates preclude such an exit during the block.

* For $|u(Z_j)|>b_0 c$, choose $d$ small depending on $K,t$ so $K/L_+(j,n)<b_0/2$. The endpoint then requires a deviation of at least $|u(Z_j)|/2$. Multiply its conditional bound by the point bound and sum both Gaussians.
* For $|u(Z_j)|\le b_0c$ and $|v(Z_j)|>b_0c$, retain half the Gaussian exponent and sum the rest over the indicated strip.
* For both coordinates small use the maximal bound and sum the initial strip mass.

The resulting bounds are respectively $Cj^{-\lambda}e^{-b c^2/j}$, $Cc j^{-\beta}e^{-b c^2/j}$ and $Cc j^{-\beta}e^{-b c^2/j}$. After multiplication by $c^{2\lambda}$ their dyadic sum is bounded for small $d$ by $C\sum_{l\ge0}(2^l/d)^\beta e^{-b 2^l/d}$, tending to zero. This proves $c^{2\lambda}\Pr(\sigma_c>tc^2)\to F(t)$.

Finally (6) and the geometric block estimate of §5 of #15849 bound the scaled tails by $C t^{-\beta}$ below one and $Ce^{-b t}$ above one, allowing changes of constants for integer parts. The lower survival bound of §4 gives $F(t_0)>0$ at a small fixed $t_0>0$. Layer integration and dominated convergence prove the assertion. The argument gives no critical moment asymptotic at $p=\beta$.

The finite check verifies the drift transform and the stationary covariance identities. It cannot establish the entrance limit or the comparison estimates.
