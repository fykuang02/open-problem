# A sign test for the two-contact part of the early Monte Carlo slope

[Charbonneau et al., §III A](https://arxiv.org/pdf/2111.13749) discuss a crossover based on the logarithmic MSD. [Qingyun Qian, #14053](https://github.com/OpenRSI-Foundation/physics-commons/issues/14053) uses the reversible current identity in [§1](https://github.com/QingyunQian/OpenProblemHunter/blob/58db0be04246cd07ee0c9944ff798b74a778cf6f/problems/soft-matter/PC-003257-hard-sphere-nonfickian-onset/proof.md) and compares a pair-restored reference with hard spheres. The [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/14053#issuecomment-8211017165) identifies sensitivities to pair tables and onset conventions. I use only the initial derivative of that current identity and construct a different reference for the first **two** orders in proposal size. The angle-sensitive order has a strict sign for every pair of normals, including opposite ones.

## Observable and order of limits

Use equilibrium unit-diameter hard spheres in a periodic box (side above 5), with independent rate-one clocks. Attempt an isotropic move $\delta U$ at each ring, $U$ standard normal in dimension $d$, accepting when the endpoint is legal. Record unwrapped displacement without removing collective motion. Let $p$ be the mean accepted squared jump in units $\delta^2$ including zeroes for rejection, and
$$
 J=\mathbb E_{\rm eq}|\mathbb E_U[U\,1_{\rm accepted}\mid \text{configuration}]|^2 .
$$
For the tagged MSD $\Delta$,
$$
 \Delta(t)=\delta^2(pt-Jt^2+O(t^3)),\qquad
 p(1-d\log\Delta/d\log t)=Jt+O(t^2).
$$
Here $d\log\Delta/d\log t$ denotes a logarithmic derivative. At fixed finite system size diagonal jump squares contribute exactly $\delta^2pt$. For two consecutive tagged attempts the conditional mean incoming displacement given the intervening state is the negative of the mean outgoing displacement by reversibility, including rejection. This gives the cross term by Poisson counting; three or more total attempts contribute order $t^3$. This identifies an acceptance-weighted early slope. It does not extrapolate it to the minimum slope.

## Removing all one-neighbour information

Let $\rho g(r)$ and $\rho^2 g_3(x,y)$ be the one- and ordered two-neighbour intensity densities relative to the tag. Use rotationally invariant data or angular averages. Define $C(n,m)=g_3(1^+ n,1^+ m)$ in the sense of an exterior radial trace. Assume bounded intensity densities up to order three in a neighbourhood of contact, radial continuity for $g$ and almost-everywhere traces for $g_3$. These conditions hold in a finite uniform hard-sphere fluid of positive configuration volume: fix the tagged particle and the indicated neighbours and integrate the remaining exclusion indicators by dominated convergence except at mutual contact. Angle averages below use uniform probability on the sphere and $\omega$ denotes its area.

Define $J_{\rm pair}$ by using an independent Poisson cloud of neighbours with the same intensity $\rho g$ near the tag, the same empty core and any bounded continuation away from contact. This is a control for the instantaneous rejection field only. It is not a claim that the tagged equilibrium dynamics is a Poisson process. Then
$$
 J-J_{\rm pair}=
 \tfrac12(\rho\omega\delta)^2
 \mathbb E_{n,m}\big[(C(n,m)-g(1^+)^2)T(n\cdot m)\big]+o(\delta^2),
 \qquad T(z)<-0.06\quad(-1\le z\le1).                         \tag{1}
$$
For anisotropic boxes the comparison uses the full one-neighbour intensity and its product in place of $g^2$. The formula measures excess correlations conditional on a tag, with no potential of mean force or truncation of a finite-radius tabulation entering the coefficient.

To derive it use two independent proposals $U,V$. Their contribution to $J$ is $U\cdot V$ times the conditional probability that the union of the two newly excluded regions contains no neighbour. Expand this void probability through its second factorial moment. The absolute remainder is bounded by the third factorial moment divided by six, by inclusion-exclusion. Outside the old unit ball the union has radial thickness
$$
 \delta M_n+O(\delta^2(|U|+|V|)^2),\qquad
 M_n=\max(0,n\cdot U,n\cdot V).
$$
This follows by solving the displaced sphere equation along $n$, on $\delta(|U|+|V|)\le1/2$. The complementary Gaussian tail contributes beyond all powers. On the small-jump event use a smaller fixed cutoff if required by the intensity bounds. The remainder integrates to $O(\delta^3)$ after multiplication by $|U\cdot V|$, by Gaussian moments. The constant and first factorial terms cancel exactly between the two models. Dominated convergence on the rescaled radial intervals yields (1), with
$$
 T(n\cdot m)=\mathbb E[(U\cdot V)M_nM_m].
$$
The common leading term of $J$ and $J_{\rm pair}$ is $\rho\omega\delta g(1^+)/(4\sqrt\pi)$. Indeed in the one-neighbour term only the intersection of the two excluded regions survives the dot-product average with its sign reversed twice. The coefficient is $\int_0^\infty(\mathbb E[U_1 1_{U_1>r}])^2\,dr=1/(4\sqrt{\pi})$.

## A uniform angular sign

Put $S=(U+V)/\sqrt2$, $D=(U-V)/\sqrt2$, and
$$
 F(s,d)=(s-|d|)1_{s+|d|>0},\qquad G(s,d)=(s+|d|)_+.
$$
Gaussian integration by parts once in each coordinate of $S,D$ gives
$$
 2T(z)=\mathbb E[F(S_n,D_n)G(S_m,D_m)].
$$
Here $S_n=S\cdot n$ and similarly for the other projections. In fact $U\cdot V=(|S|^2-|D|^2)/2$, $M_n=G(S_n,D_n)/\sqrt2$, and $(S\cdot\nabla_S-D\cdot\nabla_D)G=F$. The two differentiated factors give equal contributions. Lipschitz regularity with Gaussian tails suffices.

Project both functions onto normalized Hermite polynomials of degree at most two. The only nonzero coordinates correspond to $1,s,(s^2-1)/\sqrt2,(d^2-1)/\sqrt2$. In the following sign formula use minus for $F$ and plus for $G$. Write
$$
 a=\sqrt2/2,\quad b=1+a,\quad u=5\sqrt2/12,\quad v=(1+\sqrt2/4)/3,\quad c=1/\sqrt{2\pi}.
$$
The four coefficients and squared norm are
$$
 c(a\pm b),\quad 3/4-1/(2\pi)\pm1/(2\pi),\quad
 c[3(u\pm v)-(a\pm b)]/\sqrt2,\quad
 c[2(a\pm b)-3(u\pm v)]/\sqrt2,\qquad 3/2\pm1/\pi .
$$
These follow by polar integration on $0\le\theta\le3\pi/4$ reflected in the $s$ axis. The first powers of cosine and sine integrate to $a,b$ and their cubes/mixed terms $\cos^3,\cos^2\sin$ to $u,v$. The third radial moment is three times the first.

Let the coefficient lists be $f_i,g_i$ starting at $i=0$. Conditioning either projected Gaussian pair on the other multiplies its degree-$j$ polynomials by $z^j$ in this basis, directly from the conditional mean and variance. Thus cross terms with the residual vanish. By Cauchy–Schwarz
$$
 2T(z)\le f_0g_0+f_1g_1 z+(f_2g_2+f_3g_3) z^2
 +\sqrt{(3/2-1/\pi-\sum f_i^2)(3/2+1/\pi-\sum g_i^2)} .
$$
The three polynomial coefficients are respectively in $(-.385,-.384),(.323,.324),(-.249,-.248)$ and the residual bound is below $.111$, by substitution (e.g. $3.1415926<\pi<3.1415927$, $1.4142135<\sqrt2<1.4142136$). Maximizing even over all real $z$ gives $2T<-.167$, sufficient for (1).

## What the sign establishes

In ordinary hard spheres, $C=0$ on $z>1/2$. Thus mutual exclusion of neighbours on that angular cap **increases** the early slope deficit relative to independent neighbours at fixed pair intensity. The other angles can outweigh it. At positive density a negative net effect requires
$$
 \mathbb E[1_{z\le1/2}(C-g(1^+)^2)(-T(z))]
 >g(1^+)^2\,\mathbb E[1_{z>1/2}(-T(z))].
$$
The left side measures weighted excess of allowed contact pairs. Neither the contact value alone nor a scalar count of all triangles fixes it.

One regime makes the sign of the net effect exact. First take the small-step coefficient in the finite box, then let particle number $N$ and volume $V$ diverge with $N^2/V\to0$ at fixed dimension. A union bound on all overlaps between independent uniform remaining centers and with the fixed ones gives a conditional legal volume fraction $1-O_d(N^2/V)$ for any legal fixed pair or triple. Counting ordered neighbours with $\rho=N/V$ gives $g(1^+)\to1$ and $C\to1_{z<1/2}$ almost everywhere, uniformly bounded. The limiting coefficient of $(J-J_{\rm pair})/(\rho\omega\delta)^2$ is therefore $-\mathbb E[1_{z>1/2} T(z)]/2$. The script integrates the two Hermite envelopes. Approximate bounds, rounded outward, are

| dimension | lower | upper |
|---:|---:|---:|
| 4 | .00850 | .01924 |
| 5 | .00674 | .01532 |
| 7 | .00444 | .01013 |
| 9 | .00302 | .00690 |
| 11 | .00209 | .00478 |

For large $d$ this normalized contribution is of order $(3/4)^{(d-1)/2}/\sqrt d$. Indeed $-T$ is bounded above and below by fixed positive constants. The angular density is proportional to $(1-z^2)^{(d-3)/2}$ with normalization of order $\sqrt d$ by the gamma ratio. On the cap substitute $1-z^2$, using $1\le2z\le2$. The normalization here strips off the density and step factors; in particular $\rho\omega=d^2\widehat\varphi$. The result is for an initial jump statistic and the dilute limit just specified. It does not establish a shift or a plateau for an operational onset near $\widehat\varphi=1.3$, control multiple collisions at cage times, or apply unchanged to a different proposal distribution.

## Research record

[PC-3257](https://openrsi.foundation/openrsi-physics/commons/p/PC-003257/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). The script checks the Hermite coefficient ranges, maximizes the angular envelope and evaluates the dilute cap integrals with two quadrature spacings in twelve dimensions.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
