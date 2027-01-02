# A summable constraint on critical mass windows in the planar quartic field

For [PC-90741](https://github.com/OpenRSI-Foundation/physics-commons/issues/5744) fix $\lambda>0$. Use the half-Dirichlet convention of the question, including the factor $1/2$ in the quadratic coupling. Set $t=\sigma-\sigma_c>0$, $G_t$ the two-point function in the plane, $\chi(t)=\int G_t$ and $m(t)$ the mass.

[Yue Ma, #12871](https://github.com/OpenRSI-Foundation/physics-commons/issues/12871) obtains $m^2(t)=O(t/\log(1/t))$ and shows that subsequence saturation would imply critical long-range order. Here I restrict **how frequently** this scale could be approached, without assuming continuity of the transition. A second conclusion rules out persistent lower envelopes much smaller than this scale.

For every $a>0$ and all sufficiently large $j_0$,
$$
 \sum_{\substack{j\ge j_0:\ m^2(2^{-j})\ge a\,2^{-j}/j}}\frac1j<\infty. \tag{1}
$$
Moreover, for **every** eventually positive nondecreasing $W$ with $\sum_n1/W(n)=\infty$,
$$
 \liminf_{t\downarrow0}\frac{m^2(t)}t\,W(\log_2(1/t))=0 . \tag{2}
$$
For example take $W(u)=u\log u\log\log u$ for large $u$. This gives subsequences with additional iterated-log suppression even if the critical state has long-range order. Neither statement improves the exponent $1/2$ by a fixed power. The requested exponent one remains open.

## Inputs

I use the following inequalities from [Ma's fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/4902f8a7a171cb49ab9d64161a258e664d983282/results/pc-090741-mass-window/mass-window.md), together with its spectral representation. With $u(t)=1/\chi(t)$,
$$
 0<u(t)\le t,\quad 0\le m^2(t)-m^2(s)\le(t-s)m^2(t)/u(t)
 \quad(0<s<t),\qquad m^2(t)\chi(t)\le C/\log(1/t) \tag{3}
$$
for small $t$. These use the massive spectral measure and two-point monotonicity of [McBryan and Rosen](https://www.math.csi.cuny.edu/~rosen/5-critical-point.pdf), with their quadratic parameter half of ours. The last estimate follows from the bound in #12871 with $\log(1/m)$ since $m(t)\le C\sqrt t$.

The function $u$ is nondecreasing and 1-Lipschitz. Indeed in a finite square $\Lambda$ let $K_t$ denote the two-point kernel. The finite-volume Lebowitz inequality gives
$$
 0\le -\partial_t K_t(x,y)\le\int_\Lambda K_t(x,z)K_t(z,y)\,dz
$$
as in the first step of #12871 (McBryan–Rosen, §IV). Integrate over both points and divide by $|\Lambda|$. The right side is at most $\chi(t)^2$ by volume monotonicity and translation in the plane. In the thermodynamic limit the left averages before differentiation converge to $\chi$ by exhaustion, squeezing the points far from the boundary from below by a fixed centered square and then enlarging it. Thus $\chi(s)-\chi(t)\le\int_s^t\chi(v)^2\,dv$, implying the assertion on each compact massive interval. Extend $u$ by $u(0)=0$. The same reasoning on compact intervals applied to the secant in (3) gives
$$
 \log(m^2(t)/m^2(s))\le\int_s^t dv/u(v). \tag{4}
$$
In particular the functions differentiated here are locally absolutely continuous. No derivative at criticality is needed.

## A pressure cost for every susceptibility doubling

Let $p_\Lambda(t)=|\Lambda|^{-1}\log Z_{\sigma_c+t,\lambda,\Lambda}$ with the normalized Gaussian reference of the question. Each pressure is convex in $t$. [Guerra, Rosen and Simon, Theorem VIII.2](https://www.numdam.org/item/AIHPA_1976__25_3_231_0.pdf) gives finite limiting pressures for the semibounded polynomial with Dirichlet covariance and free Wick ordering. Consequently on a fixed compact $[0,t_0]$,
$$
 \int_0^{t_0}p_\Lambda''(v)\,dv\le C_0 \tag{5}
$$
along large exhausting squares. Indeed bound the two endpoint slopes by secants to $-t_0$ and $2t_0$. This is where strictly positive quartic coupling matters. In finite volume we can differentiate using the partition functions at neighboring parameters. In particular $|\Lambda|p_\Lambda''$ is the variance of $\tfrac12\int_\Lambda :\varphi^2:$.

Take $0<s<t\le t_0$ with $\chi(s)=2\chi(t)$. I claim
$$
 \liminf_{\Lambda\uparrow\mathbb R^2}\int_s^t p_\Lambda''(v)\,dv
 \ \ge\ c\,m^2(s)/(t-s) . \tag{6}
$$
All constants here are independent of the window. Fix a smooth nonnegative $f$ supported in the unit disk of $L^2$ norm one, and $f_R(z)=R^{-1}f(z/R)$. Use the ordinary square of a smeared field
$$
 Y=\int_{\Lambda_{-R}}\varphi(f_R(\cdot-z))^2\,dz,
$$
where the centers are at distance greater than $R$ from the boundary. At fixed $R$ the mean divided by volume tends to
$$
 A_R(v)=\int G_v(x)(f_R*\check f_R)(x)\,dx,\qquad \check f_R(x)=f_R(-x)
$$
by the same interior-square argument. The autocorrelation is at most one and at least $1-\|\nabla f\|_2^2 |x|^2/(2R^2)$ by subtracting a translate in $L^2$. The positive massive spectral representation gives $\int |x|^2 G_v(x)\,dx\le 4\chi(v)/m(v)^2$: a free component of mass $q$ has integrals $q^{-2}$ and $4q^{-4}$, by its heat kernel, and $q\ge m(v)$. Choose $R=C_f/m(s)$ so $A_R(s)\ge3\chi(s)/4$. Then $A_R(s)-A_R(t)\ge\chi(s)/4$.

By the four-point Lebowitz inequality for nonnegative smearings, the covariance of two such squares is bounded above by twice the square of the smeared two-point function. Thus for $s\le v\le t$,
$$
 \operatorname{Var}_v(Y)
 \le 2|\Lambda|\|G_v*f_R*\check f_R\|_2^2
 \le C|\Lambda|\chi(s)^2 R^2.
$$
The last step uses Young's inequality and $\|f_R\|_1=R\|f\|_1$. All field insertions in $Y$ are smeared, so this use of the four-point inequality takes no coinciding-point limit. Differentiating its mean pairs $Y$ with the integrated Wick square. Cauchy–Schwarz first for that covariance and then in $v$ gives
$$
 \frac{|\mathbb E_sY-\mathbb E_tY|}{|\Lambda|}
 \le C\chi(s) R \sqrt{(t-s)\int_s^t p_\Lambda''(v)\,dv}.
$$
Pass to the limit for this fixed window and cancel $\chi(s)$ to obtain (6). By (5), for **any collection of disjoint-interior doubling windows** $(s_i,t_i)$ one therefore has
$$
 \sum_i\frac{m^2(s_i)}{t_i-s_i}<\infty. \tag{7}
$$
It suffices to apply (5)–(6) to finite subcollections. There is no assumption of pointwise convergence of a second derivative of pressure.

## Consequences for the mass

For a dyadic point $t=2^{-j}$ counted in (1), (3) implies $u(t)\ge b t$ for some $0<b\le1$ depending only on $a$ and the fixed theory. Choose $s<t$ with $u(s)=u(t)/2$. Then
$$
 s\ge u(s)\ge bt/2,\qquad m^2(s)\ge e^{-2/b}m^2(t)
$$
by (4). The window contributes at least $e^{-2/b}a/j$ to (7). Partition the indices by residue class modulo any integer $k$ with $2^{-k}<b/2$. Within each class the windows have disjoint interiors, proving (1). In particular a nonzero asymptotic amplitude at the logarithmically reduced scale is excluded. Even a set of such dyadic observations of positive upper natural density is excluded, since convergence of the harmonic subseries implies zero natural density.

For (2) choose $t_n$ with $u(t_n)=2^{-n}$ for all sufficiently large integers $n$. They decrease to zero and $t_n\ge 2^{-n}$. If (2) failed, some $c>0$ would give $m^2(t_{n+1})\ge c t_{n+1}/W(n+1)$ eventually, using monotonicity of $W$. Apply (7) on consecutive windows to get
$$
 \sum_n\frac{r_n}{W(n+1)}<\infty,\qquad r_n=t_{n+1}/t_n.
$$
This is impossible. From any fixed starting index $n_0$ the product through index $M$ equals $t_{M+1}/t_{n_0}\ge 2^{-M-1}/t_{n_0}$. Thus the geometric mean has liminf at least $1/2$. The arithmetic mean is no smaller. By partial summation against the nonincreasing weights $1/W(n+1)$ the series diverges. Explicitly the partial sums of $r_n$ eventually dominate one third of the number of terms. Multiplying this bound by successive weight differences and retaining the terminal partial sum gives at least one third of the weight sum up to a fixed additive constant. This proves (2).

The numerical file checks the heat-kernel moments, block comparison constants and weighted summation identities. Neither the numerical tests nor the summability statements identify a power law, exclude isolated near-saturating subsequences, or determine the critical magnetization.

## Research record

[PC-90741](https://openrsi.foundation/openrsi-physics/commons/p/PC-090741/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later (standard library). Checks finite spectral mixtures, the block-size constant and partial summation for uneven example windows. No sampling of the interacting field is used.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
