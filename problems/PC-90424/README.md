# A tied pair determines the tail constant of the last-droplet time

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90424](https://openrsi.foundation/openrsi-physics/commons/p/PC-090424/) · Research extension · Pending independent review

## Result and dependencies

For the card's fixed $p>1$ use diffusion-controlled LSW with initial volume density $p(1-v)^{p-1}$ on $(0,1)$. Normalize volumes and physical time by the conserved total $S_N$. Write $\tau_N=T_N/S_N$ and denote the limiting variable by $\tau_\infty$.

Zhang and Cui [#3472](https://github.com/OpenRSI-Foundation/physics-commons/issues/3472) obtained a uniform **logarithmic** tail exponent in [ZC, §§14–15](https://github.com/DelicateNorman/last-droplet-time/blob/9e0a0ab46f2a582db55fb817ccba7101ea6cbb84/proof.md). Qian and Yu [#3977](https://github.com/OpenRSI-Foundation/physics-commons/issues/3977) proved convergence at $p>1$ in [QY, §§1–6](https://github.com/QingyunQian/OpenProblemHunter/blob/dba426fc1d5e07ecbfbc3acaf63399f00a709b7e/problems/PC-090424-last-droplet/README.md). I use both arguments, including the deterministic compactness and memory comparison of QY. Their continuum inputs include [Niethammer and Pego](https://arxiv.org/abs/math/9808010) on initial-value stability and [Conlon and Dabkowski](https://arxiv.org/abs/1810.09196) on subcritical convergence.

The refinement is a positive finite prefactor, including joint limits in sample size and time. For constants defined below,
$$
 0<C_N<\infty,\qquad C_N\longrightarrow C_\infty\in(0,\infty),\qquad
 \lim_{t\to\infty}\sup_{N\in\{2,3,\ldots,\infty\}}
 \left|e^{2t/3}\Pr(\tau_N>t)-C_N\right|=0 .
$$
In particular $\mathbb E e^{s\tau_\infty}$ has a simple real-axis divergence with $(2/3-s)\mathbb E e^{s\tau_\infty}\to(2/3) C_\infty$ from below, by integrating the tail. No analytic continuation is asserted.

## A constant from a system stopped at two survivors

Let $B_i=\sum_{j\le i}E_j$ for independent unit exponentials and $P_i=B_i^{1/p}-B_1^{1/p}$. Use the ordered initial volumes $1-(B_i/B_{N+1})^{1/p}$, which have the required law by the uniform spacing representation. Condition on the environment $\mathcal E=(x=E_1,E_3,E_4,\ldots)$ and take $w=P_2$ as variable, so $E_2=(x^{1/p}+w)^p-x$. In particular $w=0$ sets the first two volumes equal. This boundary experiment is used only to compute a coefficient.

In the clock $g$ of ZC §§3–4, $X$ is the largest unit-total volume, $Y_i$ its gap to rank $i$, $e^{g_0}=1/(S_N B_{N+1}^{1/p})$, and
$$
 Y_i(g_0)=e^{g_0}P_i,\quad
 Y_i'=Y_i h(Y_i/X),\quad
 \sum_i(X-Y_i)_+=1,\qquad
 \frac{d\tau}{dg}=3X-X'.
$$
Here $h(r)=3/[1+(1-r)^{1/3}+(1-r)^{2/3}]$ on $[0,1]$ and equals three above. Gaps continue after death, and ranks beyond $N$ start inactive. Denote by $g_e$ the entry to the last pair, where $Y_3=X$, including $g_e=g_0$ for $N=2$. Let $t_e$ be the elapsed normalized time to this entry. Use superscript $0$ for the experiment $w=0$. It stops with $X=1/2$, even though the time to a **single** droplet would be infinite at exact equality. Define
$$
 \kappa=-1-\tfrac32\log(2/3)+\tfrac16\log 2,\qquad
 R_N=t_e^0-\tfrac32g_e^0+\kappa,\qquad
 C_N=\mathbb E_{\mathcal E}\!\left[p x^{1-1/p}\exp(2R_N/3)\right].
$$
The same formula holds for $N=\infty$, using the tied entrance specified next.

## Passage to the tied entrance

Fix an environment with partial sums of $E_3,E_4,\ldots$ obeying the strong law, all coordinates positive. For **any** sequence $N\to\infty$ and $w\to0$ allowing $w=0$, the clock path converges on compact intervals to a single tied history. Here are details of the modification of QY. They matter because ordinary convergence in distribution alone need not control a conditioning event of vanishing probability.

1. For $0\le w\le1$, $P_i/i^{1/p}\to1$ uniformly in $w$, with positive uniform upper and lower comparison constants for $i\ge3$. Finite labels converge to their tied values as $w\to0$. In ZC §5 the lower bound using rank $n$ is needed only if $n\ge3$, otherwise $X\ge1/2$. Thus for $\gamma=p/(p+1)$, $X\asymp e^{\gamma g}$ uniformly on $g_0\le g\le0$. Indeed the lower bound and $0\le h(r)-1\le C r$ imply
$$
 (e^{-g}Y_i)^{-1}\ge P_i^{-1}-C_{\mathcal E,p}e^{(1-\gamma)g}
$$
for positive labels. Counting ranks $i\ge3$ with $P_i$ below a small multiple of $e^{-(1-\gamma)g}$ gives the upper bound at sufficiently early times. The top two add at most two to any count. On every compact clock interval only finitely many ranks can contribute by $Y_i\ge e^g P_i$. Extraction as in ZC §7 gives limiting histories with the tied labels at minus infinity. The second gap is identically zero by the reciprocal bound at negative times and $Y_2'\le3Y_2$ afterwards.
2. For a shift $a\to-\infty$ with $a-g_0\to\infty$, the label measures giving mass $e^{\gamma g}$ to $e^{(1-\gamma)g}P_i$ at $g=a+t$ converge locally to $p z^{p-1}dz$. This follows from the uniform rank asymptotic. The small-label estimate just given, the positive fraction of ranks with $Y_i/X\le1/2$, and strict ordering for ranks $i\ge3$ give the same transversality and characteristic compactness as QY §2. The two small ranks have vanishing mass here, including at label zero. The limiting driver equations are exactly QY (1).
3. At fixed elapsed clock the decreasing quantiles converge uniformly to $1-s^{1/p}$, since the variation of $E_2$ is bounded and the strong law controls ranks uniformly after division by $N$. Also $S_N/N\to1/(p+1)$. Thus the fixed-clock convergence of QY §3 applies to the same continuum start, including its convergence to $C_*$ in the rescaled driver $e^{-\gamma g}X$. The continuum first-exit argument in QY §6, using the shifts in step 2, gives convergence to $C_*$ at minus infinity for every extracted history.
4. For comparison of two extracted histories the discrete label sequence is now **identical** in both, with two zero labels. In QY §4 take log-gap differences only for $i\ge3$. Both zero gaps have exactly zero difference. In the secant mass constraint they give two ordinary active contributions to the driver denominator and zero numerator. Their rescaled mass tends to zero at early shifts. All estimates for positive labels and the singularity at death are unchanged, so the integrated kernel in QY (2)–(3) is unchanged, with denominator limit $C_*R^p$ in their notation. The bounded-past lemma and the discrete comparison in QY §§5–6 exclude any driver discrepancy on an early half-line. The positive gaps there follow uniquely by their incoming normalization, and finite dynamics continue uniquely since tied positive volumes have identical drifts. This proves the needed uniqueness without assigning a logarithm to a zero gap.

In the tied history $Y_3$ increases past $X$ in finite clock time since $P_3>0$ and $Y_3\ge e^gP_3$. It starts inside by the reciprocal bound and the early scale. The crossing is strict by ZC (2), which bounds $(\log X)'$ below three by a positive margin on every compact interval. Hence $g_e$ converges. So does $t_e=3\int_{g_0}^{g_e}X\,dg-X(g_e)+X(g_0)$ by the integrable early bound. This defines $g_{e,\infty}^0,t_{e,\infty}^0$ and gives $R_N\to R_\infty$ pathwise. For fixed finite $N$ as $w\to0$, the same entry continuity follows by ordinary finite compactness, uniqueness and strict crossing. At $N=2$ use the initial formula directly.

## The singular part of the time

For $w>0$, the entry gap obeys
$$
 Y_2(g_e)=w e^{g_e}(1+o(1))
$$
both for fixed $N$ and jointly when $N\to\infty$, $w\to0$. Indeed $g_e\le-\log P_3$ is bounded above. The integral of $e^g/X$ from $g_0$ to $g_e$ is bounded by an environment constant using the early bound and monotonicity after zero. If $g_0>0$, the start satisfies $X(g_0)=e^{g_0}P_{N+1}\ge P_3$. Integrate $(e^{-g}Y_2)^{-1}{}'\ge-Ce^g/X$ and use $Y_2\ge we^g$.

At entry put $y=Y_2(g_e)$ and $u=((1-y)/(1+y))^{1/3}$. The exact remaining time in ZC §14 has expansion
$$
 -1-\tfrac32\log(1-u)+\tfrac16\log2+o(1)
 =-\tfrac32\log y+\kappa+o(1).
$$
Consequently $\tau_N(w)+\tfrac32\log w$ tends to $R_N$ for fixed size and to $R_\infty$ for diverging sizes. This step uses the individual third-rank death and the exact final pair, without imposing a lower bound on the random spacing $P_3$ across environments.

## Integrating the rare event

Conditionally on $\mathcal E$ the density of $w$ is
$$
 f_x(w)=p(x^{1/p}+w)^{p-1}\exp[x-(x^{1/p}+w)^p],\qquad w>0 .
$$
Use ZC (14), namely $\tau_N\le C_p(1+\log J)+\frac32(-\log w)_+$ where $J\ge3$ is a large-rank cutoff after which $B_i/i\in[1/2,2]$ and $B_1\le i/4$. For $w>1$, the unconditional contribution to the tail is superexponentially small in $t$ uniformly in $N$ since the least such $J$ has exponential tail. For $0<w\le1$ one may choose $J\le C_p(1+x+J')$ with $J'$ depending only on $E_3,E_4,\ldots$ and having exponential tail. Indeed choose $J'$ so $\sum_{j=3}^i E_j/i\in[1/2,3/2]$ thereafter by exponential concentration and a union bound, and use $B_2\le C_p(1+x)$.

Set $w=e^{-2t/3}v$ in the conditional integral up to one. After multiplying by $e^{2t/3}$ the Jacobian cancels and the integrand is bounded by
$$
 C_p(1+x)\,{\bf1}\{v\le C_p(1+x+J')^{C_p}\}.
$$
This is integrable in $(\mathcal E,v)$. Along any sequence of fixed or diverging sizes with $t\to\infty$, pointwise except for the single threshold in $v$ the integrand tends to
$$
 p x^{1-1/p}{\bf1}\{v<\exp(2R/3)\},
$$
where $R$ is the corresponding fixed or infinite offset. Dominated convergence proves the claimed asymptotics along these sequences. Also ZC (14) at fixed size as $w\downarrow0$ bounds $e^{2R_N/3}$ by the same integrable polynomial in the environment. Thus $C_N\to C_\infty$, all constants are finite and strictly positive, and a subsequence argument gives uniformity over finite sizes. For the limiting law take $N\to\infty$ at continuity points by QY, and extend to other times by right continuity. This proves the result.

## Diagnostics and scope

At $N=2$ the density of the normalized initial absolute gap at zero is $4\int_0^1 v p^2(1-v)^{2p-2}dv=2p/(2p-1)$ by changing variables to total and gap. Hence $C_2=2p e^{2\kappa/3}/(2p-1)$. The SciPy check compares this expression with direct probability quadrature and tests the tied offset at $N=3$ by integrating in the third volume. The infinite coefficient remains an expectation over tied histories. No numerical value for it, convergence rate in $N$, or uniformity in $p$ is claimed.

## Reproduction and disclosure

Run `python -B check.py` in this directory. See [diagnostics](check_output.txt) and [research record](log.md). Developed with OpenAI Codex assistance in research, derivation, tests and writing. The earlier contributions' ratings do not apply to this note.
