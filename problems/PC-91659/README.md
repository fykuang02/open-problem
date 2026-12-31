# The sharp capacity coefficient for interlacement coverage at the transition

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Proposed full solution for [PC-91659](https://openrsi.foundation/openrsi-physics/commons/p/PC-091659/). Related threads include [#16487](https://github.com/OpenRSI-Foundation/physics-commons/issues/16487).

**Claim.** Let $D=\overline{\Omega}$ for the bounded Lipschitz domain in the question, $d\ge3$, $D_N=ND\cap\mathbb Z^d$, $G$ the discrete-time simple random walk Green kernel, and $g_0=G(0,0)$. Set
$$
 L=\log N,\quad B=\log L,\quad u=2g_0 L,\quad M=N^{d-2},\qquad C_N=\{D_N\subseteq\mathcal I^u\}.
$$
I obtain
$$
 \lim_{N\to\infty}\frac{-\log P(C_N)}{MB^2/L}
 =\frac{g_0}{8d}\operatorname{cap}(D).
$$
This is the prediction in [Li and Shi, Remark 6.3, (6.13)](https://arxiv.org/pdf/2611.14448v1#page=24). Their [Proposition 0.6, (0.12)](https://arxiv.org/pdf/2611.14448v1#page=5) already gives the upper bound on the negative logarithm. Sections 1–5 prove the missing lower bound. Section 6 rederives the known direction. Their comparison to a Gaussian wall gives a coefficient four times smaller in this direction.

The observation is that one only needs to rule out a deficit of order $\log\log N$ in weighted conditional local times. A fixed fraction of well-separated test sites suffices for the local probability estimate. To keep the sharp constant for large deviations, the occupation weights in the exponential moment must average correctly on the large scale.

## 1. Sampling and the skeleton

Take a lattice cube $K$ containing $D_N$ well inside it. Start independent one-sided simple random walks with independent Poisson counts of means $u e_K(z)$ at $z\in K$, where $e_K(z)$ is the probability of never returning to $K$ after time zero. At each visit attach an independent mean-one exponential holding time. Denote the sum of holds at $x$ by $\ell_x$. This construction has exactly the required trace in $K$. Indeed, for $A\subseteq K$, last exit gives $G e_A=P_\cdot(H_A<\infty)$ with hitting allowed at zero. By symmetry $\langle e_K,G e_A\rangle=\sum e_A$. Poisson thinning gives the required void probability and these determine the law. Also $E\ell_x=u$ throughout $K$.

Partition the lattice periodically into cells of side $4r$ where $r=\lfloor N^{1/(4d)}\rfloor$. At each cell center take an open lattice cube $U$ of sup radius $r$ and a core $V$ of sup radius $r/2$. Use the cubes in cells contained in $D_N$ only. Fix any nonzero smooth nonnegative $\rho$ supported compactly in $\Omega$. For large $N$ all cells meeting its scaled support are used. Define
$$
 w_x=\rho(x/N)\,\mathbf1_{\{x\text{ in a core}\}}/p_r,\qquad
 p_r=|V|/(4r)^d .
$$
In particular $w$ is uniformly bounded, and $N^{-d}\sum w_x\delta_{x/N}$ converges weakly to $\rho(z)\,dz$ by Riemann sums. Write $m=\int\rho>0$.

The walks start outside the selected cubes. Reveal their discrete paths outside the cubes, recording for each visit into a cube the entrance vertex and the first vertex outside on departure, **without revealing the duration or number of steps inside**. Denote these data, including the ordered list of visits on each trajectory, by $\mathcal S$. There are almost surely finitely many excursions by transience. Conditionally the interiors are independent, each with walk law from its entrance conditioned on its prescribed first exit vertex. This follows by factoring path probabilities between entrance and exit times by the strong Markov property. More explicitly, resampling an excursion with the same endpoints multiplies its relative weight by the ratio of the two interior path probabilities, since the probability of the post-exit record depends only on the exit vertex. The same factorization holds for any finite list, including the final avoidance tail. Independent holding times are unobserved throughout.

## 2. A bound uniform in every exterior record

All estimates here are for a fixed cube and its core. Index its excursions by $i$. Let $p_i(x)$ be the conditional chance excursion $i$ visits $x\in V$, and set $q_x=\sum_i p_i(x)$. Then
$$
 E[\ell_x\mid\mathcal S]=G_U(x,x) q_x,\qquad
 g_0-Cr^{2-d}\le G_U(x,x)\le g_0,\qquad
 p_i(x)\le Cr^{2-d}. \tag{1}
$$
Here $G_U$ counts visits before exiting $U$. For the first identity, condition on the first hit and use the Markov property. Starting at $x$ and conditioning on a prescribed exit $z$ does not change the expected number of visits to $x$. Indeed weighting each visit by the conditional exit probability $h_z(x)=P_x(S_{\tau_U}=z)$ and dividing by $h_z(x)$ cancels. The second estimate follows by subtracting the expected Green function from the exit site.

For details of the last estimate, $h_z$ is positive harmonic in $U$. On the cube of radius $7r/8$ its values are comparable with a constant independent of the exit. From $a$ in this smaller cube the conditioned chance to hit $x$ is at most
$$
 \frac{h_z(x)}{h_z(a)}\frac{G(a,x)}{g_0}
 \le C(1+|a-x|)^{2-d}.
$$
Use the first entrance into the cube of radius $3r/4$ to get (1). These are the usual interior Harnack and Green bounds, see [Lawler and Limic, Theorems 6.3.9 and 4.3.1](https://www.math.uchicago.edu/~lawler/srwbook.pdf). Choose an integer $R$ large enough that the same estimate between any two core sites separated by at least $R$ gives a hitting probability at most $1/4$. By considering the first of these sites hit on a single excursion, the probability to hit both is at most one quarter the probability to hit their union. Consequently the probability of hitting at least one is at least $4(p_i(x)+p_i(y))/5$. Independence gives
$$
 P(x,y\text{ both vacant}\mid\mathcal S)\le \exp[-4(q_x+q_y)/5]. \tag{2}
$$

Fix $0<\varepsilon<1/4$, $b=2L+(1-\varepsilon)B$ and write $D_x=(b-q_x)_+$. I claim the conditional probability of at least one vacancy in $V$ is at least
$$
 c e^{-b}\sum_{x\in V} D_x . \tag{3}
$$
If some $q_x\le 3L/2$, this one site has conditional vacancy probability $\prod_i(1-p_i(x))\ge\exp[-q_x/(1-Cr^{2-d})]\ge (1-o(1))N^{-3/2}$. This suffices since $|V|\le C N^{1/4}$ and $D_x\le b$. Otherwise consider $q_x<b$ only. Choose one residue class modulo $R$ in each coordinate capturing at least $R^{-d}$ of the sum of $D_x$. In this class each vacancy probability is at least $(1-o(1))e^{-q_x}$ by (1), uniformly since $Lr^{2-d}\to0$. For each pair the right side of (2) divided by $e^{-q_x}$ is at most $\exp[b/5-6L/5]$. Multiplying by the number of sites still gives $o(1)$. The first two Bonferroni terms thus give at least half the sum of $e^{-q_x}$ in the selected class. Now $e^{-q_x}=e^{-b}e^{D_x}\ge e^{-b}D_x$ there, proving (3).

## 3. The cost of a deficit

The cubes are conditionally independent. By (3),
$$
 P(C_N\mid\mathcal S)\le \exp\left[-c e^{-b}\sum_{\text{cores}} D_x\right].
$$
Set $X=N^{-2}\sum w_x\ell_x$ and $Y=E[X\mid\mathcal S]$. By (1) and $q_x\ge b-D_x$,
$$
 Y\ge (g_0-Cr^{2-d}) b N^{-2}\sum w_x-C N^{-2}\sum_{\text{cores}} D_x.
$$
If $Y-E X< g_0(1-2\varepsilon)m M B$, then $\sum D_x\ge c_{\rho,\varepsilon} N^d B$ for large $N$. Indeed $E X=uN^{-2}\sum w_x$ exactly, so no Riemann-sum error is multiplied by $L$ in the difference of the leading terms. On these records the conditional coverage probability is at most $\exp[-c_{\rho,\varepsilon} M B L^{-1+\varepsilon}]$. Its negative logarithm divided by $MB^2/L$ tends to infinity.

## 4. Sharp scalar exponential moment

Let $v_x=N^{-2}w_x$, also writing $v$ for the diagonal multiplication matrix. Put
$$
 \mathcal E(\rho)=\iint \rho(z)\frac{2|z-y|^{2-d}}{(d-2)|\mathbb S^{d-1}|}\rho(y)\,dz\,dy.
$$
The kernel is that of $(-\tfrac12\Delta)^{-1}$. Then
$$
 \|Gv\|_{\infty\to\infty}\le C_\rho,\qquad M^{-1}\langle v,Gv\rangle\longrightarrow d\mathcal E(\rho).
$$
For the first bound sum $C(1+|x-y|)^{2-d}$ on a ball of radius $O(N)$ and use bounded weights. For the second, pairs at distance $\le\eta N$ contribute $O_\rho(\eta^2+N^{-2})$ after normalization. Off the diagonal use the uniform large-distance Green asymptotic from Lawler and Limic, Theorem 4.3.1, and weak convergence of the weighted product measures. The multiplier $d$ is due to the one-step covariance $I/d$.

For small positive $t$,
$$
 \log E e^{t(Y-E X)}
 \le \log E e^{t(X-E X)}
 = u t^2\langle v,Gv\rangle +O_\rho(u M t^3). \tag{4}
$$
The inequality is conditional Jensen. For the equality, the exponential moment for a single walk starting at $z$ is $\sum_{k\ge0} t^k (Gv)^k{\bf1}(z)$. This follows by integrating ordered occupation times for the continuous-time walk with the attached exponential holds and using the Markov property. Its occupation kernel equals $G$. The uniform norm bound ensures convergence. Poisson summation in the logarithm now weights each nonconstant term by $u e_K(z)$, collapsing the first Green kernel by $G e_K=1$ on the support. The linear term cancels, the quadratic is as displayed and $\sum v=O_\rho(M)$ controls the remaining terms.

Taking $t=cB/L$ and $h=g_0(1-2\varepsilon)m$ gives
$$
 \liminf\frac{-\log P(C_N)}{MB^2/L}
 \ge ch-2g_0 c^2 d\mathcal E(\rho).
$$
Indeed split on the deficit event of Section 3 and apply exponential Markov to its complement. Optimize over $c>0$ and send $\varepsilon$ to zero to obtain $g_0 m^2/(8d\,\mathcal E(\rho))$.

## 5. Recovering the full capacity

For clarity, the supremum of $m^2/\mathcal E(\rho)$ over these interior tests is exactly the capacity in the question. Cauchy–Schwarz in Dirichlet energy gives the upper bound. For the converse, here are details including the support restriction. In the Hilbert completion of smooth compactly supported functions with squared norm $\tfrac12\int|\nabla f|^2$, project zero onto the closure of functions $\ge1$ near $D$. Its squared distance is the stated capacity $C_D$ by clipping at one and mollifying inside the available margin. It is positive by the Sobolev inequality. Write $h_D$ for the minimizer. The distribution $\mu=-\Delta h_D/2$ is positive by nonnegative variations and supported on $D$ by variations away from it, hence a finite measure. For a fixed smooth compact cutoff equal to one near $D$, its pairing with $\mu$ is at least $C_D$ by the projection inequality. Conversely approximate the minimizer by functions $\ge1$ near $D$ to see that $C_D\ge\mu(D)$. Thus $\mu(D)=C_D$, with squared dual energy norm $C_D$.

Cover $D$ by finitely many interior neighborhoods and Lipschitz graph charts. Use a nonnegative smooth partition of unity with supports compactly contained in these neighborhoods to split $\mu$. Each part has finite energy, by positivity of the Newtonian kernel and domination by $\mu$. The identification with the squared dual norm follows by Fourier transform, or by integrating the heat kernel up to infinite time and using monotone convergence on positive measures. Translate each boundary piece a small distance in its local inward graph direction, leaving interior pieces fixed. Its translated compact support now lies in $\Omega$. Translations converge strongly in the dual energy norm by the Fourier representation, as does mollification. Mollify with radii small enough to keep the translated supports inside. These positive smooth densities have mass $C_D$ and energy tending to $C_D$, proving the reverse bound.

This completes the coefficient calculation. The argument uses a fixed loss in (3) and only sends the shift fraction $\varepsilon$ to zero after taking the large-$N$ limit. It does not identify the finer window rate.

## 6. A direct rederivation of the known direction

For completeness I rederive the other inequality, already in Li and Shi (0.12). I use their idea of tilting with a capacitary test function, here with a single Poisson cloud and a Hölder estimate for returning to the original measure.

Take smooth compactly supported $h$ equal to one near $D$, put $h_N(x)=h(x/N)$ and enlarge $K$ from §1 to enclose its support well inside. Let $P_0$ denote the discrete one-step operator. Put
$$
 \alpha=B/(4L),\qquad f=1+\alpha h_N,\qquad
 V=(I-P_0)f/f,\qquad Z=\sum_x V(x)\ell_x,\qquad
 \Lambda(s)=\log E e^{sZ}.
$$
All divisions are pointwise. The potential is supported inside $K$ on $O_h(N^d)$ sites, with supremum $O_h(\alpha N^{-2})$ by Taylor expansion. As in §4, $\|G|V|\|_{\infty\to\infty}=O_h(\alpha)$, using multiplication by $|V|$. Thus all the series below converge absolutely for fixed bounded $s$ at large $N$. In particular the one-walk exponential moment at $s=1$ equals
$$
 (I-GV)^{-1}{\bf1}=f
$$
because $G(I-P_0)h_N=h_N$ by telescoping and transience.

Tilt by $e^{Z-\Lambda(1)}$. The cloud remains Poisson with intensity multiplied on each path by the exponential of its individual integrated potential. This follows directly by expanding in the Poisson count. Its mean occupation at $x\in D_N$ is $u f(x)^2$. Indeed split a single trajectory at the time at which its occupation is counted. The earlier part has weighted occupation kernel $G_V=(I-GV)^{-1}G$ by the ordered expansion, and the later part contributes $f(x)$. Summing the starting intensities gives $u f(x)$ for the earlier part by symmetry of $G_V$ and $G e_K=1$ on the support of $V$ and at $x$.

Given that a tilted trajectory hits $x$, the mean time spent there equals $G_V(x,x)$ by the same splitting after first hit, dividing the future weighted occupation $G_V(x,x)f(x)$ by $f(x)$. Moreover
$$
 |G_V(x,x)-g_0|
 \le\frac{\sum_y G(x,y)^2|V(y)|}{1-\|G|V|\|_{\infty\to\infty}}
 =O_h(\alpha/N).
$$
For this bound dominate the terms after the first Green factor by powers of the symmetric matrix $|V|^{1/2}G|V|^{1/2}$ on the support. Its norm is at most the row-sum bound for $G|V|$ by similarity there. The squared Green kernel sums to $O_h(N)$ or less over the support for every $d\ge3$.

The number of paths hitting $x$ is therefore Poisson of mean $u f(x)^2/G_V(x,x)=2L+B+o(1)$ uniformly on $D_N$. The hit events are positively associated, since they increase in the independent Poisson counts classified by the exact subset of $D_N$ visited. Hence under the tilt,
$$
 -\log P_{\rm tilt}(C_N)\le O_h(N^d e^{-2L-B})=O_h(M/L).
$$

Finally, by §4 with a signed potential,
$$
 \Lambda(s)=u s\sum_x V(x)+u s^2 \langle V,GV\rangle+O_{h,s}(u M\alpha^3).
$$
In the quadratic term one may replace $V$ by $\alpha(I-P_0)h_N$ at cost $O_h(M\alpha^3)$ before multiplication by $u$, by the same absolute row-sum bounds and $\|f-1\|_\infty=O_h(\alpha)$. The replacement gives $\alpha^2\langle h_N,(I-P_0)h_N\rangle$, with the bracket divided by $M$ tending to $(2d)^{-1}\int |\nabla h|^2$ by the nearest-neighbor difference formula. For fixed $s>1$ Hölder now gives
$$
 -\log P(C_N)
 \le\frac{-s\log P_{\rm tilt}(C_N)+\Lambda(s)-s\Lambda(1)}{s-1}.
$$
The linear terms cancel. Dividing by $MB^2/L$ bounds the limsup by $s\,g_0(8d)^{-1}\tfrac12\int|\nabla h|^2$. Let $s\downarrow1$ and minimize over $h$. This recovers the matching bound with the same capacity convention.

## Reproduction

Run `python -B -X utf8 check.py` with the Python 3 standard library in this directory. See the [check](check.py), [saved output](check_output.txt) and [redacted research summary](log.md). The check tests particular steps only.
