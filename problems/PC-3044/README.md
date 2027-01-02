# An overlap budget for mobile precursors and fresh extended responses

[Nishikawa and Berthier](https://arxiv.org/pdf/2307.08110) define a species-sensitive collective overlap in Eq. (2) and visualize low-barrier clusters in Fig. 3. An exchange in an active patch may be rapidly undone and leave no structural response. Conversely, the same site can be relaxed many times. I derive nonnegative response weights adding exactly to the measured overlap loss, including returns. A second bound uses a static cavity observable, related to the length-time question studied by [Montanari and Semerjian](https://arxiv.org/abs/cond-mat/0603018).

The result is for a continuous-time nearest-neighbor Metropolis convention with a Poisson clock of rate $1/3$ on each undirected edge, one attempted move per site per unit time on average. Equal-label proposals do nothing. It is an analytical partition with a finite test. It does not report the unknown low-temperature fractions.

## From a bond impulse to the alpha-time budget

Let $m$ be the number of sites. At fixed counts $p_1m=0.30m$, $p_2m=0.45m$, and $0.25m$ vacancies, let $\pi$ be the equilibrium Gibbs distribution. Use precisely the energy in the question, summing $(n_i-\ell_i)^2$ over occupied sites with targets 3 and 5. For a state $x$ and edge $e$ write $x^e$ for the swap. For distinct labels let
$$
 c_e(x)=\tfrac13\min(1,\exp[-(H(x^e)-H(x))/T])
$$
and otherwise set $c_e=0$. Write $-A$ for the generator and $P_s=e^{-sA}$ for its semigroup. For $F_{ia}(x)={\bf1}_{x_i=a}-p_a$, $a=1,2$, use the summed squared norm over states with weight $\pi$ and over both indices. Put $v=\sum_a p_a(1-p_a)=0.4575$. Then
$$
 Q(t)=\frac{\langle F,P_t F\rangle}{m v}
     =\frac{\|P_{t/2}F\|^2}{m v}.
$$
Indeed the overlap baseline per initially occupied site is $(p_1^2+p_2^2)/0.75=0.39$. Reversibility gives the second equality. Differentiate $\|P_s F\|^2$ and use the Dirichlet form. With
$$
 d_{ie}(x,s)=\sum_{a=1}^2[P_s F_{ia}(x^e)-P_s F_{ia}(x)]^2,
 \qquad D_e=\sum_i d_{ie}
$$
one obtains
$$
 1-Q(t)=\frac1{m v}\int_0^{t/2}\!\!ds\,
 \mathbb E_\pi\sum_e c_e(x) D_e(x,s). \tag{1}
$$
$D_e$ compares two conditional mean profiles at age $s$ after forcing or withholding one move. It suppresses a fast reversible exchange once its two conditional profiles have become indistinguishable. The time variable here is a response lag, not the observed time of a unique triggering event.

## An explicit partition

Choose the time window $w$, a spatial radius $R$ from an independently defined point-to-set measurement, an integer barrier cutoff $b>0$ and constants $\alpha_0,\alpha_1\in(0,1)$ **before** evaluating responses. Use graph distances and take $1\le R<L/4$. A low move has $|\Delta H|<b$. A specific mobile precursor rule is as follows:

* In the equilibrium history on $[-w,0)$ find two accepted state-changing low moves, on distinct edges sharing one site, with their edges contained in the radius-$R$ neighborhood of $e$. Require that the later edge touch the proposed edge $e$. This three-site rule excludes isolated dimer reversals. It can be strengthened to longer chains with specified net displacement. Denote the event by $M_e$.
* Use the following extended-response rule $B_e(x,s)$ when $D_e>0$: at least a fraction $\alpha_0$ of $D_e$ lies at sites at distance at least $R/2$ from $e$, and
$$
 \frac{D_e^2}{\sum_i d_{ie}^2}\ \ge\ \alpha_1 |\{i: \operatorname{dist}(i,e)\le R\}| .
$$
This participation criterion rejects a narrow footprint consisting only of a few distant large responses. Set $B_e$ false at zero weight.

Insert in (1) successively the indicators of $M_e$, $M_e^c B_e$ and $M_e^c B_e^c$, including the history in the equilibrium average. They give the **propagated**, **fresh extended** and **unresolved** budgets. Each divided by $1-Q(t)$ is a fraction of structural loss at that same time. For example a propagated fraction above one half certifies dominance under this convention, even assigning every unresolved event to the alternative. Report the unresolved fraction and repeat across predeclared marker windows. One can separately require $M_e$ to predate the proposed exchange by a nonzero delay and record the share reaching beyond $R/2$.

The partition is exact because, given $x$, the future transition laws do not depend on the history. Reversibility permits independent histories simulated backward from a sampled $x$. For measuring (1) without squaring a noisy difference, generate two independent pairs of conditional continuations from $(x^e,x)$. The product of their two indicator differences, summed over species, has conditional mean $d_{ie}$. Coupling within each pair can reduce variance. Sampling $s$ uniformly on $[0,t/2]$ and $e$ uniformly among $3m$ bonds requires the multiplier $3t/(2v)$ for $c_e D_e$ and also for its history-marked version. The nonlinear footprint **classification** separately needs accurate conditional means. With simultaneous intervals for the means, assign uncertain classifications to both possible bounds, or use independent convergent estimates away from threshold ties. The unbiased product alone does not remove classification error.

These are operational response contributions. A fresh broad *mean* response need not correspond to a simultaneous compact rearrangement on an individual trajectory. A mobile precursor may be incidental. Comparing against randomized histories with matched local statistics can probe this ambiguity. The two labels do not prove either microscopic theory.

## A static lower bound on distant contributions

For each probe $i$ let $\mathcal O_i$ be all labels outside its radius-$R$ ball. Write $g_{ia}=\mathbb E_\pi[F_{ia}\mid\mathcal O_i]$ and
$$
 p_R=\|g\|^2/(mv),\qquad
 k_R=\frac1{2mv}\mathbb E_\pi\sum_{i,e,a} c_e(x)[g_{ia}(x^e)-g_{ia}(x)]^2 .
$$
The former is the normalized cavity overlap of two independent equilibrium interiors with that same exterior, retaining the global composition constraint. The latter needs only static conditional means and a one-swap test. Let $W_R$ be the part of (1) counting only probe-edge pairs with at least one endpoint of $e$ outside the ball of $i$. Then
$$
 W_R\ \ge\ \frac{4\,[p_R-\sqrt{p_R Q(t)}]_+^2}{t k_R}. \tag{2}
$$
Use zero when $k_R=0$. Indeed $\langle g,F\rangle/(mv)=p_R$ and $\langle g,P_{t/2}F\rangle/(mv)\le\sqrt{p_R Q(t)}$. The difference is the integral of $\langle g,A P_s F\rangle/(mv)$. Internal swaps leave $g_{ia}$ unchanged. Cauchy–Schwarz over time and the restricted Dirichlet form bounds the absolute integral by $\sqrt{t k_R W_R}/2$. This proves (2). It excludes purely short-range response if $Q(t)<p_R$. It does not identify the precursor type by itself.

One can isolate an explicitly low-barrier distant budget. A distant exchange in (2) is at distance at least $R$ from the probe. Cap that distance at $r\ge R$ and write $B_r$ for the maximum number of sites within $r$ of an edge. The weight in this truncated range from $|\Delta H|\ge b$ is at most
$$
 \frac{2t B_r}{v}\,e^{-b/T}. \tag{3}
$$
For each edge the equilibrium accepted flux of downhill changes of magnitude at least $b$ equals that of the corresponding uphill changes by detailed balance. Together they cost at most $2e^{-b/T}/3$. Also $d_{ie}\le2$. Insert these bounds into (1). Subtract from (2) the right side of (3), the measured weight beyond $r$, and the weight at distances $[R,r]$ from low moves without a marker. The positive part is a lower bound on the propagated contribution reaching distance at least $R$ from low moves. In contrast to a bound counting every distant event in the system, the Arrhenius error is local at fixed $r$. It can still be vacuous for a large alpha time.

## Finite test and unresolved physical question

The script freezes the exterior of a four-site plaquette in a periodic sample with the specified global counts. It enumerates its 12 states, computes the response integral, and separates a stricter history marker (the first two state changes backward must be low, adjacent and distinct, with the most recent touching the probe bond). It evaluates (2) with the exterior of each **single-site pair neighborhood** specified in the code, using the cavity's own centered observables and variance normalization. This tests the identities in a nonuniform reversible equilibrium without fitting trajectories. The example does not measure dominance in the bulk. Evaluating the three budgets on equilibrated samples approaching $T\simeq0.24$ and testing marker robustness remain open.

## Research record

[PC-3044](https://openrsi.foundation/openrsi-physics/commons/p/PC-003044/) · Partial result · External review pending

Feng-Yuan Kuang (Huazhong University of Science and Technology). Prepared with OpenAI GPT-6 via Codex.

**Reproduction.** From this directory run `python -I -B -X utf8 check.py` under Python 3.11 or later with NumPy. NumPy enumerates a 12-state cavity with the specified global fractions and checks the three-way partition and the static lower bound at three times.

[Program](check.py) · [Recorded output](check_output.txt) · [Research log](log.md)
