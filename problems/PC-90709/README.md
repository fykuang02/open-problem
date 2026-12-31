# One near-critical parameter per volume and analytic limits of the rescaled tail

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90709](https://openrsi.foundation/openrsi-physics/commons/p/PC-090709/) · [Research log](log.md) · [Check](check.py) · [Output](check_output.txt)

OpenAI Codex assisted with source comparison, derivation, writing and verification. Research note for expert review.

Consider nearest-neighbor Bernoulli bond percolation on $\mathbb Z^6$. Write $S=|C(0)|$, $T_n(p)=\mathbb P_p(S\ge n)$, $L_n=1+\log n$. The [proposal #5713](https://github.com/OpenRSI-Foundation/physics-commons/issues/5713) asks whether $\sqrt n T_n(p_c)\asymp L_n^{2/7}$. We give a change of the parameter at which the tail can be tested, and a restriction on possible scaling profiles.

**Diagonal equivalences.** Take any one prescribed $q_n\in(0,1)$ per volume. It can be on either side of $p_c$, and need not be monotone. In each row the property at $p=p_c$ for all large $n$ is equivalent to the same property evaluated only at $p=q_n$, under the indicated restriction.

| Property | Allowed size of $\sqrt n\,\lvert q_n-p_c\rvert$ |
|---|---|
| $\sqrt n T_n(p)\asymp L_n^{2/7}$ | $O(1)$ |
| $\sqrt n T_n(p)=L_n^{2/7+o(1)}$ (Milestone 3) | $o(\sqrt{\log L_n})$ |
| $\sqrt n T_n(p)\le C L_n^\gamma$ for some finite $\gamma$ (Milestone 2) | $O(\sqrt{\log L_n})$ |

One may in particular work strictly below criticality with $q_n=p_c-c/\sqrt n$ for large $n$. This table alone gives no unconditional numbered milestone.

**Profiles.** Under the first row's two-sided estimate, the functions
$$
 G_n(z)=\frac{T_n(p_c+z/\sqrt n)}{T_n(p_c)}
$$
are relatively compact for locally uniform convergence on the complex plane. Each subsequential limit is entire, positive and nondecreasing on the real axis, of the form
$$
 G(z)=e^{-Iz^2/2}\int_{\mathbb R}e^{zu}\,\mu(du),\qquad
 I=\frac{12}{p_c(1-p_c)},                                          \tag{1}
$$
with $\mu$ a probability having all exponential moments. Thus $(\log G)''(t)\ge-I$ for real $t$. The factor 12 comes from padding an exploration and carries no universality claim. No uniqueness of the limiting profile is proved.

### Stopped exploration and a two-way bound

We build on [Huai-Ming Yu #14436](https://github.com/OpenRSI-Foundation/physics-commons/issues/14436), in particular the [truncated exploration comparison in §4](https://github.com/hmyuuu/OP/blob/e0b79c752397cf79e6c1f5da95ea3d1b997a78e2/problems/pc-090709-essam-gaunt-guttmann-logarithm-upper-critical-dimension/proof.md), and the decision-tree approach discussed by [Hutchcroft, §§1.2 and 3](https://arxiv.org/pdf/2106.06400). The change here is to compare **tails in both directions** using the largest normalized tail at earlier volumes, then recover that envelope from diagonal observations. No estimate of a triangle diagram is assumed.

In fact fix any $p\in(0,1)$ in place of $p_c$. Explore the origin cluster, testing unqueried bonds from discovered vertices to undiscovered ones in deterministic order until exhaustion or discovery of $n$ vertices. The number $J$ tested is at most $12(S\wedge n)$. The queried bits are fresh at each step. For $F_n(r)=\mathbb E_r(S\wedge n)$ on a compact interval inside $(0,1)$,
$$
 |(\log F_n)'(r)|\le C\sqrt n.                                      \tag{2}
$$
Indeed, differentiate the finite stopped transcript probabilities. Their logarithmic derivative is the sum of centered tested bits divided by $r(1-r)$, with second moment $\mathbb E_r J/[r(1-r)]$ by martingale orthogonality. Apply Cauchy–Schwarz and $(S\wedge n)^2\le n(S\wedge n)$.

Pad the queried sequence with independent unused bits of the same law to length $12n$. The event $E_n$ of reaching $n$ now depends on this many iid Bernoulli variables. Write $\mathbf P_r$ for their product law. For $r,s$ in a small fixed neighborhood of $p$, Cauchy–Schwarz on $E_n$ gives
$$
 T_n(r)^2\le T_n(s)\,B^{12n} T_n(v),\qquad
 B=\frac{r^2}{s}+\frac{(1-r)^2}{1-s}
 =1+\frac{(r-s)^2}{s(1-s)},\qquad v=\frac{r^2}{sB}.                 \tag{3}
$$
Indeed the squared likelihood ratio times $\mathbf P_s$ is exactly $B^{12n}\mathbf P_v$. If $\sqrt n |r-p|,\sqrt n|s-p|\le M$, then $|v-p|\le C M/\sqrt n$ by smoothness. The neighborhood can be fixed so all these parameters stay on one compact subinterval. Hence by (2),
$$
 n T_n(v)\le F_n(v)\le e^{CM}F_n(p).                               \tag{4}
$$

### Recovering the envelope

For fixed $b\ge0$ put
$$
 a_j=\sqrt j T_j(p)/L_j^b,\quad d_j=\sqrt j T_j(q_j)/L_j^b,\quad
 A_n=\max_{j\le n} a_j,\quad D_n=\max_{j\le n} d_j .
$$
Since $F_n(p)=\sum_{j\le n} T_j(p)\le 2\sqrt n L_n^b A_n$, (3)–(4) with $(r,s)$ either ordering of $(p,q_n)$ give
$$
 a_n^2\le K_n d_n A_n,\qquad d_n^2\le K_n a_n A_n,\qquad
 K_n=C\exp(C n|p-q_n|^2).                                        \tag{5}
$$
Here and below enlarge $C$ for the finitely many terms outside the fixed neighborhood, which is possible for any sequence tending to $p$ in the table. At an index $j\le n$ attaining $A_n$, we have $a_j=A_j=A_n>0$. Cancel that factor in (5). The reverse estimate follows from the second inequality, so
$$
 A_n\le (\max_{j\le n}K_j)D_n,\qquad
 D_n\le (\max_{j\le n}K_j)^{1/2} A_n.                              \tag{6}
$$
In particular no monotone comparison between $q_j$ and $q_n$ was needed.

For the first row take $b=2/7$. A bounded envelope on either side transfers by (6), then (5) transfers the pointwise lower bound. In the second row $\max_{j\le n}K_j=L_n^{o(1)}$, since any fixed power $L_j^\epsilon$ bounds all sufficiently late terms. The upper envelopes are likewise $L_n^{o(1)}$ once either side has that upper bound. Equation (5) now transfers the matching lower exponent. In the last row take $b=0$ and use that the maximum cost grows only polylogarithmically. This proves all three statements. It leaves open a transfer of the first milestone's lower bound alone without an upper envelope of suitable order.

### Analytic restrictions in the bounded window

Assume the first row at $p=p_c$. The only quantitative input needed here is $F_n(p)\le C n T_n(p)$, immediate from that row. The polynomial continuation of $T_n$ is given by the padded bits. If $w=p+z/\sqrt n$, then by taking absolute values termwise
$$
 |T_n(w)|\le (|w|+|1-w|)^{12n}
 T_n\left(\frac{|w|}{|w|+|1-w|}\right).
$$
For $|z|\le M$ and $n$ sufficiently large the sum of moduli is at most $1+C M^2/n$, by expanding in the imaginary part with both real parts positive. The real parameter in the last display is within $CM/\sqrt n$ of $p$. Equation (2) bounds the ratio $|G_n(z)|$ by $C\exp(C(M+M^2))$ there. Montel's theorem gives the asserted compactness.

Let $H_n$ be the total number of open bits including padding, and
$$
 U_n=\frac{H_n-12np}{\sqrt n\,p(1-p)}
$$
under $\mathbf P_p$. Exponential tilting of this binomial product gives
$$
 \mathbb E[e^{tU_n}\mid E_n]
 =\left((1-p+pe^\theta)e^{-p\theta}\right)^{12n}
 \frac{T_n(p e^\theta/(1-p+pe^\theta))}{T_n(p)},\quad
 \theta=\frac{t}{\sqrt n\,p(1-p)}.
$$
Here the expectation denotes conditioning the original bits on $E_n$. For each fixed real $t$, the prefactor tends to $e^{It^2/2}$ and the tilted parameter is $p+t/\sqrt n+O_t(n^{-1})$. On a subsequence with profile $G$, the right side tends to $e^{It^2/2}G(t)$. Taking $t=\pm1$ gives tightness of the conditional laws, and bounds at larger positive and negative tilts give uniform integrability for every exponential. A further weak limit $\mu$ thus gives (1) on the real line and by analyticity everywhere. Positivity follows from (1), monotonicity from real percolation coupling, and the curvature inequality from convexity of the log moment generating function. The check uses exact probabilities of padded decision events to test (3) and the tilting identity.

## Reproduction

Run `python -B -X utf8 check.py` in this directory with Python 3.11 or later. Only the standard library is needed. This finite check does not certify the asymptotic proof.
