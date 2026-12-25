# PC-13987 · A fixed-window limit and a separate finite-size mode test

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-013987/) · [Review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/6437#issuecomment-8031167251)

**Scope of the theorem.** First hold $0<a\le b<\infty$ and all physical parameters fixed, then let $N$ tend to infinity. In the vacuum plus single-excitation, open-ended model with bounded detunings, fixed nonzero collective coupling and fixed positive pump and drain rates, the drain population satisfies
$$
       c_{a,b}/N^2\le p_N(t)\le C_b/N^2\qquad(a\le t\le b)
$$
for all sufficiently large $N$, uniformly in the disorder. It is also $o(N^{-1})$ uniformly up to $T_N=o(N^{1/6})$. The same fixed-window bounds survive disorder and time averaging. The result excludes a positive asymptotic $1/N$ coefficient **in that order of limits only**.

At $a=1000,\ b=2000$ the upper estimates below become informative many orders of magnitude beyond $N=1000$. They do not determine a crossover, an effective slope on the plotted sizes, or which eigenmodes carry the observed finite-size signal. Nor do they contradict a closed-chain $1/N$ plateau when the infinite-time limit is taken first. A [separate numerical test](finite.md) examines the original parameters at $N=100,300,1000$, resolving the closed-system spectral subspaces in the **open-system** signal with interference and reinjection retained. That diagnostic is exploratory.

## 1. Injection, propagation and the two end factors

In a rotating frame the cavity energy is zero. The chain has $|E_i|\le W/2$ and real nearest-neighbor hopping of magnitude $|J|$. Write $\eta,\gamma$ for the injection and drain rates, respectively. Put
$$
 A=-\mathrm i H_{\rm chain}-\tfrac{\gamma}{2}|N\rangle\langle N|,\quad
 B=\begin{pmatrix}A&-\mathrm i g\mathbf 1/\sqrt N\\
 -\mathrm i g\mathbf 1^T/\sqrt N &0\end{pmatrix},\qquad
 K(s)=\langle N|e^{sB}|1\rangle,
$$
where $g=g_c$ is real and $\mathbf 1$ is the unnormalized all-ones column. Both propagators are contractions, since their generators have negative semidefinite Hermitian parts. In this projected model injection acts only from vacuum. The excited density block evolves by $R\mapsto BR+RB^\dagger$ plus $\eta v|1\rangle\langle1|$, where $v$ is the vacuum probability. Thus from $v(0)=1$,
$$
 p_N(t)=\eta\int_0^t v(t-s)|K(s)|^2ds,\qquad v'=-\eta v+\gamma p_N .
$$
The population is the observable plotted as current in [Botzung et al., Eqs. (9)–(10), Fig. 4(a)](https://arxiv.org/abs/2003.07179). The extraction flux in particles per unit time is $\gamma p_N$.

Let $U(s)=e^{sA}$, $G(s)=(e^{sB})_{cc}$ at the cavity index $c$, $f_L(s)=\mathbf1^T U(s)|1\rangle$ and $f_R(s)=\langle N|U(s)\mathbf1$. Duhamel expansion against $A\oplus0$ at the first entry into and last exit from the cavity gives, with causal convolution,
$$
           K=U_{N1}-\frac{g^2}{N}f_R*G*f_L .                          \tag{1}
$$
Intermediate cavity visits remain in $G$. In particular $|G|\le1$ without a polariton or weak-coupling approximation.

## 2. Explicit elementary upper estimate

The sum of absolute values in a row or column at distances at least $d$ is at most
$$
 \sum_{\ell\ge d}\frac{(2|J|s)^\ell}{\ell!}
 \le \exp(2e|J|s-d).
$$
In the hopping expansion, a path has at most two choices per hop. All intervening diagonal propagators have modulus at most one. Weight each summand by $e^{\ell-d}\ge1$ to obtain the last bound. At an end of the chain take $x=|J|s$ and $d=\lceil 2ex\rceil+1$. The first $d$ entries contribute at most $\sqrt d$ by contraction. With $y=(1+x)^{-1/2}$ this gives
$$
 \frac{|f_{L,R}(s)|}{\sqrt{1+x}}\le
 \sqrt{2e-(2e-2)y^2}+e^{-1}y
 \le\sqrt{2e\left(1+\frac{e^{-2}}{2e-2}\right)}< C=\frac52.
$$
The penultimate step is Cauchy–Schwarz. Over $[0,T]$ put $M=\sup|K|$, $P_T=\sup p_N$. The integration triangle in (1) gives
$$
 M\le e^{2e|J|T-N+1}+\frac{B_T}{N},
 \qquad B_T=\frac{C^2g^2}{2}T^2(1+|J|T).                             \tag{2}
$$
Thus $M\le R_T/N$ with $R_T=B_T+1$ whenever $N-1-\log N\ge 2e|J|T$. This is a computable threshold since the left side increases for $N>1$. For $T_N=o(N^{1/6})$, (2) yields $M=o(N^{-1/2})$.

The integrated injection is at most $1+\gamma TP_T$ by the vacuum equation. Also $v(t)\le1$ and, more sharply, $v'\le\gamma-(\eta+\gamma)v$ since $p_N\le1-v$. Consequently
$$
 \begin{aligned}
 P_T&\le S_T M^2,\qquad
 S_T=\frac{\eta\gamma T}{\eta+\gamma}+
          \frac{\eta^2}{(\eta+\gamma)^2},\\
 P_T&\le\frac{M^2}{1-\gamma TM^2}\quad(\gamma TM^2<1).
 \end{aligned}                                                       \tag{3}
$$
The first inequality uses the exponential integral extended to infinity for its decaying part. Thus one explicit fixed-window constant is $C_b=S_b R_b^2$. For the growing-window result the second inequality is essential. Its denominator tends to one.

## 3. Lower estimate and what it counts

Put $D=W/2+2|J|+\gamma/2$, $h=\min(a,\log(3/2)/(D+|g|))$, and $L_0=g^2h^2/32$. Both the induced row and column norms of $A$ are at most $D$, and $\|B\|_2\le D+|g|$. Each of $f_L,f_R,G$ equals one at zero. For durations summing to $s$ the product differs from one by at most $e^{(D+|g|)s}-1$, by bounding all the nonconstant terms of the three exponential series. Thus for $s\le h$ the real part of their convolution is at least $s^2/4$. For $h/2\le s\le h$ the cavity term in (1) has modulus at least $2L_0/N$.

One sufficient direct-path test is $N\exp(2e|J|h-N+1)\le L_0$. A sharper one is
$$
                 N (|J|h)^{N-1}/(N-1)!\le L_0 .                   \tag{4}
$$
Indeed for the matrix element from $j$ to $N$ cut the bond $(j,j+1)$ and apply Duhamel at the first crossing from the left piece to the right. The integrand is bounded by $|J|\,|U_{N,j+1}(s-u)|$ since the left subchain propagator is contractive. Iterate from $j=1$ through $N-1$ to obtain the factorial bound. The ratio of the left side of (4) at successive sizes is $(N+1)|J|h/N^2$, less than one for all $N\ge2$ by the choice of $h$.

Either test gives $|K(s)|\ge L_0/N$ throughout that short age interval. Since $v(t-s)\ge e^{-\eta(t-s)}$, we obtain
$$
 p_N(t)\ge \frac{\eta h L_0^2}{2N^2}e^{-\eta t},\qquad
 c_{a,b}=\frac{\eta h L_0^2}{2}e^{-\eta b}.                         \tag{5}
$$
For $a<b$ the time-averaged coefficient can be increased to $h L_0^2(e^{-\eta a}-e^{-\eta b})/[2(b-a)]$. This is a bound from histories in which vacuum survives until a very late first injection and propagation lasts only $h/2$ to $h$. It is extremely weak for a late window. It does not claim that these histories are typical, or that a particle injected at time zero retains this lower bound at late times. In particular it is **not** a pointwise lower bound on the closed-chain transition probability.

For comparison, replacing $v$ by $e^{-\eta t}$ in the fixed-window formula for $p_N$ incurs at most $\gamma b S_b R_b^4/N^4$ once the direct upper threshold holds. Indeed $0\le v(t)-e^{-\eta t}\le\gamma P_b/\eta$ by the vacuum equation. Again this estimate alone does not justify neglecting reinjection at the measured sizes.

## 4. Numerical size of the rigorous estimates

Take $|J|=1,\ g=30,\ W=10,\ \eta=\gamma=0.05$, $a=1000$, $b=T=2000$. Equations (2) and (3) have
$$
 B_T=22\,511\,250\,000\,000,\quad R_T=B_T+1,\quad S_T=50.25,\quad
 C_b=50.25R_T^2\simeq 2.54645\times10^{28}.
$$
Here are sufficient thresholds for the stated formulas, not estimated physical crossover lengths. A probability bound becomes nontrivial when it is below one. The stronger comparison with $1/N$ is shown separately.

| Test | Sufficient $N$ beginning at |
|---|---:|
| Direct exponential in (2) below one | 10,875 |
| Direct exponential at most $1/N$ | 10,884 |
| Cavity term $B_T/N$ below one | 22,511,250,000,001 |
| $C_b/N^2<1$ | 159,576,025,524,726 |
| Positive denominator in (3) using $R_T/N$ | 225,112,500,000,011 |
| Fraction in (3) below one using $R_T/N$ | 226,235,262,575,968 |
| Fraction in (3) below $1/N$ | $N>R_T^2+100$, about $5.068\times10^{26}$ |
| Lower bound by the original exponential tail | 9 |
| Lower bound using (4) | 3 |

For the $1/N$ comparison, $N>R_T^2+\gamma T$ implies $N^2>R_T^2(N+\gamma T)$. In (5), $D=7.025$, $h\simeq0.01095111703$, $L_0\simeq0.00337294587$. The pointwise coefficient is about $1.158695\times10^{-52}$ and the time-average coefficient about $1.201498\times10^{-32}$. The small threshold for a positive lower bound does not make the two-sided asymptotic estimate useful at small sizes.

## 5. A stronger upper bound still leaves a large gap

Here is a refinement for the specified parameters. From either end measure the distance $X=0,1,\ldots$ in sites and use the diagonal weight $e^{\mu X}$ with $\mu=0.3$. The Hermitian part of $e^{\mu X}Ae^{-\mu X}$ is bounded above by $\alpha I$ with $\alpha=2|J|\sinh\mu$. Its off-diagonal absolute row sum is at most $\alpha$, and its diagonal is nonpositive. The weighted propagator norm is therefore at most $e^{\alpha t}$. Use $A^T=A$ for the row estimate. The direct term is at most $e^{\alpha T-\mu(N-1)}$, at most $1/N$ for $N\ge4089$. By Cauchy–Schwarz the absolute end tail at distances $\ge d=4100$ is at most
$$
 \rho=\frac{e^{\alpha T-\mu d}}{\sqrt{1-e^{-2\mu}}}<10^{-5}.
$$
Use $\|f_L\|_\infty\le\sqrt d+\rho$. To estimate $f_R$ evolve the column of ones on just the last $d$ sites, truncated to the actual chain if shorter. Since $\partial_t\|U(t)x\|^2=-\gamma|(U(t)x)_N|^2$, it follows that $\|f_R\|_{L^2(0,T)}\le\sqrt{d/\gamma}+\rho\sqrt T$. In (1) use $|(G*f_L)(s)|\le s\|f_L\|_\infty$ and Cauchy–Schwarz. Thus $M\le R'/N$ from $N=4089$, where
$$
 1+g^2(\sqrt{d/\gamma}+\rho\sqrt T)(\sqrt d+\rho)\sqrt{T^3/3}
     < R'=852\,300\,000\,000 .
$$
Even this gives $P_T<1$ by the first bound in (3) only from $N=6\,041\,718\,987\,383$. The fraction in (3) is below $1/N$ for $N>(R')^2+100$. These constants do not resolve the transition between the two scaling regimes.

## Reproduction and background

Run `python -I -B -X utf8 constants.py` for the [arithmetic](constants.txt). The [original local checks](check.py) test the two-insertion identity and renewal step. For finite-chain data, numerical limitations and the exact commands see [the separate note](finite.md). Related background includes [long-range hopping](https://arxiv.org/abs/2010.08060) and [random arrowhead matrices](https://arxiv.org/abs/2105.08444). The [work log](log.md) records what changed in this version.
