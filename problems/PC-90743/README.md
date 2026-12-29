# All real local-density moments and a large-deviation law near the Bethe mobility edge

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-90743](https://openrsi.foundation/openrsi-physics/commons/p/PC-090743/) · Research extension · Not independently refereed

## Result and hypotheses

For the model in [proposal #5753](https://github.com/OpenRSI-Foundation/physics-commons/issues/5753), fix sufficiently large $K$ and $t=2/(K\log K)$, take the infinite-tree boundary value first, then let $E\uparrow E_c$ outside the exceptional null set. Write
$$
 D=\pi^{-1}\Im G(E+i0),\qquad L=-\mathbb E\log D.
$$
Here is a consequence **conditional on the estimates** of [A-rated #6881](https://github.com/OpenRSI-Foundation/physics-commons/issues/6881), including its [stated dependence](https://github.com/wwwbxy123/physics-commons-solutions/blob/25c166ad30e29b194c2e68a2417eaee6591d4830/pc-90743/PROOF.md) on [Aggarwal and Lopatto v1](https://arxiv.org/abs/2503.08949v1). The earlier result supplies the leading typical singularity and a localized-side participation bound. I obtain the following annealed moment and probability limits on the delocalized side:
$$
 \lim L^{-1}\log \mathbb E D^q=-\min(q,1-q),\quad q\in\mathbb R,
 \qquad
 \lim L^{-1}\log\Pr(\log D\ge uL)=-\frac{1+u}{2},\quad -1<u<1.
$$
In fact $\log D/L$ obeys a large-deviation principle at speed $L$ with good rate function
$$
 I(u)=\begin{cases}
 (1+u)/2 & -1\le u\le1,\\
 +\infty & \text{otherwise}.
 \end{cases}
$$
Thus the leading constant for $-\log\mathbb E D^q$ on multiplying by $\sqrt{E_c-E}$ is the #6881 typical constant times $\min(q,1-q)$. This identifies logarithmic rates only. Multifractal and local-density predictions have a long history, including [Tikhonov and Mirlin](https://arxiv.org/abs/1903.07877). For the LDOS tails compare the numerical large-deviation approach of [Biroli, Hartmann and Tarzia](https://arxiv.org/abs/2110.01524), and for moment symmetry see [Gruzberg et al.](https://arxiv.org/abs/1103.4627). The contribution here is a conditional proof from the compactified first moment, root averaging and a two-generation recursion, with no density ansatz.

## Inputs and reduction

Set $Z=tG$, $Y=\Im Z=\pi tD$, $b(Z)=\sqrt Y/|Z+i|$ and $m=\mathbb E b(Z)$. From sections 1, 3, 4 and 6 of #6881 use the uniform bound $\Pr(|Z|>R)\le C/R$, its small positive frequency $\tau$, (13) and the matching typical asymptotic:
$$
 \liminf \tau(-\log m)\ge\pi,\qquad \tau L\to2\pi,\qquad
 \tau^2\sim\frac{-2\lambda_E(1,E_c)}{\lambda_{ss}(1,E_c)}(E_c-E).
$$
The derivatives here use the fractional index $s$ of #6881. Since $\mathbb E\log|Z+i|=O(1)$, Jensen gives $-\log m\le L/2+O(1)$, hence $\log m=-L/2+o(L)$. Keeping $K$ fixed is relevant for all constants.

The useful step is to transfer this compactified moment to the unbounded observable. In the root recursion let $S=\sum_jY_j>0$, $c=\sum_j\Re Z_j$, $B=(V_0-E)/t$. Conditional on the children,
$$
 Y=\frac{S}{(B-c)^2+S^2},\qquad b(Z)^2=\frac{S}{(B-c)^2+(S+1)^2}.
$$
For each $0<q<1/2$ there is a uniform constant with
$$
 \mathbb E_B Y^q\le C_q \mathbb E_B b(Z)^{2q}.
$$
If $S\ge1$ this holds pointwise up to $4^q$. Otherwise restrict the right side to $|B|\le1$ to get a lower bound $c_q S^q(1+|c|)^{-2q}$. For the left side bound the integral of $|B-c|^{-2q}$ by $C_q(1+|c|)^{-2q}$. For bounded $c$ this follows by local integrability and bounded density. For $|c|>2$ split at $|B-c|=|c|/2$ and use Gaussian decay on the inner interval, uniformly for energies in a fixed small neighborhood. This proves the comparison.

Jensen on both sides now gives
$$
 e^{-qL}\le\mathbb E D^q\le C'_q m^{2q}=\exp(-qL+o(L)).
$$
Also $\mathbb E D\le\|\rho\|_\infty$ by root averaging. Log-convex interpolation between any $r<1/2$ with $r>0$ and 1, followed by $r\uparrow1/2$, yields the claimed upper bound for $1/2\le q\le1$. Markov at $q=1/2$ gives the probability upper bound.

## Matching lower rates from resonances

First $\log Y/L\to-1$ in probability. In fact the positive part of $\log Y+L$ has expectation $o(L)$ by Jensen applied to $\log(1+e^{rL}Y^r)$ and the estimate at a fixed $0<r<1/2$. Its signed expectation is constant, so the negative part also has expectation $o(L)$. For any fixed $\epsilon>0$, all $K$ children therefore have $e^{-(1+\epsilon)L}\le Y_j\le e^{-(1-\epsilon)L}$ with probability tending to one. The tail bound on $Z$ allows simultaneous restriction to $|c|\le C_0$ with probability bounded below by $1/2$ for large $L$.

For $-1<u<1$ choose $\epsilon$ so small that $h=(1+u)/2+\epsilon<1-\epsilon$. On this child event, the independent root interval $|B-c|\le e^{-hL}$ has probability at least $c_0e^{-hL}$ by strict positivity of the Gaussian on compact sets. There $S\le e^{-hL}$ eventually and
$$
 D\ge (2\pi t)^{-1}e^{(2h-1-\epsilon)L}\ge e^{uL}
$$
eventually. Letting $\epsilon\downarrow0$ proves the tail lower bound. For $1/2\le q\le1$ use $\mathbb E D^q\ge e^{quL}\Pr(\log D\ge uL)$ and send $u\uparrow1$ **after** the energy limit. The endpoint $q=0$ is immediate.
## A two-generation bound for inverse moments

The previous step gives typical control, but rare small imaginary parts could still dominate negative moments. Write $R=Y^{-1/2}$, and let $R_j,R_{jk}$ be the corresponding variables at children and grandchildren. Set $S_j=\sum_k Y_{jk}$. The same recursion gives $|Z_j|=\sqrt{Y_j/S_j}$ and hence
$$
 R=\frac{|B-\sum_j Z_j|}{\sqrt S}
 \le |B|\min_j R_j+\sum_j \min_k R_{jk}.
$$
In particular a large real side variable cannot simply be treated as an independent heavy-tailed multiplier.

Fix $\delta>0$, set $A=\exp[(1/2+\delta)L]$, and write $F(x)=\Pr(R>Ax)$. We have $F(1)\to0$. For $x^{1/4}\ge K+1$ use $|B|\le x^{1/4}/(K+1)$ and impose the bound $Ax^{3/4}$ on each of the $K+1$ minima. Together these imply $R\le Ax$. The $K$ entries **within** any one minimum are independent by the subtree property. A union bound across minima therefore gives
$$
 F(x)\le C e^{-c x^{1/2}}+(K+1) F(x^{3/4})^K .
$$
For any $m>0$ choose $T$ large enough that for $x\ge T$ the first term is $\le x^{-m}/2$ and $(K+1)x^{-3mK/4}\le x^{-m}/2$, possible since $K\ge2$. For energies sufficiently near the edge $F(1)\le T^{-m}$, so $F(x)\le x^{-m}$ on $[1,T]$. The recursion extends this to $[1,T^{4/3}]$ and by induction to all $x\ge1$. Integration with $m>2r$ gives $\mathbb E Y^{-r}\le C_{r,\delta} A^{2r}$ for each fixed $r>0$. Letting $\delta\downarrow0$ and using Jensen proves the asserted moment exponent for $q=-r$.

For $q>1$, integrate over $B$ with its bounded density and change variable to $(B-c)/S$. This gives $\mathbb E_B Y^q\le C_q S^{1-q}$, since $\int_{\mathbb R}(1+z^2)^{-q}dz<\infty$. Now $S^{1-q}\le Y_1^{1-q}$ supplies the matching upper rate $q-1$ from the inverse moments. The resonant lower bound works for all these $q$ as well. All claims concern fixed exponents as $E$ approaches the edge.

## From tails to a full rate function

Write $U=\log D/L$. For any $\eta>0$ the probability that $U$ lies outside $[-1-\eta,1+\eta]$ decays faster than $e^{-aL}$ for every fixed $a>0$, by Markov at arbitrarily large positive and negative moment orders. A closed set disjoint from $[-1,1]$ is therefore negligible at all exponential rates. For a closed set meeting the interval let $u_0$ be the least point of intersection. Its portion below $u_0-\eta$ is bounded by the same negligible estimate by taking the closed subset at or below this cutoff. For the rest use Markov at $q=1/2$ and then let $\eta\downarrow0$. This proves the closed-set upper bound. For any $-1<u<v<1$, subtract the two tail probabilities at $u$ and $v$. Their strict rate gap gives rate $(1+u)/2$ on $[u,v)$. Approximation from the interior proves the open-set lower bound, including neighborhoods of either endpoint. This proof does not identify the exact endpoint tail probabilities or subleading powers of $L$.

Run `python -B check.py` for exact checks on the conditional transform, the resonance inequalities, the two-generation bound and a grid of exponents. These checks do not verify the input mobility-edge theorem.

Research, derivation, drafting and checks were carried out with OpenAI Codex. See the [research record](log.md), [check program](check.py) and [recorded output](check_output.txt).
