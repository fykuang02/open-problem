# A vertex-distance criterion excluding single-mode runaway near reciprocal wavevectors

Feng-Yuan Kuang (Huazhong University of Science and Technology) · OpenAI GPT-6 via Codex

Partial result for [PC-90918](https://openrsi.foundation/openrsi-physics/commons/p/PC-090918/). Related contributions include [#7910](https://github.com/OpenRSI-Foundation/physics-commons/issues/7910) · [#13351](https://github.com/OpenRSI-Foundation/physics-commons/issues/13351).

For the [problem as proposed](https://github.com/OpenRSI-Foundation/physics-commons/issues/7910), use the printed assignment of the electronic rates to the two phonon occupations throughout. The distinction from exchanging the two vertices is important in [the paired damping proof](https://github.com/yuema137/physics-commons-tasks/blob/3f6891168674219fa80abe90eb4f3fd12d8947aa/results/pc-090918-pc-90918/damping.tex). I extend its estimates to the **smaller** damping near $q=0,\pi$ and bound a phonon observable. The [current-selection analysis](https://arxiv.org/abs/2610.05714) motivates looking at helicity separately from its spin imprint.

## Criterion

Use $g=\gamma_{\rm lat}$, $B=n_B>0$, $a_Q=\Gamma_Q^{\rm em}$, $b_Q=\Gamma_Q^{\rm abs}$, $\delta_Q=g+b_Q-a_Q>0$, $x_Q=\delta_Q/g$. For any complex scalar $\xi$ and one of the two modes $Q$ set
$$
r=N\|A_Q\|_{\rm op}/g,\quad
s=\frac{N\|A_Q-\xi A_{-Q}\|_{\rm op}}{g\sqrt{1+B}},\qquad
d=\frac{r}{\sqrt{1+B}}(|\xi|+s/\sqrt2).
$$
These numbers work for the other mode with $\bar\xi$ because $A_{-Q}=A_Q^\dagger$. At **every** physical joint fixed point, if $s<1$ then
$$
\min_Q x_Q\ \ge\ x_*=
\min\left\{\frac12,\left(\frac{2(1-s)}{\sqrt{d^2+4(1-s)}+d}\right)^2\right\}. \tag{1}
$$
All inputs use the dressed electronic solution of the card, with its causal real part. The estimate does not continue an undressed solution perturbatively.

## A mixed-channel inequality

Write $F=-iG^<$, $H=iG^>$ and $X_E(A)=H(E-\hbar\omega_0)^{1/2} A F(E)^{1/2}$. Then $a_Q=\int\|X_E(A_Q)\|_{\rm HS}^2 dE/(2\pi)$. The spectral sum bound $\int(F+H)\,dE/(2\pi)\preceq I_{2N}$ of #13351 gives, for every constant matrix $A$,
$$
\int \|X_E(A)\|_1\,\frac{dE}{2\pi}\le N\|A\|_{\rm op}.
$$
Indeed the product of the Frobenius norms of the two square roots is at most half the sum of their squared norms. Here the subscript 1 denotes trace norm.

The unit-transmission lemma there gives
$$
\|X_E(A_Q)\|_{\rm op}\le (1+n_{-Q})^{-1/2}.
$$
Exchanging $F,H$ gives the absorption bound $n_{-Q}^{-1/2}$. The opposite label comes from the positive summand $(1+n_{-Q})A_Q^\dagger H(E-\hbar\omega_0)A_Q$ of the high-energy greater self-energy in positive conventions. Thus $a_Q/g\le r/\sqrt{1+n_{-Q}}$ and $b_Q/g\le r/\sqrt{n_{-Q}}$.

Now expand **one** factor in the squared Hilbert–Schmidt norm using $A_Q=(A_Q-\xi A_{-Q})+\xi A_{-Q}$. In the residual pairing use its trace norm and the original channel's operator norm. In the other pairing use the original trace norm and the opposite operator norm. This gives
$$
\frac{a_Q}{g}\le \frac{s\sqrt{1+B}}{\sqrt{1+n_{-Q}}}
+\frac{|\xi|r}{\sqrt{1+n_Q}} . \tag{2}
$$
In particular an almost coincident pair of vertices can control the rate by the mode's own occupation, despite the cross-label bound.

## Closing the estimate

Take $x=x_Q\le1/2$, since otherwise (1) already holds for that mode. The identities $x n_Q=B+a_Q/g$ and $x(1+n_Q)=1+B+b_Q/g$ give $n_Q\ge(1+B)/(2x)$ and $1+n_Q\ge(1+B)/x$. Thus
$$
x_{-Q}\le 1+r/\sqrt{n_Q}\le 1+r\sqrt{2x/(1+B)},\qquad
1+n_{-Q}\ge(1+B)/x_{-Q}.
$$
Equation (2), $x\ge1-a_Q/g$ and $\sqrt{1+y}\le1+y/2$ imply $x+d\sqrt{x}\ge1-s$. This proves (1).

## Explicit neighborhoods and imbalance

Write $Q=k\pi+\theta$ with $|\theta|\le\pi/2$ and choose $\xi=e^{iN\theta}$. Every link phase difference has modulus at most $2|n-N/2|\,|\theta|\le (N-2)|\theta|$. By the block row and column sums using the two printed hopping amplitudes,
$$
r\le r_0=N\chi(t+\lambda_{\rm soc})/g,\qquad
s\le r_0(N-2)|\theta|/\sqrt{1+B}.
$$
For example $N=12,t=100,\lambda_{\rm soc}=10,g=2$ in meV for the energies, $\chi=0.05$, and any allowed frequency give $r_0=33$ and $B>1/2$ (the frequency energy is below $k_BT$). For $0<|\theta|\le10^{-3}$, $s<0.27$, $d<33$ and $x_Q>0.000484$ since $0.022^2+33(0.022)<0.73$. Thus each $\delta_Q>0.000968$ meV, uniformly over the other parameters. In this example even the actual $r$ is at least $N\chi t/(2g)=15$ by a single block. For the highest allowed frequency the small-coupling criterion of #13351 is inapplicable.

Finally define $D=N\|A_Q-\xi A_{-Q}\|_{\rm op}/g$ for this phase choice. If $m=\min n_Q$, then $B\le m+r\sqrt m$ by the absorption bound, so $m\ge m_0=(2B/(\sqrt{r^2+4B}+r))^2>0$. Taking the difference of the squared norms of $X_E(A_Q)$ and $\xi X_E(A_{-Q})$ and pairing the difference in trace norm with the sum in operator norm gives
$$
|\Delta a|/g\le2D/\sqrt{1+m_0},\qquad
|\Delta b|/g\le2D/\sqrt{m_0}
$$
where $\Delta$ means the difference between the two labels. From $n_Q=(B+a_Q/g)/x_Q$, subtracting the fractions and dividing by their sum yields
$$
\frac{|n_+-n_-|}{n_++n_-}
\le\frac{|\Delta a|}{2g B}+\frac{|\Delta a|+|\Delta b|}{2g x_*}.
$$
Indeed decompose the numerator into the difference of numerators times the mean denominator and the difference of denominators times the mean numerator. The positive sum of cross products bounds each contribution as stated. Since $s\le1/2$ on a sufficiently small uniform endpoint neighborhood, (1) bounds $x_*$ away from zero there throughout the finite parameter box, and the imbalance is uniformly $O(|\theta|)$. No regularity or unique choice of the fixed-point branch is required. This estimate alone cannot control the electronic spin-current ratio.

## Reproduction

Run `python -B -X utf8 check.py` from this folder using the Python 3 standard library. See [the calculation](check.py), [its output](check_output.txt) and [the research summary](log.md). The script tests selected steps only.
