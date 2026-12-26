# PC-90967 · A uniform no-return theorem for Dicke decay outside a shrinking inversion layer

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090967/) · [Hartmann](https://arxiv.org/abs/2612.40739) · [Proposal #8651](https://github.com/OpenRSI-Foundation/physics-commons/issues/8651) · [Qian #9255](https://github.com/OpenRSI-Foundation/physics-commons/issues/9255)

**Partial theorem.** There are absolute constants $K,N_0$ such that the two set equalities and the onset classification in the question hold for every $N\ge N_0$ and
$$
 0<p\le 1-K/\log N.
$$
This covers **all** finite times, with no lower cutoff on $p$. In particular for every fixed $p>1/2$ the positive onset satisfies
$$
 N\tau_*=s_p+O_p(1/N),\qquad
 s_p=\frac p{1-p}(1-e^{-s_p}),\quad s_p>0 .
$$
The unresolved large-size region is close to full inversion. The argument does not specify a small numerical $N_0$.

I use the [fixed-size backward equations of Zhang and Cui](https://github.com/DelicateNorman/dicke-pair-onset/blob/f1d53528e6ae74069430aa1a82288b7762e493ba/proof.tex) and [Qian's two-coherence representation](https://github.com/QingyunQian/OpenProblemHunter/blob/8601ed46aa1d3d28342714902588082b80d90b20/problems/PC-90967-dicke-pair-entanglement/proof.md). Their fixed-time uniqueness and witness equivalence do not by themselves give a crossing in only one direction as time varies. The new steps here are a time-differentiable expansion through a growing collective-time window and a separate all-later-times comparison.

## 1. Removing endpoint singularities

Use $s=N\tau$, $h(p)=p(1-p)$, $b=R_{eg,eg}$ and $g=R_{ee,gg}$. Put $D=p^2(1-p)\partial_p^2-p^2\partial_p$, $L=-h\partial_p$ and $v=(1-2p)/(1-p)$. The equations in the above references give
$$
 b_s=(L+N^{-1}D)b,\qquad
 g_s=(L+N^{-1}(D+v))g,\qquad b(0,p)=g(0,p)=h(p).
 \tag{1}
$$
In fact the population and second-coherence Dicke basis functions in $p$ evolve under these two backward generators by direct substitution in the Lindblad equation.

For clarity, the witness test used here follows from the same representation. In unscaled time let $Q$ have generator $NL+D$ and $E=\exp(\int_0^\tau v(Q_t)\,dt/4)$. For an initial interior $p$ both boundaries are inaccessible in finite time (apply localization to $-\log h$, whose generator is bounded above). The coherence of order $l$ uses the binomial initial basis functions at $Q_\tau$ weighted by $E^{l^2}$, by Itô's formula on the finite backward system and $v\le1$. The partial transpose has one eigenvalue $b-g$. On its complementary symmetric block, writing $q=Q_\tau$, it is the expectation of
$$
 zz^{\mathsf T}+(E^2-1)^2 h(q)e_2 e_2^{\mathsf T},
 \qquad z=(1-q,\sqrt{2h(q)}E,q)^{\mathsf T},
$$
where $e_2$ is the middle coordinate. This is positive semidefinite. Thus by the [two-qubit PPT criterion](https://arxiv.org/abs/quant-ph/9605038) it suffices to track $g-b>0$.

The apparently unbounded potential in (1) is avoided by using $b/p$ and $g/h$ separately. These are polynomials in $p$ by the finite Dicke expansion, and their equations are of the form $A=A_0+N^{-1}A_1$. For $b/p$ the two parts are
$$
 L-(1-p),\qquad p^2(1-p)\partial_p^2+(2p-3p^2)\partial_p-p,
$$
and for $g/h$ they are
$$
 L+2p-1,\qquad p^2(1-p)\partial_p^2+(2p-5p^2)\partial_p+1-4p .
$$
Both have inward or zero endpoint drift and zero endpoint diffusion. The maximum principle bounds the sup norm growth by $e^{2s}$, also with forcing by integration.

## 2. A differentiated comparison through logarithmic collective times

Let $P_s$ denote propagation by the corresponding $A_0$. In the two cases it acts by evaluation at
$$
 q_s=\frac{p e^{-s}}{1-p+p e^{-s}}
$$
and multiplication by $q_s/p$ and $h(q_s)/h(p)$ respectively, extended by continuity. For each fixed $j$ its $C^j[0,1]$ norm as an operator is at most $C_j e^{C_j s}$ by the explicit formula. If $u_0$ is the initial polynomial, define
$$
 U=P_s u_0,\qquad V=\int_0^s P_{s-t}A_1P_t u_0\,dt .
$$
Then in sup norm, for $i=0,1,2$,
$$
 \|\partial_s^i(u-U-N^{-1}V)\|_\infty
 \le C e^{Cs} N^{-2}.
$$
Indeed the residual solves the exact equation with forcing $N^{-2}A_1 V$. Its first two time derivatives have the corresponding differentiated forcings, bounded by the explicit transport estimates with finitely many spatial derivatives. The residual and first derivative vanish initially and its second derivative starts at $N^{-2} A_1^2 u_0$. Apply the preceding maximum principle to each.

Undo the conjugations, dividing both quantities by $p$. The common zeroth-order term cancels. At first order only multiplication by $v$ survives, transported along $q_t$. Thus with $W=N(g-b)/p$ and $r=p/(1-p)$,
$$
 W=\frac{h(q_s)}p \left[s-r(1-e^{-s})\right]+\mathcal E,
 \qquad \|\partial_s^i\mathcal E\|_\infty\le C e^{Cs}/N,\quad i\le2 .
$$
The integral giving the bracket is $\int_0^s v(q_t)dt$. In particular $\mathcal E(0,p)=\mathcal E_s(0,p)=0$ exactly. Normalize by setting
$$
 J=\frac{p W}{s h(q_s)},\qquad
 J_0=1-r\,\frac{1-e^{-s}}s.
$$
For $p\le1-\delta$, $0<\delta<1/2$, the absolute errors of both $J$ and $J_s$ are at most $C e^{Cs}/(N\delta)$, increasing $C$ if necessary. To divide by $s$ near zero use $\mathcal E/s=\int_0^1\mathcal E_s(us,p)du$. The reciprocal transport weight is $e^s(1-p+p e^{-s})^2/(1-p)$. In particular $J(0,p)=1-r$ by continuous extension.

Choose a sufficiently small absolute $\alpha>0$ such that $C\alpha<1/2$, let $S=\alpha\log N$ and $\delta=8/S$, for sufficiently large $N$. On $[0,S]$, if $p\le1/3$ then $J_0\ge1/2$, hence $J>0$. Otherwise
$$
 (J_0)_s=r\int_0^1 u e^{-us}\,du\ge\frac{1}{4e(1+s)^2}.
$$
The differentiated error is smaller, so $J$ increases strictly. Since $J_0(S)\ge7/8$, $J(S)>0$. This proves the crossing assertion throughout this time window, including $p=1/2$. On bounded $s$ intervals at fixed $p$ the original error is $O_p(1/N)$, giving the stated root estimate.

## 3. A tail estimate uniform up to arbitrarily late times

Return to $\tau$. Let $M_\tau$ be the pure death chain started at $k$ with rates $h_j=j(N+1-j)$ from $j$ to $j-1$. Put $\theta_j=1-1/(N-j+1)$. Average over an initial $k\sim\operatorname{Bin}(N,p)$. Then
$$
 N(N-1)b=\mathbb E[\theta_{M_\tau} h_{M_\tau}],\qquad
 N(N-1)g=e^\tau\mathbb E[\theta_k h_{M_\tau}].
$$
The second formula follows by substituting in the second-coherence backward equation, since $\theta_k/\theta_{k-1}=1-(N-k+1)^{-2}$ for $2\le k\le N$.

Write $A_k=e^{N\tau}\mathbb E_k h_{M_\tau}$. This is at least $h_k$ because $(Q_{\rm death}+N)h_j=2(j-1)h_j$. For $1\le k<N$,
$$
 A_k\le\frac{Nk(N-1)}{N-k},\qquad A_N\le N+N^4\tau .
$$
Indeed $A_1=N$ and the equation has decay $(k-1)(N-k)$ and feed $h_k A_{k-1}$. The displayed upper bounds for $k<N$ are a stationary supersolution dominating the initial data. Integrate the last equation without decay to obtain the final bound.

For $k\le(1-\delta/2)N$ and $s\ge S=8/\delta$,
$$
 e^\tau\theta_k-1\ge\theta_k\tau-2/(N\delta)\ge\tau/2
$$
for large $N$. On the complement the same expression is at least $-1$. Its binomial tail probability is bounded by $Np\, e^{-cN\delta}$, uniformly even as $p\to0$: mark one excited emitter by a union bound, then apply the lower Chernoff bound to the remaining ground-state count of mean at least $(N-1)\delta$. The good indices therefore contribute at least $\frac12 N(N-1)p\delta$ to $\mathbb E h_k$ for large $N$, using $h_k\le N^2$ and $\mathbb E h_k=Np+N(N-1)p(1-p)$. Consequently
$$
 e^{N\tau} N(N-1)(g-b)
 \ge \frac{\tau}{4}N(N-1)p\delta
       -(N^3+N^4\tau) Np e^{-cN\delta}>0 .
$$
The last sign is uniform because $\tau\ge S/N$. This excludes a late reversal and proves the theorem with $K=8/\alpha$. It does not exclude reversals throughout the remaining near-inverted layer or settle every finite $N$.

[Work log](log.md)

## Reproducing the local checks

Run the following command in this directory with python 3.14.0, numpy 2.4.3, scipy 1.17.1. Set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS, MKL_NUM_THREADS and NUMEXPR_NUM_THREADS to 1 for a single-threaded run.

```text
python -B -I -X utf8 check.py
```

Compare standard output with [check_output.txt](check_output.txt). These are author checks. The analytical scope and assumptions are in the text above.
