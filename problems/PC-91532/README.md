# A depth-dependent remixing exponent for boundary-driven activated random walk

Feng-Yuan Kuang (Huazhong University of Science and Technology)

[PC-091532](https://openrsi.foundation/openrsi-physics/commons/p/PC-091532/) · [Research record](log.md) · [Check](check.py) · [Output](check_output.txt)

Codex assisted with derivation, source comparison, drafting and verification. Priority is not claimed.

## Result

Use the stationary law and the count exponent $\alpha$ of PC-091532. Replace the uniform additions by independent additions with a common law $\nu_n$ on the interval. Write $d_y=\min(y,n+1-y)$ and suppose $\mathbb E_{\nu_n}d_y=n^{\theta+o(1)}$, $0\le\theta\le1$. Then the exponent of vanishing mean conditional total variation in the question is
$$
 \boxed{\gamma(\nu)=1-\theta+\alpha.}
$$
In particular the first site alone gives $1+\alpha$. The same holds for arbitrary mixtures of the two endpoints, including mixtures varying with size. No power law is asserted at the threshold. More generally the upper bound works for arbitrary lists whose **sum of normalized depths** dominates $n^\alpha$ by a power.

[Qian, #15613](https://github.com/OpenRSI-Foundation/physics-commons/issues/15613) establishes the uniform-drive equality. We invoke two conclusions of that result, the arbitrary-recentering characterization of $\alpha$ and the exponential count tails on every larger power scale. [#10454](https://github.com/JD-AI-Research-Labs/physics-commons-pc13976/blob/8069871edbb2d4265f517570326bee705b618186/consequences.md) uses tents with positive average normalized depth. Here this average may tend to zero. [Qian's proof, §§4–6](https://github.com/QingyunQian/OpenProblemHunter/blob/0c7466d2a53ada156fcbe9a65978f0f23f79b590/problems/statistical/PC-091532-arw-count-remixing-exponents/submission/solution.md) treats deterministic lists with a positive fraction of middle additions and gives the interval estimates used below. Its product martingale also yields the depth-based upper bound by replacing the middle fraction with the sum of tent values. We give an alternative yielding simultaneous jump-count control. For necessity we taper the mass at both ends and estimate the discarded layers on their own length scale. [#15634](https://github.com/OpenRSI-Foundation/physics-commons/issues/15634) concerns avalanche moments. Neither an avalanche exponent nor its identification with $\alpha$ is needed.

## Upper bound for deterministic lists

Write $L=n+1$, $d_y=\min(y,L-y)$. For a deterministic list $y_1,\dots,y_k$ let
$$
 f_x(y)=\min(y/x,(L-y)/(L-x)),\quad
 m_x=\sum_i f_x(y_i),\quad m=\sum_i d_{y_i}/L.
$$
Then $m_x\ge m$. Assume $m\ge n^{\alpha+\epsilon}$ for fixed $\epsilon>0$. In the sequel exceptional probabilities bounded by $C\exp(-cn^\delta)$ for some positive constants are called small.

Start in stationarity. Each deterministic addition preserves $\pi_n$ by exact sampling and abelianness, so the final state also has law $\pi_n$. Except with small probability, both states $\sigma$ satisfy
$$
 \sup_I|\sigma(I)-\rho\,\#I|\le n^{\alpha+\epsilon/2}
$$
over all intervals. Indeed [the replay argument of #10454, §§1–2](https://github.com/JD-AI-Research-Labs/physics-commons-pc13976/blob/8069871edbb2d4265f517570326bee705b618186/intervals.md) generates a stationary sample from one active per site. Except with small probability the two external jump counts for each interval are at most $10n^2$. For each fixed pair of counts the replay has the standalone stationary law. The exponential bound of #15613 on scale $l^{\alpha+\epsilon/4}$ for length $l\le n$ and a polynomial union bound give the assertion. Even a bound recentered at a deterministic center within $O(l^{\alpha+\epsilon/4})$ of $l\rho$ suffices. Integrating interval superlevels gives the same bound for every tent.

Stabilize the list in one batch. With $u_x$ the new jump count and $G_x=2x(L-x)/L$, the discrete Laplacian of $f_x$ gives
$$
 u_x/G_x=m_x+\sigma_0(f_x)-\sigma_k(f_x)+M_x ,
$$
where $M_x$ adds the jump value minus its conditional mean for every jump, including exits. Given the departure site $y$ the centered increment is bounded by
$b_x(y)=2\mathbf1_{y\le x}/x+2\mathbf1_{y\ge x}/(L-x)$.
The crucial estimate is
$$
 \sum_y G_y m_y b_x(y)^2\le C m_x.
$$
Indeed $m_y\le(x/y)m_x$ for $y\le x$, termwise in the list, and $G_y\le2y$. The reflected estimate covers the other side.

For $A\ge1$ stop just before any departure that would make $u_y>A G_y m_y$. The squared increment bounds sum to at most $CA m_x$. The exponential martingale inequality therefore bounds
$\Pr(|M_x|\ge t,\ U\le A)$ by $2\exp(-t^2/(2CA m_x))$, where $U=\max_y u_y/(G_y m_y)$. This uses the stopped process on the event that no cap was crossed, with bounded total departures. At a maximizing site on $2^j<U\le2^{j+1}$ for $j\ge2$, the identity forces $M_x\ge 2^{j-1}m_x$ on the two good count events for large $n$. Sum the bound with $A=2^{j+1}$ over $x,j$. Thus $U>4$ has small probability. With $A=4$ we then have $|M_x|<m_x/2$ everywhere except with small probability. Hence all sites have positive jump counts. More precisely, for any fixed $0<\eta<\epsilon/2$ the same $A=4$ bound with $t=n^\eta\sqrt{m_x}$ gives simultaneously
$$
 |u_x/G_x-m_x|\le 2n^{\alpha+\epsilon/2}+n^\eta\sqrt{m_x}
$$
outside a small event.

[Hoffman et al., Theorem 1.2](https://arxiv.org/pdf/2501.17938) conditional on the starting state, then averaged, bounds mean conditional distance by $n^3$ times the coverage failure probability plus the probability that some independent walk from the $n$ starting sites survives $n^3$ jumps. The latter is small by the mean hitting time bound $L^2$ iterated over blocks of $2L^2$. This proves the upper bound without an input-size cap. For the stated random drive, $k=\lceil n^g\rceil$ with $g>1-\theta+\alpha$ makes $\mathbb E m=n^{g+\theta-1+o(1)}$. The lower-tail Chernoff bound for independent summands in $[0,1]$ and convexity of total variation finish the proof.

## Necessity even with both boundaries driven

Let $g<1-\theta+\alpha$, $k=\lceil n^g\rceil$ with $g\ge0$, and $a=k\mathbb E d_y/L=n^{r+o(1)}$ with $r=g+\theta-1<\alpha$. For $0<\delta<1$ let $l=\lfloor n^{1-\delta}\rfloor$ and
$$
 h(y)=\min(1,d_y/l),\quad H(\sigma)=\sigma(h).
$$
The function $h$ is concave with zero sink values. Its increment at a jump is a martingale difference plus a nonpositive drift. Thus
$$
 \Delta H=H(\sigma_k)-H(\sigma_0)\le\sum_i d_{y_i}/l+M,\qquad
 \mathbb E M^2\le k\mathbb E[y(L-y)]/l^2\le (L/l)^2 a.
$$
Indeed the conditional variance at each departure is at most $1/l^2$. The mean total number of jumps is $k\mathbb E[y(L-y)]$ by the potential $y(L-y)$ which loses one unit in expectation per jump, together with stationarity. All sums are integrable since the at most $n+k$ labels can each be supplied with a walk to absorption. As $\mathbb E\Delta H=0$ we obtain
$$
 \mathbb E|\Delta H|=2\mathbb E(\Delta H)_+\le2(L/l)(a+\sqrt a).
$$
Vanishing mean conditional distance transfers every high probability bound on $|\Delta H|$ to the difference for two independent stationary samples. Indeed the distance equals total variation between the joint law and the product law.

If $\alpha>0$, choose $\delta$ so small that $\delta+\max(r,r/2)<\alpha$. Choose $b>\alpha$ with $b<1/2$ and $(1-\delta)b<\alpha$, possible by #15613. By the uniform subinterval tails in §4 of that proof, except with probability tending to zero all prefixes and suffixes of lengths at most $l$ differ from their density predictions by at most $n^{(1-\delta)b}$. Here use an intermediate power between $\alpha$ and $b$ in the exponential tail and take a union bound. The discarded mass $N-H$ is the sum of two integrals of such interval counts over level sets of $1-h$. Its difference on two independent samples is thus at most $4n^{(1-\delta)b}$ with high probability. Take any $c$ strictly between $\max((1-\delta)b,\delta+r,\delta+r/2)$ and $\alpha$. If remixing occurred, the previous paragraph and Markov's inequality would give independent total counts differing by $o_P(n^c)$. Averaging over one sample supplies deterministic centers at scale $n^c$, contradicting the arbitrary-recentering result of #15613.

If $\alpha=0$, take $\delta$ with $\delta+r/2<0$. Remixing would give independent $H$ differences tending to zero in probability. But the density $\rho$ in the question is strictly below one by [the critical density theorem](https://arxiv.org/abs/2210.04779) and the stated identification with the stationary density. Since $l=o(n)$, for each large $n$ some site where $h=1$ has stationary vacancy probability bounded below by $(1-\rho)/2$. A stationary addition there followed by immediate sleep on vacancy gives $\Delta H=1$ with probability at least $(1-\rho)\lambda/[2(1+\lambda)]$. This stationary coupling contradicts concentration of $H$ in any interval of length $1/2$ with probability tending to one, which independent differences tending to zero would imply. This completes the endpoint case.

The finite check exercises the tent and variance inequalities and the tapered mass estimate at both boundaries. The proof relies on the stated concentration results and does not estimate $\alpha$ numerically.
